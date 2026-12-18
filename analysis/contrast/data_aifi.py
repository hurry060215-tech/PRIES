"""Stream and locally reduce the AIFI uncensored Parse pseudobulk DESeq2 archive.

Non-commercial research data. Source and license
https://apps.allenimmunology.org/aifi/resources/parse-10m-cytokines/downloads/
The 2.81 GB source is hashed, never saved whole. No query scores are computed here.
"""

import argparse
import csv
import hashlib
import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

URL = "https://allenimmunology.org/public/publication/download/fab3f091-63cd-46d3-85fd-a4d5204af649/filesets/87ce4a04-98f1-43b3-aea3-1fdc95272fea/parse_cytokine_deg_uncensored.csv"
LABELS = {
    "TGF-beta1": "TGFB1",
    "TNF-alpha": "TNFA",
    "IFN-gamma": "IFNG",
    "IFN-alpha1": "IFNA",
    "IL-1-beta": "IL1B",
    "IFN-beta": "IFNB",
    "IL-4": "IL4",
    "IL-10": "IL10",
    "EGF": "EGF",
    "IL-13": "IL13",
    "IL-6": "IL6",
    "IL-17A": "IL17A",
    "IL-2": "IL2",
    "GM-CSF": "GMCSF",
    "IGF-1": "IGF1",
    "HGF": "HGF",
    "IL-22": "IL22",
    "VEGF": "VEGFA",
    "FGF-beta": "FGF2",
}
EXTENDED = {"VEGF", "FGF-beta"}
LOCKS = Path(__file__).resolve().parents[1] / "locks"


def reduce_archive(out):
    genes = pd.read_csv(LOCKS / "genes.tsv", sep="\t").gene
    if len(genes) != 8077 or genes.duplicated().any():
        raise ValueError("Unexpected gene axis")
    if not set(LABELS.values()).issubset(
        pd.read_csv(LOCKS / "ligands.tsv", sep="\t").ligand
    ):
        raise ValueError("Unexpected ligand")
    if (out / "aifi.npz").exists():
        raise FileExistsError(out / "aifi.npz")
    out.mkdir(exist_ok=True, parents=True)
    have = set(genes)
    parts = []
    sha = hashlib.sha256()
    t0 = time.perf_counter()
    count, size = 0, 0
    buffer = b""
    header = None
    with requests.get(URL, stream=True, timeout=(25, 120)) as response:
        response.raise_for_status()
        for chunk in response.iter_content(2**24):
            sha.update(chunk)
            size += len(chunk)
            chunk = buffer + chunk
            j = chunk.rfind(b"\n")
            data, buffer = chunk[: j + 1], chunk[j + 1 :]
            if header is None:
                header, data = data.split(b"\n", 1)
                header = next(csv.reader([header.decode().strip()]))
            if size == 2809203656:
                data += buffer
                buffer = b""
            subset = pd.read_csv(
                io.BytesIO(data),
                header=None,
                names=header,
                dtype={"gene": str},
                usecols=[
                    "cell_type",
                    "fg",
                    "bg",
                    "gene",
                    "log2FoldChange",
                    "mode",
                    "n_fg",
                    "n_bg",
                ],
                keep_default_na=False,
                na_values=["NA", "NaN", ""],
            )
            count += len(subset)
            subset = subset[subset.fg.isin(LABELS) & subset.gene.isin(have)]
            parts.append(subset)
            if len(parts) % 12 == 0:
                print(
                    "AIFI", size, count, round(time.perf_counter() - t0, 1), flush=True
                )
    if buffer or size != 2809203656:
        raise ValueError(f"Truncated or revised AIFI file, got {size}")
    df = pd.concat(parts, ignore_index=True)
    if not df.bg.eq("PBS").all() or not df["mode"].eq("Pseudobulk").all():
        raise ValueError("Unexpected control or mode")
    if df.duplicated(["cell_type", "fg", "gene"]).any():
        raise ValueError("Duplicate estimand")
    info = (
        df[["cell_type", "fg", "n_fg", "n_bg"]]
        .drop_duplicates()
        .sort_values(["cell_type", "fg"])
    )
    info["unit"] = info.cell_type + "|" + info.fg
    info["ligand"] = info.fg.map(LABELS)
    info["extended"] = info.fg.isin(EXTENDED)
    if info.unit.duplicated().any():
        raise ValueError("Inconsistent query metadata")
    df["unit"] = df.cell_type + "|" + df.fg
    y = df.pivot(index="gene", columns="unit", values="log2FoldChange").reindex(
        index=genes, columns=info.unit
    )
    info["n_reported"] = np.isfinite(y.values).sum(0)
    info.to_csv(out / "aifi_units.tsv", index=False, sep="\t", lineterminator="\n")
    np.savez_compressed(
        out / "aifi.npz",
        y=y.to_numpy(float),
        genes=genes.to_numpy(str),
        units=info.unit.to_numpy(str),
    )
    result = {
        "url": URL,
        "sha256": sha.hexdigest(),
        "bytes": size,
        "n_source_rows": count,
        "n_kept_rows": len(df),
        "n_units": len(info),
        "n_exact": int((~info.extended).sum()),
        "n_cell_labels": int(info.cell_type.nunique()),
        "n_foreground": int(info.fg.nunique()),
        "npz_sha256": hashlib.sha256((out / "aifi.npz").read_bytes()).hexdigest(),
    }
    (out / "aifi_source.json").write_text(json.dumps(result, indent=2), encoding="utf8")
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    reduce_archive(parser.parse_args().out)
