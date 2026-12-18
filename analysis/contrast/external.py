"""Independent source checks and realistic candidate transfer. No model selection."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analysis.contrast.bench import (
    error_rows,
    fit_panel,
    method_summary,
    omission_predictions,
    omission_rows,
)
from analysis.contrast.data_aifi import EXTENDED, LABELS
from analysis.contrast.studies import context_ids
from analysis.light.donors import DATA
from analysis.paper import reproduce as paper

GEO_HASHES = {
    "GSE315599_Rawcounts.xlsx": "723f9665098bf94ee9249a8b2050364a458795049105db29dee30e9b6133805c",
    "GSE77814_series_matrix.txt.gz": "98115c38a657f5bbeeb019ee9d668dd0e89bf7b4f05bb700dee698d167d1de98",
    "GPL13497_platform.tsv": "1c1fc1685bedad043049de5ba471788fe0fff2513b9ff3e04b74a2987ab14cdd",
}


def symbols():
    a = paper.read(DATA / "asmc_symbols.tsv.gz").dropna()
    a = a[~a.targetENSG.duplicated(keep=False) & ~a.targetHGNC.duplicated(keep=False)]
    return a.set_index("targetENSG").targetHGNC


def check_coverage(index, matrix, ev):
    ii = matrix.index[~ev & matrix.index.isin(index)]
    ee = matrix.index[ev & matrix.index.isin(index)]
    if min(len(ii), len(ee)) < 20:
        raise ValueError("Insufficient overlap")
    return ii, ee


def query_panel(data, y, tags, targets, key):
    lig, meta, matrix, ev = data
    ii, ee = check_coverage(y.index, matrix, ev)
    query = y.loc[ii]
    models, aux = fit_panel(
        matrix.loc[ii.append(ee)], meta.ligand, context_ids(meta), query, ee, lig
    )
    obs = error_rows(
        models, [targets] * len(tags), y.loc[ee].values, lig, tags, tags, key
    )
    obs = obs.assign(n_infer=len(ii), n_eval=len(ee))
    return obs, models, aux


def aifi(data, inputs, out, workers):
    source = json.loads((inputs / "aifi_source.json").read_text(encoding="utf8"))
    if (
        source["sha256"]
        != "551647522083735def165aadde5911296243a689e1feacc32a670a84d43dd832"
        or paper.sha(inputs / "aifi.npz") != source["npz_sha256"]
    ):
        raise ValueError("Unknown AIFI table")
    d = np.load(inputs / "aifi.npz", allow_pickle=False)
    info = paper.read(inputs / "aifi_units.tsv")
    np.testing.assert_array_equal(info.unit, d["units"])
    np.testing.assert_array_equal(info.fg.map(LABELS), info.ligand)
    np.testing.assert_array_equal(info.fg.isin(EXTENDED), info.extended)
    np.testing.assert_array_equal(info.unit, info.cell_type + "|" + info.fg)
    np.testing.assert_array_equal(d["genes"], data[2].index)
    if (
        len(info) != 418
        or info.cell_type.nunique() != 22
        or (~info.extended).sum() != 374
    ):
        raise ValueError("Unexpected external coverage")
    y = d["y"]
    t = time.perf_counter()

    def analyze(i):
        row = info.iloc[i]
        mask = np.isfinite(y[:, i])
        frame = pd.DataFrame(y[mask, i], index=data[2].index[mask], columns=[row.unit])
        obs, _, aux = query_panel(
            data,
            frame,
            [row.unit],
            [row.ligand],
            "AIFI19" if row.extended else "AIFI17",
        )
        reduced = obs.assign(
            cell=row.cell_type,
            foreground=row.fg,
            calibration=aux["fit"].calibration.iloc[0],
        )
        return reduced, aux["fit"].coefficients.values[:, 0].copy()

    results = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for i, value in enumerate(ex.map(analyze, range(len(info))), 1):
            results.append(value)
            if i % 50 == 0:
                print(
                    "external",
                    i,
                    "of",
                    len(info),
                    "queries",
                    round(time.perf_counter() - t, 1),
                    "s",
                    flush=True,
                )
    units = pd.concat([x[0] for x in results], ignore_index=True)
    np.savez_compressed(
        out / "aifi_weights.npz",
        units=d["units"],
        ligands=np.asarray(data[0], dtype=str),
        coefficients=np.row_stack([x[1] for x in results]),
    )
    paper.save(units.rename(columns={"panel": "mapping_group"}), out / "aifi_units.tsv")
    panels = pd.concat(
        [units[units.panel == "AIFI17"], units.assign(panel="AIFI19")],
        ignore_index=True,
    )
    paired = method_summary(
        panels, ["mse", "mae", "top1", "top3", "mrr"], cluster=False
    )
    paper.save(paired, out / "aifi_summary.tsv")
    for category in ["cell", "ligand"]:
        g = panels.groupby(["panel", category, "method"])
        scores = g[["mse", "mae", "top1", "top3", "mrr"]].mean()
        scores["n"] = g.size()
        paper.save(scores.reset_index(), out / ("aifi_by_" + category + ".tsv"))
    print(
        "AIFI",
        panels.groupby(["panel", "method"])[["mse", "top1", "top3", "mrr"]]
        .mean()
        .round(6)
        .to_string(),
        sep="\n",
        flush=True,
    )


def raw_skin(inputs):
    table = pd.read_excel(
        inputs / "GSE315599_Rawcounts.xlsx", engine="openpyxl", index_col="GeneID"
    )
    table = table.drop(columns="Length")
    s = symbols()
    mapped = s.reindex(table.index.str.split(".").str[0]).to_numpy()
    table = table.groupby(mapped).sum()
    if table.shape[1] != 32 or table.isna().any().any() or (table < 0).any().any():
        raise ValueError("Invalid count matrix")
    fields = [
        re.fullmatch(
            r"([1-4]) (Fibroblasts|Keratinocytes) - (Vehicle|IL-17A|TNF|TNF \+ IL-17A)",
            c.replace("IL--17A", "IL-17A"),
        ).groups()
        for c in table
    ]
    table.columns = pd.MultiIndex.from_tuples(
        fields, names=["preparation", "cell", "arm"]
    )
    if table.columns.duplicated().any():
        raise ValueError("Repeated sample key")
    return table


def skin_panels(data, inputs):
    _, _, matrix, ev = data
    table = raw_skin(inputs)
    ii, ee = check_coverage(table.index, matrix, ev)
    for tissue in ["Fibroblasts", "Keratinocytes"]:
        rows = table.xs(tissue, axis=1, level="cell").loc[ii.append(ee)]
        lib = rows.loc[ii].sum()
        if (lib <= 0).any():
            raise ValueError("Nonpositive library")
        values = np.log2(1 + rows * 1e6 / lib)
        means = values.T.groupby(level="arm").mean().T
        ctrl = rows.xs("Vehicle", level="arm", axis=1).mean(1)
        for name, keep in [("GSE315599", ctrl >= 10), ("GSE315599_all", ctrl >= 0)]:
            a = means.loc[keep].sub(means.loc[keep, "Vehicle"], axis=0)
            yield (
                name,
                tissue,
                ("IL17A", "TNFA"),
                {"a": a["IL-17A"], "b": a["TNF"], "ab": a["TNF + IL-17A"]},
            )


def stromal_panels(inputs):
    annotation = pd.read_csv(
        inputs / "GPL13497_platform.tsv",
        sep="\t",
        usecols=["ID", "GENE_SYMBOL"],
        index_col="ID",
        low_memory=False,
    ).GENE_SYMBOL.dropna()
    annotation = annotation[annotation.str.fullmatch(r"[A-Za-z0-9._-]+")]
    with gzip.open(
        inputs / "GSE77814_series_matrix.txt.gz", "rt", encoding="utf8"
    ) as f:
        names = None
        for line in f:
            if line.startswith("!Sample_title"):
                names = next(csv.reader([line], delimiter="\t"))[1:]
            if line.startswith("!series_matrix_table_begin"):
                break
        df = pd.read_csv(
            f, sep="\t", index_col=0, comment="!", na_values=["null", "NULL"]
        )
    if len(names) != 27 or df.shape[1] != 27:
        raise ValueError("Missing stromal arm")
    df.columns = names
    expr = df.groupby(annotation.reindex(df.index)).median().dropna(how="any")

    def group(prefix, n):
        cols = [c for c in names if c.startswith(prefix)]
        if len(cols) != n:
            raise ValueError(f"Incomplete group {prefix}")
        return expr[cols].mean(axis=1)

    ctrl = group("BMSC control 48h", 9)
    for level, aa, bb in [("lower", "6.5", "1.5"), ("higher", "65", "15")]:
        yield (
            "GSE77814",
            level,
            ("IFNG", "TNFA"),
            {
                "a": group(f"IFNg {aa}ng", 3) - ctrl,
                "b": group(f"TNFa {bb}ng", 3) - ctrl,
                "ab": group(f"IFNg+TNFa {aa}+{bb}ng", 3) - ctrl,
            },
        )


def score_combo(data, key, units, pair, a, b, ab):
    results, scores, aux = query_panel(data, ab, units, list(pair), key)
    prediction = omission_predictions(scores, aux, pair)
    eg = aux["model"].evaluation
    truth = {
        pair[0]: (b.loc[eg] - ab.loc[eg]).values,
        pair[1]: (a.loc[eg] - ab.loc[eg]).values,
    }
    omitted = omission_rows(prediction, truth, units, key)
    return results, omitted


def geo(data, inputs, out):
    for file, expected in GEO_HASHES.items():
        if paper.sha(inputs / file) != expected:
            raise ValueError(f"Changed input {file}")
    if set(data[1].study) & {"GSE315599", "GSE77814", "GSE146374"}:
        raise ValueError("Study overlaps the reference archive")
    frames = []
    errors = []
    for key, group, pair, contrast in [
        *skin_panels(data, inputs),
        *stromal_panels(inputs),
    ]:
        unit = key + "_" + group
        a, b, ab = [contrast[k].to_frame(unit) for k in ["a", "b", "ab"]]
        scores, omits = score_combo(data, key, [unit], pair, a, b, ab)
        frames.append(scores)
        errors.append(omits)
    z = np.load(paper.CK / "asmc_contrasts.npz", allow_pickle=False)
    hgnc = symbols().reindex(z["genes"])
    arm = [
        pd.DataFrame(z[k][hgnc.notna()], index=hgnc.dropna().values, columns=z["ids"])
        for k in ["IL13", "IL17", "Combined"]
    ]
    scores, omits = score_combo(data, "ASMC23", z["ids"], ("IL13", "IL17A"), *arm)
    frames.append(scores)
    errors.append(omits)
    observed = pd.concat(frames, ignore_index=True)
    changes = pd.concat(errors, ignore_index=True)
    paper.save(observed, out / "geo_response.tsv")
    paper.save(changes, out / "geo_omission.tsv")
    paper.save(
        method_summary(observed, ["mse", "mae", "top2"], cluster=False),
        out / "geo_summary.tsv",
    )
    paper.save(
        method_summary(
            changes,
            ["omit_first", "omit_second", "omit_mean", "common_axis", "direction_axis"],
            cluster=False,
        ),
        out / "geo_contrast_summary.tsv",
    )
    print(
        observed[
            observed.method.isin(["Contrast", "Residual", "Frozen", "Zero", "Profile"])
        ]
        .groupby(["panel", "method"])[["mse", "top2", "n_infer", "n_eval"]]
        .mean()
        .round(6)
        .to_string(),
        flush=True,
    )
    print(
        changes[
            changes.method.isin(
                [
                    "Contrast",
                    "Residual",
                    "Frozen",
                    "Zero",
                    "Drop_block",
                    "No_exchange",
                    "Full_deviation",
                ]
            )
        ]
        .groupby(["panel", "method"])[["omit_first", "omit_second", "omit_mean"]]
        .mean()
        .round(6)
        .to_string(),
        flush=True,
    )


@threadpool_limits.wrap(limits=1)
def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--archive", type=Path, required=True)
    arg.add_argument("--inputs", type=Path, required=True)
    arg.add_argument("--out", type=Path, required=True)
    arg.add_argument("--workers", type=int, default=3)
    args = arg.parse_args()
    paper.verify_inputs()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    data = paper.read_archive(args.archive, out)
    geo(data, args.inputs, out)
    aifi(data, args.inputs, out, args.workers)
    checks = {
        "training_source": "All 599 reference studies, 23 candidates",
        "AIFI_unit": "cell label by stimulus, not an independent subject",
        "aifi_queries_primary": 374,
        "aifi_queries_extended": 418,
        "geo_file_sha256": GEO_HASHES,
        "decision_sha256": paper.sha(Path(__file__).parent / "decision.md"),
    }
    (out / "checks.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    main()
