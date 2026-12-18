"""Key-based construction of the second challenge panels. No model scoring here."""

import csv
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

from analysis.contrast.external import check_coverage, symbols
from analysis.paper import reproduce as paper


def subset_study(data, exclude):
    lig, meta, matrix, ev = data
    ok = meta.study != exclude
    if exclude == "GSE69639" and (~ok).sum() != 2:
        raise ValueError("Missing expected overlap in GSE69639")
    if exclude != "GSE69639" and (~ok).any():
        raise ValueError(f"Unexpected overlap {exclude}")
    return lig, meta[ok], matrix.loc[:, ok], ev


def annotation_axes(path, field):
    rows = []
    for line in Path(path).read_text(encoding="utf8").splitlines():
        if line.startswith("!" + field + "\t"):
            rows.append(next(csv.reader([line], delimiter="\t"))[1:])
    if len(rows) != 1:
        raise ValueError(f"Missing or ambiguous {field}")
    return rows[0]


def landmark_cpm(counts, data):
    if (
        counts.columns.duplicated().any()
        or counts.index.duplicated().any()
        or not np.all(np.isfinite(counts.values))
        or (counts.values < 0).any()
    ):
        raise ValueError("Invalid counts or duplicate names")
    ii, ee = check_coverage(counts.index, data[2], data[3])
    panel = counts.loc[ii.append(ee)]
    size = panel.loc[ii].sum()
    if (size <= 0).any():
        raise ValueError("Zero fitting-side library size")
    return panel * 1.0e6 / size


def condition_means(counts, assignment, data):
    """Use matched control expression only for the predeclared ten-count filter."""
    if set(counts.columns) != set(assignment.index):
        raise ValueError("Condition key mismatch")
    control = assignment.index[assignment.eq("V")]
    if len(control) == 0:
        raise ValueError("No matched controls")
    cpm = landmark_cpm(counts, data)
    keep = counts.loc[cpm.index, control].mean(axis=1) >= 10
    mean = np.log2(1 + cpm[keep]).T.groupby(assignment).mean().T
    return mean.sub(mean.V, axis=0).drop(columns="V")


def map_ensembl(counts):
    source = counts.index.str.replace(r"\.\d+$", "", regex=True)
    name = symbols().reindex(source).to_numpy()
    return counts.groupby(name).sum()


def endothelium(data, folder):
    info = Path(__file__).parent / "keys/GSE232168_header.tsv"
    ids = annotation_axes(info, "Sample_geo_accession")[:16]
    titles = annotation_axes(info, "Sample_title")[:16]
    if ids != [f"GSM{n}" for n in range(7316728, 7316744)]:
        raise ValueError("Unexpected RNA accessions")
    table = {}
    conditions = {}
    patterns = {
        "NoTreatment": "V",
        "IFN-g50ng/mL": "IFNG",
        "TNF-a25ng/mL": "TNFA",
        "IFN50ng/mL+TNF-a25ng/mL": "Combined",
    }
    for uid, title in zip(ids, titles):
        pattern, rep = title.rsplit("Rep", 1)
        group = patterns[pattern]
        col = pd.read_csv(
            folder / "GSE232168_RNA" / (uid + ".count.txt.gz"),
            sep="\t",
            comment="#",
            usecols=[0, 6],
            index_col=0,
        ).iloc[:, 0]
        raw_id = {
            "V": "NoTreatment",
            "IFNG": "IFN",
            "TNFA": "TNF",
            "Combined": "IFN_TNF",
        }[group]
        if not col.name.startswith(raw_id + "_Rep" + rep + "_"):
            raise ValueError("RNA library name does not match the GEO treatment key")
        table[uid] = col
        conditions[uid] = group
    if set(pd.Series(conditions).value_counts()) != {4}:
        raise ValueError("Unexpected replication")
    return condition_means(
        map_ensembl(pd.DataFrame(table)), pd.Series(conditions), data
    )


def neutrophil(data, folder):
    counts = pd.read_csv(
        folder / "GSE288312_Gene_counts_Wright_2025.csv.gz", index_col=0
    ).set_index("GeneID", verify_integrity=True)
    labels = {
        "UT": "V",
        "GMCSF": "GMCSF",
        "IFNA": "IFNA",
        "IFNG": "IFNG",
        "TNF": "TNFA",
        "IL1B": "IL1B",
    }
    groups = pd.Series(
        [labels.get(k.rsplit("_", 1)[0]) for k in counts], index=counts.columns
    ).dropna()
    if groups.value_counts().to_dict() != {
        "V": 6,
        "GMCSF": 4,
        "IFNA": 2,
        "IFNG": 4,
        "TNFA": 4,
        "IL1B": 3,
    }:
        raise ValueError("Unexpected GSE288312 groups")
    return condition_means(counts.loc[:, groups.index], groups, data)


def skin_single(data, folder):
    info = Path(__file__).parent / "keys/GSE305982_axes.txt"
    ids = [
        v.removeprefix("Library name: ")
        for v in annotation_axes(info, "Sample_description")
    ]
    axes = {}
    for line in info.read_text(encoding="utf8").splitlines():
        if line.startswith("!Sample_characteristics_ch1\t"):
            values = next(csv.reader([line], delimiter="\t"))[1:]
            name = values[0].split(": ")[0]
            axes[name] = [v.removeprefix(name + ": ") for v in values]
    meta = pd.DataFrame(axes, index=ids)
    labels = {
        "1x Immunocult (aCD3/aCD28/aCD2)": "V",
        "100ng/mL rhm IL-13 + IC": "IL13",
        "100ng/mL rhm IL-17a + IC": "IL17A",
        "100ng/mL rhm IL-22 + IC": "IL22",
        "100ng/mL rhm gamma IFN + IC": "IFNG",
    }
    meta["group"] = meta.stimulation.map(labels)
    c = map_ensembl(pd.read_csv(folder / "GSE305982_geneCounts.csv.gz", index_col=0))
    if set(c.columns) != set(ids) or not meta.index.is_unique:
        raise ValueError("GSE305982 library alignment failed")
    for (cell, time), g in meta.dropna(subset=["group"]).groupby(["cell type", "time"]):
        if len(g) != 15 or not g.group.value_counts().eq(3).all():
            raise ValueError("Unexpected donor group")
        yield cell + "_" + time, condition_means(c.loc[:, g.index], g.group, data)


def macrophage(data, folder):
    m = folder / "macrophage"
    counts = paper.read(m / "macrophage.tsv.gz").set_index("Unnamed: 0")
    support = paper.read(m / "support.tsv").set_index("sample_arm")
    if not set(counts.columns) == set(support.index):
        raise ValueError("Processed group labels changed")
    cpm = landmark_cpm(counts, data)
    vehicle = [k for k in cpm.columns if k.endswith("|V")]
    if len(vehicle) != 4:
        raise ValueError("Expected four donors")
    keep = cpm[vehicle].mean(1) >= 1
    values = np.log2(1 + cpm[keep])
    for j, v in enumerate(vehicle):
        sample = v.split("|")[0]
        cols = [k for k in values if k.startswith(sample + "|")]
        subset = values.loc[:, cols].sub(values[v], axis=0)
        subset.columns = [k.split("|")[1] for k in cols]
        if set(subset) != {"V", "IFNG", "TNFA", "Combined", "IL4", "IFNB"}:
            raise ValueError("Incomplete donor panel")
        minor = int(
            support.loc[
                [sample + "|" + k for k in ("V", "IFNG", "TNFA", "Combined")], "cells"
            ].min()
        )
        yield f"M{j + 1:02d}", subset.drop(columns="V"), minor


def ht29(data, folder):
    with gzip.open(folder / "GPL96.annot.gz", "rt", encoding="latin1") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                break
        ann = pd.read_csv(
            f,
            sep="\t",
            usecols=["ID", "Gene symbol"],
            comment="!",
            index_col=0,
            low_memory=False,
        )
    a = ann["Gene symbol"].dropna()
    a = a[a.str.fullmatch(r"[A-Za-z0-9._-]+")]
    with gzip.open(folder / "GSE69639_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = next(csv.reader([line], delimiter="\t"))[1:]
            if line.startswith("!series_matrix_table_begin"):
                break
        x = pd.read_csv(f, sep="\t", index_col=0, comment="!")
    if len(titles) != 54 or len(x.columns) != 54:
        raise ValueError("Unexpected sample axis")
    x.columns = titles
    logged = np.log2(x.clip(lower=1)).groupby(a.reindex(x.index)).median().dropna()
    for time in (4, 8, 16):
        selected = {}
        groups = {
            (0, 0): "V",
            (100, 0): "TNFA",
            (0, 100): "EGF",
            (100, 100): "Combined",
        }
        for title in titles:
            match = re.fullmatch(
                r"HT-29 cells; (\d+) ng/ml TNF, (\d+) ng/ml EGF, 0 ng/ml insulin for (\d+) hr, replicate #([12])",
                title,
            )
            if match and int(match[3]) == time:
                pair = (int(match[1]), int(match[2]))
                if pair in groups:
                    selected[title] = groups[pair]
        if len(selected) != 8 or not pd.Series(selected).value_counts().eq(2).all():
            raise ValueError("Missing balanced pairwise condition")
        vals = logged[list(selected)].T.groupby(pd.Series(selected)).mean().T
        yield f"{time}h", vals.sub(vals.V, axis=0).drop(columns="V")


def human_panels(data, folder):
    for code in ["GSE168710", "GSE232168", "GSE305982", "GSE288312"]:
        subset_study(data, code)
    for unit, frame, minor in macrophage(data, folder):
        yield "GSE168710", unit, frame, ("IFNG", "TNFA"), minor
    yield "GSE232168", "endo", endothelium(data, folder), ("IFNG", "TNFA"), 4
    for unit, frame in ht29(data, folder):
        yield "GSE69639", unit, frame, ("TNFA", "EGF"), 2
    yield "GSE288312", "neutrophil", neutrophil(data, folder), None, 2
    for unit, frame in skin_single(data, folder):
        yield "GSE305982", unit, frame, None, 3
