"""Locked ASMC check. Training inputs exclude all 22 query donors and co-stimulation."""

import numpy as np
import pandas as pd

import pries
from analysis.cohort_figures.archived_math import transform
from analysis.paper import reproduce as paper

COHORT = paper.ANALYSIS / "cohort_figures"
DATA = COHORT / "data"


def training_donors(raw, q, roles):
    expected = paper.read(COHORT / "geo_inputs.tsv").set_index("series")
    if paper.sha(raw) != expected.loc["GSE146374", "sha256"]:
        raise ValueError("Unexpected ASMC raw inputs")
    hashes = paper.read(COHORT / "DOWNLOADS.tsv").set_index("input")
    for name in ("asmc_split.tsv.gz", "asmc_annotation.tsv.gz"):
        if paper.sha(DATA / name) != hashes.loc["data/" + name, "sha256"]:
            raise ValueError("ASMC split or annotation changed")
    meta = pd.read_csv(
        DATA / "asmc_split.tsv.gz", sep="\t", dtype={"donor": str}
    ).set_index("gsm")
    train = meta[meta.role == "training"]
    held = meta[meta.split == "holdout"]
    if (
        len(train) != 135
        or train.donor.nunique() != 45
        or held.donor.nunique() != 22
        or not train.split.eq("train").all()
        or set(train.donor) & set(held.donor)
        or set(train.arm) != {"Vehicle", "IL13", "IL17"}
    ):
        raise ValueError("Invalid donor split")
    # Reuse the release's inference-probe normalization, reading only training wells.
    sig = [well + ".AVG_Signal" for well in train.well]
    det = [well + ".Detection Pval" for well in train.well]
    array = pd.read_csv(
        raw, usecols=["Unnamed: 0", *sig, *det], index_col=0, low_memory=False
    )
    z = np.log2(array[sig].set_axis(train.index, axis=1).clip(lower=1))
    p = array[det].set_axis(train.index, axis=1)
    keep = np.logical_or.reduce(
        [(p[g.index] < 0.01).sum(axis=1) >= 23 for _, g in train.groupby("arm")]
    )
    ann = paper.read(DATA / "asmc_annotation.tsv.gz").set_index("probeID")
    probes = ann.loc[ann.index.intersection(z.index[keep])]
    anchor = probes.index[probes.gene_role == "infer"]
    ref = np.sort(z.loc[anchor].to_numpy(), axis=0).mean(axis=1)
    expr = transform(z, probes, ref).loc[q.index]
    role = (
        probes.drop_duplicates("targetENSG")
        .set_index("targetENSG")
        .loc[q.index, "gene_role"]
    )
    np.testing.assert_array_equal(role, roles)
    pairs = train.reset_index().pivot(index="donor", columns="arm", values="gsm")
    values, labels = [], []
    for arm, label in [("IL13", "IL13"), ("IL17", "IL17A")]:
        contrast = expr[pairs[arm]].values - expr[pairs.Vehicle].values
        paper.close(contrast.mean(1), q[label])
        values.append(contrast)
        labels.extend([label] * contrast.shape[1])
    profiles = pd.DataFrame(np.column_stack(values), index=q.index)
    return profiles, pd.Series(labels, index=profiles.columns)


def donor_results(raw, out):
    z = np.load(paper.CK / "asmc_contrasts.npz", allow_pickle=False)
    d = np.load(paper.DESIGN, allow_pickle=False)
    np.testing.assert_array_equal(d["genes"], z["genes"])
    q = pd.DataFrame(d["Q"], index=d["genes"], columns=d["ligands"])
    ev = d["roles"] == "evaluate"
    ids = z["ids"]
    if q.shape != (7747, 30) or ev.sum() != 3857 or len(set(ids)) != 22:
        raise ValueError("ASMC axes changed")
    profiles, labels = training_donors(raw, q, d["roles"])
    rows, coefficients = [], []
    for arm, targets in [
        ("IL13", ["IL13"]),
        ("IL17", ["IL17A"]),
        ("Combined", ["IL13", "IL17A"]),
    ]:
        query = pd.DataFrame(z[arm][~ev], index=q.index[~ev], columns=ids)
        new = pries.fit_residual_response(q, query, q.index[ev], profiles, labels)
        frozen = [pries.fit_response(q, query[k], q.index[ev]) for k in ids]
        old = {
            key: pd.concat([result[key] for result in frozen], axis=1)
            for key in ("prediction", "coefficients")
        }
        for method, result in [("Ridge", old), ("Residual", new)]:
            w = result["coefficients"]
            response_error = paper.mse(z[arm][ev] - result["prediction"].values)
            recall = [
                paper.rank_credit(q.columns, v, targets)[f"top{len(targets)}"]
                for v in w.values.T
            ]
            metrics = {"mse": response_error, f"recall@{len(targets)}": recall}
            if arm == "Combined":
                for omitted, other in [("IL13", "IL17"), ("IL17A", "IL13")]:
                    # Hold every other term in this same combined fit fixed.
                    prediction = -np.outer(q.loc[ev, omitted], w.loc[omitted])
                    measured = z[other][ev] - z["Combined"][ev]
                    metrics["omit_" + omitted] = paper.mse(measured - prediction)
                metrics["omit_mean"] = (
                    metrics["omit_IL13"] + metrics["omit_IL17A"]
                ) / 2
            for j, donor in enumerate(ids):
                coefficients.append([donor, arm, method, *w.values[:, j]])
                for metric, values in metrics.items():
                    rows.append([donor, arm, method, metric, values[j]])
    table = pd.DataFrame(rows, columns=["unit", "arm", "method", "metric", "score"])
    view = table.pivot(
        index=["arm", "metric", "unit"], columns="method", values="score"
    )
    check = paper.table("F3a_donors").query(
        "method_id=='Ridge' and status=='AVAILABLE'"
    )
    for metric, contrast, col in [
        ("recall@2", "Combined", "recall_at_2"),
        ("mse", "YAB-Y0", "mse"),
        ("omit_mean", "mean_two", "mse"),
        ("omit_IL13", "omit_IL13", "mse"),
        ("omit_IL17A", "omit_IL17A", "mse"),
    ]:
        expected = check[
            (check.contrast == contrast) & (check.metric == col)
        ].set_index("display_id")
        paper.close(
            view.loc[("Combined", metric), "Ridge"].loc[ids], expected.score.loc[ids]
        )
    weights = paper.cluster_weights(ids)
    weights /= weights.sum(1, keepdims=True)
    pairs = []
    for (arm, metric), group in view.groupby(level=["arm", "metric"]):
        group = group.droplevel(["arm", "metric"]).loc[ids]
        delta = group.Residual - group.Ridge
        gain = delta if metric.startswith("recall") else -delta
        pairs.append(
            [
                arm,
                metric,
                len(group),
                group.Ridge.mean(),
                group.Residual.mean(),
                *paper.summary(delta, weights),
                (gain > 0).sum(),
                (gain < 0).sum(),
                (gain == 0).sum(),
            ]
        )
    paired = pd.DataFrame(
        pairs,
        columns=[
            "arm",
            "metric",
            "donors",
            "baseline",
            "residual",
            "change",
            "lo95",
            "hi95",
            "better",
            "worse",
            "equal",
        ],
    )
    paper.save(
        pd.DataFrame(coefficients, columns=["unit", "arm", "method", *q.columns]),
        out / "asmc_coefficients.tsv",
    )
    paper.save(table, out / "donors.tsv")
    paper.save(paired, out / "paired_donors.tsv")
    print(paired.to_string(index=False), flush=True)
    return paired
