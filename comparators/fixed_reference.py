"""Exploratory check of reference compression when no treated query is available.

Only training single-stimulus profiles enter the reference estimators. The
predeclared conditional estimator, the original unit transfer and their scores
are not changed. Implementations here are comparison rules only.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analysis.light.donors import training_donors
from analysis.light.studies import split_studies
from analysis.paper import reproduce as paper


def normal_means(samples):
    """Reference-only moment and finite normal-mixture alternatives.

    Columns are independent reference units. A 9-point grid of prior standard
    deviations is scaled by the median nonzero standard error of the mean.
    Mixture weights are estimated by EM. A zero-uncertainty gene retains its
    reference value. The variance estimates are plug-in, not calibrated CIs.
    """
    g, n = samples.shape
    if g < 2 or n < 2:
        raise ValueError("Need replicate reference profiles")
    mean = samples.mean(1)
    var = samples.var(1, ddof=1) / n
    signal = max(0.0, np.mean(mean**2 - var))
    scalar = max(0.0, 1.0 - var.sum() / max(mean @ mean, 1.0e-30))
    weight = np.divide(signal, signal + var, where=signal + var > 0, out=np.ones(g))
    ok = var > 0
    mixture = mean.copy()
    if ok.any():
        # A fixed empirical grid used for every study. No outcome-dependent choice.
        grid = (
            np.median(var[ok])
            * np.array([0.0, 0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 32.0]) ** 2
        )
        total = var[ok, None] + grid
        a = -0.5 * (np.log(total) + mean[ok, None] ** 2 / total)
        likelihood = np.exp(a - a.max(1, keepdims=True))
        pi = np.full(len(grid), 1.0 / len(grid))
        for _ in range(60):
            resp = likelihood * pi
            resp /= resp.sum(1, keepdims=True)
            update = resp.mean(0)
            if np.max(np.abs(update - pi)) < 1.0e-7:
                break
            pi = update
        mixture[ok] = mean[ok] * (resp * (grid / total)).sum(1)
    return {
        "Mean": mean,
        "Zero": np.zeros_like(mean),
        "Median": np.median(samples, axis=1),
        "Moment_scalar": scalar * mean,
        "Moment_gene": weight * mean,
        "Normal_mixture": mixture,
    }


def fixed_asmc(raw, experiment, out):
    z = np.load(paper.CK / "asmc_contrasts.npz", allow_pickle=False)
    q = pd.DataFrame(z["omit_q"], index=z["omit_genes"], columns=["IL13", "IL17A"])
    training, labels = training_donors(raw, q, np.repeat("evaluate", len(q)))
    a, b = (training.loc[:, labels == k].values for k in q)
    first, second = normal_means(a), normal_means(b)
    mid, diff = normal_means((a + b) / 2), normal_means((a - b) / 2)
    preds = {k: -np.stack([first[k], second[k]]) for k in first}
    for k in ["Moment_scalar", "Moment_gene", "Normal_mixture"]:
        preds["Paired_" + k] = -np.stack([mid[k] + diff[k], mid[k] - diff[k]])
    paper.close(preds["Mean"], -q.values.T)
    np.savez_compressed(
        out / "fixed_predictions.npz", genes=q.index.to_numpy(str), **preds
    )
    truth = z["omit"]
    ref = paper.read(experiment / "original/fixed_omissions.tsv")
    units = []
    for name, pr in preds.items():
        mse = np.mean((truth - pr[:, :, None]) ** 2, 1)
        if name == "Mean":
            for j, k in enumerate(q):
                old = ref[ref.omitted == k].set_index("unit").loc[z["ids"], "fixed"]
                paper.close(mse[j], old)
        for j, unit in enumerate(z["ids"]):
            units.append(
                (
                    "ASMC_fixed",
                    unit,
                    unit,
                    "two_directions",
                    name,
                    mse[:, j].mean(),
                    mse[0, j],
                    mse[1, j],
                )
            )
    return units


def fixed_studies(data, experiment):
    lig, m, mat, ev = data
    y = mat.values[ev]
    dev = split_studies(m)
    rows = []
    old = paper.read(experiment / "original/loso_fixed.tsv").set_index("unit")
    for l in lig:
        match = m.ligand.eq(l).values
        # One unit per study and label. All other labels are unused in these rules.
        single = m.study[match]
        if not single.is_unique:
            raise ValueError("Duplicate stimulus in study")
        reserved_models = normal_means(y[:, match & dev])
        for j in np.flatnonzero(match):
            tr = match & m.study.ne(m.study.iloc[j]).values
            full = normal_means(y[:, tr])
            for dataset, models in [
                ("LOSO_fixed", full),
                ("reserve_fixed", reserved_models),
            ]:
                if dataset == "reserve_fixed" and dev[j]:
                    continue
                for name, pred in models.items():
                    mse = paper.mse(y[:, j] - pred)
                    if dataset == "LOSO_fixed" and name == "Mean":
                        paper.close(mse, old.at[m.index[j], "fixed"])
                    rows.append(
                        (
                            dataset,
                            m.index[j],
                            m.study.iloc[j],
                            l,
                            name,
                            mse,
                            np.nan,
                            np.nan,
                        )
                    )
    return rows


@threadpool_limits.wrap(limits=1)
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "experiment", "out", "asmc"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    paper.verify_inputs()
    data = paper.read_archive(args.archive, out)
    units = fixed_asmc(args.asmc, args.experiment, out)
    units.extend(fixed_studies(data, args.experiment))
    df = pd.DataFrame(
        units,
        columns=[
            "panel",
            "unit",
            "cluster",
            "label",
            "method",
            "mse",
            "omit_IL13",
            "omit_IL17A",
        ],
    )
    paper.save(df, out / "unit_scores.tsv")
    rows = []
    for panel, d in df.groupby("panel"):
        val = d.pivot(index="unit", columns="method", values="mse")
        keys = d[d.method == "Mean"].set_index("unit").loc[val.index, "cluster"]
        weights = paper.cluster_weights(keys)
        for method in val.columns:
            a = val[method].values
            b = val.Mean.values
            lo, hi = 100 * np.quantile(
                1 - (weights @ a) / (weights @ b), [0.025, 0.975]
            )
            rows.append(
                [
                    panel,
                    method,
                    len(a),
                    a.mean(),
                    100 * (1 - a.mean() / b.mean()),
                    lo,
                    hi,
                    (a < b).sum(),
                    (a > b).sum(),
                ]
            )
    summary = pd.DataFrame(
        rows,
        columns=[
            "panel",
            "method",
            "n",
            "mse",
            "gain_vs_mean_pct",
            "lo95",
            "hi95",
            "better",
            "worse",
        ],
    )
    print(summary.round(6).to_string(index=False), flush=True)
    paper.save(summary, out / "summary.tsv")
    base = paper.read(args.experiment / "original/fixed_omissions.tsv")
    record = {
        "scope": "post hoc training-only signature variants",
        "query_response_used": False,
        "unchanged_fixed_replay": True,
        "best_possible_scaling_pct": 100
        * (1 - base.projection_bound.mean() / base.fixed.mean()),
    }
    (out / "checks.json").write_text(json.dumps(record, indent=2), encoding="utf8")


if __name__ == "__main__":
    main()
