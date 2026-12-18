"""Regenerate the held-out airway results with one GEO file and existing study locks.

Reconstruct 90 reference profiles from the 45 training donors. The archived
candidate prior columns, gene split and 22-donor contrasts come from the pinned
cohort checkpoints. Only the fitting genes of the combined exposures enter the fit.
"""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]

from analysis.contrast.bench import fit_panel
from analysis.contrast.donors import held_panel, PAIR
from analysis.contrast.sources import fetch_simple, rows
from analysis.paper import reproduce as paper
from pries import transfer_response


def run(asmc, out, fetch=False):
    if out.exists():
        raise FileExistsError(f"Use a new output directory: {out}")
    paper.verify_inputs()
    rec = next(
        x
        for x in rows(ROOT / "analysis/cohort_figures/geo_inputs.tsv")
        if x["series"] == "GSE146374"
    )
    fetch_simple(rec["url"], asmc, rec["sha256"], fetch)
    train, labels, blocks, priors, ev, candidates, responses = held_panel(asmc)
    split = train.index[ev]
    query = responses["Combined"].loc[~ev]
    assert query.shape == (3890, 22) and len(split) == 3857 and len(candidates) == 30
    fixed_means = train.T.groupby(labels).mean().T
    fixed = {
        k: transfer_response(
            fixed_means, pd.Series({a: -float(k == a) for a in PAIR}), split
        )["prediction"].values
        for k in PAIR
    }
    scores, aux = fit_panel(
        train, labels, blocks, query, split, candidates, priors=priors
    )
    fit = aux["fit"]
    pred = {k: fit.intervene(k, mode="parallel", applied=True) for k in PAIR}
    close = {k: fit.intervene(k, mode="channel") for k in PAIR}
    # No single-stimulus expression from the holdout donors was used above.
    truth = responses["Combined"].loc[split, query.columns]
    observed = {
        k: responses[other].loc[split, query.columns] - truth
        for k, other in zip(PAIR, ("IL17", "IL13"))
    }

    def mse(p, y):
        return ((np.asarray(p) - np.asarray(y)) ** 2).mean(axis=0)

    donors = pd.DataFrame(index=query.columns)
    for label, key in (("mean", "Frozen"), ("pries", "Contrast")):
        score = scores[key]
        donors[label + "_combined"] = mse(score.prediction, truth)
        donors[label + "_recall2"] = [
            paper.rank_credit(candidates, w, PAIR)["top2"] for w in score.weights.T
        ]
        for k in PAIR:
            j = candidates.get_loc(k)
            change = (
                pred[k]
                if label == "pries"
                else -np.outer(aux["q"][:, j], score.weights[j])
            )
            donors[label + "_omit_" + k] = mse(change, observed[k])
        donors[label + "_omission"] = donors[[label + "_omit_" + k for k in PAIR]].mean(
            axis=1
        )
    donors["zero_omission"] = np.mean([mse(0, observed[k]) for k in PAIR], axis=0)
    donors["fixed_omission"] = np.mean(
        [mse(fixed[k][:, None], observed[k]) for k in PAIR], axis=0
    )
    donors["closure_omission"] = np.mean(
        [mse(close[k], observed[k]) for k in PAIR], axis=0
    )
    expected = (
        paper.read(HERE / "expected/T1_paired_readouts.tsv")
        .query("evaluation=='Holdout'")
        .set_index("endpoint")
    )
    summary = []
    for key, title in (
        ("combined", "Combined MSE"),
        ("recall2", "Recall@2"),
        ("omit_IL13", "Omit IL-13"),
        ("omit_IL17A", "Omit IL-17A"),
        ("omission", "Mean omission"),
    ):
        a = donors["mean_" + key]
        b = donors["pries_" + key]
        hit = b > a if key == "recall2" else b < a
        row = [a.mean(), b.mean(), (b - a).mean(), hit.sum()]
        paper.close(
            row,
            expected.loc[title, ["baseline", "pries", "delta", "better"]].astype(float),
        )
        summary.append(
            [
                title,
                *row,
                100 * (1 - b.mean() / a.mean()) if key != "recall2" else np.nan,
            ]
        )
    out.mkdir(parents=True, exist_ok=False)
    df = pd.DataFrame(
        summary,
        columns=[
            "endpoint",
            "mean_ridge",
            "pries",
            "paired_difference",
            "better",
            "mse_reduction_pct",
        ],
    )
    paper.save(df, out / "airway.tsv")
    paper.save(donors.rename_axis("unit").reset_index(), out / "donors.tsv")
    aux["model"].save(out / "PRIES_ASMC_45.npz")
    query.iloc[:, [0]].to_csv(out / "query.tsv", index_label="gene", sep="\t")
    fit.prediction.to_csv(out / "combined.tsv", index_label="gene", sep="\t")
    fit.coefficients.to_csv(out / "weights.tsv", index_label="stimulus", sep="\t")
    for k in PAIR:
        pred[k].to_csv(out / ("omit_" + k + ".tsv"), index_label="gene", sep="\t")
    print(df.to_string(index=False, na_rep="--"))
    print(
        "Recall is a fraction. Differences use PRIES minus mean ridge. MSE reduction is a percent."
    )
    print(
        "Fixed reference, closure and parallel omission MSE:",
        donors[["fixed_omission", "closure_omission", "pries_omission"]]
        .mean()
        .round(8)
        .tolist(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--asmc",
        type=Path,
        default=ROOT / "inputs/geo_cohort/GSE146374_RawExpData_67Indivs.csv.gz",
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Fetch the missing GEO input and verify its SHA256",
    )
    a = parser.parse_args()
    with threadpool_limits(limits=1):
        run(a.asmc.resolve(), a.out.resolve(), a.fetch)
