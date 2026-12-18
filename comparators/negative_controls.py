"""Post-fit specificity controls and direct MSE accounting. No model selection."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import pries
from analysis.contrast.bench import fit_panel
from analysis.contrast.donors import PAIR, held_panel, training_cv
from analysis.contrast.extension_data import landmark_cpm
from analysis.contrast.external import check_coverage
from analysis.contrast.skin import libraries
from analysis.contrast.studies import context_ids
from analysis.light.studies import split_studies
from analysis.paper import reproduce as paper

SEED = 20261218


def shuffle_labels(data, out):
    lig, meta, t, e = data
    dev = split_studies(meta)
    train, queries = t.loc[:, dev], t.loc[~e, ~dev]
    labels = meta.ligand[dev]
    blocks = context_ids(meta)[dev]
    indices = blocks.groupby(blocks).indices
    lookup = {}
    for idx in indices.values():
        lookup.setdefault(len(idx), []).append(idx)
    records = []
    for seed in [None, *range(SEED, SEED + 100)]:
        perm = labels.copy()
        if seed is not None:
            rng = np.random.default_rng(seed)
            for groups in lookup.values():
                for dst, j in zip(groups, rng.permutation(len(groups))):
                    perm.iloc[dst] = labels.iloc[rng.permutation(groups[j])].to_numpy()
            np.testing.assert_array_equal(
                perm.value_counts().sort_index(), labels.value_counts().sort_index()
            )
        model = pries.prepare_contrast_model(
            train, perm, queries.index, t.index[e], blocks=blocks, candidate_order=lig
        )
        fit = model.predict(queries)
        mse = paper.mse(fit.prediction.values - t.loc[e, ~dev].values)
        actual = meta.ligand[~dev].to_numpy()
        values = np.array(
            [
                [v["top1"], v["top3"], v["mrr"]]
                for v in [
                    paper.rank_credit(lig, w, [k])
                    for w, k in zip(fit.coefficients.values.T, actual)
                ]
            ]
        )
        records.append(
            (
                "actual" if seed is None else "shuffled",
                seed,
                mse.mean(),
                *values.mean(0),
            )
        )
        if len(records) % 25 == 0:
            print("label controls", len(records) - 1, flush=True)
    table = pd.DataFrame(
        records, columns=["mapping", "seed", "mse", "top1", "top3", "mrr"]
    )
    paper.save(table, out / "label_controls.tsv")
    print(table.groupby("mapping")[["mse", "top1", "top3", "mrr"]].mean().to_string())


def projection_error(y, pred, perm):
    error = pred - y
    mean = np.mean(error.mean(1) ** 2)
    within = np.mean((error - error.mean(1, keepdims=True)) ** 2)
    total = np.mean(error**2)
    paper.close(total, mean + within)
    v = np.mean((y - y.mean(1, keepdims=True)) ** 2)
    chance = (
        np.mean(y * y) + np.mean(pred * pred) - 2 * np.mean(y.mean(1) * pred.mean(1))
    )
    # The same donor permutation is used for both directions of an omission.
    cross = y.T @ pred / len(y)
    draws = (
        np.mean(y * y)
        + np.mean(pred * pred)
        - 2 * cross[np.arange(len(perm[0]))[None, :], perm].mean(1)
    )
    return np.array([total, mean, within, v, chance]), draws


def paired_controls(data, raw, prior, folder, out):
    rows = []
    permutations = []
    swapped = []
    rng = np.random.default_rng(SEED)

    def append(tag, arm, fold, model, y, pred, perms, ids):
        terms, draws = projection_error(y, pred, perms)
        rows.append([tag, arm, fold, model, len(ids), *terms])
        permutations.append((tag, arm, fold, model, len(ids), draws))

    for tag, parts in [
        ("ASMC22", [(0, held_panel(raw))]),
        ("ASMC45_CV", training_cv(raw, prior)),
    ]:
        for fold, (train, labels, groups, pv, ev, order, y) in parts:
            ids = y["Combined"].columns
            query = y["Combined"].loc[~ev]
            scores, aux = fit_panel(
                train, labels, groups, query, train.index[ev], order, pv
            )
            truth = y["Combined"].values[ev]
            perm = np.stack([rng.permutation(len(ids)) for _ in range(2000)])
            for method in [
                "Frozen",
                "Residual",
                "Contrast",
                "Profile",
                "Scaled_profile_PRESS",
            ]:
                append(
                    tag,
                    "combined",
                    fold,
                    method,
                    truth,
                    scores[method].prediction,
                    perm,
                    ids,
                )
            for method in ["Frozen", "Residual", "Contrast"]:
                pred = []
                measured = []
                for k, peer in zip(PAIR, ["IL17", "IL13"]):
                    measured.append(y[peer].values[ev] - truth)
                    if method == "Contrast":
                        pred.append(aux["fit"].omission(k).values)
                    else:
                        q = aux["q"][:, order.get_loc(k)]
                        pred.append(
                            -np.outer(q, scores[method].weights[order.get_loc(k)])
                        )
                obs = np.vstack(measured)
                estimated = np.vstack(pred)
                append(tag, "omission", fold, method, obs, estimated, perm, ids)
                true_error = paper.mse(obs - estimated)
                wrong_error = paper.mse(obs - np.vstack(pred[::-1]))
                for j, unit in enumerate(ids):
                    swapped.append(
                        [
                            tag,
                            unit,
                            method,
                            true_error[j],
                            wrong_error[j],
                            wrong_error[j] - true_error[j],
                        ]
                    )
    lig, meta, matrix, ev = data
    counts, groups, _ = libraries(folder)
    ctrl = groups.index[groups == "control"]
    cpm = landmark_cpm(counts, data)
    log = np.log2(1 + cpm.loc[counts.loc[cpm.index, ctrl].mean(1) >= 10])
    diff = log.sub(log[ctrl].mean(1), axis=0)
    i, e = check_coverage(diff.index, matrix, ev)
    for k in sorted(set(groups) - {"control"}):
        ids = groups.index[groups == k]
        scores, _ = fit_panel(
            matrix.loc[i.append(e)],
            meta.ligand,
            context_ids(meta),
            diff.loc[i, ids],
            e,
            lig,
        )
        perm = np.stack([rng.permutation(len(ids)) for _ in range(2000)])
        for method in [
            "Frozen",
            "Residual",
            "Contrast",
            "Profile",
            "Scaled_profile_PRESS",
        ]:
            append(
                "GSE255828",
                k,
                0,
                method,
                diff.loc[e, ids].values,
                scores[method].prediction,
                perm,
                ids,
            )
    frame = pd.DataFrame(
        rows,
        columns=[
            "panel",
            "task",
            "fold",
            "method",
            "n",
            "mse",
            "mean_component",
            "within_component",
            "observed_variance",
            "random_matching_mean_mse",
        ],
    )
    paper.save(frame, out / "conditional_decomposition.tsv")
    stats = []
    for (tag, task, method), block in frame.groupby(["panel", "task", "method"]):
        obs = np.average(block.mse, weights=block.n)
        values = [
            v for a, b, _, d, n, v in permutations if (a, b, d) == (tag, task, method)
        ]
        distribution = np.average(np.row_stack(values), axis=0, weights=block.n)
        mean = np.average(block.mean_component, weights=block.n)
        within = np.average(block.within_component, weights=block.n)
        variance = np.average(block.observed_variance, weights=block.n)
        stats.append(
            (
                tag,
                task,
                method,
                block.n.sum(),
                obs,
                mean,
                within,
                variance,
                1 - within / variance,
                np.average(block.random_matching_mean_mse, weights=block.n),
                int((distribution <= obs).sum()),
                *np.percentile(distribution, [2.5, 97.5]),
            )
        )
    table = pd.DataFrame(
        stats,
        columns=[
            "panel",
            "task",
            "method",
            "n",
            "mse",
            "mean_component",
            "within_component",
            "observed_variance",
            "within_r2",
            "uniform_rematching_expectation",
            "as_good_or_better_of_2000",
            "q025_rematched",
            "q975_rematched",
        ],
    )
    paper.save(table, out / "specificity.tsv")
    swaps = pd.DataFrame(
        swapped,
        columns=["panel", "unit", "method", "correct", "reversed", "difference"],
    )
    paper.save(swaps, out / "swap.tsv")
    print(table[table.panel != "GSE255828"].round(5).to_string(index=False))
    print(
        swaps.groupby(["panel", "method"])[["correct", "reversed"]].mean().to_string()
    )


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("out", "archive", "asmc", "prior", "inputs"):
        p.add_argument("--" + k, type=Path, required=True)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    paper.verify_inputs()
    data = paper.read_archive(args.archive, out)
    paired_controls(data, args.asmc, args.prior, args.inputs, out)
    shuffle_labels(data, out)
    (out / "checks.json").write_text(
        json.dumps(
            {
                "development_labels_randomized": 100,
                "rematching_draws": 2000,
                "seed": SEED,
                "model_selection": False,
            },
            indent=2,
        ),
        encoding="utf8",
    )


if __name__ == "__main__":
    main()
