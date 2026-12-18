"""Study-disjoint development grids for supervised and kernel reference controls."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.svm import SVC
from threadpoolctl import threadpool_limits

from analysis.contrast.bench import Scores, error_rows, fit_panel, method_summary
from analysis.contrast.studies import context_ids
from analysis.light.studies import split_studies
from analysis.paper import reproduce as paper


def folds(meta):
    y = meta.ligand.to_numpy()
    studies = meta.study.to_numpy()
    for n in [5, 4, 3]:
        splitter = StratifiedGroupKFold(n_splits=n, shuffle=True, random_state=20261218)
        split = list(splitter.split(y, y, groups=studies))
        if all(set(y[tr]) == set(y) for tr, _ in split):
            return [(meta.index[a], meta.index[b]) for a, b in split]
    raise ValueError("Missing training candidate")


def alternatives(x, f, y, h, wanted=None):
    """All hyperparameter choices receive the same inference-only inputs."""
    nx = np.linalg.norm(x, axis=0)
    ny = np.linalg.norm(y, axis=0)
    if np.any(nx == 0) or np.any(ny == 0):
        raise ValueError("Undefined cosine")
    dot = (x / nx).T @ (x / nx)
    cross = (x / nx).T @ (y / ny)
    for kernel, gamma in [
        ("linear", None),
        ("rbf0.5", 0.5),
        ("rbf2", 2.0),
        ("rbf8", 8.0),
    ]:
        train = dot if gamma is None else np.exp(-gamma * (1 - dot))
        query = cross if gamma is None else np.exp(-gamma * (1 - cross))
        for lam in (0.01, 0.05, 0.25, 1.0, 4.0, 16.0):
            key = f"KRR_{kernel}_{lam}"
            if wanted is not None and key not in wanted:
                continue
            a = cho_solve(cho_factor(train + lam * np.eye(len(nx))), query)
            yield key, Scores(h.T @ a, (f / nx) @ a * ny)
        for cost in (0.1, 1.0, 10.0, 100.0):
            for weighted in (False, True):
                key = f"SVC_{kernel}_{cost}_{'balanced' if weighted else 'plain'}"
                if wanted is not None and key not in wanted:
                    continue
                clf = SVC(
                    kernel="precomputed",
                    C=cost,
                    class_weight="balanced" if weighted else None,
                    decision_function_shape="ovr",
                    break_ties=True,
                )
                clf.fit(train, h.argmax(1))
                np.testing.assert_array_equal(clf.classes_, np.arange(h.shape[1]))
                yield key, Scores(clf.decision_function(query.T).T, None)
    for lam in (0.01, 0.05, 0.25, 1.0, 4.0, 16.0):
        key = f"KRR_raw_{lam}"
        if wanted is not None and key not in wanted:
            continue
        gram = x.T @ x
        a = cho_solve(
            cho_factor(gram + np.eye(len(nx)) * lam * np.diag(gram).mean()), x.T @ y
        )
        yield key, Scores(h.T @ a, f @ a)


def matrices(data, tr, te):
    lig, m, t, ev = data
    if set(m.loc[tr, "study"]) & set(m.loc[te, "study"]):
        raise ValueError("Study leakage")
    h = (m.loc[tr, "ligand"].to_numpy()[:, None] == np.array(lig)).astype(float)
    return t.loc[~ev, tr].values, t.loc[ev, tr].values, t.loc[~ev, te].values, h


def select(data, train):
    lig, meta, t, ev = data
    rows = []
    for i, (tr, te) in enumerate(folds(meta.loc[train])):
        truth = t.loc[ev, te].values
        target = meta.loc[te, "ligand"].values[:, None] == np.array(lig)
        for key, scores in alternatives(*matrices(data, tr, te)):
            w = scores.weights.T
            value = w[target][:, None]
            above = (w > value).sum(1)
            tied = (w == value).sum(1)
            top1 = np.where(above == 0, 1 / tied, 0.0)
            # Mean reciprocal rank across tied positions.
            harmonic = np.r_[0.0, np.cumsum(1 / np.arange(1, len(lig) + 1))]
            rr = (harmonic[above + tied] - harmonic[above]) / tied
            loss = (
                paper.mse(scores.prediction - truth).sum()
                if scores.prediction is not None
                else np.nan
            )
            rows.append((i, key, top1.sum(), rr.sum(), loss, len(te)))
    grid = pd.DataFrame(rows, columns=["fold", "key", "top1", "mrr", "mse", "n"])
    agg = grid.groupby("key")[["top1", "mrr", "mse", "n"]].sum(min_count=1)
    if not agg.n.eq(len(train)).all():
        raise ValueError("Incomplete inner CV")
    avg = agg.drop(columns="n").div(agg.n, axis=0)
    krr = avg.loc[avg.index.str.startswith("KRR_")]
    svc = avg.loc[avg.index.str.startswith("SVC_")]
    best = lambda x: x.sort_values(
        ["top1", "mrr"], ascending=False, kind="stable"
    ).index[0]
    return {
        "KRR_for_mse": krr.sort_values(["mse", "top1"], ascending=[True, False]).index[
            0
        ],
        "KRR_for_ranking": best(krr),
        "SVC_for_ranking": best(svc),
    }, avg.reset_index()


def run(data, out):
    lig, m, t, ev = data
    dev = split_studies(m)
    pairs = [(m.index[dev], m.index[~dev]), *folds(m)]
    rows = []
    choices = []
    grids = []
    for i, (tr, te) in enumerate(pairs):
        tag = "reserve" if i == 0 else "nested_study"
        chosen, grid = select(data, tr)
        grids.append(grid.assign(outer=i))
        choices.extend([(tag, i, k, v) for k, v in chosen.items()])
        selected = dict(
            alternatives(*matrices(data, tr, te), wanted=set(chosen.values()))
        )
        scores, _ = fit_panel(
            t.loc[:, tr],
            m.loc[tr, "ligand"],
            context_ids(m.loc[tr]),
            t.loc[~ev, te],
            t.index[ev],
            lig,
        )
        scores.update({label: selected[name] for label, name in chosen.items()})
        result = error_rows(
            scores,
            [[k] for k in m.loc[te, "ligand"]],
            t.loc[ev, te].values,
            lig,
            te,
            m.loc[te, "study"].values,
            tag,
        )
        rows.append(result.assign(fold=i))
        print("completed nested split", i, chosen, flush=True)
    frame = pd.concat(rows, ignore_index=True)
    if not frame[frame.method == "Contrast"].groupby("panel").size().to_dict() == {
        "reserve": 298,
        "nested_study": 736,
    }:
        raise ValueError("Lost outer-fold predictions")
    paper.save(frame, out / "queries.tsv")
    paper.save(pd.concat(grids, ignore_index=True), out / "inner_scores.tsv")
    paper.save(
        pd.DataFrame(choices, columns=["panel", "fold", "selector", "setting"]),
        out / "selected.tsv",
    )
    paired = method_summary(frame, ["mse", "top1", "top3", "mrr"])
    paper.save(paired, out / "paired.tsv")
    summary = frame.groupby(["panel", "method"])[["mse", "top1", "top3", "mrr"]].mean()
    paper.save(summary.reset_index(), out / "summary.tsv")
    print(summary.round(5).to_string())


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--archive", required=True, type=Path)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    paper.verify_inputs()
    run(paper.read_archive(args.archive, out), out)
    (out / "checks.json").write_text(
        json.dumps(
            {
                "seed": 20261218,
                "krr_candidates": 30,
                "svc_candidates": 32,
                "query_conditioned": True,
                "tuning": "training studies only",
                "scope": "controls only, no retuning of PRIES",
            },
            indent=2,
        ),
        encoding="utf8",
    )


if __name__ == "__main__":
    main()
