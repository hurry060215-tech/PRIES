"""Study-level validation using the frozen PRIES gene and query axes."""

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

import pries
from analysis.paper import reproduce as paper


def split_studies(meta):
    studies = np.unique(meta.study)
    if len(studies) != 599:
        raise ValueError("Expected the locked 599 studies")
    dev = np.random.default_rng(20261218).permutation(studies)[:359]
    train = meta.study.isin(dev).to_numpy()
    if train.sum() != 438:
        raise ValueError("Split mismatch")
    return train


def fold_design(gram, groups, train, test):
    """All entries are cross-products of inference responses only."""
    if np.intersect1d(train, test).size:
        raise ValueError("Training and query units overlap")
    h = groups[train]
    n = h.sum(0)
    if np.any(n == 0):
        raise ValueError("Missing training candidate")
    m = h / n
    g = gram[np.ix_(train, train)]
    b = gram[np.ix_(train, test)]
    q = m.T @ g @ m
    lam = 0.05 * np.diag(q).mean()
    mu = (g.trace() - n @ np.diag(q)) / len(g)
    return g, b, h, m, q, lam, mu


def fit_fold(design):
    """Equivalent training-profile equations for repeated LOSO fits.

    With raw training matrix T and one-hot membership H, M = H / column counts
    and P = I - M H'. The model has Q = T M and R = T P. In profile coordinates
    a = M w + P u, the minimum-norm u is P a and w = H' a. The penalty matrix
    is lambda H H' + mu P. Only training rows occur in these equations.
    """
    g, b, h, m, q, lam, mu = design
    if mu <= 0:
        raise ValueError("Training profiles show no within-ligand variation")
    frozen = np.linalg.solve(q + lam * np.eye(len(q)), m.T @ b)
    raw = g + mu * np.eye(len(g))
    control = cho_solve(cho_factor(raw), b)
    adjusted = raw + (lam * h - mu * m) @ h.T
    enhanced = cho_solve(cho_factor(adjusted), b)
    return {
        "Ridge": (frozen, m @ frozen),
        "Residual": (h.T @ enhanced, enhanced),
        "Profile_ridge": (h.T @ control, control),
    }


def verify_public_fit(matrix, meta, ev, train, test, lig, fit):
    """Check every reserved query and representative LOSO folds via the public solver."""
    profiles = matrix.iloc[:, train]
    labels = meta.ligand.iloc[train]
    q = profiles.T.groupby(labels).mean().T.loc[:, lig]
    query = matrix.iloc[~ev, test]
    res = pries.fit_residual_response(q, query, matrix.index[ev], profiles, labels)
    w, a = fit["Residual"]
    paper.close(res["coefficients"], w)
    paper.close(res["prediction"], profiles.values[ev] @ a)
    paper.close(res["signal_prediction"], q.values[ev] @ w)
    # The 359-study reference differs from that used in the archived LOSO.
    for i, col in enumerate(query):
        frozen = pries.fit_response(q, query[col], matrix.index[ev])
        paper.close(frozen["coefficients"], fit["Ridge"][0][:, i])
        paper.close(frozen["prediction"], profiles.values[ev] @ fit["Ridge"][1][:, i])


def study_results(lig, meta, matrix, ev, out):
    np.testing.assert_array_equal(meta.index, matrix.columns)
    dev = split_studies(meta)
    ids = meta.index.to_numpy(dtype=str)
    labs = meta.ligand.to_numpy()
    groups = (labs[:, None] == np.array(lig)[None, :]).astype(float)
    np.testing.assert_array_equal(groups.sum(1), 1)
    studies = meta.study.to_numpy()
    x, f = matrix.values[~ev], matrix.values[ev]
    gram = x.T @ x
    paper.save(
        meta[["study", "ligand"]].assign(
            unit_id=ids, partition=np.where(dev, "development", "reserved")
        ),
        out / "split.tsv",
    )

    scores = np.load(paper.CK / "loso_scores.npz", allow_pickle=False)
    np.testing.assert_array_equal(scores["units"], ids)
    np.testing.assert_array_equal(scores["ligands"], lig)
    errors = paper.read(paper.CK / "loso_errors.tsv.gz").query("method == 'Ridge'")
    errors = errors.set_index("unit_id", verify_integrity=True).loc[ids, "mse"].values
    results, audits = [], []
    for name in ["reserved", "loso"]:
        if name == "reserved":
            folds = [(np.flatnonzero(dev), np.flatnonzero(~dev))]
        else:
            folds = [
                (np.flatnonzero(studies != s), np.flatnonzero(studies == s))
                for s in np.unique(studies)
            ]
        expected = np.flatnonzero(~dev) if name == "reserved" else np.arange(len(meta))
        np.testing.assert_array_equal(
            np.sort(np.concatenate([te for _, te in folds])), expected
        )
        weights, predictions = {}, {}
        used = set()
        for tr, te in folds:
            if set(studies[tr]) & set(studies[te]):
                raise ValueError("Study overlap")
            design = fold_design(gram, groups, tr, te)
            fits = fit_fold(design)
            # Verify each distinct held-out fold size by a direct, uncompressed fit.
            check = len(te) not in used
            if check:
                verify_public_fit(matrix, meta, ev, tr, te, lig, fits)
                used.add(len(te))
            audits.append(
                [
                    name,
                    studies[te[0]] if name == "loso" else "reserved",
                    len(tr),
                    len(te),
                    *design[-2:],
                    check,
                ]
            )
            for method, (w, a) in fits.items():
                weights.setdefault(method, {})[int(te[0])] = w
                predictions.setdefault(method, {})[int(te[0])] = f[:, tr] @ a
        order = [int(te[0]) for _, te in folds]
        idx = np.argsort(np.concatenate([te for _, te in folds]))
        w_all = {
            k: np.column_stack([v[o] for o in order])[:, idx].T
            for k, v in weights.items()
        }
        if name == "loso":
            paper.close(w_all["Ridge"], scores["Ridge"])
            w_all["CytoSig-z"] = scores["CytoSig-z"]
        np.savez(
            out / (name + "_coefficients.npz"),
            units=ids[expected],
            ligands=lig,
            **w_all,
        )
        for method, w in w_all.items():
            loss = np.full(len(expected), np.nan)
            if method in predictions:
                pred = np.column_stack([predictions[method][o] for o in order])[:, idx]
                loss = paper.mse(pred - f[:, expected])
                if name == "loso" and method == "Ridge":
                    paper.close(loss, errors)
            for i, j in enumerate(expected):
                ranks = paper.rank_credit(lig, w[i], [labs[j]])
                results.append(
                    [
                        name,
                        ids[j],
                        studies[j],
                        labs[j],
                        method,
                        loss[i],
                        ranks["top1"],
                        ranks["top3"],
                        ranks["mrr"],
                    ]
                )
        frame = pd.DataFrame(
            results,
            columns=[
                "panel",
                "unit",
                "study",
                "ligand",
                "method",
                "mse",
                "top1",
                "top3",
                "mrr",
            ],
        )
        print(
            name,
            frame[frame.panel == name]
            .groupby("method")[["mse", "top1", "top3", "mrr"]]
            .mean(),
            sep="\n",
            flush=True,
        )
    paper.save(
        pd.DataFrame(
            audits,
            columns=[
                "panel",
                "test_set",
                "n_train",
                "n_test",
                "lambda",
                "mu",
                "direct_check",
            ],
        ),
        out / "folds.tsv",
    )
    paper.save(frame, out / "queries.tsv")
    return frame


def summarize(frame, out):
    results = []
    for panel, df in frame.groupby("panel"):
        axis = df[df.method == "Residual"].set_index("unit", verify_integrity=True)
        w = paper.cluster_weights(axis.study)
        micro = w / w.sum(1, keepdims=True)
        indicator = pd.get_dummies(axis.ligand, dtype=float).to_numpy()
        n = w @ indicator
        ok = (n > 0).all(1)
        macro = ((1 / n[ok]) @ indicator.T) * w[ok] / indicator.shape[1]
        for comp, other in df[df.method != "Residual"].groupby("method"):
            b = other.set_index("unit", verify_integrity=True).loc[axis.index]
            for metric in ("mse", "top1", "top3", "mrr"):
                a0, b0 = axis[metric], b[metric]
                if b0.isna().all():
                    continue
                if not np.isfinite([a0, b0]).all():
                    raise ValueError("Incomplete scores")
                for mode, wt in [("query", micro), ("ligand", macro)]:
                    if mode == "query":
                        a1, b1 = a0, b0
                    else:
                        a1 = a0.groupby(axis.ligand).mean()
                        b1 = b0.groupby(axis.ligand).mean()
                    delta = a1 - b1
                    lo, hi = np.quantile(wt @ (a0 - b0).to_numpy(), [0.025, 0.975])
                    gain = -delta if metric == "mse" else delta
                    results.append(
                        [
                            panel,
                            mode,
                            metric,
                            comp,
                            len(axis),
                            axis.study.nunique(),
                            b1.mean(),
                            a1.mean(),
                            delta.mean(),
                            lo,
                            hi,
                            (gain > 0).sum(),
                            (gain < 0).sum(),
                            (gain == 0).sum(),
                            len(wt),
                        ]
                    )
    diff = pd.DataFrame(
        results,
        columns=[
            "panel",
            "weighting",
            "metric",
            "comparator",
            "queries",
            "studies",
            "baseline",
            "residual",
            "change",
            "lo95",
            "hi95",
            "better",
            "worse",
            "equal",
            "draws",
        ],
    )
    paper.save(diff, out / "paired_studies.tsv")
    ligand = frame.groupby(["panel", "ligand", "method"])[
        ["mse", "top1", "top3", "mrr"]
    ].mean()
    ligand["queries"] = frame.groupby(["panel", "ligand", "method"]).size()
    paper.save(ligand.reset_index(), out / "by_ligand.tsv")
    return diff
