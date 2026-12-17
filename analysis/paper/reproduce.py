"""Numerical reproduction for the current PRIES figures. See README.md for inputs."""

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

for variable in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from sklearn.linear_model import ElasticNet, Lasso

import pries

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parent
DATA = HERE / "data"
CK = HERE / "checkpoints"
DESIGN = ANALYSIS / "cohort_figures" / "data" / "asmc30_design.npz"
SEED = 20261209


def read(f):
    return pd.read_csv(f, sep="\t", float_precision="round_trip")


def table(name):
    return read(DATA / (name + ".tsv"))


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", lineterminator="\n")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def verify_inputs():
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf8").splitlines():
        expected, path = line.split("  ", 1)
        if sha(ANALYSIS / path) != expected:
            raise ValueError(f"Checksum mismatch: {path}")


def close(x, y):
    np.testing.assert_allclose(
        np.asarray(x, float), np.asarray(y, float), rtol=0, atol=1e-10, equal_nan=True
    )


def rank_credit(names, scores, targets):
    """Tie-averaged signed ranks. Multi-target metrics average the target credits."""
    names = pd.Index(names)
    x = np.asarray(scores, float)
    if (
        not names.is_unique
        or names.hasnans
        or x.shape != (len(names),)
        or not np.isfinite(x).all()
    ):
        raise ValueError("Invalid score axis, IDs or scores")
    if (
        not len(targets)
        or len(set(targets)) != len(targets)
        or not set(targets).issubset(names)
    ):
        raise ValueError("Invalid target IDs")
    rows = []
    for k in targets:
        s = x[names.get_loc(k)]
        lo = 1 + int((x > s).sum())
        hi = lo + int((x == s).sum()) - 1
        positions = np.arange(lo, hi + 1)
        rows.append(
            [np.mean(positions <= cutoff) for cutoff in range(1, 11)]
            + [np.mean(1.0 / positions), positions.mean()]
        )
    value = np.mean(rows, axis=0)
    result = {f"top{k}": value[k - 1] for k in range(1, 11)}
    result["mrr"] = value[10]
    n, b = len(x), len(targets)
    result["auroc"] = 1 - (value[11] - (b + 1) / 2) / (n - b) if n > b else np.nan
    return result


def cluster_weights(keys):
    """Resample whole clusters, retaining all corresponding rows."""
    groups, ids = np.unique(np.array(keys, dtype=str), return_inverse=True)
    n = len(groups)
    draws = np.random.default_rng(SEED).integers(0, n, size=(2000, n))
    return np.array([np.bincount(a, minlength=n) for a in draws], float)[:, ids]


def summary(a, w):
    x = np.asarray(a, float)
    return [x.mean(), *np.quantile(w @ x, [0.025, 0.975])]


def projection(f, y):
    """Post-hoc orthogonal projection on evaluation genes only."""
    u, s, _ = np.linalg.svd(f, full_matrices=False)
    rank = int((s > max(f.shape) * np.finfo(float).eps * s[0]).sum())
    b = u[:, :rank]
    return b @ (b.T @ y), rank


def mse(a):
    return np.mean(np.square(a), axis=0)


def gain_terms(f, y, old, new, selected):
    """Signed symmetric allocation of a prediction gain to two candidate groups."""
    start, end = f @ old, f @ new
    applied = f[:, selected] @ (new[selected] - old[selected])
    scale = 2 * y - start - end
    parts = np.stack(
        [np.mean(v * scale, axis=0) for v in (applied, end - start - applied)]
    )
    close(parts.sum(0), mse(y - start) - mse(y - end))
    return parts


def report_gain(out, cohort, ids, parts):
    expected = table("FigS2f_group_accounting").set_index(["cohort", "block"])
    for key, values in zip(["Applied", "Other"], parts):
        close(values.mean(), expected.loc[(cohort, key), "mse"])
    save(
        pd.DataFrame({"unit": ids, "applied": parts[0], "remaining": parts[1]}),
        out / (cohort.lower() + "_gain.tsv"),
    )


def cosine(a, b):
    denom = np.linalg.norm(a, axis=0) * np.linalg.norm(b, axis=0)
    return np.divide(
        np.sum(a * b, axis=0), denom, out=np.full_like(denom, np.nan), where=denom > 0
    )


def profiles(q, query, mask, prior):
    """Reproduce the frozen ASMC30 fits with only inference genes visible."""
    x = q.values[~mask]
    genes = q.index[mask]
    y = query.to_numpy()
    gram = x.T @ x
    rhs = x.T @ y
    ind = rhs / np.diag(gram)[:, None]
    tri = np.linalg.cholesky(
        gram + 0.05 * np.trace(gram) / len(gram) * np.eye(len(gram))
    ).T
    z = (y - y.mean(0)) / y.std(0)
    scores = {
        "Indep_OLS": ind,
        "Indep_Q_sum": np.maximum(0, ind),
        "Full_PICN": np.stack(
            [nnls(tri, v)[0] for v in np.linalg.solve(tri.T, rhs).T], axis=1
        ),
        "NicheNet_v2": prior.T @ z / len(y),
    }
    for name, method in [("Ridge", "ridge"), ("Joint_OLS", "ols")]:
        scores[name] = np.stack(
            [
                pries.fit_response(q, query[col], genes, method=method)[
                    "coefficients"
                ].to_numpy()
                for col in query
            ],
            axis=1,
        )
    for key, model, penalty in [
        ("LASSO", Lasso, 0.002),
        ("ElasticNet", ElasticNet, 0.004),
    ]:
        scores[key] = np.stack(
            [
                model(alpha=penalty, fit_intercept=False, max_iter=3000).fit(x, v).coef_
                for v in y.T
            ],
            axis=1,
        )
    scores["Zero"] = np.zeros_like(ind)
    return scores


def fixed_omissions(z, out):
    q = pd.DataFrame(z["omit_q"], index=z["omit_genes"], columns=["IL13", "IL17A"])
    if q.shape != (4470, 2):
        raise ValueError("Wrong fixed-reference gene axis")
    targets = z["omit"]
    rows = []
    for k, name in enumerate(q.columns):
        beta = pd.Series([0.0, 0.0], index=q.columns)
        beta[name] = -1.0
        p = pries.transfer_response(q, beta, q.index)["prediction"].to_numpy()[:, None]
        a = targets[k]
        zero, fixed = mse(a), mse(a - p)
        oracle = zero - np.square(p.T @ a).ravel() / np.sum(p * p) / len(q)
        ref = table("Fig1d_4470").set_index("omitted").loc[name]
        close(
            [zero.mean(), fixed.mean(), oracle.mean()],
            ref[["zero", "observed_MSE", "perpendicular"]],
        )
        rows.extend(zip(z["ids"], [name] * len(z["ids"]), zero, fixed, oracle))
    per = pd.DataFrame(
        rows, columns=["unit", "omitted", "zero", "fixed", "projection_bound"]
    )
    means = per.groupby("unit")[["zero", "fixed"]].mean()
    reduction = 100 * (1 - means.fixed.mean() / means.zero.mean())
    ref = table("F1c_g_summary").query("direction=='both' and baseline=='zero'").iloc[0]
    close(reduction, ref.relative_pct)
    save(per, out / "fixed_omissions.tsv")
    for name, sign in [("mean", 1), ("direction", -1)]:
        axis = (targets[0] + sign * targets[1]) / 2
        pred = -(q.values[:, 0:1] + sign * q.values[:, 1:2]) / 2
        exp = (
            table("S2_omission_error_axes")
            .set_index(["part", "display_id"])
            .loc[name]
            .loc[z["ids"]]
        )
        close(mse(axis), exp.zero)
        close(mse(axis - pred), exp.fixed)
    return reduction


def asmc(out):
    z = np.load(CK / "asmc_contrasts.npz", allow_pickle=False)
    design = np.load(DESIGN, allow_pickle=False)
    np.testing.assert_array_equal(z["genes"], design["genes"])
    ids, lig = z["ids"], design["ligands"]
    mask = design["roles"] == "evaluate"
    q = pd.DataFrame(design["Q"], index=z["genes"], columns=lig)
    if (
        mask.sum() != 3857
        or (~mask).sum() != 3890
        or len(set(ids)) != 22
        or q.shape != (7747, 30)
    ):
        raise ValueError("Invalid ASMC axes")
    if not np.array_equal(lig[:2], ["IL13", "IL17A"]):
        raise ValueError("Treatment order")
    fixed = fixed_omissions(z, out)
    coefficients = []
    arm_errors = []
    for arm, targets in [
        ("IL13", ["IL13"]),
        ("IL17", ["IL17A"]),
        ("Combined", list(lig[:2])),
    ]:
        query = pd.DataFrame(z[arm][~mask], index=q.index[~mask], columns=ids)
        models = profiles(q, query, mask, design["nichenet"])
        for method, w in models.items():
            for j, person in enumerate(ids):
                coefficients.append([person, arm, method, *w[:, j]])
            recall = (
                [rank_credit(lig, b, targets)["top" + str(len(targets))] for b in w.T]
                if method != "Zero"
                else [np.nan] * len(ids)
            )
            err = (
                mse(z[arm][mask] - q.values[mask] @ w)
                if method != "NicheNet_v2"
                else [np.nan] * len(ids)
            )
            arm_errors.extend(
                zip(ids, [arm] * len(ids), [method] * len(ids), err, recall)
            )
    save(
        pd.DataFrame(coefficients, columns=["unit", "arm", "method", *lig]),
        out / "asmc_coefficients.tsv",
    )
    arm_errors = pd.DataFrame(
        arm_errors, columns=["unit", "arm", "method", "mse", "recall_at_k"]
    )
    save(arm_errors, out / "asmc_arms.tsv")
    observed = arm_errors.groupby(["arm", "method"])[["mse", "recall_at_k"]].mean()
    expected = (
        table("S2_arms").query("arm != 'All_3_arms'").set_index(["arm", "method"])
    )
    close(observed.loc[expected.index], expected[["mean_mse", "recall_at_k"]])
    a, b, y = (z[k][mask] for k in ["IL13", "IL17", "Combined"])
    inc_a, inc_b = y - b, y - a
    h = y - a - b
    close(inc_a, a + h)
    close(inc_b, b + h)
    order = table("F3d_e_geometry").set_index("display_id").loc[ids]
    ca, cb = cosine(a, inc_a), cosine(b, inc_b)
    close(
        np.column_stack([ca, cb, np.sqrt(mse(h))]),
        order[["IL13_cosine", "IL17A_cosine", "h_rms"]],
    )
    ww = cluster_weights(ids)
    ww /= ww.sum(1, keepdims=True)
    r = table("F3d_e_paired").set_index("metric").loc["cosine"]
    close(summary(ca - cb, ww), r[["mean_difference", "lo95", "hi95"]])
    save(
        pd.DataFrame(
            {
                "unit": ids,
                "cos_IL13": ca,
                "cos_IL17A": cb,
                "paired": ca - cb,
                "rms_h": np.sqrt(mse(h)),
            }
        ),
        out / "measured_concordance.tsv",
    )
    # Reuse the one combined fit for each response model. Fixed knows the two identities.
    models["Fixed"] = np.zeros((len(lig), len(ids)))
    models["Fixed"][:2] = 1.0
    f = q.values[mask]
    parts = gain_terms(f, y, models["Indep_Q_sum"], models["Ridge"], [0, 1])
    report_gain(out, "ASMC", ids, parts)
    p, rank = projection(f, y)
    result = []
    decomp = []
    for method, w in models.items():
        if method not in ("Fixed", "Zero"):
            recall = [rank_credit(lig, beta, lig[:2])["top2"] for beta in w.T]
            result.extend(
                zip(
                    ids,
                    [method] * len(ids),
                    ["Combined"] * len(ids),
                    ["recall_at_2"] * len(ids),
                    recall,
                )
            )
        if method == "NicheNet_v2":
            continue
        pred = f @ w
        u, v = -inc_a + f[:, 0:1] * w[0], -inc_b + f[:, 1:2] * w[1]
        for metric, fun in [("mse", mse), ("mae", lambda r: np.abs(r).mean(0))]:
            values = {
                "YAB-Y0": fun(y - pred),
                "omit_IL13": fun(u),
                "omit_IL17A": fun(v),
                "mean_two": (fun(u) + fun(v)) / 2,
            }
            for label, errors in values.items():
                result.extend(
                    zip(
                        ids,
                        [method] * len(ids),
                        [label] * len(ids),
                        [metric] * len(ids),
                        errors,
                    )
                )
        if method != "Fixed":
            close(mse(y - pred), mse(y - p) + mse(p - pred))
            decomp.append(
                [
                    method,
                    rank,
                    mse(y - pred).mean(),
                    mse(y - p).mean(),
                    mse(p - pred).mean(),
                ]
            )
    units = pd.DataFrame(
        result, columns=["display_id", "method_id", "contrast", "metric", "score"]
    )
    save(units, out / "asmc_three_endpoints.tsv")
    keys = ["display_id", "method_id", "contrast", "metric"]
    expected = table("F3a_donors").query("status=='AVAILABLE'").set_index(keys)
    actual = units.set_index(keys)
    if (
        not expected.index.is_unique
        or not actual.index.is_unique
        or len(actual) != len(expected)
    ):
        raise ValueError("Incomplete donor endpoint mapping")
    close(actual.loc[expected.index, "score"], expected.score)
    paired = []
    for (contrast, metric), data in units.groupby(["contrast", "metric"]):
        scores = data.pivot(
            index="display_id", columns="method_id", values="score"
        ).loc[ids]
        for name in scores.columns.drop("Ridge"):
            row = summary(scores.Ridge - scores[name], ww)
            paired.append([contrast, metric, name, *row])
    pairs = pd.DataFrame(
        paired, columns=["contrast", "metric", "baseline", "estimate", "lo95", "hi95"]
    )
    compare(
        pairs,
        table("F3a_paired"),
        ["contrast", "metric", "baseline"],
        ["estimate", "lo95", "hi95"],
    )
    save(pairs, out / "asmc_paired.tsv")
    project = pd.DataFrame(
        decomp, columns=["method_id", "rank", "total_mse", "outside_mse", "within_mse"]
    )
    compare(
        project,
        table("F2g_projection").query("dataset=='ASMC'"),
        ["method_id"],
        ["total_mse", "outside_mse", "within_mse"],
    )
    save(project, out / "asmc_projection.tsv")
    return {
        "donors": len(ids),
        "fixed_reduction_percent": fixed,
        "valid_endpoint_cells": len(units),
        "cosine_difference": float((ca - cb).mean()),
        "paired_positive": int((ca > cb).sum()),
    }


def compare(actual, expected, keys, cols):
    a = actual.set_index(keys, verify_integrity=True)
    b = expected.set_index(keys, verify_integrity=True)
    if set(a.index) != set(b.index):
        raise ValueError(f"Unmatched keys on {keys}")
    close(a.loc[b.index, cols], b[cols])


def loso(out):
    """Re-score all methods from their candidate vectors, including ties."""
    axis = pd.read_csv(ANALYSIS / "locks/units.tsv", sep="\t", index_col=0)
    frozen = np.load(CK / "loso_scores.npz", allow_pickle=False)
    np.testing.assert_array_equal(axis.index, frozen["units"])
    lig = frozen["ligands"]
    np.testing.assert_array_equal(read(ANALYSIS / "locks/ligands.tsv").ligand, lig)
    errors = read(CK / "loso_errors.tsv.gz").set_index(
        ["method", "unit_id"], verify_integrity=True
    )
    if len(axis) != 736 or axis.study.nunique() != 599 or len(lig) != 23:
        raise ValueError("Unexpected LOSO axes")
    w = cluster_weights(axis.study)
    wt = w / w.sum(1, keepdims=True)
    dummy = pd.get_dummies(axis.ligand, dtype=float).values
    denom = w @ dummy
    ok = (denom > 0).all(1)
    wm = ((1 / denom[ok]) @ dummy.T) * w[ok] / dummy.shape[1]
    close(wm.sum(1), 1)
    frames, results, curves, pair_rows = {}, [], [], []
    for method in frozen.files:
        if method in ("units", "ligands"):
            continue
        scores = frozen[method]
        if scores.shape != (736, 23) or not np.isfinite(scores).all():
            raise ValueError(f"Invalid score matrix for {method}")
        data = axis[["ligand", "study"]].copy()
        data["method"] = method
        data["unit"] = data.index
        if method != "Zero":
            ranks = [rank_credit(lig, x, [k]) for x, k in zip(scores, axis.ligand)]
            data = data.join(pd.DataFrame(ranks, index=data.index))
            curves.extend((method, k, data[f"top{k}"].mean()) for k in range(1, 11))
        if method in errors.index.get_level_values(0):
            q = errors.loc[method].loc[axis.index]
            np.testing.assert_array_equal(q.ligand, axis.ligand)
            np.testing.assert_array_equal(q.study, axis.study)
            data["mse"] = q.mse
            data["r"] = q.r
        else:
            data["mse"] = np.nan
            data["r"] = np.nan
        frames[method] = data
        result = {
            "method": method,
            "r_n": data.r.notna().sum(),
            "median_r": data.r.median() if data.r.notna().any() else np.nan,
        }
        for k in ("mse", "top1", "top3", "mrr", "auroc"):
            if k not in data or data[k].isna().all():
                continue
            if not np.isfinite(data[k]).all():
                raise ValueError(f"Partial query coverage for {method} {k}")
            avg, lo, hi = summary(data[k], wt)
            result["mean_mse" if k == "mse" else k] = avg
            if k in ("mse", "top1", "mrr"):
                result[k + "_lo"] = lo
                result[k + "_hi"] = hi
            if k != "auroc":
                result["macro_" + k] = data.groupby("ligand")[k].mean().mean()
        results.append(result)
    metrics = pd.DataFrame(results)
    compare(
        metrics,
        table("F2a_c_methods"),
        ["method"],
        list(metrics.columns.drop("method")),
    )
    for name, obs in frames.items():
        if name == "Ridge":
            continue
        for metric in ("mse", "top1", "top3", "mrr"):
            if metric not in obs or obs[metric].isna().all():
                continue
            diff = frames["Ridge"][metric] - obs[metric]
            for prefix, weights in [("", wt), ("macro_", wm)]:
                avg = diff.groupby(axis.ligand).mean().mean() if prefix else diff.mean()
                lo, hi = np.quantile(weights @ diff.to_numpy(), [0.025, 0.975])
                pair_rows.append((name, prefix + metric, avg, lo, hi, len(weights)))
    paired = pd.DataFrame(
        pair_rows, columns=["comparator", "metric", "mean", "lo", "hi", "n_boot"]
    )
    compare(
        paired,
        table("F2b_paired"),
        ["comparator", "metric"],
        ["mean", "lo", "hi", "n_boot"],
    )
    curves = pd.DataFrame(curves, columns=["method", "k", "credit"])
    compare(curves, table("S4_topK"), ["method", "k"], ["credit"])
    save(curves, out / "loso_topk.tsv")
    save(metrics, out / "loso_methods.tsv")
    save(paired, out / "loso_paired.tsv")
    save(
        pd.concat(list(frames.values()), ignore_index=True),
        out / "loso_query_scores.tsv",
    )
    r, i = frames["Ridge"], frames["Independent"]
    change = pd.DataFrame(
        {
            "unit": r.unit,
            "gain": i.mse - r.mse,
            "top1_ind": i.top1,
            "top1_pries": r.top1,
        }
    )
    compare(change, table("Fig2h_LOSO"), ["unit"], ["gain", "top1_ind", "top1_pries"])
    save(change, out / "loso_changes.tsv")
    return {
        "queries": len(axis),
        "clusters": axis.study.nunique(),
        "ranked_methods": len(frames) - 1,
        "macro_complete_draws": int(ok.sum()),
        "pries_top1": r.top1.mean(),
        "gained": int((r.top1 > i.top1).sum()),
        "lost": int((r.top1 < i.top1).sum()),
    }


def read_archive(inputs, out):
    """Read only the two upstream signed-response files, checking version and axes."""
    inputs = Path(inputs).resolve()
    sys.path.insert(0, str(ANALYSIS))
    os.environ["PICN_DATA_ROOT"] = str(inputs)
    os.environ["PICN_RESULTS"] = str(out.resolve())
    import run_loso_multiligand_benchmark as original

    expected = read(ANALYSIS / "public_inputs.tsv").set_index("filename")
    for f in [original.DIFF_PATH, original.INFO_PATH]:
        if sha(f) != expected.loc[f.name, "sha256"]:
            raise ValueError(f"Wrong archive: {f.name}")
    lig, meta, matrix = original.load_corpus()
    for key in ("units", "ligands", "genes", "source_contrasts"):
        pd.testing.assert_frame_equal(
            read(out / "axes" / (key + ".tsv")),
            read(ANALYSIS / "locks" / (key + ".tsv")),
        )
    matrix = matrix.sort_index()
    genes = read(ANALYSIS / "locks/genes.tsv")
    np.testing.assert_array_equal(genes.gene, matrix.index)
    return lig, meta, matrix, genes.role.eq("evaluation").to_numpy()


def from_archive(inputs, out):
    """Refit the two joint solvers and independent baseline; reproject all response models."""
    lig, meta, expression, ev = read_archive(inputs, out)
    raw = np.load(CK / "loso_scores.npz", allow_pickle=False)
    labels, studies = meta.ligand.to_numpy(), meta.study.to_numpy()
    y = expression.to_numpy()
    rows, diagnostic = [], []
    gains = np.empty((2, len(meta)))
    methods = [
        "Zero",
        "Independent",
        "Joint_OLS",
        "Full_NNLS_Ridge",
        "LASSO",
        "ElasticNet",
        "Ridge",
    ]
    perm = np.random.default_rng(SEED).permutation(ev.sum())
    for study in np.unique(studies):
        held = studies == study
        cols = np.flatnonzero(held)
        q = np.column_stack([y[:, (~held) & (labels == k)].mean(1) for k in lig])
        x, f = q[~ev], q[ev]
        yi = y[~ev][:, cols]
        ye = y[ev][:, cols]
        gram = x.T @ x
        rhs = x.T @ yi
        fitted = {
            "Ridge": np.linalg.solve(
                gram + 0.05 * gram.trace() / len(lig) * np.eye(len(lig)), rhs
            ),
            "Independent": rhs / np.diag(gram)[:, None],
            "Joint_OLS": np.linalg.lstsq(x, yi, rcond=None)[0],
        }
        for k, b in fitted.items():
            close(b, raw[k][cols].T)
        for j, i in enumerate(cols):
            a = lig.index(labels[i])
            gains[:, i] = gain_terms(
                f, ye[:, j], fitted["Independent"][:, j], fitted["Ridge"][:, j], [a]
            )
            wrong = (a + 1 + i % (len(lig) - 1)) % len(lig)
            rows.append(
                [
                    meta.index[i],
                    study,
                    labels[i],
                    mse(ye[:, j]),
                    mse(ye[:, j] - f[:, a]),
                    mse(ye[:, j] - f[perm, a]),
                    mse(ye[:, j] - f[:, wrong]),
                ]
            )
        proj, rank = projection(f, ye)
        for key in methods:
            coef = fitted[key] if key in fitted else raw[key][cols].T
            pred = f @ coef
            full, outer, inner = mse(ye - pred), mse(ye - proj), mse(proj - pred)
            close(full, outer + inner)
            diagnostic.extend(
                zip(
                    meta.index[cols],
                    [key] * len(cols),
                    [rank] * len(cols),
                    full,
                    outer,
                    inner,
                )
            )
    fixed = pd.DataFrame(
        rows, columns=["unit", "study", "ligand", "zero", "fixed", "shuffled", "wrong"]
    )
    ref = (
        table("F2e_control_wins")
        .query("section=='TaskA_global'")
        .set_index("comparison")
    )
    for col, label in [
        ("zero", "vs Zero baseline"),
        ("wrong", "vs Wrong ligand"),
        ("shuffled", "vs Shuffled genes"),
    ]:
        close((fixed.fixed < fixed[col]).mean(), ref.loc[label, "win_unit"])
        close((fixed.fixed - fixed[col]).mean(), ref.loc[label, "unit_mean"])
    res = pd.DataFrame(
        diagnostic,
        columns=["unit_id", "method", "rank", "total_mse", "outside_mse", "within_mse"],
    )
    base = read(CK / "loso_errors.tsv.gz").dropna(subset=["mse"])
    compare(
        res,
        base.rename(columns={"mse": "total_mse"}),
        ["unit_id", "method"],
        ["total_mse"],
    )
    agg = res.groupby("method", as_index=False)[
        ["total_mse", "outside_mse", "within_mse"]
    ].mean()
    target = table("F2g_projection").query("dataset=='LOSO'")
    compare(
        agg.rename(columns={"method": "method_id"}),
        target,
        ["method_id"],
        ["total_mse", "outside_mse", "within_mse"],
    )
    save(fixed, out / "loso_fixed.tsv")
    save(res, out / "loso_projection.tsv")
    report_gain(out, "LOSO", meta.index, gains)
    return {
        "queries": len(fixed),
        "projected": len(res),
        "refit": list(fitted),
        "min_rank": int(res["rank"].min()),
    }


def geometry(out):
    """Recreate the two coefficient vectors and verify all output maps."""
    import subprocess

    path = out / "geometry"
    subprocess.run(
        [sys.executable, "-B", str(ANALYSIS / "equivalent_fit.py"), "--out", str(path)],
        check=True,
    )
    compare(
        read(path / "fitted.tsv"),
        table("F4d_fit_pairs"),
        ["gene", "contrast"],
        ["Jw", "Jw_alt"],
    )
    compare(
        read(path / "coefficients.tsv"),
        table("F4c_d_channels"),
        ["edge"],
        ["w", "w_alt"],
    )
    compare(
        read(path / "interventions.tsv"),
        table("F4e_output"),
        ["selector"],
        ["max_relative_null_projection", "identifiable", "n_covered"],
    )
    row = read(path / "summary.tsv").iloc[0]
    return {
        "rank": int(row["rank"]),
        "null_dimension": int(row.n_null),
        "coordinates": int(row.rows),
        "max_abs_case_difference": float(row.max_abs_case_difference),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument(
        "--archive",
        type=Path,
        help="Also rebuild LOSO responses using the public input cache",
    )
    args = parser.parse_args()
    verify_inputs()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    result = {
        "fixed_and_conditional": asmc(out),
        "study_excluded_scores": loso(out),
        "geometry": geometry(out),
    }
    if args.archive is not None:
        result["study_excluded_archive"] = from_archive(args.archive, out)
    (out / "checks.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf8"
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
