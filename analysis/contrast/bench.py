"""Shared conditional estimators, strict axes and exact-tie scoring."""

from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

import pries
from analysis.paper import reproduce as paper
from pries.contrast import _operator

PROPOSED = "Contrast"
NULL = "Zero"


@dataclass
class Scores:
    weights: np.ndarray | None
    prediction: np.ndarray | None


def _ridge(d, y, penalty):
    g = d.T @ d
    g[np.diag_indices_from(g)] += penalty
    return cho_solve(
        cho_factor(g, lower=True, check_finite=False), d.T @ y, check_finite=False
    )


def _profile_ridge(x, f, y, h, mu, calibrate):
    """Direct sample ridge. Aggregate signed weights by stimulus, including fixed priors."""
    op = _operator(x, np.full(x.shape[1], mu))
    a = op @ y
    pred = f @ a
    raw = Scores(h.T @ a, pred)
    if not calibrate:
        return raw, None, a
    diag = np.einsum("ij,ji->i", x, op)
    deleted = y - (y - x @ a) / (1 - diag[:, None])
    den = np.sum(deleted**2, axis=0)
    scale = np.divide(
        np.sum(y * deleted, axis=0), den, where=den > 0, out=np.ones_like(den)
    )
    return raw, Scores(raw.weights, pred * scale.clip(0, 2)), a


def fit_panel(train, labels, blocks, query, eg, order, priors=None):
    """No test identity, test response on E or single-arm endpoint is supplied."""
    start = time.perf_counter()
    ii = query.index
    model = pries.prepare_contrast_model(
        train, labels, ii, eg, blocks=blocks, priors=priors, candidate_order=order
    )
    fit = model.predict(query)
    method_time = time.perf_counter() - start
    bounded = model.predict(query, calibration="bounded")
    t = train.loc[ii.append(eg)].to_numpy()
    y = query.to_numpy()
    k = len(order)
    n = len(ii)
    member = model.membership
    h = (member[:, None] == np.arange(k)).astype(float)
    measured = h.sum(0) > 0
    m = h[:, measured] / h[:, measured].sum(0)
    q = np.empty((len(t), k))
    q[:, measured] = t @ m
    if priors is not None:
        q[:, ~measured] = priors.loc[ii.append(eg), np.asarray(order)[~measured]].values
    r = t - q[:, member]
    x, f = q[:n], q[n:]
    ri, re = r[:n], r[n:]
    d = (x * x).sum(0)
    lam = 0.05 * d.mean()
    mu = (ri * ri).sum(0).mean()
    w = _ridge(x, y, lam)
    win = (x.T @ y) / d[:, None]
    nonnegative = win.clip(min=0.0)
    ols = np.linalg.lstsq(x, y, rcond=None)[0]
    a = _ridge(
        np.column_stack([x, ri]), y, np.r_[np.full(k, lam), np.full(ri.shape[1], mu)]
    )
    rw = a[:k]
    signal = fit.signal_prediction.values
    dev = fit.deviation_prediction.values
    wc = fit.coefficients.values
    qc = model.basis_i[:, :k]
    qce = model.basis_e[:, :k]
    nt = qc[:, member] + model.basis_i[:, k:]
    nf = qce[:, member] + model.basis_e[:, k:]
    if priors is not None:
        h = np.vstack([h, np.eye(k)[~measured]])
    hcond = np.column_stack([t, q[:, ~measured]]) if priors is not None else t
    xnorm = np.column_stack([nt, qc[:, ~measured]]) if priors is not None else nt
    fnorm = np.column_stack([nf, qce[:, ~measured]]) if priors is not None else nf
    raw, _, araw = _profile_ridge(hcond[:n], hcond[n:], y, h, mu, False)
    profile, adjusted, ascaled = _profile_ridge(
        xnorm, fnorm, y, h, model.penalty[-1], True
    )
    balanced = _ridge(qc, y, model.penalty[:k])
    scores = {
        NULL: Scores(None, np.zeros((len(eg), len(query.columns)))),
        "Independent_NN": Scores(nonnegative, f @ nonnegative),
        "OLS": Scores(ols, f @ ols),
        "Cosine": Scores((x.T @ y) / np.sqrt(d)[:, None], None),
        "Frozen": Scores(w, f @ w),
        "Residual": Scores(rw, f @ rw + re @ a[k:]),
        "Profile": raw,
        "Scaled_profile": profile,
        "Scaled_profile_PRESS": adjusted,
        "Balanced_means": Scores(balanced, qce @ balanced),
        "Uncalibrated": Scores(wc, signal + dev),
        PROPOSED: Scores(wc, fit.prediction.values),
        "Bounded": Scores(bounded.coefficients.values, bounded.prediction.values),
    }
    aux = {
        "q": f,
        "q_new": qce,
        "model": model,
        "fit": fit,
        "mu": mu,
        "lam": lam,
        "queries": query.columns,
        "bounded_fit": bounded,
        "profile_controls": {
            "Profile": (hcond[n:], araw, h, f),
            "Scaled_profile": (fnorm, ascaled, h, qce),
            "Residual": (t[n:], a[k:] + m @ rw[measured], h[: len(member)], f),
        },
        "time_model": method_time,
        "time_all": time.perf_counter() - start,
    }
    return scores, aux


def omission_predictions(scores, aux, targets):
    """Evaluate parallel-arm changes, including fixed-fit alternatives and controls."""
    model, fit = aux["model"], aux["fit"]
    q, qn = aux["q"], aux["q_new"]
    k = len(model.candidates)
    output = {}
    for label in targets:
        j = model.candidates.get_loc(label)

        def old(name, pos=j):
            return -np.outer(q[:, pos], scores[name].weights[pos])

        signed = -np.outer(qn[:, j], fit.coefficients.iloc[j])
        correction = fit.matched_correction.values
        idx = model.membership == j
        unit_term = (
            model.basis_e[:, k:][:, idx] @ fit.deviation_coefficients.values[idx]
        )
        direct = fit.exchange_omission(label).values
        paper.close(direct, signed - correction)
        output[label] = {
            NULL: np.zeros_like(signed),
            "Fixed": -np.broadcast_to(q[:, j : j + 1], signed.shape),
            "Independent_NN": old("Independent_NN"),
            "OLS": old("OLS"),
            "Frozen": old("Frozen"),
            "Residual": old("Residual"),
            "Balanced_means": -np.outer(qn[:, j], scores["Balanced_means"].weights[j]),
            "No_exchange": signed,
            "Full_deviation": signed - fit.deviation_prediction.values,
            "Full_calibrated": signed
            - (fit.prediction.values - fit.signal_prediction.values),
            "Drop_block": signed - unit_term,
            "Half_exchange": signed - 0.5 * correction,
            PROPOSED: direct,
        }
    return output


def error_rows(scores, targets, truth, candidates, units, study, panels):
    """Each target list is used for scoring after fitting."""
    n = len(units)
    if len(targets) != n or truth.shape[1] != n:
        raise ValueError("Scoring axes do not agree")
    rows = []
    for name, score in scores.items():
        if score.prediction is not None:
            diff = score.prediction - truth
            loss = paper.mse(diff)
            mae = np.abs(diff).mean(0)
            if not np.isfinite(diff).all():
                raise ValueError("Nonfinite prediction")
        else:
            loss = np.full(n, np.nan)
            mae = loss
        for j, actual in enumerate(targets):
            rank = {}
            if score.weights is not None:
                rank = paper.rank_credit(candidates, score.weights[:, j], actual)
            rows.append(
                (
                    panels,
                    units[j],
                    study[j],
                    "+".join(actual),
                    name,
                    loss[j],
                    mae[j],
                    rank.get("top1"),
                    rank.get("top2"),
                    rank.get("top3"),
                    rank.get("mrr"),
                )
            )
    return pd.DataFrame(
        rows,
        columns=[
            "panel",
            "unit",
            "study",
            "ligand",
            "method",
            "mse",
            "mae",
            "top1",
            "top2",
            "top3",
            "mrr",
        ],
    )


def omission_rows(output, measured, units, tag):
    a, b = measured
    rows = []
    for method in output[a]:
        u = output[a][method] - measured[a]
        v = output[b][method] - measured[b]
        mean = (paper.mse(u) + paper.mse(v)) / 2
        shared = paper.mse((u + v) / 2)
        different = paper.mse((u - v) / 2)
        paper.close(mean, shared + different)
        for j, unit in enumerate(units):
            rows.append(
                (
                    tag,
                    unit,
                    method,
                    a,
                    b,
                    paper.mse(u[:, j]),
                    paper.mse(v[:, j]),
                    mean[j],
                    0.5 * (np.mean(np.abs(u[:, j])) + np.mean(np.abs(v[:, j]))),
                    shared[j],
                    different[j],
                )
            )
    frame = pd.DataFrame(
        rows,
        columns=[
            "panel",
            "unit",
            "method",
            "first",
            "second",
            "omit_first",
            "omit_second",
            "omit_mean",
            "omit_mae",
            "common_axis",
            "direction_axis",
        ],
    )
    paper.close(
        frame.query("method=='Contrast'").direction_axis,
        frame.query("method=='No_exchange'").direction_axis,
    )
    return frame


def method_summary(
    frame, metrics, cluster=True, skip_macro=False, *, candidate=PROPOSED
):
    """Conditional paired study/donor intervals, or descriptive summaries for external panels."""
    results = []
    for panel, df in frame.groupby("panel"):
        new = df[df.method == candidate].set_index("unit", verify_integrity=True)
        if new.empty:
            raise ValueError("Missing proposed method")
        if cluster:
            keys = new.study if "study" in new.columns else new.index
            w = paper.cluster_weights(keys)
            weights = {"unit": w / w.sum(1, keepdims=True)}
            if not skip_macro and "ligand" in new and new.ligand.nunique() > 1:
                dummy = pd.get_dummies(new.ligand, dtype=float).values
                counts = w @ dummy
                ok = (counts > 0).all(1)
                weights["ligand"] = (
                    ((1 / counts[ok]) @ dummy.T) * w[ok] / dummy.shape[1]
                )
        else:
            weights = {"unit": None}
        for name, other in df.groupby("method"):
            old = other.set_index("unit", verify_integrity=True).loc[new.index]
            if len(old) != len(other):
                raise ValueError("Method coverage mismatch")
            for metric in metrics:
                a, b = new[metric].astype(float), old[metric].astype(float)
                if b.isna().all():
                    continue
                if not np.isfinite(np.stack([a, b])).all():
                    raise ValueError("Partially unavailable metric")
                for scheme, wt in weights.items():
                    if scheme == "ligand":
                        ai = a.groupby(new.ligand).mean()
                        bi = b.groupby(new.ligand).mean()
                    else:
                        ai, bi = a, b
                    d = ai - bi
                    lower = metric not in {"top1", "top2", "top3", "mrr"}
                    gain = -d if lower else d
                    lo = hi = rlo = rhi = np.nan
                    if wt is not None and len(wt):
                        lo, hi = np.quantile(wt @ (a - b).to_numpy(), [0.025, 0.975])
                        if lower and bi.mean() > 0:
                            rlo, rhi = np.quantile(
                                100 * (1 - (wt @ a.to_numpy()) / (wt @ b.to_numpy())),
                                [0.025, 0.975],
                            )
                    pct = (
                        100 * (1 - ai.mean() / bi.mean())
                        if lower and bi.mean() > 0
                        else np.nan
                    )
                    results.append(
                        (
                            panel,
                            scheme,
                            name,
                            metric,
                            len(ai),
                            bi.mean(),
                            ai.mean(),
                            d.mean(),
                            lo,
                            hi,
                            pct,
                            rlo,
                            rhi,
                            (gain > 0).sum(),
                            (gain < 0).sum(),
                            (gain == 0).sum(),
                            0 if wt is None else len(wt),
                        )
                    )
    return pd.DataFrame(
        results,
        columns=[
            "panel",
            "weighting",
            "comparator",
            "metric",
            "n",
            "baseline",
            "contrast",
            "delta",
            "lo95",
            "hi95",
            "reduction_pct",
            "pct_lo95",
            "pct_hi95",
            "better",
            "worse",
            "equal",
            "draws",
        ],
    )
