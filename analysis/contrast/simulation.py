"""Synthetic response policy check. No simulations enter the biological estimators."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import pries
from analysis.paper import reproduce as paper
from pries.contrast import _deleted_tangent, _press_step


def simulate(seed):
    rng = np.random.default_rng(seed)
    p, n, k, m, r = 512, 20, 8, 96, 4
    # Correlated templates, a shared context factor and independent signal-specific variation.
    common = rng.normal(size=(p, 1))
    q = 0.7 * rng.normal(size=(p, k)) + 0.3 * common
    shared = rng.normal(scale=0.45 / np.sqrt(r), size=(p, r))
    specific = rng.normal(scale=0.55 / np.sqrt(r), size=(k, p, r))
    z = shared @ rng.normal(size=(r, n))
    train = []
    for j in range(k):
        train.append(
            q[:, j : j + 1]
            + z
            + specific[j] @ rng.normal(size=(r, n))
            + rng.normal(scale=0.30, size=(p, n))
        )
    train = pd.DataFrame(np.column_stack(train))
    labels = pd.Series(np.repeat(np.arange(k), n))
    blocks = pd.Series(np.tile(np.arange(n), k))
    ii = np.arange(0, p, 2)
    ee = np.arange(1, p, 2)
    ref = pries.prepare_contrast_model(train, labels, ii, ee, blocks=blocks)
    a, b = np.array([rng.choice(k, size=2, replace=False) for _ in range(m)]).T
    signal_a = q[:, a] * rng.uniform(0.6, 1.4, m)
    signal_b = q[:, b] * rng.uniform(0.6, 1.4, m)

    def variation(indices):
        return np.einsum("mgr,mr->gm", specific[indices], rng.normal(size=(m, r)))

    ca, cb = variation(a), variation(b)
    context = shared @ rng.normal(size=(r, m))
    y = signal_a + signal_b + ca + cb + context + rng.normal(scale=0.30, size=(p, m))
    x = pd.DataFrame(y[ii], index=ii)
    fit = ref.predict(x)
    bounded = ref.predict(x, calibration="bounded")
    loss = paper.mse(y[ee] - fit.prediction.values)
    alt_loss = paper.mse(y[ee] - bounded.prediction.values)
    # Exact scalar PRESS improvement is a property on I only.
    th = ref.operator @ x.values
    hat = np.einsum("ij,ji->i", ref.basis_i, ref.operator)
    e = x.values - ref.basis_i @ th
    residual = e / (1 - hat[:, None])
    diag_j = np.einsum("ji,ji,j->i", ref.operator, ref.operator, ref.penalty)
    slope = _deleted_tangent(residual, ref.basis_i @ (ref.operator @ e), hat, diag_j)
    step = _press_step(residual, slope)
    paper.close(step, bounded.calibration)
    gain = paper.mse(residual) - paper.mse(residual - slope * step)
    if np.min(gain) < -1.0e-12:
        raise AssertionError("Bounded PRESS step failed")
    guesses = {}
    for j in range(k):
        env = fit.omission_envelope(j)
        guesses[j] = {
            "drop_target": env.target_only.values,
            "drop_all": env.all_lost.values,
            "center": env.center.values,
            "exchange": fit.exchange_omission(j).values,
            "bounded_center": bounded.omission(j).values,
            "fixed_mean": -np.outer(
                fit.evaluation_signatures[j], fit.coefficients.loc[j]
            ),
        }
    rows = []
    jitter0 = rng.normal(scale=0.30, size=(p, m))
    jitter1 = rng.normal(scale=0.30, size=(p, m))
    for share in (0.0, 0.5, 1.0):
        targets = [
            signal_b + share * (cb + context) + jitter0 - y,
            signal_a + share * (ca + context) + jitter1 - y,
        ]
        stats = {}
        for method in guesses[0]:
            vals = []
            for labels, change in zip((a, b), targets):
                effects = np.column_stack(
                    [guesses[j][method][:, h] for h, j in enumerate(labels)]
                )
                vals.append(paper.mse(change[ee] - effects))
            stats[method] = np.mean(vals, axis=0)
        if (
            stats["center"] > (stats["drop_target"] + stats["drop_all"]) * 0.5 + 1.0e-12
        ).any():
            raise AssertionError("Midpoint identity violated")
        for j in range(m):
            rows.append(
                dict(
                    seed=seed,
                    query=j,
                    retained_fraction=share,
                    response=loss[j],
                    bounded_response=alt_loss[j],
                    gamma=step[j],
                    press_gain=gain[j],
                    **{key: x[j] for key, x in stats.items()},
                )
            )
    return pd.DataFrame(rows)


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    out = p.parse_args().out
    out.mkdir(parents=True, exist_ok=False)
    raw = pd.concat([simulate(20261218 + j) for j in range(20)], ignore_index=True)
    summary = (
        raw.drop(columns=["query", "seed"])
        .groupby("retained_fraction")
        .mean()
        .reset_index()
    )
    paper.save(raw, out / "synthetic.tsv")
    paper.save(summary, out / "summary.tsv")
    checks = {
        "designs": 20,
        "queries_per_design": 96,
        "conditions_per_query": 3,
        "press_min_gain": float(raw.press_gain.min()),
        "heldout_response_worsened_fraction": float(
            (raw.bounded_response > raw.response).mean()
        ),
        "synthetic_only": True,
    }
    (out / "checks.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf8"
    )
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
