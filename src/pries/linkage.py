"""Exact sensitivity to missing correspondence in complete, balanced assay arms."""

from __future__ import annotations

import numpy as np
from scipy.optimize import linear_sum_assignment


def contrast_costs(combined, remaining, predicted_change):
    """Mean squared error for every possible combination/single-library match.

    All arrays are on the same ordered evaluation genes. The query baseline is
    used only to evaluate a predicted change against a measured parallel-arm
    change. Neither outcome is passed to the estimator.
    """
    x, y, delta = (
        np.asarray(a, dtype=float) for a in (combined, remaining, predicted_change)
    )
    if (
        x.ndim != 2
        or min(x.shape) < 1
        or x.shape != y.shape
        or x.shape != delta.shape
        or not all(np.isfinite(m).all() for m in (x, y, delta))
    ):
        raise ValueError("Expected complete equal-size gene-by-library matrices")
    z = x + delta
    costs = (
        np.sum(z * z, axis=0)[:, None] + np.sum(y * y, axis=0)[None, :] - 2 * (z.T @ y)
    ) / len(z)
    return np.maximum(costs, 0.0)


def _optimize(costs, maximize):
    return [linear_sum_assignment(item, maximize=maximize) for item in costs]


def _score(costs, pairs):
    return np.mean([a[pair].mean() for a, pair in zip(costs, pairs)])


def _extreme(costs, maximize):
    return _score(costs, _optimize(costs, maximize))


def _ratio(numer, denom, maximize):
    # Dinkelbach iteration. At the optimum the extremum of A - r B is zero.
    # Evaluate both costs on identical linkage witnesses.
    r = numer.mean() / denom.mean()
    for _ in range(100):
        pairs = _optimize(numer - r * denom, maximize)
        a, b = _score(numer, pairs), _score(denom, pairs)
        if abs(a - r * b) <= 1.0e-13 * b:
            return a / b
        r = a / b
    raise ArithmeticError("Fractional assignment did not converge")


def linkage_bounds(candidate, baseline):
    """Sharp bounds for losses under unknown, one-to-one pairing.

    Supply one square cost matrix or a stack with one matrix per omission.
    Directions may have different bijections. For each direction the two
    methods always use the same pairing. A positive reduction favors the new
    method. These are structural ranges under complete linkage, not CIs.
    """
    a, b = (np.asarray(v, dtype=float) for v in (candidate, baseline))
    if a.ndim == 2 and b.ndim == 2:
        a, b = a[None], b[None]
    if (
        a.ndim != 3
        or a.shape != b.shape
        or min(a.shape) == 0
        or a.shape[-1] != a.shape[-2]
        or not np.isfinite(a).all()
        or not np.isfinite(b).all()
        or np.min(a) < 0
        or np.min(b) < 0
    ):
        raise ValueError(
            "Provide equally shaped finite nonnegative square loss matrices"
        )
    if _extreme(b, False) <= 0:
        raise ValueError("A zero baseline loss makes a relative bound undefined")
    return {
        "directions": len(a),
        "libraries": a.shape[1],
        "best_candidate_mse": _extreme(a, False),
        "worst_candidate_mse": _extreme(a, True),
        "best_baseline_mse": _extreme(b, False),
        "worst_baseline_mse": _extreme(b, True),
        "mean_candidate_uniform": a.mean(),
        "mean_baseline_uniform": b.mean(),
        "min_delta": _extreme(a - b, False),
        "max_delta": _extreme(a - b, True),
        "min_reduction_pct": 100 * (1 - _ratio(a, b, True)),
        "max_reduction_pct": 100 * (1 - _ratio(a, b, False)),
    }
