import itertools

import numpy as np
import pytest

from pries import contrast_costs, linkage_bounds


def test_correct_pairwise_losses_and_exact_linkage_extrema():
    rng = np.random.default_rng(251)
    combined = rng.normal(size=(19, 4))
    new = []
    base = []
    for _ in range(2):
        remaining = rng.normal(size=(19, 4))
        a = rng.normal(size=(19, 4))
        b = rng.normal(size=(19, 4))
        new.append(contrast_costs(combined, remaining, a))
        base.append(contrast_costs(combined, remaining, b))
        for i, j in itertools.product(range(4), repeat=2):
            np.testing.assert_allclose(
                new[-1][i, j],
                np.mean((remaining[:, j] - combined[:, i] - a[:, i]) ** 2),
            )
    values = linkage_bounds(new, base)
    perm = list(itertools.permutations(range(4)))
    pairs = []
    for p, q in itertools.product(perm, repeat=2):
        pairs.append(
            [
                np.mean(t[0][np.arange(4), p] + t[1][np.arange(4), q]) / 2
                for t in (new, base)
            ]
        )
    candidate, baseline = np.array(pairs).T
    diff = candidate - baseline
    gain = 100 * (1 - candidate / baseline)
    for name, obs in [
        ("min_delta", diff.min()),
        ("max_delta", diff.max()),
        ("mean_candidate_uniform", candidate.mean()),
        ("mean_baseline_uniform", baseline.mean()),
        ("min_reduction_pct", gain.min()),
        ("max_reduction_pct", gain.max()),
    ]:
        assert values[name] == pytest.approx(obs, abs=1.0e-10)


def test_permuting_unobserved_keys_cannot_change_bound():
    rng = np.random.default_rng(252)
    a = rng.uniform(0.01, 1.0, (2, 17, 17))
    b = rng.uniform(0.01, 1.0, (2, 17, 17))
    idx = rng.permutation(17)
    expect = linkage_bounds(a, b)
    assert linkage_bounds(a[:, :, idx], b[:, :, idx]) == pytest.approx(expect)
    assert linkage_bounds(b, b)["max_delta"] == 0
    with pytest.raises(ValueError):
        linkage_bounds(a[:, :, :2], b)
    with pytest.raises(ValueError):
        linkage_bounds(a, b * 0)
    with pytest.raises(ValueError):
        contrast_costs(a[0], a[0], b[0, :, :3])
