"""Checks specific to the current manuscript's scoring and data identity."""

import numpy as np
import pytest

from analysis.paper.reproduce import (
    cluster_weights,
    gain_terms,
    projection,
    rank_credit,
    verify_inputs,
)


def test_exact_ties_do_not_depend_on_row_order():
    a = rank_credit(["L1", "L2", "L3", "L4"], [0, 1, 1, 1], ["L2", "L4"])
    b = rank_credit(["L4", "L1", "L3", "L2"], [1, 0, 1, 1], ["L4", "L2"])
    assert a == b
    assert a["top1"] == pytest.approx(1 / 3)
    assert a["top2"] == pytest.approx(2 / 3)
    assert a["mrr"] == pytest.approx((1 + 0.5 + 1 / 3) / 3)
    assert rank_credit(["a", "b"], [0, 0], ["a"])["top1"] == 0.5
    with pytest.raises(ValueError):
        rank_credit(["a", "a"], [0, 1], ["a"])
    with pytest.raises(ValueError):
        rank_credit(["a", "b"], [np.nan, 1], ["a"])


def test_clusters_and_projection():
    w = cluster_weights(["study1", "study2", "study1"])
    np.testing.assert_array_equal(w[:, 0], w[:, 2])
    f = np.array([[1.0, 1.0], [0.0, 0.0]])
    p, rank = projection(f, np.array([2.0, 4.0]))
    assert rank == 1
    np.testing.assert_allclose(p, [2.0, 0.0])
    parts = gain_terms(f, np.array([2.0, 4.0]), np.zeros(2), np.ones(2), [0])
    np.testing.assert_allclose(parts, [1.0, 1.0])


def test_paper_inputs():
    verify_inputs()
