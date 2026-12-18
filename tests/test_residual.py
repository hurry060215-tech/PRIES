"""Guard training boundaries and compare both solvers with augmented least squares."""

import numpy as np
import pandas as pd
import pytest

import pries
from analysis.light.studies import fit_fold, fold_design, split_studies
from analysis.paper import reproduce as paper


def example():
    rng = np.random.default_rng(42)
    profiles = pd.DataFrame(
        rng.normal(size=(9, 7)), index=list("abcdefghi"), columns=list("ABCDEFG")
    )
    labels = pd.Series(list("xyxzyxy"), index=profiles.columns)
    q = profiles.T.groupby(labels).mean().T[["z", "x", "y"]]
    query = pd.DataFrame(
        rng.normal(size=(5, 2)), index=list("cedba"), columns=["s1", "s2"]
    )
    return q, query, ["i", "g", "f"], profiles, labels


def test_penalized_design_and_axes():
    q, y, ev, raw, labels = example()
    original = raw.copy()
    result = pries.fit_residual_response(q, y, ev, raw, labels.iloc[::-1])
    pd.testing.assert_frame_equal(raw, original)
    design = np.column_stack([q, raw.values - q.loc[:, labels].values])
    x = design[q.index.get_indexer(y.index)]
    f = design[q.index.get_indexer(ev)]
    penalty = np.repeat(
        [0.05 * (x[:, :3] ** 2).sum(0).mean(), (x[:, 3:] ** 2).sum(0).mean()], [3, 7]
    )
    reference = np.linalg.lstsq(
        np.vstack([x, np.diag(np.sqrt(penalty))]),
        np.vstack([y, np.zeros((10, 2))]),
        rcond=None,
    )[0]
    np.testing.assert_allclose(result["coefficients"], reference[:3], atol=1e-12)
    np.testing.assert_allclose(
        result["deviation_coefficients"], reference[3:], atol=1e-12
    )
    np.testing.assert_allclose(result["prediction"], f @ reference, atol=1e-12)
    assert list(result["prediction"].index) == ev
    assert list(result["coefficients"].index) == list(q)
    single = pries.fit_residual_response(
        q.iloc[::-1, ::-1], y.s2[::-1], ev, raw.iloc[::-1, ::-1], labels
    )
    pd.testing.assert_series_equal(
        single["prediction"],
        result["prediction"].s2,
        check_names=False,
        check_exact=False,
        atol=1e-12,
    )


def test_evaluation_rows_do_not_change_weights_and_priors_are_supported():
    q, y, ev, raw, labels = example()
    q["prior"] = np.arange(len(q)) / 8
    a = pries.fit_residual_response(q, y, ev, raw, labels)
    q.loc[ev] *= 3
    raw.loc[ev] *= 3
    b = pries.fit_residual_response(q, y, ev, raw, labels)
    for key in ("coefficients", "deviation_coefficients"):
        np.testing.assert_array_equal(a[key], b[key])
    np.testing.assert_allclose(3 * a["prediction"], b["prediction"])


def test_no_deviation_reduces_to_frozen_prediction():
    q, y, ev, _, _ = example()
    labels = pd.Series(q.columns, index=q.columns)
    old = pries.fit_response(q, y.s1, ev)
    new = pries.fit_residual_response(q, y.s1, ev, q, labels)
    assert old["method"] == "ridge"
    assert new["deviation_penalty"] == 0
    np.testing.assert_array_equal(new["deviation_prediction"], 0)
    for key in ("coefficients", "prediction"):
        np.testing.assert_allclose(old[key], new[key], atol=1e-13)


def test_invalid_inputs():
    q, y, ev, raw, labels = example()
    fit = pries.fit_residual_response
    with pytest.raises(ValueError, match="overlap"):
        fit(q, y, ["e"], raw, labels)
    with pytest.raises(ValueError, match="identify"):
        fit(q, y, ev, raw, labels.iloc[:-1])
    with pytest.raises(ValueError, match="Unknown"):
        fit(q, y, ev, raw, labels.replace("x", "bad"))
    with pytest.raises(ValueError, match="training mean"):
        fit(q, y, ev, raw * 2, labels)
    raw.loc["a", "A"] = np.nan
    with pytest.raises(ValueError, match="Nonfinite"):
        fit(q, y, ev, raw, labels)


def test_fast_study_equations_use_only_training_labels():
    q, y, ev, raw, labels = example()
    h = np.zeros((9, 3))
    h[:7] = labels.values[:, None] == q.columns.values[None, :]
    profiles = pd.concat([raw.loc[y.index], y], axis=1).values
    gram = profiles.T @ profiles
    tr, te = np.arange(7), np.arange(7, 9)
    w, a = fit_fold(fold_design(gram, h, tr, te))["Residual"]
    direct = pries.fit_residual_response(q, y, ev, raw, labels)
    np.testing.assert_allclose(w, direct["coefficients"], atol=1e-12)
    np.testing.assert_allclose(raw.loc[ev] @ a, direct["prediction"], atol=1e-12)
    h[te] = 100
    gram[np.ix_(te, te)] = np.nan
    np.testing.assert_array_equal(
        w, fit_fold(fold_design(gram, h, tr, te))["Residual"][0]
    )
    with pytest.raises(ValueError, match="overlap"):
        fold_design(gram, h, tr, np.arange(6, 8))


def test_study_split_is_grouped_and_covers_the_frozen_candidates():
    meta = paper.read(paper.ANALYSIS / "locks" / "units.tsv")
    dev = split_studies(meta)
    assert meta[dev].study.nunique() == 359 and meta[~dev].study.nunique() == 240
    assert set(meta[dev].study).isdisjoint(meta[~dev].study)
    assert set(meta[dev].ligand) == set(meta[~dev].ligand)
    assert meta[dev].ligand.nunique() == 23
