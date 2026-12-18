"""Numerical and information-boundary tests for the contrast estimator."""

from itertools import product

import numpy as np
import pandas as pd
import pytest

import pries
from pries.contrast import _loo_components, _matched_weights


def example(seed=21):
    rng = np.random.default_rng(seed)
    genes = pd.Index([f"g{i}" for i in range(36)])
    train = pd.DataFrame(
        rng.normal(size=(36, 10)), index=genes, columns=[f"s{i}" for i in range(10)]
    )
    labels = pd.Series(list("abcabbcbac"), index=train.columns)
    blocks = pd.Series([0, 0, 0, 1, 1, 2, 2, 3, 3, 4], index=train.columns)
    priors = pd.DataFrame(rng.normal(size=(36, 2)), index=genes, columns=["d", "e"])
    queries = pd.DataFrame(
        rng.normal(size=(23, 4)), index=genes[:23], columns=list("xyzw")
    )
    return train, labels, blocks, priors, queries, genes[23:]


def prepare():
    t, labels, blocks, priors, y, ev = example()
    return pries.prepare_contrast_model(
        t,
        labels,
        y.index,
        ev,
        blocks=blocks,
        priors=priors,
        candidate_order=list("edbca"),
    ), y


def test_one_factorization_matches_augmented_lstsq_and_deleted_response_refits():
    model, y = prepare()
    fit = model.predict(y)
    x = model.basis_i
    k = len(model.candidates)
    reg = np.diag(np.sqrt(model.penalty))
    zeros = np.zeros((x.shape[1], len(y.columns)))

    def solve(keep):
        return np.linalg.lstsq(
            np.vstack([x[keep], reg]),
            np.vstack([y.to_numpy()[keep], zeros]),
            rcond=None,
        )[0]

    full = solve(np.arange(len(x)))
    np.testing.assert_allclose(fit.coefficients, full[:k], atol=1e-12)
    np.testing.assert_allclose(fit.deviation_coefficients, full[k:], atol=1e-12)
    qdel, rdel = _loo_components(x, model.operator, full, y.values, k)
    for g in range(len(x)):
        b = solve(np.arange(len(x)) != g)
        np.testing.assert_allclose(x[g, :k] @ b[:k], qdel[g], atol=1e-12)
        np.testing.assert_allclose(x[g, k:] @ b[k:], rdel[g], atol=1e-12)
    c = np.clip(
        np.sum(rdel * (y.values - qdel), axis=0) / np.sum(rdel * rdel, axis=0), 0, 2
    )
    np.testing.assert_allclose(fit.calibration, c, atol=1e-12)
    np.testing.assert_allclose(
        fit.prediction, fit.signal_prediction + fit.deviation_prediction * c, atol=1e-12
    )


def test_queries_are_independent_and_axes_keyed():
    t, labels, blocks, priors, y, ev = example()
    before = t.copy()
    m = pries.prepare_contrast_model(
        t, labels, y.index, ev, blocks=blocks, priors=priors
    )
    a = m.predict(y)
    re = pries.prepare_contrast_model(
        t.iloc[::-1, ::-1],
        labels.iloc[::-1],
        y.index[::-1],
        ev,
        blocks=blocks,
        priors=priors.iloc[:, ::-1],
        candidate_order=m.candidates,
    )
    b = re.predict(y.x[::-1])
    np.testing.assert_allclose(b.prediction.x, a.prediction.x, atol=1e-11)
    np.testing.assert_allclose(b.omission("a").x, a.omission("a").x, atol=1e-11)
    np.testing.assert_allclose(
        b.omission_envelope("a").center.x, a.omission_envelope("a").center.x, atol=1e-11
    )
    pd.testing.assert_frame_equal(before, t)
    t.loc[ev] *= 4
    priors.loc[ev] *= 4
    f = pries.prepare_contrast_model(
        t, labels, y.index, ev, blocks=blocks, priors=priors
    ).predict(y)
    np.testing.assert_array_equal(f.coefficients, a.coefficients)
    np.testing.assert_array_equal(f.calibration, a.calibration)
    np.testing.assert_allclose(f.prediction, 4 * a.prediction, atol=1e-12)


def test_envelope_vertices_and_linear_program_bounds():
    m, y = prepare()
    fit = m.predict(y)
    env = fit.omission_envelope("a")
    axis = env.center.index
    load = pd.Series(np.linspace(-0.5, 0.8, len(axis)), index=axis)
    programs = env.program(load.iloc[::-1])
    vertices = []
    for choices in product([0.0, 1.0], repeat=len(env.other_deviations)):
        v = env.target_only.values.copy()
        for b, d in zip(choices, env.other_deviations.values()):
            v -= b * d
        vertices.append(v)
    v = np.stack(vertices)
    np.testing.assert_allclose(v[-1], env.all_lost, atol=1e-12)
    np.testing.assert_allclose((v.min(0) + v.max(0)) / 2.0, env.center, atol=1e-12)
    np.testing.assert_allclose((v.max(0) - v.min(0)) / 2.0, env.gene_radius, atol=1e-12)
    vals = np.einsum("g,bgq->bq", load.values, v)
    np.testing.assert_allclose(programs.lower, vals.min(0), atol=1e-12)
    np.testing.assert_allclose(programs.upper, vals.max(0), atol=1e-12)
    np.testing.assert_array_equal(
        programs.sign_stable, (vals.min(0) > 0) | (vals.max(0) < 0)
    )
    # The farthest vertex has a reflected partner, giving a strict minimax center.
    d = np.linspace(-0.2, 0.2, len(axis))[:, None]
    r2 = ((v - env.center.values) ** 2).sum(1).max(0)
    risk = ((v - env.center.values - d) ** 2).sum(1).max(0)
    assert np.all(risk >= r2 + np.sum(d**2) - 1e-12)


def test_centred_null_shifts_and_within_block_symmetry():
    model, y = prepare()
    fit = model.predict(y)
    k = len(model.candidates)
    h = (model.membership[:, None] == np.arange(k)).astype(float)
    r = model.basis_e[:, k:]
    np.testing.assert_allclose(model.basis_i[:, k:] @ h, 0.0, atol=1e-13)
    np.testing.assert_allclose(r @ h, 0.0, atol=1e-13)
    env = fit.omission_envelope("c")
    fit.deviation_coefficients += h @ np.arange(k * 4).reshape((k, 4))
    changed = fit.omission_envelope("c")
    np.testing.assert_allclose(env.center, changed.center, atol=1e-12)
    np.testing.assert_allclose(env.gene_radius, changed.gene_radius, atol=1e-12)
    assert np.linalg.norm(r[:, 0]) > 1e-5
    p = _matched_weights(np.eye(len(h)), model.blocks)
    np.testing.assert_allclose(p, p.T)
    np.testing.assert_allclose(p.sum(0), 1.0)
    assert np.linalg.eigvalsh(np.eye(len(h)) - p).min() > -1e-10
    np.testing.assert_allclose(_matched_weights(h, np.arange(len(h))), h)


def test_save_load_singletons_and_no_overwrite(tmp_path):
    m, y = prepare()
    path = tmp_path / "test.npz"
    m.save(path)
    b = pries.ContrastModel.load(path)
    np.testing.assert_array_equal(m.predict(y).prediction, b.predict(y).prediction)
    with pytest.raises(FileExistsError):
        m.save(path)
    t, l, _, _, y, ev = example()
    singleton = pries.prepare_contrast_model(t.iloc[:, :3], l.iloc[:3], y.index, ev)
    zero = singleton.predict(y * 0)
    np.testing.assert_array_equal(zero.calibration, 1.0)
    np.testing.assert_array_equal(zero.prediction, 0.0)
    plain = singleton.predict(y)
    np.testing.assert_array_equal(plain.matched_correction, 0.0)
    np.testing.assert_array_equal(plain.omission_envelope("b").gene_radius, 0.0)


def test_guardrails():
    t, l, b, p, y, e = example()
    make = pries.prepare_contrast_model
    with pytest.raises(ValueError, match="disjoint"):
        make(t, l, y.index, y.index)
    with pytest.raises(ValueError, match="cover"):
        make(t, l.iloc[1:], y.index, e)
    with pytest.raises(ValueError, match="Collapse"):
        make(t, l, y.index, e, blocks=b * 0)
    with pytest.raises(ValueError, match="unmeasured"):
        make(t, l, y.index, e, priors=p.rename(columns={"d": "a"}))
    with pytest.raises(ValueError, match="candidate roster|complete roster"):
        make(t, l, y.index, e, candidate_order=["a"])
    with pytest.raises(ValueError, match="Invalid|nonzero"):
        make(t * 0, l, y.index, e)
    m = make(t, l, y.index, e, blocks=b)
    with pytest.raises(ValueError, match="exactly"):
        m.predict(t)
    with pytest.raises(ValueError, match="Nonfinite"):
        m.predict(y * np.nan)
    with pytest.raises(KeyError):
        m.predict(y).omission_envelope("unknown")
    with pytest.raises(ValueError, match="evaluation genes"):
        m.predict(y).omission_envelope("a").program(pd.Series([1.0]))


@pytest.mark.parametrize("calibration", ["offset", "bounded"])
def test_spectral_refits_multi_query_and_no_held_out_information(calibration):
    t, l, b, _, y, e = example()
    studies = b.copy()
    studies[studies == 4] = 3
    ii = y.index
    order = list("bac")
    ref = pries.StudySpectrum(t.loc[ii], l, studies, b, candidate_order=order)
    for group in studies.unique():
        h = studies == group
        f = t.loc[e, ~h]
        fast = ref.hold_out(group, f.iloc[:, ::-1], calibration=calibration)
        direct = pries.prepare_contrast_model(
            t.loc[:, ~h], l[~h], ii, e, blocks=b[~h], candidate_order=order
        )
        truth = direct.predict(t.loc[ii, h], calibration=calibration)
        for key in [
            "coefficients",
            "prediction",
            "calibration",
            "signal_prediction",
            "deviation_prediction",
        ]:
            np.testing.assert_allclose(
                getattr(fast, key), getattr(truth, key), atol=1e-11, rtol=0
            )
        assert not set(fast.training_coefficients.index) & set(fast.prediction.columns)
        for stimulus in order:
            np.testing.assert_allclose(
                fast.omission(stimulus), truth.omission(stimulus), atol=1e-11, rtol=0
            )
            np.testing.assert_allclose(
                fast.omission_envelope(stimulus).gene_radius,
                truth.omission_envelope(stimulus).gene_radius,
                atol=1e-11,
                rtol=0,
            )
        with pytest.raises(ValueError, match="training units"):
            ref.hold_out(group, t.loc[e])
        with pytest.raises(ValueError, match="disjoint"):
            ref.hold_out(group, t.loc[ii, ~h])
    # Permute all test labels, and drastically change the two other held-out queries.
    h = studies == 0
    v = t.loc[ii].copy()
    v.iloc[:, 1:3] *= 9
    scrambled = l.copy()
    scrambled[h] = list("bca")
    altered = pries.StudySpectrum(v, scrambled, studies, b, candidate_order=order)
    base = ref.hold_out(0, t.loc[e, ~h], calibration=calibration)
    again = altered.hold_out(0, t.loc[e, ~h], calibration=calibration)
    np.testing.assert_allclose(
        again.prediction.iloc[:, 0], base.prediction.iloc[:, 0], atol=1e-11, rtol=0
    )
    np.testing.assert_allclose(
        again.coefficients.iloc[:, 0], base.coefficients.iloc[:, 0], atol=1e-11, rtol=0
    )


def test_spectrum_rejects_split_normalization_block():
    t, l, b, _, y, _ = example()
    bad = b.copy()
    bad.iloc[0] = 200
    with pytest.raises(ValueError, match="nested"):
        pries.StudySpectrum(t.loc[y.index], l, bad, b, candidate_order=list("abc"))


def test_bounded_step_against_explicit_press_and_contraction():
    m, y = prepare()
    fit = m.predict(y, calibration="bounded")
    d = m.basis_i
    penalty = np.diag(m.penalty)
    g = d.T @ d + penalty
    theta = np.linalg.solve(g, d.T @ y.values)
    step = np.linalg.solve(g, penalty @ theta)
    err = []
    slopes = []
    for i in range(len(d)):
        keep = np.arange(len(d)) != i
        left = d[keep]
        a = left.T @ left + penalty
        beta = np.linalg.solve(a, left.T @ y.values[keep])
        err.append(y.values[i] - d[i] @ beta)
        slopes.append(d[i] @ np.linalg.solve(a, penalty @ beta))
    err, slopes = np.row_stack(err), np.row_stack(slopes)
    t = ((err * slopes).sum(0) / (slopes**2).sum(0)).clip(-1.0, 1.0)
    np.testing.assert_allclose(fit.calibration, t, atol=1e-11)
    np.testing.assert_allclose(
        fit.prediction, m.basis_e @ (theta + step * t), atol=1e-11
    )
    assert np.all(((err - slopes * t) ** 2).sum(0) <= np.square(err).sum(0) + 1.0e-12)
    hat = d @ m.operator
    for x in [-1.0, *t, 1.0]:
        e = np.linalg.eigvalsh(hat + x * (hat - hat @ hat))
        assert e.min() > -1.0e-10 and e.max() <= 1.0 + 1.0e-10
    zero = m.predict(y * 0, calibration="bounded")
    np.testing.assert_array_equal(zero.calibration, 0.0)
    with pytest.raises(ValueError, match="calibration"):
        m.predict(y, calibration="automatic")


def test_complete_deletion_policies_and_gene_order():
    m, y = prepare()
    r = m.predict(y)
    for name in m.candidates:
        midpoint = r.omission_envelope(name)
        np.testing.assert_allclose(r.remaining(name), r.prediction + midpoint.center)
        np.testing.assert_allclose(
            r.omission(name), 0.5 * (midpoint.target_only + midpoint.all_lost)
        )
        weights = pd.Series({m.evaluation[0]: -1.0})
        np.testing.assert_allclose(
            midpoint.program(weights).upper,
            -midpoint.center.iloc[0] + midpoint.gene_radius.iloc[0],
        )
    # The older paired readout changes both directions by the same vector.
    d = r.exchange_omission("a") - r.exchange_omission("b")
    expected = np.outer(r.evaluation_signatures.b, r.coefficients.loc["b"]) - np.outer(
        r.evaluation_signatures.a, r.coefficients.loc["a"]
    )
    np.testing.assert_allclose(d, expected, atol=1e-12)


def test_panel_restriction_reconstructs_training_contrasts(tmp_path):
    t, l, b, p, y, e = example()
    m = pries.prepare_contrast_model(t, l, y.index, e, blocks=b, priors=p)
    path = tmp_path / "export.npz"
    m.save(path)
    small = y.index[::2]
    ev = e[1:]
    refit = pries.ContrastModel.load(path).restrict(small, ev)
    exact = pries.prepare_contrast_model(t, l, small, ev, blocks=b, priors=p)
    for mode in ("offset", "bounded"):
        r = refit.predict(y.loc[small], calibration=mode)
        expected = exact.predict(y.loc[small], calibration=mode)
        np.testing.assert_allclose(r.coefficients, expected.coefficients, atol=1.0e-11)
        np.testing.assert_allclose(r.prediction, expected.prediction, atol=1.0e-11)
        np.testing.assert_allclose(
            r.omission("b"), expected.omission("b"), atol=1.0e-11
        )
    with pytest.raises(ValueError, match="original role"):
        m.restrict(e, y.index)
    with pytest.raises(ValueError, match="original role"):
        m.restrict(small.append(small))


def test_sensitivity_identifiability_detects_additional_null_directions():
    m, _ = prepare()
    audit = m.identifiability()
    assert audit.score_identifiable.all() and audit.center_identifiable.all()
    assert audit.all_policies_identifiable.all()
    assert audit.nullity.eq(3).all() and audit.extra_nullity.eq(0).all()
    # Two signatures coincide on fitting genes. The summed evaluation program
    # below annihilates the first signature, while the vector does not.
    table = pd.DataFrame(
        {"u": [1.0, 2.0, 1.0, -1.0], "v": [1.0, 2.0, 0.0, 1.0]}, index=list("abij")
    )
    model = pries.prepare_contrast_model(
        table, pd.Series({"u": "A", "v": "B"}), ["a", "b"], ["i", "j"]
    )
    vec = model.identifiability()
    assert not vec.score_identifiable.any()
    assert not vec.center_identifiable.any()
    assert vec.extra_nullity.eq(1).all()
    scalar = model.identifiability(pd.Series({"i": 1.0, "j": 1.0}))
    assert scalar.loc["A", "all_policies_identifiable"]
    assert not scalar.loc["B", "center_identifiable"]
    with pytest.raises(ValueError, match="evaluation genes"):
        model.identifiability(pd.Series({"a": 1.0}))
