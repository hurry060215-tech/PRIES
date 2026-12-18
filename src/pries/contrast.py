"""Conditional responses and parallel-culture contrasts from one ridge factorization.

The default intervention closes only a channel. Explicit omission requests
for applied stimuli use the center of a component-level sensitivity set.
It addresses a change between parallel arms. The paired-exchange experiment is
available separately. Neither quantity describes withdrawal in the same culture.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve

from picn.response_fit import _rows


def _keyed(values, keys, name):
    if not isinstance(values, pd.Series) or not values.index.is_unique:
        raise ValueError(f"{name} must be a Series with unique training column IDs")
    if values.isna().any() or set(values.index) != set(keys):
        raise ValueError(f"{name} must cover exactly the training columns")
    return values.loc[keys]


def _group_means(x, codes, counts):
    """Average columns. The supplied group codes must be contiguous."""
    sums = np.zeros((len(counts), x.shape[0]))
    np.add.at(sums, codes, x.T)
    return (sums / counts[:, None]).T


def _matched_weights(u, blocks):
    """Replace coefficients by the mean of the other arms of the same block."""
    counts = np.bincount(blocks)
    sums = np.zeros((len(counts), u.shape[1]))
    np.add.at(sums, blocks, u)
    peers = counts[blocks] - 1
    # An unmatched sample carries no information about a matched difference.
    return np.divide(
        (sums[blocks] - u), peers[:, None], out=u.copy(), where=peers[:, None] > 0
    )


def _operator(x, penalty):
    """Map fitting responses to coefficients, holding the training design fixed."""
    g = x.T @ x
    g[np.diag_indices_from(g)] += penalty
    return cho_solve(
        cho_factor(g, lower=True, check_finite=False), x.T, check_finite=False
    )


def _loo_components(x, operator, theta, y, k):
    """Response-deleted predictions for both parts, with fixed design and penalties."""
    diagonal = np.einsum("ij,ji->i", x, operator)
    signal_diagonal = np.einsum("ij,ji->i", x[:, :k], operator[:k])
    if np.min(1.0 - diagonal) <= np.finfo(float).eps * 50:
        raise ValueError("Ill-conditioned fit-gene deletion")
    fitted = x @ theta
    residual = (y - fitted) / (1.0 - diagonal[:, None])
    q_deleted = x[:, :k] @ theta[:k] - signal_diagonal[:, None] * residual
    r_deleted = y - residual - q_deleted
    return q_deleted, r_deleted


def _calibration(q_deleted, r_deleted, y):
    """Bound the common correction in magnitude by the fitted deviation."""
    numerator = np.sum(r_deleted * (y - q_deleted), axis=0)
    denominator = np.sum(r_deleted**2, axis=0)
    usable = denominator > np.finfo(float).eps * np.sum(y**2, axis=0)
    return np.clip(
        np.divide(numerator, denominator, out=np.ones_like(numerator), where=usable),
        0.0,
        2.0,
    )


def _deleted_tangent(deleted_error, slope, diagonal, slope_diag):
    """Exact fitted-value slope when response g has been left out of its own fit."""
    return (slope - slope_diag[:, None] * deleted_error) / (1.0 - diagonal[:, None])


def _press_step(deleted_error, deleted_slope):
    """Minimize squared PRESS on the bounded one-step filter family."""
    numerator = np.sum(deleted_error * deleted_slope, axis=0)
    denominator = np.sum(deleted_slope**2, axis=0)
    usable = denominator > np.finfo(float).eps * np.sum(deleted_error**2, axis=0)
    return np.clip(
        np.divide(numerator, denominator, out=np.zeros_like(numerator), where=usable),
        -1.0,
        1.0,
    )


def _bounded_fit(x, op, penalty, y, theta):
    # H = X B. With A = X'X + Lambda and B = inv(A) X',
    # B' Lambda B = H - H^2. Only two diagonals are needed for all deletions.
    diagonal = np.einsum("ij,ji->i", x, op)
    if np.min(1.0 - diagonal) <= np.finfo(float).eps * 50:
        raise ValueError("Ill-conditioned fit-gene deletion")
    diag_j = np.einsum("ji,ji,j->i", op, op, penalty)
    error = y - x @ theta
    direction = op @ error
    deleted_error = error / (1.0 - diagonal[:, None])
    deleted_slope = _deleted_tangent(deleted_error, x @ direction, diagonal, diag_j)
    gamma = _press_step(deleted_error, deleted_slope)
    return theta + direction * gamma, gamma


@dataclass
class OmissionEnvelope:
    """Sensitivity to loss of other stimuli's within-class deviations.

    Endpoints here are model policies. They are not probabilistic statements
    about the measured intervention. Each remaining stimulus gets one common
    retention fraction across genes, so project before taking absolute values.
    """

    center: pd.DataFrame
    target_only: pd.DataFrame
    all_lost: pd.DataFrame
    other_deviations: dict

    @property
    def gene_radius(self):
        width = np.zeros(self.center.shape)
        for d in self.other_deviations.values():
            width += np.abs(d)
        return pd.DataFrame(
            width / 2, index=self.center.index, columns=self.center.columns
        )

    def program(self, loadings):
        """Sharp bounds on a specified weighted gene sum, one row per query."""
        if (
            not isinstance(loadings, pd.Series)
            or not loadings.index.is_unique
            or loadings.empty
            or not loadings.index.isin(self.center.index).all()
        ):
            raise ValueError("Supply a Series keyed to unique evaluation genes")
        l = loadings.reindex(self.center.index, fill_value=0.0).to_numpy(float)
        if not np.isfinite(l).all() or not np.any(l):
            raise ValueError("Program weights must be finite and nonzero")
        mid = l @ self.center.values
        radius = np.zeros_like(mid)
        for d in self.other_deviations.values():
            radius += 0.5 * np.abs(l @ d)
        return pd.DataFrame(
            {
                "center": mid,
                "lower": mid - radius,
                "upper": mid + radius,
                "sign_stable": np.abs(mid) > radius,
            },
            index=self.center.columns,
        )


@dataclass
class ContrastFit:
    """All tables are indexed by candidate, reference unit or held-out gene."""

    coefficients: pd.DataFrame
    deviation_coefficients: pd.DataFrame
    prediction: pd.DataFrame
    signal_prediction: pd.DataFrame
    deviation_prediction: pd.DataFrame
    calibration: pd.Series
    matched_correction: pd.DataFrame
    evaluation_signatures: pd.DataFrame
    _r_e: np.ndarray
    _membership: np.ndarray

    def omission_envelope(self, candidate):
        """Sensitivity set for an explicitly nominated, known applied component.

        The nominated component is removed with its own deviation. Other
        signal means and the shared calibration offset are held fixed. Each
        other deviation can be lost by any fraction in [0,1]. The returned
        center minimizes worst-case squared loss over this sensitivity set.
        """
        if candidate not in self.coefficients.index:
            raise KeyError(f"Unknown candidate {candidate}")
        components = {}
        for j, key in enumerate(self.coefficients.index):
            idx = self._membership == j
            if idx.any():
                components[key] = (
                    self._r_e[:, idx] @ self.deviation_coefficients.values[idx]
                )
        target = components.pop(candidate, 0.0)
        negative = -np.outer(
            self.evaluation_signatures[candidate], self.coefficients.loc[candidate]
        )
        first = pd.DataFrame(
            negative - target,
            index=self.prediction.index,
            columns=self.prediction.columns,
        )
        last = negative - self.deviation_prediction
        return OmissionEnvelope((first + last) / 2, first, last, components)

    def channel_closure(self, candidate):
        """Remove only this fitted component, retaining the calibration offset."""
        return self.omission_envelope(candidate).target_only

    def intervene(self, candidate, *, mode="channel", applied=False):
        """Predict change on evaluation genes without refitting.

        Use parallel only for an experimentally specified component present in
        every query column. Presence is supplied by the caller, never inferred
        from ranking or a nonzero weight.
        """
        if mode == "channel":
            return self.channel_closure(candidate)
        if mode != "parallel":
            raise ValueError("Choose mode='channel' or 'parallel'")
        if applied is not True:
            raise ValueError("Parallel omission requires a known applied stimulus (applied=True)")
        return self.omission_envelope(candidate).center

    def omission(self, candidate):
        """Compatibility shorthand explicitly nominating an applied stimulus."""
        return self.intervene(candidate, mode="parallel", applied=True)

    def exchange_omission(self, candidate):
        """Predicted remaining arm minus combination, with no query refit.

        First experiment only. The matched correction is shared by alternative
        omissions and requires a meaningful exchange of reference partners.
        It need not be invariant to equivalent unregularized representations
        if the blocks contain different sets of treatments.
        """
        if candidate not in self.coefficients.index:
            raise KeyError(f"Unknown candidate {candidate}")
        signal = np.outer(
            self.evaluation_signatures[candidate], self.coefficients.loc[candidate]
        )
        return -self.matched_correction - signal

    def remaining(self, candidate):
        """Predicted response in the parallel culture without the named component."""
        return self.prediction + self.omission(candidate)


@dataclass
class ContrastModel:
    """Reusable reference for one specified set of fitting and evaluation genes."""

    inference: pd.Index
    evaluation: pd.Index
    candidates: pd.Index
    training_ids: pd.Index
    blocks: np.ndarray
    membership: np.ndarray
    basis_i: np.ndarray
    basis_e: np.ndarray
    penalty: np.ndarray
    operator: np.ndarray
    training_multiplier: np.ndarray | None = None

    def identifiability(self, loadings=None, *, tolerance=1.0e-10):
        """Test unpenalized fit equivalence for scores and omission maps.

        This is a linear-algebra diagnostic, not a statement about biological
        causality. With no loadings the full evaluation vector is tested. A
        signed gene program can remain invariant even if individual genes do not.
        """
        if not np.isfinite(tolerance) or not 0 < tolerance < 1:
            raise ValueError("Tolerance must lie between zero and one")
        x = self.basis_i
        f = self.basis_e
        if loadings is not None:
            if (
                not isinstance(loadings, pd.Series)
                or not loadings.index.is_unique
                or not loadings.index.isin(self.evaluation).all()
            ):
                raise ValueError("Supply a Series of weights on evaluation genes")
            l = loadings.reindex(self.evaluation, fill_value=0.0).to_numpy(float)
            if not np.isfinite(l).all() or not np.any(l):
                raise ValueError("Program weights must be finite and nonzero")
            f = l[None, :] @ f
        k = len(self.candidates)
        _, s, vh = np.linalg.svd(x, full_matrices=x.shape[0] < x.shape[1])
        rank = int((s > max(x.shape) * np.finfo(float).eps * s[0]).sum())
        null = vh[rank:].T
        residual = f[:, k:]
        total = residual @ null[k:]
        mass = np.sum(residual**2)

        def relative(shift, scale2):
            return float(np.linalg.norm(shift) / np.sqrt(scale2)) if scale2 > 0 else 0.0

        values = []
        for j in range(k):
            sub = self.membership == j
            block = residual[:, sub]
            effect = block @ null[k:][sub]
            own = f[:, j : j + 1] @ null[j : j + 1] + effect
            center = own + 0.5 * (total - effect)
            size = np.sum(block**2)
            own_size = np.sum(f[:, j] ** 2) + size
            center_size = own_size + 0.25 * max(0.0, mass - size)
            values.append(
                [
                    np.linalg.norm(null[j]),
                    relative(effect, size),
                    relative(own, own_size),
                    relative(center, center_size),
                ]
            )
        out = pd.DataFrame(
            values,
            index=self.candidates,
            columns=["score_null", "deviation_null", "target_only_null", "center_null"],
        )
        out["score_identifiable"] = out.score_null <= tolerance
        out["channel_identifiable"] = out.target_only_null <= tolerance
        out["center_identifiable"] = out.center_null <= tolerance
        # Each non-target deviation fraction is allowed to vary independently.
        bad = (out.deviation_null > tolerance).astype(int)
        out["all_policies_identifiable"] = (out.target_only_null <= tolerance) & (
            bad.sum() - bad == 0
        )
        out["design_rank"] = rank
        out["nullity"] = len(vh) - rank
        out["extra_nullity"] = len(vh) - rank - len(np.unique(self.membership))
        out["tolerance"] = tolerance
        return out

    def restrict(self, inference_genes, evaluation_genes=None):
        """Refit the reference on reported genes without shifting their roles.

        Reconstruct the original training contrasts from stored factors and
        undo block scaling before recomputing it on the new fitting panel.
        Use this only for a prespecified measurement panel or missing features.
        Never choose genes by agreement with the held-out response.
        """
        if self.training_multiplier is None:
            raise ValueError("This older export lacks the original block scales")
        i = pd.Index(inference_genes)
        e = self.evaluation if evaluation_genes is None else pd.Index(evaluation_genes)
        if (
            i.empty
            or e.empty
            or not i.is_unique
            or not e.is_unique
            or not i.isin(self.inference).all()
            or not e.isin(self.evaluation).all()
        ):
            raise ValueError(
                "Restrict each gene set to a nonempty unique subset of its original role"
            )
        basis = np.row_stack(
            [
                self.basis_i[self.inference.get_indexer(i)],
                self.basis_e[self.evaluation.get_indexer(e)],
            ]
        )
        k = len(self.candidates)
        values = (basis[:, self.membership] + basis[:, k:]) / self.training_multiplier
        genes = i.append(e)
        extras = np.flatnonzero(~np.isin(np.arange(k), self.membership))
        prior = (
            pd.DataFrame(basis[:, extras], index=genes, columns=self.candidates[extras])
            if len(extras)
            else None
        )
        return prepare_contrast_model(
            pd.DataFrame(values, index=genes, columns=self.training_ids),
            pd.Series(self.candidates[self.membership], index=self.training_ids),
            i,
            e,
            blocks=pd.Series(self.blocks, index=self.training_ids),
            priors=prior,
            candidate_order=self.candidates,
        )

    def predict(self, query, *, calibration="offset"):
        """Infer all responses, without test labels or evaluation outcomes.

        'offset' estimates a multiplier on the common deviation contribution.
        'bounded' uses the exact response-deleted error along the direction
        B (y - X theta) to update all coefficients by the same bounded step.
        """
        if isinstance(query, pd.Series):
            query = query.to_frame()
        if not isinstance(query, pd.DataFrame) or set(query.index) != set(
            self.inference
        ):
            raise ValueError(
                "Supply exactly the fitting genes in a Series or DataFrame"
            )
        y = _rows(query, self.inference)
        k = len(self.candidates)
        theta = self.operator @ y
        if calibration == "offset":
            q_del, r_del = _loo_components(self.basis_i, self.operator, theta, y, k)
            c = _calibration(q_del, r_del, y)
            multiplier = c
        elif calibration == "bounded":
            theta, c = _bounded_fit(self.basis_i, self.operator, self.penalty, y, theta)
            multiplier = 1.0
        else:
            raise ValueError("Choose calibration='offset' or 'bounded'")
        w, u = theta[:k], theta[k:]
        q, r = self.basis_e[:, :k], self.basis_e[:, k:]
        signal, deviation = q @ w, r @ u
        correction = r @ (u - _matched_weights(u, self.blocks))

        def frame(x, index):
            return pd.DataFrame(x, index=index, columns=query.columns)

        return ContrastFit(
            coefficients=frame(w, self.candidates),
            deviation_coefficients=frame(u, self.training_ids),
            prediction=frame(signal + deviation * multiplier, self.evaluation),
            signal_prediction=frame(signal, self.evaluation),
            deviation_prediction=frame(deviation, self.evaluation),
            calibration=pd.Series(c, index=query.columns, name="calibration"),
            matched_correction=frame(correction, self.evaluation),
            evaluation_signatures=pd.DataFrame(
                q.copy(), index=self.evaluation, columns=self.candidates
            ),
            _r_e=r,
            _membership=self.membership,
        )

    def save(self, path):
        """Write a new pickle-free model. Exported identifier axes use strings."""
        axes = {
            name: getattr(self, name).to_numpy(dtype=str)
            for name in ("inference", "evaluation", "candidates", "training_ids")
        }
        if any(len(np.unique(a)) != len(a) for a in axes.values()):
            raise ValueError("String conversion would merge identifiers")
        if set(axes["inference"]) & set(axes["evaluation"]):
            raise ValueError("String conversion would merge gene roles")
        with Path(path).open("xb") as stream:
            np.savez_compressed(
                stream,
                method="pries_paired_contrast_v1",
                **axes,
                blocks=self.blocks,
                membership=self.membership,
                basis_i=self.basis_i,
                basis_e=self.basis_e,
                penalty=self.penalty,
                operator=self.operator,
                **(
                    {"training_multiplier": self.training_multiplier}
                    if self.training_multiplier is not None
                    else {}
                ),
            )

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as z:
            if z["method"].item() != "pries_paired_contrast_v1":
                raise ValueError("Unexpected PRIES reference type")
            model = cls(
                *(
                    pd.Index(z[key])
                    for key in ("inference", "evaluation", "candidates", "training_ids")
                ),
                *(
                    z[key]
                    for key in (
                        "blocks",
                        "membership",
                        "basis_i",
                        "basis_e",
                        "penalty",
                        "operator",
                    )
                ),
            )
            if "training_multiplier" in z.files:
                model.training_multiplier = z["training_multiplier"]
        p, e, k, n = map(
            len,
            (model.inference, model.evaluation, model.candidates, model.training_ids),
        )
        if (
            min(p, e, k, n) < 1
            or model.basis_i.shape != (p, k + n)
            or model.basis_e.shape != (e, k + n)
            or model.operator.shape != (k + n, p)
            or model.penalty.shape != (k + n,)
            or model.blocks.shape != (n,)
            or model.membership.shape != (n,)
            or model.blocks.dtype.kind not in "iu"
            or model.membership.dtype.kind not in "iu"
            or (
                model.training_multiplier is not None
                and (
                    model.training_multiplier.shape != (n,)
                    or not np.isfinite(model.training_multiplier).all()
                    or np.any(model.training_multiplier <= 0.0)
                )
            )
            or len(model.inference.intersection(model.evaluation))
            or not all(
                a.is_unique
                for a in (
                    model.inference,
                    model.evaluation,
                    model.candidates,
                    model.training_ids,
                )
            )
            or any(
                not np.isfinite(x).all()
                for x in (model.basis_i, model.basis_e, model.operator, model.penalty)
            )
            or not np.array_equal(
                np.unique(model.blocks), np.arange(len(np.unique(model.blocks)))
            )
            or not np.isin(model.membership, np.arange(k)).all()
        ):
            raise ValueError("Invalid reference data or axes")
        return model


def prepare_contrast_model(
    training_profiles,
    profile_labels,
    inference_genes,
    evaluation_genes,
    *,
    blocks=None,
    priors=None,
    candidate_order=None,
):
    """Build a PRIES paired-contrast reference without using any query outcomes.

    training_profiles is a gene-by-unit DataFrame of signed contrasts. Exclude
    every query study or donor first. Supply labels and optional block IDs as
    Series keyed by training unit. Within each block, include at most one unit
    per stimulus. With no block information each profile is a singleton and
    only the matched-exchange correction vanishes. The midpoint may still move. Additional fixed priors can be
    provided as a gene-by-candidate DataFrame for unmeasured stimuli only.
    """
    ii, ee = pd.Index(inference_genes), pd.Index(evaluation_genes)
    if ii.empty or ee.empty or len(ii.intersection(ee)):
        raise ValueError("Fitting and evaluation genes must be nonempty and disjoint")
    genes = ii.append(ee)
    t = _rows(training_profiles, genes)
    ids = training_profiles.columns
    labels = _keyed(profile_labels, ids, "Profile labels")
    if blocks is None:
        block = np.arange(len(ids))
    else:
        block = pd.factorize(_keyed(blocks, ids, "Block IDs"), sort=False)[0]
    group, measured = pd.factorize(labels, sort=False)
    if pd.MultiIndex.from_arrays([block, group]).has_duplicates:
        raise ValueError("Collapse replicate rows within each block and stimulus first")
    n = len(ii)
    rms = np.sqrt(
        np.bincount(block, weights=np.sum(t[:n] ** 2, axis=0)) / np.bincount(block)
    )
    if not np.isfinite(rms).all() or np.any(rms <= 0):
        raise ValueError("All blocks require nonzero fitting-gene information")
    multiplier = np.median(rms) / rms[block]
    t = t * multiplier
    q = _group_means(t, group, np.bincount(group))
    r = t - q[:, group]
    if priors is not None:
        prior = _rows(priors, genes)
        if len(measured.intersection(priors.columns)):
            raise ValueError("Priors must be for unmeasured candidates")
        q = np.column_stack([q, prior])
        measured = measured.append(priors.columns)
    order = measured if candidate_order is None else pd.Index(candidate_order)
    if not order.is_unique or set(order) != set(measured):
        raise ValueError("Candidate order must be a permutation of the complete roster")
    q = q[:, measured.get_indexer(order)]
    basis = np.column_stack([q, r])
    x, f = basis[:n], basis[n:]
    norms = np.sum(x**2, axis=0)
    k = len(order)
    if not np.isfinite(norms).all() or np.any(norms[:k] == 0):
        raise ValueError(
            "All candidate signatures require finite nonzero fitting-gene information"
        )
    mu = norms[k:].mean()
    if mu <= np.finfo(float).eps * norms[:k].mean():
        # No training variation is estimable on fitting genes.
        x[:, k:] = 0.0
        mu = 1.0
    penalty = np.r_[0.05 * norms[:k], np.full(len(ids), mu)]
    op = _operator(x, penalty)
    return ContrastModel(
        ii,
        ee,
        order,
        ids,
        block,
        order.get_indexer(labels),
        x,
        f,
        penalty,
        op,
        multiplier,
    )
