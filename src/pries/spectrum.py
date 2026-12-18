"""Exact grouped deletion for the all-measured PRIES design.

A single eigendecomposition of the fitting-gene profile Gram matrix supports
different within-stimulus means, different regularization scales and exact
fit-gene deleted predictions in each study fold. Entire normalization blocks
must be excluded together. No outcome on evaluation genes enters the spectrum.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.linalg import eigh, solve

from picn.response_fit import _rows

from .contrast import (
    OmissionEnvelope,
    _calibration,
    _deleted_tangent,
    _keyed,
    _press_step,
)


@dataclass
class FoldPrediction:
    coefficients: pd.DataFrame
    prediction: pd.DataFrame
    calibration: pd.Series
    signal_prediction: pd.DataFrame
    deviation_prediction: pd.DataFrame
    training_coefficients: pd.DataFrame
    _evaluation: np.ndarray
    _scale: np.ndarray
    _labels: np.ndarray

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

    def omission_envelope(self, candidate):
        """Sensitivity set recovered from compressed training coefficients."""
        if candidate not in self.coefficients.index:
            raise KeyError(f"Unknown candidate {candidate}")
        parts = {}
        for label in self.coefficients.index:
            rows = self._labels == label
            f = self._evaluation[:, rows] * self._scale[rows]
            block = f @ self.training_coefficients.values[rows]
            mean = np.outer(f.mean(1), self.coefficients.loc[label])
            if label == candidate:
                own = -block
                full = -mean - self.deviation_prediction
            else:
                parts[label] = block - mean
        only = pd.DataFrame(own, index=full.index, columns=full.columns)
        return OmissionEnvelope((only + full) / 2, only, full, parts)


class StudySpectrum:
    """Cache of fitting genes for exact all-measured, whole-block refits.

    Construct with the fitting rows of every reference unit, then call hold_out
    with the ordered IDs of *all* units from the same study and evaluation
    profiles for the remaining training units. Withhold all rows of a study
    even if its cells give multiple context blocks. No fixed unmeasured priors
    are allowed in this solver.
    """

    def __init__(
        self, fitting_profiles, profile_labels, studies, blocks, *, candidate_order
    ):
        if not isinstance(fitting_profiles, pd.DataFrame):
            raise TypeError("Supply a fitting-gene by unit DataFrame")
        raw = _rows(fitting_profiles, fitting_profiles.index)
        self.genes = fitting_profiles.index
        self.units = fitting_profiles.columns
        self.studies = _keyed(studies, self.units, "Studies")
        self.candidates = pd.Index(candidate_order)
        labels = _keyed(profile_labels, self.units, "Profile labels")
        self.labels = labels
        keys = _keyed(blocks, self.units, "Block IDs")
        if not self.candidates.is_unique or set(self.candidates) != set(labels):
            raise ValueError("Invalid candidate roster")
        if pd.MultiIndex.from_arrays([keys, labels]).has_duplicates:
            raise ValueError("Expected one profile per block and stimulus")
        if self.studies.groupby(keys).nunique().max() > 1:
            raise ValueError("A normalization block must be nested within one study")
        self.block = pd.factorize(keys, sort=False)[0]
        self.rms = np.sqrt(
            np.bincount(self.block, weights=np.sum(raw**2, axis=0))
            / np.bincount(self.block)
        )
        if not np.isfinite(self.rms).all() or np.any(self.rms <= 0):
            raise ValueError("Invalid block scale")
        self.scale = self.rms[self.block]
        self.x = np.ascontiguousarray(raw / self.scale)
        gram = self.x.T @ self.x
        self.energy = gram.diagonal().copy()
        self.d, self.u = eigh(gram, check_finite=False, driver="evd")
        self.v = self.x @ self.u
        self.v2 = self.v**2

    def hold_out(self, study, training_evaluation, *, calibration="offset"):
        """Refit on the exact complement, predicting all profiles from study."""
        held = self.studies.eq(study).to_numpy()
        if not held.any() or held.all():
            raise ValueError("Unknown or empty fold")
        tr = self.units[~held]
        if not isinstance(training_evaluation, pd.DataFrame):
            raise TypeError("Expected an evaluation-gene by training-unit DataFrame")
        if set(training_evaluation.columns) != set(tr) or len(
            self.genes.intersection(training_evaluation.index)
        ):
            raise ValueError(
                "Provide only the training units on disjoint evaluation genes"
            )
        if not training_evaluation.columns.equals(tr):
            training_evaluation = training_evaluation.loc[:, tr]
        f = _rows(training_evaluation, training_evaluation.index)
        fold, design = self._weights(held, calibration)
        return self._predict(
            held, f, training_evaluation.index, fold, design, calibration
        )

    def _weights(self, held, calibration):
        # Do not read the query labels. H is the *training* incidence matrix
        # padded with zeros at all held rows.
        k = len(self.candidates)
        hi = self.candidates.get_indexer(self.labels.iloc[~held])
        h = np.zeros((len(held), k))
        h[np.flatnonzero(~held), hi] = 1.0
        counts = h.sum(0)
        if np.any(counts < 1):
            raise ValueError("A candidate has no remaining reference in this fold")
        q = (self.x @ h) / counts
        norm = np.sum(q * q, axis=0)
        mu = (self.energy[~held].sum() - counts @ norm) / (~held).sum()
        if np.any(norm <= 0) or mu <= np.finfo(float).eps * norm.mean():
            raise ValueError("Degenerate fold, use the direct solver")
        # Compressed normal equations are G_TT + mu I + H_T diag(delta) H_T'.
        # delta can be negative or zero. No inverse of diag(delta) is required.
        delta = 0.05 * norm - mu / counts
        shift = 1.0 / (self.d + mu)
        us = self.u[held]
        spectral_s = shift[:, None] * us.T
        spectral_h = shift[:, None] * (self.u.T @ h)
        ss = us @ spectral_s
        sh = us @ spectral_h
        si = solve(ss, np.eye(len(ss)), assume_a="pos", check_finite=False)
        # B and L have exactly zero rows at held positions. Suffix T denotes
        # remaining training indices, not a transpose.
        # B_T = (G_TT + mu I)^-1 G_TS, L_T = (G_TT + mu I)^-1 H_T.
        split = spectral_h - spectral_s @ (si @ sh)
        ks = self.u @ spectral_s
        base = -ks @ si
        low = self.u @ split
        base[held] = 0.0
        low[held] = 0.0
        wmat = h.T @ low
        small = solve(np.eye(k) + wmat * delta, np.eye(k), check_finite=False)
        w = small @ (h.T @ base)
        a = base - low @ (delta[:, None] * w)
        uq = a - h @ (w / counts[:, None])

        # Diagonal of the complete hat matrix and its signal part, without
        # constructing a fitting-gene by fitting-gene smoother.
        xs = self.v @ spectral_s
        xl = self.v @ split
        score_map = xl @ small.T
        diag = self.v2 @ shift - np.einsum("ij,ij->i", xs @ si, xs)
        diag -= np.einsum("ij,ij->i", xl * delta, score_map)
        diag_q = np.einsum("ij,ij->i", q, score_map)
        if np.min(1.0 - diag) <= 50 * np.finfo(float).eps:
            raise ValueError("Ill-conditioned gene deletion")
        y = self.x[:, held]
        err = (y - self.x @ a) / (1.0 - diag[:, None])
        if calibration == "offset":
            qdel = q @ w - diag_q[:, None] * err
            rdel = y - err - qdel
            c = _calibration(qdel, rdel, y)
        elif calibration == "bounded":
            # B' = X K - left right', where K is the full shifted spectral
            # inverse and the two low-rank corrections remove S and add the
            # signal penalties. Use row norms to get diag(B' Omega B).
            left = np.column_stack([xs @ si, (xl * delta) @ small])
            right = np.column_stack([ks, low])
            xkr = self.v @ (shift[:, None] * np.column_stack([spectral_s, split]))
            norm_b = self.v2 @ (shift**2) - 2 * np.einsum("ij,ij->i", xkr, left)
            norm_b += np.einsum("ij,ij->i", left @ (right.T @ right), left)
            diag_j = mu * norm_b + (score_map**2) @ delta
            # Apply the compressed inverse to Omega a without forming it.
            rhs = mu * a + h @ (delta[:, None] * w)
            step = self.u @ (shift[:, None] * (self.u.T @ rhs))
            step -= ks @ (si @ (ks.T @ rhs)) + low @ (
                delta[:, None] * (small @ (low.T @ rhs))
            )
            step[held] = 0.0
            c = _press_step(err, _deleted_tangent(err, self.x @ step, diag, diag_j))
            a += step * c
            w = h.T @ a
            uq = a - h @ (w / counts[:, None])
        else:
            raise ValueError("Choose calibration='offset' or 'bounded'")
        # Restore the same physical units as the direct fold fit. One positive
        # common training scale cancels in the total and the calibration.
        median = np.median(self.rms[np.unique(self.block[~held])])
        multiplier = self.scale[held] / median
        return (
            w * multiplier,
            a[~held] * multiplier,
            uq[~held] * multiplier,
            c,
        ), median / self.scale[~held]

    def _predict(self, held, f, eval_genes, fold, design, calibration):
        w, a, uq, c = fold
        d = f @ (uq * design[:, None])
        s = f @ ((a - uq) * design[:, None])
        names = self.units[held]
        return FoldPrediction(
            pd.DataFrame(w, index=self.candidates, columns=names),
            pd.DataFrame(
                s + d * (c if calibration == "offset" else 1.0),
                index=eval_genes,
                columns=names,
            ),
            pd.Series(c, index=names, name="calibration"),
            pd.DataFrame(s, index=eval_genes, columns=names),
            pd.DataFrame(d, index=eval_genes, columns=names),
            pd.DataFrame(a, index=self.units[~held], columns=names),
            f,
            design,
            self.labels.iloc[~held].to_numpy(),
        )
