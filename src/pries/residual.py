"""Optional joint ridge with within-stimulus deviations from training profiles."""

import numpy as np
import pandas as pd
from scipy.linalg import solve

from picn.response_fit import _rows


def _joint_ridge(x, deviations, y):
    """One common design for all query columns. Only fitting genes enter here."""
    lam = 0.05 * np.square(x).sum(axis=0).mean()
    mu = np.square(deviations).sum(axis=0).mean()
    if not np.isfinite(lam + mu) or lam <= 0:
        raise ValueError("Expected finite training scales and a nonzero reference")
    if mu == 0:
        # No replicate variation. The reference prediction reduces to ordinary PRIES.
        w = np.linalg.solve(x.T @ x + lam * np.eye(x.shape[1]), x.T @ y)
        return w, np.zeros((deviations.shape[1], y.shape[1])), lam, mu
    design = np.column_stack((x, deviations))
    gram = design.T @ design
    penalty = np.repeat([lam, mu], [x.shape[1], deviations.shape[1]])
    gram[np.diag_indices_from(gram)] += penalty
    solution = solve(gram, design.T @ y, assume_a="pos")
    return solution[: x.shape[1]], solution[x.shape[1] :], lam, mu


def fit_residual_response(
    q, query_inference, evaluation_genes, training_profiles, profile_labels
):
    """Fit PRIES with a second ridge term for variation within each stimulus.

    q is a gene-by-candidate DataFrame. training_profiles contains gene-by-unit
    contrasts from reference studies only. profile_labels is a Series mapping
    each training column to its candidate in q. For these candidates q must hold
    the corresponding training means. Other q columns can be fixed priors.
    Keep every query study or donor out of both training inputs before calling.

    query_inference is a gene-indexed Series or gene-by-query DataFrame, disjoint
    from evaluation_genes. The outputs follow its dimensionality. Use the signed
    candidate coefficients for ranking. Omission of k predicts -q_E[k] * w[k],
    holding the deviation contribution fixed. Only the total prediction includes
    both terms. This experimental function leaves fit_response unchanged.
    """
    single = isinstance(query_inference, pd.Series)
    query = query_inference.to_frame() if single else query_inference
    if not isinstance(query, pd.DataFrame):
        raise TypeError("Expected a query Series or DataFrame")
    genes = query.index
    evaluation_genes = pd.Index(evaluation_genes)
    if len(genes.intersection(evaluation_genes)):
        raise ValueError("Inference genes overlap evaluation genes")
    y = _rows(query, genes)
    ordered = genes.append(evaluation_genes)
    reference = _rows(q, ordered)
    training = _rows(training_profiles, ordered).copy()
    ids = training_profiles.columns
    if (
        not isinstance(profile_labels, pd.Series)
        or not profile_labels.index.is_unique
        or profile_labels.isna().any()
        or set(profile_labels.index) != set(ids)
    ):
        raise ValueError(
            "Profile labels must identify every training column exactly once"
        )
    labels = q.columns.get_indexer(profile_labels.reindex(ids))
    if (labels < 0).any():
        raise ValueError("Unknown training candidate")

    # Center on training means only. A candidate with one observation adds no variation.
    for j in np.unique(labels):
        cols = np.flatnonzero(labels == j)
        block = training[:, cols]
        avg = block.mean(axis=1)
        if not np.allclose(avg, reference[:, j], rtol=1e-6, atol=1e-10):
            raise ValueError(
                f"Reference does not match training mean for {q.columns[j]}"
            )
        centered = block - avg[:, None]
        centered[np.all(block == block[:, :1], axis=1)] = 0.0
        training[:, cols] = centered

    n = len(genes)
    w, u, lam, mu = _joint_ridge(reference[:n], training[:n], y)
    signal = reference[n:] @ w
    deviation = training[n:] @ u

    def output(array, index):
        if single:
            return pd.Series(array[:, 0], index=index)
        return pd.DataFrame(array, index=index, columns=query.columns)

    return {
        "task": "B_query_conditioned",
        "method": "residual_ridge",
        "experimental": True,
        "signal_penalty": lam,
        "deviation_penalty": mu,
        "coefficients": output(w, q.columns),
        "deviation_coefficients": output(u, ids),
        "signal_prediction": output(signal, evaluation_genes),
        "deviation_prediction": output(deviation, evaluation_genes),
        "prediction": output(signal + deviation, evaluation_genes),
    }
