"""Post-prediction representation audit. Evaluation truths enter projection bounds only.

The same frozen dictionary constrains *every* possible coefficient estimator.
A strict improvement over its least-squares residual cannot be achieved by
changing weights, regularization or a ranking rule on those columns alone.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from threadpoolctl import threadpool_limits

import pries
from analysis.contrast.donors import PAIR, held_panel, training_cv
from analysis.contrast.extension_data import landmark_cpm
from analysis.contrast.external import check_coverage
from analysis.contrast.skin import libraries
from analysis.contrast.studies import context_ids
from analysis.paper import reproduce as paper


def basis(x):
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    k = np.count_nonzero(s > s[0] * max(x.shape) * np.finfo(float).eps)
    return u[:, :k]


def outside(y, u):
    return paper.mse(y - u @ (u.T @ y))


def analyze(
    tag, units, clusters, y, old_means, new_means, old, new, signal, full_floor
):
    """Orthogonal decomposition, after all candidate predictions are fixed."""
    b = basis(old_means)
    bn = basis(new_means)
    both = basis(np.column_stack([old_means, new_means]))
    floor = outside(y, b)
    union_floor = outside(y, both)
    scaled_floor = outside(y, bn)
    paper.close(outside(old, b), 0.0)
    paper.close(outside(signal, bn), 0.0)
    previous = paper.mse(y - old)
    current = paper.mse(y - new)
    new_within = np.sum(np.square(b.T @ (y - new)), axis=0) / len(y)
    new_outside = outside(y - new, b)
    paper.close(current, new_within + new_outside)
    if (
        np.any(union_floor < full_floor - 1.0e-9)
        or np.any(new_outside < full_floor - 1.0e-9)
        or np.any(previous < floor - 1.0e-10)
    ):
        raise ValueError("Invalid nested spaces in " + tag)
    d = new - signal
    residual = y - signal
    shuffle_expectation = (
        paper.mse(residual) + paper.mse(d) - 2 * residual.mean(0) * d.mean(0)
    )
    # The final two allocations sum exactly to the observed reduction in MSE.
    table = pd.DataFrame(
        {
            "panel": tag,
            "unit": units,
            "cluster": clusters,
            "n_genes": len(y),
            "rank_frozen": b.shape[1],
            "rank_union": both.shape[1],
            "released_mse": previous,
            "new_mse": current,
            "oracle_frozen": floor,
            "oracle_scaled": scaled_floor,
            "oracle_union": union_floor,
            "oracle_all_profiles": full_floor,
            "same_fit_signal_only": paper.mse(residual),
            "shuffled_deviation_expectation": shuffle_expectation,
            "gain_within_old_span": previous - floor - new_within,
            "gain_outside_old_span": floor - new_outside,
        }
    )
    paper.close(
        table.gain_within_old_span + table.gain_outside_old_span, previous - current
    )
    return table


def reference_geometry(matrix, meta, lig, ev):
    raw = matrix.values
    h = (meta.ligand.to_numpy()[:, None] == np.asarray(lig)[None, :]).astype(float)
    block = pd.factorize(context_ids(meta))[0]
    rms = np.sqrt(
        np.bincount(block, weights=(raw[~ev] ** 2).sum(0)) / np.bincount(block)
    )
    scaled = raw[ev] * (np.median(rms) / rms[block])
    return raw[ev] @ (h / h.sum(0)), scaled @ (h / h.sum(0))


def study_part(data, checks):
    lig, meta, matrix, ev = data
    spec = pries.StudySpectrum(
        matrix.loc[~ev], meta.ligand, meta.study, context_ids(meta), candidate_order=lig
    )
    f = matrix.loc[ev]
    gram = f.values.T @ f.values
    precision = cho_solve(cho_factor(gram), np.eye(len(gram)))
    original = np.load(paper.CK / "loso_scores.npz", allow_pickle=False)
    old = original["Ridge"]
    scored = (
        paper.read(checks / "studies/LOSO_queries.tsv")
        .query("method=='Contrast'")
        .set_index("unit")
    )
    counts = set()
    rows = []
    for j, s in enumerate(np.unique(meta.study)):
        h = meta.study.eq(s).values
        held = meta.index[h]
        f_train = f.loc[:, ~h]
        fit = spec.hold_out(s, f_train)
        y = f.loc[:, h].values
        q, qn = reference_geometry(matrix.loc[:, ~h], meta.loc[~h], lig, ev)
        # Evaluate distance to the full training span via the Schur complement
        # of F'F. The E-side inverse is used only for this retrospective bound.
        floor = np.diag(np.linalg.inv(precision[np.ix_(h, h)])) / len(f)
        if h.sum() not in counts:
            paper.close(outside(y, basis(f_train.values)), floor)
            counts.add(h.sum())
        tab = analyze(
            "LOSO",
            held,
            [s] * len(held),
            y,
            q,
            qn,
            q @ old[h].T,
            fit.prediction.values,
            fit.signal_prediction.values,
            floor,
        )
        paper.close(tab.new_mse, scored.loc[held, "mse"])
        rows.append(tab)
        if (j + 1) % 100 == 0:
            print("projection", j + 1, flush=True)
    result = pd.concat(rows, ignore_index=True)
    reference = (
        paper.table("F2g_projection")
        .query("dataset=='LOSO' and method_id=='Ridge'")
        .iloc[0]
    )
    paper.close(result.oracle_frozen.mean(), reference.outside_mse)
    paper.close(result.released_mse.mean(), reference.total_mse)
    return result


def donors(data, checks, raw, prior):
    rows = []
    for tag, parts in [
        ("ASMC22", [(0, held_panel(raw))]),
        ("ASMC45_CV", training_cv(raw, prior)),
    ]:
        for fold, (t, l, b, p, e, order, query) in parts:
            ref = pries.prepare_contrast_model(
                t, l, t.index[~e], t.index[e], blocks=b, priors=p, candidate_order=order
            )
            fit = ref.predict(query["Combined"].loc[~e])
            units = fit.prediction.columns
            q0 = pd.concat([t.T.groupby(l).mean().T, p], axis=1)[order].to_numpy()
            x = q0[~e]
            g = x.T @ x
            w = np.linalg.solve(
                g + 0.05 * np.mean(g.diagonal()) * np.eye(len(g)),
                x.T @ query["Combined"].values[~e],
            )
            q = q0[e]
            qnew = fit.evaluation_signatures.values
            all_basis = basis(np.column_stack([t.values[e], p.values[e]]))
            y = query["Combined"].values[e]
            rows.append(
                analyze(
                    tag + "_response",
                    units,
                    units,
                    y,
                    q,
                    qnew,
                    q @ w,
                    fit.prediction.values,
                    fit.signal_prediction.values,
                    outside(y, all_basis),
                )
            )
            for i, (signal, peer) in enumerate(zip(PAIR, ["IL17", "IL13"])):
                response = query[peer].values[e] - y
                old = -np.outer(q[:, i], w[i])
                estimate = fit.omission(signal).values
                fitted_mean = -np.outer(qnew[:, i], fit.coefficients.loc[signal])
                df = analyze(
                    tag + "_omit_" + signal,
                    units,
                    units,
                    response,
                    q,
                    qnew,
                    old,
                    estimate,
                    fitted_mean,
                    outside(response, all_basis),
                )
                df["oracle_one_signature"] = outside(response, basis(q[:, i : i + 1]))
                rows.append(df)
    rows = pd.concat(rows, ignore_index=True)
    empirical = paper.read(checks / "robust/omissions.tsv").query("method=='Robust'")
    for key in ("ASMC22", "ASMC45_CV"):
        per = (
            rows[rows.panel.str.startswith(key + "_omit")]
            .groupby("unit")
            .new_mse.mean()
        )
        target = empirical[empirical.panel == key].set_index("unit")
        paper.close(per, target.loc[per.index, "omit_mean"])
    return rows


def outside_source(data, inputs, checks):
    lig, meta, matrix, ev = data
    rows = []
    raw, g, _ = libraries(inputs)
    cpm = landmark_cpm(raw, data)
    controls = g.index[g.eq("control")]
    keep = raw.loc[cpm.index, controls].mean(1) >= 10
    logc = np.log2(1 + cpm[keep])
    obs = logc.sub(logc[controls].mean(1), axis=0)
    ii, ee = check_coverage(obs.index, matrix, ev)
    mt = matrix.loc[ii.append(ee)]
    q, qn = reference_geometry(
        mt, meta, lig, np.r_[np.zeros(len(ii), bool), np.ones(len(ee), bool)]
    )
    b = basis(q)
    u = basis(np.column_stack([q, qn]))
    archive = paper.read(checks / "skin/response.tsv")
    for mode in ("single", "combined"):
        tab = archive.query(
            "panel=='GSE255828' and scope==@mode and method=='Contrast'"
        )
        y = obs.loc[ee, tab.unit.astype(str)].values
        rows.append(
            pd.DataFrame(
                {
                    "panel": "GSE255828_" + mode,
                    "unit": tab.unit,
                    "cluster": tab.ligand,
                    "n_genes": len(ee),
                    "new_mse": tab.mse,
                    "oracle_frozen": outside(y, b),
                    "oracle_union": outside(y, u),
                }
            )
        )
    z = np.load(inputs / "aifi.npz", allow_pickle=False)
    obs = z["y"]
    scored = paper.read(checks / "external/aifi_units.tsv")
    use = scored.query("mapping_group=='AIFI17' and method=='Contrast'").set_index(
        "unit"
    )
    for j, uid in enumerate(z["units"]):
        if uid not in use.index:
            continue
        ok = np.isfinite(obs[:, j])
        a, bn = reference_geometry(matrix.loc[ok], meta, lig, ev[ok])
        y = obs[ok & ev, j : j + 1]
        rows.append(
            pd.DataFrame(
                {
                    "panel": "AIFI17",
                    "unit": [uid],
                    "cluster": use.loc[uid, "ligand"],
                    "n_genes": len(y),
                    "new_mse": use.loc[uid, "mse"],
                    "oracle_frozen": outside(y, basis(a)),
                    "oracle_union": outside(y, basis(np.column_stack([a, bn]))),
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def summarize(rows, external):
    sub = rows[rows.panel.str.contains("_omit_")].copy()
    sub["panel"] = sub.panel.str.split("_omit_").str[0] + "_both_omissions"
    means = sub.groupby(["panel", "unit", "cluster"], as_index=False).mean(
        numeric_only=True
    )
    summary = []
    for key, x in pd.concat([rows, means, external], ignore_index=True).groupby(
        "panel"
    ):
        d = {"panel": key, "n": len(x)}
        for name in (
            "released_mse",
            "new_mse",
            "oracle_one_signature",
            "oracle_frozen",
            "oracle_scaled",
            "oracle_union",
            "oracle_all_profiles",
            "shuffled_deviation_expectation",
            "gain_within_old_span",
            "gain_outside_old_span",
        ):
            d[name] = x[name].mean()
        for name in ("oracle_frozen", "oracle_union"):
            a = x.new_mse.to_numpy(float)
            b = x[name].to_numpy(float)
            d[name + "_beaten"] = int((a < b).sum())
            d[name + "_pct"] = 100 * (1 - a.mean() / b.mean())
            if key.startswith("ASMC") or key == "LOSO":
                w = paper.cluster_weights(x.cluster)
                ci = np.quantile(100 * (1 - (w @ a) / (w @ b)), [0.025, 0.975])
                d[name + "_lo"], d[name + "_hi"] = ci
        summary.append(d)
    return pd.DataFrame(summary)


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("out", "archive", "inputs", "checks", "asmc", "prior"):
        p.add_argument("--" + k, type=Path, required=True)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    paper.verify_inputs()
    data = paper.read_archive(args.archive, out)
    core = pd.concat(
        [
            study_part(data, args.checks),
            donors(data, args.checks, args.asmc, args.prior),
        ],
        ignore_index=True,
    )
    ext = outside_source(data, args.inputs, args.checks)
    paper.save(core, out / "internal.tsv")
    paper.save(ext, out / "external.tsv")
    frame = summarize(core, ext)
    paper.save(frame, out / "bounds.tsv")
    print(
        frame[
            [
                "panel",
                "n",
                "new_mse",
                "oracle_frozen",
                "oracle_frozen_beaten",
                "oracle_frozen_pct",
                "oracle_union",
                "oracle_union_pct",
            ]
        ]
        .round(6)
        .to_string(index=False)
    )
    (out / "checks.json").write_text(
        json.dumps(
            {
                "scope": "retrospective projection diagnostic only",
                "frozen_projection_matches": True,
                "external_n": len(ext),
                "projected_predictions_used_in_training": False,
            },
            indent=2,
        ),
        encoding="utf8",
    )


if __name__ == "__main__":
    main()
