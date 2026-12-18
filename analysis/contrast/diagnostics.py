"""Stress tests of the fixed model, no alternative selected by these scores."""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import pries
from analysis.contrast.bench import Scores, fit_panel, method_summary
from analysis.contrast.donors import held_panel, training_cv
from analysis.contrast.studies import context_ids
from analysis.corpus_keys import verified_header
from analysis.light.studies import split_studies
from analysis.paper import reproduce as paper
from pries.contrast import _matched_weights


def rank(x):
    s = np.linalg.svd(x, compute_uv=False)
    tol = s[0] * max(x.shape) * np.finfo(float).eps
    return int((s > tol).sum()), float(s[-1]), float(s[0]), float(tol)


def audit_geometry(tag, model):
    k = len(model.candidates)
    codes, inv = np.unique(model.membership, return_inverse=True)
    h = (inv[:, None] == np.arange(len(codes))).astype(float)
    xi, xe = model.basis_i, model.basis_e
    ri, re = xi[:, k:], xe[:, k:]
    extra = ~model.candidates.isin(model.candidates[codes])

    def condensed(d):
        return np.column_stack([d[:, :k][:, extra], d[:, model.membership] + d[:, k:]])

    ir = rank(condensed(xi))
    er = rank(condensed(xe))
    expanded = rank(xi)
    if ir[0] != len(inv) + extra.sum() or er[0] != len(inv) + extra.sum():
        raise ValueError(
            "A reference has additional null directions. Re-assess the invariance claim."
        )
    if xi.shape[1] - expanded[0] != len(codes):
        raise ValueError("Unexpected centered nullity")
    paper.close(ri @ h, 0.0)
    paper.close(re @ h, 0.0)
    group_mask = np.linspace(0.1, 0.9, len(codes))[inv]
    invariant = np.max(np.abs(re @ (group_mask[:, None] * h)))
    paper.close(invariant, 0.0)
    old_exchange = re @ (_matched_weights(h, model.blocks) - h)
    # Evaluate a mask that changes only the first observation of a repeated label.
    first = np.flatnonzero(np.bincount(inv)[inv] > 1)[0]
    changed = np.linalg.norm(re[:, first])
    if changed == 0:
        raise ValueError("Expected nonzero example shift")
    return {
        "panel": tag,
        "signal_columns": k,
        "raw_profiles": len(inv),
        "measured_signals": len(codes),
        "fitting_genes": len(xi),
        "evaluation_genes": len(xe),
        "compact_rank_I": ir[0],
        "compact_rank_E": er[0],
        "compact_min_singular_I": ir[1],
        "compact_min_singular_E": er[1],
        "expanded_columns": xi.shape[1],
        "expanded_rank_I": expanded[0],
        "expanded_nullity": xi.shape[1] - expanded[0],
        "rank_tolerance": expanded[-1],
        "max_abs_RX_centered": np.max(np.abs(ri @ h)),
        "max_abs_RE_centered": np.max(np.abs(re @ h)),
        "group_mask_max_abs_shift": invariant,
        "example_profile_mask_l2_shift": changed,
        "exchange_mask_max_abs_shift": np.max(np.abs(old_exchange)),
    }


def geometry_checks(data, raw, prior, out):
    lig, meta, matrix, ev = data
    dev = split_studies(meta)
    rows = []
    for name, keep in [
        ("Archive_736", np.ones(len(meta), bool)),
        ("Development_438", dev),
    ]:
        m = pries.prepare_contrast_model(
            matrix.loc[:, keep],
            meta.ligand[keep],
            matrix.index[~ev],
            matrix.index[ev],
            blocks=context_ids(meta)[keep],
            candidate_order=lig,
        )
        rows.append(audit_geometry(name, m))
    for fold, parts in [(0, held_panel(raw)), *training_cv(raw, prior)]:
        t, l, b, p, e, roster, _ = parts
        m = pries.prepare_contrast_model(
            t, l, t.index[~e], t.index[e], blocks=b, priors=p, candidate_order=roster
        )
        rows.append(audit_geometry("ASMC22" if not fold else f"ASMC45_F{fold}", m))
    df = pd.DataFrame(rows)
    paper.save(df, out / "invariance.tsv")
    print(
        df[
            [
                "panel",
                "expanded_rank_I",
                "expanded_nullity",
                "group_mask_max_abs_shift",
                "exchange_mask_max_abs_shift",
            ]
        ].to_string(index=False),
        flush=True,
    )


def original_units(inputs, meta):
    path = (
        inputs
        / "picn_scop_manuscript_redesign_20261209"
        / "reference"
        / "diff.merge.gz"
    )
    units = paper.read(paper.ANALYSIS / "locks/source_contrasts.tsv")
    all_names = verified_header(path, units.source_contrast)
    keys = (
        units[units.retained]
        .set_index("source_contrast", verify_integrity=True)
        .unit_id
    )
    table = pd.read_csv(
        path,
        sep="\t",
        skiprows=1,
        names=["symbol", *all_names],
        usecols=["symbol", *keys.index],
        index_col="symbol",
    )
    table = table.replace([np.inf, -np.inf], np.nan)
    values = pd.DataFrame(
        {col: table.loc[:, keys.index[keys == col]].mean(1) for col in meta.index}
    )
    if not values.index.is_unique:
        raise ValueError("Ambiguous gene mapping")
    return values


def leakage_groups(meta, x):
    """Connect shared source identifiers and high cosine fitting profiles, never using E."""
    groups = {s: s for s in meta.study.unique()}

    def root(v):
        while groups[v] != v:
            v = groups[v]
        return v

    edges = []

    def merge(s, t, reason, score):
        if s == t:
            return
        a, b = root(s), root(t)
        groups[max(a, b)] = min(a, b)
        edges.append((s, t, reason, score))

    source = paper.read(paper.ANALYSIS / "locks/source_contrasts.tsv")
    tagmap = {}
    for row in source[source.retained].itertuples():
        s = meta.loc[row.unit_id, "study"]
        for tag in re.findall(
            r"GSE[0-9]+|E-[A-Z]+-[0-9]+|(?:SRP|ERP|DRP|PRJNA|PRJEB)[0-9]+",
            row.source_contrast,
        ):
            if tag in tagmap:
                merge(s, tagmap[tag], "shared_source", np.nan)
            tagmap[tag] = s
    gram = x.T @ x
    norm = np.sqrt(gram.diagonal())
    adj = gram / np.outer(norm, norm)
    for i, j in np.argwhere(np.triu(adj, k=1) > 0.95):
        merge(meta.study.iloc[i], meta.study.iloc[j], "cosine_I", adj[i, j])
    ids = meta.study.map(root)
    return ids, pd.DataFrame(
        edges, columns=["study1", "study2", "reason", "cosine"]
    ).drop_duplicates()


def basic_rows(name, meta, te, scores, obs, reference, groups):
    rows = []
    for method, obj in scores.items():
        if method not in ("Frozen", "Residual", "Contrast", "Zero"):
            continue
        for j, i in enumerate(np.flatnonzero(te)):
            finite = np.isfinite(obs[:, j])
            if not finite.any():
                raise ValueError("Missing all outcomes")
            loss = paper.mse(obs[finite, j] - obj.prediction[finite, j])
            label = meta.ligand.iloc[i]
            ranks = (
                paper.rank_credit(reference, obj.weights[:, j], [label])
                if obj.weights is not None
                else {}
            )
            rows.append(
                [
                    name,
                    meta.index[i],
                    groups.iloc[i],
                    label,
                    method,
                    loss,
                    ranks.get("top1"),
                    ranks.get("top3"),
                    ranks.get("mrr"),
                    int(finite.sum()),
                ]
            )
    return pd.DataFrame(
        rows,
        columns=[
            "panel",
            "unit",
            "study",
            "ligand",
            "method",
            "mse",
            "top1",
            "top3",
            "mrr",
            "scored_genes",
        ],
    )


def group_recheck(data, clusters, raw):
    lig, meta, t, ev = data
    i, e = t.index[~ev], t.index[ev]
    y = t.values
    blocks = context_ids(meta)
    vals = t.loc[i]
    spec = pries.StudySpectrum(vals, meta.ligand, clusters, blocks, candidate_order=lig)
    # All outcomes remain outside the fit. A raw masked version scores finite observations only.
    f = t.loc[e]
    held_truth = raw.loc[e, meta.index].values
    rows = []
    for s in np.unique(clusters):
        test = clusters.eq(s).values
        tr = ~test
        truth = f.loc[:, test].values
        result = spec.hold_out(s, f.loc[:, tr])
        q = np.column_stack([y[:, tr & meta.ligand.eq(k).values].mean(1) for k in lig])
        g = q[~ev].T @ q[~ev]
        w = np.linalg.solve(
            g + 0.05 * np.mean(g.diagonal()) * np.eye(len(g)),
            q[~ev].T @ vals.loc[:, test].values,
        )
        base = {
            "Frozen": Scores(w, q[ev] @ w),
            "Contrast": Scores(result.coefficients.values, result.prediction.values),
        }
        rows.append(basic_rows("clustered", meta, test, base, truth, lig, clusters))
        rows.append(
            basic_rows(
                "clustered_observed",
                meta,
                test,
                base,
                held_truth[:, test],
                lig,
                clusters,
            )
        )
    return pd.concat(rows, ignore_index=True)


def reserve_stress(data, raw, out):
    lig, meta, matrix, ev = data
    dev = split_studies(meta)
    train = raw.loc[:, dev]
    keep = train.notna().mean(1) >= 0.95
    train_members = raw.index[keep].sort_values()
    if train_members.hasnans:
        raise ValueError("Missing gene symbol")
    # Unit membership and 23 targets remain fixed. Only the gene universe and split are rebuilt.
    new = raw.loc[train_members]
    original = raw.loc[matrix.index]
    paper.close(original.fillna(0), matrix)
    rng = np.random.default_rng(20261218)
    masks = [
        ("reserve_replayed", original, ev),
        ("reserve_reverse", original, ~ev),
        ("training_gene_filter", new, np.arange(len(new)) % 2 == 1),
    ]
    for j in range(5):
        m = ev.copy()
        rng.shuffle(m)
        masks.append((f"reserve_random{j + 1}", original, m))
    rows = []
    for tag, table, e in masks:
        a = table.fillna(0.0)
        models, _ = fit_panel(
            a.loc[:, dev],
            meta.ligand[dev],
            context_ids(meta)[dev],
            a.loc[~e, ~dev],
            a.index[e],
            lig,
        )
        obs = table.loc[e, ~dev].values
        rows.append(basic_rows(tag, meta, ~dev, models, obs, lig, meta.study))
        if tag == "reserve_replayed":
            rows.append(
                basic_rows(
                    "reserve_zero_fill",
                    meta,
                    ~dev,
                    models,
                    np.nan_to_num(obs),
                    lig,
                    meta.study,
                )
            )
            seen = meta.cell.isin(meta.loc[dev, "cell"]) | meta.cell.isna()
            block_seen = seen.groupby(meta.study).transform("any")
            units = meta.index[~dev & ~block_seen]
            subset = rows[-1][rows[-1].unit.isin(units)].copy()
            rows.append(subset.assign(panel="reserve_new_cell_names"))
    paper.save(
        pd.DataFrame(
            {
                "gene": new.index,
                "role": np.where(np.arange(len(new)) % 2 == 1, "evaluate", "fit"),
            }
        ),
        out / "training_filter_genes.tsv",
    )
    return pd.concat(rows, ignore_index=True)


def study_stress(data, inputs, out):
    _, meta, t, ev = data
    raw = original_units(inputs, meta)
    cl, links = leakage_groups(meta, t.values[~ev])
    paper.save(links, out / "linked_studies.tsv")
    paper.save(meta.assign(unit=meta.index, cluster=cl), out / "clusters.tsv")
    groups = group_recheck(data, cl, raw)
    reserve = reserve_stress(data, raw, out)
    rows = pd.concat([groups, reserve], ignore_index=True)
    paper.save(rows, out / "stress_units.tsv")
    pairs = method_summary(rows, ["mse", "top1", "top3", "mrr"], skip_macro=True)
    paper.save(pairs, out / "stress_intervals.tsv")
    summary = rows.groupby(["panel", "method"])[
        ["mse", "top1", "top3", "mrr", "scored_genes"]
    ].mean()
    print("Clusters", cl.nunique(), "sources", len(links), flush=True)
    print(
        summary.reset_index()
        .query("method in ['Contrast','Frozen']")[
            ["panel", "method", "mse", "top1", "scored_genes"]
        ]
        .round(5)
        .to_string(index=False),
        flush=True,
    )
    return len(links), cl.nunique()


@threadpool_limits.wrap(limits=1)
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["out", "archive", "asmc", "prior"]:
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    path = args.out.resolve()
    path.mkdir(exist_ok=False, parents=True)
    paper.verify_inputs()
    t = time.perf_counter()
    data = paper.read_archive(args.archive, path)
    geometry_checks(data, args.asmc, args.prior, path)
    a, b = study_stress(data, args.archive, path)
    checks = {
        "linked_pairs": a,
        "independent_index_groups": int(b),
        "elapsed_s": time.perf_counter() - t,
    }
    (path / "checks.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    main()
