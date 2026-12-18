"""Paired single-stimulus references, combined ASMC responses and parallel contrasts."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analysis.cohort_figures.archived_math import transform
from analysis.contrast.bench import (
    PROPOSED,
    error_rows,
    fit_panel,
    method_summary,
    omission_predictions,
    omission_rows,
)
from analysis.light.donors import DATA, training_donors
from analysis.paper import reproduce as paper

ARM_A, ARM_B = "IL13", "IL17A"
PAIR = (ARM_A, ARM_B)
N_PERM = 2000
SEED = 20261218


def prepare_profiles(atr, btr):
    if atr.shape != btr.shape or not atr.index.equals(btr.index):
        raise ValueError("Unequal paired references")
    if not atr.columns.equals(btr.columns):
        raise ValueError("Reorder both arms by the same donor key")
    n = atr.shape[1]
    columns = [f"{arm}_{i:03d}" for arm in PAIR for i in range(n)]
    return (
        pd.DataFrame(
            np.column_stack([atr.values, btr.values]), index=atr.index, columns=columns
        ),
        pd.Series(np.repeat(PAIR, n), index=columns),
        pd.Series(np.tile(np.arange(n), 2), index=columns),
    )


def held_panel(raw):
    d = np.load(paper.DESIGN, allow_pickle=False)
    z = np.load(paper.CK / "asmc_contrasts.npz", allow_pickle=False)
    np.testing.assert_array_equal(d["genes"], z["genes"])
    q = pd.DataFrame(d["Q"], index=d["genes"], columns=d["ligands"])
    old, labels = training_donors(raw, q, d["roles"])
    np.testing.assert_array_equal(labels, np.repeat(PAIR, 45))
    atr = pd.DataFrame(old.values[:, :45], index=q.index)
    btr = pd.DataFrame(old.values[:, 45:], index=q.index)
    train, targets, blocks = prepare_profiles(atr, btr)
    y = {
        name: pd.DataFrame(z[name], index=q.index, columns=z["ids"])
        for name in ("IL13", "IL17", "Combined")
    }
    return train, targets, blocks, q.iloc[:, 2:], d["roles"] == "evaluate", q.columns, y


def training_cv(raw, prior_path):
    """Relearn fold-dependent preprocessing and means, keeping the fixed candidate names."""
    expected = paper.read(DATA.parent / "DOWNLOADS.tsv").set_index("input")
    for name in ["context_units.tsv.gz", "asmc_symbols.tsv.gz"]:
        if paper.sha(DATA / name) != expected.loc["data/" + name, "sha256"]:
            raise ValueError(f"Unexpected ASMC file {name}")
    m = pd.read_csv(
        DATA / "asmc_split.tsv.gz", sep="\t", dtype={"donor": str}
    ).set_index("gsm")
    meta = m[m.split == "train"]
    c = pd.read_csv(DATA / "context_units.tsv.gz", sep="\t", dtype={"donor": str})
    folds = c.query("split=='training_CV' and scheme=='pooled'").set_index(
        "donor", verify_integrity=True
    )
    if (
        len(folds) != 45
        or set(meta.donor) != set(folds.index)
        or set(folds.fold) != set(range(1, 6))
    ):
        raise ValueError("CV membership mismatch")
    sample_ids = {k: f"CV{i + 1:02d}" for i, k in enumerate(sorted(folds.index))}
    ann = paper.read(DATA / "asmc_annotation.tsv.gz").set_index("probeID")
    symbols = (
        paper.read(DATA / "asmc_symbols.tsv.gz")
        .dropna()
        .drop_duplicates("targetENSG")
        .set_index("targetENSG")
        .targetHGNC
    )
    d = np.load(paper.DESIGN, allow_pickle=False)
    roster = pd.Index(d["ligands"])
    # The frozen Q is used only for a provenance assertion on the 28 prior columns.
    prior = pd.read_csv(
        prior_path,
        sep="\t",
        usecols=["target_gene", *roster[2:]],
        index_col="target_gene",
    ).loc[:, roster[2:]]
    test_prior = prior.loc[symbols.loc[d["genes"]]].to_numpy()
    check = (test_prior - test_prior.mean(0)) / test_prior.std(0)
    paper.close(check * d["Q"][:, :2].std(0, ddof=1).mean(), d["Q"][:, 2:])
    sig = [w + ".AVG_Signal" for w in meta.well]
    non_ab = meta[meta.role == "training"]
    det_fields = [w + ".Detection Pval" for w in non_ab.well]
    raw_array = pd.read_csv(
        raw, index_col=0, usecols=["Unnamed: 0", *sig, *det_fields], low_memory=False
    )
    x = np.log2(raw_array[sig].set_axis(meta.index, axis=1).clip(lower=1))
    det = raw_array[det_fields].set_axis(non_ab.index, axis=1)
    for fold in range(1, 6):
        held = folds.index[folds.fold == fold]
        tr = non_ab[~non_ab.donor.isin(held)]
        test = meta[meta.donor.isin(held)]
        if (
            set(tr.donor) & set(held)
            or len(held) != 9
            or tr.donor.nunique() != 36
            or "Combined" in set(tr.arm)
        ):
            raise ValueError("Invalid training split")
        keep = np.logical_or.reduce(
            [(det[g.index] < 0.01).sum(1) >= 18 for _, g in tr.groupby("arm")]
        )
        probes = ann.loc[ann.index.intersection(det.index[keep])]
        ref = np.sort(
            x.loc[probes.index[probes.gene_role == "infer"], tr.index].to_numpy(),
            axis=0,
        ).mean(1)
        z = transform(x[tr.index], probes, ref)
        roles = (
            probes.drop_duplicates("targetENSG")
            .set_index("targetENSG")
            .loc[z.index, "gene_role"]
        )
        g = tr.reset_index().pivot(index="donor", columns="arm", values="gsm")
        raw_arm = [z[g[a]].values - z[g.Vehicle].values for a in ["IL13", "IL17"]]
        keep = roles.index[symbols.reindex(roles.index).isin(prior.index)]
        pos = z.index.get_indexer(keep)
        atr, btr = [
            pd.DataFrame(arr[pos], index=keep, columns=g.index) for arr in raw_arm
        ]
        training, labels, blocks = prepare_profiles(atr, btr)
        values = prior.loc[symbols.loc[keep]].values
        target_sd = np.mean([a.mean(1).std(ddof=1) for a in (atr, btr)])
        pv = pd.DataFrame(
            (values - values.mean(0)) / values.std(0) * target_sd,
            index=keep,
            columns=roster[2:],
        )
        # Each query array is mapped separately through its own inference-probe anchors.
        # The scoring arms never enter a fitted quantity.
        zz = transform(x[test.index], probes, ref)
        idx = test.reset_index().pivot(index="donor", columns="arm", values="gsm")
        y_all = {
            a: zz[idx[a]].values - zz[idx.Vehicle].values
            for a in ["IL13", "IL17", "Combined"]
        }
        full_ev = roles.values == "evaluate"
        fixed = 0.5 * sum(
            paper.mse(
                (y_all[peer] - y_all["Combined"] + ref_arm.mean(1)[:, None])[full_ev]
            )
            for peer, ref_arm in zip(("IL17", "IL13"), raw_arm)
        )
        paper.close(fixed, folds.loc[idx.index, "mse"])
        ys = {
            name: pd.DataFrame(
                arr[pos], index=keep, columns=[sample_ids[k] for k in idx.index]
            )
            for name, arr in y_all.items()
        }
        yield (
            fold,
            (
                training,
                labels,
                blocks,
                pv,
                roles.loc[keep].values == "evaluate",
                roster,
                ys,
            ),
        )


def permute_readout(aux, output, measured, seed):
    """Reassign A/B training partners only in the readout, keeping the fit fixed."""
    fit, model = aux["fit"], aux["model"]
    u = fit.deviation_coefficients.values
    n = len(u) // 2
    r = model.basis_e[:, len(model.candidates) :]
    np.testing.assert_array_equal(model.blocks, np.tile(np.arange(n), 2))
    np.testing.assert_array_equal(model.membership, np.repeat([0, 1], n))
    errors = [output[k]["No_exchange"] - measured[k] for k in PAIR]
    sum_e = errors[0] + errors[1]
    base = 0.5 * sum(paper.mse(e) for e in errors)
    projection = r.T @ sum_e
    gram = r.T @ r
    rng = np.random.default_rng(seed)
    permutations = np.row_stack(
        [np.arange(n), *[rng.permutation(n) for _ in range(N_PERM)]]
    )
    remap = np.column_stack([n + permutations, np.argsort(permutations, axis=1)])
    losses = []
    for perm in np.array_split(remap, 20):
        delta = u[None, :, :] - u[perm]
        product = gram @ delta
        losses.append(base + np.sum(delta * (product - projection), axis=1) / len(r))
    observed = 0.5 * sum(paper.mse(output[k][PROPOSED] - measured[k]) for k in PAIR)
    vals = np.row_stack(losses)
    paper.close(observed, vals[0])
    return vals


def assess(panel, fold, parts, out):
    train, labels, blocks, priors, ev, order, ys = parts
    units = ys["Combined"].columns
    query = pd.concat(
        [
            ys[arm].loc[~ev].add_suffix("|" + arm)
            for arm in ["IL13", "IL17", "Combined"]
        ],
        axis=1,
    )
    scores, aux = fit_panel(
        train, labels, blocks, query, train.index[ev], order, priors=priors
    )
    # Predictions for each single/combined arm are columnwise independent.
    n = len(units)
    fit = aux["fit"]
    direct = aux["model"].predict(ys["Combined"].loc[~ev])
    paper.close(direct.coefficients, fit.coefficients.values[:, 2 * n :])
    paper.close(direct.prediction, fit.prediction.values[:, 2 * n :])
    arm_tables = []
    for j, (arm, targets) in enumerate(
        [("IL13", [ARM_A]), ("IL17", [ARM_B]), ("Combined", list(PAIR))]
    ):
        take = slice(j * n, (j + 1) * n)
        arm_scores = {
            name: type(entry)(
                None if entry.weights is None else entry.weights[:, take],
                None if entry.prediction is None else entry.prediction[:, take],
            )
            for name, entry in scores.items()
        }
        frame = error_rows(
            arm_scores,
            [targets] * n,
            ys[arm].values[ev],
            order,
            units,
            units,
            panel + "_" + arm,
        )
        arm_tables.append(frame.assign(fold=fold))
    aux["fit"] = direct
    output = omission_predictions(arm_scores, aux, PAIR)
    measured = {
        ARM_A: (ys["IL17"] - ys["Combined"]).values[ev],
        ARM_B: (ys["IL13"] - ys["Combined"]).values[ev],
    }
    omission = omission_rows(output, measured, units, panel).assign(fold=fold)
    permutation = permute_readout(aux, output, measured, SEED + fold)
    audit = pd.DataFrame(
        {
            "unit": units,
            "panel": panel,
            "fold": fold,
            "n_reference_donors": len(train.columns) // 2,
            "n_infer": int((~ev).sum()),
            "n_eval": int(ev.sum()),
            "n_candidates": len(order),
            "calibration": direct.calibration.values,
            "shift_rms": np.sqrt(paper.mse(direct.matched_correction.values)),
        }
    )
    # Save prediction vectors separately from measurements, including fit-only checks.
    np.savez_compressed(
        out / f"{panel}_{fold}_predictions.npz",
        units=units.to_numpy(str),
        genes=train.index[ev].to_numpy(str),
        response=direct.prediction.values,
        weights=direct.coefficients.values,
        ligands=np.asarray(order, dtype=str),
        shared_correction=direct.matched_correction.values,
        exchange_IL13=direct.exchange_omission(ARM_A).values,
        exchange_IL17A=direct.exchange_omission(ARM_B).values,
        omit_IL13=direct.omission(ARM_A).values,
        omit_IL17A=direct.omission(ARM_B).values,
    )
    if panel == "ASMC22":
        aux["model"].save(out / "PRIES_contrast_ASMC.npz")
        example = ys["Combined"].loc[~ev].iloc[:, [0]]
        example.to_csv(
            out / "example_combined.tsv",
            sep="\t",
            index_label="gene",
            lineterminator="\n",
        )
        table = paper.table("F3a_donors").query(
            "method_id=='Ridge' and status=='AVAILABLE'"
        )
        for contrast, metric, obs in [
            ("Combined", "recall_at_2", frame[frame.method == "Frozen"].top2),
            ("YAB-Y0", "mse", frame[frame.method == "Frozen"].mse),
            ("mean_two", "mse", omission[omission.method == "Frozen"].omit_mean),
        ]:
            ref = table[
                (table.contrast == contrast) & (table.metric == metric)
            ].set_index("display_id")
            paper.close(obs, ref.loc[units, "score"])
    return pd.concat(arm_tables, ignore_index=True), omission, audit, permutation


def donor_run(raw, prior_path, out):
    all_arms = []
    all_omit = []
    all_audits = []
    permutations = []
    for tag, panels in [
        ("ASMC22", [(0, held_panel(raw))]),
        ("ASMC45_CV", training_cv(raw, prior_path)),
    ]:
        perm = []
        for fold, parts in panels:
            arms, omit, audit, losses = assess(tag, fold, parts, out)
            all_arms.append(arms)
            all_omit.append(omit)
            all_audits.append(audit)
            perm.append(losses)
            print(
                "completed",
                tag,
                fold,
                "donors",
                len(audit),
                "genes",
                int(audit.n_eval.iloc[0]),
                flush=True,
            )
        pm = np.column_stack(perm).mean(1)
        perms = pd.DataFrame({"panel": tag, "draw": np.arange(len(pm)), "mean_mse": pm})
        permutations.append(perms)
    arms, omit, au, perm = [
        pd.concat(v, ignore_index=True)
        for v in (all_arms, all_omit, all_audits, permutations)
    ]
    p1 = method_summary(arms, ["mse", "mae", "top1", "top2", "mrr"], skip_macro=True)
    new = method_summary(
        arms,
        ["mse", "mae", "top1", "top2", "mrr"],
        skip_macro=True,
        candidate="Bounded",
    )
    paper.save(
        new.rename(columns={"contrast": "bounded"}), out / "paired_arms_bounded.tsv"
    )
    p2 = method_summary(
        omit,
        [
            "omit_first",
            "omit_second",
            "omit_mean",
            "omit_mae",
            "common_axis",
            "direction_axis",
        ],
    )
    for frame, name in [
        (arms, "arms"),
        (omit, "omissions"),
        (au, "folds"),
        (perm, "correspondence"),
        (p1, "paired_arms"),
        (p2, "paired_omission"),
    ]:
        paper.save(frame, out / (name + ".tsv"))
    for tag, group in perm.groupby("panel"):
        matched = group.loc[group.draw == 0, "mean_mse"].iloc[0]
        null = group.loc[group.draw > 0, "mean_mse"]
        print(
            "mapping diagnostic",
            tag,
            "paired",
            matched,
            "shuffled",
            null.mean(),
            "as good or lower",
            int((null <= matched).sum()),
            flush=True,
        )
    print(
        arms[arms.panel.str.endswith("Combined")]
        .groupby(["panel", "method"])[["mse", "top2"]]
        .mean()
        .round(7)
        .to_string()
    )
    print(
        omit.groupby(["panel", "method"])[
            ["omit_first", "omit_second", "omit_mean", "common_axis", "direction_axis"]
        ]
        .mean()
        .round(7)
        .to_string()
    )
    return au


@threadpool_limits.wrap(limits=1)
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--asmc", required=True, type=Path)
    parser.add_argument("--prior", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    paper.verify_inputs()
    args.out.mkdir(exist_ok=False, parents=True)
    audit = donor_run(args.asmc, args.prior, args.out)
    if len(audit) != 67 or len(audit.unit.unique()) != 67:
        raise ValueError("Unexpected ASMC denominator")
    checks = {
        "old_combined_all_22_verified": True,
        "old_fixed_cv_45_verified": True,
        "raw_sha256": paper.sha(args.asmc),
        "prior_sha256": paper.sha(args.prior),
        "decision_sha256": paper.sha(Path(__file__).parent / "decision.md"),
    }
    (args.out / "checks.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    main()
