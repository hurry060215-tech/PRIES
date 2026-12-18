"""Second experiment. Same fit, explicit uncertainty about remaining variation."""

from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analysis.contrast.bench import (
    error_rows,
    fit_panel,
    method_summary,
    omission_predictions,
    omission_rows,
)
from analysis.contrast.donors import PAIR, held_panel, training_cv
from analysis.contrast.extension_data import human_panels, subset_study
from analysis.contrast.external import (
    check_coverage,
    query_panel,
    skin_panels,
    stromal_panels,
    symbols,
)
from analysis.contrast.studies import context_ids
from analysis.paper import reproduce as paper


def sign_scores(center, radius, actual):
    """Assess model-invariant signs. Boundary or observed ties get half credit."""
    stable = np.abs(center) > radius
    agreement = 0.5 + 0.5 * np.sign(center) * np.sign(actual)
    n = int(stable.sum())
    magnitude = np.argsort(-np.abs(center), kind="stable")[:n]
    return [
        len(center),
        n,
        n / len(center),
        np.mean(agreement),
        np.mean(agreement[stable]) if n else np.nan,
        np.mean(agreement[magnitude]) if n else np.nan,
        np.mean(radius),
        np.mean(np.abs(actual - center) <= radius),
    ]


def score_omission(panel, units, scores, aux, pair, truth, output, tag):
    pred = omission_predictions(scores, aux, pair)
    fit = aux["fit"]
    audit = []
    margin = np.zeros(len(units))
    vector = {
        "units": np.array(units, dtype=str),
        "genes": fit.prediction.index.to_numpy(str),
        "targets": np.array(pair, dtype=str),
    }
    for k in pair:
        env = fit.omission_envelope(k)
        paper.close(env.target_only, pred[k]["Drop_block"])
        paper.close(env.all_lost, pred[k]["Full_deviation"])
        pred[k]["Robust"] = env.center.values
        # Give each reference-level comparator the same block and midpoint
        # readouts. Any fixed priors contribute no within-stimulus deviation.
        j = aux["model"].candidates.get_loc(k)
        cols = aux["queries"].get_indexer(fit.coefficients.columns)
        if (cols < 0).any():
            raise ValueError("Duplicated or missing control axes")
        bounded = aux["bounded_fit"]
        env2 = bounded.omission_envelope(k)
        pred[k]["Bounded"] = env2.center.values[:, cols]
        pred[k]["Bounded_own"] = env2.target_only.values[:, cols]
        pred[k]["Bounded_full"] = env2.all_lost.values[:, cols]
        pred[k]["Bounded_signal"] = -np.outer(
            bounded.evaluation_signatures[k], bounded.coefficients.loc[k].values[cols]
        )
        vector["bounded_" + k] = pred[k]["Bounded"]
        vector["bounded_radius_" + k] = env2.gene_radius.values[:, cols]
        for label, (f, coef, h, q) in aux["profile_controls"].items():
            unit_weights = coef[:, cols]
            w = scores[label].weights
            target = h[:, j] > 0
            only = -f[:, target] @ unit_weights[target]
            if not target.any():
                only = -np.outer(q[:, j], w[j])
            deviation = scores[label].prediction - q @ w
            all_lost = -np.outer(q[:, j], w[j]) - deviation
            pred[k][label + "_own"] = only
            pred[k][label + "_midpoint"] = (only + all_lost) * 0.5
            pred[k][label + "_full"] = all_lost
        margin += paper.mse(env.target_only.values - env.all_lost.values) / 8
        radius = env.gene_radius.values
        for j, unit in enumerate(units):
            audit.append(
                (
                    panel,
                    unit,
                    k,
                    *sign_scores(env.center.values[:, j], radius[:, j], truth[k][:, j]),
                )
            )
            audit.append(
                (
                    panel,
                    unit,
                    k,
                    *sign_scores(
                        pred[k]["Bounded"][:, j],
                        vector["bounded_radius_" + k][:, j],
                        truth[k][:, j],
                    ),
                )
            )
        vector["center_" + k] = env.center.values
        vector["radius_" + k] = radius
    np.savez_compressed(output / "vectors" / f"{tag}.npz", **vector)
    df = omission_rows(pred, truth, units, panel)
    view = df.pivot(index="unit", columns="method", values="omit_mean").loc[units]
    paper.close(view.Robust, 0.5 * (view.Drop_block + view.Full_deviation) - margin)
    centered_gain = (
        sum(paper.mse(pred[k]["Bounded_own"] - pred[k]["Bounded_full"]) for k in pair)
        / 8
    )
    paper.close(
        view.Bounded, 0.5 * (view.Bounded_own + view.Bounded_full) - centered_gain
    )
    signs = pd.DataFrame(
        audit,
        columns=[
            "panel",
            "unit",
            "omitted",
            "n_genes",
            "stable",
            "fraction_stable",
            "all_accuracy",
            "stable_accuracy",
            "equal_count_magnitude_accuracy",
            "mean_radius",
            "observed_fraction_inside",
        ],
    )
    signs["estimator"] = np.tile(["Robust", "Bounded"], len(signs) // 2)
    return df, signs


def challenge_human(data, inputs, out):
    responses = []
    omitted = []
    signs = []
    for study, unit, frame, pair, support in human_panels(data, inputs):
        source = subset_study(data, study)
        lig, meta, matrix, ev = source
        ii, ee = check_coverage(frame.index, matrix, ev)
        # Nothing from the test response on E is supplied. Repeated queries are independent columns.
        scores, aux = fit_panel(
            matrix.loc[ii.append(ee)],
            meta.ligand,
            context_ids(meta),
            frame.loc[ii],
            ee,
            lig,
        )
        names = [study + "_" + unit + "_" + k for k in frame]
        target = [list(pair) if arm == "Combined" else [arm] for arm in frame]
        resp = error_rows(
            scores, target, frame.loc[ee].values, lig, names, [unit] * len(names), study
        )
        resp = resp.assign(
            n_infer=len(ii),
            n_eval=len(ee),
            n_ref=meta.study.nunique(),
            minimum=support,
            mode=np.where(
                resp.ligand.str.contains("+", regex=False), "combined", "single"
            ),
        )
        responses.append(resp)
        if pair is None:
            continue
        ab = frame.loc[ii, ["Combined"]]
        isolated = aux["model"].predict(ab)
        paper.close(isolated.prediction.values[:, 0], aux["fit"].prediction.Combined)
        paper.close(
            isolated.coefficients.values[:, 0], aux["fit"].coefficients.Combined
        )
        aux["fit"] = isolated
        j = frame.columns.get_loc("Combined")
        arm_scores = {
            name: type(value)(
                None if value.weights is None else value.weights[:, j : j + 1],
                None if value.prediction is None else value.prediction[:, j : j + 1],
            )
            for name, value in scores.items()
        }
        truth = {
            k: (frame.loc[ee, other] - frame.loc[ee, "Combined"]).values[:, None]
            for k, other in zip(pair, pair[::-1])
        }
        df, sg = score_omission(
            study, [unit], arm_scores, aux, pair, truth, out, study + "_" + unit
        )
        omitted.append(df.assign(minimum=support))
        signs.append(sg)
    resp = pd.concat(responses, ignore_index=True)
    paper.save(resp, out / "new_human_responses.tsv")
    cols = ["mse", "mae", "top1", "top2", "top3", "mrr"]
    by = resp.groupby(["panel", "mode", "method"])
    overview = by[cols].mean()
    overview["n"] = by.size()
    paper.save(overview.reset_index(), out / "new_human_summary.tsv")
    print(
        overview.reset_index()
        .query("method in ['Frozen','Residual','Contrast','Zero']")
        .round(6)
        .to_string(index=False),
        flush=True,
    )
    # The four donors are the primary description. This separate sensitivity does not replace it.
    mac = omitted[:4]
    stable = pd.concat(mac, ignore_index=True)
    if set(stable.panel) != {"GSE168710"}:
        raise ValueError("Macrophage grouping changed")
    stable = stable[stable.minimum >= 20].assign(panel="GSE168710_atleast20")
    omitted.append(stable)
    paper.save(
        resp.query("panel=='GSE168710' and minimum>=20 and mode=='combined'")
        .groupby("method")[cols]
        .mean()
        .reset_index(),
        out / "macrophage_atleast20.tsv",
    )
    return omitted, signs


def revisit(data, raw, prior, inputs, out):
    omitted = []
    signs = []
    for panel, parts in [
        ("ASMC22", [(0, held_panel(raw))]),
        ("ASMC45_CV", training_cv(raw, prior)),
    ]:
        for fold, (train, labels, blocks, fixed, ev, order, y) in parts:
            units = y["Combined"].columns.tolist()
            scores, aux = fit_panel(
                train,
                labels,
                blocks,
                y["Combined"].loc[~ev],
                train.index[ev],
                order,
                priors=fixed,
            )
            truth = {
                PAIR[0]: (y["IL17"] - y["Combined"]).values[ev],
                PAIR[1]: (y["IL13"] - y["Combined"]).values[ev],
            }
            df, sg = score_omission(
                panel, units, scores, aux, PAIR, truth, out, f"{panel}_{fold}"
            )
            omitted.append(df)
            signs.append(sg)
    for panel, unit, pair, d in [*skin_panels(data, inputs), *stromal_panels(inputs)]:
        c = d["ab"].to_frame(unit)
        _, scores, aux = query_panel(data, c, [unit], list(pair), panel)
        e = aux["model"].evaluation
        truth = {
            pair[0]: (d["b"] - d["ab"]).loc[e].values[:, None],
            pair[1]: (d["a"] - d["ab"]).loc[e].values[:, None],
        }
        df, sg = score_omission(
            panel, [unit], scores, aux, pair, truth, out, panel + "_" + unit
        )
        omitted.append(df)
        signs.append(sg)
    z = np.load(paper.CK / "asmc_contrasts.npz", allow_pickle=False)
    hgnc = symbols().reindex(z["genes"])
    y = {
        name: pd.DataFrame(
            z[name][hgnc.notna()], index=hgnc.dropna().values, columns=z["ids"]
        )
        for name in ["IL13", "IL17", "Combined"]
    }
    _, scores, aux = query_panel(data, y["Combined"], z["ids"], list(PAIR), "ASMC23")
    e = aux["model"].evaluation
    truth = {
        PAIR[0]: (y["IL17"] - y["Combined"]).loc[e].values,
        PAIR[1]: (y["IL13"] - y["Combined"]).loc[e].values,
    }
    df, sg = score_omission("ASMC23", z["ids"], scores, aux, PAIR, truth, out, "ASMC23")
    omitted.append(df)
    signs.append(sg)
    return omitted, signs


def immune(data, inputs, out, workers):
    source = subset_study(data, "GSE202186")
    m = paper.read(inputs / "immune/immune_units.tsv")
    df = pd.read_csv(inputs / "immune/immune_lfc.tsv.gz", sep="\t", index_col=0)
    np.testing.assert_array_equal(df.columns, m.sig_id)
    if (
        len(m) != 282
        or not m.Organism.eq("Mus musculus").all()
        or not m.Project.eq("ImmDic").all()
        or set(m.dataAcc) != {"GSE202186"}
        or not set(m.target).issubset(source[0])
    ):
        raise ValueError("Unexpected ImmDic axis")
    t0 = time.perf_counter()

    def score(j):
        k = m.iloc[j]
        query = df.iloc[:, [j]].dropna()
        obs, _, aux = query_panel(source, query, [k.sig_id], [k.target], "ImmDic")
        return obs.assign(
            cell=k["Celltype.cellline"], calibration=aux["fit"].calibration.iloc[0]
        )

    scores = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, frame in enumerate(pool.map(score, range(len(m))), 1):
            scores.append(frame)
            if i % 50 == 0:
                print("ImmDic", i, round(time.perf_counter() - t0, 1), "s", flush=True)
    raw = pd.concat(scores, ignore_index=True)
    paper.save(raw, out / "immune_units.tsv")
    cols = ["mse", "mae", "top1", "top3", "mrr"]
    avg = method_summary(raw, cols, cluster=False)
    paper.save(avg, out / "immune_comparison.tsv")
    paper.save(
        raw.groupby(["ligand", "method"])[cols].mean().reset_index(),
        out / "immune_ligands.tsv",
    )
    print(
        "Mouse stress test",
        raw.groupby("method")[cols].mean().round(6).to_string(),
        sep="\n",
        flush=True,
    )


def all_omissions(data, args, out):
    earlier, sg1 = revisit(data, args.asmc, args.prior, args.inputs, out)
    new, sg2 = challenge_human(data, args.inputs, out)
    vals = pd.concat([*earlier, *new], ignore_index=True)
    signs = pd.concat([*sg1, *sg2], ignore_index=True)
    paper.save(vals, out / "omissions.tsv")
    paper.save(signs, out / "signs.tsv")
    cols = [
        "omit_first",
        "omit_second",
        "omit_mean",
        "omit_mae",
        "common_axis",
        "direction_axis",
    ]
    summaries = []
    bounded_comparisons = []
    for label, table in vals.groupby("panel"):
        clustered = label in ("ASMC22", "ASMC45_CV", "ASMC23")
        summaries.append(
            method_summary(table, cols, cluster=clustered, candidate="Robust")
        )
        bounded_comparisons.append(
            method_summary(table, cols, cluster=clustered, candidate="Bounded")
        )
    paired = pd.concat(summaries, ignore_index=True).rename(
        columns={"contrast": "robust"}
    )
    paper.save(paired, out / "paired.tsv")
    paper.save(
        pd.concat(bounded_comparisons, ignore_index=True).rename(
            columns={"contrast": "bounded"}
        ),
        out / "paired_bounded.tsv",
    )
    paper.save(
        signs.groupby(["panel", "estimator"])[
            [
                "fraction_stable",
                "all_accuracy",
                "stable_accuracy",
                "equal_count_magnitude_accuracy",
                "observed_fraction_inside",
            ]
        ]
        .mean()
        .reset_index(),
        out / "stability.tsv",
    )
    print(
        "Mean omission MSE",
        vals.pivot_table(index="panel", columns="method", values="omit_mean")[
            [
                "Zero",
                "Frozen",
                "Residual",
                "No_exchange",
                "Contrast",
                "Drop_block",
                "Full_deviation",
                "Robust",
                "Bounded",
            ]
        ]
        .round(6)
        .to_string(),
        sep="\n",
        flush=True,
    )


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ["archive", "asmc", "prior", "inputs", "out"]:
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    (out / "vectors").mkdir()
    paper.verify_inputs()
    data = paper.read_archive(args.archive, out)
    all_omissions(data, args, out)
    immune(data, args.inputs, out, args.workers)
    checks = {
        "decision_sha256": paper.sha(Path(__file__).parent / "robust_decision.md"),
        "equal_endpoint_loss_identity_verified": True,
        "unseen_human_panels": ["GSE168710", "GSE232168", "GSE305982", "GSE288312"],
        "excluded_while_scoring": "GSE69639",
        "mouse_stress_test_n": 282,
    }
    (out / "checks.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    main()
