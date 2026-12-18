"""External GSE255828 challenge. Treatment is known, subject correspondence is not."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analysis.contrast.bench import error_rows, fit_panel, omission_predictions
from analysis.contrast.extension_data import landmark_cpm, subset_study
from analysis.contrast.external import check_coverage
from analysis.contrast.studies import context_ids
from analysis.paper import reproduce as paper
from pries import contrast_costs, linkage_bounds

STUDY = "GSE255828"
PAIR = ("IL17A", "TNFA")
ARMS = {
    "Control": "control",
    "IL17A": "IL17A",
    "IFNg": "IFNG",
    "IFNa": "IFNA",
    "TNFa": "TNFA",
    "IL17A+TNFa": "combined",
    "IL4": "IL4",
    "IL13": "IL13",
}


def libraries(folder):
    fields = {}
    rows = list(
        csv.reader(
            (Path(__file__).parent / "keys/GSE255828_axes.txt")
            .read_text(encoding="utf8")
            .splitlines(),
            delimiter="\t",
        )
    )
    for line in rows:
        if len(line) < 2:
            continue
        if line[0] == "!Sample_title":
            fields["title"] = line[1:]
        elif line[0] == "!Sample_geo_accession":
            fields["accession"] = line[1:]
        elif line[0] == "!Sample_characteristics_ch1" and line[1].startswith(
            "treatment: "
        ):
            fields["condition"] = [
                ARMS[x.removeprefix("treatment: ")] for x in line[1:]
            ]
    m = pd.DataFrame(fields)
    keys = m.title.str.extract(
        r"^(?P<library>[0-9]+)_[ACGT]+_S[0-9]+_L(?P<lane>[0-9]+)$"
    )
    m = pd.concat([m, keys], axis=1)
    g = m.groupby("library")
    if (
        len(m) != 800
        or m.isna().any().any()
        or not m.accession.is_unique
        or not m.title.is_unique
        or not g.size().eq(2).all()
        or not g.lane.nunique().eq(2).all()
        or not g.condition.nunique().eq(1).all()
    ):
        raise ValueError(
            "GEO records could not be collapsed unambiguously to count columns"
        )
    groups = g.condition.first()
    if set(groups) != set(ARMS.values()) or not groups.value_counts().eq(50).all():
        raise ValueError("Unbalanced condition groups")
    filename = folder / "GSE255828_ddsHTSeq_rawcounts.txt.gz"
    if (
        paper.sha(filename)
        != "1ffd771dada67a4eb4a47a61f7d885e450909069777858a53f5377d42fd771df"
    ):
        raise ValueError("Unexpected GSE255828 count file")
    with gzip.open(filename, "rt", encoding="utf8") as f:
        ids = next(csv.reader([next(f)], delimiter="\t"))
    if len(ids) != len(groups) or set(ids) != set(groups.index):
        raise ValueError("Count and treatment keys disagree")
    raw = pd.read_csv(
        filename,
        sep="\t",
        header=None,
        skiprows=1,
        names=["symbol", *ids],
        index_col="symbol",
    )
    raw = raw.groupby(level=0).sum()
    return raw, groups, m


def study_fit(data, table, groups, tag, output):
    lig, meta, matrix, ev = data
    ctrl = groups.index[groups == "control"]
    response = table.sub(table[ctrl].mean(1), axis=0)
    ii, ee = check_coverage(response.index, matrix, ev)
    single = groups.index[~groups.isin(["control", "combined"])]
    combo = groups.index[groups == "combined"]
    x = matrix.loc[ii.append(ee)]
    y = response.loc[ii, combo]
    # Main combined prediction is made before using either individual arm for scoring.
    models, aux = fit_panel(x, meta.ligand, context_ids(meta), y, ee, lig)
    out = omission_predictions(models, aux, PAIR)
    for k in PAIR:
        env = aux["fit"].omission_envelope(k)
        paper.close(env.target_only, out[k]["Drop_block"])
        paper.close(env.all_lost, out[k]["Full_deviation"])
        out[k]["Robust"] = env.center.values
        out[k]["Bounded"] = aux["bounded_fit"].omission(k).values
        j = lig.index(k)
        for key, (f, coef, h, q) in aux["profile_controls"].items():
            mask = h[:, j] > 0
            own = -f[:, mask] @ coef[mask]
            w = models[key].weights
            all_off = -np.outer(q[:, j], w[j]) - (models[key].prediction - q @ w)
            out[k][key + "_own"] = own
            out[k][key + "_midpoint"] = (own + all_off) * 0.5
    # The common control cancels in the evaluation contrast.
    ab = response.loc[ee, combo].values
    comparisons = []
    for k, peer in zip(PAIR, PAIR[::-1]):
        single_ids = groups.index[groups == peer]
        single_truth = response.loc[ee, single_ids].values
        costs = {
            name: contrast_costs(ab, single_truth, arr) for name, arr in out[k].items()
        }
        comparisons.append(costs)
    bounds = []
    for name in comparisons[0]:
        for direction, items in [
            (PAIR[0], comparisons[:1]),
            (PAIR[1], comparisons[1:]),
            ("both", comparisons),
        ]:
            vals = linkage_bounds(
                [item["Robust"] for item in items], [item[name] for item in items]
            )
            bounds.append(dict(panel=tag, direction=direction, comparator=name, **vals))
    group = pd.DataFrame(
        {
            k: response.loc[:, groups.index[groups == k]].mean(1)
            for k in ARMS.values()
            if k != "control"
        }
    )
    summaries = []
    for set_name, frame, targets in [
        ("combined", response.loc[:, combo], [list(PAIR)] * len(combo)),
        ("single", response.loc[:, single], [[groups.loc[k]] for k in single]),
        (
            "condition_single",
            group.drop(columns="combined"),
            [[k] for k in group if k != "combined"],
        ),
        ("condition_combined", group[["combined"]], [list(PAIR)]),
    ]:
        if set_name == "combined":
            scores = models
        else:
            scores, other = fit_panel(
                x, meta.ligand, context_ids(meta), frame.loc[ii], ee, lig
            )
        row = error_rows(
            scores,
            targets,
            frame.loc[ee].values,
            lig,
            frame.columns,
            [STUDY] * len(targets),
            tag,
        )
        summaries.append(row.assign(scope=set_name, n_infer=len(ii), n_eval=len(ee)))
        if set_name == "condition_combined":
            change = omission_predictions(scores, other, PAIR)
            mean_errors = {}
            for target, remaining in zip(PAIR, PAIR[::-1]):
                change[target]["Robust"] = other["fit"].omission(target).values
                change[target]["Bounded"] = other["bounded_fit"].omission(target).values
                actual = (group.loc[ee, remaining] - group.loc[ee, "combined"]).values
                mean_errors[target] = {
                    key: paper.mse(pred.ravel() - actual)
                    for key, pred in change[target].items()
                }
            mean_table = pd.DataFrame(mean_errors).rename_axis("method").reset_index()
            mean_table["mean_mse"] = mean_table[list(PAIR)].mean(1)
            mean_table["panel"] = tag
    np.savez_compressed(
        output / f"{tag}_predictions.npz",
        units=combo.to_numpy(str),
        genes=ee.to_numpy(str),
        response=aux["fit"].prediction.values,
        coefficients=aux["fit"].coefficients.values,
        ligands=np.asarray(lig, dtype=str),
        omit_IL17A=out["IL17A"]["Robust"],
        omit_TNFA=out["TNFA"]["Robust"],
    )
    return pd.concat(summaries, ignore_index=True), pd.DataFrame(bounds), mean_table


def run(data, inputs, out):
    data = subset_study(data, STUDY)
    raw, groups, m = libraries(inputs)
    paper.save(m, out / "library_keys.tsv")
    cpm = landmark_cpm(raw, data)
    table = np.log2(1 + cpm)
    high = raw.loc[cpm.index, groups.index[groups == "control"]].mean(1) >= 10
    pieces = [
        study_fit(data, table.loc[high], groups, STUDY, out),
        study_fit(data, table, groups, STUDY + "_all", out),
    ]
    score, bounds, means = [pd.concat(p, ignore_index=True) for p in zip(*pieces)]
    paper.save(score, out / "response.tsv")
    paper.save(means, out / "mean_contrast.tsv")
    paper.save(bounds, out / "assignment.tsv")
    g = score.groupby(["panel", "scope", "method"])
    table = g[["mse", "mae", "top1", "top2", "top3", "mrr", "n_infer", "n_eval"]].mean()
    table["n"] = g.size()
    summary = table.reset_index()
    paper.save(summary, out / "summary.tsv")
    print(
        summary.query(
            "panel=='GSE255828' and method in ['Frozen','Contrast','Residual','Bounded','Profile']"
        )
        .round(6)
        .to_string(index=False)
    )
    print(
        bounds.query(
            "comparator=='Frozen' or (panel=='GSE255828' and direction=='both' and comparator in ['Residual','Contrast','Drop_block','Full_deviation','Scaled_profile_midpoint','Bounded'])"
        )[
            [
                "panel",
                "direction",
                "comparator",
                "min_delta",
                "max_delta",
                "min_reduction_pct",
                "max_reduction_pct",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print(
        means.query(
            "panel=='GSE255828' and method in ['Frozen','Robust','Bounded','Contrast','Residual','Drop_block','Full_deviation']"
        ).to_string(index=False)
    )
    checks = {
        "n_records": len(m),
        "count_libraries": len(groups),
        "n_complete_per_condition": 50,
        "assumed_pairings": 0,
        "baseline": "mean control log2 expression",
        "decision_sha256": paper.sha(Path(__file__).parent / "skin_decision.md"),
    }
    (out / "checks.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf8"
    )


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("out", "archive", "inputs"):
        p.add_argument("--" + key, required=True, type=Path)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    paper.verify_inputs()
    run(paper.read_archive(args.archive, out), args.inputs, out)


if __name__ == "__main__":
    main()
