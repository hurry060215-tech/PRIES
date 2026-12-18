"""Tables are calculated from unrounded keyed data; no inference from image labels."""

from pathlib import Path
import os, sys, json, csv
import numpy as np, pandas as pd

root = Path(sys.argv[1]).resolve()
os.chdir(root)
tgt = Path(sys.argv[2]).resolve()
tgt.mkdir(parents=True, exist_ok=False)
audit = []


def rd(file):
    return pd.read_csv(
        (tgt.parent if file.startswith("data/") else root) / (file + ".tsv"),
        sep="\t",
        float_precision="round_trip",
    )


def scalar(x):
    assert len(x) == 1
    return x.iloc[0]


def fmt(a, n=4):
    return f"{a:.{n}f}" if np.isfinite(a) else "---"


def pc(a):
    return fmt(a * 100, 2)


def tab(i, title, cols, rows):
    if i == 2:
        return
    with (tgt / ("S" + ("9a" if i == 9 else str(i)) + ".tsv")).open(
        "x", encoding="utf8", newline=""
    ) as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        head = cols.replace("$\\Delta$", "delta_").replace("\\%", "%").split("|")
        w.writerow(head)
        for row in rows:
            assert len(row) == len(head), (i, row)
            w.writerow(row)


def pair(x, method, metric, scale=1, n=5):
    v = scalar(
        x[(x.comparator == method) & (x.metric == metric) & (x.weighting == "unit")]
    )
    return (
        f"{v.delta * scale:+.{n}f} [{v.lo95 * scale:+.{n}f}, {v.hi95 * scale:+.{n}f}]"
    )


d = rd("results/studies/LOSO_queries")
s = rd("results/studies/paired").query("panel=='LOSO'")
z = d.groupby("method").mean(numeric_only=True)
names = {
    "Zero": "Zero change",
    "Frozen": "Mean ridge",
    "Balanced_means": "Scaled means only",
    "OLS": "OLS on means",
    "Independent_NN": "Marginal NN",
    "Profile": "Profile ridge",
    "Scaled_profile": "Scaled profile ridge",
    "Scaled_profile_PRESS": "Scaled + PRESS",
    "Uncalibrated": "PRIES without calibration",
    "Contrast": "PRIES",
    "Bounded": "Bounded step",
}


def t1():
    for m, label in names.items():
        row = z.loc[m]
        yield [
            label,
            fmt(row.mse, 6),
            fmt(row.mae, 5),
            pc(row.top1),
            pc(row.top3),
            fmt(row.mrr),
            pair(s, m, "mse", 1, 6) if m != "Contrast" else "---",
        ]


tab(
    1,
    "Prediction and recovery across 736 study-excluded queries",
    "Fit|MSE|MAE|Top-1|Top-3|MRR|$\\Delta$MSE [95\\% interval]",
    t1(),
)
ligdir = Path("results/lignature")
assert json.loads((ligdir / "verification.json").read_text())[
    "current_PRIES_scores_match"
]
lz = rd(str(ligdir / "metrics")).groupby("method").mean(numeric_only=True)
lp = rd(str(ligdir / "paired"))
b = rd("results/representation/bounds")
tab(
    3,
    "Retrospective projection bounds on evaluation genes",
    "Evaluation set|Queries|Means|Both means|All profiles|PRIES|Below means|Below both",
    (
        [
            l,
            int(v.n),
            *[
                fmt(getattr(v, k), 5)
                for k in [
                    "oracle_frozen",
                    "oracle_union",
                    "oracle_all_profiles",
                    "new_mse",
                ]
            ],
            int(v.oracle_frozen_beaten),
            int(v.oracle_union_beaten),
        ]
        for (k, l) in [
            ("LOSO", "Study holdouts"),
            ("ASMC22_response", "ASMC holdout"),
            ("ASMC45_CV_response", "ASMC cross-validation"),
            ("AIFI17", "Blood contrasts"),
            ("GSE255828_single", "Skin, single"),
            ("GSE255828_combined", "Skin, combined"),
        ]
        for v in [scalar(b[b.panel == k])]
    ),
)
x = rd("results/donors/arms")


def t4():
    for k, l in names.items():

        def av(s, m):
            return x[(x.panel == s) & (x.method == k)][m].mean()

        yield [
            l,
            fmt(av("ASMC22_IL13", "mse"), 5),
            fmt(av("ASMC22_IL17", "mse"), 5),
            fmt(av("ASMC22_Combined", "mse"), 5),
            pc(av("ASMC22_Combined", "top2")),
            fmt(av("ASMC45_CV_Combined", "mse"), 5),
            pc(av("ASMC45_CV_Combined", "top2")),
        ]


tab(
    4,
    "Response prediction and combined-stimulus recovery in airway smooth muscle",
    "Fit|IL-13|IL-17A|Both|Recall@2|Both, CV|Recall@2, CV",
    t4(),
)
o = rd("results/robust/omissions")
op = rd("results/robust/paired")


def t5():
    for k, l in [
        ("Zero", "Zero"),
        ("Fixed", "Fixed unit weights"),
        ("Frozen", "Mean ridge"),
        ("No_exchange", "Mean term alone"),
        ("Drop_block", "Channel closure"),
        ("Full_deviation", "All deviations lost"),
        ("Profile_midpoint", "Profile midpoint"),
        ("Scaled_profile_midpoint", "Scaled midpoint"),
        ("Bounded", "Bounded step"),
        ("Robust", "PRIES midpoint"),
    ]:

        def oo(panel):
            return o[(o.panel == panel) & (o.method == k)].mean(numeric_only=True)

        a = oo("ASMC22")
        b = oo("ASMC45_CV")
        yield [
            l,
            *[
                fmt(v, 6)
                for v in [a.omit_first, a.omit_second, a.omit_mean, b.omit_mean]
            ],
            pair(op[op.panel == "ASMC22"], k, "omit_mean", 1, 6)
            if k != "Robust"
            else "---",
        ]


tab(
    5,
    "Errors for known omissions and alternative readouts",
    "Readout|Omit IL-13|Omit IL-17A|Average|CV average|$\\Delta$MSE [95\\% interval]",
    t5(),
)


def t6():
    for panel, lab in [("ASMC22", "Holdout"), ("ASMC45_CV", "CV")]:
        for k, leg in [
            ("Fixed", "Fixed reference"),
            ("Frozen", "Mean ridge"),
            ("Drop_block", "Channel closure"),
            ("Full_deviation", "All lost"),
            ("Scaled_profile_midpoint", "Scaled midpoint"),
        ]:
            v = scalar(
                op[
                    (op.panel == panel)
                    & (op.comparator == k)
                    & (op.metric == "omit_mean")
                    & (op.weighting == "unit")
                ]
            )
            yield [
                lab,
                leg,
                f"{v.reduction_pct:.2f} [{v.pct_lo95:.2f}, {v.pct_hi95:.2f}]",
                str(int(v.better)) + "/" + str(int(v.n)),
                pair(op[op.panel == panel], k, "omit_mae", 1, 6),
            ]


tab(
    6,
    "Paired comparisons by donor",
    "Panel|Comparator|MSE reduction (\\%) [95\\% interval]|Lower MSE|$\\Delta$MAE [95\\% interval]",
    t6(),
)
p = rd("data/panels")


def t7():
    for v in p.itertuples():
        if v.panel.startswith("ASMC"):
            continue
        yield [
            v.panel.replace("_atleast20", " (QC)"),
            v.n,
            v.A + " / " + v.B,
            fmt(v.mean_ridge, 5),
            fmt(v.pries, 5),
            fmt(v.gainA, 2),
            fmt(v.gainB, 2),
            fmt(v.gain, 2),
        ]


tab(
    7,
    "Transfer of the 23-signal reference to parallel conditions",
    "Series|Units|A / B|Mean ridge|PRIES|Omit A|Omit B|Both",
    t7(),
)
q = rd("data/pairing")
tab(
    8,
    "GSE255828 under unknown donor linkage",
    "Omission|Libraries per arm|Min. MSE difference|Max. MSE difference|Min. gain (\\%)|Max. gain (\\%)",
    (
        [
            v.direction,
            int(v.libraries),
            fmt(v.min_delta, 6),
            fmt(v.max_delta, 6),
            fmt(v.min_reduction_pct, 2),
            fmt(v.max_reduction_pct, 2),
        ]
        for v in q.itertuples()
    ),
)


def t9():
    for k, l in [
        ("external/aifi_units", "AIFI/Parse"),
        ("robust/immune_units", "ImmDic"),
    ]:
        x = rd("results/" + k)
        if "mapping_group" in x:
            x = x.query("mapping_group=='AIFI17'")
        for m in ["Frozen", "Scaled_profile_PRESS", "Contrast"]:
            d = x[x.method == m]
            yield [
                l,
                names[m],
                len(d),
                fmt(d.mse.mean(), 5),
                pc(d.top1.mean()),
                pc(d.top3.mean()),
                fmt(d.mrr.mean()),
            ]
    for df in [
        rd("results/robust/new_human_summary").query("mode=='single'"),
        rd("results/skin/summary").query("panel=='GSE255828' and scope=='single'"),
    ]:
        for v in df[df.method.isin(["Frozen", "Contrast"])].itertuples():
            yield [
                v.panel,
                names[v.method],
                v.n,
                fmt(v.mse, 5),
                pc(v.top1),
                pc(v.top3),
                fmt(v.mrr),
            ]


tab(
    9,
    "Single-stimulus transfer and the mouse stress test",
    "Panel|Fit|Contrasts|MSE|Top-1|Top-3|MRR",
    t9(),
)
ss = rd("results/simulation/summary")
tab(
    10,
    "Simulation with controlled deviation retention",
    "Retained|Channel closure|All lost|Midpoint|Mean term alone",
    (
        [
            fmt(v.retained_fraction, 1),
            *[
                fmt(getattr(v, k), 5)
                for k in ["drop_target", "drop_all", "center", "fixed_mean"]
            ],
        ]
        for v in ss.itertuples()
    ),
)
t = rd("data/timings")
tab(
    11,
    "Single-thread numerical equivalence and timing",
    "Run|Folds|Direct (s)|Setup (s)|Spectral (s)|Speedup|Max. prediction error",
    (
        [
            l,
            599,
            fmt(v.direct_s, 2),
            fmt(v.setup_s, 3),
            fmt(v.fast_s, 2),
            fmt(v.speedup, 2),
            f"{v.max_prediction:.3g}",
        ]
        for (l, v) in zip(["1", "2", "3", "Replay"], t.itertuples())
    ),
)
g = rd("data/stress")
tab(
    12,
    "Study exclusion and gene split checks",
    "Check|Queries|Mean ridge MSE|PRIES MSE|Mean ridge Top-1|PRIES Top-1",
    (
        [
            name,
            rd("results/diagnostics/stress_units")
            .query('panel==@p and method=="Contrast"')
            .unit.nunique(),
            fmt(v.loc["Mean ridge", "mse"], 5),
            fmt(v.loc["PRIES", "mse"], 5),
            pc(v.loc["Mean ridge", "top1"]),
            pc(v.loc["PRIES", "top1"]),
        ]
        for (p, name) in zip(
            sorted(g.panel.unique()),
            [
                "Linked studies",
                "Linked, observed",
                "Unseen labels",
                "Random 1",
                "Random 2",
                "Random 3",
                "Random 4",
                "Random 5",
                "Observed reserve",
                "Swapped gene roles",
                "Zero-filled reserve",
                "Training-only screen",
            ],
        )
        for v in [g[g.panel == p].set_index("method")]
    ),
)
cp = rd("results/competitors/summary")
tab(
    13,
    "Separate grouped cross-validation for nonlinear comparators",
    "Setting|Method|MSE|Top-1|Top-3|MRR",
    (
        [l, m, fmt(v.mse, 6), pc(v.top1), pc(v.top3), fmt(v.mrr)]
        for (k, l) in [("nested_study", "Nested CV"), ("reserve", "Reserve")]
        for (key, m) in [
            ("Contrast", "PRIES"),
            ("Scaled_profile_PRESS", "Scaled + PRESS"),
            ("KRR_for_mse", "Kernel ridge (MSE)"),
            ("KRR_for_ranking", "Kernel ridge (rank)"),
            ("SVC_for_ranking", "SVC"),
        ]
        for v in [scalar(cp[(cp.panel == k) & (cp.method == key)])]
    ),
)
st = rd("data/stability")
tab(
    14,
    "Direction and empirical inclusion under the sensitivity model",
    "Panel|Stable|All signs|Stable signs|Magnitude control|Inside range",
    (
        [
            k,
            *[
                pc(v[a])
                for a in (
                    "fraction_stable",
                    "all_accuracy",
                    "stable_accuracy",
                    "equal_count_magnitude_accuracy",
                    "observed_fraction_inside",
                )
            ],
        ]
        for k in [
            "ASMC22",
            "ASMC45_CV",
            "ASMC23",
            "GSE232168",
            "GSE315599",
            "GSE77814",
            "GSE168710",
            "GSE69639",
        ]
        for v in [scalar(st[st.panel == k])]
    ),
)
import shutil

for fromname, toname in [
    ("T1_paired_readouts", "Table1"),
    ("F2g_recovery", "S2"),
    ("S9b_cell_counts", "S9b"),
    ("F4_rank_change", "S9c"),
    ("F4_ranks", "S9c_individual_ranks"),
    ("S15_hyperparam_sensitivity", "S15"),
]:
    shutil.copyfile(
        tgt.parent / "source_data" / (fromname + ".tsv"), tgt / (toname + ".tsv")
    )
