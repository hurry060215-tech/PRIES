"""Join frozen comparisons for the figure, main table and manuscript checks.
All intervals are the original paired resampling intervals, never intervals across genes.
"""

from pathlib import Path
import csv, math, json, sys

r = Path(sys.argv[1]).resolve()
p = r / "source_data"


def load(n):
    with (p / (n + ".tsv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def single(t, **kw):
    got = [x for x in t if all(x[k] == v for k, v in kw.items())]
    assert len(got) == 1, (kw, len(got))
    return got[0]


def save(k, rows):
    with (p / (k + ".tsv")).open("w", encoding="utf8", newline="") as f:
        t = csv.DictWriter(
            f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
        )
        t.writeheader()
        t.writerows(rows)


def near(a, b):
    assert math.isclose(float(a), float(b), rel_tol=0, abs_tol=1.0e-10), (a, b)


lig = load("F2_Lig_paired")
archive = load("F2_intervals")
m = load("F2_summary")
ls = load("F2_Lig_metrics")
rank = []
pr = float(single(m, method="PRIES")["top1"])
for label, orig in [
    ("PRIES", "Contrast"),
    ("Scaled + PRESS", "Scaled_profile_PRESS"),
    ("Profile ridge", "Profile"),
    ("Pearson, mean", "Lignature_Pearson_mean"),
    ("Pearson, median", "Lignature_Pearson_median"),
    ("Pearson, maximum", "Lignature_Pearson_max"),
    ("Ridge, maximum", "Lignature_Ridge_max"),
    ("Lasso, maximum", "Lignature_LASSO_max"),
    ("CytoSig z", "CytoSig-z"),
]:
    l = orig.startswith("Lignature")
    z = single(ls, method=orig) if l else single(m, source_id=orig)
    eq = single(lig if l else archive, metric="top1", comparator=orig)
    near(z["top1"], eq["baseline"])
    near(pr - float(z["top1"]), eq["delta"])
    assert int(eq["n"]) == 736
    assert int(eq["better"]) + int(eq["worse"]) + int(eq["equal"]) == 736
    row = dict(
        method=label,
        code=orig,
        input=("Means" if orig == "CytoSig-z" else "Individual"),
        n=736,
        top1=z["top1"],
        top3=z["top3"],
        mrr=z["mrr"],
        delta_pp=100 * float(eq["delta"]),
        lo95_pp=100 * float(eq["lo95"]),
        hi95_pp=100 * float(eq["hi95"]),
        n_improved=eq["better"],
        n_reduced=eq["worse"],
        n_unchanged=eq["equal"],
    )
    other = single(lig if l else archive, metric="top3", comparator=orig)
    near(other["baseline"], z["top3"])
    near(
        float(other["baseline"]) + float(other["delta"]),
        float(single(m, method="PRIES")["top3"]),
    )
    row.update(
        delta3_pp=100 * float(other["delta"]),
        lo953_pp=100 * float(other["lo95"]),
        hi953_pp=100 * float(other["hi95"]),
    )
    rank.append(row)
save("F2g_recovery", rank)
don = load("F3_donor_paired")
om = load("F3_omit_paired")
rows = []
for label, key, n in [("Holdout", "ASMC22", 22), ("Cross-validation", "ASMC45_CV", 45)]:
    for name, metric in [
        ("Combined MSE", "mse"),
        ("Recall@2", "top2"),
        ("Omit IL-13", "omit_first"),
        ("Omit IL-17A", "omit_second"),
        ("Mean omission", "omit_mean"),
    ]:
        mix = metric in ("mse", "top2")
        z = single(
            don if mix else om,
            panel=key + ("_Combined" if mix else ""),
            metric=metric,
            control="Mean ridge",
        )
        assert int(z["n"]) == n
        if metric != "top2":
            near(
                100 * (1 - float(z["pries"]) / float(z["baseline"])), z["reduction_pct"]
            )
        rows.append(
            dict(
                evaluation=label,
                n=n,
                endpoint=name,
                **{
                    k: z[k]
                    for k in (
                        "baseline",
                        "pries",
                        "delta",
                        "lo95",
                        "hi95",
                        "reduction_pct",
                        "pct_lo95",
                        "pct_hi95",
                        "better",
                        "equal",
                        "worse",
                    )
                },
            )
        )
save("T1_paired_readouts", rows)
st = load("F2_studies")
avg = lambda k: sum(float(v[k]) for v in st) / len(st)
yielded = avg("means") - avg("pries")
outside = avg("gain_outside_old_span")
near(avg("gain_within_old_span") + outside, yielded)
assert round(outside / yielded * 100, 2) == 97.46
info = {
    "projection_beyond_means": {
        "n": len(st),
        "total_gain": yielded,
        "orthogonal_gain": outside,
        "within_gain": avg("gain_within_old_span"),
        "fraction": outside / yielded,
    },
    "top1_vs_scaled_PRESS": {
        "gained": sum(float(w["top1"]) > float(w["hit_calibrated"]) for w in st),
        "lost": sum(float(w["top1"]) < float(w["hit_calibrated"]) for w in st),
        "both_correct": sum(
            float(w["top1"]) == float(w["hit_calibrated"]) == 1 for w in st
        ),
        "both_missed": sum(
            float(w["top1"]) == float(w["hit_calibrated"]) == 0 for w in st
        ),
    },
}
assert info["top1_vs_scaled_PRESS"] == dict(
    gained=34, lost=14, both_correct=498, both_missed=190
)
assert sum(float(v["pries"]) < float(v["oracle_frozen"]) for v in st) == 731
assert sum(float(v["pries"]) < float(v["oracle_union"]) for v in st) == 726
assert sum(float(v["pries"]) < float(v["oracle_all_profiles"]) for v in st) == 0
(r / "checks/comparisons.json").write_text(json.dumps(info, indent=2), encoding="utf8")
print("Frozen summaries linked for Fig. 2g and Table 1.")

# Recreate the supplemental index entries from the two exact joins above.
import hashlib

index = [
    x
    for x in load("index")
    if x["name"]
    not in ["F2g_recovery", "T1_paired_readouts", "S15_hyperparam_sensitivity"]
]
for nam in ("F2g_recovery", "T1_paired_readouts", "S15_hyperparam_sensitivity"):
    f = p / (nam + ".tsv")
    index.append(
        dict(
            name=nam,
            rows=len(load(nam)),
            sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
        )
    )
assert len(index) == 48 and len({x["name"] for x in index}) == 48
save("index", index)
assert any(v["name"] == "S15_hyperparam_sensitivity" for v in index)
