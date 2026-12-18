"""Read the new run only. Every method/endpoint has one explicit reader."""

from pathlib import Path
import sys, json, hashlib, os
import pandas as pd, numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]
if len(sys.argv) != 3:
    raise SystemExit("usage: summarize.py RUN_FOLDER NEW_OUTPUT")
os.chdir(Path(sys.argv[1]).resolve())
from pries import ContrastModel
from analysis.paper import reproduce as paper

r = Path("results")
out = Path(sys.argv[2]) / "data"
out.mkdir(exist_ok=False)


def read(f):
    return pd.read_csv(r / (f + ".tsv"), sep="\t", float_precision="round_trip")


def save(t, f):
    t.to_csv(
        out / (f + ".tsv"), sep="\t", index=False, na_rep="NA", lineterminator="\n"
    )


def equal(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-10)


def mse(z):
    return np.mean(np.asarray(z) ** 2, axis=0)


def rms(z):
    return mse(z) ** 0.5


def percent(old, new):
    return 100 * (1 - new / old)


o = read("robust/omissions")
a = read("donors/arms")
c = read("studies/LOSO_queries")
sp = read("studies/paired")
op = read("robust/paired")
dp = read("donors/paired_arms")
# Do not load donors/omissions: "Contrast" there has the superseded exchange meaning.
assert not o.duplicated(["panel", "unit", "method"]).any()
assert len(c.query("method=='Contrast'")) == 736
smap = {
    "Zero": "Zero",
    "Frozen": "Mean ridge",
    "Balanced_means": "Scaled means",
    "Profile": "Profile ridge",
    "Scaled_profile": "Scaled ridge",
    "Scaled_profile_PRESS": "Scaled + PRESS",
    "Uncalibrated": "No calibration",
    "Contrast": "PRIES",
    "Bounded": "Bounded step",
    "OLS": "Mean OLS",
    "Independent_NN": "Marginal NN",
    "CytoSig-z": "CytoSig z",
}
omap = {
    "Zero": "Zero",
    "Fixed": "Fixed reference",
    "Frozen": "Mean ridge",
    "No_exchange": "Mean term only",
    "Drop_block": "Channel closure",
    "Full_deviation": "All deviations",
    "Profile_midpoint": "Profile midpoint",
    "Scaled_profile_midpoint": "Scaled midpoint",
    "Robust": "PRIES",
    "Bounded": "Bounded step",
    "OLS": "Mean OLS",
    "Independent_NN": "Marginal NN",
}
save(
    pd.DataFrame(
        [
            [task, k, v]
            for task, mm in [("expression / rank", smap), ("known omission", omap)]
            for k, v in mm.items()
        ],
        columns=["task", "upstream_id", "label"],
    ),
    "registry",
)


def format_table(t, mm):
    t = t[t.method.isin(mm)].copy()
    t["source_id"] = t.method
    t["method"] = t.method.map(mm)
    return t


def pp(t, metric):
    return t[t.weighting.eq("unit") & t.metric.eq(metric)]


osum = (
    o.groupby(["panel", "method"], sort=False)
    .agg(
        n=("unit", "size"),
        first=("first", "first"),
        second=("second", "first"),
        **{
            k: (k, "mean")
            for k in [
                "omit_first",
                "omit_second",
                "omit_mean",
                "common_axis",
                "direction_axis",
                "omit_mae",
            ]
        },
    )
    .reset_index()
)
save(format_table(osum, omap), "omission_summary")
save(format_table(o, omap), "omission_units")
save(format_table(a, smap), "arm_units")
save(
    format_table(
        a.groupby(["panel", "method"])
        .agg(
            n=("unit", "size"),
            mse=("mse", "mean"),
            top2=("top2", "mean"),
            top1=("top1", "mean"),
            mrr=("mrr", "mean"),
        )
        .reset_index(),
        smap,
    ),
    "arm_summary",
)
save(
    format_table(
        c.groupby("method")[["mse", "mae", "top1", "top3", "mrr"]].mean().reset_index(),
        smap,
    ),
    "loso",
)
for t, name, mm in [(sp, "study", smap), (dp, "donor", smap), (op, "omit", omap)]:
    t = t[t.comparator.isin(mm)].copy()
    t["control"] = t.comparator.map(mm)
    save(t.rename(columns={"contrast": "pries", "robust": "pries"}), name + "_paired")
panels = [
    "ASMC22",
    "ASMC45_CV",
    "ASMC23",
    "GSE232168",
    "GSE315599",
    "GSE77814",
    "GSE69639",
    "GSE168710",
    "GSE168710_atleast20",
    "GSE255828",
]
rows = []
components = []
for panel in panels:
    if panel == "GSE255828":
        s = read("skin/mean_contrast").query("panel=='GSE255828'").set_index("method")
        x, y = s.loc["Frozen"], s.loc["Robust"]
        rows.append(
            [
                panel,
                1,
                "IL17A",
                "TNFA",
                x.mean_mse,
                y.mean_mse,
                percent(x.IL17A, y.IL17A),
                percent(x.TNFA, y.TNFA),
                percent(x.mean_mse, y.mean_mse),
                np.nan,
            ]
        )
        continue
    s = osum[osum.panel.eq(panel)].set_index("method")
    x, y = s.loc["Frozen"], s.loc["Robust"]
    t = o[o.panel.eq(panel)].pivot(index="unit", columns="method", values="omit_mean")
    rows.append(
        [
            panel,
            len(t),
            x["first"],
            x["second"],
            x.omit_mean,
            y.omit_mean,
            percent(x.omit_first, y.omit_first),
            percent(x.omit_second, y.omit_second),
            percent(x.omit_mean, y.omit_mean),
            sum(t.Frozen > t.Robust),
        ]
    )
    for p in [x, y]:
        equal(p.common_axis + p.direction_axis, p.omit_mean)
    total = x.omit_mean - y.omit_mean
    for k in ["common_axis", "direction_axis"]:
        components.append(
            [
                panel,
                k,
                x[k],
                y[k],
                x[k] - y[k],
                100 * (x[k] - y[k]) / total,
                percent(x[k], y[k]),
            ]
        )
save(
    pd.DataFrame(
        rows, columns="panel n A B mean_ridge pries gainA gainB gain wins".split()
    ),
    "panels",
)
save(
    pd.DataFrame(
        components,
        columns="panel axis reference pries difference share_pct reduction_pct".split(),
    ),
    "axes",
)
# Reconstruct the two interventions from one query fit. Evaluation is done afterwards.
z = np.load(paper.CK / "asmc_contrasts.npz", allow_pickle=False)
m = ContrastModel.load(r / "donors/PRIES_contrast_ASMC.npz")
I = pd.Index(z["genes"]).get_indexer(m.inference)
E = pd.Index(z["genes"]).get_indexer(m.evaluation)
assert len(set(I) & set(E)) == 0 and min(I) >= 0 and min(E) >= 0
ids = z["ids"]
q = pd.DataFrame(z["Combined"][I], index=m.inference, columns=ids)
fit = m.predict(q)
v = np.load(r / "robust/vectors/ASMC22_0.npz")
assert np.array_equal(v["units"], ids) and np.array_equal(v["genes"], m.evaluation)
equal(fit.prediction, np.load(r / "donors/ASMC22_0_predictions.npz")["response"])
equal(
    mse(fit.prediction.values - z["Combined"][E]),
    a.query("panel=='ASMC22_Combined' and method=='Contrast'")
    .set_index("unit")
    .loc[ids]
    .mse,
)
u = o.query("panel=='ASMC22' and method=='Robust'").set_index("unit").loc[ids]
sym = (
    paper.read(ROOT / "analysis/cohort_figures/data/asmc_symbols.tsv.gz")
    .dropna()
    .drop_duplicates("targetENSG")
    .set_index("targetENSG")
    .targetHGNC
)
genes = sym.reindex(m.evaluation)
hm = []
metric = {}
errors = []
for j, (k, keep) in enumerate([("IL13", "IL17"), ("IL17A", "IL13")]):
    obs = z[keep][E] - z["Combined"][E]
    pred = fit.intervene(k, mode="parallel", applied=True).values
    equal(v["center_" + k], pred)
    errors.append(pred - obs)
    equal(mse(errors[-1]), u[["omit_first", "omit_second"][j]])
    metric[k] = rms(pred)
    ix = np.argsort(-np.abs(fit.evaluation_signatures[k].values), kind="stable")[:12]
    for num, i in enumerate(ix):
        for l, sid in enumerate(ids):
            hm.append(
                [k, num + 1, m.evaluation[i], genes.iloc[i], sid, obs[i, l], pred[i, l]]
            )
save(
    pd.DataFrame(
        hm, columns="target order gene symbol donor measured predicted".split()
    ),
    "gene_pairs",
)
equal(mse((errors[0] + errors[1]) / 2), u.common_axis)
equal(mse((errors[0] - errors[1]) / 2), u.direction_axis)
metric["shared_half"] = rms(fit.deviation_prediction.values / 2)
priors = []
for k in m.candidates[2:]:
    d = fit.intervene(k).values
    equal(d, -np.outer(fit.evaluation_signatures[k], fit.coefficients.loc[k]))
    equal(
        fit.omission_envelope(k).center.values - d, -fit.deviation_prediction.values / 2
    )
    priors.extend([[k, i, v] for i, v in zip(ids, rms(d))])
save(pd.DataFrame(priors, columns=["candidate", "unit", "rms"]), "channel_diagnostic")
save(pd.DataFrame(metric, index=ids).rename_axis("unit").reset_index(), "operator_rms")
labels = read("specificity/label_controls")
assert len(labels) == 101
save(labels, "labels")
ss = read("representation/internal").query("panel=='LOSO'").set_index("unit")
equal(ss.new_mse, c.query("method=='Contrast'").set_index("unit").loc[ss.index].mse)
assert len(ss) == 736
b = read("representation/bounds")
save(b, "bounds")
for n in ["aifi_units", "geo_response"]:
    t = read("external/" + n)
    save(format_table(t, smap), n)
save(
    read("skin/assignment").query("panel=='GSE255828' and comparator=='Frozen'"),
    "pairing",
)
save(
    read("robust/stability").query("estimator=='Robust'").assign(estimator="PRIES"),
    "stability",
)
tt = (
    pd.read_csv(ROOT / "repro/dedicated_timings.tsv", sep="\t")
    .query("calibration=='offset'")
    .copy()
)
speed_dir = r / "speed"
if not (speed_dir / "checks.json").exists():
    speed_dir = speed_dir / "offset_1"
speed = json.loads((speed_dir / "checks.json").read_text())
assert speed["all_top1_equal"] and speed["n_studies"] == 599
tt.loc[len(tt) + 4] = [
    "replay",
    "offset",
    599,
    736,
    speed["direct_s"],
    speed["setup_s"],
    speed["spectrum_s"],
    speed["factor"],
    *[
        speed["max_errors"]["max_" + k]
        for k in (
            "coefficients",
            "prediction",
            "calibration",
            "signal_prediction",
            "deviation_prediction",
            "center",
            "radius",
        )
    ],
]
save(tt, "timings")
save(pd.read_csv(speed_dir / "fold_equality.tsv", sep="\t"), "timing_folds")
print("operator RMS", pd.DataFrame(metric).median(), np.median([v[-1] for v in priors]))
print("common fraction", components[0])
print("shape", len(hm), "top genes", list(dict.fromkeys(x[3] for x in hm)))
print("paired mean", rows[0])
print(
    "outside", ss.gain_outside_old_span.mean() / (ss.released_mse - ss.new_mse).mean()
)
print(
    "ASMC top2",
    a.query("panel=='ASMC22_Combined' and method=='Contrast'").top2.value_counts(),
)

X, Y, Z = [z[k][E] for k in ["IL13", "IL17", "Combined"]]
cos = lambda x, y: (
    np.sum(x * y, axis=0) / (np.linalg.norm(x, axis=0) * np.linalg.norm(y, axis=0))
)
A, B = cos(X, Z - Y), cos(Y, Z - X)
save(
    pd.DataFrame(
        dict(
            unit=ids,
            IL13=A,
            IL17A=B,
            h=rms(Z - X - Y),
            both=rms(Z),
            single13=rms(X),
            single17=rms(Y),
        )
    ),
    "four_arms",
)
rng = np.random.default_rng(20261209)
print(
    "paired CI",
    np.quantile(rng.choice(A - B, size=(2000, len(A))).mean(1), [0.025, 0.975]),
)
t = (
    o.query("panel=='ASMC22'")
    .pivot(index="unit", columns="method", values="omit_mean")
    .loc[ids]
)
save(
    t[["Frozen", "Robust", "Drop_block", "Full_deviation"]]
    .rename(columns={"Frozen": "base", "Robust": "pries"})
    .reset_index(),
    "paired22",
)
s = (
    read("external/aifi_units")
    .query("mapping_group=='AIFI17' and method in ['Frozen','Contrast']")
    .groupby(["method", "cell"])
    .mse.mean()
    .unstack(0)
)
save(
    s.assign(gain=percent(s.Frozen, s.Contrast))
    .sort_values("gain", ascending=False)
    .rename(columns={"Frozen": "mean_ridge", "Contrast": "pries"})
    .reset_index(),
    "pbmc",
)
cv = (
    read("diagnostics/stress_units")
    .query("method in ['Contrast','Frozen']")
    .groupby(["method", "panel"])[["top1", "mse"]]
    .mean()
    .reset_index()
)
save(format_table(cv, smap), "stress")
ax = read("robust/omissions")
single = read("robust/new_human_summary")
save(format_table(single, smap), "additional")
for ds in [
    "ASMC22",
    "ASMC45_CV",
    "ASMC23",
    "GSE232168",
    "GSE315599",
    "GSE77814",
    "GSE69639",
    "GSE168710",
]:
    t = ax[ax.panel.eq(ds)].pivot(index="unit", columns="method", values="omit_mean")
    print(ds, (100 * (1 - t.Robust.mean() / t.Frozen.mean())).round(4))
print(
    "LOSO per ligand",
    c.query("method=='Contrast'").groupby("ligand").top1.mean().mean(),
)
print("ratio", np.median(metric["shared_half"]) / np.median([v[-1] for v in priors]))
print("studies", len(c.study.unique()))
print(
    "swap",
    read("specificity/swap")
    .groupby(["panel", "method"])
    .mean(numeric_only=True)
    .loc["ASMC22"],
)


# Cross-check the numerical readouts before chart assembly.
def tab(name):
    return pd.read_csv(str(name) + ".tsv", sep="\t", float_precision="round_trip")


def eq(x, y):
    np.testing.assert_allclose(x, y, atol=1e-10, rtol=0)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def vals(t, m, k):
    return t.loc[t.method == m, k].mean()


r = Path("results")
l = tab("results/studies/LOSO_queries")
lo = l.query("method=='Contrast'").set_index("unit", verify_integrity=True)
b = (
    tab("results/representation/internal")
    .query("panel=='LOSO'")
    .set_index("unit", verify_integrity=True)
    .loc[lo.index]
)
eq(lo.mse, b.new_mse)
assert (
    len(lo) == 736
    and lo.study.nunique() == 599
    and lo.ligand.nunique() == 23
    and lo.top1.sum() == 532
)
assert (lo.mse < b.oracle_frozen).sum() == 731 and (
    lo.mse < b.oracle_union
).sum() == 726
assert (b.oracle_frozen >= b.oracle_union - 1e-10).all()
a = (
    tab("results/donors/arms")
    .query("panel=='ASMC22_Combined' and method=='Contrast'")
    .set_index("unit")
)
o = tab("results/robust/omissions")
eq(
    a.mse,
    tab("results/representation/internal")
    .query("panel=='ASMC22_response'")
    .set_index("unit")
    .loc[a.index]
    .new_mse,
)
eq(o.common_axis + o.direction_axis, o.omit_mean)
x = o.query("panel=='ASMC22'").groupby("method").mean(numeric_only=True)
g = x.loc["Frozen"] - x.loc["Robust"]
assert round(g.common_axis / g.omit_mean * 100, 2) == 93.11
assert (a.top2 == 1).sum() == 20
sd = r / "speed"
if not (sd / "checks.json").exists():
    sd = sd / "offset_1"
s = tab(sd / "fold_equality")
assert (
    len(s) == 599
    and s.held.sum() == 736
    and s.filter(regex="^max_").max().max() < 1e-10
)
assert json.loads((sd / "checks.json").read_text())["all_top1_equal"]
st = tab("results/studies/split")
assert st.groupby("study").role.nunique().eq(1).all()
assert set(st.groupby("role").study.nunique()) == {359, 240}
gains = pd.DataFrame(
    {
        "panel": ["LOSO", "ASMC22", "ASMC45_CV"],
        "estimate": ["response", "omission", "omission"],
    }
)
for j in range(3):
    v = tab("results/studies/paired" if j == 0 else "results/robust/paired")
    v = v[
        (v.comparator == "Frozen")
        & (v.panel == gains.panel[j])
        & (v.weighting == "unit")
        & (v.metric == ("mse" if j == 0 else "omit_mean"))
    ].iloc[0]
    for col in [
        "baseline",
        "reduction_pct",
        "pct_lo95",
        "pct_hi95",
        "n",
        "better",
        "worse",
    ]:
        gains.loc[j, col] = v[col]
    gains.loc[j, "pries"] = v["contrast" if not j else "robust"]
gains.to_csv(out / "key_comparisons.tsv", sep="\t", index=False)
