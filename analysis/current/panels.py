"""Rearrange frozen results into panel tables. No training or scoring model is changed."""

from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd

project = Path(__file__).resolve().parents[2]
a = argparse.ArgumentParser()
a.add_argument("--source", type=Path, required=True)
a.add_argument("--out", type=Path, required=True)
args = a.parse_args()
root = args.out.resolve()
p = args.source.resolve()
dest = root / "source_data"
dest.mkdir(exist_ok=True)
sources = {}
files = []


def hashf(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def use(rel):
    f = (
        project
        if rel.startswith("analysis/")
        else root
        if rel.startswith("data/")
        else p
    ) / rel
    sources[rel] = hashf(f)
    return f


def table(n):
    return pd.read_csv(use(n + ".tsv"), sep="\t", float_precision="round_trip")


def npz(n):
    return np.load(use(n + ".npz"), allow_pickle=False)


def save(t, name):
    f = dest / (name + ".tsv")
    t.to_csv(f, index=False, sep="\t", na_rep="NA", lineterminator="\n")
    files.append((name, len(t), hashf(f)))


def eq(x, y):
    np.testing.assert_allclose(x, y, atol=1e-10, rtol=0)


def keys(x, y):
    np.testing.assert_array_equal(x, y)


def arrmean(x):
    return np.mean(np.square(x), axis=0)


def cosine(a, b):
    return (a * b).sum(0) / np.linalg.norm(a, axis=0) / np.linalg.norm(b, axis=0)


# 1. Training profiles and the first query under the existing order.
m = npz("results/donors/PRIES_contrast_ASMC")
z = npz("analysis/paper/checkpoints/asmc_contrasts")
y = npz("results/donors/ASMC22_0_predictions")
v = npz("results/robust/vectors/ASMC22_0")
ids = z["ids"]
keys(ids, y["units"])
keys(ids, v["units"])
keys(m["evaluation"], y["genes"])
keys(m["evaluation"], v["genes"])
keys(m["candidates"], y["ligands"])
keys(m["candidates"][:2], ["IL13", "IL17A"])
assert len(ids) == 22 and ids[0] == "D01"
I = pd.Index(z["genes"]).get_indexer(m["inference"])
E = pd.Index(z["genes"]).get_indexer(m["evaluation"])
assert (
    min(I) >= 0
    and min(E) >= 0
    and not set(I) & set(E)
    and (len(I), len(E)) == (3890, 3857)
)
K = len(m["candidates"])
mem = m["membership"]
X = m["basis_i"]
F = m["basis_e"]
Q = X[:, :K]
R = X[:, K:]
T = Q[:, mem] + R
H = (mem[:, None] == np.arange(2)).astype(float)
keys(H.sum(0), [45, 45])
eq(R @ H, 0)
for j in range(2):
    keys(m["blocks"][mem == j], np.arange(45))
sym = (
    pd.read_csv(use("analysis/cohort_figures/data/asmc_symbols.tsv.gz"), sep="\t")
    .dropna()
    .drop_duplicates("targetENSG")
    .set_index("targetENSG")
    .targetHGNC
)
# No held-out measurement used to order display genes or donors.
ix = np.hstack([np.argsort(-abs(Q[:, j]), kind="stable")[:6] for j in range(2)])
assert len(set(ix)) == 12
ph = []
for k, i in enumerate(ix):
    for j in range(90):
        ph.append(
            [
                k + 1,
                m["inference"][i],
                sym[m["inference"][i]],
                m["blocks"][j] + 1,
                m["candidates"][mem[j]],
                T[i, j],
                Q[i, mem[j]],
                R[i, j],
            ]
        )
save(pd.DataFrame(ph, columns="order gene label pair arm T Q R".split()), "F1_train")
# Descriptive projection only. No OOS response and no change to the estimator.
A = T.T - T.T.mean(0)
u, s, vt = np.linalg.svd(A, full_matrices=False)
sc = u[:, :2] * s[:2]
sign = np.sign(vt[np.arange(2), np.argmax(abs(vt[:2]), axis=1)])
sc = sc * sign
if np.mean(sc[mem == 0, 0]) > 0:
    sc[:, 0] *= -1
save(
    pd.DataFrame(
        dict(
            pair=m["blocks"] + 1,
            arm=m["candidates"][mem],
            pc1=sc[:, 0],
            pc2=sc[:, 1],
            frac1=s[0] ** 2 / (s @ s),
            frac2=s[1] ** 2 / (s @ s),
        )
    ),
    "F1_training_PCA",
)
d01 = z["Combined"][E, 0]
pred = y["response"][:, 0]
save(
    pd.DataFrame(dict(unit=ids[0], gene=m["evaluation"], observed=d01, predicted=pred)),
    "F1_example",
)
weights = y["weights"]
ranks = pd.DataFrame(weights).rank(ascending=False, method="average").to_numpy()
save(
    pd.DataFrame(
        dict(
            unit=ids[0],
            signal=y["ligands"],
            coefficient=weights[:, 0],
            rank=ranks[:, 0],
        )
    ).sort_values("rank"),
    "F1_rank",
)
hms = table("data/gene_pairs")
save(hms, "F3_genes")
save(hms.query("donor=='D01' and order<=4"), "F1_omission")
cf = table("results/donors/folds").query("panel=='ASMC22'").set_index("unit").loc[ids]
lf = table("results/studies/folds").query("panel=='LOSO'").set_index("unit")
save(
    pd.concat(
        [
            pd.DataFrame(dict(panel=k, unit=g.index, c=g.calibration.to_numpy()))
            for k, g in [("ASMC", cf), ("LOSO", lf)]
        ]
    ),
    "F1_calibration",
)
# 2. Study-specific controls, ranks, confusion and recovery across input budgets.
d = table("results/studies/LOSO_queries")
w = npz("results/studies/LOSO_weights")
c = d[d.method == "Contrast"].set_index("unit", verify_integrity=True).loc[w["units"]]
b = (
    table("results/representation/internal")
    .query("panel=='LOSO'")
    .set_index("unit", verify_integrity=True)
    .loc[c.index]
)
eq(c.mse, b.new_mse)
l = w["ligands"]
Z = w["coefficients"]
assert (
    np.isfinite(Z).all()
    and len(l) == 23
    and (np.sum(Z == Z.max(1)[:, None], 1) == 1).all()
)
rank = pd.DataFrame(Z, columns=l).rank(axis=1, ascending=False)
truepos = pd.Index(l).get_indexer(c.ligand)
assert min(truepos) >= 0
rank_true = rank.to_numpy()[np.arange(len(c)), truepos]
eq(c.top1, (rank_true == 1).astype(float))
eq(c.mrr, 1 / rank_true)
top = l[Z.argmax(1)]
cm = pd.crosstab(c.ligand, top).reindex(index=l, columns=l, fill_value=0)
assert np.trace(cm) == 532 and cm.to_numpy().sum() == 736
cmt = (
    cm.rename_axis(index="target", columns="called")
    .stack()
    .rename("count")
    .reset_index()
)
cmt["n"] = cmt.target.map(cm.sum(axis=1))
cmt["share"] = cmt["count"] / cmt.n
save(cmt, "F2_confusion")
parent = (
    c[["study", "ligand", "mse", "top1", "mrr"]].copy().rename(columns={"mse": "pries"})
)
for key, label in [
    ("Scaled_profile_PRESS", "calibrated"),
    ("Profile", "profile"),
    ("Frozen", "means"),
    ("Scaled_profile", "scaled"),
]:
    viz = d[d.method == key].set_index("unit", verify_integrity=True).loc[c.index]
    keys(viz.ligand, c.ligand)
    parent[label] = viz.mse
    parent["hit_" + label] = viz.top1
    parent["rr_" + label] = viz.mrr
for k in [
    "oracle_frozen",
    "oracle_union",
    "oracle_all_profiles",
    "gain_within_old_span",
    "gain_outside_old_span",
]:
    parent[k] = b[k]
parent["called"] = top
parent["rank"] = rank_true
parent["c"] = lf.loc[c.index].calibration
save(parent.reset_index(), "F2_studies")
assert (parent.pries < parent.oracle_frozen).sum() == 731 and (
    parent.pries < parent.oracle_union
).sum() == 726
g = (
    parent.groupby("ligand")
    .agg(
        n=("pries", "size"),
        mse=("pries", "mean"),
        base=("calibrated", "mean"),
        recall=("top1", "mean"),
        base_recall=("hit_calibrated", "mean"),
        mrr=("mrr", "mean"),
    )
    .loc[l]
)
save(g.reset_index(), "F2_ligands")
for f, news in [
    ("loso", "F2_summary"),
    ("labels", "F2_shuffles"),
    ("study_paired", "F2_intervals"),
    ("timings", "F2_timing"),
    ("timing_folds", "F2_speed"),
]:
    dt = table("data/" + f)
    if "weighting" in dt:
        dt = dt[(dt.panel == "LOSO") & (dt.weighting == "unit")]
    save(dt, news)
for name in ["metrics", "paired"]:
    a = table("results/lignature/" + name)
    keep = a.columns.intersection(["comparator", "method"])[0]
    a = a[a[keep].str.startswith("Lignature")]
    if name == "metrics":
        a = a.groupby("method")[["top1", "top3", "mrr"]].mean().reset_index()
    else:
        a = a.query("weighting=='unit'")
    save(a, "F2_Lig_" + name)
# 3. All donor-level points are kept. Verify sign and averaging from gene-level contrasts.
A, B, C = (z[k][E, :] for k in ["IL13", "IL17", "Combined"])
aa = table("data/arm_units").query("panel=='ASMC22_Combined'")
oo = table("data/omission_units").query("panel=='ASMC22'")


def align(t, k):
    return t[t["method"] == k].set_index("unit", verify_integrity=True).loc[ids]


m1 = align(aa, "PRIES")
m0 = align(aa, "Mean ridge")
o1 = align(oo, "PRIES")
o0 = align(oo, "Mean ridge")
eq(m1.mse, arrmean(C - y["response"]))
eq(m1.top2, (ranks[:2] <= 2).mean(0))
assert (ranks[:2] <= 2).all(0).sum() == 20
ee = []
for k, truth, loss in [
    ("IL13", B - C, o1.omit_first),
    ("IL17A", A - C, o1.omit_second),
]:
    e = v["center_" + k] - truth
    ee.append(e)
    eq(arrmean(e), loss)
    pairs = hms[hms.target == k]
    ii = pd.Index(m["evaluation"]).get_indexer(pairs.gene)
    jj = pd.Index(ids).get_indexer(pairs.donor)
    assert min(ii) >= 0 and min(jj) >= 0
    eq(pairs.measured, truth[ii, jj])
    eq(pairs.predicted, v["center_" + k][ii, jj])
example = pd.DataFrame(
    dict(
        gene=m["evaluation"],
        measured13=(B - C)[:, 0],
        measured17=(A - C)[:, 0],
        center13=v["center_IL13"][:, 0],
        center17=v["center_IL17A"][:, 0],
        radius13=v["radius_IL13"][:, 0],
        radius17=v["radius_IL17A"][:, 0],
    )
)
save(example, "F1_D01_all_omissions")
eq(o1.common_axis, arrmean((ee[0] + ee[1]) / 2))
eq(o1.direction_axis, arrmean((ee[0] - ee[1]) / 2))
eq(o1.omit_mean, o1.common_axis + o1.direction_axis)
z3 = pd.DataFrame(
    dict(
        combined_base=m0.mse,
        combined=m1.mse,
        recall_base=m0.top2,
        recall=m1.top2,
        omission=o1.omit_mean,
        omission_base=o0.omit_mean,
        mean13=o0.omit_first,
        mean17=o0.omit_second,
        omit13=o1.omit_first,
        omit17=o1.omit_second,
        gain13=o0.omit_first - o1.omit_first,
        gain17=o0.omit_second - o1.omit_second,
        score13=weights[0],
        score17=weights[1],
        rank13=ranks[0],
        rank17=ranks[1],
        common=o0.common_axis - o1.common_axis,
        direction=o0.direction_axis - o1.direction_axis,
        single13=cosine(A, C - B),
        single17=cosine(B, C - A),
        h=np.sqrt(arrmean(C - A - B)),
    )
)
z3["rank2"] = m["candidates"][np.argsort(-weights, axis=0)[1]]
z3["rank1"] = m["candidates"][np.argsort(-weights, axis=0)[0]]
save(z3.reset_index(), "F3_donors")
for f in [
    "omit_paired",
    "omission_summary",
    "axes",
    "operator_rms",
    "donor_paired",
    "key_comparisons",
]:
    save(table("data/" + f), "F3_" + f)
eq(z3.common + z3.direction, z3.omission_base - z3.omission)
assert (
    round(z3.common.mean() / (z3.common.mean() + z3.direction.mean()) * 100, 2) == 93.11
)
save(
    table("results/specificity/swap")
    .query("panel=='ASMC22' and method=='Contrast'")
    .drop(columns=["method"]),
    "F3_swap",
)
# 4. Each row means what its own study supplied; no across-study MSE.
for f in ["pairing", "panels", "pbmc"]:
    save(table("data/" + f), "F4_" + f)
ext = table("data/omission_units").query(
    "panel in ['GSE168710','GSE77814','GSE315599','GSE232168','GSE69639'] and method in ['Mean ridge','PRIES']"
)
save(ext, "F4_units")
b = table("data/aifi_units").query(
    "mapping_group=='AIFI17' and method in ['PRIES','Mean ridge']"
)
bp = b[b.method == "PRIES"].set_index("unit", verify_integrity=True)
br = b[b.method == "Mean ridge"].set_index("unit", verify_integrity=True).loc[bp.index]
keys(bp.cell, br.cell)
keys(bp.ligand, br.ligand)
assert len(bp) == 374 and not bp.duplicated(["cell", "ligand"]).any()
d4 = pd.DataFrame(
    dict(
        cell=bp.cell,
        signal=bp.ligand,
        mean_mse=br.mse,
        pries_mse=bp.mse,
        logratio=np.log2(br.mse / bp.mse),
        hit=bp.top1,
        hit_mean=br.top1,
    )
)
save(d4.reset_index(), "F4_blood")
# Reuse the published per-contrast reciprocal rank, checking that it corresponds
# to a single, unambiguous rank. The reader sees the full position shifts.
r1 = 1 / bp.mrr
r0 = 1 / br.mrr
for a0, src in [(r1, bp), (r0, br)]:
    eq(a0, np.rint(a0))
    assert a0.between(1, 23).all()
    for k1 in [1, 2, 3]:
        eq((np.rint(a0) <= k1).astype(float), src["top" + str(k1)])
rk = pd.DataFrame(
    dict(
        cell=bp.cell,
        signal=bp.ligand,
        baseline_rank=np.rint(r0).astype(int),
        pries_rank=np.rint(r1).astype(int),
    )
)
rk["rank_gain"] = rk.baseline_rank - rk.pries_rank
save(rk.reset_index(), "F4_ranks")
counts = []
for cell in table("data/pbmc").cell:
    u0 = rk[rk.cell == cell]
    assert len(u0) == 17 and u0.signal.is_unique
    before = u0.baseline_rank.eq(1)
    now = u0.pries_rank.eq(1)
    counts.append(
        [
            cell,
            len(u0),
            before.sum(),
            now.sum(),
            (before & now).sum(),
            (~before & now).sum(),
            (before & ~now).sum(),
            (~before & ~now).sum(),
        ]
    )
counts = pd.DataFrame(
    counts, columns="cell n mean_ridge pries both gained lost neither".split()
)
assert counts["pries"].sum() == 99 and counts.mean_ridge.sum() == 80
save(counts, "S9b_cell_counts")
summary = []
for sig, dg in rk.groupby("signal", sort=False):
    assert len(dg) == 22 and dg.cell.is_unique
    summary.append(
        [
            sig,
            dg.shape[0],
            dg.baseline_rank.mean(),
            dg.pries_rank.mean(),
            dg.rank_gain.mean(),
            *dg.rank_gain.quantile([0.25, 0.5, 0.75]).tolist(),
        ]
    )
save(
    pd.DataFrame(
        summary,
        columns="signal n mean_baseline mean_pries mean_change q25 median q75".split(),
    ),
    "F4_rank_change",
)
pbc = d4.groupby("cell").mean(numeric_only=True)
eq(
    100 * (1 - pbc.pries_mse / pbc.mean_mse),
    table("data/pbmc").set_index("cell").loc[pbc.index].gain,
)
skin = table("results/skin/response").query(
    "panel=='GSE255828' and scope=='single' and method in ['Contrast','Frozen']"
)
u = skin[skin.method == "Contrast"].set_index("unit", verify_integrity=True)
ref = (
    skin[skin.method == "Frozen"].set_index("unit", verify_integrity=True).loc[u.index]
)
keys(u.ligand, ref.ligand)
assert len(u) == 300 and u.groupby("ligand").size().eq(50).all()
save(
    pd.DataFrame(
        dict(
            signal=u.ligand,
            pries=u.mse,
            mean_ridge=ref.mse,
            logratio=np.log2(ref.mse / u.mse),
            hit=u.top1,
            hit_mean=ref.top1,
        )
    ).reset_index(),
    "F4_skin",
)
save(
    table("results/skin/mean_contrast").query(
        "panel=='GSE255828' and method in ['Robust','Frozen']"
    ),
    "F4_keratinocytes",
)
# ASMC read twice with separate dictionaries; donor identity is shared, gene panels differ.
arc = table("results/external/geo_response").query(
    "panel=='ASMC23' and method in ['Contrast','Frozen']"
)
pool = []
for src, ta, tb, panel in [
    ("Local", m0, m1, "ASMC22"),
    ("Archive", align(arc, "Frozen"), align(arc, "Contrast"), "ASMC23"),
]:
    for nm, rr in [("Mean ridge", ta), ("PRIES", tb)]:
        ov = align(table("data/omission_units").query("panel==@panel"), nm)
        rs = pd.DataFrame(
            dict(
                source=src,
                method=nm,
                recall=rr.top2,
                combined=rr.mse,
                omission=ov.omit_mean,
            )
        )
        pool.append(rs.reset_index())
        eq(
            ov.omit_mean.mean(),
            table("data/panels")
            .set_index("panel")
            .loc[panel, "mean_ridge" if nm == "Mean ridge" else "pries"],
        )
save(pd.concat(pool, ignore_index=True), "F4_refswap")
# Metadata describe units and do not set a threshold for inclusion in any result.
q = table("results/robust/new_human_responses").query(
    "method=='Contrast' and mode=='combined' and panel=='GSE168710'"
)
save(q[["study", "minimum"]], "F4_macrophage_QC")
q = table("results/robust/immune_units").query("method in ['Frozen','Contrast']")
save(
    q.groupby(["method"])[["mse", "top1", "mrr"]].mean().reset_index(),
    "F4_cross_species",
)
# V17: show the reference construction on the existing 359-study development dictionary.
# No evaluation study, query value, predicted rank or held-out loss enters the display selection.
dev = npz("results/export/models/PRIES_359")
labels = dev["candidates"]
mem = dev["membership"]
assert len(labels) == 23 and len(mem) == 438
assert len({w.split("__", 1)[1] for w in dev["training_ids"]}) == 359
assert np.all(
    np.array([w.split("__", 1)[0] for w in dev["training_ids"]]) == labels[mem]
)
assert dev["basis_i"].shape == (4039, 461)
x = dev["basis_i"]
Q = x[:, : len(labels)]
R = x[:, len(labels) :]
T = Q[:, mem] + R
order = "IFNA IFNB IFNG TNFA TGFB1 IL1B IL2 IL4 IL6 IL10 IL13 IL17A IL22 GMCSF EGF FGF2 HGF IGF1 VEGFA CXCL12 BMP2 BMP4 WNT3A".split()
assert set(order) == set(labels)
ld = pd.Index(labels).get_indexer(order)
gene_order = list(dict.fromkeys(np.argmax(np.abs(Q[:, ld]), axis=0)))
assert len(gene_order) == 16
panel = []
ener = []
for j, ln in enumerate(order):
    k = ld[j]
    g = mem == k
    Tj = T[:, g]
    eq(Tj.mean(1), Q[:, k])
    eq(R[:, g].mean(1), np.zeros(len(Q)))
    p2 = np.square(Tj).sum()
    q2 = g.sum() * np.square(Q[:, k]).sum()
    r2 = np.square(R[:, g]).sum()
    np.testing.assert_allclose(q2 + r2, p2, rtol=1e-12, atol=0)
    rms = np.sqrt(np.square(R[:, g]).mean(1))
    ener.append([ln, j + 1, g.sum(), q2, r2, p2, r2 / p2])
    for i, ix in enumerate(gene_order):
        panel.append(
            [
                ln,
                j + 1,
                g.sum(),
                dev["inference"][ix],
                i + 1,
                Q[ix, k],
                rms[ix],
                int(ix == np.argmax(abs(Q[:, k]))),
            ]
        )
save(
    pd.DataFrame(
        panel,
        columns="stimulus col n gene row mean_response rms_deviation anchor".split(),
    ),
    "F1_reference",
)
save(
    pd.DataFrame(
        ener, columns="stimulus col n mean_ss deviation_ss total_ss share".split()
    ),
    "F1_reference_norms",
)
# Report fixed (no query weights), conditional mean ridge, and the new fit separately.
ab = table("data/omission_units")
arm = ab[
    (ab.panel.isin(["ASMC22", "ASMC45_CV"]))
    & ab.method.isin(
        [
            "Zero",
            "Fixed reference",
            "Mean ridge",
            "Channel closure",
            "PRIES",
            "Scaled midpoint",
        ]
    )
]
assert len(arm) == 67 * 6
for (k, v), o in arm.groupby(["panel", "method"]):
    assert o.unit.is_unique and len(o) == (22 if k == "ASMC22" else 45)
    eq(
        o.omit_mean.to_numpy(),
        0.5 * (o.omit_first.to_numpy() + o.omit_second.to_numpy()),
    )
save(
    arm[["panel", "unit", "method", "omit_first", "omit_second", "omit_mean"]],
    "F3_endpoints",
)
stats = arm.groupby(["panel", "method"]).omit_mean.agg(["mean", "size"]).reset_index()
for group, o in stats.groupby("panel"):
    means = o.set_index("method")["mean"]
    print(
        group,
        "unit fixed vs zero, PRIES vs fixed, PRIES vs mean ridge:",
        [
            (1 - means[l] / means[h]) * 100
            for l, h in [
                ("Fixed reference", "Zero"),
                ("PRIES", "Fixed reference"),
                ("PRIES", "Mean ridge"),
            ]
        ],
    )
# Include absolute ranks and values for the ASMC queries; ranking is taken *after* fitting.
save(
    pd.DataFrame(
        [
            dict(
                donor=donor,
                signal=signal,
                rank=ranks[j, i],
                weight=weights[j, i],
                ref_type=("measured" if j < 2 else "prior"),
            )
            for i, donor in enumerate(ids)
            for j, signal in enumerate(m["candidates"])
        ]
    ),
    "F3_candidates",
)
# Coefficient distance to the best non-applied signal and exact shares of each
# donor's baseline loss. Only a change of axes on the same frozen fit.
competitor = 2 + np.argmax(weights[2:, :], axis=0)
runner = weights[competitor, np.arange(len(ids))]
margins = pd.DataFrame(
    dict(
        unit=ids,
        alternative=m["candidates"][competitor],
        alternative_weight=runner,
        IL13_margin=weights[0, :] - runner,
        IL17A_margin=weights[1, :] - runner,
    )
)
eq(
    ((margins.IL13_margin > 0).astype(int) + (margins.IL17A_margin > 0).astype(int))
    * 0.5,
    z3.recall,
)
save(margins, "F3_margins")
gain = pd.DataFrame(
    dict(
        shared_pct=100 * z3.common / z3.omission_base,
        directional_pct=100 * z3.direction / z3.omission_base,
        total_pct=100 * (1 - z3.omission / z3.omission_base),
    )
)
eq(gain.shared_pct + gain.directional_pct, gain.total_pct)
save(gain.reset_index(), "F3_contributions")
pd.DataFrame(files, columns=["name", "rows", "sha256"]).to_csv(
    dest / "index.tsv", sep="\t", index=False
)
(root / "checks/inputs.json").write_text(json.dumps(sources, indent=2), encoding="utf8")
print("No refitting. Saved", len(files), "tables from", len(sources), "inputs.")
print("D01", np.corrcoef(d01, pred)[0, 1], z3.iloc[0].to_dict())
print("Rank changes", pd.crosstab(c.top1, parent.hit_calibrated))
print(
    "Blood range", d4.logratio.min(), d4.logratio.max(), d4.hit.sum(), d4.hit_mean.sum()
)
print("Skin", u.ligand.unique(), np.quantile(np.log2(ref.mse / u.mse), [0, 0.5, 1]))
print("Cosines", z3.single13.mean(), z3.single17.mean())
