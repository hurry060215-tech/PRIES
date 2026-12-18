"""Table S15. Recompute the two one-factor sweeps with the fixed study/donor partitions.
Uses the primary spectral eigencache and an independent implementation of
the fold algebra. Uses the saved ASMC basis with the original donor contrasts.
A verification failure stops the program. No row is selected for refitting.
"""

import argparse, tempfile, os, sys, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[key] = "1"
import numpy as np
import pandas as pd
from scipy.linalg import solve, cho_solve, cho_factor
from threadpoolctl import threadpool_limits

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--archive", type=Path, required=True)
parser.add_argument(
    "--results", type=Path, required=True, help="Result directory from run_contrast.py"
)
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--workers", type=int, default=3)
args = parser.parse_args()
if args.workers < 1:
    parser.error("Use a positive worker count")
out = args.out.resolve()
out.mkdir(parents=True, exist_ok=False)
sys.path[:0] = [str(root / "src"), str(root)]
import pries
from analysis.paper import reproduce

reproduce.verify_inputs()
results = args.results.resolve()


def read(p):
    return pd.read_table(p, float_precision="round_trip")


params = [(v, 1.0) for v in (0.01, 0.02, 0.05, 0.1, 0.2)] + [
    (0.05, v) for v in (0.25, 0.5, 2.0, 4.0)
]
refrow = params.index((0.05, 1.0))


def credit(w, targets):
    value = w[targets, np.arange(w.shape[1])][None, :]
    k = (w > value).sum(0)
    ties = (w == value).sum(0)
    assert np.all(ties > 0)
    top = lambda l: np.minimum(ties, np.maximum(0, l - k)) / ties
    rr = np.array(
        [sum(1 / (above + 1 + j) for j in range(t)) / t for above, t in zip(k, ties)]
    )
    return top(1), top(2), top(3), rr


def mult(ps, pr, y):
    de = (pr**2).sum(0)
    num = (pr * (y - ps)).sum(0)
    return np.clip(
        np.divide(
            num,
            de,
            out=np.ones_like(de),
            where=de > np.finfo(float).eps * (y * y).sum(0),
        ),
        0,
        2,
    )


def airway():
    m = np.load(results / "donors/PRIES_contrast_ASMC.npz", allow_pickle=False)
    obs = root / "analysis/paper/checkpoints/asmc_contrasts.npz"
    z = np.load(obs, allow_pickle=False)
    idx = pd.Index(z["genes"])
    i, e = idx.get_indexer(m["inference"]), idx.get_indexer(m["evaluation"])
    assert (
        len(i) == 3890
        and len(e) == 3857
        and len(set(i) | set(e)) == len(idx)
        and min(i.min(), e.min()) >= 0
    )
    x, f = m["basis_i"], m["basis_e"]
    k = len(m["candidates"])
    ms = m["membership"]
    assert k == 30 and len(ms) == 90 and tuple(m["candidates"][:2]) == ("IL13", "IL17A")
    y = z["Combined"][i]
    # Each observed omission is the remaining stimulus minus the combination.
    truth = [z[arm][e] - z["Combined"][e] for arm in ("IL17", "IL13")]
    ans = []
    for j, (alpha, beta) in enumerate(params):
        penalty = np.r_[
            alpha * (x[:, :k] ** 2).sum(0),
            np.repeat(beta * (x[:, k:] ** 2).sum() / len(ms), len(ms)),
        ]
        op = cho_solve(cho_factor(x.T @ x + np.diag(penalty)), x.T)
        theta = op @ y
        leverage = np.einsum("ij,ji->i", x, op)
        deleted = (y - x @ theta) / (1 - leverage[:, None])
        qs = (
            x[:, :k] @ theta[:k]
            - np.einsum("ij,ji->i", x[:, :k], op[:k])[:, None] * deleted
        )
        rs = y - deleted - qs
        c = mult(qs, rs, y)
        dev = f[:, k:] @ theta[k:]
        fitted = f[:, :k] @ theta[:k] + dev * c
        omits = []
        for t in [0, 1]:
            own = f[:, k:][:, ms == t] @ theta[k:][ms == t]
            omits.append(-np.outer(f[:, t], theta[t]) - 0.5 * (dev + own))
        recall = np.mean([credit(theta[:k], t)[1] for t in (0, 1)])
        ans.append(
            [
                np.mean((fitted - z["Combined"][e]) ** 2),
                100 * recall,
                np.mean((np.array(omits) - np.array(truth)) ** 2),
            ]
        )
        if j == refrow:
            saved = np.load(results / "donors/ASMC22_0_predictions.npz")
            assert np.array_equal(saved["units"], z["ids"]) and np.array_equal(
                saved["genes"], m["evaluation"]
            )
            gaps = [
                np.max(abs(val - saved[key]))
                for key, val in [
                    ("response", fitted),
                    ("omit_IL13", omits[0]),
                    ("omit_IL17A", omits[1]),
                    ("weights", theta[:k]),
                ]
            ]
            assert max(gaps) < 1e-10
            (out / "airway_default.json").write_text(
                json.dumps(
                    dict(max_abs=max(gaps), n_genes=len(e), donors=len(z["ids"]))
                )
            )
    return np.array(ans)


def archive():
    with tempfile.TemporaryDirectory() as tmp:
        lig, meta, raw, ev = reproduce.read_archive(args.archive, Path(tmp))
    assert (
        raw.shape == (8077, 736)
        and ev.sum() == 4038
        and len(lig) == 23
        and len(meta.study.unique()) == 599
    )
    blocks = meta.study.astype(str) + "|" + meta.cell.astype(str)
    cache = pries.StudySpectrum(
        raw.loc[~ev], meta.ligand, meta.study, blocks, candidate_order=lig
    )
    E = raw.loc[ev].to_numpy(dtype=float)
    X = cache.x
    U = cache.u
    V = cache.v
    labels = pd.Index(lig).get_indexer(meta.ligand)
    assert min(labels) >= 0 and np.array_equal(meta.index, raw.columns)
    studies = meta.study.to_numpy()
    codes = np.eye(len(lig))[labels]

    def fold(key):
        held = studies == key
        h = codes.copy()
        h[held] = 0
        counts = h.sum(0)
        assert min(counts) > 0
        q = (X @ h) / counts
        norms = (q * q).sum(0)
        mu0 = (cache.energy[~held].sum() - counts @ norms) / (~held).sum()
        us = U[held]
        uh = U.T @ h
        obs = X[:, held]
        t = E[:, held]
        er = E[:, ~held] / cache.scale[None, ~held]
        coef_scale = cache.scale[held] / np.median(
            cache.rms[np.unique(cache.block[~held])]
        )
        mask = ~held
        dims = len(lig)
        tmp = {}
        vals = []
        for step, (alpha, beta) in enumerate(params):
            mu = beta * mu0
            if beta not in tmp:
                z = 1 / (cache.d + mu)
                us1 = z[:, None] * us.T
                uh1 = z[:, None] * uh
                inv = solve(us @ us1, np.eye(held.sum()), assume_a="pos")
                hcorr = uh1 - us1 @ (inv @ (us @ uh1))
                b0 = -(U @ us1) @ inv
                ell = U @ hcorr
                b0[held] = 0
                ell[held] = 0
                j = V @ hcorr
                f = V @ us1
                hat0 = cache.v2 @ z - np.sum((f @ inv) * f, axis=1)
                tmp[beta] = (b0, ell, j, hat0)
            b0, ell, j, hat0 = tmp[beta]
            d = alpha * norms - mu / counts
            C = solve(np.eye(dims) + (h.T @ ell) * d, np.eye(dims))
            w = C @ (h.T @ b0)
            coeff = b0 - ell @ (d[:, None] * w)
            center = h @ (w / counts[:, None])
            A = j @ C.T
            diag = hat0 - ((j * d) * A).sum(1)
            diag_s = (q * A).sum(1)
            res = (obs - X @ coeff) / (1 - diag[:, None])
            ps = q @ w - diag_s[:, None] * res
            c = mult(ps, obs - ps - res, obs)
            fitted = (er @ (center + (coeff - center) * c)[mask]) * cache.scale[held]
            r1, _, r3, rr = credit(w * coef_scale, labels[held])
            vals.append(np.c_[((fitted - t) ** 2).mean(0), 100 * r1, 100 * r3, rr])
        return np.flatnonzero(held), np.stack(vals)

    a = np.empty((len(params), len(studies), 4))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for k, (ii, values) in enumerate(pool.map(fold, np.unique(studies))):
            a[:, ii, :] = values
            if k % 150 == 0:
                print("Study", k + 1, "of 599", flush=True)
    return a.mean(1)


with threadpool_limits(limits=1):
    checks = airway()
    loso = archive()
columns = [
    "loso_mse",
    "loso_top1",
    "loso_top3",
    "loso_mrr",
    "asmc_comb_mse",
    "asmc_recall2",
    "asmc_omit_mse",
]
values = np.c_[loso, checks]
frame = pd.DataFrame(params, columns=["alpha_mean", "alpha_dev"])
frame["is_default"] = np.arange(len(params)) == refrow
frame[columns] = values
frame.to_csv(
    out / "S15_hyperparam_sensitivity.tsv", index=False, sep="\t", lineterminator="\n"
)
# Read the deposited, full-precision comparison table only after all predictions.
table = read(root / "analysis/current/expected/S15_hyperparam_sensitivity.tsv")
pd.testing.assert_frame_equal(frame, table, check_exact=False, rtol=0, atol=1e-10)
delta = (frame[columns] - table[columns]).abs().max().to_dict()
(out / "checks.json").write_text(
    json.dumps(
        {"max_abs": delta, "settings": len(params), "default": params[refrow]}, indent=2
    )
    + "\n"
)
print("Table S15 matched all nine settings.", delta)
