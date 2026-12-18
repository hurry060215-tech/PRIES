"""One-thread equality and time benchmark, including regularizer and PRESS updates."""

import argparse
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_info, threadpool_limits

import pries
from analysis.contrast.studies import context_ids
from analysis.paper import reproduce as paper


def verify(data, out, calibration="offset"):
    lig, meta, y, ev = data
    i = y.index[~ev]
    e = y.index[ev]
    blocks = context_ids(meta)
    s = meta.study
    studies = np.unique(s)
    # Reuse an immutable evaluation panel, supplied only on training columns.
    x = y.loc[i]
    f = y.loc[e]

    def new():
        return pries.StudySpectrum(x, meta.ligand, s, blocks, candidate_order=lig)

    def direct(name, tr, te):
        ref = pries.prepare_contrast_model(
            y.loc[:, tr], meta.ligand[tr], i, e, blocks=blocks[tr], candidate_order=lig
        )
        return ref.predict(y.loc[~ev, te], calibration=calibration)

    first = studies[0]
    h = s.eq(first)
    warm = new().hold_out(first, f.loc[:, ~h], calibration=calibration)
    paper.close(direct(first, ~h, h).prediction, warm.prediction)
    start = time.perf_counter()
    spec = new()
    setup = time.perf_counter() - start
    obs = []
    start = time.perf_counter()
    for j, name in enumerate(studies):
        held = s.eq(name)
        tr = ~held

        def run_fast(name=name, tr=tr):
            return spec.hold_out(name, f.loc[:, tr], calibration=calibration)

        def run_direct(name=name, tr=tr, held=held):
            return direct(name, tr, held)

        # Alternate order to reduce systematic cache and thermal effects.
        t0 = time.perf_counter()
        if j % 2 == 0:
            a = run_fast()
            t_fast = time.perf_counter() - t0
            t0 = time.perf_counter()
            b = run_direct()
            t_direct = time.perf_counter() - t0
        else:
            b = run_direct()
            t_direct = time.perf_counter() - t0
            t0 = time.perf_counter()
            a = run_fast()
            t_fast = time.perf_counter() - t0
        values = {
            "study": name,
            "held": int(held.sum()),
            "direct_s": t_direct,
            "spectrum_s": t_fast,
        }
        for key in [
            "coefficients",
            "prediction",
            "calibration",
            "signal_prediction",
            "deviation_prediction",
        ]:
            av, bv = getattr(a, key), getattr(b, key)
            np.testing.assert_array_equal(av.index, bv.index)
            if av.ndim == 2:
                np.testing.assert_array_equal(av.columns, bv.columns)
            paper.close(av, bv)
            values["max_" + key] = float(np.max(np.abs(av.values - bv.values)))
        np.testing.assert_array_equal(a.coefficients.idxmax(), b.coefficients.idxmax())
        # Rotating through all 23 candidates exercises the contrast map on each fold.
        check_label = lig[j % len(lig)]
        ea = a.omission_envelope(check_label)
        eb = b.omission_envelope(check_label)
        paper.close(ea.center, eb.center)
        paper.close(ea.gene_radius, eb.gene_radius)
        values["max_center"] = float(
            np.max(np.abs(ea.center.values - eb.center.values))
        )
        values["max_radius"] = float(
            np.max(np.abs(ea.gene_radius.values - eb.gene_radius.values))
        )
        obs.append(values)
        if (j + 1) % 100 == 0:
            print(
                j + 1,
                "folds",
                round(time.perf_counter() - start, 2),
                "seconds",
                flush=True,
            )
    frame = pd.DataFrame(obs)
    paper.save(frame, out / "fold_equality.tsv")
    results = {
        "calibration": calibration,
        "n_studies": len(frame),
        "queries": int(frame.held.sum()),
        "agreement_atol": 1e-10,
        "all_top1_equal": True,
        "normalization_and_regularization_recomputed": True,
        "warmup_study": first,
        "timing_scope": "Single-thread elapsed seconds, after loading. Includes input slicing, fit and prediction. Alternating order. Reusable setup counted once.",
        "direct_s": frame.direct_s.sum(),
        "setup_s": setup,
        "spectrum_s": frame.spectrum_s.sum() + setup,
        "factor": frame.direct_s.sum() / (frame.spectrum_s.sum() + setup),
        "max_errors": frame.filter(like="max_").max().to_dict(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "python": platform.python_version(),
        "cpu": platform.processor(),
        "blas": [
            {k: r.get(k) for k in ("internal_api", "num_threads", "version")}
            for r in threadpool_info()
        ],
    }
    (out / "checks.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf8"
    )
    print(json.dumps(results, indent=2), flush=True)


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--calibration", choices=["offset", "bounded"], default="offset")
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    paper.verify_inputs()
    verify(paper.read_archive(args.archive, out), out, args.calibration)


if __name__ == "__main__":
    main()
