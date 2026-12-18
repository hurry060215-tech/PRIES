"""Predict with a saved PRIES reference. No installation or network access is needed."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Allow both this checkout and the portable inference-only bundle.
ROOT = Path(__file__).resolve().parent
if (ROOT / "src/pries").is_dir():
    sys.path.insert(0, str(ROOT / "src"))
from pries import ContrastModel


def read_query(path):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        header = next(csv.reader(f, delimiter="\t"))
    if (
        len(header) < 2
        or len(set(header)) != len(header)
        or any(not key for key in header)
    ):
        raise ValueError(
            "Expected one gene ID column followed by uniquely named queries"
        )
    frame = pd.read_csv(
        path,
        sep="\t",
        encoding="utf-8-sig",
        dtype={header[0]: str},
        keep_default_na=False,
        float_precision="round_trip",
    )
    table = frame.set_index(header[0], verify_integrity=True)
    if (
        table.empty
        or (table.index == "").any()
        or not np.isfinite(table.to_numpy(float)).all()
    ):
        raise ValueError("Missing or nonnumeric expression values")
    return table.astype(float)


def predict_file(
    model_file, query_file, out, omit=(), calibration="offset", refit_subset=False, *, close=()
):
    if out.exists():
        raise FileExistsError("Use a new result directory")
    ref = ContrastModel.load(model_file)
    if len(set(omit)) != len(omit) or not set(omit).issubset(ref.candidates):
        raise ValueError(
            f"Specify each applied candidate once. Known IDs are {list(ref.candidates)}"
        )
    if len(set(close)) != len(close) or not set(close).issubset(ref.candidates):
        raise ValueError("Use unique candidate IDs for channel closure")
    query = read_query(query_file)
    original_n = len(ref.inference)
    if refit_subset:
        ref = ref.restrict(query.index)
    fit = ref.predict(query, calibration=calibration)
    out.mkdir(parents=True, exist_ok=False)

    def save(x, name, key="gene"):
        x.to_csv(out / name, sep="\t", index_label=key, lineterminator="\n")

    save(fit.coefficients, "coefficients.tsv", "candidate")
    save(
        fit.coefficients.rank(ascending=False, method="average"),
        "ranks.tsv",
        "candidate",
    )
    save(fit.prediction, "prediction.tsv")
    save(fit.calibration, "calibration.tsv", "query")
    closures = []
    for i, stimulus in enumerate(close, 1):
        delta = fit.intervene(stimulus)
        prefix = f"close_{i:02d}"
        save(delta, prefix + "_change.tsv")
        save(fit.prediction + delta, prefix + "_remaining.tsv")
        closures.append({"candidate": stimulus, "prefix": prefix, "mode": "channel"})
    contrasts = []
    for i, stimulus in enumerate(omit, 1):
        envelope = fit.omission_envelope(stimulus)
        center = envelope.center
        radius = envelope.gene_radius
        prefix = f"omit_{i:02d}"
        contrasts.append({"candidate": stimulus, "prefix": prefix, "mode": "parallel", "applied": True})
        save(center, prefix + "_change.tsv")
        save(fit.prediction + center, prefix + "_remaining.tsv")
        save(center - radius, prefix + "_lower.tsv")
        save(center + radius, prefix + "_upper.tsv")
        save((center.abs() > radius).astype(int), prefix + "_sign_stable.tsv")
    result = {
        "reference": model_file.name,
        "reference_training_profiles": len(ref.training_ids),
        "candidates": len(ref.candidates),
        "queries": query.shape[1],
        "inference_genes": len(ref.inference),
        "reference_inference_genes": original_n,
        "evaluation_genes": len(ref.evaluation),
        "refit_subset": refit_subset,
        "calibration": calibration,
        "omissions": contrasts,
        "closures": closures,
        "held_fixed": "all other mean weights and fitted calibration offset",
        "closure_convention": "only the named channel is removed from the original fit",
        "contrast_convention": "parallel arm without specified component minus the combined arm",
        "interval_type": "sensitivity to loss fractions of other components. No sampling coverage implied.",
    }
    (out / "run.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", type=Path, required=True)
    p.add_argument(
        "--query",
        type=Path,
        required=True,
        help="TSV of log2 responses on fitting genes only",
    )
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--omit",
        action="append",
        default=[],
        help="An applied stimulus to omit. Repeat for each contrast.",
    )
    p.add_argument("--close", action="append", default=[],
                   help="Remove only the named fitted model channel. Repeat for separate closures.")
    p.add_argument("--calibration", choices=["offset", "bounded"], default="offset")
    p.add_argument(
        "--refit-subset",
        action="store_true",
        help="Rebuild reference on an explicitly reported subset of fitting genes",
    )
    opt = p.parse_args()
    ans = predict_file(
        opt.model, opt.query, opt.out, opt.omit, opt.calibration, opt.refit_subset, close=opt.close
    )
    print(json.dumps(ans, indent=2))


if __name__ == "__main__":
    main()
