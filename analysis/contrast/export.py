"""Save and check the two validation references and a full archive deployment reference."""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import pries
from analysis.contrast.extension_data import landmark_cpm
from analysis.contrast.external import check_coverage
from analysis.contrast.skin import libraries
from analysis.contrast.studies import context_ids
from analysis.light.studies import split_studies
from analysis.paper import reproduce as paper

ROOT = Path(__file__).resolve().parents[2]


def save_panel(m, prefix):
    audit = m.identifiability()
    audit.to_csv(
        prefix.with_suffix(".identifiability.tsv"),
        sep="\t",
        index_label="candidate",
        lineterminator="\n",
    )
    axes = pd.concat(
        [
            pd.DataFrame({"gene": idx, "role": role})
            for idx, role in [(m.inference, "inference"), (m.evaluation, "evaluation")]
        ],
        ignore_index=True,
    )
    paper.save(axes, prefix.with_suffix(".genes.tsv"))
    paper.save(
        pd.DataFrame({"candidate": m.candidates}), prefix.with_suffix(".candidates.tsv")
    )


def score_export(path, query, expected, eg, output, omit=(), subset=False):
    m = pries.ContrastModel.load(path)
    if subset:
        m = m.restrict(query.index)
    fit = m.predict(query)
    result = {
        "queries": query.shape[1],
        "model_sha256": paper.sha(path),
        "n_inference": len(m.inference),
        "n_evaluation": len(m.evaluation),
        "n_candidates": len(m.candidates),
    }
    if "weights" in expected:
        paper.close(fit.coefficients, expected["weights"])
        result["max_coefficient_error"] = float(
            np.max(np.abs(fit.coefficients.values - expected["weights"]))
        )
    if "response" in expected:
        pred = fit.prediction.loc[eg].values
        paper.close(pred, expected["response"])
        result["max_response_error"] = float(
            np.max(np.abs(pred - expected["response"]))
        )
    for k in omit:
        pred = fit.omission(k).loc[eg].values
        paper.close(pred, expected["omit_" + k])
        result["max_change_error_" + k] = float(
            np.max(np.abs(pred - expected["omit_" + k]))
        )
    example = query.iloc[:, [0]].copy()
    example.columns = ["example_001"]
    name = path.stem
    input_file = output / (name + ".query.tsv")
    example.to_csv(input_file, sep="\t", index_label="gene", lineterminator="\n")
    output_dir = output / (name + "_output")
    options = [
        sys.executable,
        "-I",
        "-B",
        str(ROOT / "predict.py"),
        "--model",
        str(path),
        "--query",
        str(input_file),
        "--out",
        str(output_dir),
    ]
    for k in omit:
        options.extend(["--omit", k])
    if subset:
        options.append("--refit-subset")
    subprocess.run(options, check=True, stdout=subprocess.DEVNULL)

    def read_result(filename):
        return pd.read_csv(
            output_dir / filename, sep="\t", index_col=0, float_precision="round_trip"
        )

    paper.close(read_result("prediction.tsv"), fit.prediction.iloc[:, [0]])
    paper.close(read_result("coefficients.tsv"), fit.coefficients.iloc[:, [0]])
    for i, key in enumerate(omit, 1):
        paper.close(
            read_result(f"omit_{i:02d}_change.tsv"), fit.omission(key).iloc[:, [0]]
        )
    result["standalone_example"] = "passed"
    return result, fit


def export(data, checks, inputs, folder):
    out = folder / "models"
    out.mkdir()
    lig, meta, matrix, ev = data
    dev = split_studies(meta)
    train = out / "PRIES_359.npz"
    full = out / "PRIES_599.npz"
    donor = out / "PRIES_ASMC_45.npz"
    shutil.copyfile(checks / "studies/PRIES_contrast_359.npz", train)
    shutil.copyfile(checks / "donors/PRIES_contrast_ASMC.npz", donor)
    reference = pries.prepare_contrast_model(
        matrix,
        meta.ligand,
        matrix.index[~ev],
        matrix.index[ev],
        blocks=context_ids(meta),
        candidate_order=lig,
    )
    reference.save(full)
    for path in [train, full, donor]:
        save_panel(pries.ContrastModel.load(path), path)
    results = {}
    with np.load(checks / "studies/reserve_weights.npz", allow_pickle=False) as w:
        np.testing.assert_array_equal(w["units"], matrix.columns[~dev])
        np.testing.assert_array_equal(w["ligands"], lig)
        result, r = score_export(
            train,
            matrix.loc[~ev, ~dev],
            {"weights": w["coefficients"].T},
            matrix.index[ev],
            out,
        )
        target = (
            paper.read(checks / "studies/reserve_queries.tsv")
            .query("method=='Contrast'")
            .set_index("unit")
        )
        loss = paper.mse(r.prediction.values - matrix.loc[ev, ~dev].values)
        paper.close(loss, target.loc[w["units"], "mse"])
        result["max_loss_error"] = float(
            np.max(abs(loss - target.loc[w["units"], "mse"].values))
        )
        results[train.stem] = result
    with np.load(paper.CK / "asmc_contrasts.npz") as z, np.load(paper.DESIGN) as design:
        mask = design["roles"] == "infer"
        query = pd.DataFrame(
            z["Combined"][mask], index=z["genes"][mask], columns=z["ids"]
        )
        first = np.load(checks / "donors/ASMC22_0_predictions.npz", allow_pickle=False)
        expected = np.load(checks / "robust/vectors/ASMC22_0.npz", allow_pickle=False)
        np.testing.assert_array_equal(first["units"], expected["units"])
        np.testing.assert_array_equal(query.columns, expected["units"])
        np.testing.assert_array_equal(first["genes"], expected["genes"])
        expected_data = {
            "weights": first["weights"],
            "response": first["response"],
            "omit_IL13": expected["center_IL13"],
            "omit_IL17A": expected["center_IL17A"],
        }
        results[donor.stem], _ = score_export(
            donor, query, expected_data, expected["genes"], out, ("IL13", "IL17A")
        )
    raw, groups, _ = libraries(inputs)
    cpm = landmark_cpm(raw, data)
    ctrl = groups.index[groups == "control"]
    high = raw.loc[cpm.index, ctrl].mean(1) >= 10
    table = np.log2(1 + cpm.loc[high])
    ii, ee = check_coverage(table.index, matrix, ev)
    combo = groups.index[groups == "combined"]
    query = table.loc[ii, combo].sub(table.loc[ii, ctrl].mean(1), axis=0)
    with np.load(checks / "skin/GSE255828_predictions.npz") as saved:
        np.testing.assert_array_equal(saved["units"], query.columns)
        np.testing.assert_array_equal(saved["genes"], ee)
        np.testing.assert_array_equal(saved["ligands"], lig)
        expected_data = {
            "weights": saved["coefficients"],
            "response": saved["response"],
            "omit_IL17A": saved["omit_IL17A"],
            "omit_TNFA": saved["omit_TNFA"],
        }
        results[full.stem], _ = score_export(
            full, query, expected_data, ee, out, ("IL17A", "TNFA"), True
        )
    (folder / "checks.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf8"
    )
    print(json.dumps(results, indent=2), flush=True)


@threadpool_limits.wrap(limits=1)
def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("out", "archive", "checks", "inputs"):
        p.add_argument("--" + k, type=Path, required=True)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    paper.verify_inputs()
    export(paper.read_archive(args.archive, out), args.checks, args.inputs, out)


if __name__ == "__main__":
    main()
