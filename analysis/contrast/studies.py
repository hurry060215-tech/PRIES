"""Archived LOSO and partition checks from hash-verified upstream inputs."""

from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import pries
from analysis.contrast.bench import PROPOSED, error_rows, fit_panel, method_summary
from analysis.light.studies import split_studies
from analysis.paper import reproduce as paper


def context_ids(meta):
    return meta.study.astype(str) + "|" + meta.cell.astype(str)


def study_run(lig, meta, matrix, ev, folder, workers):
    dev = split_studies(meta)
    ids = meta.index.to_numpy(str)
    study = meta.study.to_numpy(str)
    blocks = context_ids(meta)
    np.testing.assert_array_equal(meta.index, matrix.columns)
    paper.save(
        meta.assign(
            unit=ids, block=blocks, role=np.where(dev, "development", "reserve")
        ),
        folder / "split.tsv",
    )
    locked = np.load(paper.CK / "loso_scores.npz", allow_pickle=False)
    np.testing.assert_array_equal(ids, locked["units"])
    np.testing.assert_array_equal(lig, locked["ligands"])
    old_errors = (
        paper.read(paper.CK / "loso_errors.tsv.gz")
        .query("method=='Ridge'")
        .set_index("unit_id")
        .loc[ids, "mse"]
        .values
    )
    frames = []
    audits = []
    t0 = time.perf_counter()
    for panel in ["reserve", "development", "LOSO"]:
        if panel == "reserve":
            folds = [(dev, ~dev)]
        else:
            pool = dev if panel == "development" else np.ones(len(ids), bool)
            folds = [
                (pool & (study != s), pool & (study == s))
                for s in np.unique(study[pool])
            ]
        expected = np.flatnonzero(~dev if panel == "reserve" else pool)
        order = np.concatenate([np.where(te)[0] for _, te in folds])
        np.testing.assert_array_equal(np.sort(order), expected)

        def job(fold, panel=panel):
            tr, te = fold
            if set(study[tr]) & set(study[te]):
                raise ValueError("Query study included in training")
            scores, aux = fit_panel(
                matrix.loc[:, tr],
                meta.ligand[tr],
                blocks[tr],
                matrix.loc[~ev, te],
                matrix.index[ev],
                lig,
            )
            new = aux["fit"]
            if panel == "reserve":
                obj = folder / "PRIES_contrast_359.npz"
                aux["model"].save(obj)
                restored = pries.ContrastModel.load(obj).predict(matrix.loc[~ev, te])
                paper.close(restored.coefficients, new.coefficients)
                paper.close(restored.prediction, new.prediction)
                paper.close(restored.calibration, new.calibration)
                bounded = aux["bounded_fit"]
                loaded = pries.ContrastModel.load(obj).predict(
                    matrix.loc[~ev, te], calibration="bounded"
                )
                paper.close(loaded.prediction, bounded.prediction)
                paper.close(loaded.coefficients, bounded.coefficients)
                example = matrix.loc[~ev, te].iloc[:, [0]].copy()
                example.columns = ["query_001"]
                example.to_csv(
                    folder / "example.tsv",
                    sep="\t",
                    index_label="gene",
                    lineterminator="\n",
                )
            if panel == "LOSO":
                paper.close(scores["Frozen"].weights, locked["Ridge"][te].T)
                from analysis.contrast.bench import Scores

                scores["CytoSig-z"] = Scores(locked["CytoSig-z"][te].T, None)
            frame = error_rows(
                scores,
                [[k] for k in meta.ligand[te]],
                matrix.loc[ev, te].values,
                lig,
                ids[te],
                study[te],
                panel,
            )
            if panel == "LOSO":
                paper.close(frame.loc[frame.method == "Frozen", "mse"], old_errors[te])
            audit = pd.DataFrame(
                {
                    "panel": panel,
                    "unit": ids[te],
                    "study": study[te],
                    "n_train": int(tr.sum()),
                    "n_test": int(te.sum()),
                    "n_contexts": blocks[tr].nunique(),
                    "mu": aux["model"].penalty[-1],
                    "calibration": new.calibration.values,
                    "bounded_step": aux["bounded_fit"].calibration.values,
                    "new_seconds_fold": aux["time_model"],
                    "all_seconds_fold": aux["time_all"],
                }
            )
            return frame, audit, new.coefficients.values.T.copy()

        values = []
        with ThreadPoolExecutor(max_workers=workers) as pool_exec:
            for i, item in enumerate(pool_exec.map(job, folds), 1):
                values.append(item)
                if i % 100 == 0:
                    print(
                        panel,
                        i,
                        "/",
                        len(folds),
                        "folds",
                        round(time.perf_counter() - t0, 1),
                        "s",
                        flush=True,
                    )
        frame = pd.concat([x[0] for x in values], ignore_index=True)
        audits.append(pd.concat([x[1] for x in values], ignore_index=True))
        frames.append(frame)
        a = np.row_stack([x[2] for x in values])
        np.savez_compressed(
            folder / (panel + "_weights.npz"),
            units=ids[expected],
            ligands=lig,
            coefficients=a[np.argsort(order)],
        )
        paper.save(frame, folder / (panel + "_queries.tsv"))
        print(
            panel,
            frame.groupby("method")[["mse", "top1", "top3", "mrr"]]
            .mean()
            .round(6)
            .to_string(),
            sep="\n",
            flush=True,
        )
    all_rows = pd.concat(frames, ignore_index=True)
    table = method_summary(all_rows, ["mse", "mae", "top1", "top3", "mrr"])
    paper.save(table, folder / "paired.tsv")
    bounded = method_summary(
        all_rows, ["mse", "mae", "top1", "top3", "mrr"], candidate="Bounded"
    )
    paper.save(
        bounded.rename(columns={"contrast": "bounded"}), folder / "paired_bounded.tsv"
    )
    by = all_rows.groupby(["panel", "method", "ligand"])
    methods = by[["mse", "mae", "top1", "top3", "mrr"]].mean()
    methods["queries"] = by.size()
    paper.save(methods.reset_index(), folder / "by_ligand.tsv")
    paper.save(pd.concat(audits, ignore_index=True), folder / "folds.tsv")
    if all_rows.method.eq(PROPOSED).sum() != 438 + 298 + 736:
        raise ValueError("Incorrect evaluated denominator")
    return all_rows


@threadpool_limits.wrap(limits=1)
def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--archive", type=Path, required=True)
    arg.add_argument("--out", type=Path, required=True)
    arg.add_argument("--workers", type=int, default=3)
    args = arg.parse_args()
    paper.verify_inputs()
    out = args.out.resolve()
    out.mkdir(exist_ok=False, parents=True)
    lig, meta, matrix, ev = paper.read_archive(args.archive, out)
    result = study_run(lig, meta, matrix, ev, out, args.workers)
    checks = {
        "paper_inputs_verified": True,
        "frozen_loso_coefficients_and_mse_verified_atol": 1e-10,
        "n_studies": meta.study.nunique(),
        "n_candidates": len(lig),
        "n_profile_units": len(meta),
        "n_rows": len(result),
        "model_sha256": paper.sha(out / "PRIES_contrast_359.npz"),
        "decision_sha256": paper.sha(Path(__file__).parent / "decision.md"),
    }
    (out / "checks.json").write_text(
        json.dumps(checks, indent=2) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    main()
