"""Rebuild the held-out expression and stimulus results with the two CytoSig files."""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]
from analysis.current.archive_inputs import prepare
from analysis.contrast.studies import context_ids
from analysis.paper import reproduce as paper
from pries import StudySpectrum


def run(archive, out, fetch, bundle=None):
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    paper.verify_inputs()
    prepare(archive, download=fetch, bundle=bundle)
    out.mkdir(parents=True)
    lig, meta, y, ev = paper.read_archive(archive, out)
    if (
        y.shape != (8077, 736)
        or ev.sum() != 4038
        or len(lig) != 23
        or meta.study.nunique() != 599
    ):
        raise ValueError("Unexpected archive axes")
    study = meta.study
    blocks = context_ids(meta)
    cache = StudySpectrum(y.loc[~ev], meta.ligand, study, blocks, candidate_order=lig)
    evaluation = y.loc[ev]
    estimates = []
    weights = []
    for number, label in enumerate(sorted(study.unique()), 1):
        test = study.eq(label)
        train = ~test
        f = evaluation.loc[:, train]
        pred = cache.hold_out(label, f, calibration="offset")
        # Only now read evaluation outcomes. The projection is a diagnostic.
        ids = pred.prediction.columns
        ye = evaluation.loc[:, ids].to_numpy()
        q = f.T.groupby(meta.loc[train, "ligand"]).mean().loc[lig].T
        bound, rank = paper.projection(q.to_numpy(), ye)
        mse = paper.mse(pred.prediction.to_numpy() - ye)
        floor = paper.mse(bound - ye)
        for j, unit in enumerate(ids):
            true = meta.loc[unit, "ligand"]
            v = pred.coefficients.loc[lig, unit].to_numpy()
            scores = paper.rank_credit(lig, v, [true])
            estimates.append(
                dict(
                    unit=unit,
                    study=label,
                    ligand=true,
                    mse=mse[j],
                    mean_space_floor=floor[j],
                    mean_rank=rank,
                    top1=scores["top1"],
                    top3=scores["top3"],
                    mrr=scores["mrr"],
                )
            )
        weights.append(pred.coefficients.T)
        if number % 100 == 0:
            print(number, "study exclusions", flush=True)
    frame = (
        pd.DataFrame(estimates).set_index("unit", verify_integrity=True).loc[meta.index]
    )
    measured = frame[["mse", "top1", "top3", "mrr"]].mean()
    check = (
        paper.read(HERE / "expected/F2_summary.tsv").set_index("method").loc["PRIES"]
    )
    paper.close(measured, check.loc[measured.index].astype(float))
    below = int((frame.mse < frame.mean_space_floor).sum())
    if below != 731 or round(frame.top1.sum()) != 532:
        raise ValueError("Reported counts do not match")
    paper.save(frame.rename_axis("unit").reset_index(), out / "queries.tsv")
    w = pd.concat(weights, verify_integrity=True).loc[meta.index, lig]
    paper.save(w.rename_axis("unit").reset_index(), out / "weights.tsv")
    result = dict(
        studies=599,
        queries=len(frame),
        stimuli=len(lig),
        n_fit=int((~ev).sum()),
        n_eval=int(ev.sum()),
        below_mean_space_floor=below,
        mean_space_floor=float(frame.mean_space_floor.mean()),
        top1_credits=float(frame.top1.sum()),
        **measured.to_dict(),
    )
    (out / "summary.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf8"
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=ROOT / "inputs")
    p.add_argument("--zip", type=Path, help="Local Mendeley version 1 zip")
    p.add_argument(
        "--fetch", action="store_true", help="Retrieve and check the two missing files"
    )
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    with threadpool_limits(limits=1):
        run(args.archive.resolve(), args.out.resolve(), args.fetch, args.zip)
