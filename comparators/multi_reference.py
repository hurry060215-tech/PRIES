"""Run the upstream Lignature functions with the individual PRIES reference units."""

import argparse
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from analysis.contrast.bench import method_summary
from analysis.paper import reproduce as paper

HERE = Path(__file__).resolve().parent
PIN = {
    "getSigScore.R": "7cbdd8a49a99ca046a0a7fcfe7130d37032d729bea01ff8a1b52983859d6fd5e",
    "getLScore.R": "715cd565f7bb07670e697fe630af7f78b5f625eadcd86fc2bc0e2168834315b8",
    "getLcomb.R": "2bacd2b8628119e4acb93ada4642b207e4921da6884929fb5d4ee7834f563b63",
}


def prepare(archive, folder):
    lig, m, data, ev = paper.read_archive(archive, folder)
    y = data.loc[~ev]
    if y.shape != (4039, 736):
        raise ValueError("Unexpected fitting genes")
    paper.save(m[["study", "ligand"]].assign(unit=m.index), folder / "units.tsv")
    paper.save(pd.DataFrame({"gene": y.index}), folder / "genes.tsv")
    paper.save(pd.DataFrame({"ligand": lig}), folder / "ligands.tsv")
    y.values.T.astype("<f8").tofile(folder / "only_i.bin")


def collect(studies, out):
    meta = paper.read(out / "units.tsv")
    lig = paper.read(out / "ligands.tsv").ligand.to_list()
    reference = paper.read(studies / "LOSO_queries.tsv")
    models = ["Contrast", "Frozen", "Profile", "Residual", "CytoSig-z"]
    old = reference[reference.method.isin(models)].copy()
    cols = ["panel", "unit", "study", "ligand", "method", "top1", "top3", "mrr"]
    values = []
    frames = []
    for i, row in meta.iterrows():
        frame = paper.read(out / f"per_query/scores_{i + 1:04d}.tsv")
        frames.append(frame)
        if (
            len(frame) != 5
            or not frame.method.is_unique
            or not frame.unit_id.eq(row.unit).all()
            or not frame.study.eq(row.study).all()
            or not frame.target.eq(row.ligand).all()
            or not frame.n_reference.eq((meta.study != row.study).sum()).all()
        ):
            raise ValueError(f"Mismatched IDs or fold {i}")
        for _, entry in frame.iterrows():
            r = paper.rank_credit(lig, entry[lig].to_numpy(float), [row.ligand])
            values.append(
                [
                    "LOSO",
                    row.unit,
                    row.study,
                    row.ligand,
                    "Lignature_" + entry.method,
                    r["top1"],
                    r["top3"],
                    r["mrr"],
                ]
            )
    table = pd.concat(
        [old[cols], pd.DataFrame(values, columns=cols)], ignore_index=True
    )
    paper.save(pd.concat(frames, ignore_index=True), out / "scores.tsv")
    paper.save(table, out / "metrics.tsv")
    paired = method_summary(table, ["top1", "top3", "mrr"])
    paper.save(paired, out / "paired.tsv")
    print(table.groupby("method")[["top1", "top3", "mrr"]].mean().to_string())
    return len(table)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("out", "archive", "source", "studies"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    if args.workers < 1:
        raise ValueError("At least one worker required")
    out = args.out.resolve()
    source = args.source.resolve()
    for name, expected in PIN.items():
        if paper.sha(source / name) != expected:
            raise ValueError("Upstream source changed: " + name)
    paper.verify_inputs()
    out.mkdir(parents=True, exist_ok=False)
    prepare(args.archive, out)
    (out / "per_query").mkdir()

    def run(i):
        env = os.environ.copy()
        env.update(
            {
                "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
                "LC_ALL": "C",
                "LANG": "C",
            }
        )
        with (out / f"worker_{i}.log").open("x", encoding="utf8") as f:
            subprocess.run(
                [
                    "Rscript",
                    "--vanilla",
                    str(HERE / "multi_reference.R"),
                    str(source),
                    str(out),
                    str(out),
                    str(i),
                    str(args.workers),
                ],
                check=True,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        list(ex.map(run, range(1, args.workers + 1)))
    n = collect(args.studies, out)
    result = {
        "methods_sha256": PIN,
        "reference_sha256": paper.sha(out / "only_i.bin"),
        "n_rows_including_pries_controls": n,
        "queries": 736,
        "sources": 599,
        "per_query_methods": 5,
        "candidate_count": 23,
        "seed": "20261209 + zero-based index",
        "fold_cv": "getLcomb default",
        "fitting_only": True,
        "full_study_removed": True,
    }
    (out / "checks.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    main()
