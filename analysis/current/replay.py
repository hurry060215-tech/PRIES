"""Entry point for the study, donor, omission and transfer experiments.

Run at the repository root. Supply an unused output directory for every replay.
--fetch-inputs is a separate, explicit network step. Default replay is offline.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
LIGNATURE = "7798d3b1a46c9c067e6bb0b0ba9403a9cb55a3e7"


def parameters():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "inputs")
    p.add_argument(
        "--archive",
        type=Path,
        help="Directory with the CytoSig and NicheNet input tree",
    )
    p.add_argument("--asmc", type=Path, help="GSE146374_RawExpData_67Indivs.csv.gz")
    p.add_argument("--prior", type=Path, help="TSV.GZ from analysis/export_prior.R")
    p.add_argument("--vendor", type=Path, help="LignatureData input directory")
    p.add_argument(
        "--lignature",
        type=Path,
        help="R directory with the three pinned Lignature files",
    )
    p.add_argument("--inputs", type=Path, help="External experiment cache")
    p.add_argument("--zip", type=Path, help="Local Mendeley version 1 zip")
    p.add_argument("--workers", type=int, default=3)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--fetch-inputs",
        action="store_true",
        help="Download missing public inputs and exit",
    )
    mode.add_argument(
        "--check-inputs", action="store_true", help="Verify existing inputs and exit"
    )
    mode.add_argument("--out", type=Path, help="New run directory")
    mode.add_argument(
        "--plan",
        action="store_true",
        help="Show the exact offline commands without running them",
    )
    a = p.parse_args()
    if a.workers < 1:
        p.error("Use a positive worker count")
    a.cache = a.cache.resolve()
    a.archive = (a.archive or a.cache).resolve()
    a.asmc = (
        a.asmc or a.cache / "geo_cohort/GSE146374_RawExpData_67Indivs.csv.gz"
    ).resolve()
    a.prior = (
        a.prior
        or a.archive / "picn_nature_redesign_20261209/data/nichenet_v2_lt.tsv.gz"
    ).resolve()
    a.vendor = (a.vendor or a.cache / "vendor").resolve()
    a.lignature = (a.lignature or a.vendor / "Lignature-main/R").resolve()
    a.inputs = (a.inputs or a.cache / "external").resolve()
    if a.out is not None:
        a.out = a.out.resolve()
    return a


def environment():
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT / "src"), str(ROOT)])
    for key in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        env[key] = "1"
    env["PYTHONUTF8"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if os.name == "nt":
        env["LC_ALL"] = env["LANG"] = "C"
    return env


def inputs(a, env):
    sys.path[:0] = [str(ROOT / "src"), str(ROOT)]
    from analysis.contrast import sources
    from comparators.multi_reference import PIN
    from analysis.paper.reproduce import verify_inputs

    verify_inputs()
    from analysis.current.archive_inputs import prepare

    prepare(a.archive, download=a.fetch_inputs, bundle=a.zip)
    if a.fetch_inputs:
        env["PICN_DATA_ROOT"] = str(a.archive)
        subprocess.run(
            [sys.executable, "-B", "analysis/prepare_loso_inputs.py"],
            cwd=ROOT,
            env=env,
            check=True,
        )
    if not a.prior.is_file():
        raise FileNotFoundError(a.prior)
    for filename, expected in PIN.items():
        url = f"https://raw.githubusercontent.com/yingxinac/Lignature/{LIGNATURE}/R/{filename}"
        sources.fetch_simple(url, a.lignature / filename, expected, a.fetch_inputs)
    sources.run(a.inputs, a.vendor, a.asmc, a.fetch_inputs)
    print(
        "Source checks complete. The estimator computes its own axis checks during the replay."
    )


def commands(a):
    target = a.out if a.out else Path("NEW_RUN")
    results = target / "results"
    archive = ["--archive", a.archive]
    donors = ["--asmc", a.asmc, "--prior", a.prior]
    inputs = ["--inputs", a.inputs]
    workers = ["--workers", str(a.workers)]
    shared = [*archive, *donors, *inputs]
    yield (
        "main",
        ["run_contrast.py", *shared, "--vendor", a.vendor, *workers, "--out", results],
    )
    yield (
        "projections",
        [
            "-m",
            "comparators.representation",
            *shared,
            "--checks",
            results,
            "--out",
            results / "representation",
        ],
    )
    yield (
        "controls",
        [
            "-m",
            "comparators.negative_controls",
            *shared,
            "--out",
            results / "specificity",
        ],
    )
    yield (
        "fixed",
        [
            "-m",
            "comparators.fixed_reference",
            *archive,
            "--asmc",
            a.asmc,
            "--experiment",
            results,
            "--out",
            results / "fixed_controls",
        ],
    )
    yield (
        "lignature",
        [
            "-m",
            "comparators.multi_reference",
            *archive,
            "--source",
            a.lignature,
            "--studies",
            results / "studies",
            *workers,
            "--out",
            results / "lignature",
        ],
    )
    yield (
        "rank_check",
        [
            "-m",
            "comparators.verify_lignature",
            "--folder",
            results / "lignature",
            "--experiment",
            results,
        ],
    )
    yield (
        "sensitivity",
        [
            "-m",
            "analysis.current.sensitivity",
            *archive,
            "--results",
            results,
            "--out",
            results / "sensitivity",
            *workers,
        ],
    )
    yield (
        "figures",
        [
            "-m",
            "analysis.current.assemble",
            "--run",
            target,
            "--out",
            target / "report",
        ],
    )


def main():
    args = parameters()
    env = environment()
    if not __debug__:
        raise RuntimeError("Please keep Python assertions enabled")
    steps = {
        k: list(map(str, [sys.executable, "-B", "-u", *cmd]))
        for k, cmd in commands(args)
    }
    if args.plan:
        print(json.dumps(steps, indent=2))
        return
    if args.out and args.out.exists():
        raise FileExistsError(f"Choose an unused output directory: {args.out}")
    inputs(args, env)
    if args.check_inputs or args.fetch_inputs:
        return
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "commands.json").write_text(
        json.dumps(steps, indent=2) + "\n", encoding="utf8"
    )
    for name, command in steps.items():
        print("Running", name, flush=True)
        subprocess.run(command, cwd=ROOT, env=env, check=True)
        (args.out / (name + ".ok")).write_text("completed\n", encoding="utf8")
    print("Verified figures and numerical tables:", args.out / "report")


if __name__ == "__main__":
    main()
