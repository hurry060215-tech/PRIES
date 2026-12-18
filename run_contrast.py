"""Single local entry point for the PRIES contrast research checks. Uses fresh outputs."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True, help="An unused output directory")
    p.add_argument(
        "--archive",
        type=Path,
        default=ROOT / "inputs",
        help="Prepared CytoSig archive root",
    )
    p.add_argument(
        "--prior", type=Path, help="TSV.GZ from the original export_prior.R script"
    )
    p.add_argument(
        "--asmc",
        type=Path,
        default=ROOT / "inputs/geo_cohort/GSE146374_RawExpData_67Indivs.csv.gz",
    )
    p.add_argument(
        "--inputs",
        type=Path,
        default=ROOT / "inputs/external",
        help="Additional published inputs",
    )
    p.add_argument(
        "--vendor",
        type=Path,
        default=ROOT / "inputs/vendor",
        help="LignatureData cache",
    )
    p.add_argument("--workers", type=int, default=3)
    p.add_argument(
        "--timing-rounds",
        type=int,
        default=1,
        help="Number of additional fresh all-study timing checks",
    )
    args = p.parse_args()
    if args.workers < 1 or args.timing_rounds < 1:
        p.error("Workers and timing rounds must be positive")
    out = args.out.resolve()
    args.archive = args.archive.resolve()
    args.prior = (
        args.prior
        or args.archive / "picn_nature_redesign_20261209/data/nichenet_v2_lt.tsv.gz"
    ).resolve()
    args.asmc = args.asmc.resolve()
    args.inputs = args.inputs.resolve()
    args.vendor = args.vendor.resolve()
    out.mkdir(exist_ok=False, parents=True)
    logs = out / "logs"
    logs.mkdir()
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT / "src"), str(ROOT)])
    env["PYTHONUTF8"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for key in [
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ]:
        env[key] = "1"
    if os.name == "nt":
        env["LC_ALL"] = env["LANG"] = "C"
    started = time.perf_counter()
    elapsed = {}

    def command(name, *params):
        now = time.perf_counter()
        argv = [sys.executable, "-B", "-u", *map(str, params)]
        print(f"[{now - started:.1f}s] {name}", flush=True)
        log_path = logs / (name + ".txt")
        with log_path.open("x", encoding="utf8") as log:
            proc = subprocess.Popen(
                argv,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                cwd=ROOT,
                env=env,
                text=True,
                encoding="utf8",
                errors="replace",
            )
            for line in proc.stdout:
                log.write(line)
                log.flush()
                if (
                    name == "tests"
                    or "folds" in line
                    or line.startswith(("external ", "ImmDic ", "completed "))
                ):
                    print(line.strip()[:300], flush=True)
            code = proc.wait()
        if code:
            print(log_path.read_text(encoding="utf8")[-2000:], file=sys.stderr)
            raise RuntimeError(f"{name} failed. Inspect {log_path}")
        elapsed[name] = round(time.perf_counter() - now, 3)

    common = ("--archive", args.archive)
    donor = ("--asmc", args.asmc, "--prior", args.prior)
    external = ("--inputs", args.inputs)
    workers = ("--workers", args.workers)
    command(
        "tests",
        "-m",
        "pytest",
        "-q",
        "-p",
        "no:cacheprovider",
        "--basetemp",
        out / "test_tmp",
    )
    command(
        "sources",
        "-m",
        "analysis.contrast.sources",
        "--folder",
        args.inputs,
        "--vendor",
        args.vendor,
        "--asmc",
        args.asmc,
    )
    command(
        "original", "analysis/paper/reproduce.py", *common, "--out", out / "original"
    )
    for name, opts in [
        ("studies", (*common, *workers)),
        ("donors", donor),
        ("external", (*common, *external, *workers)),
        ("robust", (*common, *external, *donor, *workers)),
        ("skin", (*common, *external)),
        ("competitors", common),
        ("diagnostics", (*common, *donor)),
        ("simulation", ()),
        ("export", (*common, *external, "--checks", out)),
    ]:
        command(name, "-m", "analysis.contrast." + name, *opts, "--out", out / name)
    for r in range(args.timing_rounds):
        name = f"offset_{r + 1}"
        command(
            name,
            "-m",
            "analysis.contrast.validate_spectrum",
            *common,
            "--out",
            out / "speed" / name,
            "--calibration",
            "offset",
        )
    source_files = [
        *sorted((ROOT / "src/pries").glob("*.py")),
        *sorted((ROOT / "analysis/contrast").glob("*.py")),
        *sorted((ROOT / "analysis/contrast").glob("*.R")),
        *sorted((ROOT / "analysis/contrast").glob("*decision.md")),
        *sorted((ROOT / "analysis/light").glob("*.py")),
        *sorted((ROOT / "tests").glob("test_*.py")),
        ROOT / "run_contrast.py",
        ROOT / "predict.py",
        ROOT / "analysis/contrast/sources.tsv",
        ROOT / "analysis/paper/reproduce.py",
        ROOT / "src/picn/response_fit.py",
    ]
    result = {
        "base_commit": "f7ee7c4217c22db6e4b1ef94a56ffd82271ad908",
        "python": platform.python_version(),
        "timings_s": elapsed,
        "workers": args.workers,
        "source_sha256": {x.relative_to(ROOT).as_posix(): sha(x) for x in source_files},
        "artifacts_sha256": {
            x.relative_to(out).as_posix(): sha(x)
            for x in sorted(out.rglob("*"))
            if x.is_file()
            and x.suffix in {".tsv", ".npz", ".json"}
            and "test_tmp" not in x.parts
        },
    }
    (out / "checks.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf8"
    )
    print(
        f"Passed {len(elapsed)} stages in {time.perf_counter() - started:.1f}s. Files in {out}"
    )


if __name__ == "__main__":
    main()
