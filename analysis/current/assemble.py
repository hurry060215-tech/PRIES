"""Build the current figures and numerical tables from a completed run.

Outputs are written under a new directory. A previous run remains immutable.
The caller can repeat this step without re-estimating the response model.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble(run, out, sensitivity, rscript):
    if not __debug__:
        raise RuntimeError(
            "Run Python without -O so the numerical assertions are active"
        )
    run, out = Path(run).resolve(), Path(out).resolve()
    results = run / "results"
    checks = [
        "studies/LOSO_queries.tsv",
        "lignature/verification.json",
        "robust/omissions.tsv",
        "representation/internal.tsv",
        "export/models/PRIES_359.npz",
        "specificity/label_controls.tsv",
    ]
    for name in checks:
        if not (results / name).is_file():
            raise FileNotFoundError(results / name)
    sweep = Path(
        sensitivity or results / "sensitivity/S15_hyperparam_sensitivity.tsv"
    ).resolve()
    if not sweep.is_file():
        raise FileNotFoundError(sweep)
    out.mkdir(exist_ok=False, parents=True)
    for sub in ("checks", "logs", "figures"):
        (out / sub).mkdir()
    shutil.copytree(HERE / "plots", out / "scripts")
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT / "src"), str(ROOT)])
    for key in (
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OMP_NUM_THREADS",
    ):
        env[key] = "1"
    env["LC_ALL"] = env["LANG"] = "C"
    env["PYTHONUTF8"] = "1"

    def command(label, *cmd):
        log = out / "logs" / (label + ".log")
        print(label, flush=True)
        with log.open("x", encoding="utf8") as f:
            result = subprocess.run(
                list(map(str, cmd)),
                cwd=out,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
            )
        if result.returncode:
            raise RuntimeError(log.read_text(encoding="utf8", errors="replace")[-1800:])

    def step(name, *args):
        command(name, sys.executable, "-B", HERE / (name + ".py"), *args)

    step("summarize", run, out)
    step("panels", "--source", run, "--out", out)
    data = out / "source_data"
    shutil.copyfile(sweep, data / "S15_hyperparam_sensitivity.tsv")
    step("pairing", out)
    step("tables", run, out / "tables")
    # The expected aggregate values are verification targets only. Do not read
    # them until all methods, errors and ranks have been calculated.
    matched = {}
    keys = {
        "F2_summary": ["method"],
        "F4_panels": ["panel"],
        "T1_paired_readouts": ["evaluation", "endpoint"],
        "F2g_recovery": ["method"],
        "S15_hyperparam_sensitivity": ["alpha_mean", "alpha_dev"],
    }
    for name, key in keys.items():

        def read(folder):
            t = pd.read_table(folder / (name + ".tsv"), float_precision="round_trip")
            return t.set_index(key, verify_integrity=True).sort_index()

        v, ref = read(data), read(HERE / "expected")
        pd.testing.assert_frame_equal(v, ref, atol=1e-10, rtol=0, check_exact=False)
        matched[name] = len(v)
    command("render", rscript, "--vanilla", "scripts/render.R", "1", "2", "3", "4")
    for name in ("check_caps", "check_labels"):
        command(name, sys.executable, "-B", out / "scripts" / (name + ".py"))
    files = {
        f.relative_to(out).as_posix(): digest(f)
        for group in ("source_data", "tables", "figures")
        for f in sorted((out / group).glob("*"))
        if f.is_file()
    }
    if len(list((out / "figures").glob("*.svg"))) != 7:
        raise ValueError("Required plates missing")
    receipt = {"matched_rows": matched, "atol": 1e-10, "rtol": 0, "sha256": files}
    (out / "checks/output.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf8"
    )
    print("Matched aggregate rows:", matched, flush=True)
    print("Output:", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run", type=Path, required=True, help="Parent of the results/ directory"
    )
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument(
        "--sensitivity",
        type=Path,
        help="Optional path to the nine-row sweep from the same run",
    )
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    assemble(args.run, args.out, args.sensitivity, args.rscript)
