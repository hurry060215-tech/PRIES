"""Redraw the PRIES figures offline from release tables and the tissue model."""
from pathlib import Path
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = ("main1", "main2", "main3", "main4", "S1_S3", "S4_S5", "graphical_abstract")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def draw(out, rscript):
    """Use a fresh folder to keep the git checkout and earlier runs unmodified."""
    if not shutil.which(rscript):
        raise SystemExit("Rscript not found. Supply --rscript with its executable path.")
    out = out.resolve()
    if out.exists():
        raise SystemExit(f"Choose a new output folder. Already exists: {out}")
    with (HERE / "data.tsv").open(encoding="utf8") as f:
        inputs = list(csv.DictReader(f, delimiter="\t"))
    for row in inputs:
        src = ROOT / row["input"]
        if digest(src) != row["sha256"]:
            raise ValueError(f"File hash mismatch: {src.name}")
    out.mkdir(parents=True)
    code = out / "figure_source"
    shutil.copytree(HERE / "R", code)
    tables = code / "source_data"
    tables.mkdir()
    for row in inputs:
        src = ROOT / row["input"]
        raw = gzip.decompress(src.read_bytes())
        if len(raw.splitlines()) - 1 != int(row["rows"]):
            raise ValueError(f"Row count mismatch: {src.name}")
        (tables / src.stem).write_bytes(raw)
    figures = out / "figures"
    figures.mkdir()
    (out / "software").mkdir()
    # Use the archived single-thread geometry configuration in this child only.
    threads = dict(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    subprocess.run([sys.executable, str(ROOT / "analysis/equivalent_fit.py"),
                    "--out", str(out / "software/geometry")], check=True, env={**os.environ, **threads})
    for script in SCRIPTS:
        subprocess.run([rscript, "--vanilla", script + ".R"], cwd=code, check=True)
    names = (["Figure" + str(i) for i in range(1,5)] +
             ["FigureS" + str(i) for i in range(1,6)] + ["Graphical_abstract"])
    files = [figures / (name+"."+ext) for name in names for ext in ("pdf","svg","png")]
    record = {"python": sys.version, "r": subprocess.check_output([rscript, "--version"],
              stderr=subprocess.STDOUT, text=True).strip(), "input_tables": inputs, "geometry_threads": threads,
              "scripts": {p.name: digest(p) for p in sorted(code.glob("*.R"))},
              "exports": {p.name: digest(p) for p in files}}
    (out / "render.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
    print(f"{len(files)} PRIES figure files in {figures}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    draw(args.out, args.rscript)
