"""Verify the external source cache. Use --fetch explicitly to obtain missing public inputs."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

import requests

from analysis.contrast.data_aifi import reduce_archive

HERE = Path(__file__).resolve().parent
COHORT = HERE.parent / "cohort_figures"


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as inp:
        for chunk in iter(lambda: inp.read(2**20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check(path, expected):
    if not path.is_file():
        raise FileNotFoundError(f"Missing cache file {path}")
    if sha(path) != expected:
        raise ValueError(f"File differs from the pinned source: {path}")


def save_checked(source, dest, expected):
    if dest.exists():
        check(dest, expected)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        part = Path(tmp) / "input"
        with part.open("xb") as stream:
            shutil.copyfileobj(source, stream, length=2**20)
        check(part, expected)
        if dest.exists():
            raise FileExistsError(dest)
        part.rename(dest)


def fetch_simple(url, dest, expected, allow):
    if not dest.exists() and allow:
        print("Obtaining", dest.name, flush=True)
        with requests.get(url, stream=True, timeout=(20, 150)) as r:
            r.raise_for_status()
            r.raw.decode_content = True
            save_checked(r.raw, dest, expected)
    check(dest, expected)


def fetch_platform(row, path, allow):
    if path.exists() or not allow:
        return check(path, row["sha256"])
    # Only the annotation at the beginning of the platform family is needed.
    with TemporaryDirectory(dir=path.parent) as tmp:
        part = Path(tmp) / "platform"
        with requests.get(row["url"], stream=True, timeout=(20, 150)) as r:
            r.raise_for_status()
            with gzip.GzipFile(fileobj=r.raw) as z, part.open("xb") as target:
                for line in z:
                    if line.startswith(b"!platform_table_begin"):
                        break
                for line in z:
                    if line.startswith(b"!platform_table_end"):
                        break
                    target.write(line)
                    if target.tell() > int(row["bytes"]):
                        raise ValueError("Unexpected platform table size")
        with part.open("rb") as inp:
            save_checked(inp, path, row["sha256"])


def fetch_rna(table, folder, allow):
    # Only stream the specified RNA counts, never extract arbitrary archive paths.
    missing = {
        Path(row["relative_file"]).name.split(".")[0]: row
        for row in table
        if not (folder / row["relative_file"]).exists()
    }
    if missing and allow:
        with requests.get(table[0]["url"], stream=True, timeout=(20, 150)) as r:
            r.raise_for_status()
            with tarfile.open(fileobj=r.raw, mode="r|", bufsize=131072) as tar:
                for entry in tar:
                    key = Path(entry.name).name.split("_")[0]
                    if key not in missing or not entry.name.endswith(".count.txt.gz"):
                        continue
                    item = missing.pop(key)
                    if not entry.isfile() or entry.size != int(item["bytes"]):
                        raise ValueError("Unexpected RNA member size or type")
                    with tar.extractfile(entry) as inp:
                        save_checked(
                            inp, folder / item["relative_file"], item["sha256"]
                        )
                    if not missing:
                        break
    for item in table:
        check(folder / item["relative_file"], item["sha256"])


def prepare_derived(folder, vendor, allow):
    if not (folder / "aifi.npz").exists() and allow:
        with TemporaryDirectory(dir=folder) as tmp:
            reduce_archive(Path(tmp))
            info = json.loads(
                (Path(tmp) / "aifi_source.json").read_text(encoding="utf8")
            )
            if (
                info["sha256"]
                != "551647522083735def165aadde5911296243a689e1feacc32a670a84d43dd832"
            ):
                raise ValueError("Revised AIFI source")
            for p in Path(tmp).iterdir():
                if (folder / p.name).exists():
                    raise FileExistsError(folder / p.name)
                p.rename(folder / p.name)
    check(
        folder / "aifi_units.tsv",
        "b0b17a0334108b68eeff4fb8d58847416fd28b999781e49d55ecd68613465873",
    )
    info = json.loads((folder / "aifi_source.json").read_text(encoding="utf8"))
    if (
        info["sha256"]
        != "551647522083735def165aadde5911296243a689e1feacc32a670a84d43dd832"
    ):
        raise ValueError("Wrong Parse source")
    check(folder / "aifi.npz", info["npz_sha256"])
    tasks = {
        "macrophage": ("aggregate_macrophages.R", [folder]),
        "immune": ("extract_immune.R", [vendor, HERE.parent / "locks/ligands.tsv"]),
    }
    for target, (script, args) in tasks.items():
        where = folder / target
        if where.exists():
            continue
        with TemporaryDirectory(dir=folder) as tmp:
            temp = Path(tmp) / target
            subprocess.run(
                [
                    "Rscript",
                    "--vanilla",
                    str(HERE / script),
                    *map(str, args),
                    str(temp),
                ],
                check=True,
            )
            temp.rename(where)
    for name in [
        "macrophage/macrophage.tsv.gz",
        "macrophage/support.tsv",
        "macrophage/checks.tsv",
        "immune/immune_lfc.tsv.gz",
        "immune/immune_units.tsv",
    ]:
        if not (folder / name).is_file():
            raise FileNotFoundError(
                f"Incomplete derived directory, do not overwrite: {name}"
            )


def run(folder, vendor, asmc, fetch):
    if fetch:
        folder.mkdir(exist_ok=True, parents=True)
    data = rows(HERE / "sources.tsv")
    for entry in data:
        k = entry["kind"]
        path = folder / entry["relative_file"]
        if k == "keys":
            check(HERE / "keys" / entry["relative_file"], entry["sha256"])
        elif k == "direct":
            fetch_simple(entry["url"], path, entry["sha256"], fetch)
        elif k == "platform_section":
            fetch_platform(entry, path, fetch)
    fetch_rna([x for x in data if x["kind"] == "rna_member"], folder, fetch)
    geo = next(x for x in rows(COHORT / "geo_inputs.tsv") if x["series"] == "GSE146374")
    fetch_simple(geo["url"], asmc, geo["sha256"], fetch)
    for entry in rows(COHORT / "upstream_sources.tsv"):
        if entry["component"].startswith("LignatureData."):
            path = vendor / Path(entry["local_path"]).name
            fetch_simple(entry["source"], path, entry["version_or_sha256"], fetch)
    prepare_derived(folder, vendor, fetch)
    print(
        "Source checks passed. AIFI, ASMC, GEO, LignatureData and reduced design keys."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=Path("inputs/external"))
    parser.add_argument("--vendor", type=Path, default=Path("inputs/vendor"))
    parser.add_argument(
        "--asmc",
        type=Path,
        default=Path("inputs/geo_cohort/GSE146374_RawExpData_67Indivs.csv.gz"),
    )
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Allow downloads of missing public research inputs",
    )
    opts = parser.parse_args()
    run(opts.folder.resolve(), opts.vendor.resolve(), opts.asmc.resolve(), opts.fetch)
