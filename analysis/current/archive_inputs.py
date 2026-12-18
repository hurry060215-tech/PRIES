"""Verify the original two files from version 1 of Mendeley Data 4fyw6y3mg4.

Requests to old single-file download links sometimes fail. Use the publisher's
versioned Download All archive. Only the two pinned regular members are read.
"""

from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, BadZipFile

import requests

from analysis.contrast.sources import check, rows, save_checked

ROOT = Path(__file__).resolve().parents[2]
BUNDLE = "https://data.mendeley.com/public-api/zip/4fyw6y3mg4/download/1"
LANDING = "https://data.mendeley.com/datasets/4fyw6y3mg4/1"
FILES = {
    "diff.merge.info": ("picn_four_figure_run_20261209/level1/original_inputs", 205758),
    "diff.merge.gz": ("picn_scop_manuscript_redesign_20261209/reference", 272963838),
}


def import_bundle(path, dest, missing, records):
    with ZipFile(path) as archive:
        for name in missing:
            members = [it for it in archive.infolist() if it.filename == name]
            subfolder, size = FILES[name]
            if len(members) != 1 or members[0].is_dir() or members[0].file_size != size:
                raise ValueError(
                    f"Version 1 required. Wrong or duplicate member: {name}"
                )
            with archive.open(members[0]) as stream:
                save_checked(stream, dest / subfolder / name, records[name]["sha256"])


def prepare(cache, download=False, bundle=None):
    cache = Path(cache)
    records = {t["filename"]: t for t in rows(ROOT / "analysis/public_inputs.tsv")}
    missing = []
    for name, (subfolder, _) in FILES.items():
        f = cache / subfolder / name
        if f.exists():
            check(f, records[name]["sha256"])
        else:
            missing.append(name)
    if not missing:
        return
    if bundle:
        import_bundle(bundle, cache, missing, records)
        return
    if not download:
        raise FileNotFoundError(
            f"Missing {missing} under {cache}. Use --fetch or --zip with version 1 from {LANDING}"
        )
    print(f"Downloading the two-file archive (~273 MB) from {BUNDLE}", flush=True)
    try:
        with TemporaryDirectory() as work:
            path = Path(work) / "cytosig_v1.zip"
            with requests.get(BUNDLE, stream=True, timeout=(25, 180)) as resp:
                resp.raise_for_status()
                with path.open("xb") as fp:
                    for chunk in resp.iter_content(1024 * 1024):
                        fp.write(chunk)
                        if fp.tell() > 310_000_000:
                            raise ValueError("Unexpected archive size")
            import_bundle(path, cache, missing, records)
    except (requests.RequestException, BadZipFile) as exc:
        raise RuntimeError(
            f"Obtain the version 1 zip at {LANDING} and pass it via --zip"
        ) from exc
