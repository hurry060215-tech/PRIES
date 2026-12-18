"""Offline tests for versioned input and held-out evaluation guards."""

import hashlib
import zipfile

import pytest

from analysis.current.archive_inputs import FILES, import_bundle, prepare


def test_unverified_existing_input_stops_before_download(tmp_path):
    name = "diff.merge.info"
    f = tmp_path / FILES[name][0] / name
    f.parent.mkdir(parents=True)
    f.write_bytes(b"wrong version")
    with pytest.raises(ValueError, match="differs"):
        prepare(tmp_path, download=False)
    assert f.read_bytes() == b"wrong version"


def test_zip_reader_matches_only_pinned_members(tmp_path):
    name = "diff.merge.info"
    folder, size = FILES[name]
    sample = b"a" * size
    data = {name: {"sha256": hashlib.sha256(sample).hexdigest()}}
    bundle = tmp_path / "source.zip"
    with zipfile.ZipFile(bundle, "x", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr(name, sample)
        z.writestr("unrelated.txt", b"ignore this entry")
    dest = tmp_path / "inputs"
    import_bundle(bundle, dest, [name], data)
    assert (dest / folder / name).read_bytes() == sample
    assert sorted(i.name for i in dest.rglob("*") if i.is_file()) == [name]


def test_corrupt_member_is_not_installed(tmp_path):
    name = "diff.merge.info"
    folder, size = FILES[name]
    bundle = tmp_path / "source.zip"
    with zipfile.ZipFile(bundle, "x", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr(name, b"x" * size)
    dest = tmp_path / "inputs"
    with pytest.raises(ValueError, match="differs"):
        import_bundle(bundle, dest, [name], {name: {"sha256": "0" * 64}})
    assert not (dest / folder / name).exists()
