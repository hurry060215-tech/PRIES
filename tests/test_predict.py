"""File interface for the standalone local PRIES bundle."""

import numpy as np
import pandas as pd
import pytest

from predict import predict_file, read_query
from pries import prepare_contrast_model


def test_cli_matches_memory_and_protects_output(tmp_path):
    rng = np.random.default_rng(2)
    genes = pd.Index([f"g{i}" for i in range(12)])
    t = pd.DataFrame(rng.normal(size=(12, 6)), index=genes)
    l = pd.Series(list("abcabc"))
    query = pd.DataFrame(rng.normal(size=(7, 2)), index=genes[:7], columns=["a", "b"])
    model = prepare_contrast_model(t, l, query.index, genes[7:])
    path = tmp_path / "test.npz"
    model.save(path)
    source = tmp_path / "example.tsv"
    query.to_csv(source, sep="\t", index_label="gene")
    output = tmp_path / "new"
    report = predict_file(path, source, output, ["a", "c"])
    assert report["omissions"][0]["candidate"] == "a"
    d = pd.read_csv(output / "omit_01_change.tsv", sep="\t", index_col=0)
    np.testing.assert_allclose(d, model.predict(query).omission("a"), atol=1e-12)
    with pytest.raises(FileExistsError):
        predict_file(path, source, output)
    with pytest.raises(ValueError):
        predict_file(path, source, tmp_path / "bad", ["not-a-signal"])
    query.iloc[:-1].to_csv(source, sep="\t", index_label="gene")
    with pytest.raises(ValueError):
        predict_file(path, source, tmp_path / "bad")
    small = predict_file(path, source, tmp_path / "small", refit_subset=True)
    assert small["inference_genes"] == 6


def test_duplicate_query_names_are_not_silently_renamed(tmp_path):
    f = tmp_path / "query.tsv"
    f.write_text("gene\ttest\ttest\ng1\t1\t2\n", encoding="utf8")
    with pytest.raises(ValueError, match="unique"):
        read_query(f)
