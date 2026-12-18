"""Check the keyed multi-signature score axes and three Pearson aggregations."""

import argparse
import json
from pathlib import Path

import numpy as np

from analysis.paper import reproduce as paper


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--experiment", type=Path, required=True)
    args = p.parse_args()
    root = args.folder
    meta = paper.read(root / "units.tsv")
    lig = paper.read(root / "ligands.tsv").ligand.tolist()
    genes = paper.read(root / "genes.tsv").gene
    expected = paper.read(paper.ANALYSIS / "locks/genes.tsv").query("role=='inference'")
    np.testing.assert_array_equal(genes, expected.gene)
    scores = paper.read(root / "scores.tsv")
    x = np.fromfile(root / "only_i.bin", dtype="<f8").reshape((len(meta), len(genes)))
    centered = x - x.mean(1, keepdims=True)
    normalized = centered / np.linalg.norm(centered, axis=1, keepdims=True)
    corr = normalized @ normalized.T
    maximum = {}
    for method, op in [("mean", np.mean), ("max", np.max), ("median", np.median)]:
        key = "Pearson_" + method
        base = (
            scores[scores.method == key]
            .set_index("unit_id", verify_integrity=True)
            .loc[meta.unit, lig]
        )
        target = np.zeros(base.shape)
        for i, study in enumerate(meta.study):
            for j, label in enumerate(lig):
                eligible = (meta.study.values != study) & (meta.ligand.values == label)
                target[i, j] = op(corr[i, eligible])
        paper.close(target, base.values)
        maximum[key] = float(np.max(np.abs(target - base.values)))
    check = (
        paper.read(root / "metrics.tsv").query("method=='Contrast'").set_index("unit")
    )
    original = (
        paper.read(args.experiment / "studies/LOSO_queries.tsv")
        .query("method=='Contrast'")
        .set_index("unit")
    )
    cols = ["top1", "top3", "mrr"]
    paper.close(check[cols].values, original.loc[check.index, cols].values)
    result = {
        "direct_R_rows": len(scores),
        "aggregation_errors": maximum,
        "current_PRIES_scores_match": True,
        "shape_per_method": [len(meta), len(lig)],
    }
    (root / "verification.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf8"
    )
    print(result)


if __name__ == "__main__":
    main()
