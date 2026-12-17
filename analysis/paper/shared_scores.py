"""Optional Table S7 scorer replay on the inference genes of the public archive."""

import argparse
import subprocess

from reproduce import (
    CK,
    HERE,
    Path,
    close,
    np,
    pd,
    read,
    read_archive,
    save,
    verify_inputs,
)


def shared_matrix(inputs, output):
    lig, meta, mat, ev = read_archive(inputs, output)
    query = mat.loc[~ev]
    assert query.shape == (4039, 736)
    masks = [meta.ligand.eq(k).values for k in lig]
    y = query.values
    sums = np.column_stack([y[:, mask].sum(axis=1) for mask in masks])
    counts = np.array([mask.sum() for mask in masks])
    frame = meta.rename_axis("unit_id").reset_index()
    save(frame, output / "query_axis.tsv")
    save(pd.DataFrame({"ligand": lig, "n": counts}), output / "ligand_axis.tsv")
    save(pd.DataFrame({"symbol": query.index}), output / "inference_axis.tsv")
    y.T.astype("<f8").tofile(output / "query.bin")
    sums.T.astype("<f8").tofile(output / "sums.bin")
    return lig, meta, query, masks, sums, counts


def check_frame(frame, key, frozen):
    if frame.index.has_duplicates or frame.columns.has_duplicates:
        raise ValueError("Duplicated query or candidate")
    np.testing.assert_array_equal(frame.index.to_numpy(), frozen["units"])
    np.testing.assert_array_equal(frame.columns.to_numpy(), frozen["ligands"])
    close(frame.values, frozen[key])


def run(args):
    verify_inputs()
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=False)
    lig, meta, query, masks, sums, counts = shared_matrix(args.archive, output)
    with np.load(CK / "loso_scores.npz", allow_pickle=False) as frozen:
        if args.cytosig:
            import CytoSig

            rows = []
            for uid in meta.index:
                keep = meta.study.eq(meta.at[uid, "study"]).values
                x, n = sums.copy(), counts.copy()
                for j, mask in enumerate(masks):
                    remove = keep & mask
                    x[:, j] -= query.values[:, remove].sum(axis=1)
                    n[j] -= remove.sum()
                if min(n) <= 0:
                    raise ValueError("Missing training reference")
                design = pd.DataFrame(x / n, index=query.index, columns=lig)
                _, _, z, _ = CytoSig.ridge_significance_test(
                    design,
                    query[[uid]],
                    alpha=1e4,
                    alternative="two-sided",
                    nrand=1000,
                    cnt_thres=10,
                    flag_normalize=True,
                    verbose=False,
                )
                rows.append(z[uid].rename(uid))
            frame = pd.DataFrame(rows).rename_axis("unit_id")
            save(frame.reset_index(), output / "CytoSig_z.tsv")
            check_frame(frame, "CytoSig-z", frozen)
        if args.lignature_source:
            subprocess.run(
                [
                    args.rscript,
                    "--vanilla",
                    str(HERE / "R" / "shared_lignature.R"),
                    str(args.lignature_source.resolve()),
                ],
                cwd=output,
                check=True,
            )
            frame = read(output / "shared_Lignature_scores.tsv")
            for method in ["Ridge", "Pearson", "LASSO"]:
                scores = (
                    frame[frame.method.eq(method)]
                    .drop(columns="method")
                    .set_index("unit_id")
                )
                check_frame(scores, "Lignature-" + method, frozen)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", type=Path, required=True, help="Root of the prepared archive"
    )
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument(
        "--cytosig", action="store_true", help="Run installed upstream CytoSig scorer"
    )
    parser.add_argument(
        "--lignature-source",
        type=Path,
        help="Pinned checkout of Lignature containing R/",
    )
    run(parser.parse_args())
