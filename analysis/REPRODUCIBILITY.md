# Archived numerical replay of the original Figure 2 and Table 1

> This file documents the earlier mean-reference workflow. The [current response-profile analysis](./current/README.md) uses individual perturbation profiles and a separate component-omission readout. See the [previous snapshot](https://github.com/hurry060215-tech/PRIES/tree/f7ee7c4217c22db6e4b1ef94a56ffd82271ad908) for the original release.

**Current PRIES edition** · [Redraw the four main figures and supplementary panels](paper/README.md). The historical labels in the workflows below identify the frozen production version. The current Table 1 defines tasks. Numerical comparisons are in the figures and supplementary tables.

On 2026-12-10 the original submission cohort was reconstructed from the three hash-verified public inputs. The same execution generated the main LOSO estimates, the cluster and observed-only audits, the Figure 2 panels, the sensitivity Figure S1 and the seven-row Table 1. The three LOSO rows use new estimates. Four other rows are reassembled from frozen ASMC, ST2 and geometry data; their source hashes are in [table1_context.json](locks/table1_context.json).

## Run

Use a new Python environment. The clean replay used Python 3.10.20, NumPy 1.26.4, pandas 2.3.3, SciPy 1.11.4, scikit-learn 1.7.2 and threadpoolctl 3.6.0. Rendering requires Rscript and the R packages imported by [the submission style](figures/style_submission.R). Native wall times depend on hardware, BLAS and thread counts. The verification used one BLAS thread (OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS all set to 1).

```sh
python -m pip install ".[analysis,tests]"
python -m pytest -q
python analysis/prepare_loso_inputs.py
python analysis/submission_replay.py
```

The last command expects a fresh output directory. Set PICN_DATA_ROOT and PICN_RESULTS to change the input and output locations. Default output paths include `results/figures/Figure2.pdf`, `results/Table1.tsv`, `results/benchmarks/`, `results/axes/`, and `results/run_manifest.json`. Only inputs and previously frozen non-LOSO summary rows are needed; no frozen LOSO error table is supplied to the fitter.

## Why 722 previously appeared

The compressed matrix header contains 2,056 contrast names, including non-ASCII dose and cell descriptions. Reading it with the Windows CP936 default changed 23 strings. Eleven of the 1,527 contrasts eligible before QC consequently failed a key lookup. Their silent exclusion changed the QC universe; BMP2 also lost the required study support. The original inputs and the existing scientific filters were retained. The loader now explicitly decodes UTF-8 and raises on missing or duplicate IDs. Using the original script with UTF-8 enabled also recovered the original dimensions.

## Verified axes and figures

- [Source contrasts](locks/source_contrasts.tsv): pre-QC contrast keys, original archive-column offsets, unit membership and retention. Of 1,527 pre-QC contrasts, 1,380 contribute to final units.
- [Unit order](locks/units.tsv): 736 ligand–study units across 599 study identifiers, checked against the archived row order.
- [Ligand order](locks/ligands.tsv) and [gene roles](locks/genes.tsv): 23 candidates and 8,077 genes, with 4,039 inference and 4,038 evaluation genes. The gene list was reconstructed from the verified inputs and production rules. Its identity is supported by replay of the per-unit fixed-gene metrics; the original run did not separately archive a gene manifest.
- [Comparison with archived tables](verification/frozen_comparison.tsv): 12 files, 152 columns, identical labels/order and missingness; maximum absolute numerical difference 6.22e-15. The comparison used 1e-9 absolute and relative tolerance. It covered fixed, shuffled and wrong references, conditional solvers and ranks, context, paired estimates and the fixed-mask sensitivity. Wall-clock measurements were regenerated and excluded from the numerical identity claim.
- Checksums of the verification run and expected scientific inputs: [run manifest](verification/run_manifest.json). PDF metadata, timings and environment fields can differ on another machine. The broader historical sensitivity and unrelated cohort-specific experiments were not repeated in this targeted reconstruction.

## Cohort figures

A separately versioned [cohort workflow](cohort_figures/README.md) supplies the data, generation steps and exact dependencies for Figures 1, 3 and 4. It does not change the Fig. 2/Table 1 benchmark.
