# Reproducing the manuscript analyses

> This file documents the earlier mean-reference workflow. The [current response-profile analysis](./current/README.md) uses individual perturbation profiles and a separate component-omission readout. See the [previous snapshot](https://github.com/hurry060215-tech/PRIES/tree/f7ee7c4217c22db6e4b1ef94a56ffd82271ad908) for the original release.

**Current PRIES edition** · [Redraw the four main figures and supplementary panels](paper/README.md). The historical labels in the workflows below identify the frozen production version. The current Table 1 defines tasks. Numerical comparisons are in the figures and supplementary tables.

Start in the repository root. The response-learning interface and synthetic example run without any research files. Manuscript benchmarks use separately obtained public or processed inputs. The scripts read from `inputs/` and write to `results/` by default; set `PICN_DATA_ROOT` and `PICN_RESULTS` to choose other locations. Use a fresh output directory for each reproduction.

## Historical study-excluded benchmark

For current scores, including fractional ties, follow the [numerical and rendering protocol](paper/README.md). The commands below retain the previous scoring and layout.

To repeat the archived production run after input preparation, run `python analysis/submission_replay.py` with a new `PICN_RESULTS` directory. It builds and checks the ordered keys, reruns the benchmark and fixed-mask audit, and renders Figure 2, supplementary Figure S1 and Table 1. The separate scripts below can be used for individual stages. A preliminary cohort-only check must use a different output directory. [Verification and input roles](REPRODUCIBILITY.md).

1. Install the Python analysis dependencies with `python -m pip install ".[analysis]"`; install R for converting the official NicheNet prior.
2. Run `python analysis/prepare_loso_inputs.py`. It fetches CytoSig's original study annotations and differential-expression archive and the NicheNet v2 human ligand–target matrix from Mendeley Data and Zenodo. [Public input URLs and SHA256](public_inputs.tsv). Reserve several GB of RAM and disk space. Existing archives are hash checked.
3. Run `python analysis/run_loso_multiligand_benchmark.py`, then `python analysis/run_loso_cluster_and_observed_audit.py`. To compare timing, explicitly record the BLAS implementation and thread count. For a single-thread reproduction, set OMP_NUM_THREADS, MKL_NUM_THREADS and OPENBLAS_NUM_THREADS to 1.
4. Run `Rscript --vanilla analysis/figures/draw_figure2.R` using the packages imported by the R script and its shared style (including scop, thisplot, ggplot2, jpeg, ragg and svglite). Numeric evaluation is independent of the figure stack.

The primary analysis excludes every profile from the query study when building the reference. It distinguishes ligand–study observations from distinct study identifiers. Inspect `results/benchmarks/loso_taskA_units.tsv`, `loso_solvers_summary.tsv`, and `loso_cluster_and_observed_audit.tsv`. The fixed-gene sensitivity check retains the registered 4,038 evaluation genes, wrong-ligand assignment and shuffle. Optional broad-universe output, if present, is separately labelled.

## Cohort figure replay

[Figures 1, 3 and 4: downloads, versions, per-panel scope and commands](cohort_figures/README.md). The dedicated production workflow is independent of the main LOSO run and includes the required processed inputs. The older broad workflows below are provided for provenance.

## Historical cohort and figure scripts

- `run_multicohort_benchmark.py` and `compute_rich_metrics.py` reproduce the multi-cohort analyses from the study-specific prepared assets. The multicohort script also requires the original CytoSig Python backend. The reference study resources include GSE146374, GSE123603, GSE46903, GSE96695 and GSE96694.
- `helpers/` contains the exact measurement functions and candidate-dictionary construction used by the submission with portable paths. The measurement code verifies the existing GSE146374 gene lock before using the historical calibration.
- `figures/draw_figure1.R` through `draw_figure4.R`, and `draw_supp_figures.R`, implement the submitted figures. The current Figure 1 schematic is drawn in R; the earlier draft used separate artwork. The cohort figures require the original panel-level data under `picn_scop_manuscript_redesign_20261209/{reference,evidence,tables}` and study-specific benchmark outputs. The cohort scripts read the prepared GSE146374 input, annotation split, gene lock and frozen dictionary from `picn_targeted_validation/`, candidate priors from `picn_nature_redesign_20261209/data/`, external query designs from `picn_v20_validation/results/` and registered native resources from `picn_scop_manuscript_redesign_20261209/reference/` under the selected data root. These assets and third-party code are not bundled. The figure-specific replay now supplies the needed checkpoints; some upstream native resources and study-specific processed inputs remain the start of the numerical replay.
- Optional tissue analysis is implemented in `src/picn_core/`. Python loads a qualified dictionary without R; response learning uses the matching DESeq2 or limma R backend. Tissue coefficients and channel closure predictions are conditional on the fixed design. The backend and the manuscript's single-query solver have separate version identities.

Study sources: [CytoSig](https://doi.org/10.1038/s41592-021-01274-5), [NicheNet v2](https://zenodo.org/records/7074291), [Lignature](https://github.com/yingxinac/Lignature), [GSE146374](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146374).
