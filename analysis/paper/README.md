# PRIES | Reproduce the figures and analysis

> This file documents the earlier mean-reference workflow. The [current response-profile analysis](../current/README.md) uses individual perturbation profiles and a separate component-omission readout. See the [previous snapshot](https://github.com/hurry060215-tech/PRIES/tree/f7ee7c4217c22db6e4b1ef94a56ffd82271ad908) for the original release.

This directory is the entry point for the 2026-12-17 release. The code and tables here use explicit gene, candidate and study axes. All commands run from the repository root. Use a new output directory for every command.

[Panel-to-data index](panels.tsv) · [Numerical readouts](estimates.tsv) · [Input checksums](SHA256SUMS) · [Study and data sources](SOURCES.md)

| Figure | PDF | Main comparison |
|---|---|---|
| 1 | [Fixed-reference prediction](figures/Figure1.pdf) | Fixed contrasts and retrospective projection bound, 22 donors |
| 2 | [Study-excluded benchmark](figures/Figure2.pdf) | Expression error and top-ranked treatment, 736 queries in 599 study clusters |
| 3 | [Combined stimulation](figures/Figure3.pdf) | Combined response, two treatment labels and component omissions from one conditional fit per donor |
| 4 | [Receptor state and channel outputs](figures/Figure4.pdf) | Culture holdouts, nine-channel model and glial transfer |
| S1–S5 | [S1](figures/FigureS1.pdf) · [S2](figures/FigureS2.pdf) · [S3](figures/FigureS3.pdf) · [S4](figures/FigureS4.pdf) · [S5](figures/FigureS5.pdf) | Controls, simulations, per-ligand comparisons, reference choices and receptor-state diagnostics |

## 1. Offline numerical replay

Use a clean Python 3.10 environment. The reference versions are in [requirements.txt](../cohort_figures/requirements.txt). It is also possible to install the package with its analysis and tests extras. The checks compare arrays at absolute tolerance 1e-10 and use exact equality for score ties.

```sh
python -m pip install -r analysis/cohort_figures/requirements.txt
python -m pip install --no-deps .
python -m pip install pytest
python -m pytest -q
python analysis/paper/reproduce.py --out results/paper
```

The script verifies its inputs and writes machine-readable results and a summary in `checks.json`. One BLAS thread is used. A mismatched axis, altered release input, or result outside tolerance stops the run. Run the program without the Python optimization flag.

- **Fixed ASMC task.** Apply the two frozen reference columns to prespecified omissions on 4,470 genes. Recalculate donor errors, the two error axes, and the best scalar projection for each stimulus. That bound uses observed targets after prediction.
- **Conditional ASMC task.** Read anonymized treatment-minus-vehicle contrasts and the [frozen 30-column matrix](../cohort_figures/data/asmc30_design.npz). Fit 3,890 inference genes and evaluate the other 3,857 genes. The pool contains the two applied ASMC profiles and 28 scaled priors. Record single and combined ranks. Reuse the combined fit for response reconstruction and both omission directions. The effect of omitting A is measured by B minus A+B in parallel cultures. The two directions share a donor. The 22 held-out donors were examined during development.
- **LOSO ranks and study bootstrap.** Rescore the candidate vectors for all 11 ranking methods, including the four shared-reference activity scorers. Reassemble the response statistics from stored query errors and reproduce the paired comparisons and Top-K curves. Each tied target receives its share of the available positions. For MRR, average reciprocal ranks over the tied positions. Zero change has no ranking. A constant expression prediction has undefined correlation. Use 2,000 whole-study bootstrap draws, 1,999 of which retain all 23 ligands for macro averages, with seed 20261209.
- **Channel outputs.** Invoke [equivalent_fit.py](../equivalent_fit.py) on the released tissue design, compare both solutions over 37,116 matched coordinates and verify all three requested output maps over the complete null space. Last-digit rounding depends on BLAS. Sender inputs use a model reference value of zero on the logCPM scale. Interpret this as a fixed-model scenario.

## 2. Replay with the upstream response archive

The optional archive mode rebuilds the study-excluded response matrices from the two public CytoSig differential-expression files. The existing preparation script also obtains NicheNet v2 for the older upstream workflow and therefore uses Rscript. See [public_inputs.tsv](../public_inputs.tsv) for file hashes and URLs.

```sh
python analysis/prepare_loso_inputs.py
python analysis/paper/reproduce.py --archive inputs --out results/paper_archive
```

If the hash-verified files are already available, pass the root of that cache to `--archive`. The program checks all ordered axes, rebuilds the fixed predictions, refits independent projections, joint OLS and joint ridge, and checks the held-out error of every response solver. It uses frozen coefficients for the other solvers. The error decomposition uses the measured evaluation responses only as a diagnostic. The 95% global completeness screen precedes study exclusion. Every study exclusion applies across all ligand columns.

The optional shared-reference backend commands are in [SOURCES.md](SOURCES.md#shared-reference-scores). They directly compare upstream CytoSig and Lignature outputs with the numeric checkpoints. Original-library results and shared-input comparisons have different candidate sets.

## 3. Regenerate all nine plates

The R renderer reads the 49 prepared source tables in [data](data/). It requires no input download. Use R 4.5.2 with Cairo, Arial, ggplot2 4.0.2, patchwork 1.3.2, scales 1.4.0, svglite and ragg. The renderer preserves text in the SVG files.

```sh
Rscript --vanilla analysis/paper/R/render.R results/plates
```

Output is one vector PDF, one SVG and one 600 dpi PNG per figure. For local font substitution, check axis labels and symbol positions at the intended print size. R graphics timestamps can change PDF checksums.

## 4. Earlier stages and scope

[Original GEO replay](../cohort_figures/README.md) reconstructs the fixed ASMC references and ST2 training folds from the deposited arrays. It uses earlier figure numbers. Its archived scoring and layout are preserved for historical comparison. For current candidate-level scoring, use the scripts above. [The earlier benchmark protocol](../PRIES.md) explains the external data layout and the original solver configurations.

The distributed checkpoints support a numerical replay and an independent redraw. Raw reads, proprietary input archives, donor re-identification keys and the article files are outside this release. Reconstructing processed inputs from sequencing reads is outside the scope of these scripts. Native-library outputs, runtime measurements, some transfer results and simulation summaries are provided as checkpoints or source tables. Refer to the panel index for the input used for each graphic.
