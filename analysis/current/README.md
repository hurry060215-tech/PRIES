# Reproducing the response and omission analyses

Run from the repository root. All programs use public measurements or the versioned checkpoints in this repository. The current conditional estimator is [prepare_contrast_model](../../src/pries/contrast.py). [StudySpectrum](../../src/pries/spectrum.py) implements whole-study exclusion for panels whose columns all have measured references.

The [Zenodo v1.0.0 archive](https://doi.org/10.5281/zenodo.25404111) includes the software, example data, locked identifiers and checks. To reproduce the archived version from a Git checkout, run `git switch --detach v1.0.0` in a fresh clone. To render the revised legends from the same output, use the assembly command below in a separate checkout of `main`.

## 1. Environment

Python 3.10.20, NumPy 1.26.4, SciPy 1.11.4 and pandas 2.3.3 were used for the numerical checks. Create a fresh environment, activate it and then run

~~~bash
python -m pip install -r contrast-requirements.txt
python -m pip install --no-deps .
python -m pytest -q
python examples/response_and_omission.py
~~~

The two short replays below use only Python. For the full run put Rscript on PATH. The tested R stack is R 4.5.2, Matrix 1.7-4, glmnet 5.0, dplyr 1.1.4, stringr 1.6.0, ggplot2 4.0.2, scales 1.4.0, ragg 1.5.2, svglite 2.2.2 and thisplot 0.4.7. The plot code includes the pinned [capped axes](plots/capped_thisplot.R). PDF export requires Cairo. Install Arial for the tested typography. Font substitution can change text placement. No TeX installation is needed for numerical results or individual plots.

## 2. Two short, independent checks

Choose unused output directories. With `--fetch`, only missing published inputs are downloaded. With the flag omitted, the same commands verify and use the local files. Download locations, license references and input restrictions are in [THIRD_PARTY.md](../../THIRD_PARTY.md).

### Held-out donors and parallel cultures

~~~bash
python -m analysis.current.airway --fetch --out results/airway
python predict.py --model results/airway/PRIES_ASMC_45.npz --query results/airway/query.tsv --close IL13 --omit IL13 --omit IL17A --out results/one_query
~~~

This downloads the single [GSE146374 matrix](../cohort_figures/geo_inputs.tsv), about 45 MB. The 45 training donors supply control and single-treatment arms. The [gene and prior design](../cohort_figures/data/asmc30_design.npz) and [22-donor contrasts](../paper/checkpoints/asmc_contrasts.npz) are existing checkpoints. This shortcut reconstructs training signatures, uses 3,890 fitting genes from the combined condition and scores 3,857 other genes. The model sees both cytokines as candidates among 30 entries. Query single-treatment measurements supply the observed omission changes during scoring. The first command saves all 22 paired rows, the fitted model, weights, predictions and a small query. The second command demonstrates separate operations on the same fit.

### Study-excluded expression prediction and ranking

~~~bash
python -m analysis.current.archive --fetch --out results/archive
~~~

This uses [Mendeley Data, version 1](https://data.mendeley.com/datasets/4fyw6y3mg4/1), approximately 273 MB. If direct downloads are unavailable, select Download All for version 1, then run

~~~bash
python -m analysis.current.archive --zip /path/to/version1.zip --out results/archive_from_zip
~~~

The ZIP reader requires the original two filenames, sizes and [SHA256 values](../public_inputs.tsv). Later versions have different axes. The [locked units](../locks/units.tsv), stimuli, genes and source contrasts are compared after reconstruction. Each evaluation study is removed as a whole. The query's evaluation genes enter only scoring and the retrospective projection diagnostic. The published 95% coverage screen precedes splitting. Separate training-only screens are in the full workflow.

## 3. Full replay

Review the input [sources](../contrast/sources.tsv) and terms before downloading. The full cache includes multi-gigabyte data, an uncensored AIFI contrast stream, the public processed macrophage matrix, NicheNet v2, the LignatureData files and gene annotations. No raw sequencing or controlled-access data are required. The program retrieves three pinned Lignature R files for the comparator and verifies the checksums before execution. Run with a fresh local cache or reuse the shortcut inputs.

~~~bash
python -m analysis.current.replay --fetch-inputs
python -m analysis.current.replay --check-inputs
python -m analysis.current.replay --plan
python -m analysis.current.replay --workers 3 --out results/study
~~~

Use `--cache PATH` with each command to relocate the default inputs directory. Use `--zip PATH` to supply the CytoSig version 1 ZIP. Separate caches can be specified with `--archive`, `--asmc`, `--prior`, `--inputs`, `--vendor` and `--lignature`. Use the archived study [source keys](../contrast/keys/) for sample matching. All sequence-lane keys and external manifests stay separate from the model outputs. The full run normally takes substantially longer than the shortcuts. It refits the numerical comparators, verifies the spectral solver, reruns ranking by Lignature and executes the nine fixed sensitivity settings.

The full run uses the historical study-excluded CytoSig z-score checkpoint. Its own reconstruction path is documented in [shared scores](../paper/README.md). The individual-profile comparison applies Lignature routines from [7798d3b](https://github.com/yingxinac/Lignature/tree/7798d3b1a46c9c067e6bb0b0ba9403a9cb55a3e7) to study-excluded training profiles. These are input-matched comparisons. The native activity scores enter ranking only.

### Outputs and independent stages

| Question | Code | Files under the run directory |
|---|---|---|
| Expression, ranking and mean-space bounds | [study exclusion](../contrast/studies.py), [projections](../../comparators/representation.py) | results/studies, results/representation |
| Measured and prior columns in the donor design | [donors](../contrast/donors.py) | results/donors, results/export/models |
| Component omission, unknown linkage and transfer | [omission](../contrast/robust.py), [linkage](../../src/pries/linkage.py), [skin](../contrast/skin.py) | results/robust, results/skin, results/external |
| Label sensitivity and algorithm comparisons | [label controls](../../comparators/negative_controls.py), [nonlinear comparisons](../contrast/competitors.py) | results/specificity, results/competitors, results/lignature |
| Penalty sensitivity | [nine configurations](sensitivity.py) | results/sensitivity |
| Readouts and figures | [assembly](assemble.py) | report/tables, report/source_data, report/figures, report/checks |

The final omission endpoint is identified by `Robust` in results/robust/omissions.tsv. The expression and ranking endpoint is `Contrast` with offset calibration. The early exchange control in results/donors/omissions.tsv has different semantics. Use the [endpoint-specific mapping](summarize.py) when reading intermediate files. Table 1 uses fractional Recall@2 (multiply by 100 for display) and reports the relative MSE reduction in percent. S2 uses fractional Top-1 and Top-3 and differences in percentage points. S15 reports percentages. Tables S9b and S9c use the same 374 rows with two different grouping axes.

After completing a run, regenerate the plots and tables without fitting the model again. Choose an unused destination.

~~~bash
python -m analysis.current.assemble --run results/study --out results/redrawn
~~~

To check S15 on those estimates separately, run

~~~bash
python -m analysis.current.sensitivity --archive inputs --results results/study/results --out results/regularization_check
~~~

Expected aggregates in [expected/](expected/) are read for numerical verification after the estimates are generated. The runtime table separates the three measured reference runs in [dedicated_timings.tsv](../../repro/dedicated_timings.tsv) from the new machine's replay. Elapsed times depend on the machine. Earlier files in [analysis/paper](../paper/) remain available for checkpoint and comparator provenance.

## Study-level evaluation

Each entry is a ligand–study contrast. Of 599 study identifiers, 91 contributed more than one stimulus (228 of 736 queries). All queries sharing a study ID leave the reference together. The conditional fit uses 4,039 measured response genes, then scores expression on 4,038 other genes and checks the candidate ranking against the applied stimulus. The archive-wide coverage filter precedes these exclusions. A separate split uses 359 studies for the reference and 240 for evaluation. The training-only gene screen in Table S12 retains the same stimuli and study assignments. “New cell labels” refers to held-out studies whose cell labels were all absent from the development set.

Omission is scored in parallel treatment arms with and without a known component. The single-stimulus archive benchmark measures expression and stimulus recovery.

## Statistical scope

An expression MSE, a stimulus rank and a component-omission contrast measure different properties. Repeated measurements on the same donor stay together. A reference archive can be reused for another study without making that study an independent confirmation of every design decision. See the [estimator](../contrast/decision.md), [omission](../contrast/robust_decision.md) and [unlinked-library](../contrast/skin_decision.md) protocol summaries.
