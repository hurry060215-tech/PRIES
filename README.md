# PRIES

**Predicting Responses to Interventions in Extracellular Signaling**

PRIES uses measured perturbation signatures to predict receiver-cell gene responses. It supports two tasks with different information requirements. The first fixes a stimulus contrast in advance. The second uses observed changes on fitting genes to rank candidate signals and predict changes on disjoint evaluation genes.

| Task | Input | Python function | Output |
|---|---|---|---|
| Fixed reference | Signed reference matrix, prespecified weights and evaluation genes | `pries.transfer_response` | Predicted change for the specified contrast |
| Conditional prediction | The same kind of matrix plus the post-treatment query on fitting genes | `pries.fit_response` | Signed coefficients for ranking and held-out predictions |

## Quick start

Use Python 3.10 or later in a fresh environment.

```sh
git clone https://github.com/hurry060215-tech/PRIES.git
cd PRIES
python -m pip install ".[tests]"
python examples/fixed_transfer.py
python examples/conditional_prediction.py
python -m pytest -q
```

Both [examples](analysis/PRIES.md) use a six-gene synthetic matrix and run offline without R. The fixed contrast predicts +0.4 and −1.0. The conditional example reads four fitting genes and predicts +0.29147 and −0.32178 on the two remaining genes.

The distribution is named `pries-response` and the public import is `pries`. The original `picn` import still calls the same functions. We preserve `picn_core` and the original solver keys for compatibility with earlier analyses.

## Reproduce the results

[Current analysis and figures](analysis/paper/README.md) · [Source data](analysis/paper/SOURCES.md) · [Verification](analysis/paper/VERIFICATION.md) · [Versioned downloads](https://github.com/hurry060215-tech/PRIES/releases/tag/pries-repro-20261217)

The current release includes nine standalone vector figures, the data behind each panel, exact fractional tie handling, study-cluster intervals, and within-donor contrasts. For a single combined query, the same fitted weights determine the expression prediction, the candidate order and the change associated with omitting a specified component. Omission compares parallel cultures.

```sh
python -m pip install -r analysis/cohort_figures/requirements.txt
python analysis/paper/reproduce.py --out results/numbers
Rscript --vanilla analysis/paper/R/render.R results/plates
```

Use fresh output directories. The offline numerical replay uses the installed Python package. The independent R renderer uses the supplied source tables. See [the detailed commands](analysis/paper/README.md) for raw archive reconstruction and optional upstream scoring.

| Evidence | Figure |
|---|---|
| Fixed reference and component omission | [Figure 1](analysis/paper/figures/Figure1.pdf) |
| Study-excluded response prediction and signal recovery | [Figure 2](analysis/paper/figures/Figure2.pdf) |
| Co-stimulation across 22 donors | [Figure 3](analysis/paper/figures/Figure3.pdf) |
| Receptor state and intervention-output identifiability | [Figure 4](analysis/paper/figures/Figure4.pdf) |

## Additional and archival workflows

| Goal | Command from the repository root | Documentation |
|---|---|---|
| Recreate the earlier figures from the historical snapshot | `python analysis/pries_figures/render.py --out results/previous_plates` | [R and Python requirements, panel mapping](analysis/pries_figures/README.md) |
| Run the earlier study-excluded benchmark | `python analysis/pries_figure2.py --inputs inputs --out results/pries_loso` | [Input URLs and locked gene and study orders](analysis/PRIES.md#figure-2-main-estimates) |
| Recreate the nine-channel model and test the requested outputs | `python analysis/equivalent_fit.py --out results/geometry` | [Equivalent fits and output geometry](analysis/PRIES.md#figure-4d-and-4e) |

Choose an unused output folder for each run. The current benchmark has 736 ligand–study units, 599 study identifiers, 23 cytokines, 4,039 fitting genes and 4,038 evaluation genes. The earlier [numerical replay](analysis/REPRODUCIBILITY.md) and [cohort reconstruction](analysis/cohort_figures/README.md) describe the original layout. The current Table 1 defines tasks. See the [current drawing scripts](analysis/paper/R) for the revised panel order.

## Interpretation

The default conditional fit uses joint ridge regression with a penalty of 0.05 times the mean diagonal of the fitting Gram matrix. Use `method="ols"` for ordinary least squares or `method="full_experimental"` for nonnegative ridge. All share the same query information. A model can predict a response accurately and still miss one of the treatment ligands. Fitted coefficients depend on the supplied dictionary and are not molecular concentrations. A channel closure describes a fixed-model scenario.

## Repository map

- [Response fitting](src/picn/response_fit.py) and [regression tests](tests/test_response_fit.py).
- [Tissue modeling core](src/picn_core) contains dictionary matching, gene-response estimation via optional R backends, design construction, geometry, virtual intervention and output export. Its internal historical identifier is `2.0.0rc2`. Clone state is identified by the Git commit.
- [Analysis and figure reproduction](analysis/README.md) describes the leave-one-study-out benchmark, the fixed-gene masking sensitivity analysis, multicohort comparisons and the R figure scripts. External data and material-specific inputs are listed separately from the code.
- [Source provenance](analysis/source_manifest.tsv) records original and release SHA256 where the manuscript implementation was copied or adapted. Changes in the release copies concern file location, packaging and extraction of required helpers.
