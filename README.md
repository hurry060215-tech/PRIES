# PRIES

[![PRIES checks](https://github.com/hurry060215-tech/PRIES/actions/workflows/checks.yml/badge.svg?branch=main)](https://github.com/hurry060215-tech/PRIES/actions/workflows/checks.yml) [![Zenodo v1.0.0](https://zenodo.org/badge/DOI/10.5281/zenodo.25404111.svg)](https://doi.org/10.5281/zenodo.25404111)

**Predicting Responses to Interventions in Extracellular Signaling**

PRIES uses stimulus–control expression profiles to predict changes in receiver cells. With a known treatment contrast, the fixed-reference mode needs no treated query. With measurements on part of a treated sample, the conditional model fits stimulus means and deviations among experiments. One fit supplies predictions for other genes, signed stimulus rankings and predictions for parallel cultures lacking a specified stimulus.

| Question | Required information | Output |
|---|---|---|
| What is the expected change for a specified contrast? | Reference means and weights fixed in advance | Gene-level change on the reference scale |
| How did the remaining genes respond? | Reference profiles and an observed response on fitting genes | Prediction on disjoint evaluation genes |
| Which stimuli best explain the observed response? | The same conditional fit | Candidates ranked by signed weight |
| What changes if a component is omitted? | The same fit and an experimentally specified component | Predicted change and sensitivity to the response retained by the other stimuli |

## Start with a small example

Run the commands below with Python 3.10 in a fresh environment. The example runs offline after installation.

~~~bash
git clone https://github.com/hurry060215-tech/PRIES.git
cd PRIES
python -m pip install -c contrast-requirements.txt ".[tests]"
python examples/response_and_omission.py
python -m pytest -q
~~~

The [example](examples/response_and_omission.py) builds paired synthetic references. Two operations answer different questions.

~~~python
model = pries.prepare_contrast_model(
    training, labels, observed, evaluation, blocks=blocks
)
fit = model.predict(query)
expression = fit.prediction
ranking = fit.coefficients.sort_values(by="culture", ascending=False)
closure = fit.intervene("A", mode="channel")
omission = fit.intervene("A", mode="parallel", applied=True)
remaining = expression + omission
sensitivity = fit.omission_envelope("A")
~~~

Pass a gene-by-profile DataFrame for training and a fitting-gene-by-sample DataFrame for the query. Key labels and normalization blocks by the training columns. Exclude every profile from the query study or donor before building the reference. The example names its one query column `culture`.

Channel closure removes a fitted component while holding the other components fixed. Parallel omission estimates the change between cultures receiving B alone and A+B. The protocol supplies the identity of A. The sensitivity set allows the deviations of the remaining components to diminish. Its ranges describe these assumptions. Fitted weights depend on the reference scale and do not measure molecular abundance.

## Reproduce the main results

Install the [pinned analysis environment](contrast-requirements.txt) with Python 3.10. Use a fresh output directory for every command. Each of the following examples obtains its own versioned source files only when `--fetch` is supplied.

~~~bash
python -m pip install -r contrast-requirements.txt
python -m pip install --no-deps .
python -m analysis.current.airway --fetch --out results/airway
python -m analysis.current.archive --fetch --out results/archive
~~~

| Analysis | Evaluation unit | Check |
|---|---|---|
| [Airway smooth muscle](analysis/current/airway.py) | 22 held-out donors, two known stimuli and 28 regulatory priors | Relative to mean ridge, combined-response MSE decreases by 27.69% and mean omission MSE by 10.96%. Recall@2 is 95.45%. |
| [Study exclusion](analysis/current/archive.py) | 736 ligand–study queries from 599 studies, 23 cytokines | Held-out MSE is 0.098285. The applied stimulus ranks first for 532/736 queries (72.28%). |
| [Full experiments](analysis/current/README.md) | Study, donor and system-specific contrasts | Figures 1–4, S1–S2, Table 1, supplementary tables through S15, paired controls and runtime checks |

The airway shortcut reconstructs training profiles from the GEO file and uses the checked-in holdout contrasts, split and fixed prior columns. The archive shortcut reads both original version 1 files. The number 731/736 compares the model with the best retrospective projection onto the means. It measures expression error, while 532/736 measures identity recovery.

[Full reproduction instructions](analysis/current/README.md) · [Numerical checks](analysis/current/VERIFICATION.md) · [Source and license notes](THIRD_PARTY.md)

## Versions

The [v1.0.0 submission release](https://github.com/hurry060215-tech/PRIES/releases/tag/v1.0.0) is archived at [Zenodo, DOI 10.5281/zenodo.25404111](https://doi.org/10.5281/zenodo.25404111). This DOI identifies the exact source and test data at commit `fb23134712052e631dfd4d58b2151f9c7728e69f`. The release tag versions the complete research repository. The Python distribution inside the archive has its own version, `pries-response` 0.2.0.

Use the tagged version for the original analysis. The revised figure keys and table labels on `main` use the same estimates, gene sets and study splits. See [version and rendering notes](analysis/current/VERIFICATION.md#archived-release-and-figure-labels).

The current Python package is `pries-response` 0.2.0. Use `prepare_contrast_model` for the joint model and `transfer_response` for prespecified weights. The original `fit_response` and `picn` interfaces remain available for reproducing earlier results. The [previous study and figure scripts](https://github.com/hurry060215-tech/PRIES/tree/f7ee7c4217c22db6e4b1ef94a56ffd82271ad908/analysis/paper) use the earlier estimator with 61.68% Top-1 recovery. Its results are kept separately.

## License

Original PRIES code is distributed under the [MIT License](LICENSE). [Third-party resources](THIRD_PARTY.md) retain their own terms. Access to upstream experimental data and third-party packages is governed by their providers.
