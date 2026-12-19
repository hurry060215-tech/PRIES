# Verification of the response-profile release

The response-profile estimator uses experimental means and deviations. The [earlier mean-reference release](https://github.com/hurry060215-tech/PRIES/blob/f7ee7c4217c22db6e4b1ef94a56ffd82271ad908/analysis/paper/VERIFICATION.md) is preserved for provenance. Its 61.68% Top-1 result belongs to that version.

## Reader checks

- The Python 3.10 package was installed into a separate environment. Offline examples and the test suite ran with the package installed. The full research replay additionally uses the repository analysis modules and R.
- The two original CytoSig files were downloaded in the [version 1 archive](https://data.mendeley.com/datasets/4fyw6y3mg4/1). Both member hashes and all four axes matched the pinned inputs. Repeating the short study benchmark with the local cache gave byte-identical query scores, weights and summary.
- [GSE146374](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146374) was downloaded separately and checked. Rerunning the airway shortcut with the original cache gave identical TSV outputs.

| Experiment | Quantity | Value |
|---|---|---:|
| Study exclusion | Queries, studies and signals | 736, 599, 23 |
| Study exclusion | MSE on 4,038 evaluation genes | 0.0982851030 |
| Study exclusion | Top-1 | 532/736 |
| Study exclusion | Below the unscaled mean-space projection floor | 731/736 |
| Airway holdout | Combined MSE reduction vs mean ridge | 27.69% |
| Airway holdout | Omission MSE reduction vs mean ridge | 10.96% |
| Airway holdout | Recall@2 | 95.45% |
| Airway holdout | Omission MSE reduction vs closing a channel on the same fit | 1.96% |

These quantities are conditional on previously examined study and donor partitions. The two omission directions are averaged within each donor. The fixed prediction, conditional fit and channel operation use different information. A sensitivity range has no nominal coverage probability.

## Research replay

[Commands, sources and routes to output tables](README.md) · [Reference aggregates](expected/)

The full numerical checks use the original upstream inputs from a local cache, including the large external datasets. The download steps for the complete external cache are provided separately. Native Lignature routines were run on the shared study-excluded profiles. The CytoSig z-score ranking uses the previously released checkpoint. The software makes no conversion of activity scores into expression effects.

The spectral calculation and direct refits on 599 folds yielded the same first choices. The largest discrepancy in expression predictions was below 1.10 × 10⁻¹³. For timing, the three original measurements have a median speed ratio of 11.88. The additional check in this environment gave 9.05. Wall time depends on the machine and concurrent work.

The nine existing sensitivity settings reproduce the seven metrics in each row to an absolute tolerance of 10⁻¹⁰. The two multipliers were varied one at a time. No model selection uses those scores.

Use the [current figure entry point](assemble.py) for this version. It checks identifiers, scores and denominators, writes the panel tables, and renders editable SVG, vector PDF and 600 dpi PNG. Its numerical assertions check the expected tables at a tolerance of 10⁻¹⁰. The execution receipt in report/checks/output.json covers the generated tables and figures. Runtime rows and file metadata can vary by run.

## Archived release and figure labels

The [Zenodo v1.0.0 record](https://doi.org/10.5281/zenodo.25404111) contains 344 files matching the tagged Git tree. The SHA-256 of its ZIP is `06066290b07614e15773bf60550e483d1c1a4f3043a8e679ce9fe1908ce5aa9e`. This digest is for the Zenodo download. GitHub can compress the same source tree differently.

We verified the archived package on Python 3.10.20 using the pinned dependencies and local copies of the original input files. Its tests and offline example passed. Across 736 queries the largest absolute difference in MSE from the figure inputs was below 3 × 10⁻¹⁵. Across 22 donors the individual combined-response and mean omission losses agreed to the reported precision.

The post-release edits label the retention endpoints in Fig. 1d, name the ridge comparators in Fig. 2c, identify the lower and higher omission errors and the two error components in Fig. 3f,i, and mark the range over admissible pairings in Fig. 4g. Tables S1 and S12 use the corresponding method and cell-label terminology. The plotting changes do not modify any source measurements, preprocessing, fitting or scoring.

Continuous integration runs the Python tests and offline example and parses the R plotting scripts. The [full reproduction procedure](README.md) separately covers real-data estimates and rendering.
