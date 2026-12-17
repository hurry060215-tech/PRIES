# Data sources and reproduction levels

Use the [replay instructions](README.md) for the current figure numbering. These files contain processed response contrasts, model outputs and evaluation records. Treat the unit columns as study or sample keys appropriate to each experiment. Genes, channels and two directions within a donor are not independent biological replicates.

## Data included in Git

| Data | Origin | Axes and processing |
|---|---|---|
| [ASMC contrasts](checkpoints/asmc_contrasts.npz) | [GSE146374](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146374), [Thompson et al.](https://doi.org/10.1186/s13073-020-00759-w) | 45 reference donors and 22 previously examined holdouts. The NPZ contains only the processed contrasts and masked display IDs D01–D22 for the holdouts. Vehicle-subtracted single and combined profiles have 7,747 rows in the order of the [conditional design](../cohort_figures/data/asmc30_design.npz). The separate 4,470-gene omission matrix uses the fixed-response protocol. Axis 0 of `omit` and the columns of `omit_q` follow IL-13 and IL-17A in that order. |
| [LOSO vectors](checkpoints/loso_scores.npz) and [errors](checkpoints/loso_errors.tsv.gz) | [CytoSig study archive](https://data.mendeley.com/datasets/4fyw6y3mg4/1), [NicheNet v2](https://zenodo.org/records/7074291) | 736 rows keyed to [units](../locks/units.tsv), 23 columns keyed to [ligands](../locks/ligands.tsv). Each method array is a signed coefficient or ranking score. The three Lignature arrays and CytoSig z-scores share the same target and inference axes. |
| [Paired comparisons](checkpoints/ASMC_paired.tsv) and [native coverage](checkpoints/native_coverage.tsv) | Frozen ASMC comparison and six native-library target tasks | Three ASMC arms share donors. The two GSE123603 labels share the same three combination queries. Unavailable methods have missing ranks. |
| [Figure tables](data/) | [Per-panel index](panels.tsv) | 49 TSVs. `method_id=Ridge` denotes PRIES, `Joint_OLS` unpenalized joint fitting and `Indep_Q_sum` separate columns clipped to nonnegative weights. `Full_PICN` and `Full_NNLS_Ridge` denote the NNLS+L2 comparator. |
| [Tissue geometry](../cohort_figures/geometry/) | [GSE174574](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174574), [GSE179611](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179611) | The public geometry design uses three case contrasts and 12,372 genes. The in-vitro microglial TGF-beta reference uses ARCHS4 quantification. Receptor annotation does not give nine distinct measured signatures. |

## Remaining panel sources

- [GSE96695](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96695) and [GSE96694](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96694) come from [Chhiba et al.](https://doi.org/10.4049/jimmunol.1601825). The original replay rebuilds the three limma holdouts per series. Culture labels define pairs within genotype only.
- [GSE200457](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200457) and [GSE218732](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218732) are related glial experiments. The IL-33 reference uses [GSE218369](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218369), the bulk RNA-seq component of [GSE218428](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218428), from [Han et al.](https://doi.org/10.1084/jem.20220605). [GSE109353](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109353) is a separate developmental context. Tissue readouts in panels 4f–g are at the library level.
- [GSE123603](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123603) and [GSE46903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46903) contribute to comparisons in S4. See [the external query replay](../cohort_figures/reference_replay.py). These studies occur in public source inventories. No claim of sample-level non-overlap is made for native libraries.
- [Original downloads and hashes](../cohort_figures/DOWNLOADS.tsv), [reference file hashes](../public_inputs.tsv) and [ordered gene roles](../locks/genes.tsv) are retained. This release does not redistribute the external CytoSig response archive or the complete NicheNet resource.

## Shared-reference scores

The offline path already computes metrics from the full signed vectors. To regenerate the external vectors, start with the public archive cache prepared as described in [README.md](README.md). Use the pinned upstream revisions [CytoSig](https://github.com/data2intelligence/CytoSig/tree/ce53cc7f496f996dc0f759652e21afcd0f20bb8e), [data_significance](https://github.com/data2intelligence/data_significance/tree/532e2930b1199d0786677f16f677bc0da309eb1b) and [Lignature](https://github.com/yingxinac/Lignature/tree/7798d3b1a46c9c067e6bb0b0ba9403a9cb55a3e7). Install CytoSig and its compiled dependency as directed upstream, or put the pinned builds on PYTHONPATH. For Lignature, point to the checkout root containing R/getLcomb.R and R/getSigScore.R. R packages tested were dplyr 1.1.4, glmnet 5.0 and stringr 1.6.0.

```sh
python analysis/paper/shared_scores.py --archive inputs --out results/shared_cytosig --cytosig
python analysis/paper/shared_scores.py --archive inputs --out results/shared_lignature --lignature-source /path/to/Lignature
```

The applications share 4,039 inference genes. No evaluation genes are exported to the scoring backends. CytoSig uses a ridge penalty of 10,000, normalized inputs and 1,000 permutations. The Lignature calls use its Pearson, LASSO and ridge procedures with seed 20261209 plus the zero-based query position. The R job uses four workers. Both commands verify the query and ligand order and compare the scores against the checkpoint. Omitting both backend flags only prepares input axes and binary matrices. Keep these local scratch files outside Git.
