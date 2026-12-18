# Release checks

> This file documents the earlier mean-reference workflow. The [current response-profile analysis](../current/README.md) uses individual perturbation profiles and a separate component-omission readout. See the [previous snapshot](https://github.com/hurry060215-tech/PRIES/tree/f7ee7c4217c22db6e4b1ef94a56ffd82271ad908) for the original release.

The tested environment used Python 3.10.20, NumPy 1.26.4, pandas 2.3.3, SciPy 1.11.4, scikit-learn 1.7.2 and R 4.5.2. The current renderer used ggplot2 4.0.2, patchwork 1.3.2, scales 1.4.0, svglite 2.2.2 and ragg 1.5.2. The numerical command fixes BLAS threads to one.

| Stage | Observed result |
|---|---|
| ASMC response replay | 22 held-out donors. Fixed-reference reduction 29.953%. All 1,760 available donor-level endpoint cells agree to absolute tolerance 1e-10. |
| Four-condition diagnostic | Paired cosine difference 0.480013 with positive differences in 22 of 22 donors. |
| LOSO study exclusion | Rebuilt from the two hash-verified public archive files. 736 queries, 599 study groups, 23 candidate columns, 4,039 fitting and 4,038 evaluation genes. 5,152 response predictions checked. |
| Exact-tie scoring | 11 ranking methods. PRIES Top-1 = 0.6168478261. Compared with independent fitting, 143 queries gained a correct top rank and 46 lost one. |
| Shared reference | Regenerated all four 736 by 23 score matrices with the pinned implementations. All matched the frozen values. |
| Tissue geometry | Rank 2, null dimension 7. Verified 37,116 gene-by-contrast coordinates and the three output maps. |
| Original GEO replay | Four checksummed GEO inputs including three unnormalized array exports and one series matrix. All 19 historical tables reproduced with the cohort driver. |
| Graphical reproduction | All nine vector PDF panels were rendered from the distributed tables and compared with the corresponding reference figures at 1,350 pixels on the long side. |

The regression checks validate this data and software snapshot. They do not establish a new independent biological replication. Conditional scores and fixed-reference predictions answer different questions. See the [commands](README.md) and [data map](SOURCES.md).
