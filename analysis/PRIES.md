# PRIES response prediction

> This file documents the earlier mean-reference workflow. The [current response-profile analysis](./current/README.md) uses individual perturbation profiles and a separate component-omission readout. See the [previous snapshot](https://github.com/hurry060215-tech/PRIES/tree/f7ee7c4217c22db6e4b1ef94a56ffd82271ad908) for the original release.

PRIES stands for *Predicting Responses to Interventions in Extracellular Signaling*. The study-excluded reference is a mean over other studies for each ligand. The conditional default is joint Ridge. The optional 50:50 context average is a separate sensitivity analysis. Use the [PRIES figure scripts](paper/README.md) for the current layout. The Python import is now `pries`. The original `picn` import and method keys remain available for older analyses.

## Two portable examples

The six genes and two ligand profiles in [signatures.tsv](../examples/signatures.tsv) are synthetic values on a common signed response scale. The first four genes belong to the inference set and the last two to the evaluation set.

- [Fixed reference transfer](../examples/fixed_transfer.py) takes a frozen matrix and the prespecified coefficient change (0, −1) for omitting B from A+B. It reads no treated query expression. It predicts +0.4 for g05 and −1.0 for g06. The sign corresponds to A minus A+B in parallel cultures.
- [Conditional prediction](../examples/conditional_prediction.py) additionally reads [the synthetic query](../examples/query.tsv) on the four inference genes. Joint Ridge yields coefficients approximately 0.90423 and 0.40161, predicting +0.29147 and −0.32178 for the two evaluation genes. The prediction is conditional on part of the observed query signature. The fitted weights are conditional model coefficients.

Use Python 3.10.20 in a new virtual environment. From this checkout:

```sh
python -m pip install -r analysis/cohort_figures/requirements.txt
python -m pip install --no-deps .
python examples/fixed_transfer.py
python examples/conditional_prediction.py
```

## Figure 2 main estimates

This section describes the earlier comparison. The [current scoring protocol](paper/README.md) supersedes its tie handling and uses the same study and gene axes.

```sh
python analysis/pries_figure2.py --inputs inputs --out results/pries_loso
```

This entry point prepares the [checksummed public inputs](public_inputs.tsv), computes the numeric Figure 2 benchmark, writes the ligand order, gene roles, per-study exclusions, unit lists and source contrast axes, and checks them against the [locked axes](locks). It expects an empty output directory. The first run requires access to Mendeley and Zenodo and an Rscript installation for the NicheNet RDS conversion. A prepared input directory may be reused. The verification used the previously downloaded hash-checked public files and the original exported prior. The numerical analysis is independent of the original manuscript layout or R graphics stack.

The central outputs are `Figure2_solver_summary.tsv`, `Figure2_paired.tsv`, `benchmarks/loso_taskA_units.tsv`, `benchmarks/loso_solvers_units.tsv`, `benchmarks/loso_context_cluster_ci.tsv`, and `benchmarks/loso_observed_fixed4038_units.tsv`. The result manifest records the input/output hashes, OS, dependencies and thread limits. Retain the order of 736 ligand–study units across the 599 distinct study identifiers. Exclude the entire query study from the training dictionary, including all its other ligands. Each query is evaluated on the 4,038 genes excluded from conditional fitting. The historical global coverage screen and explicit missing-value sensitivity remain documented in [the original benchmark record](REPRODUCIBILITY.md). The revision's new panel order does not alter the numerical analysis.

## Figure 4d and 4e

For consistent last-digit rounding, use one BLAS thread for this calculation. The offline renderer applies this setting to the geometry process. In a stand-alone shell, set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1 before launching Python. Numerical residuals near machine precision can vary across BLAS implementations.

```sh
python analysis/equivalent_fit.py --out results/pries_geometry
```

The bundled [tissue scenario](cohort_figures/geometry) projects GSE179611.archs4 onto the GSE174574 contrast. This is the signed unpenalized channel model. Its feasible set is R⁹. Its training design has 37,116 rows (three case contrasts for each of 12,372 genes), nine columns, rank two and a seven-dimensional null space. With column-major stacking, Jₑ = qₑ ⊗ (Uᵀ T aₑ), where U spans the orthogonal complement of T B. T subtracts the three-Sham mean from each MCAO sample. The intercept is annihilated and the model uses no whitening. No column re-scaling is applied. The sender input is TMM logCPM, the receiver comparison is TMM log₂CPM. For a specified input closure on MCAO samples only, the off-reference is feature zero.

The code stores J, A, T, Q, U, H, N, w, η, the alternative weights, the actual output maps L and all axis IDs in `design.npz`. The initial weights are the least-squares minimum-norm representative. For the specified MG→MG Tgfb1:Tgfbr1/Tgfbr2 edge e, η = Nᵀe / ‖Nᵀe‖. The unit displacement w′−w = Nη is independent of the observed difference between the two fitted vectors. Maximum |Jw′−Jw| must be below 10⁻¹⁰. Each intervention is checked separately on all directions, ‖LᵢN‖ ≤ 10⁻¹⁰‖Lᵢ‖ for every reported row. The model SVD uses max(dim J) × machine epsilon × ‖T‖₂ × ‖dictionary(Q,A)‖₂. The example's output gap for one displacement and the relative projection over the entire null space are different quantities. A Ridge penalty or extra sign constraints would change the optimization problem.

## Legacy keys and computational details

[Display mapping](../src/picn/labels.py) is explicit. `Ridge`, `ridge` and `PICN-Ridge` identify the primary conditional solver. `Full_PICN`, `Full_NNLS_Ridge` and `full_experimental` identify the nonnegative comparator. A bare historical method acronym alone is insufficient to infer a solver. Source keys are retained when exporting results.

The constant 0.05 originated in the development implementation of the open-pool L2 penalty; it was retained for the pooled Ridge and nonnegative Ridge comparisons. No claim of prospective registration or optimality is made. Penalized fitting uses 0.05 times the mean squared column norm. Unpenalized OLS uses SVD least squares. The LOSO LASSO and elastic-net settings are 0.005 and 0.01, with 0.5 L1 ratio for elastic net. The 30-candidate protocol uses 0.002 and 0.004 respectively. Native activity ranking uses the candidate universe of each implementation.

Timing rows in `scalability_benchmark.tsv` are medians of three 20-query batches of synthetic data. Timers cover the solver kernel, excluding input generation. Ridge includes forming the Gram matrix, forming the multiple right-hand sides and one dense solve; OLS uses one multi-right-hand-side least-squares call. Nonnegative Ridge forms the Gram matrix, factors it once and performs one NNLS solve per query. Independent projection reuses previously computed column norms. LASSO and elastic net call the multi-response interface (timing-only alpha 0.05). The kernel timing excludes the diagnostic SVD performed by the high-level user API. No single-query latency is inferred from the batch median. `tracemalloc` measures traced allocations over the timed call, excluding arrays allocated earlier and potentially some native-library allocations. Set OMP_NUM_THREADS, MKL_NUM_THREADS and OPENBLAS_NUM_THREADS to 1 for the recorded thread count.
