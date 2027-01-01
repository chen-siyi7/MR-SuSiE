# MR-SuSiE study results

Download [study_results.zip](study_results.zip) for the figure data, plotting code, table summaries, application estimates and diagnostic checks. [Table S1](../Table_S1.xlsx) is a separate workbook. The [analysis guide](../../docs/analysis.md) explains the simulation design and the [data guide](../../docs/data_access.md) lists the sources for GWAS summary statistics and reference genotypes.

## Measurement-error analyses

The [index](error_matrix_index.csv) gives the exposure error correlation matrix for each of the 76 configurations in Table S7. The square CSV files in this folder are ready to use with `--sigma`. See the [data guide](../../docs/data_access.md#exposure-error-correlations) for the sources, method and an imaging example. Figure S3 uses correlations across the selected instruments.

## Figures and tables

After unpacking the ZIP, run `Rscript --vanilla figures/render.R rendered` from its top folder. The script draws Figures 2–5 and S1–S11. Figure 1 is a causal diagram. The published layout uses R 4.4.1, ggplot2 4.0.2, grid and Arial on macOS. Other systems use Cairo and a sans-serif font.

| Directory | Contents |
| --- | --- |
| `figures` | Plot values, interval endpoints, correlations, test counts and R scripts |
| `tables` | Simulation summaries, paired comparisons, error rates and role recovery for Table 1 and Tables S1 and S3–S6 |
| `diagnostics` | Strong-LD intervals and clumping outcomes for Figure 4 and Table S2, application panel sizes, validation results and checks for Figure S9 and Note S12 |
| `applications` | Trait estimates for 76 configurations, counts for Table S7A, and the gene and variant keys for Tables S9 and S10 |

Join application estimates to `diagnostics/application_clumping.csv` by `job_id`. That file links each configuration to its Table S7 ID. Use A072 and the UVMR-SuSiE NOME rows for Table S7B. For Table S8, use A004 and A001 before further clumping and exponentiate the MVMR-SuSiE estimates and interval limits.

In the Table S7A data an empty findings cell means no test was available. A zero means no available test met the threshold. For Figure S11, use the matched panel and NOME rows. Count finite p-values below 0.05 divided by the number of eligible exposures.

Table S7A groups equivalent counts within each panel. The archive lists each of the 76 IDs separately. Figure S6 pairs the raw and shrunken imaging estimates. Figure S10C uses only nonzero effects after clumping. To regenerate the counts, select `matched_r2_0.01` and `nonzero` in `tables/SIMULATION_ALL_METHODS_ALL_SETTINGS.csv`, drop Oracle-support and use the canonical evaluation rows in [the known-set results](true_causal_exposure_metrics.csv) for the benchmark. Group the two confirmation cohorts central_gaussian and individual_binary separately from the broader designs. Divide the sum of `point_available` by the sum of `scheduled_targets` for each method and design.

Figure S10C reports availability for each method separately. For paired RMSE, the [comparison guide](../../docs/analysis.md#paired-comparisons) shows how to separate the 43 numbered broader settings with nonzero effects from the two confirmation cohorts. MVMR-SuSiE had lower RMSE than MVMR-cML-SuSiE in 22 of 23 numbered settings with paired estimates and in the binary confirmation cohort. The remaining 20 numbered settings and Strong LD 2 had no pairs.

For Figure S11, both the cell label and color use all eligible exposures as the denominator. A star indicates incomplete test availability. A gray cell means there were no tests. The [data guide](../../docs/data_access.md#checking-the-reported-fits) gives the imaging LD calculation, lipid fitting settings and seed rules.

## Simulation estimates

Each compressed CSV has one row per evaluation, panel and exposure. The [evaluation plan](../../config/simulation_evaluation_plan.csv) lists 44,300 evaluation jobs across 107 settings and cohorts. Use `job_id` to join records. Some settings share the same simulated data, as described in [Note S11.2 and the analysis guide](../../docs/analysis.md#simulation-designs-and-plans). The three benchmarks also include 2,000 independent validation datasets, labeled `fresh_validation` in the evidence column.

| File | Information supplied to the fit |
| --- | --- |
| [MVMR-SuSiE](simulation_mvmr_susie.csv.gz) | Both sets estimated |
| [Known exposure set](simulation_known_exposures.csv.gz) | Causal exposures supplied |
| [Known invalid variants](simulation_known_invalid_variants.csv.gz) | Invalid variants supplied |
| [Both sets known](simulation_known_both_sets.csv.gz) | Both sets supplied |

`Stabilized-EB` denotes MVMR-SuSiE. For this method, `beta` is the posterior mean. The interval limits and tests use the unshrunk `score_center`. A missing estimate has no numerical value. The `oracle_known_zero` indicator identifies zeros supplied to a benchmark. These are excluded from testing.

The paired coverage file contains four intervals for each of 4,000 nonzero effects. Join the clumping archive and rerun diagnostics by `job_id` to compare all 2,000 datasets. The scalar union results in `diagnostics/scalar_union_reproduction.csv` were regenerated from the [prospective plan](../../config/prospective_validation_plan.csv) with the [support-union code](../../R/support_union.R). Each calculation used all 220 candidate sets.

