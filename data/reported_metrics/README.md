# MR-SuSiE study results

Download [study_results.zip](study_results.zip) for the figure data, plotting code, table summaries, application estimates and diagnostic checks. [Table S1](../Table_S1.xlsx) is a separate workbook. The [analysis guide](../../docs/analysis.md) explains the simulation design and the [data guide](../../docs/data_access.md) lists the sources for GWAS summary statistics and reference genotypes.

## Measurement-error analyses

The [index](error_matrix_index.csv) gives the exposure error correlation matrix for each of the 76 configurations in Table S7. The square CSV files in this folder are ready to use with `--sigma`. See the [data guide](../../docs/data_access.md#exposure-error-correlations) for the sources, method and an imaging example. Figure S3 uses correlations across the selected instruments.

## Figures and tables

After unpacking the ZIP, run `Rscript --vanilla figures/render.R rendered` from its top folder. The script draws Figures 2–5 and S1–S13. Figure 1 is a causal diagram. The published layout uses R 4.4.1, ggplot2 4.0.2, grid and Arial on macOS. Other systems use Cairo and a sans-serif font.

| Directory | Contents |
| --- | --- |
| `figures` | Plot values, interval endpoints, correlations, test counts and R scripts |
| `tables` | Simulation summaries, paired comparisons, error rates and role recovery for Table 1 and Tables S1 and S3–S6 |
| `diagnostics` | Strong-LD intervals and clumping outcomes for Figure 4 and Table S2, application panel sizes, validation results and checks for Figure S10 and Note S12 |
| `applications` | Trait estimates for 76 configurations, counts for Table S7A, and the gene and variant keys for Tables S9 and S10 |

Join application estimates to `diagnostics/application_clumping.csv` by `job_id`. That file links each configuration to its Table S7 ID. Use A072 and the UVMR-SuSiE NOME rows for Table S7B. For Table S8, use A004 and A001 before further clumping and exponentiate the MVMR-SuSiE estimates and interval limits.

In Table S7A an empty findings cell means no test was available. A zero means no available test met the threshold. For Figure S13, use the matched panel and NOME rows. Count finite p-values below 0.05 divided by the number of eligible exposures.

## Simulation estimates

Each compressed CSV has one row per dataset, panel and exposure. The [evaluation plan](../../config/simulation_evaluation_plan.csv) identifies 44,300 datasets by `job_id`. The three benchmarks also include 2,000 independent validation datasets, labeled `fresh_validation` in the evidence column.

| File | Information supplied to the fit |
| --- | --- |
| [MVMR-SuSiE](simulation_mvmr_susie.csv.gz) | Both sets estimated |
| [Known exposure set](simulation_known_exposures.csv.gz) | Causal exposures supplied |
| [Known invalid variants](simulation_known_invalid_variants.csv.gz) | Invalid variants supplied |
| [Both sets known](simulation_known_both_sets.csv.gz) | Both sets supplied |

`Stabilized-EB` denotes MVMR-SuSiE. For this method, `beta` is the posterior mean. The interval limits and tests use the unshrunk `score_center`. A missing estimate has no numerical value. The `oracle_known_zero` indicator identifies zeros supplied to a benchmark. These are excluded from testing.

The paired coverage file contains four intervals for each of 4,000 nonzero effects. Join the clumping archive and rerun diagnostics by `job_id` to compare all 2,000 datasets. The scalar union results in `diagnostics/scalar_union_reproduction.csv` were regenerated from the [prospective plan](../../config/prospective_validation_plan.csv) with the [support-union code](../../R/support_union.R). Each calculation used all 220 candidate sets.

