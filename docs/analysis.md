# Analysis guide

## Simulation designs and plans

`config/setting_metadata.json` contains the original 90 cohort/settings. The distinct expanded independent and central cohorts are recorded in `config/primary_cohort_targets.csv`. Together with the additional central and individual-binary confirmations, these comprise the 107 reported cohort/settings. Cohorts that share a generating architecture retain separate identities and seeds.

`config/simulation_evaluation_plan.csv` records the 44,300 canonical evaluation datasets. The original source-phase labels are retained. `config/precision_extension_plan.csv` records the separate added calibration and evaluation phases. `config/point_validation_plan.csv` separates 160 development datasets from 2,000 fresh validation datasets. `config/prospective_validation_plan.csv` describes the additional 4,000 dedicated single-exposure and joint-exposure datasets.

The public entry points use the same generating functions and numerical rules, with portable paths and simplified execution. They do not launch a background queue. A one-dataset run is the default. Requests for all datasets require `--limit=all`.

Some saved source objects include fitting results and metadata as well as generated data. Their original `input_sha256` values authenticate those objects, not a newly serialized RDS containing only regenerated summaries. Regeneration checks should compare the numerical inputs, generating seeds and declared design. A missing original hash remains missing.

## Calibration and inference

`analysis/freeze_calibration.R` accepts calibration rows only, uses the type-8 95th percentile of absolute usable-null score statistics and records hashes of the input and cutoff files. It rejects an existing cutoff file. Added evaluation inputs must not be generated until the intended calibration is completed and frozen.

The reported calibration and historical cutoff versions are retained in `data/reported_metrics/`. Historical single-exposure cutoffs are not used for the updated UVMR-SuSiE fits. Their application and simulation summaries use nominal score tests. No method setting is selected using evaluation truth.

The optional R support-union routine is a separate inference sensitivity. It assumes independent Gaussian exposure/outcome summary errors, homogeneous standard errors, supplied LD and a prespecified upper bound on invalid variants. It retains empty, disconnected and unbounded confidence sets. The routine profiles nuisance coefficients using residualized summaries to avoid subtracting large quadratic forms. Common-scale normalization and stable quadratic roots reduce overflow and cancellation. A nonpositive or numerically singular nuisance quadratic block returns an unbounded projection. Calculations outside the supported floating-point range are rejected or return a conservative unbounded projection. Its stated finite-sample guarantee does not extend to estimated LD or structural logistic outcomes.

## Estimands and metrics

Conditional coefficients, score coverage and conditional-effect MSE/RMSE are evaluated against their generating coefficients. Repeated UVMR-SuSiE and TWAS analyses of multivariable data are marginal. Their rejection summaries remain separate from conditional-effect power, FDR, coverage and RMSE.

Within a setting, estimation error and interval measures pool the eligible returned targets. Settings receive equal weights in cross-setting summaries. Exact paired comparisons use only targets available to both methods. Monte Carlo resampling uses whole datasets and preserves dependence among their coefficients and selected sets.

Detection and null rejection use all scheduled nonzero and null targets, respectively. An unavailable test contributes no rejection. Coefficient-testing FDR is the mean replicate false discovery proportion. Candidate-member FDR and credible-set coverage are separate localization endpoints. An empty candidate selection has false discovery proportion zero. Credible-set coverage is undefined when no role-specific set is returned. Mixed sets remain unresolved.

## Comparators and benchmark

The comparator adapter retains IVW, Egger, Lasso, median, robust, LD-aware IVW/Egger, MV-IWAS, IWAS-Egger projection, MVMR-cML-SuSiE and marginal TWAS summaries. The native MVMR-cML-SuSiE path uses Steps 1–4 with BIC and a top-alpha representative model. No data-perturbation implementation is included. The fit and native-comparator seeds are separate when both are recorded in a plan.

The **Known exposure set** benchmark (labeled “True causal exposures” in the original files) receives the indices of the nonzero effects and estimates their magnitudes from the GWAS summaries. On each panel, it uses the invalid variants selected by the joint MR-SuSiE fit on that panel and the corresponding reference LD. For the clumped comparison, [the benchmark code](../R/reference_models.R) maps the selected indices back to the retained variants. Variants removed by clumping contribute no adjustment columns.

Figure 4A–B uses the full panels from the strong-LD confirmation cohort. Both fits returned all 4,000 nonzero effects. Figure S12C reports availability after clumping. The full six-exposure fit returned all six estimates in 3 of 1,000 earlier datasets and 4 of 1,000 confirmation datasets after clumping.

In the earlier strong-LD cohort, the saved joint selection was unavailable or did not match the input for 300 datasets, and selection failed to converge in one. On the original panels, the full fit covered 3,050 of 3,996 available effects (76.3%). On the 2,796 effects available to both fits, it covered 2,136 (76.4%) and the restricted fit covered 2,095 (74.9%). Run `python3 check_earlier.py` on `earlier_coverage.csv` in Data S1 to reproduce the counts and the reasons for unavailable comparisons. These counts describe the saved analyses. A fresh run need not reproduce gaps in the archived selections.

Figure S10 evaluates a joint residual-test region for the entire coefficient vector. With four known causal exposures, estimated invalid variants and reference LD, the region covered the true vector in 1 of 1,000 confirmation datasets. Averaged across coordinates, 90.5% of the projected sets were empty. Figure 4 evaluates intervals for individual effects. Note S12 describes a separate analysis that takes a union over candidate sets of invalid variants.

Raw fitting objects retain warnings, failed identification, nonconvergence, unavailable estimates, unselected exposures and unresolved credible sets.

## Paired comparisons and Data S1

For the nonzero-effect comparisons after clumping, filter [the paired results](../data/reported_metrics/exact_paired_comparisons.csv) to `target=nonzero` and `panel=matched_r2_0.01`. The 14 primary settings are labeled `fresh_independent`. The four-exposure settings are labeled `four_baseline` and `four_high_correlation`. The separate `broader` series includes comparisons based on very few datasets. Check `paired_datasets` and `paired_targets` for each comparison.

The manuscript's Data S1 archive contains the generating coefficients, score centers and interval bounds for 4,000 nonzero effects in 1,000 strong-LD confirmation datasets. Each effect has four intervals. Three share the same score estimate and differ in how they account for uncertainty. The fourth comes from the known exposure set benchmark, labeled “True causal exposures” in the original results.

Extract `Data_S1.zip` and run `python3 paired_coverage.py` with NumPy installed. The script reads `paired_coverage.csv` and recalculates coverage, widths, paired changes and the half-width exchanges from saved intervals. It resamples whole datasets to keep the four effects together. Compare the output with `paired_coverage_results.txt`. Supplemental Note S10.3 describes how the intervals were constructed. The Python script computes these summaries without refitting the models.

To check interval construction on one simulated dataset, run `Rscript --vanilla check_intervals.R` in the extracted Data S1 folder. The script regenerates `confirm_central_gaussian_101` from its published seed and holds the selected direct-effect indices fixed. It checks the four procedures against the saved values for all four nonzero effects (16 centers and 32 bounds). Compare the output with `interval_check.txt`. This conditional check uses base R and runs separately from the 1,000-dataset coverage analysis.

For the separate numerical inversion check in Note S2, run `Rscript --vanilla check_ld.R` with MASS installed and compare the output with `ld_check.txt`.

## Runtime comparison

`config/runtime_pairs.csv` identifies the ten recorded paired inputs and their prepared-input hashes. Both methods receive the same summaries and clumped panel. The native comparator uses BIC without data perturbation. Method order alternates across datasets. Each attempt is retained, including a failure or a return with no coefficients. Compilation and package initialization are excluded from the timed section. The supplied recorded results are unchanged. Running the script creates a separate output directory and new machine-specific timings.
