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

Figure 4A–B uses the full panels from the strong-LD confirmation cohort. Both fits returned all 4,000 nonzero effects. Figure S10C compares the fraction of planned nonzero effects estimated after clumping in evaluation datasets. Calibration datasets and supplied zeros are excluded. The marginal screens have a different target and are summarized separately. Table S2 shows the counts with and without supplied zeros. The full six-exposure fit returned all six estimates in 3 of 1,000 earlier datasets and 4 of 1,000 confirmation datasets after clumping.

In the earlier strong-LD cohort, the saved joint selection was unavailable or did not match the input for 300 datasets, and selection failed to converge in one. On the original panels, the full fit covered 3,050 of 3,996 available effects (76.3%). On the 2,796 effects available to both fits, it covered 2,136 (76.4%) and the restricted fit covered 2,095 (74.9%). These are counts from archived fits. A fresh run can regenerate the simulated datasets but cannot reproduce missing historical fit objects.

Figure S9 evaluates a joint residual-test region for the entire coefficient vector. With four known causal exposures, estimated invalid variants and reference LD, the region covered the true vector in 1 of 1,000 confirmation datasets. Averaged across coordinates, 90.5% of the projected sets were empty. Figure 4 evaluates intervals for individual effects. Note S12 describes a separate analysis that takes a union over candidate sets of invalid variants.

Raw fitting objects retain warnings, failed identification, nonconvergence, unavailable estimates, unselected exposures and unresolved credible sets.

## Paired comparisons

For the nonzero-effect comparisons after clumping, filter [the paired results](../data/reported_metrics/exact_paired_comparisons.csv) to `target=nonzero` and `panel=matched_r2_0.01`. The 14 primary settings are labeled `fresh_independent`. The four-exposure settings are labeled `four_baseline` and `four_high_correlation`. The separate `broader` series includes comparisons based on very few datasets. Check `paired_datasets` and `paired_targets` for each comparison.

## Strong-LD replication

Run the following command at the root of the checkout. Each output directory must be empty. Use `--limit=1` for a small test in a different directory.

```sh
Rscript --vanilla analysis/strong_ld.R --limit=all --out=results/strong_ld
```

The script reads two sets of 1,000 evaluation seeds from the [simulation plan](../config/simulation_evaluation_plan.csv). It regenerates the exposures, outcomes and independent LD panels, then reruns joint selection. Calibration and outcome-reuse jobs are excluded.

- **Figure 4A–B and Note S10.3.** The interval table contains one row per dataset, nonzero exposure and procedure. The analytic, reference-adjusted and jackknife intervals share a score center. The restricted fit keeps the same selected direct effects and uses the known exposure set. The original results call this benchmark “True causal exposures.” Table S1 and the figures use “Known exposure set.”
- **Table S2.** The clumping table records the retained count, fit status, availability and nonzero-effect MSE of the six-exposure fit in each cohort. Read failures as missing estimates. Zeros supplied to the known-set benchmark are separate from fitted coefficients.
- **Note S2.** The inversion table gives the smallest-to-largest singular value ratio, number of discarded directions and relative difference between inverses for each new panel. The final two-by-two example deliberately crosses the numerical cutoff.

In these Gaussian simulations the standard errors are constant over variants. With selected LD columns indexed by S, residual precision equals the inverse LD matrix minus the inverse of its S-by-S block embedded at those indices. The script differentiates this expression at fixed support and accounts for normalization to correlation. The jackknife deletes one whitened residual contrast at a time and adds the same reference variance. These calculations apply to the homogeneous simulation design.

To repeat the paired Monte Carlo interval, run this block from the repository root with Python 3 and NumPy. Sort dataset IDs before drawing 10,000 bootstrap samples. Each draw keeps the four effects in a dataset together.

```python
import csv
import numpy as np

hits = {}
with open("results/strong_ld/intervals.csv", newline="") as records:
    for row in csv.DictReader(records):
        key = (row["dataset"], int(row["exposure"]))
        methods = hits.setdefault(key, {})
        assert row["method"] not in methods
        methods[row["method"]] = int(row["covered"] == "TRUE")

assert len(hits) == 4000 and all(len(row) == 4 for row in hits.values())
ids = sorted({name for name, exposure in hits})
assert len(ids) == 1000
delta = np.array([[hits[name, j]["jackknife"] - hits[name, j]["reference"]
                   for j in range(1, 5)] for name in ids])
by_dataset = delta.mean(axis=1)
draw = np.random.default_rng(169).integers(1000, size=(10000, 1000))
print("Gained and lost", (delta == 1).sum(), (delta == -1).sum())
print("Change in percentage points", 100 * by_dataset.mean())
print("95% Monte Carlo interval", 100 * np.quantile(by_dataset[draw].mean(axis=1), [.025, .975]))
```

The reported gain is 163 effects out of 4,000 (177 gained and 14 lost). The jackknife widens the intervals. The comparison concerns the three interval calculations within the same model. Numerical tolerances, package versions and machine arithmetic can affect nearly singular fits.

## Runtime comparison

`config/runtime_pairs.csv` identifies the ten recorded paired inputs and their prepared-input hashes. Both methods receive the same summaries and clumped panel. The native comparator uses BIC without data perturbation. Method order alternates across datasets. Each attempt is retained, including a failure or a return with no coefficients. Compilation and package initialization are excluded from the timed section. The supplied recorded results are unchanged. Running the script creates a separate output directory and new machine-specific timings.
