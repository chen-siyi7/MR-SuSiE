# Study data and input preparation

## Source resources

| Resource | Access |
|---|---|
| Global Lipids Genetics Consortium 2013 | https://csg.sph.umich.edu/willer/public/lipids2013/ |
| CARDIoGRAMplusC4D | https://cardiogramplusc4d.org/data-downloads/ |
| NHLBI GRASP full-results mirror | https://www.nhlbi.nih.gov/grasp/full-results |
| Oxford BIG imaging release | https://open.oxcin.ox.ac.uk/ukbiobank/big40/BIGv2/ |
| Bellenguez et al. Alzheimer disease stage I | https://www.ebi.ac.uk/gwas/studies/GCST90027158 |
| SCALLOP CVD1 | https://doi.org/10.5281/zenodo.2615265 |
| 1000 Genomes Phase 3 reference | https://www.internationalgenome.org/data-portal/data-collection/phase3/ |

Obtain these resources under their source access and reuse conditions. GRASP restricts reposting its catalog or significant subsets and commercial use without permission. Its terms are at https://www.nhlbi.nih.gov/grasp/terms. IGSR reuse information is at https://www.internationalgenome.org/IGSR_disclaimer/.

The public repository contains synthetic examples, simulation plans and derived numerical results. Obtain summary statistics and reference genotypes directly from the providers. The application configuration table records the original input digests. It does not download data or grant redistribution rights.

## From source data to analysis panels

Use the following release identifiers and select a common genome build before joining variants. The scripts start with standardized exports from the providers. Retain one record per variant and trait, resolve multiallelic or duplicate sites and put all allele labels on the same strand. For the Alzheimer disease applications use stage I on GRCh38 and retain the published log-odds estimates and standard errors.

| Study | Exposure release | Outcome | Primary panel |
| --- | --- | --- | --- |
| Lipids | GLGC 2013 joint GWAS and Metabochip, GCST002222, GCST002223 and GCST002216 | CARDIoGRAMplusC4D additive CHD, GCST003116 via GRASP | A004, identity LD. A001 uses empirical LD. |
| Brain volumes | Oxford BIGv2 hippocampus 0019 and 0020, amygdala 0021 and 0022 | [GCST90027158](https://www.ebi.ac.uk/gwas/studies/GCST90027158) | A063, raw LD. A064 and A065 use the larger panel. |
| Proteins | SCALLOP CVD1 discovery, [Zenodo 2615265](https://doi.org/10.5281/zenodo.2615265) | GCST90027158 | A072, ridge-adjusted LD. |

The following demonstration constructs synthetic source tables, verifies allele reversals and exclusions, builds three panels and fits the imaging example. It requires no provider files.

```sh
Rscript --vanilla analysis/panel_example.R --out=results/panel_demo
Rscript --vanilla analysis/run_applications.R --input=results/panel_demo/imaging.rds --n_eff=10000 --me=true --out=results/panel_fit
```

To use your own authorized inputs, prepare the same two CSV tables locally.

1. In the summary table include `variant,trait,effect_allele,other_allele,beta,se`. Name the outcome `outcome` and give each exposure a distinct name. Use per-allele coefficients. Include the exposure association column `p` when available. Otherwise the code uses two-sided normal tests. Include all required exposure rows for the candidate variants, even when their own association is weak.
2. In the reference table include `variant,ref_effect,ref_other` followed by columns named `dose_1`, `dose_2` and so on, one per reference participant. Use complete dosages of the specified reference effect allele. The study used the 503 European participants in 1000 Genomes Phase 3. Supply `chr` and `pos` in base pairs for the optional 10 Mb window. Keep genotypes on your own machine.

The [panel builder](../analysis/build_panel.R) aligns each trait independently to the reference, drops palindromic, incompatible and invariant sites, scales coefficients and standard errors by genotype SD and calculates signed LD. For imaging and proteins, initial pruning ranks variants by their largest absolute exposure Z score and uses raw LD. For lipids, [reconstruct the panel](#lipid-instrument-selection) first. The `--variants` option takes one selected ID per line in analysis order. Further pruning in the application runner uses the working LD.

For example, after standardizing the two provider exports, use these commands for A063. The example assumes the four trait names below. Change them to match your file.

```sh
Rscript --vanilla analysis/build_panel.R --study=imaging --traits=hippo_L,hippo_R,amyg_L,amyg_R --summary=imaging.csv --reference=reference.csv --r2=0.01 --ld=raw --out=application_063.rds
Rscript --vanilla analysis/run_applications.R --input=application_063.rds --n_eff=127660.677263491 --out=results/A063
```

- For imaging use the union at p ≤ 5 × 10⁻⁵. For A064 change the initial threshold to `--r2=0.05`. For A065 use the same variants, `--ld=shrink` and `--n_eff=127660.677263491` to fit the SuSiE-RSS null likelihood. Use `--window_mb=10` for the local pruning sensitivity.
- For proteins use `--study=proteins --r2=0.05 --ld=ridge` and the full comma-separated list of assay names. The filtering steps are described below.

For measurement-error sensitivity, supply `--sigma=FILE` to the builder where applicable. This is a square exposure-error correlation CSV indexed by matching trait names in the first row and column. Use correlations from suitable null variants. The default is the identity matrix used for lipids. Check the retained variants, trait order, allele orientation and LD against the study panel before interpreting any new fit. The preparation examples cannot recover missing historical inputs or guarantee identical panels from a different release.

## Lipid instrument selection

The [reconstruction script](../analysis/select_lipids.py) starts from the three GLGC files, the CHD study and a European LD reference. It needs no archived SNP list. We compared plausible selection settings with two archived analyses, then reran the matching procedure without reading the archived IDs. It recovered all 149 variants in the same order. The original commands were not preserved.

Use Python 3, PLINK 1.90b7.2 and the R environment described in the [README](../README.md). Obtain the following files under the [source terms](#source-resources). In the example, the input directory is outside the checkout.

- GLGC 2013 joint GWAS and Metabochip files `jointGwasMc_LDL.txt`, `jointGwasMc_HDL.txt` and `jointGwasMc_TG.txt`. Gzip copies are accepted.
- CARDIoGRAMplusC4D additive CHD ZIP containing `cad.add.160614.website.txt`. Use the log odds ratio and the double genomic control standard error.
- GRCh37 Phase 3 European PLINK files with 503 people and 8,550,156 variants. The prefix below denotes the EUR files in the [1000 Genomes LD reference distribution documented by the MRC IEU](https://mrcieu.github.io/ieugwasr/articles/local_ld.html). The SHA-256 of the study BIM is `fa1084f8104ea52c24fa71bedca04b28721e0e5519b38d723b65fa68c4b689b5`.

Run from the repository root. Use a new output directory and keep the generated association and genotype files local.

```sh
src=../inputs
out=../lipid_run
python3 analysis/select_lipids.py --glgc "$src" --chd "$src/cad.additive.Oct2015.pub.zip" --ref "$src/1kg.v3/EUR" --plink plink --out "$out" --check-precision
for ld in identity raw
do
  Rscript --vanilla analysis/build_panel.R --study=lipids --traits=LDL,HDL,TG --summary="$out/summary.csv" --reference="$out/reference.csv" --variants="$out/lipids.txt" --ld="$ld" --out="$out/$ld.rds"
  Rscript --vanilla analysis/run_applications.R --input="$out/$ld.rds" --n_eff=162972.6096199235 --me=true --out="$out/fit_$ld"
done
```

The script takes the union of variants with a reported P value ≤ 5 × 10⁻⁸ for at least one lipid. Of 7,887 distinct IDs, 6,308 have complete associations across all four GWAS, matching GRCh37 positions and compatible, nonpalindromic alleles in the reference. CHD associations are required for harmonization. CHD P values do not enter selection.

PLINK clumps by the smallest lipid P value within 10,000 kb at r² = 0.001. The output follows GLGC LDL row order. The builder aligns effects and signed LD to the LDL effect allele and scales by the reference genotype standard deviation. The SHA-256 of the 149 IDs, one per line with LF endings, is `f72db40f6eb7768c4e6265208b13bbb25f9453be4f2bb11055a2bd66d5f5d44a`.

Numerical precision affects the lead variants. In double precision, 25 minimum P values rounded to zero and tied. The optional `--check-precision` run uses the exact decimal ranks of the screened values, encoded as ordered scores below the cutoff. It selected 148 variants, 142 shared with the archived panel. It leaves the standard output unchanged.

A004 uses identity LD and A001 uses empirical signed LD. Figure S13 applies a separate pruning step to the selected panel, ranking by the largest absolute exposure Z score at r² = 0.01 with each working LD matrix. That step retained 149 and 58 variants, respectively.

## Already aligned inputs

Match genome builds and variants before forming the analysis table. Express exposure and outcome effects on the same allele orientation. Exclude incompatible and palindromic variants. Selection and clumping use exposure associations only. Align signed LD to the reference allele, then multiply per-allele effects and standard errors by the reference-genotype SD.

`analysis/prepare_application_input.R` accepts an aligned wide summary CSV and a signed reference-LD CSV. Required columns are `variant`, `effect_allele`, `other_allele`, `reference_effect_allele`, `reference_other_allele`, `reference_sd`, `beta_outcome`, `se_outcome` and `beta_TRAIT`, `se_TRAIT` for each supplied trait. LD row and column names must be variant identifiers. The script excludes incompatible, palindromic and incomplete rows, aligns effect directions and applies reference-SD scaling.

For example:

```sh
Rscript analysis/prepare_application_input.R --summary=aligned_summary.csv --ld=reference_ld.csv --traits=LDL,HDL,TG --n1=100000 --n2=160000 --out=lipids.rds
Rscript analysis/run_applications.R --input=lipids.rds --n_eff=160000 --me=true --out=results/lipids
```

The numbers in this example illustrate the interface. Use the study-specific sample sizes and configurations in `config/application_configurations.csv` for the manuscript analyses.

## Study configurations

The lipid panel contains 149 variants. The imaging panels contain 96 and 330 variants at reference r² thresholds 0.01 and 0.05. The primary imaging/protein outcome is the complete Bellenguez stage-I release on the log-odds scale. Its effective sample size uses the working cohort-information approximation described in the manuscript, approximately 127,661. The listed sample-size sensitivities retain the original summary coefficients and standard errors.

For SCALLOP, we selected variants associated with at least one protein at p ≤ 5 × 10⁻⁸ and clumped them at r² thresholds of 0.01, 0.05, 0.10, 0.20, 0.30 and 0.40.

At the primary threshold of r²=0.05, 69 proteins had at least three instruments each, giving 804 distinct variants. Of these, 352 had complete associations across all 69 proteins. We reapplied the three-instrument rule and removed variants associated only with excluded proteins. The joint analysis retained 336 variants and 53 proteins (A072). At r²=0.01, the joint panel contained 32 variants and 12 proteins (A070).

All 53 marginal UVMR-SuSiE fits in A072 used the same 336 complete variants as the joint model. We excluded incomplete rows without imputation. The [application runner](../R/analysis_helpers.R) constructs each panel once. The [single-exposure step](../R/method_engine.R) selects one protein column and keeps the variant rows. A variant could enter because it was associated with another protein in the panel.

For the matched comparison, we ranked the 336 variants by the largest absolute exposure Z statistic across the 53 proteins and further clumped them to pairwise reference r² ≤ 0.01. All 53 proteins remained in this comparison, with 83 shared variants. A070 instead applies r² = 0.01 during initial panel construction and retains 12 proteins and 32 variants. The LD-aware protein analyses use (R + 0.01 I)/1.01, where R is the sample correlation matrix. This ridge adjustment is separate from clumping.

Table S7B reports the marginal NOME estimates, score intervals and tests for the two proteins that met p < 0.05/53 on the original A072 panel. For MMP-7 and FGF-23, respectively, the p-values were 0.000494 and 0.000773 on the 336-variant panel and 0.687 and 0.164 on the 83-variant panel. Neither met the threshold in the joint analysis.

## Checking and running the study manifest

The [manifest](../config/application_configurations.csv) maps Table S7 entry A063 to `application_063`, and similarly for the other entries. The 76 configurations use 17 distinct input digests. A file can be reused for another row with the same recorded digest. Place one prepared file per group under `data/application_inputs/`, or supply `--input_dir=PATH` to read matching basenames from a private directory. The representative IDs are 001, 004, 062, 063, 064, 065, 066, 067, 068, 069 and 070 through 076.

Check all paths before a full run. A mismatch warning means that the local serialized file differs from the original. Use `--strict=true` to require equality. A newly built panel may differ in serialization even if the numbers agree. The check verifies file presence and digests, not statistical equivalence. A custom manifest can contain just `job_id`, `input_file`, `configuration` and `n_eff`. Leave the sample size blank only for the large-sample sensitivity.

```sh
Rscript analysis/run_applications.R --manifest=config/application_configurations.csv --limit=all --check=true
Rscript analysis/run_applications.R --manifest=config/application_configurations.csv --limit=all --me=true --out=results/applications
```

Primary application estimation uses NOME. The ME option retains the same selected nuisance support and applies the supplied exposure-error covariance. Cross-GWAS exposure/outcome error covariance remains zero. Full-LD and exposure-only-clumped panels are distinct. Findings use p<0.05/M within the eligible exposure panel. Source overlap, selection and repeated sensitivity analyses remain outside that within-panel adjustment.
