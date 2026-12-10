# TARQET reproducibility materials

The package includes the calculation code for main Figure 1 and Tables 1-3. **Those results cannot be regenerated from the package alone. Confidentiality and data-sharing agreements restrict access to the original clinical data, so exact clinical results require authorized access.** Table S.1 also requires the restricted encounter cohort. Figures 2 and 3 use values embedded in the plotting scripts. Figure 4 and Figures S.1-S.3 can be plotted from supplied RDS files. The Table S.2 inference simulation generates its own data and includes its data generator, matcher, multi-source fitter and interval procedures.

This README describes the accompanying local release. [Anonymous review repository](https://anonymous.4open.science/r/review-materials-7F3C/)

## Software and first steps

The current reproducibility environment uses **R 4.5.2 (64-bit Windows)**. The scripts use the following contributed packages directly.

| Package | Version | Package | Version |
|---|---|---|---|
| MASS | 7.3-65 | quantreg | 6.1 |
| rqPen | 4.2 | ggplot2 | 4.0.4 |
| dplyr | 1.2.1 | tidyr | 1.3.2 |
| patchwork | 1.3.2 | readr | 2.2.0 |
| forcats | 1.0.1 | moments | 0.14.1 |
| knitr | 1.52 | | |

[software-versions.csv](software-versions.csv) records the release environment, including SparseM 1.84-2 (required by quantreg), R-supplied packages and transitive dependencies. From the extracted package root, run `Rscript scripts/install_dependencies.R` to install missing direct packages and their required dependencies. The installer uses the versions available to the reader from CRAN. To match this release exactly, use the recorded versions, including archived CRAN versions if necessary.

## Main manuscript

Scripts in the following table are in `figures_and_tables/`. After installing dependencies, start a fresh R session in that directory for each analysis. Set the cohort path only for the restricted analyses. Paths in `source()` are relative to the working directory.

| Display | Entry point, inputs and packages | Computation and expected output |
|---|---|---|
| Figure 1 | `Figure1.R`, restricted site and charge columns; readr, dplyr, ggplot2 | Site-specific charge density panels, 90th percentiles and counts strictly above them; writes `density_by_hospital_with_counts.pdf`. |
| Figure 2 | `Figure2.R`, 40 embedded empirical proportions; ggplot2 | Five fitted-quantile bins × two outcome scales × four sites, displayed against 0.10. Returns a faceted plot. For underlying estimates, `diagnose_qr` in `Table1-2.R` calculates the bin probabilities from the clinical cohort. |
| Figure 3 | `Figure3.R`, three embedded 30-point loss profiles and three selected quantiles; ggplot2, dplyr | Returns three panels over 0.01-0.30, marking 0.19, 0.06 and 0.07. With restricted inputs, `Table3.R` calls `quantile_match_step` over 0.01-0.50. The three returned `losses_table` objects contain `tau` and `loss`; `tau_hat` is the selected grid point. The plotting script uses its own supplied values. |
| Figure 4 | `Figure4.R` and `checkloss_results{10,15,20}.rds` in the same directory; ggplot2, tidyr, dplyr | Combines 100 rows × ten method losses per target quantile. Shows seven methods across three panels. The clinical validation block of `Table3.R` generates split losses. See the two qualifications below. |
| Table 1 | `Table1-2.R`, restricted cohort; readr, dplyr, forcats, rqPen, moments, knitr | Site design and transformation, then `summary_outcome` and `table_outcome`. Mean, SD, IQR and skewness use positive log(1 + charge). The excess-kurtosis expression back-transforms to charge before subtracting 3. The original cohort and Table 1 calculation output are unavailable for checking the scale of the printed kurtosis values. |
| Table 2 | `Table1-2.R`, same clinical design; above packages plus quantreg | Fits target quantile 0.10 separately on negative charge and negative log(1 + charge). `figure2_bins` holds the site/scale/bin estimates; `table2` reports the mean absolute deviation from 0.10 over the five bins. This final grouping was reconstructed from the Figure 2 averaging expression and uses unrounded estimates. |
| Table 3 and Section 4.4 | `Table3.R`, restricted cohort; readr, dplyr, forcats, quantreg, rqPen and MASS in method sources | Builds site design matrices; matches three sources; fits target-only, unmatched and matched models; performs target inference. `comp_slopes` includes the intercept, estimates and SEs. `table3` applies the published significance thresholds. The reconstructed Section 4.4 block uses the fitted covariance for the telemedicine-plus-interaction contrast and back-transforms the two age-40 mental-health reference profiles. |

For Figures 2-4 the last expression is the assembled ggplot. For example, from `figures_and_tables/`:

```r
p <- source("Figure2.R", encoding = "UTF-8")$value
ggplot2::ggsave("Figure_ECP.pdf", plot = p)
```

Use `Figure3.R` / `Figure_check_loss.pdf` or `Figure4.R` / `Figure4.pdf` for the other plots. The manuscript source package contains the submitted PDF graphics. These example exports use the reader's graphics settings.

**Clinical validation.** The default Table 3 target quantile is 0.10. For the separate Figure 4 loss calculations, use a fresh session for each of 0.10, 0.15 and 0.20 with `Sys.setenv(TARQET_TARGET_TAU = "0.15")` (substitute the desired value), then `source("Table3.R")`. Matching returns a profile per source. The full-cohort matched and unmatched fits use seed 1, five-fold penalty selection and bandwidths 0.01 and automatic, respectively. At each quantile the driver uses the same 100 split seeds, with `floor(0.8*n)` training observations and seeds `123+i` for split i and `2+i` before transfer fitting. It writes ten-column RDS files into `clinical_output/`, preserving the supplied files used for plotting.

In the supplied validation block, `taustars` still holds three copies of the target quantile from the unmatched fit. The fits labelled matched and unmatched use repeated penalty candidates of 0.001 and 0.045, respectively, with five folds. The leave-one-source-out fits also retain target levels. The plotting script separately adds 0.001 to the three leave-one-source-out loss columns at 0.10. The archived loss files contain the loss values without the generating settings or a rationale for the plotting offset. The full-cohort Table 3 matched fit uses the three estimated levels.

## Clinical inputs and synthetic examples

The expected CSV has one row per eligible outpatient encounter. The study covers January-April 2024, excludes inpatient and emergency visits and restricts both modalities to the ten most frequent telemedicine diagnosis categories. Billing linkage spans seven days before through 30 days after the index encounter; index professional and facility fees are excluded. Source billing extracts, linkage code and private site mappings are outside the package. Requests for access may be forwarded to the corresponding author through the editorial office; institutional and data-use approvals apply.

Set `TARQET_COHORT_CSV` to the authorized `cohort1.csv` path. `scripts/read_review_cohort.R` expects `Hospital_Name` values `Hospital 1` through `Hospital 4` (1 is target). For local codes, set `TARQET_HOSPITAL_1` through `TARQET_HOSPITAL_4` privately. Set `TARQET_PORTAL_COLUMN` if the input portal column has a different name. Figure 1 also needs numeric `included_charges_30d`. Tables 1-3 additionally require `tele_flag`, `AGE_ENC`, `Gender`, `Race_Ethnicity`, `Marital_Status_new`, `Primary_Insurance_cat`, `patient_portal_activated`, `income_cat`, `CCI_cat`, `distance_cat` and `CCSR`. Table S.1 uses site and these baseline fields before charge filtering.

The main table scripts retain charges above −1 and model −log(1 + charge). They code categorical predictors using pooled modal reference levels, combine design columns for MBD002, MBD005 and MBD014 into a mental-health indicator, and form a visit-modality interaction. They remove design columns matching `CCI_cat1.2`. Input to fitting is an n-site by p numeric matrix without an intercept and a response vector of length n-site. All sites need complete covariates and the same ordered predictors. For authorized data, run `source("Figure1.R")`, `source("Table1-2.R")`, `source("Table3.R")` or `source("TableS1.R")` from `figures_and_tables/`.

For a shareable clinical-input example, start a fresh R session in `figures_and_tables/`, set `Sys.setenv(TARQET_COHORT_CSV = "../data/synthetic_cohort_example.csv")` and source the desired Figure 1 or table script as described above. Use the default numbered sites and portal column. The facsimile has 2,000 existing synthetic records per site and the same 13 input columns expected by the clinical entry points. It illustrates the workflow. The published clinical figures, coefficients and counts require authorized access to the original encounter data. See `data/README.md` for the example-only category coding.

The four `data/synthetic_hospital*.rds` files have 20 already-encoded fields, including charge. They do not use the clinical CSV schema. See `data/README.md` for names, storage types and row counts. From the root, `Rscript scripts/synthetic_example.R` demonstrates matching, a multi-source fit and Wald inference using the stored synthetic response and the 19 encoded predictors. Its output is three selected levels and a coefficient table. This example does not estimate a published clinical result.

## Supplementary material

| Display | Entry point and input | Computation and expected output |
|---|---|---|
| Figure S.1 | `simulation/plot_simulation.R`, `results/res_homog_sd_grid.rds`; model driver `simulation_homo.R` | Group by method, error family and slope perturbation SD; plot object `p1` shows the estimation and prediction metrics in separate rows. Archived `results/Figure1.pdf`. |
| Figure S.2 | Same script and driver, `results/res_homog_M.rds` | Object `p2` shows the same metrics by source count and error family. Both homogeneous grids must be present to source the whole script. Archived `results/Figure2.pdf`. |
| Figure S.3 | `simulation/plot_simulation_hetero.R`, `results/res_hetero_g.rds` and `results/res_hetero_M.rds`; driver `simulation_hetero.R` | Group by target scale (left panels) and source count (right panels). Assemble `p1_clean` and `p2_rightlabel` with patchwork into `combined_plot`. Archived `results/Figure3.pdf`. |
| Table S.1 | `figures_and_tables/TableS1.R`, eligible restricted cohort; readr | Reconstructed from the published rows and the clinical fields. Returns `table_s1` with age mean (sample SD), category counts and percentages using within-column encounter totals, four sites and overall. Keeps the input category labels and folds CCI at 3. Requires complete baseline fields and study-defined category coding. The displayed site telemedicine counts sum to 29,188 versus the reported overall 29,118. Resolving the 70-encounter difference requires the original cohort or a production tabulation. |
| Table S.2 | `figures_and_tables/simulation_inference.R`; generated samples, no hospital files; MASS, quantreg, ggplot2, dplyr, tidyr | Generates both designs, fits target-only and transfer models, forms direct target and Wald transfer intervals, averages coverage and width over the 20 slopes within each replication, then across replications. Prints two panel summaries and `table_s2` arranged in manuscript column order. |

**Recommended commands from the extracted root**

```text
Rscript run.R plots
Rscript run.R data
Rscript run.R homogeneous
Rscript run.R heterogeneous
```

The first command reads all four archived grids and writes `output/figures/homogeneous_heterogeneity.pdf`, `homogeneous_sources.pdf` and `heteroscedastic.pdf`. The second describes the synthetic objects. The last two are independent full simulation jobs writing two grids each to separate subdirectories of `output/`. For plots from fresh results, place all four grids in one directory and use `Rscript run.R plots path/to/grids`. `Rscript run.R check` is an optional reader-side file and environment check.

For Table S.2, change to `figures_and_tables/` and run `Rscript simulation_inference.R`. The driver sources `../simulation/inference_fast.R`, `transfer_quantile_multi.R`, `simulate_data_inference.R` and `matching_quantile.R` from the simulation directory. `gen_homogeneous` and `gen_hetero` generate 150 target observations, 300 per source, three sources and 20 slopes at target quantile 0.10. `quantile_match_step` selects source levels on the 0.01-0.99 grid. `atrans_qr_full_multi` fits the weighted pooled model and performs an active-set target correction; `atrans_qr_inference` returns Wald estimates and SEs. `atrans_qr_bootstrap` implements the optional multiplier procedure in Algorithm S.1. The table uses Wald transfer intervals. `B_boot` counts bootstrap draws independently of simulation replications.

The homogeneous Table S.2 settings are shift SDs 0, 0.05, 0.10, 0.15 and 0.20 for normal, uniform and Laplace source errors. Heteroscedastic settings use normal errors, target scales 0.8-1.2 and three source scales of 0.5, zero misalignment and supplied generator matching levels of 0.9. The seeds are `seed + 100000*g + r` for grid index g and replicate r, with base seeds 1 and 2 respectively. Both packaged calls specify **500 replications per setting** for the final design. All 20 displayed rows are identical to the earlier supplement, which reports **100 replications per setting**. The earlier inference driver also specifies 100 in both calls. No saved 500-replication inference panel accompanies the release. The four figure grids are separate experiments.

**Figure simulation sources and settings.** The drivers use their corresponding `simulate_data_homo.R` or `simulate_data_heter.R`, `helpers_all.R`, `matching_quantile.R`, `QRTL_fast.R` and `inference_fast.R`. The companion `helpers.R` contains additional metric and interval utilities. The simulations use MASS and quantreg, and the fast refit uses rqPen. The plots use ggplot2, dplyr and tidyr, plus patchwork for S.3. All four figure-grid study calls specify 500 replications. The homogeneous driver uses seed offsets based on replication and shift SD; the heteroscedastic driver uses seed plus replication. Both use a separate seed offset of 999 in the replication loop.

For Figures S.1-S.3 the drivers specify 2,000 target observations (1,600 training, 400 test), 6,000 per source, 20 predictors and target quantile 0.10. The archived homogeneous source-count grid fixes slope perturbation SD at 0.05. The heteroscedastic driver specifies source scales (2.5, 3, 3) for the target-scale grid and Uniform(2.5, 3) draws for the source-count grid. The plots label mean Euclidean coefficient error divided by sqrt(10) as MSE and mean held-out check loss divided by the fourth root of 10 as Predict Loss. Coefficient error includes the intercept and 20 slopes. The figure drivers use four leading baseline slopes of 1, compare target-only, benchmark, matched and unmatched fits, search 0.01 to 0.99 for source levels, and use five-fold target penalty selection. The heteroscedastic figure generator scales errors by gamma times the first covariate and includes a normal-quantile intercept in its reference vector even though the generated model has zero conditional intercept. The homogeneous uniform-source benchmark uses a normal CDF. The Table S.2 driver instead uses four leading baseline slopes of 2, direct target intervals (nid in the homogeneous and ker in the heteroscedastic design), Wald transfer intervals and an unpenalized pooled fit followed by a target-only active-set correction. Each archived figure grid has exactly 500 rows per setting and method. The grid columns identify the displayed design axes, target quantile, source count, error family and method. Sample sizes, source scales and generator versions are documented here from the driver calls. The archived rows do not record the sample sizes, source scales or generator versions.

## File integrity

`MANIFEST.csv` gives the path, byte count, MD5 and SHA-256 for every distributed file except the manifest itself. The release contains no standalone license.
