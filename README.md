# Reconstructing-East-Asian-Data-Assimilation

This repository contains the code and prepared data used to reproduce the computational results in the paper:

> **Reconstructing East Asian Temperatures from 1368 to 1911 Using Historical Documents, Climate Models, and Data Assimilation**  
> Eric Sun, Kuan-Hui Elaine Lin, Wan-Ling Tseng, Pao K. Wang, and Hsin-Cheng Huang  
> [arXiv preprint](https://arxiv.org/abs/2410.21790)

The repository includes implementations of:

- interval-censored kriging for the REACHES documentary temperature index;
- uncertainty-aware quantile mapping;
- ridge-penalized nonstationary AR(1) estimation;
- Kalman filtering and Rauch–Tung–Striebel smoothing;
- functional clustering and spatial regionalization;
- documentary-coverage and historical-population analysis; and
- held-out interval-compatibility validation.

The workflow generates the computational main-text figures (Figures 2–10), Tables 2–3, Supplementary Figures S1–S9 and the associated numerical results. Figure 1 and Table 1 are explanatory; Supplementary Table S1 describes the functional comparison design. Figure 4 contains only panels (a) and (b).

## Repository Organization

```text
.
├── Code/                       Analysis and figure-generation scripts
├── Data/                       Input data and documented prepared datasets
├── Figure/                     Reference copies of Figures 2–10 and Figures S1–S9
├── Table/                      Reference CSVs for Tables 2–3 and Tables S2–S10
├── Result/                     Archived primary, sensitivity, and comparison results
├── renv/                       Project environment infrastructure
├── reproducibility_records/    Archived execution records
│   ├── run_manifest.csv        Automatically generated 48-step execution record
│   └── legacy_2026-07/          Historical single-version manifest
├── .gitignore                  Files and directories excluded from version control
├── .Rprofile                   Activates renv for interactive R sessions
├── CITATION.cff                Software citation metadata
├── LICENSE                     MIT License for repository code
├── README.md                   Project overview and reproduction instructions
├── output_manifest.csv         Mapping from manuscript items to code and outputs
├── renv.lock                   Locked R package environment
└── run_all.R                   Master reproducibility workflow
```

The `Output/` directory is generated locally by the workflow and is excluded from version control. It does not need to exist before the analysis is run.

Detailed descriptions of the main reproduction scripts are in
[Code/README.md](Code/README.md). Optional numerical validation and input diagnostics
are documented separately in
[Code/SupportingAnalyses/README.md](Code/SupportingAnalyses/README.md).
The **required** Original-input five-block measurement-variance CV
estimator is located in [Code/cv_observation_variance.R](Code/cv_observation_variance.R)
and is automatically run by the main reproducibility controller.

Descriptions, provenance, formats, and usage instructions for the input data are provided in:

```text
Data/README.md
```

Variable-level documentation for the input data, generated intermediate products, validation outputs, and manuscript tables is provided in:

```text
Data/data_dictionary.csv
```

The `Figure/` directory contains reference copies of the manuscript and supplementary figures so that the reported figures can be viewed without first running the computational workflow.

After executing `run_all.R --all`, figures, tables, intermediates and logs are kept separately under `Output/Reconstructions/inferred-zero/Output/` and `Output/Reconstructions/original/Output/`. The LME and prior are prepared once under `Output/Reconstructions/shared/`.

The regenerated figures under `Output/` can be compared with the corresponding reference figures under `Figure/`.

## Software Environment

The statistical analysis is implemented in R. Supplementary Figure S9 uses Python and pdfLaTeX/TikZ. The December 2026 verification used R 4.3.1, Python 3.9.6 and TeX Live 2025 (pdfTeX 1.40.28) on macOS 15.3 (x86_64). See [Reproducibility Status](#reproducibility-status).

The package versions used by the project are recorded in:

```text
renv.lock
```

From the repository root, install `renv` when necessary:

```bash
Rscript -e 'install.packages("renv", repos = "https://cloud.r-project.org")'
```

Restore the project-specific R environment with:

```bash
Rscript -e 'renv::restore(prompt = FALSE)'
```

Figure S9 requires Python 3 and pdfLaTeX with the standalone, TikZ and Latin Modern packages. No third-party Python packages are needed to redraw the archived reliability bins. Optional recomputation requires additional Python packages. See the [Figure S9 script documentation](Code/README.md#supplementaryfigures9py).


The lockfile retains the R package versions used in the verification and now
explicitly includes `rnaturalearthdata` 1.0.0.9000, which the initial Figure 6
run installed automatically. It is pinned to the upstream GitHub source
commit `ff4d891f74265473ae2c936dcfeb0c9afeac6631` identified by the rOpenSci
package metadata. The published source package build may differ in
archive metadata from the tarball downloaded during the test. No other
package records were changed. The December 4, 2026 historical fresh checkout successfully
completed the full workflow with a consistent renv environment on the
author's machine; a cache-free installation on another machine was not
tested. On a new installation, run
`renv::restore(prompt = FALSE)` and `renv::status()` before analysis.
The lockfile is part of the shared-workspace fingerprint; changing it
can invalidate an existing shared manifest. Do not edit historical
fingerprints to force reuse.

The root `.Rprofile` activates the local `renv` environment for interactive R sessions started from the repository root.

The R version, operating system, and loaded package versions can be inspected using:

```r
sessionInfo()
```

## Versioned manuscript reconstruction (primary and sensitivity)

Use the repository-root dual-version `run_all.R` controller for
manuscript reproduction, rather than two sequential unversioned runs. The **primary**
reconstruction includes the documented site-years with inferred zero
temperature indices; **Original** uses only the recorded temperature
indices and serves as the sensitivity reference. Inferred zeros are
distinguished from observed temperature categories in the input
provenance and descriptive maps.

From the repository root of the desired version-specific release (v2.0.6 for the revised manuscript):

~~~bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all
~~~

This executes the shared 13-member LME annual preparation, WorldClim
bias correction and `Prior.R` **once**. Both documentary-input
workspaces then reuse the exact same prepared LME and prior files
while separately recalibrating REACHES, recomputing complete spatial
kriging, and regenerating Figures 2–10, Supplementary Figures S1–S5,
associated tables, diagnostics and Kalman posteriors. The controller then produces the paired-comparison Figures S6–S8 and renders Figure S9 once from the archived temperature-only reliability bins.

Outputs are **physically separate, including intermediate data**:

~~~text
Output/Reconstructions/
  shared/Output/Intermediate/LME/              one common LME
  shared/Output/Intermediate/Prior/            one common prior
  inferred-zero/Output/Figure2/ ... Figure10/   PRIMARY
  inferred-zero/Output/Supplementary/           PRIMARY
  inferred-zero/Output/Intermediate/            PRIMARY
  inferred-zero/Output/Logs/                    PRIMARY
  original/Output/Figure2/ ... Figure10/        SENSITIVITY
  original/Output/Supplementary/                SENSITIVITY
  original/Output/Intermediate/                 SENSITIVITY
  original/Output/Logs/                         SENSITIVITY
  Comparison/city/
  Comparison/grid/
~~~

The controller isolates each run in a project workspace. Source inputs
are linked read-only by convention and generated results remain under
Output/. The analysis never falls back to archived kriging, assimilation
or prior parameter snapshots. `Data/par/` contains the nine verified December 13–14, 2026 prior CSVs, unchanged in v2.0.4–v2.0.6. The explicit plot-only archived-input mode of `Code/Figure9abc.R` can read them without refitting; the default workflow does not use them as fallback inputs.
The two versions use the original measurement projection, the
same Monte Carlo settings and a **common fixed extra observation
variance** from the Original blocked-CV fit. In full mode, `run_all.R`
automatically estimates this value (or reuses a fingerprint-verified
fit) after preparing the shared LME/prior. No separate CV step is
required. The fit is saved in
`Output/Reconstructions/original/Output/Intermediate/ObservationVariance/original/selected_u.csv`.
A nonnegative `--u=VALUE` may be supplied for deliberately justified
sensitivity runs, bypassing the CV fit.
This isolates the effect of the inferred-zero input; the Original
fit is not misrepresented as an independently fitted Augmented u.
The one-time LME/prior source files are fingerprinted to prevent
accidental reuse after the corresponding inputs or code change.

To perform stages separately:

~~~bash
Rscript --vanilla run_all.R --prepare-shared
Rscript --vanilla run_all.R --variant=inferred-zero
Rscript --vanilla run_all.R --variant=original
Rscript --vanilla run_all.R --compare-only
~~~

Set `REPRODUCTION_MODE=full` for manuscript results; smoke mode is only
a pipeline test (using `u=0` by default rather than full CV) and must not
be used for manuscript figures. Use `--rebuild-shared` deliberately if
the independent LME/prior inputs or code change, and then rerun *both*
documentary versions. By default, rerunning `--all` replaces the previous
`original` and `inferred-zero` generated outputs and their snapshots,
then refreshes `Comparison/`. The shared LME/Prior are **not** deleted or
recalculated when their fingerprints match. The Original-input CV results
are retained and reused if their source/method fingerprints still match.

The coverage/population and interval-compatibility diagnostics still
describe recorded REACHES temperature events; inferred-zero site-years
should not be misinterpreted as directly observed temperature events.
The supplementary spatial comparison aligns geographic locations
even when Figure 6 cluster memberships change between versions.

The repository-root `run_all.R` is now the **versioned controller**:
running it with no arguments (or with `--all`) launches both documentary
input versions. For legacy *individual-step* runs only, the
`run_all.R --only=<step>` interface is still available; those steps
write to root-level `Output/` locations and do **not** create separate
versioned results. Use `run_all.R --all` for the complete comparison.

## Reproducing the Complete Analysis

All commands should be executed from the repository root, which contains:

```text
run_all.R
Code/
Data/
renv.lock
```

Run the complete manuscript workflow with:

```bash
REPRODUCTION_MODE=full \
Rscript --vanilla run_all.R --all
```

Full mode uses the complete penalty-parameter search grid used for the manuscript analysis.

The workflow:

1. checks the required input files;
2. executes each analysis script in a separate R session;
3. stops immediately when a step fails;
4. checks that key output files were generated;
5. records the execution time and status of each step; and
6. stores individual log files for all workflow stages.

Execution logs for the completed two-version run are saved under:

```text
Output/Reconstructions/<version>/Output/Logs/
```

The current per-version execution record is written to:

```text
Output/Reconstructions/<version>/Output/Logs/run_manifest.csv
```

Here `<version>` is `inferred-zero` or `original`. The shared worker's manifest is overwritten for each separately invoked preparation step, so its individual logs are also needed to document the shared stages.

Prior CV saves a checkpoint after each completed lambda combination and
after each city's final fits. If shared preparation is interrupted, rerun
the same command without `--rebuild-shared` to resume compatible
checkpoints. See [Code/README.md](Code/README.md) for details.

During a fresh shared-prior fit, `Prior.R` reports its CV parameter
combinations live in the terminal while preserving a copy in
`Output/Reconstructions/shared/Output/Logs/*_prior.log`. If the
previously generated shared prior is verified and reused, this costly
step is skipped.

This file reports:

- workflow step;
- generating script;
- start and end times;
- elapsed execution time;
- exit status;
- success status;
- missing expected outputs; and
- corresponding log file.


### Complete workflow timing

The versioned controller also writes a consolidated step-level record to
`Output/Reconstructions/run_manifest.csv` and a wall-clock summary to
`Output/Reconstructions/run_summary.csv`. The consolidated manifest captures
the three shared workers, blocked CV, both version workers, four snapshot
steps, two comparisons, and Figure S9. Each shared worker record is collected
before it can be overwritten. Reused stages are explicitly marked and are not
assigned a new computation duration. Worker manifests and logs remain in their
original workspaces. The records are updated as stages finish; the summary
identifies an unsuccessful or interrupted execution rather than implying success.
A first full run in a fresh checkout is recommended for a complete measured
record. Do not use smoke-mode timings as manuscript timings.

## Optional Smoke Test

A faster smoke-test mode is available for checking whether the complete software workflow executes successfully:

```bash
REPRODUCTION_MODE=smoke \
Rscript --vanilla run_all.R --all
```

Smoke mode uses a reduced penalty-parameter search grid in `Prior.R` to shorten execution time.

Smoke mode is intended only for software and workflow testing.

The shared LME/prior may be reused across full and smoke modes when
its input files, code, and output hashes match. Switching modes does **not**
recompute an existing Prior or rerun its penalty search. To test the
smoke-specific Prior search independently, use a separate workspace.
Do not use smoke-mode reconstructions as manuscript results.

**Smoke-mode results should not be used as the reproduced manuscript results. All manuscript results must be generated using `REPRODUCTION_MODE=full`.**

## Running Individual Workflow Steps

Individual stages can be tested separately using the `--only` argument.

For example:

```bash
Rscript --vanilla run_all.R --only=figure2
```

```bash
Rscript --vanilla run_all.R --only=calibration
```

```bash
Rscript --vanilla run_all.R --only=kriging
```

```bash
Rscript --vanilla run_all.R --only=prior
```

```bash
Rscript --vanilla run_all.R --only=figure9d
```

Available legacy individual-stage identifiers are defined in the
`workflow` object in:

```text
Code/Workflow/run_single_version.R
```

These `--only=<step>` invocations are legacy single-stage runs and write
to root-level `Output/`; they do not regenerate separate primary and
sensitivity reconstructions.

## LME Input Boundary

The distributed reproducibility workflow begins with the 13 prepared, gzip-compressed Last Millennium Ensemble member files:

```text
Data/LME data/a1.csv.gz
Data/LME data/a2.csv.gz
Data/LME data/a3.csv.gz
Data/LME data/a4.csv.gz
Data/LME data/a5.csv.gz
Data/LME data/a6.csv.gz
Data/LME data/a7.csv.gz
Data/LME data/a8.csv.gz
Data/LME data/a9.csv.gz
Data/LME data/a10.csv.gz
Data/LME data/a11.csv.gz
Data/LME data/a12.csv.gz
Data/LME data/a13.csv.gz
```

These files are the inputs to:

```text
Code/DataPreparation/prepare_lme_annual.R
```

The optional script:

```text
Data/Get_data/GetLME.R
```

documents the upstream conversion from the original NetCDF files to the prepared member-level CSV files.

The original NetCDF files are not redistributed in this repository because of their size. Consequently, `Data/Get_data/GetLME.R` is not called by the default `run_all.R` workflow.

The data documentation describes:

- the original LME data source;
- expected NetCDF filenames;
- ensemble-member structure;
- temperature variable;
- temporal coverage;
- spatial coordinates;
- monthly-to-annual conversion; and
- conversion from Kelvin to degrees Celsius.

## Generated Outputs

The default versioned workflow stores outputs under:

```text
Output/Reconstructions/shared/Output/
Output/Reconstructions/inferred-zero/Output/
Output/Reconstructions/original/Output/
Output/Reconstructions/Comparison/
```

Each documentary-input version contains these output directories
(relative to its own `Output/` folder):

```text
Output/Figure2/
Output/Figure3/
Output/Figure4/
Output/Figure5/
Output/Figure6/
Output/Figure7-8/
Output/Figure9/
Output/Figure10/
Output/Supplementary/
Output/Tables/
Output/Validation/
Output/Intermediate/
Output/Logs/
```

The file:

```text
output_manifest.csv
```

maps each manuscript or supplementary figure, table, and essential intermediate product to:

- its generating script;
- its primary inputs;
- its output files;
- its workflow step;
- its output type;
- whether it is required for the manuscript;
- whether successful generation is documented; and
- whether it was compared against the revised manuscript.

In the output manifest, `<version>` denotes either `original` or `inferred-zero`; explicit paths are used for shared preparation, the primary-only Table 2, CV, comparisons and Figure S9. A `no` verification flag means that a complete check was not documented, not that the workflow failed.

## Main and Supplementary Figures

The provided scripts generate:

- Figures 2–10 in the main manuscript;
- Figures S1–S9 in the Supplementary Material (S6–S8 are paired comparisons; S9 is the temperature-only reliability diagram);
- city-specific assimilation diagnostics;
- validation summaries;
- documentary-coverage and population-model tables; and
- intermediate products required to reproduce the final analyses.

Figure 6 selects the number of functional clusters **K** by BIC separately for each documentary-input version. K may differ between the inferred-zero primary reconstruction and the Original sensitivity reconstruction. Figure S1 reuses the corresponding Figure 6 assignments and automatically creates **3K** functional-boxplot panels (REACHES, LME, and posterior), rather than assuming four clusters. The current manuscript uses six primary inferred-zero clusters; the temperature-only sensitivity analysis has seven clusters. Report the selected K for each version.

### Figure S9: Reliability of held-out documentary reports

Figure S9 uses the original Python/TikZ generator in `Code/Supplementary/FigureS9.py`.
The full controller redraws it once from the archived temperature-only reliability bins.
See [Code/README.md](Code/README.md#supplementaryfigures9py) for standalone rendering and optional recomputation instructions.

## City-Specific Spatial Locations

The city-specific REACHES and LME analyses use the same nominal GHCN station coordinates:

| City | Station ID | Longitude | Latitude | First complete year | Complete years through 1911 |
|---|---|---:|---:|---:|---:|
| Beijing | CHM00054511 | 116.283 | 39.933 | 1841 | 47 |
| Shanghai | CHM00058367 | 121.433 | 31.167 | 1847 | 58 |
| Hong Kong Observatory | CHM00045005 | 114.167 | 22.300 | 1853 | 47 |

Figure 10 and Figure S3 use the shared station configuration and complete-year TAVG extraction in `Code/DataPreparation/station_config.R`. There are 30 common complete years.

REACHES predictions are kriged directly at these coordinates.

The LME temperature fields are spatially interpolated to the same nominal coordinates.

The use of common nominal coordinates ensures that the city-specific REACHES, LME, assimilation, and GHCN validation series are evaluated at consistent locations.

## Manuscript Tables

The [`Table/`](Table/) directory provides reference CSVs for all eleven
computational tables, organized by their manuscript and supplementary
table numbers. Table 1 and Table S1 are explanatory and do not have
computational CSV outputs. The existing `Result/` directory retains the
underlying analysis results and diagnostics. The table CSVs are reference
exports of full-mode analyses, not additional model fits. During the current
revision, Tables S4, S5, S7, S8, S9 and S10 and the associated Figure 10 metrics have
been refreshed from the December 13–14 run. Table S6 is unchanged and has been
verified against the new covariance comparison. Tables 2, 3 and S2 are byte-identical
to the supplied new run outputs; all Table S3 counts also agree with the new
augmentation block and CV fold summaries. All eleven computational reference
tables are synchronized; all 74 manuscript reference figures are synchronized with their corresponding Result files (see the [figure synchronization audit](reproducibility_records/figure_sync_audit.csv)).

In the mapping below, generated paths are relative to
`Output/Reconstructions/`, and `<version>` denotes either
`inferred-zero` or `original`. A filename following another path without
a directory is in that same directory.

| Manuscript table | Reference CSV | Producing script | Archived sources | Generated sources |
|---|---|---|---|---|
| Table 2 | [Table2.csv](Table/Table2.csv) | `Code/Figure2.R` | `Result/inferred-zero/Table/Table2_sample_composition.csv` | `inferred-zero/Output/Tables/Table2_sample_composition.csv` |
| Table 3 | [Table3.csv](Table/Table3.csv) | `Code/Analysis/coverage_population_GAM.R` | `Result/inferred-zero/Table/Table3_coverage_GAM.csv` | `<version>/Output/Tables/Table3_coverage_GAM.csv` |
| Table S2 | [TableS2.csv](Table/Supplementary/TableS2.csv) | `Code/Analysis/coverage_population_GAM.R` | `Result/inferred-zero/Table/TableS2_M4_parametric_coefficients.csv` | `<version>/Output/Tables/TableS2_M4_parametric_coefficients.csv` |
| Table S3 | [TableS3.csv](Table/Supplementary/TableS3.csv) | `Code/DataPreparation/prepare_precipitation_augmented_reaches.R` | `Result/inferred-zero/Table/temperature_augmented_by_block.csv`; `Result/CV/cv_fold_summary.csv`; Table 2 | `inferred-zero/Output/Intermediate/REACHES/temperature_augmented_by_block.csv` and `temperature_augmented_by_year.csv` |
| Table S4 | [TableS4.csv](Table/Supplementary/TableS4.csv) | `Code/cv_observation_variance.R` | `Result/CV/cv_fold_summary.csv` | `original/Output/Intermediate/ObservationVariance/original/cv_fold_summary.csv` |
| Table S5 | [TableS5.csv](Table/Supplementary/TableS5.csv) | `Code/DataPreparation/prepare_worldclim_bias_correction.R`; `Code/cv_observation_variance.R` | `Data/WorldClim/worldclim_offsets_all_269.csv`; `Result/CV/selected_u.csv`; full-run scored city counts | Tracked offsets file; `original/Output/Intermediate/ObservationVariance/original/selected_u.csv` and `cv_score_by_city.csv` |
| Table S6 | [TableS6.csv](Table/Supplementary/TableS6.csv) | `Code/prepare_calibration.R`; `Code/Supplementary/FigureS6-8.R` | `Result/comparison/covariance_comparison.csv` | `Comparison/city/covariance_comparison.csv` |
| Table S7 | [TableS7.csv](Table/Supplementary/TableS7.csv) | `Code/Supplementary/FigureS6-8.R` | `Result/comparison/city_summary.csv` | `Comparison/city/city_summary.csv` |
| Table S8 | [TableS8.csv](Table/Supplementary/TableS8.csv) | `Code/Supplementary/FigureS6-8.R` | `Result/comparison/grid_by_block.csv` | `Comparison/grid/grid_by_block.csv` and `grid_year_differences.csv` |
| Table S9 | [TableS9.csv](Table/Supplementary/TableS9.csv) | `Code/Figure10.R` | `Result/<version>/Table/Figure10_city_metrics.csv` and `Figure10_shared_year_metrics.csv` | `<version>/Output/Figure10/Figure10_city_metrics.csv` and `Figure10_shared_year_metrics.csv` |
| Table S10 | [TableS10.csv](Table/Supplementary/TableS10.csv) | `Code/Figure10.R`; `Code/Analysis/station_interval_validation.R` | `Result/<version>/Table/Figure10_interval_comparison.csv` | `<version>/Output/Figure10/Figure10_interval_comparison.csv` |

The CSVs retain numerical precision rather than manuscript display
rounding. Table 3 reports deviance explained as a fraction (multiply by
100 for percent); Table S4 contains the data for both panels in one CSV.

Table S3's explicit site-year and inferred-zero counts were recovered
from the actual full-run log
(`inferred-zero/Output/Logs/01_augment_temperature.log`). Original
documentary-year and record counts are the CV held-out counts. The four
later periods have complete original year coverage, so the augmented
first-period count is 541 minus the later-period counts (130).
Augmented entries are explicit records plus inferred zeros, and the
total row sums the five disjoint periods. The supplementary note additionally reports 8,406 eligible winter-half-year and 3,692 eligible summer-half-year records; these overlapping worksheet counts are manuscript-reported and are not part of the annual Table S3 CSV. In a new full run, these
values can be obtained directly from the block and yearly augmentation
summaries.

Table S5 uses the three station rows of the offsets file, the selected
common variance, and the scored original city-year counts (523 per
station, verified from the full-run `cv_score_by_city.csv`).
Table S8's all-years means are weighted by grid-year counts, its maximum
is the largest block maximum, and its above-one-SD counts are block
fractions multiplied by counts and rounded to integers.
Table S9 combines both matched-year scopes and both documentary versions,
retaining the common LME and prior-only baselines once. Table S10
combines fitted-prior, calibrated-REACHES and assimilated nominal 95%
interval comparisons for both documentary versions, retaining the common
fitted prior once. Counts, denominators, percentages and mean widths are
stored for both matched-year scopes. The fitted prior uses unconditional
marginal variance; REACHES maps index-scale endpoints at +/- 1.96 SD
through the original calibration, without changing the plotted one-SD
intervals. See [Code/README.md](Code/README.md#figure10r) for the
standalone interval-comparison command. These exports require no new
statistical model fits.

## Reproducibility Status

The latest complete estimation and reconstruction run was December 13–14, 2026 (48/48 steps, 11 h 50 min 4 s), for v2.0.3. Versions v2.0.4 and v2.0.5 made plot-only and documentation changes without refitting; v2.0.6 is a documentation-only update. The current 74-file reference-figure audit is [here](reproducibility_records/figure_sync_audit.csv); it verifies archived figure copies, not a new end-to-end execution of v2.0.6 or a complete comparison against the revised manuscript.

**Version v2.0.6 (December 16, 2026):** This documentation-only release updates all five README files and the variable-level data dictionary to reflect the December 13–14 full run, the corrected GHCN station metadata, the actual WorldClim-adjusted input paths, the archived prior parameters, and the completed Figure S3 redraw and audits. The dictionary also distinguishes completed full-run stages from the optional Figure S9 reliability-bin recomputation and documents the archived Figure S3 plotting CSVs. No computational scripts, source datasets, fitted parameters, reference figures, numerical tables, or execution records have changed from v2.0.5. The version-specific Zenodo DOI is 10.5281/zenodo.25263042.

**Version v2.0.5 (December 16, 2026):** Figure S3 previously retained a legacy positional GHCN reader and display windows that excluded Shanghai 1847 and Hong Kong 1853. The script now uses the same station-ID reader as Figure 10 and checks that all complete annual observations are displayed. Figure 10 and Tables S9–S10 already included these observations. The author performed a plot-only redraw from the existing assimilation outputs for both versions. All 18 city/product checks of bias, RMSE and correlation matched Figure 10; the first complete years and counts were verified (1841/47, 1847/58, 1853/47). The original PNGs, plotting CSVs and verification records are archived; see [metrics audit](reproducibility_records/figure_s3_redraw_metrics.csv) and [image audit](reproducibility_records/figure_s3_redraw_images.csv). Model fitting and numerical tables are unchanged. The version-specific Zenodo DOI for v2.0.5 is 10.5281/zenodo.25262274.

**Version v2.0.4 (December 15, 2026):** The parameter plotting script now excludes the initial marginal variance from innovation-variance panels (Figures 9(c), S4(c), and S5(c)). The original prior parameter files and all model estimates remain unchanged. The author redrew the three panels using archived prior parameters and uploaded nine PNG copies at commit `3054eef`. For each city, the manuscript, original, and inferred-zero PNGs have identical Git blob IDs. The [v2.0.4 figure synchronization audit](reproducibility_records/legacy_v2.0.4/figure_sync_audit.csv) records those reference copies; the [v2.0.3 audit](reproducibility_records/legacy_v2.0.3/figure_sync_audit.csv) is preserved. The December 13–14 full-run records are unchanged; no new model estimation was performed. The local plotting CSV has not been independently checked. The published v2.0.3 release remains unchanged. The v2.0.4 version-specific Zenodo DOI is 10.5281/zenodo.25211113.

**Version v2.0.3 (December 14, 2026):** Hong Kong Observatory replaces King's Park, the GHCN workbook is selected by station ID, and the revised prior excludes the initial marginal variance from the innovation-variance smoothing penalty. The revised full-mode workflow was executed on December 13–14, 2026 using `REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all --rebuild-shared`. All 48 recorded steps were executed successfully, with zero exit statuses and no missing expected outputs. The elapsed wall time was 42,604.104 seconds (11 h 50 min 4 s). The new [run manifest](reproducibility_records/run_manifest.csv), [run summary](reproducibility_records/run_summary.csv), [selected prior penalties](reproducibility_records/prior_best_lambdas.csv), and [selected discrepancy variance](Result/CV/selected_u.csv) are archived. All three city fits converged. The shared discrepancy variance is 0.04328289067226678 degrees Celsius squared; pooled scores at zero and at the selected value are 16.29224767185326 and 0.27841934789347406. GHCN comparisons now use 47, 58 and 47 station-specific years and 30 shared years. Tables S4, S5, S7, S8, S9 and S10 have been regenerated from the supplied run outputs. Tables 2, 3, S2, S3 and S6 have been verified unchanged. Both updated comparison manifests are archived as `Result/comparison/comparison_manifest.csv` (city) and `Result/comparison/grid_comparison_manifest.csv` (grid), with the same revised discrepancy variance and documentary source hashes. The fold summary and legacy assimilation-only interval summaries are archived. The supplied 25-file audit confirms the pooled CV scores, 523 scored years at each station, all nine finite prior-parameter snapshots, 1,632 paired city-years and 48,416 paired grid-years across 89 common cells. All 15 remaining detailed reference CSVs were archived at commit `79b8a80` and verified against the supplied full-run source hashes. A subsequent [25-file Result table audit](reproducibility_records/result_tables_audit.csv) confirmed the two versions' complete `Output/Tables/` and `Output/Validation/` CSV collections: 11 already matched, one changed only in elapsed timings, and 13 additional diagnostic or formatted files are now archived. All internal-validation statistical outputs are unchanged; the per-repetition diagnostic CSVs retain their own run timings. Figure S9 reliability bins remain the previously archived inputs to the standard redraw, not a newly recomputed set. All 74 reference figure files have been synchronized to their corresponding Result files using exact Git blob IDs. The author reported a local SHA check matching 145 of 148 Result image/PDF files to the December 13–14 run; the three comparison PNGs were subsequently replaced by the author at commit `6fc791f`. Their remote blob IDs are changed, but a repeat local-source SHA check of those three is not yet recorded. The revised manuscript has not yet been independently compared. The v2.0.3 Zenodo archive (DOI 10.5281/zenodo.25176368) was published on December 14, 2026 with open access.

Version v2.0.1 adds manuscript-numbered reference CSVs and documentation to v2.0.0. Analysis scripts, input data, numerical results, figures, the locked R package environment and the original execution manifest are unchanged. The full-mode verification below predates this documentation-only update; the analysis was not rerun for v2.0.1.

Version v2.0.2 extends Table S10 with fitted-prior and calibrated-REACHES intervals. An independent validation using the December 4 full-run intermediates reproduced all 15 rows at the precision of Supplement (5), Table S10. A subsequent standalone execution of the new helper for both documentary versions reproduced all 15 rows at manuscript precision. The reference CSVs contain the resulting calculated values, not values transcribed from the manuscript. The helper was integrated into Figure 10; no additional full run was performed for v2.0.2 itself. The integrated workflow was subsequently executed for v2.0.3 as documented above. That historical full-run execution manifest is retained under `reproducibility_records/legacy_2026-12-04/`.

### Historical verification: December 4, 2026 (v2.0.0–v2.0.2)

The full-mode two-version workflow was successfully executed from a fresh
checkout on December 4, 2026 at
[`3da1616`](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/3da1616c72a183f8fcbbc6ea83941ee76926b2c9),
using `REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all`.
All 48 recorded stages were executed, with zero exit statuses, complete
timing records and no missing expected outputs. No previous shared Prior
or CV results were reused. The unmodified, automatically generated
[December 4 run manifest](reproducibility_records/legacy_2026-12-04/run_manifest.csv) records the
start/end times, elapsed seconds, exit statuses and expected-output checks.
The [July 2026 single-version manifest](reproducibility_records/legacy_2026-07/run_manifest.csv)
is retained for provenance.

At the time of the December 4 run, the nine fitted Prior CSVs exactly matched the then-current archived reference copies in `Data/par/`. Those historical copies were superseded by the December 13–14 fit in v2.0.3. The best penalty values agree with Supplementary Section
S6.1. The shared additional observation variance was
0.04354844072287205 degrees Celsius squared; the pooled negative log
scores at zero and at the selected value were 16.243667998503764 and
0.2801019111661907, respectively. The primary and sensitivity
reconstructions produced six and seven clusters.

The measured wall-clock time was **12 h 41 min 2 s** (45,662.003 seconds),
including 10 h 56 min 15 s for the full Prior fit. The controller started
at 2026-12-04 08:19:58.498 UTC and ended at 2026-12-04 21:01:00.570 UTC.

The execution environment was R 4.3.1, Python 3.9.6, TeX Live 2025
(pdfTeX 1.40.28), and macOS 15.3 (x86_64). The amended `renv.lock`
includes `rnaturalearthdata` 1.0.0.9000; `renv::status()` reported no
issues. No tracked source changes were reported; the only untracked file
was the automatically generated `renv/.gitignore`. A cache-free
installation on another machine was not tested.

All 153 PNG/JPEG outputs common to the preceding full-mode verification
and this fresh run were pixel-identical. Numerical CSV outputs agreed to
numerical tolerance apart from execution times and provenance metadata.
The numerical and generated-output verification scope is described in
[`output_manifest.csv`](output_manifest.csv).
This comparison does not imply that every archived reference figure was
byte-identical or independently compared with the manuscript.
The reference figures in `Figure/` and `Result/` were retained after author
review. Figure S9 matched the supplied reference PDF when rendered at
180 dpi; the workflow redraws the archived reliability bins rather than
independently recomputing them.

### Reproducing v2.0.6

For a first reproduction, use a fresh checkout of v2.0.6 and the full command:

```bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all
```

### Repeat the full workflow while retaining a verified Prior

After a completed full run, an explicit rerun can retain the expensive
three-city Prior fit while regenerating LME preparation, WorldClim
correction, blocked observation-variance CV (including all training
covariances), both reconstructions, comparisons and figures:

```bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all --reuse-prior
```

Use the same clone and completed shared workspace; do not combine this
with `--rebuild-shared` or `--u`. The option verifies the existing shared
manifest, all recorded output hashes, full-grid evidence, unchanged
dependencies and the exact audited checkpoint/input-selection Prior.R
changes (if the script changed). The regenerated corrected station input must be
byte-identical before the previous Prior can be retained. The new
shared manifest records the original Prior source, completion time and
reuse evidence; the previous manifest is archived. A missing or
incompatible prior is an error, not permission to bypass checks.
Figure S9 is redrawn from its archived reliability bins, as in a normal
`--all` run. This is a repeat verification, not a clean run of every
estimation step.

## Citation

Software citation metadata are provided in
[`CITATION.cff`](CITATION.cff).

The version-specific Zenodo DOI for v2.0.6 is:

[https://doi.org/10.5281/zenodo.25263042](https://doi.org/10.5281/zenodo.25263042)
Earlier version-specific archives:

- v2.0.5: [10.5281/zenodo.25262274](https://doi.org/10.5281/zenodo.25262274)
- v2.0.4: [10.5281/zenodo.25211113](https://doi.org/10.5281/zenodo.25211113)
- v2.0.3: [10.5281/zenodo.25176368](https://doi.org/10.5281/zenodo.25176368)
- v2.0.2: [10.5281/zenodo.25134590](https://doi.org/10.5281/zenodo.25134590)

- v2.0.1: [10.5281/zenodo.24850288](https://doi.org/10.5281/zenodo.24850288)
- v2.0.0: [10.5281/zenodo.24814254](https://doi.org/10.5281/zenodo.24814254)
- v1.0.2: [10.5281/zenodo.21878086](https://doi.org/10.5281/zenodo.21878086)

Use the v2.0.6 archive for the revised manuscript, supplementary figures, and table references.

## License

The analysis code in this repository is licensed under the [MIT License](LICENSE).

Third-party datasets remain subject to the terms and conditions of their original providers.

## Generative AI Use

Generative AI (ChatGPT) was used to assist with reviewing, modifying, and organizing portions of the R code and repository documentation. Scientific and methodological decisions, interpretation of results, and responsibility for verifying the code and analyses remain with the authors.
