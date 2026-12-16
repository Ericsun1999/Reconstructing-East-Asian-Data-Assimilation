# Code

This directory contains the data-preparation, statistical-analysis, validation, and figure-generation scripts used in the paper:

> **Reconstructing East Asian Temperatures from 1368 to 1911 Using Historical Documents, Climate Models, and Data Assimilation**

For the current two-version manuscript reconstruction, the
recommended entry point is the versioned controller from the
repository root:

```bash
REPRODUCTION_MODE=full \
Rscript --vanilla run_all.R --all
```

The independent LME and dynamic prior are estimated once and reused,
while the inferred-zero primary figures and Original sensitivity
figures remain in different output workspaces. Legacy single-step
execution is available through `run_all.R --only=<step>`.

Detailed descriptions of the input data are available in:

```text
Data/README.md
```

Descriptions of the optional upstream data-acquisition and preparation procedures are available in:

```text
Data/Get_data/README.md
```

## Directory Organization

```text
Code/
├── Analysis/                      Manuscript tables and validation
│   ├── coverage_population_GAM.R
│   ├── interval_compatibility.R
│   └── station_interval_validation.R
├── DataPreparation/               All source-data preparation
│   ├── prepare_lme_annual.R
│   ├── prepare_worldclim_bias_correction.R
│   ├── prepare_precipitation_augmented_reaches.R
│   └── station_config.R
├── SupportingAnalyses/            Optional numerical and input validation
│   ├── README.md                  Explanations and optional commands
│   ├── validate_observation_variance_cv.R
│   ├── test_observation_variance.R
│   ├── diagnose_precipitation_augmentation.R
│   ├── validate_ghcn_stations.R
│   └── validate_prior_regularization.R
├── Workflow/
│   ├── run_single_version.R       Internal worker called by run_all.R
│   ├── snapshot_augmentation_reconstruction.R  Archive completed versions
│   ├── archive_verified_v203_csvs.sh  Historical v2.0.3 CSV archival
│   └── archive_figure_s3_redraw.py   Validated v2.0.5 plot archival
├── Supplementary/                 Supplementary figure scripts (S1–S3, S6–S9)
│   ├── FigureS6-8.R              Generate S6–S8 and paired-comparison CSVs
│   └── FigureS9.py               Python/TikZ reliability diagram and optional recomputation
├── Figure2.R ... Figure10.R        Main figure scripts
├── Figure9d.R                     Measurement variance helper definitions
├── cv_observation_variance.R      Required Original-input blocked-CV estimator
├── Get_tempe_all_data.R
├── Prior.R
├── Assimilation_grid.R
└── prepare_calibration.R
```

Unless otherwise specified, commands below are run from the repository root. The five
SupportingAnalyses scripts are optional validation and diagnostics
and are not required by the full reproduction; see
[their documentation](SupportingAnalyses/README.md). The Original-input
observation-variance CV estimator is a required upstream step and is
called automatically from the root `run_all.R`.

## Versioned manuscript reconstruction (primary and sensitivity)

Use the repository-root dual-version `run_all.R` for manuscript
reproduction, rather than two sequential unversioned runs. The **primary**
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
associated tables, diagnostics and Kalman posteriors. The controller then produces Figures S6–S8 and redraws Figure S9 from the archived temperature-only reliability bins. See the [Figure S9 script documentation](#supplementaryfigures9py) below for dependencies and the independent recomputation option.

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
or prior parameter snapshots. Data/par/ contains archived reference parameters; the explicit archived plotting mode can read them without refitting.
The two versions use the original measurement projection, the
same Monte Carlo settings and a **common fixed extra observation
variance** estimated by the Original-input five-block CV
(`Code/cv_observation_variance.R`). The controller fits this value
automatically after the shared LME/prior are ready, or reuses the estimate
if source and workflow fingerprints match. The generated fit is stored at
`Output/Reconstructions/original/Output/Intermediate/ObservationVariance/original/selected_u.csv`.
For deliberate sensitivity checks, use `--u=VALUE` to bypass CV and
supply an independently justified nonnegative constant.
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
a pipeline test and uses `u=0` by default to avoid the costly five-block
CV. In full mode, no separate CV command is required.
Use `--rebuild-shared` deliberately if the independent LME/prior inputs
or code change, and then rerun *both* documentary versions. Repeating
`--all` clears and regenerates both version-specific workspaces and the
Comparison outputs, including previous snapshots. The shared LME/Prior
and compatible Original-input CV files are preserved. `--variant=...`
clears and rebuilds only the requested documentary version.

The coverage/population and interval-compatibility diagnostics still
describe recorded REACHES temperature events; inferred-zero site-years
should not be misinterpreted as directly observed temperature events.
Figure 2 and Supplementary Figure S2 distinguish inferred zero
site-years with outlined markers. The Original descriptive count
plots use recorded documentary entries in both versions. Original
temperature observations are never averaged or reduced to their modal
category: each valid source record is retained. Inferred zeros are
added at most once per site-year with precipitation but no temperature
record (including no recorded zero). Record and site-year counts are
reported separately in the augmentation audit tables.
The supplementary spatial comparison aligns geographic locations
even when Figure 6 cluster memberships change between versions.
Figure 2 draws inferred-zero markers behind recorded temperature points;
observed index-zero records have a dark outline while inferred zeros
have a light-gray outline, so neither is confused with the other.

The legacy `run_all.R --only=<step>` entry point still supports
individual workflow steps, which write to root-level `Output/`.
For both complete versions and their separate figure outputs, use
`run_all.R --all`.

## Master Workflow

The master workflow is defined in:

```text
run_all.R
```

It executes each script in a separate R session, stops when a step fails, verifies key outputs, and records the execution status and runtime of each step.

A full two-version manuscript reproduction is run with:

```bash
REPRODUCTION_MODE=full \
Rscript --vanilla run_all.R --all
```

A faster smoke test is available with:

```bash
REPRODUCTION_MODE=smoke \
Rscript --vanilla run_all.R --all
```

Smoke mode uses a reduced penalty-search grid in `Prior.R` and is intended only to test whether the software workflow executes successfully.

Shared LME/prior results can be reused across modes if the source
files, code, and output hashes match; the controller no longer requires
a matching `REPRODUCTION_MODE`. Reuse **does not rerun the Prior search**
under the newly selected mode. For an independent smoke Prior test, use
a separate workspace. Avoid switching modes in a workspace containing
manuscript results because rerunning `--all` can overwrite earlier
version-specific outputs (but not the shared LME/Prior). If only one
late workflow step failed, rerun that step's script in the existing
version workspace.
For example, to test Figure S1 after an inferred-zero run:

```bash
cd Output/Reconstructions/inferred-zero
Rscript --vanilla -e 'renv::load(project=getwd()); source("Code/Supplementary/FigureS1.R", chdir=FALSE)'
```

This direct diagnostic run leaves the existing workflow
`run_manifest.csv` untouched; it does not complete the remaining
workflow stages or change the earlier failure record.

**Smoke-mode results should not be used as manuscript results.**

Individual workflow steps can be executed using the `--only` argument. For example:

```bash
Rscript --vanilla run_all.R --only=figure2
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

The execution record is written to:

```text
Output/Reconstructions/<version>/Output/Logs/run_manifest.csv
```

Individual script logs are written under:

```text
Output/Reconstructions/<version>/Output/Logs/
```

During the one-time shared preparation, `Prior.R` prints its CV
combination progress **live in the terminal** and simultaneously saves it
to `Output/Reconstructions/shared/Output/Logs/*_prior.log`. The other
steps continue writing their detailed output to separate log files.
If a verified shared prior is reused, the Prior step is skipped and no
new CV progress is printed.

Prior CV checkpoints are written after each completed lambda combination,
and both final fits are saved after each city, under
`Output/Reconstructions/shared/Output/Intermediate/Prior/Checkpoints/`.
If shared preparation is interrupted, repeat the same `run_all.R --all`
command (without `--rebuild-shared`). Completed combinations and cities
are reused if the input matrix, penalty grid, execution mode, optimization
settings, code and software fingerprints match. Only an unfinished
combination or unfinished final fit needs to be recomputed. LME preparation
may run again before the Prior step resumes. Incompatible or unreadable
checkpoints are ignored; `--rebuild-shared` deliberately deletes them.
Do not run two writers in the same workspace simultaneously. Checkpoints
are generated files, not additional manuscript inputs.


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

## Data-Preparation and Core Analysis Scripts

### `DataPreparation/prepare_lme_annual.R`

This script reads the 13 prepared LME ensemble-member files:

```text
Data/LME data/a1.csv.gz
...
Data/LME data/a13.csv.gz
```

It:

- constructs annual temperature fields for 1368–1911;
- converts the prepared temperatures from degrees Celsius to Kelvin to preserve the existing downstream data interface;
- calculates the LME ensemble mean;
- interpolates the LME fields to the nominal GHCN station coordinates for Beijing, Shanghai, and Hong Kong; and
- saves the annual and city-specific LME products.

Analysis scripts convert the stored Kelvin temperatures back to degrees Celsius where required.

Important outputs include:

```text
Output/Intermediate/LME/lme_annual_1368_1911.rds
Output/Intermediate/LME/lme_city3_annual_1368_1911.csv
Output/Intermediate/LME/lme_ensemble_mean_1368_1911.csv
```

The optional upstream NetCDF-to-CSV conversion is documented separately in:

```text
Data/Get_data/GetLME.R
```

The original NetCDF files are not required by the default workflow.



### `DataPreparation/prepare_worldclim_bias_correction.R`

This script applies WorldClim-based climatological bias corrections to historical CESM-LME temperature fields.

The original WorldClim and modern LME data are processed separately using:

```text
Data/Get_data/GetWorldClim.R
```

This optional upstream preparation generates:

```text
Data/WorldClim/worldclim_offsets_all_269.csv
```

The prepared input contains additive corrections for 266 native LME grid locations and three validation stations.

For each location $s$, the correction is defined by:

$$
d(s) = \overline{W}(s) - \overline{L}_{1970:2000}(s),
$$

where $\overline{W}(s)$ is the WorldClim climatological mean and $\overline{L}_{1970:2000}(s)$ is the corresponding mean of the 13 LME members over 1970–2000.

#### Historical LME correction

The historical LME annual temperatures are first prepared by:

```text
Code/DataPreparation/prepare_lme_annual.R
```

The three-city historical LME series have already undergone thin-plate spline interpolation.

The WorldClim correction is applied afterward as a constant location-specific additive shift:

$$ T_{\mathrm{corrected}}(s,t,j) = T_{\mathrm{original}}(s,t,j) + d(s), $$

where $t$ denotes calendar year and $j$ denotes ensemble member.

The same correction is used for every historical year and ensemble member.

The original uncorrected LME products are preserved.

#### Execution

Run from the repository root:

```bash
Rscript --vanilla Code/DataPreparation/prepare_worldclim_bias_correction.R
```

The script reads the prepared WorldClim offsets and historical LME RDS files. It does not read the original NetCDF or GeoTIFF archives.

#### Outputs

Corrected products are saved under:

```text
Output/Intermediate/LME/WorldClim_Corrected/
```

Important outputs include:

```text
lme_city3_annual_1368_1911.csv
lme_city3_annual_1368_1911.rds
lme_land_grid_corrected_annual_1368_1911.rds
worldclim_grid_correction_status.csv
worldclim_correction_diagnostics.csv
```

The corrected city CSV preserves the `temperature_kelvin` column expected by the downstream analysis scripts.

The corrected city data are used in:

- `Figure3.R`;
- `Figure7-8.R`;
- `Prior.R`; and
- `Figure9d.R`.


#### Spline Consistency and Reconstruction Diagnostics

The historical and modern LME interpolation procedures use identical thin-plate regression-spline settings:

- Spline basis: `bs = "tp"`;
- Basis dimension: `k = 266`;
- Fixed smoothing parameter: `sp = 1e-8`;
- Coordinates: untransformed longitude and latitude in decimal degrees;
- Fitting weights: equal weights for all 266 native LME grid locations.

The spline calculations are implemented directly in the two preparation scripts without requiring an additional shared R file.

All 266 native grid locations are retained for spline fitting. Native-grid reconstruction errors are evaluated only at locations with valid WorldClim land references.

The historical diagnostics include:

```text
Output/Intermediate/LME/WorldClim_Corrected/
    lme_spline_native_grid_errors_historical.csv
    lme_spline_specification_historical.csv
    lme_spline_audit_summary.csv
```

The script also checks whether the common spline settings reproduce the previously generated historical city series and verifies consistency with the modern LME interpolation specification.

These diagnostics do not change the WorldClim bias-correction formula.


#### Spatial correction and missing WorldClim values

WorldClim provides direct reference values only for locations covered by its land-temperature dataset.

The prepared correction table retains all 266 LME grid locations and three validation stations, including locations without valid WorldClim values.

Corrections are applied only where a direct WorldClim value is available. Missing offshore corrections are not automatically replaced by inverse-distance weighting (IDW).

The corrected land-grid RDS is a separate subset product and cannot directly replace the complete 266-location historical LME archive used by `Assimilation_grid.R`.

The treatment of offshore locations in spatial data assimilation remains separate from the three-city validation workflow.

#### Upstream reproducibility

The optional upstream procedure, original data sources, download instructions, and required external files are documented in:

```text
Data/Get_data/GetWorldClim.R
Data/Get_data/README.md
```

The default reproducibility workflow does not require the original large NetCDF or WorldClim GeoTIFF files.



### Supporting documentary-data diagnostics (optional)

The independent inferred-zero provenance check is documented in
[SupportingAnalyses/README.md](SupportingAnalyses/README.md).
It does not enter the main manuscript figure-generation pipeline.

### Preparing the documentary temperature input

`Code/DataPreparation/prepare_precipitation_augmented_reaches.R` constructs an optional site-year temperature-index dataset from the annual temperature and precipitation worksheets. It retains every original temperature observation as an individual record, including repeated site-years and recorded index-zero values, and adds exactly one working index of zero only for a site-year with annual precipitation but no recorded temperature observation. This is a documentary-availability assumption, not a direct temperature observation.

The procedure keeps source flags, original text/event identifiers, and precipitation event codes. Annual precipitation records are used as evidence of documentary availability regardless of their rain/snow/hail or dry-weather classification. The original spreadsheets remain unchanged.

Default inputs:

```text
Data/temperature index value.v1.xlsx
Data/precipitation index value.xlsx
```

Output:

```text
Output/Intermediate/REACHES/temperature_site_year_augmented.csv
```

Additional audit and yearly/block summaries are written to the same directory. The source workbooks use longitude and latitude rounded to eight decimal places for site-year matching to avoid spurious floating-point duplicates; observed temperature categories remain unchanged. Recreate the augmented CSV after changing the preparation script.

For the **canonical manuscript reproduction**, run the versioned controller
from the repository root:

```bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all
```

This automatically prepares the precipitation-augmented site-year input,
uses it for the `inferred-zero` primary reconstruction, and uses the
recorded-temperature input for the `original` sensitivity reconstruction.
The resulting figures, tables, and intermediate products are isolated under
`Output/Reconstructions/inferred-zero/` and
`Output/Reconstructions/original/`, respectively; they do **not** overwrite
each other.

For **manual, legacy single-version steps only**, you may instead prepare
the augmented input and explicitly select it for calibration:

```bash
Rscript --vanilla Code/DataPreparation/prepare_precipitation_augmented_reaches.R
REACHES_TEMPERATURE_INPUT=augmented Rscript --vanilla Code/prepare_calibration.R
REACHES_TEMPERATURE_INPUT=augmented Rscript --vanilla Code/Get_tempe_all_data.R
```

These standalone commands write to root-level `Output/` paths, so do not
use them to compare the two final versions. The precipitation workbook path
can be overridden with `REACHES_PRECIPITATION_FILE`. The versioned controller
selects `REACHES_TEMPERATURE_INPUT` for each run automatically.

### Additional measurement variance

`Code/cv_observation_variance.R` is a **required upstream estimation
step** for the default full two-version reconstruction. It estimates
the nonnegative additional measurement variance `u` using five temporal
holdout blocks of the **original recorded-temperature input only**.
The root `run_all.R` automatically runs this estimator after preparing
the shared LME/prior, before launching either documentary-input
reconstruction. It reuses the saved estimate only when input-data,
CV-script and shared-prior fingerprints and CV settings are compatible.

The estimate and its diagnostic score curves are written under:

```text
Output/Reconstructions/original/Output/Intermediate/ObservationVariance/original/
  selected_u.csv
  cv_score_curve.csv
  cv_score_by_fold.csv
  cv_score_by_city.csv
  cv_fold_summary.csv
  cv_score_curve.png
```

The fold summary lists the individual-record training and validation counts,
training date ranges, held-out dates and scored city-years, held-out scores at
u=0 and the pooled selected u, and the training-only covariance estimates.
If CV has already completed, regenerate the same summary from the saved
`fold_covariance.csv`, `heldout_score_components.csv` and `selected_u.csv`
without recomputing CV. Both modes use the same summary function:

```bash
cd Output/Reconstructions/original
Rscript --vanilla Code/cv_observation_variance.R --summary-only
```

Both manuscript versions apply the same Original-input estimate to isolate
the effect of inferred-zero documentary observations. The measurement
variance loader and mathematical helpers remain in `Code/Figure9d.R`,
which is used by spatial assimilation. Additional numerical testing,
independent CV validation and precipitation-input diagnostics are **optional**
and documented in [SupportingAnalyses/README.md](SupportingAnalyses/README.md).

For a deliberate fixed-`u` sensitivity run, `run_all.R --all --u=VALUE`
bypasses CV; the supplied value must be independently justified. Smoke
mode defaults to `u=0` and is not suitable for manuscript figures.

### Comparing reconstructions with and without inferred zeros

The root [run_all.R](../run_all.R) now controls both versions:
`inferred-zero` is the primary reconstruction and `original` is
the temperature-record-only sensitivity analysis. It generates and
preserves separate figures, supplementary panels, tables and
intermediate results, while LME/WorldClim preparation and Prior.R
run only once.

```bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all
```

The controller runs the manuscript analyses, archives the completed versions
with `Code/Workflow/snapshot_augmentation_reconstruction.R`, and compares
them with `Code/Supplementary/FigureS6-8.R`.

### `prepare_calibration.R`

This script estimates the calibration quantities used by the interval-censored covariance and kriging procedures. It calibrates total and nugget variances using the two curves displayed in Figure 4(a)–(b), and minimizes the Equation (5) objective directly for the latent spatial range. No f3 curve or Figure 4(c) is generated.

Input:

```text
Data/temperature index value.v1.xlsx
```

Primary output:

```text
Output/Intermediate/calibration_parameters.rds
```

This file contains the calibrated covariance parameters and the two plotting objects used by `Figure4.R`. The parameter summary and two curve data files are saved as `Output/Intermediate/calibration_parameter_summary.csv`, `calibration_f1.csv` and `calibration_f2.csv` in the same intermediate directory.

### `Get_tempe_all_data.R`

This script performs interval-censored kriging of the REACHES documentary temperature index.

Inputs include:

```text
Output/Intermediate/calibration_parameters.rds
```

The script generates:

- predictions on the regular spatial analysis grid;
- predictions at the native LME grid locations;
- direct predictions at the nominal GHCN station coordinates for Beijing, Shanghai, and Hong Kong;
- prediction uncertainties;
- numerical diagnostics; and
- metadata describing the covariance parameters and spatial targets.

Important outputs include:

```text
Output/Intermediate/REACHES/reaches_kriging_lme_grid_mean.csv
Output/Intermediate/REACHES/reaches_kriging_lme_grid_variance.csv
Output/Intermediate/REACHES/reaches_kriging_city3_mean.csv
Output/Intermediate/REACHES/reaches_kriging_city3_sd.csv
Output/Intermediate/REACHES/reaches_kriging_city3_metadata.csv
Output/Intermediate/REACHES/reaches_kriging_metadata.csv
```

The city-specific REACHES predictions are kriged directly at the nominal GHCN station coordinates rather than extracted from the nearest regular-grid cell.

### `Prior.R`

This script estimates the ridge-penalized nonstationary AR(1) parameters used as the dynamic prior in the city-specific assimilation analyses. The variance smoothing penalty starts at t=2 (innovation variances only); the initial marginal variance retains its Gaussian likelihood contribution and is updated to max(S1, 1e-10). The same objective and update are used by `Assimilation_grid.R`. Old-model checkpoints are incompatible.

The historical fixed-lambda migration audit compares both objectives on the v2.0.2 city input and then isolates the Hong Kong coordinate/offset change. It requires the old v2.0.2 shared LME and Prior intermediates and Git history. Since the active shared workspace has been rebuilt for v2.0.3, supply an explicitly preserved v2.0.2 baseline directory rather than using the current workspace:

```bash
Rscript --vanilla Code/SupportingAnalyses/validate_prior_regularization.R --baseline-dir=/path/to/archived/v2.0.2/Intermediate
```

This audit does not execute the penalty search or write reconstruction outputs. It records parameter differences, objective histories, convergence and prior marginal variance diagnostics under `Output/Stage3_Prior/`. The required full 343-combination penalty search at each city was subsequently completed during the December 13–14, 2026 full run. Versions v2.0.4–v2.0.6 do not refit the prior.

Input:

```text
Output/Intermediate/LME/WorldClim_Corrected/lme_city3_annual_1368_1911.csv
```

It estimates the annual parameter sequences for Beijing, Shanghai, and Hong Kong and writes:

```text
Output/Intermediate/Prior/mtB.csv
Output/Intermediate/Prior/muB.csv
Output/Intermediate/Prior/rtB.csv

Output/Intermediate/Prior/mtS.csv
Output/Intermediate/Prior/muS.csv
Output/Intermediate/Prior/rtS.csv

Output/Intermediate/Prior/mtH.csv
Output/Intermediate/Prior/muH.csv
Output/Intermediate/Prior/rtH.csv
```

The final manuscript workflow uses the complete penalty-search grid under:

```text
REPRODUCTION_MODE=full
```

The reduced grid under `REPRODUCTION_MODE=smoke` is used only for software testing.

### `Assimilation_grid.R`

This script performs the full-grid spatial assimilation used for the supplementary regional summaries.

Inputs include:

```text
Output/Figure6/Figure6_cluster_assignments.csv
Output/Intermediate/LME/lme_annual_1368_1911.rds
Output/Intermediate/REACHES/reaches_kriging_lme_grid_mean.csv
Output/Intermediate/REACHES/reaches_kriging_lme_grid_variance.csv
Output/Intermediate/REACHES/reaches_kriging_metadata.csv
```

Important outputs include:

```text
Output/Intermediate/Assimilation/assimilated_posterior_lme_grid_mean.csv
Output/Intermediate/Assimilation/assimilated_posterior_lme_grid_variance.csv
Output/Intermediate/Assimilation/assimilated_posterior_lme_grid_diagnostics.csv
Output/Intermediate/Assimilation/assimilated_posterior_lme_grid_metadata.csv
```

The spatial assimilation uses the fixed penalty values documented in the script. By default, `location_scope = "figure6"` processes the locations selected for Figure 6; setting `location_scope = "all_lme"` processes all native LME grid locations.

#### Measurement-Equation Projection

For each location, quantile mapping converts the kriged REACHES index to the LME temperature scale. A joint Monte Carlo calculation samples from the empirical distribution of annual kriging predictions and their associated prediction uncertainties. For each informative year, the corresponding kriging uncertainty determines a simulated pair of latent and kriged indices. Applying the fitted quantile map to both samples yields the intercept, slope, and projection-residual variance in the working measurement equation.

The measurement Monte Carlo sample size defaults to 100,000 draws with a fixed random seed. The location-specific prior fitting uses a maximum of 150 iterations. The diagnostics file records the Monte Carlo configuration, measurement coefficients, prior convergence information, posterior displacement relative to LME, and numerical checks. Checkpoints are accepted only when their stored settings match the current configuration.

## Main-Manuscript Figure Scripts

### `Figure2.R`

Input:

```text
Data/temperature index value.v1.xlsx
```

Outputs:

```text
Output/Figure2/Figure2(a).png
Output/Figure2/Figure2(b).png
Output/Tables/Table2_sample_composition.csv  # inferred-zero run only
```

The panels show:

- annual counts of modeled REACHES entries; and
- the spatial distribution of REACHES records.
The inferred-zero run also produces manuscript Table 2 from the
explicit-temperature and precipitation-inferred entries.

### `Figure3.R`

Inputs:

```text
Output/Intermediate/LME/WorldClim_Corrected/lme_city3_annual_1368_1911.csv
```

Outputs:

```text
Output/Figure3/Figure3(a).png
Output/Figure3/Figure3(b).png
Output/Figure3/Figure3(c).png
```

These panels provide the city-specific REACHES and LME comparisons for Beijing, Shanghai, and Hong Kong.

### `Figure4.R`

Input:

```text
Output/Intermediate/calibration_parameters.rds
```

Outputs:

```text
Output/Figure4/Figure4(a).png
Output/Figure4/Figure4(b).png
```

`prepare_calibration.R` must be completed before running `Figure4.R`.
The two panels show total-variance and nugget calibration. The spatial
range is fitted directly by Equation (5), not by inverting a plotted
range-calibration curve.

### `Figure5.R`

Inputs include:

```text
Output/Intermediate/calibration_parameters.rds
```

Outputs:

```text
Output/Figure5/Figure5(a1).png
Output/Figure5/Figure5(a2).png
Output/Figure5/Figure5(a3).png
Output/Figure5/Figure5(b1).png
Output/Figure5/Figure5(b2).png
Output/Figure5/Figure5(b3).png
```

`prepare_calibration.R` must be completed before running `Figure5.R`.

### `Figure6.R`

Input:

```text
Output/Intermediate/REACHES/reaches_kriging_lme_grid_mean.csv
```

Outputs:

```text
Output/Figure6/Figure6_cluster_map.jpg
Output/Figure6/Figure6_cluster_1.jpg
...
Output/Figure6/Figure6_cluster_K.jpg
Output/Figure6/Figure6_cluster_assignments.csv
Output/Figure6/Figure6_cluster_selection.csv
Output/Figure6/Figure6_mclust_bic.csv
```

`Figure6.R` selects the number of clusters **K separately for each
documentary-input version** using BIC. The number can therefore differ
between Original and inferred-zero (for example, K=4 versus K=3).
The script generates exactly K cluster-panel images and removes any
surplus cluster-panel images from an earlier run in the same workspace.
The selection and final assignments are recorded in CSV files.
For K=4 the historical display convention swaps labels 1 and 4;
for other values of K, labels follow the temperature ordering 1:K.

`Supplementary/FigureS1.R` and the spatial assimilation reuse the
saved cluster assignments; they do not independently choose K.

### `Figure7-8.R`

Inputs:

```text
Output/Intermediate/LME/WorldClim_Corrected/lme_city3_annual_1368_1911.csv
Output/Intermediate/REACHES/reaches_kriging_city3_mean.csv
Output/Intermediate/REACHES/reaches_kriging_city3_sd.csv
```

Outputs:

```text
Output/Figure7-8/Figure7a.png
Output/Figure7-8/Figure7b.png
Output/Figure7-8/Figure7c.png
Output/Figure7-8/Figure7d.png

Output/Figure7-8/Figure8a.png
Output/Figure7-8/Figure8b.png
Output/Figure7-8/Figure8c.png
Output/Figure7-8/Figure8d.png
```

The script performs the city-specific uncertainty-aware quantile-mapping calculations and produces the corresponding Figure 7 and Figure 8 panels.

### `Figure7e.R`

Inputs:

```text
Output/Intermediate/REACHES/reaches_kriging_lme_grid_mean.csv
Output/Intermediate/REACHES/reaches_kriging_lme_grid_variance.csv
Output/Intermediate/LME/lme_annual_1368_1911.rds
```

Output:

```text
Output/Figure7-8/Figure7e.png
```

This script produces the full-grid quantile-mapping result shown in Figure 7(e).

### `Figure9abc.R`

Panels (c) show innovation variances for 1369–1911 (t = 2, ..., T).
The initial marginal variance in 1368 is validated in the input, retained
in the fitted prior, and excluded only from the plots and their plotting
CSV. Panels (a) and (b) are unchanged.

For a plot-only redraw from the archived full-run parameter snapshots,
from the repository root use:

```bash
FIGURE9_INPUT_MODE=archived Rscript --vanilla Code/Figure9abc.R
```

This writes the nine plots and plotting CSV to root-level `Output/`;
it does not estimate parameters or alter the two-version full-run workspace.
The default mode remains generated inputs for the normal workflow.

Inputs:

```text
Output/Intermediate/Prior/mtB.csv
Output/Intermediate/Prior/muB.csv
Output/Intermediate/Prior/rtB.csv

Output/Intermediate/Prior/mtS.csv
Output/Intermediate/Prior/muS.csv
Output/Intermediate/Prior/rtS.csv

Output/Intermediate/Prior/mtH.csv
Output/Intermediate/Prior/muH.csv
Output/Intermediate/Prior/rtH.csv
```

Main-manuscript outputs:

```text
Output/Figure9/Figure9a.png
Output/Figure9/Figure9b.png
Output/Figure9/Figure9c.png
```

Supplementary outputs:

```text
Output/Supplementary/FigureS4a.png
Output/Supplementary/FigureS4b.png
Output/Supplementary/FigureS4c.png

Output/Supplementary/FigureS5a.png
Output/Supplementary/FigureS5b.png
Output/Supplementary/FigureS5c.png
```

Additional plot data are saved in:

```text
Output/Figure9/Figure9abc_parameter_plot_data.csv
```

### `Figure9d.R`

Inputs include:

```text
Output/Intermediate/LME/WorldClim_Corrected/lme_city3_annual_1368_1911.csv
Output/Intermediate/REACHES/reaches_kriging_city3_mean.csv
Output/Intermediate/REACHES/reaches_kriging_city3_sd.csv
Output/Intermediate/REACHES/reaches_kriging_metadata.csv
Output/Intermediate/Prior/
```

Main-manuscript output:

```text
Output/Figure9/Figure9d.png
```

Supplementary outputs:

```text
Output/Supplementary/FigureS4d.png
Output/Supplementary/FigureS5d.png
```

The script runs the annual Kalman filter and Rauch–Tung–Striebel smoother for all three cities.

#### Measurement-Equation Projection

The measurement-equation coefficients are estimated through a joint Monte Carlo projection using the empirical distribution of the kriged REACHES indices and their prediction standard deviations. Each draw samples a latent index from the empirical reference mixture, then generates a corresponding kriged index using the year-specific information fraction and kriging uncertainty. The fitted quantile map transforms both indices to the temperature scale.

For each informative year, a linear projection of the simulated calibrated proxy on the simulated latent temperature provides the intercept, slope, and residual variance used in the Kalman measurement equation. The default sample size is 100,000 draws with a fixed random seed. The assimilation metadata also records the reference mean, reference sample size, Monte Carlo variance, posterior-minus-LME displacement, and the frequency with which the posterior falls below both contemporaneous inputs.

Years without documentary information are retained in the annual state sequence and are handled through prediction-only Kalman steps.

The script also generates:

```text
Output/Intermediate/Assimilation/assimilation_Beijing.csv
Output/Intermediate/Assimilation/assimilation_Shanghai.csv
Output/Intermediate/Assimilation/assimilation_HongKong.csv
```

and diagnostic outputs under:

```text
Output/Intermediate/Assimilation/
```

The diagnostics include:

- calibrated REACHES temperature;
- effective proxy temperature;
- dynamic prior prediction;
- filtered temperature;
- smoothed temperature;
- LME ensemble-mean temperature;
- measurement-equation parameters;
- Kalman observation weights;
- filter-identity checks;
- bias and RMSE summaries; and
- anomaly-based comparisons.

### `Figure10.R`

Station IDs and coordinates are centralized in `Code/DataPreparation/station_config.R`. Figure 10 selects the TAVG records by station ID, retaining all complete 12-month years in 1368–1911 rather than fixed workbook row ranges. To validate the input years and coordinate agreement with the WorldClim offsets without running assimilation or the Prior:

```bash
Rscript --vanilla Code/SupportingAnalyses/validate_ghcn_stations.R
```

Expected counts for Beijing, Shanghai, and Hong Kong Observatory are 47, 58, and 47; 30 calendar years are common to all three. This standalone audit writes its results to `Output/Stage2_GHCN/`.

Inputs:

```text
Output/Intermediate/Assimilation/assimilation_Beijing.csv
Output/Intermediate/Assimilation/assimilation_Shanghai.csv
Output/Intermediate/Assimilation/assimilation_HongKong.csv
Output/Figure7-8/Figure7-8_quantile_mapping_values.csv
Output/Intermediate/LME/WorldClim_Corrected/lme_city3_annual_1368_1911.csv
Data/GHCNv4.xlsx
```

Outputs:

```text
Output/Figure10/Figure10a.png
Output/Figure10/Figure10b.png
Output/Figure10/Figure10c.png
Output/Figure10/Figure10_metrics.csv
Output/Figure10/Figure10_city_metrics.csv
Output/Figure10/Figure10_city_95pct.csv
Output/Figure10/Figure10_shared_years.csv
Output/Figure10/Figure10_shared_year_metrics.csv
Output/Figure10/Figure10_shared_year_95pct.csv
Output/Figure10/Figure10_interval_comparison.csv
```

The script compares the city-specific reconstructed temperatures with the GHCN instrumental records and reports:

- correlation;
- mean bias;
- root mean-square error;
- anomaly correlation; and
- anomaly root mean-square error.

The additional validation tables compare Assimilated, REACHES, LME,
and **prior-only** (the REACHES-independent unconditional state mean
`prior_mean`) on identical GHCN years. City tables use four-product
common years within each city; shared-year tables further restrict to
the calendar-year intersection of Beijing, Shanghai, and Hong Kong.
Conditional 95% state-interval coverage uses
`smoothed_temperature_celsius +/- qnorm(0.975)*sqrt(smoothed_variance)`,
with mean and median interval widths. These are latent-state intervals,
not predictive intervals for noisy GHCN observations. The summary
requires freshly generated `Figure9d.R` assimilation files.

The expanded Table S10 is produced by `Code/Analysis/station_interval_validation.R`,
called automatically by `Figure10.R`. The fitted prior uses the marginal
variance recursion V[1] = r[1]^2 and V[t] = M[t-1]^2 V[t-1] + r[t]^2,
with mean +/- 1.96 sqrt(V). Calibrated REACHES maps the kriging
endpoints Yhat +/- 1.96 SD through the original quantile-mapping functions;
these are separate from the one-SD bounds plotted in Figures 7--8.
Assimilation retains the previous qnorm(0.975) convention. The new
CSV has nine rows per documentary version (three intervals per city),
with containment counts, denominators, percentages and mean widths for
both matched-year scopes. The two versions share the same fitted prior.
The legacy assimilation-only CSVs remain available.

To rerun just the interval comparison from the repository root after a
completed two-version workflow, without regenerating figures or refitting models:

```bash
Rscript -e 'source("Code/Analysis/station_interval_validation.R"); for (v in c("original", "inferred-zero")) write_station_interval_comparison(file.path("Output", "Reconstructions", v))'
```


Plotting conventions across Figures 8–10 and Supplementary Figures
S3–S5: REACHES = firebrick/dashed; LME = deepskyblue/dotted;
Assimilated = black/solid; GHCN = green points where shown.
Figure 10 correlation labels appear in the lower-right corner.
Figure 6 uses a common y-axis range across its clusters. Figure S1
uses an independent shared vertical range of [-0.8, 0.5] for all
three products and all clusters; REACHES remains on an index scale,
while the centered LME and posterior trajectories are in degrees Celsius.

## Supplementary Figure Scripts

### `Supplementary/FigureS1.R`

Inputs include:

```text
Output/Figure6/Figure6_cluster_assignments.csv
Output/Intermediate/REACHES/reaches_kriging_lme_grid_mean.csv
Output/Intermediate/LME/lme_ensemble_mean_1368_1911.csv
Output/Intermediate/Assimilation/assimilated_posterior_lme_grid_mean.csv
```

The script automatically produces **3K functional-boxplot panels**,
where K is read from the actual Figure 6 assignments (not fixed at
four). Each of the three data products receives one panel per cluster:

```text
Output/Supplementary/FigureS1_panels/FigureS1_reaches_cluster_1.png
...
Output/Supplementary/FigureS1_panels/FigureS1_reaches_cluster_K.png

Output/Supplementary/FigureS1_panels/FigureS1_lme_cluster_1.png
...
Output/Supplementary/FigureS1_panels/FigureS1_lme_cluster_K.png

Output/Supplementary/FigureS1_panels/FigureS1_posterior_cluster_1.png
...
Output/Supplementary/FigureS1_panels/FigureS1_posterior_cluster_K.png
```

K=3 produces nine panels; K=4 produces twelve. The exact filenames
and labels are recorded in `FigureS1_panel_files.csv`. Stale panels
from a prior run with a different K are removed after successful
regeneration.

Additional outputs include:

```text
Output/Intermediate/FigureS1/FigureS1_cluster_assignments.csv
Output/Intermediate/FigureS1/FigureS1_diagnostics.csv
Output/Intermediate/FigureS1/FigureS1_panel_files.csv
```

Figure S1 uses the **same K cluster assignments** generated by
`Figure6.R`, without refitting the mixture model or swapping the
cluster labels independently. For older Figure 6 outputs with
nonconsecutive labels, Figure S1 preserves the original IDs
and prints a warning.

### `Supplementary/FigureS2.R`

Input:

```text
Data/temperature index value.v1.xlsx
```

Outputs:

```text
Output/Supplementary/FigureS2a.png
Output/Supplementary/FigureS2b.png
Output/Supplementary/FigureS2c.png
Output/Supplementary/FigureS2d.png
Output/Supplementary/FigureS2e.png
```

### `Supplementary/FigureS3.R`

GHCN annual observations are extracted by station ID with the same shared
helper as Figure 10. The script checks the complete-year counts (47, 58,
47) and first years (1841, 1847, 1853) for Beijing, Shanghai and Hong Kong,
and stops if a display window omits any of those observations.

For a plot-only redraw from the existing full-run assimilation results
without modifying the original full-run outputs, run from the repository root:

```bash
for mode in inferred-zero original; do
  FIGURES3_ASSIMILATION_DIR="$PWD/Output/Reconstructions/$mode/Output/Intermediate/Assimilation" \
  FIGURES3_OUTPUT_DIR="$PWD/Output/FigureS3_redraw/$mode" \
  Rscript --vanilla Code/Supplementary/FigureS3.R || break
done
```

For the historical v2.0.5 migration from the pre-redraw reference files, after both plot-only redraws succeeded the following archival helper validated the exact plotted observations and point metrics against the archived Figure 10 results and staged the original PNGs, plotting data and audit records:

```bash
python3 Code/Workflow/archive_figure_s3_redraw.py
```

This migration was completed in v2.0.5 and is retained unchanged in v2.0.6. Do not rerun the archival helper on an already migrated checkout; it deliberately refuses to overwrite the preserved v2.0.4 audit. To reproduce the figures, use the redraw command above and compare the outputs with the archived PNGs and plotting CSVs. The helper does not commit or push, refit the model, or change the full-run execution manifest.

Inputs:

```text
Output/Intermediate/Assimilation/assimilation_Beijing.csv
Output/Intermediate/Assimilation/assimilation_Shanghai.csv
Output/Intermediate/Assimilation/assimilation_HongKong.csv
```

Outputs:

```text
Output/Supplementary/FigureS3a.png
Output/Supplementary/FigureS3b.png
Output/Supplementary/FigureS3c.png
Output/Supplementary/FigureS3_plot_data.csv
```



### `Supplementary/FigureS9.py`

Figure S9 (Supplementary Section S8.2) is the reliability diagram for held-out
temperature-only documentary reports. The original reliability plotting and ordinal-validation functions are consolidated
in `Supplementary/FigureS9.py`, together with the embedded TikZ template.
The TikZ picture appears in the supplement under the label
`fig:supp_ordinal_reliability`. The script exports the diagram as a cropped PDF.

PDF rendering requires Python 3 and pdfLaTeX with the standalone, TikZ and Latin
Modern packages. Redrawing archived bins uses only the Python standard library.

#### Redraw from archived bin summaries

```bash
python3 Code/Supplementary/FigureS9.py
```

Input: `Result/original/Validation/reliability_bins.csv`.
Output: `Figure/Supplementary/FigureS9.pdf` (the tracked reference PDF).
The root `run_all.R --all` renders the diagram once from the archived bins
without refitting the holdout models and writes it instead to
`Output/Reconstructions/original/Output/Supplementary/FigureS9.pdf`
to preserve the tracked reference copy.

#### Regenerate from validation inputs

Install the optional scientific Python dependencies (versions used for validation):

```bash
python3 -m pip install numpy==2.3.5 openpyxl==3.1.5 scipy==1.17.0
```

Then run:

```bash
OPENBLAS_NUM_THREADS=1 python3 Code/Supplementary/FigureS9.py --recompute
```

This mode uses the inputs for Supplementary Section S8.2 at analysis revision
`8fecfd95ec5eb3df9130d7a03512d671f5210f79`:

- `Data/temperature index value.v1.xlsx`
- `Result/original/Validation/interval_compatibility_diagnostics.csv`

`split_scores()` reconstructs each split with
its archived training-fit covariance parameters and checks the ranked
probability score, accuracy and mean negative log score. `calibration_tables()`
pools 15,411 held-out report evaluations from 30 temperature-only splits
(reports may be held out in more than one split). Each panel uses one
cumulative category threshold (−2, −1 or 0); each of five probability bins
of width 0.2 compares the mean predicted probability with the observed frequency.

Both modes retain only the final PDF. Use `--output` to choose another PDF path.

## Additional Analysis and Table Scripts

### `Analysis/coverage_population_GAM.R`

This script performs the documentary-coverage and historical-population analysis described in Section 5.1.

Inputs include:

```text
Data/temperature index value.v1.xlsx
Output/Intermediate/LME/lme_annual_1368_1911.rds
Data/Population/
```

Important outputs include:

```text
Output/Tables/Table3_coverage_GAM.csv
Output/Tables/Table3_Hgu_coefficient.csv
Output/Tables/TableS2_M4_parametric_coefficients.csv
Output/Tables/TableS2_M4_parametric_coefficients_formatted.csv
```

The script fits the baseline, climate-adjusted, population-adjusted, and
full population-adjusted climate models using `mgcv::gam(method = "ML")`.
ML is used because M1--M4 differ in their parametric terms and are
compared using AIC, BIC, and approximate nested analysis-of-deviance
tests. Manuscript Table 3 is written to `Table3_coverage_GAM.csv`;
the M4 coefficients for Supplementary Table S2 are also regenerated.

**Supplementary Section S4 should describe smoothing-parameter
selection using ML, not REML.** Regenerate and replace the
REML-derived `Result/*/Table/Table3_*.csv` and
`TableS2_M4_parametric_coefficients*.csv` outputs before using them
in the manuscript.

### `Analysis/interval_compatibility.R`

This script implements a separate held-out interval-compatibility
diagnostic. It is **not** manuscript Table 2 (the documentary
sample-composition table) or the GHCN-based evaluation in Section 5.2.

Inputs include:

```text
Data/temperature index value.v1.xlsx
```

Outputs:

```text
Output/Validation/interval_compatibility_summary.csv
Output/Validation/interval_compatibility_summary_formatted.csv
```

The validation procedure uses every retained temperature report for the
pilot covariance fit and scores every held-out report individually, while
holding out whole site-years to prevent leakage.

The validation procedure:

- holds out complete site-year observations;
- prevents held-out records from entering model fitting;
- uses great-circle spatial distances;
- evaluates nominal compatibility levels;
- calculates ranked probability scores;
- calculates classification accuracy; and
- calculates negative log scores.

## Recommended Execution Order

The public entry point is the repository-root `run_all.R --all`.
The controller calls the internal `Code/Workflow/run_single_version.R`
worker to execute each version in its own workspace; it does **not**
estimate the independent LME or penalized prior twice.

```text
run_all.R --all
    |
    +-- Shared preparation (once)
    |     prepare_lme_annual.R
    |       -> prepare_worldclim_bias_correction.R
    |       -> Prior.R
    |
    +-- Code/cv_observation_variance.R
    |     Five-block CV on Original temperature records;
    |     obtain one common observation variance u
    |
    +-- Inferred-zero reconstruction
    |     prepare_precipitation_augmented_reaches.R
    |       -> prepare_calibration.R
    |       -> Get_tempe_all_data.R
    |       -> manuscript figures, assimilation, tables and validation
    |
    +-- Original reconstruction
    |     prepare_calibration.R
    |       -> Get_tempe_all_data.R
    |       -> manuscript figures, assimilation, tables and validation
    |
    +-- Snapshot and compare both completed reconstructions
```

Within each version, `Code/Workflow/run_single_version.R` manages
the detailed step ordering, logs, expected-output checks and
`run_manifest.csv`. The shared prior and LME intermediates are
reused by both versions. The shared Original-input CV estimate is
also applied to both versions.

The supplementary spatial analysis depends on the main spatial
reconstruction:

```text
Figure6.R
    -> Assimilation_grid.R
    -> Supplementary/FigureS1.R
```

The Supplementary Figures S6--S8 and their paired-comparison CSVs
are generated together by `Code/Supplementary/FigureS6-8.R`:
`Comparison/city/FigureS6.png` (city posterior mean shifts),
`Comparison/city/FigureS7.png` (city posterior SD ratios), and
`Comparison/grid/FigureS8.png` (grid mean difference map).
The root `run_all.R --compare-only` command calls this script once
for `city` and once for `grid`, after the two version snapshots
are available. The CSV output filenames are unchanged.

The grid sensitivity comparison aligns only the geographic cells shared by
Original and inferred-zero. Different Figure 6 observation footprints and
cluster counts are permitted; duplicate locations and inconsistent coordinates
are not. The comparison records the shared and unmatched locations in
`Comparison/grid/grid_location_coverage.csv` and
`Comparison/grid/grid_location_coverage_summary.csv`.

The WorldClim-based correction uses the prepared offsets stored in
`Data/WorldClim/worldclim_offsets_all_269.csv`. The original
CESM-LME NetCDF and WorldClim GeoTIFF archives are not required
for this workflow. Their optional upstream preparation is documented
in `Data/Get_data/GetWorldClim.R`.

## Generated Files

The current two-version workflow writes generated files under:

```text
Output/Reconstructions/shared/Output/
Output/Reconstructions/inferred-zero/Output/
Output/Reconstructions/original/Output/
Output/Reconstructions/Comparison/
```

The `Output/` directory is excluded from version control and is
created automatically when the workflow is run. Documentation for
individual scripts uses workspace-relative `Output/...` paths;
legacy individual-stage execution may instead write to the
repository-root `Output/` directories.

Reference copies of the final manuscript and supplementary figures are provided separately under:

```text
Figure/
```

The generated outputs can be compared with the corresponding reference copies when checking the reproduced results.

The December 4, 2026 fresh-checkout full-mode run completed all 48 recorded stages, including a new full Prior fit and blocked CV, with zero exit statuses and complete measured timings. The automatically generated [December 4 run manifest](../reproducibility_records/legacy_2026-12-04/run_manifest.csv) records the individual stages; the total measured runtime of 12 h 41 min 2 s and verification scope are documented in the [main README](../README.md#reproducibility-status). Figure S9 was rendered from archived bins. That historical run used the amended lockfile with `rnaturalearthdata` 1.0.0.9000 and a consistent renv environment on the author's machine.

The revised December 13–14 full-mode run also completed all 48 steps, taking 11 h 50 min 4 s. Its [run manifest](../reproducibility_records/run_manifest.csv) and [run summary](../reproducibility_records/run_summary.csv) are archived; all reference tables and figures were subsequently synchronized. The v2.0.4 and v2.0.5 plot-only updates and their audits are documented in the main README. See the main README for the current verification scope.

The relationship between manuscript items, scripts, inputs, and outputs is documented in:

```text
output_manifest.csv
```

at the repository root.
