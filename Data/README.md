# Data

This directory contains the input datasets, prepared data products, and selected derived files used by the reproducibility workflow for:

> **Reconstructing East Asian Temperatures from 1368 to 1911 Using Historical Documents, Climate Models, and Data Assimilation**

The main computational workflow is executed from the repository root using:

```bash
REPRODUCTION_MODE=full \
Rscript --vanilla run_all.R --all
```

In the current two-version workflow, generated products are separated by
purpose and documentary-input version:

```text
Output/Reconstructions/shared/Output/Intermediate/LME/
Output/Reconstructions/shared/Output/Intermediate/Prior/
Output/Reconstructions/inferred-zero/Output/Intermediate/
Output/Reconstructions/original/Output/Intermediate/
```

The unqualified `Output/Intermediate/...` paths used in the data
descriptions below are **workspace-relative paths**. They refer to
the corresponding `Output/Reconstructions/<version>/Output/Intermediate/...`
directory in the versioned workflow; root-level `Output/Intermediate/`
is used by legacy `run_all.R --only=<step>` commands and independent
utilities run from the repository root.

The `Data/` directory contains prepared source inputs and archived reference
prior parameters (`Data/par/`). All current analysis intermediates and
validation products are generated under `Output/`. The obsolete precomputed
LME, kriging and assimilation snapshots are no longer distributed or used
as fallback inputs.

## Directory Organization

```text
Data/
├── Get_data/                      Upstream data-preparation documentation and scripts
├── LME data/                      Prepared LME ensemble-member files
├── Population/                    Historical population raster data
├── WorldClim/                     Prepared WorldClim bias-correction offsets
├── par/                           Archived prior estimates (reference and explicit plot-only input)
├── GHCNv4.xlsx                    GHCN instrumental temperature data
├── data_dictionary.csv            Variable-level data documentation
├── precipitation index value.xlsx   REACHES documentary precipitation records
├── temperature index value.v1.xlsx  REACHES documentary temperature records
└── README.md
```




## Reproducibility Input Boundary

The distributed reproducibility workflow begins with the prepared data files contained in this directory.

In particular, the LME and WorldClim bias-correction workflows use the following prepared inputs:

```text
Data/LME data/a1.csv.gz
Data/LME data/a2.csv.gz
...
Data/LME data/a13.csv.gz
Data/WorldClim/worldclim_offsets_all_269.csv
```

The original LME NetCDF files are not redistributed in this repository because of their size. The optional upstream conversion script is retained under:

```text
Data/Get_data/GetLME.R
```

This script documents the conversion from the original NetCDF files to the prepared gzip-compressed member files, but it is not called by the default `run_all.R` workflow.

## 1. REACHES Documentary Temperature and Precipitation Data

The main REACHES source file is:

```text
Data/temperature index value.v1.xlsx
```

The analysis scripts extract the documentary temperature level, calendar year, longitude, and latitude from this workbook.

This file is used by several parts of the analysis, including:

- Figure 2;
- calibration of the interval-censored covariance model;
- interval-censored kriging;
- Figure 5;
- Figure S2;
- the documentary-coverage and population analysis; and
- the held-out interval-compatibility validation.

The documentary temperature index is an ordinal, dimensionless quantity. Missing values are represented as `NA` after import into R.

### Documentary precipitation data

The accompanying annual and seasonal REACHES precipitation records are available in:

```text
Data/precipitation index value.xlsx
```

The workbook includes the annual worksheet `全年降水分級` and seasonal worksheets. The documentary precipitation analyses described below use **only the annual worksheet**, to avoid mixing annual and seasonal entries.

The two source workbooks contain documentary event identifiers, historical years, and georeferenced locations. The analysis uses year, longitude, and latitude to join the precipitation and temperature records at the **site-year level**. This association does **not** require the two records to come from the same text or the same season. Text and event identifiers are retained where available for interpretation and source auditing.

The following scripts use the precipitation workbook:

- `Code/DataPreparation/prepare_precipitation_augmented_reaches.R`: creates the inferred-zero site-year temperature input used by the **primary** versioned reconstruction, with a working value of zero for site-years that have an annual precipitation record but no recorded temperature index. Existing temperature indices are preserved exactly. Precipitation entries include dry-weather and other precipitation-related documentary events: this working rule treats a precipitation record as evidence of documentary availability, not necessarily evidence that precipitation occurred.

Both source workbooks are matched using longitude and latitude rounded to eight decimal places, avoiding spurious distinctions caused by floating-point coordinate representations. The observed ordinal temperature values are preserved. The augmented CSV is regenerated by the versioned controller.

The augmented input and its source-audit tables are written to:

```text
Output/Intermediate/REACHES/temperature_site_year_augmented.csv
Output/Intermediate/REACHES/temperature_inferred_zero_audit.csv
Output/Intermediate/REACHES/temperature_augmented_metadata.csv
Output/Intermediate/REACHES/temperature_augmented_by_block.csv
Output/Intermediate/REACHES/temperature_augmented_by_year.csv
```

The `source_type` and `is_inferred_zero` fields distinguish observed temperature categories from inferred zero values. The original Excel workbooks are never overwritten. An inferred zero is an explicit modeling assumption rather than a documented normal-temperature event.

### Augmentation diagnostics

The optional script `Code/SupportingAnalyses/diagnose_precipitation_augmentation.R` validates the augmented site-year file against the original annual temperature workbook and precipitation records. It does not change the inferred-zero rule or write to either source workbook. In particular, **all annual precipitation-related records, including no-rain and drought reports, are eligible** to support the documentary-availability assumption.

The script summarizes the original and augmented temperature-index counts and full ordinal-category proportions for the 1368–1911 period and five historical blocks; counts and coverage for years newly represented after augmentation; two-degree geographic density cells; supporting precipitation-record multiplicity; and event-code categories. Rain, no rain, drought, snow, snow absence/prayer, and hail are preliminary **non-exclusive** event descriptors, not a partition of the data. The snow-absence/prayer code group does not imply an explicit observation of no snow in every record. No temperature index is derived from these categories.

After running the data-preparation script, the diagnostics can be generated independently:

```bash
Rscript --vanilla Code/DataPreparation/prepare_precipitation_augmented_reaches.R
Rscript --vanilla Code/SupportingAnalyses/diagnose_precipitation_augmentation.R
```

Outputs are saved under:

```text
Output/Intermediate/Precipitation/AugmentationDiagnostics/
```

These include block/year CSV summaries, the newly informative years, event-category counts and combinations, source-record counts, and two-degree spatial count grids. The geographic figure, `augmentation_spatial_site_year.png`, plots the original site-year coordinates (not two-degree centers), using the same world-border projection and RdBu temperature-index palette as `Figure2.R`; inferred zeros are shown with separate grey outlined markers. The previous filename `augmentation_spatial_2deg.png` is also written for compatibility. The annual coverage panels use Figure 2(a)'s red columns and black LOESS smooth, while the temperature-category count panels use Figure 2(b)'s grey histogram appearance. The script writes `augmentation_counts_by_year.png`, `augmentation_temperature_level_counts.png`, and `augmentation_temperature_level_shares.png` (the latter compares category proportions). The event-category plot follows the same grey-panel style. The diagnostics do not run calibration, kriging, or assimilation.

For the **default full versioned reconstruction**, five-block
predictive-log-score calibration of the extra temperature-scale
observation variance is a **required upstream estimation step** in
`Code/cv_observation_variance.R`. The root `run_all.R --all` executes it
automatically, after preparing the common LME/prior, using the
**Original recorded-temperature input only**. Its estimate is reused
as the common observation variance in both documentary-input versions.
The fitted value and CV score summaries are saved under:

```text
Output/Reconstructions/original/Output/Intermediate/ObservationVariance/original/
  selected_u.csv
  cv_score_curve.csv
  cv_score_by_fold.csv
  cv_score_by_city.csv
```

An existing fit is reused only after compatible source, CV-script,
configuration and shared-prior fingerprints are verified. The CV estimate
and held-out diagnostics are derived outputs, not source observations,
and are not committed to `Data/`. Independent CV validation and
precipitation-augmentation diagnostics remain optional scripts in
`Code/SupportingAnalyses/`. Smoke mode uses `u=0` by default and is
**not suitable for manuscript results**.


To reproduce **both documentary input versions**, run from the repository root:

```bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all
```

The main version is inferred-zero and the Original temperature-only
version is the sensitivity comparison. The controller generates the
site-year input before calibration and keeps each version's figures,
posterior outputs and logs separately under
`Output/Reconstructions/`. The LME and penalized prior are shared,
prepared once. Single-step legacy execution is still supported via
`run_all.R --only=<step>` and may write to the root-level `Output/`.

The general REACHES archive is [NOAA Study 23410](https://www.ncei.noaa.gov/access/paleo-search/study/23410); the published temperature-index dataset is [Study 37720](https://www.ncei.noaa.gov/access/paleo-search/study/37720). See [upstream documentation](Get_data/README.md) for the prepared workbooks.

The precipitation workbook is read from `Data/` by default; its
optional `REACHES_PRECIPITATION_FILE` override can be used when
running the preparation script independently.

### Generated REACHES-related products

The full workflow regenerates the covariance lookup, kriging means,
variances and metadata under `Output/Intermediate/REACHES/`.
The documentary-input versions use separately fitted covariance parameters
and separate intermediate files. No checked-in kriging snapshot is used.
City-specific `reaches_kriging_city3_sd.csv` contains prediction standard
deviations, not variances.

## 2. Last Millennium Ensemble Data

The directory:

```text
Data/LME data/
```

contains the 13 prepared Last Millennium Ensemble member files:

```text
a1.csv.gz
a2.csv.gz
a3.csv.gz
a4.csv.gz
a5.csv.gz
a6.csv.gz
a7.csv.gz
a8.csv.gz
a9.csv.gz
a10.csv.gz
a11.csv.gz
a12.csv.gz
a13.csv.gz
```

These files are the starting point for:

```text
Code/DataPreparation/prepare_lme_annual.R
```

The preparation script:

- reads the 13 ensemble-member files;
- constructs annual temperature fields for 1368–1911;
- converts the prepared temperatures from degrees Celsius to Kelvin to preserve the existing downstream data interface;
- calculates the LME ensemble mean;
- spatially interpolates the LME fields to the three nominal GHCN station coordinates; and
- saves the resulting annual and city-specific products under `Output/Intermediate/LME/`.

Important regenerated LME files include:

```text
Output/Intermediate/LME/lme_annual_1368_1911.rds
Output/Intermediate/LME/lme_city3_annual_1368_1911.csv
Output/Intermediate/LME/lme_ensemble_mean_1368_1911.csv
```

The default reproducibility workflow does not require the original NetCDF files.

Further information about the optional upstream NetCDF conversion is provided in:

```text
Data/Get_data/README.md
```


### WorldClim Climatological Bias-Correction Data

The prepared WorldClim bias-correction data are stored in:

```text
Data/WorldClim/worldclim_offsets_all_269.csv
```

This file contains location-specific additive temperature corrections for the CESM Last Millennium Ensemble (LME).

The corrections are calculated by comparing WorldClim v2.1 mean temperatures for 1970–2000 with the corresponding climatology from 13 CESM-LME ensemble members.

The file contains 269 locations:

- 266 native LME grid locations;
- Beijing, Shanghai, and Hong Kong validation stations.

The main variables include:

- `site`: location identifier;
- `longitude`, `latitude`: spatial coordinates;
- `type`: grid location or validation station;
- `WorldClim_1970_2000_C`: WorldClim reference climatology;
- `LME_1970_2000_C`: corresponding LME climatology;
- `d_C`: additive correction in degrees Celsius;
- `worldclim_available`: availability of a direct WorldClim value;
- `correction_method`: method used to determine the correction.

The current manuscript workflow uses direct WorldClim offsets at the three stations and native LME temperatures for the gridded analysis. The accompanying `lme_spline_specification_modern.csv` records the modern interpolation settings; the historical correction script checks their agreement.

The prepared CSV is used by:

```text
Code/DataPreparation/prepare_worldclim_bias_correction.R
```

The original WorldClim GeoTIFF and LME NetCDF preparation procedure is documented in:

```text
Data/Get_data/GetWorldClim.R
Data/Get_data/README.md
```

The default reproducibility workflow uses the prepared CSV and does not require the original large climate archives.


## 3. GHCN Instrumental Temperature Data

The GHCN data used for instrumental validation are stored in:

```text
Data/GHCNv4.xlsx
```

This file is used by:

```text
Code/Figure10.R
Code/Supplementary/FigureS3.R
```

Both scripts use `Code/DataPreparation/station_config.R` to select TAVG observations by station ID and retain complete 12-month calendar years through 1911.

The city-specific REACHES, LME, assimilation, and GHCN analyses use the following nominal GHCN station coordinates:

| City | Station ID | Longitude | Latitude | First complete year | Complete years through 1911 |
|---|---|---:|---:|---:|---:|
| Beijing | CHM00054511 | 116.283 | 39.933 | 1841 | 47 |
| Shanghai | CHM00058367 | 121.433 | 31.167 | 1847 | 58 |
| Hong Kong (Hong Kong Observatory) | CHM00045005 | 114.167 | 22.300 | 1853 | 47 |

There are 30 complete calendar years common to all three stations.

Longitude and latitude are expressed in decimal degrees east and north, respectively.

The REACHES predictions are kriged directly at these coordinates. The LME temperature fields are spatially interpolated to the same nominal coordinates.

## 4. Historical Population Data

Historical population data are stored under:

```text
Data/Population/
```

These data are used by:

```text
Code/Analysis/coverage_population_GAM.R
```

for the documentary-coverage and historical-population analysis in Section 5.1.

The analysis uses historical population rasters corresponding to the available population reference years, including:

```text
1776
1820
1851
1880
1910
1953
```

The population values are spatially associated with the LME analysis grid and are used to construct the historical population covariate in the generalized additive models.

The workflow writes the corresponding model summaries and tables under:

```text
Output/Tables/
```

including:

```text
Output/Tables/Table3_coverage_GAM.csv
Output/Tables/Table3_Hgu_coefficient.csv
Output/Tables/TableS2_M4_parametric_coefficients.csv
Output/Tables/TableS2_M4_parametric_coefficients_formatted.csv
```

## 5. City-Specific Prior-Parameter Files

The directory:

```text
Data/par/
```

contains the nine archived city-specific prior-parameter CSVs from the December 13–14, 2026 full-mode run (`REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all --rebuild-shared`). This run used the corrected Hong Kong Observatory coordinates and excluded the initial marginal variance from the innovation-variance smoothing penalty. All nine CSVs were archived at commit `79b8a80` and their Git blob hashes match the audited full-run source files (see `Code/Workflow/archive_verified_v203_csvs.sh`). The estimates are unchanged in v2.0.4 and v2.0.5. The default workflow estimates the prior from the WorldClim-adjusted LME data; the archived files are not automatic fallback inputs. The explicit plot-only mode `FIGURE9_INPUT_MODE=archived Rscript --vanilla Code/Figure9abc.R` uses these reference copies without refitting.

The file prefixes correspond to the parameters:

```text
mt
mu
rt
```

The `rt` files retain the initial marginal variance in 1368 and the innovation variances in 1369–1911. Only the innovation-variance plots omit the first entry; the model inputs retain it.

The final character identifies the city:

| Character | City |
|---|---|
| `B` | Beijing |
| `S` | Shanghai |
| `H` | Hong Kong |

For example:

```text
Data/par/mtB.csv
Data/par/muB.csv
Data/par/rtB.csv

Data/par/mtS.csv
Data/par/muS.csv
Data/par/rtS.csv

Data/par/mtH.csv
Data/par/muH.csv
Data/par/rtH.csv
```

The full reproducibility workflow regenerates the city-specific prior estimates using:

```text
Code/Prior.R
```

and writes the regenerated files to the **shared** versioned workspace:

```text
Output/Reconstructions/shared/Output/Intermediate/Prior/
```

Both documentary-input versions reuse this same fitted prior rather
than estimating separate priors. Legacy standalone runs instead use
`Output/Intermediate/Prior/` from the repository root.

The full manuscript analysis uses the complete penalty-parameter search grid.

An optional smoke-test mode uses a reduced search grid only to verify that the end-to-end workflow executes successfully.

## 6. Generated Assimilation and Validation Files

The city-specific assimilation files are generated by `Code/Figure9d.R`:

```text
Output/Intermediate/Assimilation/assimilation_Beijing.csv
Output/Intermediate/Assimilation/assimilation_Shanghai.csv
Output/Intermediate/Assimilation/assimilation_HongKong.csv
```

The grid posterior mean, variance and diagnostics are generated in the
same intermediate directory by `Code/Assimilation_grid.R`. Figure 10,
Figure S3 and Figure S1 read the generated products in their own
workspace; none reads or writes a `Data/Valid/` snapshot. The v2.0.5 Figure S3 redraw also archives the plotted data for both documentary versions as `Result/<version>/Table/FigureS3_plot_data.csv`. The dictionary
documents the quantities used in these products. Selected final tables
and figures are archived separately in `Result/` and `Figure/`.

## 7. Generated Intermediate Products

The full two-version workflow regenerates intermediate products in
version-isolated workspaces, with the LME/prior generated only once
under `Output/Reconstructions/shared/`. The relative intermediate
paths inside each workspace include:

```text
Output/Intermediate/LME/
Output/Intermediate/REACHES/
Output/Intermediate/Prior/
Output/Intermediate/Assimilation/
Output/Intermediate/FigureS1/
```

These generated files should not be manually edited.

The versioned workflow execution records are saved under:

```text
Output/Reconstructions/shared/Output/Logs/run_manifest.csv
Output/Reconstructions/inferred-zero/Output/Logs/run_manifest.csv
Output/Reconstructions/original/Output/Logs/run_manifest.csv
```

A legacy individual-stage execution instead writes its log and manifest
to the root-level `Output/Logs/`. The shared manifest records only the
last separately invoked shared step; its individual logs supplement it.
See [Reproducibility Status](../README.md#reproducibility-status)
for the archived December 2026 records and their scope.

The relationship between manuscript items, scripts, inputs, and output files is documented in:

```text
output_manifest.csv
```

at the repository root.

## 8. Units and Missing-Value Conventions

Unless otherwise specified:

| Quantity | Unit or convention |
|---|---|
| Calendar year | Common Era year |
| Longitude | Decimal degrees east |
| Latitude | Decimal degrees north |
| REACHES documentary level | Dimensionless ordinal index |
| Prepared monthly LME member CSVs | Degrees Celsius |
| Annual LME archive / station CSV temperature_kelvin | Kelvin |
| Processed LME temperature | Degrees Celsius |
| Calibrated REACHES temperature | Degrees Celsius |
| Assimilated temperature | Degrees Celsius |
| Variance or MSPE | Squared units |
| Standard deviation | Original units |
| Missing values | `NA` |

Prediction variance and prediction standard deviation are treated as distinct quantities throughout the kriging, quantile-mapping, and assimilation workflows.


## 9. Data Preparation Documentation

Additional data-preparation code and instructions are available under:

```text
Data/Get_data/
```

The scripts in that directory document optional upstream processing steps that are not necessarily included in the default `run_all.R` workflow.

The repository-level workflow begins with the prepared inputs that are distributed or otherwise documented in this directory.
