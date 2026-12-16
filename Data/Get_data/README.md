# Upstream Data Acquisition and Preparation

This directory contains documentation and optional scripts for obtaining and preparing the original data sources used in the study.

The default reproducibility workflow does **not** begin from all original downloaded archives. Instead, it begins from the prepared input files distributed under `Data/`.

The main two-version workflow is executed from the repository root using:

```bash
REPRODUCTION_MODE=full \
Rscript --vanilla run_all.R --all
```

This controller prepares the LME and prior once, estimates the required
Original-input observation variance via blocked CV, and then produces
separate inferred-zero and Original reconstructions. The upstream source
acquisition scripts documented below are **not** called automatically.

## 1. REACHES Documentary Temperature Data

The REACHES dataset is reconstructed from historical documentary records and contains information including:

- documentary temperature level;
- calendar year;
- longitude; and
- latitude.

Source:

[NOAA Study 23410 — REACHES Chinese Historical Climate Database](https://www.ncei.noaa.gov/access/paleo-search/study/23410) (general archive cited in the manuscript).

[NOAA Study 37720 — REACHES Reconstructed Temperature Index of China from 1368 to 1911](https://www.ncei.noaa.gov/access/paleo-search/study/37720) (temperature-index dataset; DOI: 10.25921/nqcg-7e62).

The prepared REACHES workbook used by the analysis is:

```text
Data/temperature index value.v1.xlsx
```

This file is used by the scripts for:

- descriptive analysis;
- interval-censored covariance calibration;
- kriging;
- functional clustering;
- documentary-coverage analysis; and
- held-out internal validation.

The current reproducibility workflow begins from the prepared Excel workbook above. Any cleaning, variable selection, or formatting applied to the originally downloaded REACHES files should be documented here if the prepared workbook is regenerated.

### Prepared precipitation workbook

`Data/precipitation index value.xlsx` supplies the annual precipitation-related
documentation used to infer one normal index per eligible site-year.
The analysis reads only the annual sheet `全年降水分級`, matching year and
coordinates rounded to eight decimal places against explicit temperature
records. The workbook is a distributed prepared REACHES input; its precise
upstream export date and transformation history have not been independently
verified. The general archive link above identifies REACHES, not a verified
byte-identical download of this workbook.

## 2. Last Millennium Ensemble Data

The CESM Last Millennium Ensemble contains simulated climate fields indexed by:

- longitude;
- latitude;
- ensemble member;
- calendar month; and
- climate variable.

Source:

[CESM Last Millennium Ensemble](https://www.cesm.ucar.edu/community-projects/lme)

The analysis uses the near-surface air-temperature variable:

```text
TREFHT
```

The original temperature values are stored in Kelvin.

### Original NetCDF preparation

The optional script:

```text
Data/Get_data/GetLME.R
```

documents the conversion from the original LME NetCDF files to the prepared member-level files used by the public workflow.

The original NetCDF files are not included in this repository because of their size. Consequently, `GetLME.R` is not called by the default `run_all.R` workflow.

To reproduce the NetCDF-to-CSV preparation, users must:

1. obtain the required LME NetCDF files from the CESM source;
2. place them in the input location expected by `GetLME.R`;
3. verify that the filenames and time ranges match those specified in the script;
4. run `GetLME.R`; and
5. save the resulting prepared member files under:

```text
Data/LME data/
```

The distributed reproducibility workflow begins with:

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

These files are processed by:

```text
Code/DataPreparation/prepare_lme_annual.R
```

That script:

- reads the 13 prepared ensemble-member files;
- converts monthly values to annual temperature fields;
- constructs the 1368–1911 analysis period;
- converts the prepared temperatures from degrees Celsius to Kelvin to preserve the existing downstream data interface;
- calculates the ensemble mean; and
- spatially interpolates the LME fields to the nominal GHCN station coordinates used in the city-specific analyses.

For full upstream reproducibility, this documentation should also record:

- the exact NetCDF filenames;
- the LME dataset version or access date;
- ensemble-member identifiers;
- temporal coverage of each file;
- the original longitude and latitude conventions; and
- file checksums where available.

## 3. GHCN Instrumental Temperature Data

The instrumental validation data are obtained from the NOAA Global Historical Climatology Network Monthly dataset.

Source directory:

[NOAA GHCN-Monthly Version 4](https://www.ncei.noaa.gov/pub/data/ghcn/v4/)

The quality-controlled average-temperature archive used as the upstream source is:

```text
ghcnm.tavg.latest.qcf.tar.gz
```

### Archive extraction

The archive can be extracted using standard decompression tools. For example:

```bash
tar -xzf ghcnm.tavg.latest.qcf.tar.gz
```

The extracted GHCN files are not necessarily ordinary comma-separated CSV files. They follow the GHCN-Monthly distribution format and require parsing, station selection, missing-value handling, temperature scaling, and reshaping before they can be used by the analysis.

The prepared file used by the current workflow is:

```text
Data/GHCNv4.xlsx
```

For upstream provenance, the following items should be documented when the prepared workbook is regenerated. The station identifiers, coordinate choices, temperature scaling and complete-year aggregation actually used by the distributed workflow are specified below; the exact original download date and workbook-export procedure have not been independently verified:

- the exact GHCN archive version or download date;
- the selected station identifiers;
- station names;
- station longitude and latitude;
- the temperature variable used;
- the original temperature scaling;
- missing-value codes;
- quality-control flags;
- monthly-to-annual aggregation rules;
- minimum number of available months required for an annual mean;
- the treatment of duplicate or replacement station records; and
- the exact procedure used to produce `GHCNv4.xlsx`.

The city-specific analyses use the following nominal GHCN station coordinates:

| City | Longitude | Latitude |
|---|---:|---:|
| Beijing | 116.283 | 39.933 |
| Shanghai | 121.433 | 31.167 |
| Hong Kong Observatory | 114.167 | 22.300 |

The REACHES and LME city-specific series are evaluated at the shared coordinates defined in `Code/DataPreparation/station_config.R`. GHCN temperature records are selected by station ID: Beijing `CHM00054511`, Shanghai `CHM00058367`, and Hong Kong Observatory `CHM00045005`. Only years in 1368–1911 with all 12 valid monthly TAVG values are retained. Missing values (including -9999) are excluded, and the arithmetic mean of the 12 values is divided by 100 to convert hundredths of degrees Celsius to degrees Celsius. The first complete years are 1841, 1847, and 1853, respectively; the station-specific counts are 47, 58, and 47, with 30 years common to all three stations. Figure 10 and Figure S3 use this same extraction.


## 4. Historical Gridded Population Data

The historical population data are obtained from the **Gridded Population Dataset in the Traditional Cultivated Region of China from 1776 to 1953**.

Source:

[CASEarth Data Sharing and Service Portal](https://data.casearth.cn/dataset/6538b2b4819aec0f262199b4)

The CASEarth dataset page is presented in Chinese. The original population raster files can be downloaded directly from the dataset page by following the portal's download instructions.

The dataset was developed by Zhang et al. (2022) using prefecture-level historical population estimates examined and corrected by historians. A random forest population-distribution model was used to allocate prefecture-level population totals to a 10 km by 10 km spatial grid based on terrain, climate, river, and city-related environmental factors.


The dataset contains population-density rasters for six historical time slices:

```text
1776_pd.tif
1820_pd.tif
1851_pd.tif
1880_pd.tif
1910_pd.tif
1953_pd.tif
```

The raster values represent population density in persons per square kilometre.

The geographic coverage corresponds to the traditional cultivated region of China, consisting of 18 historical provinces and excluding Taiwan Prefecture.

### Download and preparation

To obtain the original population rasters:

1. open the CASEarth dataset page linked above;
2. follow the download instructions provided on the Chinese-language portal;
3. download the dataset archive;
4. extract the downloaded archive;
5. verify that the six GeoTIFF files listed above are present; and
6. place the files in the population-data input directory expected by the repository scripts.

No reconstruction of the population rasters is performed by the default reproducibility workflow. The workflow begins from the downloaded GeoTIFF files and uses them as historical population-density covariates.

Any processing applied after download should be documented, including:

- the dataset download or access date;
- the original archive filename;
- the raster coordinate reference system;
- the spatial resolution;
- the population-density unit;
- the treatment of missing or no-data cells;
- any reprojection;
- any cropping;
- any resampling;
- any temporal interpolation between the six available time slices; and
- file checksums where available.

The dataset should be cited as:

> Zhang X, Wang F, Lu W, Li S, Zheng J. 2022. Gridded reconstruction of the population in the traditional cultivated region of China from 1776 to 1953. *Science China Earth Sciences*, 65(2), 365–378. https://doi.org/10.1007/s11430-020-9866-2


## Reproducibility Boundary

The default public workflow begins from the prepared files distributed under `Data/`, including:

```text
Data/temperature index value.v1.xlsx
Data/precipitation index value.xlsx
Data/GHCNv4.xlsx
Data/LME data/a1.csv.gz
...
Data/LME data/a13.csv.gz
Data/WorldClim/worldclim_offsets_all_269.csv
Data/Population/
```

The historical population component begins from the six GeoTIFF files already distributed in `Data/Population/`, originally obtained from the CASEarth Data Sharing and Service Portal:

```text
1776_pd.tif
1820_pd.tif
1851_pd.tif
1880_pd.tif
1910_pd.tif
1953_pd.tif
```

These six GeoTIFFs are already present under `Data/Population/`; no separate download is needed for the default public workflow.

The scripts and documentation under `Data/Get_data/` describe optional upstream acquisition and preparation steps.

Because some original archives are not redistributed, users reproducing the entire process from the original data sources must first obtain those files from the cited providers and follow the documented preprocessing steps. The historical population rasters can be downloaded from the CASEarth Data Sharing and Service Portal linked above.


## 5. WorldClim Bias-Correction Data Preparation

The WorldClim-based bias correction for the CESM Last Millennium Ensemble (LME) requires two external climate datasets. Following the same reproducibility convention as `GetLME.R`, the original large datasets are processed locally, while the resulting prepared input is included in the repository.

### Original data sources

**WorldClim v2.1**

Source: https://worldclim.org/data/worldclim21.html

Download the historical climate normals for 1970–2000, selecting:

- Variable: mean temperature (`tavg`)
- Spatial resolution: 30 arc-seconds (`30s`)
- Format: 12 monthly GeoTIFF files

The extracted files should be named `wc2.1_30s_tavg_01.tif` through `wc2.1_30s_tavg_12.tif`.

**CESM1 Last Millennium Ensemble**

Source: https://www.cesm.ucar.edu/community-projects/lme

Data-access portal: https://gdex.ucar.edu/datasets/d651058/dataaccess/

The preparation requires monthly near-surface air temperature (`TREFHT`) from 13 all-forcing ensemble members. The original NetCDF files cover 1850–2005, from which the script extracts 1970–2000.

The expected filenames follow the pattern:

```text
b.e11.BLMTRC5CN.f19_g16.001.cam.h0.TREFHT.185001-200512.nc
...
b.e11.BLMTRC5CN.f19_g16.013.cam.h0.TREFHT.185001-200512.nc
```

### Upstream preparation

The optional preparation script is:

```text
Data/Get_data/GetWorldClim.R
```

It requires the R packages `here`, `ncdf4`, `mgcv`, and `terra`.

By default, the script expects the original files under:

```text
~/Downloads/LME nc data/
~/Downloads/wc2.1_30s_tavg/
```

These paths can be customized using the environment variables `LME_NC_DIR` and `WORLDCLIM_DIR`.

Run from the repository root:

```bash
Rscript --vanilla Data/Get_data/GetWorldClim.R
```

The script extracts 1970–2000 monthly LME temperatures, calculates annual means, and uses a thin-plate regression spline (`bs = "tp"`, `k = 266`, `sp = 1e-8`) to obtain the LME climatology at the target locations. The Hong Kong Observatory offset has been regenerated and audited against v2.0.2; the other 268 rows of the prepared input were retained unchanged. The historical `--stage1` migration option requires the old v2.0.2 offset CSV and is not needed for ordinary subsequent preparation.


The interpolation uses all 266 native LME grid locations with equal fitting weights and untransformed longitude-latitude coordinates. The same spline basis, basis dimension, smoothing parameter, and coordinate specification are used for the historical and reference-period LME fields.

Native-grid reconstruction errors are evaluated at locations with valid WorldClim land-temperature references. The resulting RMSE and maximum absolute errors for each ensemble member and reference year are saved in:

```text
Output/LME_Bias_Correction/lme_spline_native_grid_errors_modern.csv
```

The interpolation specification is also saved in:

```text
Data/WorldClim/lme_spline_specification_modern.csv
```

For each location `s`, the additive correction is:

```math
d(s) = W_bar(s) - L_bar_1970:2000(s)
```

The LME climatology is averaged over the 13 ensemble members and 31 reference years.

The target locations comprise 266 native LME grid nodes and the three validation stations: Beijing, Shanghai, and Hong Kong.

### Prepared output

The main output is:

```text
Data/WorldClim/worldclim_offsets_all_269.csv
```

This small CSV is retained in the repository and used by the downstream analysis. Additional diagnostics are written to `Output/LME_Bias_Correction/`.

For locations without valid WorldClim values, the correction is recorded as missing rather than automatically estimated by inverse-distance weighting (IDW).

The original NetCDF and GeoTIFF files are not redistributed because of their size. They are not required for the default reproducibility workflow.

### Downstream application

After the historical LME annual series have been generated by `prepare_lme_annual.R`, run:

```bash
Rscript --vanilla Code/DataPreparation/prepare_worldclim_bias_correction.R
```

This script applies the prepared offsets to the historical LME series without reopening the original NetCDF or GeoTIFF files.

Reference: Fick, S. E., and Hijmans, R. J. (2017). WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. *International Journal of Climatology*, 37, 4302–4315. https://doi.org/10.1002/joc.5086
