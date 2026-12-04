# Reconstructing-East-Asian-Data-Assimilation

This repository contains the code and prepared data used to reproduce the computational results in the paper:

> **Reconstructing East Asian Temperatures from 1368 to 1911 Using Historical Documents, Climate Models, and Data Assimilation**  
> Eric Sun, Kuan-hui Elaine Lin, Wan-Ling Tseng, Pao K. Wang, and Hsin-Cheng Huang  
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
├── Result/                     Archived primary, sensitivity, and comparison results
├── renv/                       Project environment infrastructure
├── reproducibility_records/    Archived verification records and README
│   ├── initial_full/           Initial full run, including Prior estimation
│   ├── final_rerun/             Final full-mode rerun with verified prior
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

The statistical analysis is implemented in R. Supplementary Figure S9 uses Python and pdfLaTeX/TikZ. The December 2026 verification used R 4.3.1, Python 3.9.6 and TeX Live 2025 (pdfTeX 1.40.28) on macOS 15.3 (x86_64). See [the archived environment and session information](reproducibility_records/README.md).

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
package records were changed. A fresh isolated restore of this amended
lockfile has not yet been tested. On a new installation, run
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

From the repository root:

~~~bash
git pull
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
or prior parameter snapshots. Data/par/ is retained for reference only.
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

| City | Longitude | Latitude |
|---|---:|---:|
| Beijing | 116.283 | 39.933 |
| Shanghai | 121.433 | 31.167 |
| Hong Kong | 114.167 | 22.333 |

REACHES predictions are kriged directly at these coordinates.

The LME temperature fields are spatially interpolated to the same nominal coordinates.

The use of common nominal coordinates ensures that the city-specific REACHES, LME, assimilation, and GHCN validation series are evaluated at consistent locations.

## Reproducibility Records

The December 2026 verification records are archived under
[`reproducibility_records/`](reproducibility_records/README.md). The initial
full run and the final rerun have separate manifests, so the expensive
Prior estimation is not represented as having been executed twice.

- `initial_full/`: initial full-mode run at commit `98c67da`, including
  the complete three-city Prior log and original shared-input manifest.
- `final_rerun/`: final full-mode rerun at commit `8daa7e6`, with both
  per-version run manifests, shared-input and prior-source manifests,
  comparison manifests, execution logs, selected CV outputs, environment
  information, and an inventory of the supplied outputs.
- `legacy_2026-07/`: earlier single-version run retained for provenance.

See [the records README](reproducibility_records/README.md) for the precise
scope, timing, and limitations of the verification. Original absolute
paths within the archived records are historical metadata.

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

## Reproducibility Status

The full-mode two-version workflow was verified on December 3, 2026
(local time; the final rerun completed December 4 UTC), in two stages:

1. `REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all` at commit
   [98c67da](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/98c67da6cc160f810e0db6770c35e237ae6eef5c)
   completed the full three-city Prior search and both reconstructions.
2. `REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all --reuse-prior`
   at commit
   [8daa7e6](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/8daa7e69e41fa8819b520460d2eff0ab0cdceca2)
   retained the verified Prior and regenerated the other stages, including
   LME preparation, WorldClim correction, five-block observation-variance
   CV, both reconstructions, comparison outputs and Figure S9.

All 19 inferred-zero and 18 original worker steps in the final rerun
completed with zero exit status and no missing expected outputs. The
nine Prior CSVs were unchanged between the two runs and match the
reference copies in `Data/par/`. The best penalty values agree with
Supplementary Section S6.1. The shared additional observation variance
was 0.04354844072287205 degrees Celsius squared, and the pooled negative
log scores at zero and at the selected value were 16.243667998503764 and
0.2801019111661907, respectively. The primary and sensitivity
reconstructions produced six and seven clusters, respectively.

The measured initial Prior duration was 13 h 8 min; the final primary
and sensitivity workers took approximately 46 min 18 s and 1 h 6 min
8 s. The combined computational cost is about 15 hours, not a single
continuous-run wall-clock measurement.

The numerical checks and generated-output evidence are recorded in
[`output_manifest.csv`](output_manifest.csv) and
[`reproducibility_records/`](reproducibility_records/README.md).
A generated output is not automatically a fully verified manuscript item:
the manifest distinguishes output generation from numerical or visual
comparison with the manuscript. Figure S9 was redrawn from archived
reliability bins, rather than independently recomputing its bin summaries.
The two-stage verification is not a new clean-environment restore test
of the subsequently supplemented lockfile.

For a first reproduction, use a fresh checkout and the full command:

```bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all
```

## Citation

Software citation metadata are provided in
[`CITATION.cff`](CITATION.cff).

The previous single-version software archive (v1.0.2) is available on Zenodo:

[https://doi.org/10.5281/zenodo.21878086](https://doi.org/10.5281/zenodo.21878086)

The verified two-version code is being prepared for version 2.0.0. The version-specific DOI and release date will be added after the new archive is created; the previous DOI does not identify the current code.

## License

The analysis code in this repository is licensed under the [MIT License](LICENSE).

Third-party datasets remain subject to the terms and conditions of their original providers.

## Generative AI Use

Generative AI (ChatGPT) was used to assist with reviewing, modifying, and organizing portions of the R code and repository documentation. Scientific and methodological decisions, interpretation of results, and responsibility for verifying the code and analyses remain with the authors.
