here::i_am("run_all.R")

# Legacy single-step compatibility. The default entry point now runs
# both documentary input versions, while --only and --clean remain
# available to reproduce a specific historical workflow stage.
legacy_arguments <- commandArgs(trailingOnly = TRUE)
if (any(grepl("^--only=", legacy_arguments)) ||
    "--clean" %in% legacy_arguments ||
    "--skip-shared" %in% legacy_arguments) {
  source(here::here("Code", "Workflow", "run_single_version.R"),
         local = FALSE)
  quit(save = "no", status = 0L)
}

# Independent, fully versioned reproductions:
#   inferred-zero = primary reconstruction (Original + documented zeros)
#   original      = sensitivity reconstruction (temperature records only)
#
# All figure, supplementary, calibration, kriging, posterior, validation
# and log outputs remain in separate workspaces under:
#   Output/Reconstructions/inferred-zero/Output/
#   Output/Reconstructions/original/Output/
#
# The independent LME products and penalized prior are prepared ONCE:
#   Output/Reconstructions/shared/Output/Intermediate/{LME,Prior}/
# Both versioned workspaces link those directories read-only in intent.
#
# Usage (from the real repository root):
#   Rscript --vanilla run_all.R --all
#   Rscript --vanilla run_all.R --prepare-shared
#   Rscript --vanilla run_all.R --variant=inferred-zero
#   Rscript --vanilla run_all.R --variant=original
#   Rscript --vanilla run_all.R --compare-only
#   Rscript --vanilla run_all.R --all --u=0
#
# In full mode, u is estimated from Original-only blocked CV, automatically
# after the shared LME/prior preparation. Smoke mode uses u=0 by default
# and must not be used for manuscript results.
# A --all or --variant run replaces that version's generated outputs
# (including snapshots) while preserving shared LME/Prior and the verified
# Original-input observation-variance CV cache.
# Figure S9 is rendered once from the archived temperature-only reliability bins.
# This controller does not change the statistical methods.

arguments <- commandArgs(trailingOnly = TRUE)
choices <- c("--all", "--prepare-shared", "--compare-only",
             "--rebuild-shared")
variant_arg <- grep("^--variant=", arguments, value = TRUE)
u_arg <- grep("^--u=", arguments, value = TRUE)
unknown <- arguments[
  !arguments %in% choices &
  !grepl("^--variant=", arguments) &
  !grepl("^--u=", arguments)
]
if (length(unknown) ||
    length(variant_arg) > 1L || length(u_arg) > 1L) {
  stop("Unknown or repeated arguments: ",
       paste(c(unknown, variant_arg[-1L], u_arg[-1L]),
             collapse = ", "))
}
actions <- c(
  all = "--all" %in% arguments,
  prepare_shared = "--prepare-shared" %in% arguments,
  compare_only = "--compare-only" %in% arguments,
  variant = length(variant_arg) == 1L
)
if (sum(actions) > 1L) {
  stop("Choose one action: --all, --prepare-shared, --variant=..., ",
       "or --compare-only.")
}
if (!any(actions)) actions["all"] <- TRUE
requested_variant <- if (actions["variant"]) {
  sub("^--variant=", "", variant_arg)
} else {
  ""
}
if (actions["variant"] &&
    !requested_variant %in% c("inferred-zero", "original")) {
  stop("--variant must be inferred-zero or original.")
}
if ("--rebuild-shared" %in% arguments && actions["compare_only"]) {
  stop("--rebuild-shared is not meaningful with --compare-only.")
}

repository_root <- here::here()
reconstruction_root <- file.path(
  repository_root, "Output", "Reconstructions"
)
rscript <- Sys.which("Rscript")
if (!nzchar(rscript)) stop("Rscript was not found on PATH.")
reproduction_mode <- Sys.getenv("REPRODUCTION_MODE", unset = "full")
if (!reproduction_mode %in% c("full", "smoke")) {
  stop("REPRODUCTION_MODE must be full or smoke.")
}
# Check the additional figure-rendering dependencies before starting a full run.
if (actions["all"]) {
  python3 <- Sys.which("python3")
  if (!nzchar(python3) || !nzchar(Sys.which("pdflatex"))) {
    stop("Figure S9 requires python3 and pdfLaTeX. See Code/README.md (Figure S9).")
  }
}
if (nzchar(Sys.getenv("WORLDCLIM_OFFSETS_FILE", unset = ""))) {
  stop("The versioned common run uses the repository's prepared ",
       "WorldClim offsets. Unset WORLDCLIM_OFFSETS_FILE so the ",
       "shared-input fingerprint matches the actual data.")
}
# Calendar holdout settings are for cross-validation, not a full
# reconstruction. Never allow inherited terminal exports to silently
# restrict the historical source years or reroute calibration output.
Sys.unsetenv(c(
  "REACHES_CV_HOLDOUT_START", "REACHES_CV_HOLDOUT_END",
  "REACHES_CV_CALIBRATION_OUTPUT_DIR", "REACHES_CV_ONLY_FOLD",
  "REACHES_CV_REUSE_CITY_KRIGING"
))
if (actions["all"] || actions["variant"] ||
    actions["prepare_shared"]) {
  dir.create(reconstruction_root, recursive = TRUE, showWarnings = FALSE)
}

# Resolve the common observation variance only AFTER the shared LME/prior
# exist. A full run fits Original-input blocked CV automatically when needed.
fixed_u <- NA_real_
variance_source <- ""
u_option <- if (length(u_arg)) {
  sub("^--u=", "", u_arg[1L])
} else if (identical(reproduction_mode, "smoke")) {
  "0"
} else {
  "from-cv"
}

is_link <- function(path) {
  link <- Sys.readlink(path)
  length(link) == 1L && !is.na(link) && nzchar(link)
}
make_link <- function(target, path) {
  if (!file.exists(target) && !dir.exists(target)) {
    stop("Link source does not exist: ", target)
  }
  if (file.exists(path) || dir.exists(path) || is_link(path)) {
    if (is_link(path) &&
        identical(normalizePath(path, winslash = "/"),
                  normalizePath(target, winslash = "/"))) {
      return(invisible(NULL))
    }
    stop("Refusing to overwrite nonmatching workspace entry: ", path)
  }
  if (!file.symlink(target, path)) {
    stop("Could not link workspace source ", target, " to ", path)
  }
  invisible(NULL)
}

# A local Data/Valid folder prevents any run from mutating the
# Git-tracked validation files in the actual repository. All other
# Data entries are input-only links to the exact same source files.
prepare_workspace <- function(name) {
  workspace <- file.path(reconstruction_root, name)
  dir.create(workspace, recursive = TRUE, showWarnings = FALSE)
  file.create(file.path(workspace, ".here"))
  make_link(file.path(repository_root, "Code"),
            file.path(workspace, "Code"))
  make_link(file.path(repository_root, "renv"),
            file.path(workspace, "renv"))
  make_link(file.path(repository_root, "renv.lock"),
            file.path(workspace, "renv.lock"))
  profile <- file.path(repository_root, ".Rprofile")
  if (file.exists(profile)) {
    # Copy rather than link a writable startup file into the source tree.
    profile_copy <- file.path(workspace, ".Rprofile")
    if (!file.copy(profile, profile_copy, overwrite = TRUE)) {
      stop("Unable to copy renv startup profile to ", workspace)
    }
  }
  run_from <- file.path(repository_root, "Code", "Workflow",
                        "run_single_version.R")
  run_to <- file.path(workspace, "run_all.R")
  if (!file.copy(run_from, run_to, overwrite = TRUE)) {
    stop("Could not copy run_all.R into ", workspace)
  }

  data_dir <- file.path(workspace, "Data")
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  original_data <- file.path(repository_root, "Data")
  entries <- list.files(original_data, all.files = TRUE,
                        no.. = TRUE, full.names = TRUE)
  for (entry in entries) {
    if (basename(entry) != "Valid") {
      make_link(entry, file.path(data_dir, basename(entry)))
    }
  }
  dir.create(file.path(data_dir, "Valid"), showWarnings = FALSE)

  out_dir <- file.path(workspace, "Output")
  dir.create(file.path(out_dir, "Intermediate"),
             recursive = TRUE, showWarnings = FALSE)
  if (name != "shared") {
    shared_intermediate <- file.path(
      reconstruction_root, "shared", "Output", "Intermediate"
    )
    for (item in c("LME", "Prior")) {
      make_link(
        file.path(shared_intermediate, item),
        file.path(out_dir, "Intermediate", item)
      )
    }
  }
  workspace
}

common_outputs <- c(
  file.path("LME", "lme_annual_1368_1911.rds"),
  file.path("LME", "lme_city3_annual_1368_1911.csv"),
  file.path("LME", "lme_ensemble_mean_1368_1911.csv"),
  file.path("LME", "WorldClim_Corrected",
            "lme_city3_annual_1368_1911.csv"),
  file.path("LME", "WorldClim_Corrected",
            "lme_land_grid_corrected_annual_1368_1911.rds"),
  file.path("Prior", c(
    "mtB.csv", "muB.csv", "rtB.csv",
    "mtS.csv", "muS.csv", "rtS.csv",
    "mtH.csv", "muH.csv", "rtH.csv"
  ))
)
common_root <- file.path(
  reconstruction_root, "shared", "Output", "Intermediate"
)
common_manifest <- file.path(
  reconstruction_root, "shared", "shared_inputs_manifest.rds"
)

# The inputs and source code that determine the independent LME/prior
# outputs are fingerprinted. Changing them requires an explicit
# --rebuild-shared, preventing silent reuse of stale prior parameters.
dependency_files <- c(
  file.path(repository_root, "Code", "Prior.R"),
  file.path(repository_root, "Code", "DataPreparation",
            "prepare_lme_annual.R"),
  file.path(repository_root, "Code", "DataPreparation",
            "prepare_worldclim_bias_correction.R"),
  file.path(repository_root, "Data", "WorldClim",
            "worldclim_offsets_all_269.csv"),
  file.path(repository_root, "Data", "LME data",
            paste0("a", 1:13, ".csv.gz")),
  file.path(repository_root, "renv.lock")
)
missing_dependencies <- dependency_files[!file.exists(dependency_files)]
if ((actions["all"] || actions["variant"] ||
     actions["prepare_shared"]) && length(missing_dependencies)) {
  stop("Missing input(s) for shared LME/prior generation:\n",
       paste(missing_dependencies, collapse = "\n"))
}
# The shared LME/Prior can be reused by either execution mode.
# Keep source-code/input and output fingerprints independent of
# REPRODUCTION_MODE. Existing manifests containing a legacy mode
# field remain valid if the actual dependencies and outputs match.
common_fingerprint <- function() {
  list(
    inputs = unname(tools::md5sum(dependency_files)),
    paths = dependency_files
  )
}
shared_fingerprint_matches <- function(saved, current) {
  is.list(saved) &&
    identical(saved$inputs, current$inputs) &&
    identical(saved$paths, current$paths)
}

run_in_workspace <- function(workspace, args) {
  previous <- getwd()
  on.exit(setwd(previous), add = TRUE)
  setwd(workspace)
  status <- system2(
    rscript,
    args = c("--vanilla", shQuote(file.path(workspace, "run_all.R")),
             args),
    stdout = "", stderr = "", wait = TRUE
  )
  if (!identical(as.integer(status), 0L)) {
    stop("Workflow failed in ", workspace, " (status ", status, "). ",
         "Read the step logs under Output/Logs in that workspace.")
  }
  invisible(NULL)
}
run_script_in_workspace <- function(workspace, script, args) {
  previous <- getwd()
  on.exit(setwd(previous), add = TRUE)
  setwd(workspace)
  status <- system2(
    rscript,
    args = c("--vanilla", shQuote(file.path(workspace, script)),
             args),
    stdout = "", stderr = "", wait = TRUE
  )
  if (!identical(as.integer(status), 0L)) {
    stop("Script failed: ", script, " in ", workspace)
  }
  invisible(NULL)
}

prepare_shared <- function(rebuild = FALSE) {
  present <- all(file.exists(file.path(common_root, common_outputs)))
  previous <- if (file.exists(common_manifest)) {
    readRDS(common_manifest)
  } else {
    NULL
  }
  current <- common_fingerprint()
  matching <- present &&
    is.list(previous) &&
    shared_fingerprint_matches(previous$fingerprint, current) &&
    identical(
      previous$output_md5,
      unname(tools::md5sum(
        file.path(common_root, common_outputs)
      ))
    )
  if (matching && !rebuild) {
    message("Reusing the verified independent LME and prior (once).")
    return(invisible(NULL))
  }
  # Without a completed manifest, a previous run may have stopped during
  # preparation or immediately after writing the last city outputs.
  # Re-enter preparation; Prior.R validates its own checkpoints before reuse.
  if (present && !rebuild && file.exists(common_manifest)) {
    stop("Existing shared LME/prior outputs do not match the ",
         "current input and code fingerprint. Use --rebuild-shared ",
         "deliberately, then rerun BOTH documentary-input versions.")
  }

  workspace <- prepare_workspace("shared")
  if (rebuild) {
    for (part in c("LME", "Prior")) {
      old <- file.path(common_root, part)
      if (is_link(old)) {
        stop("Shared output unexpectedly contains a symlink: ", old)
      }
      if (dir.exists(old)) unlink(old, recursive = TRUE)
    }
    if (file.exists(common_manifest)) file.remove(common_manifest)
  }
  Sys.setenv(
    REPRODUCTION_MODE = reproduction_mode,
    REACHES_VERSIONED_RUN = "shared",
    REACHES_TEMPERATURE_INPUT = "original",
    REACHES_EXTRA_VARIANCE_FIXED = "",
    REACHES_EXTRA_VARIANCE_FILE = ""
  )
  for (step in c("prepare_lme", "correct_lme_city", "prior")) {
    message("\nShared preparation: ", step)
    run_in_workspace(workspace, paste0("--only=", step))
  }
  missing <- file.path(common_root, common_outputs)[
    !file.exists(file.path(common_root, common_outputs))
  ]
  if (length(missing)) {
    stop("Shared LME/prior preparation was incomplete:\n",
         paste(missing, collapse = "\n"))
  }
  manifest_tmp <- tempfile(pattern = ".shared-manifest-",
                           tmpdir = dirname(common_manifest))
  on.exit(unlink(manifest_tmp), add = TRUE)
  saveRDS(
    list(fingerprint = current,
         created = Sys.time(),
         output_md5 = unname(tools::md5sum(
           file.path(common_root, common_outputs)
         ))),
    manifest_tmp
  )
  if (!file.rename(manifest_tmp, common_manifest)) {
    stop("Could not finalize shared manifest: ", common_manifest)
  }
  message("Shared prior has been generated ONCE.")
  invisible(NULL)
}

check_shared <- function() {
  if (!file.exists(common_manifest) ||
      !all(file.exists(file.path(common_root, common_outputs)))) {
    stop("Shared LME and prior missing; use --prepare-shared or --all.")
  }
  previous <- readRDS(common_manifest)
  if (!shared_fingerprint_matches(previous$fingerprint,
                                  common_fingerprint()) ||
      !identical(previous$output_md5,
                 unname(tools::md5sum(
                   file.path(common_root, common_outputs)
                 )))) {
    stop("Shared prior/LME inputs changed. Use --rebuild-shared ",
         "and rerun both versions.")
  }
}


# CV is a necessary upstream estimator under the default full manuscript
# model, not an optional validation script. Fit it for recorded temperatures
# only, using the *same* LME/prior as the two versioned reconstructions.
# Fingerprints prevent silent reuse when the documentary source, CV
# implementation, or shared LME/prior inputs change.
resolve_variance <- function() {
  if (!identical(u_option, "from-cv")) {
    value <- suppressWarnings(as.numeric(u_option))
    if (length(value) != 1L || !is.finite(value) || value < 0) {
      stop("--u must be from-cv or a finite nonnegative number.")
    }
    fixed_u <<- value
    variance_source <<- if (identical(reproduction_mode, "smoke") &&
                             length(u_arg) == 0L) {
      "smoke_only_zero_not_for_manuscript"
    } else {
      paste0("explicit:", u_option)
    }
    return(invisible(NULL))
  }

  check_shared()
  original_workspace <- prepare_workspace("original")
  cv_file <- file.path(original_workspace, "Output", "Intermediate",
                       "ObservationVariance", "original", "selected_u.csv")
  temperature_source <- file.path(
    repository_root, "Data", "temperature index value.v1.xlsx"
  )
  cv_script <- file.path(repository_root, "Code", "cv_observation_variance.R")
  calibration_script <- file.path(repository_root, "Code",
                                  "prepare_calibration.R")
  expected_source_md5 <- unname(tools::md5sum(temperature_source))
  expected_cv_md5 <- unname(tools::md5sum(cv_script))
  expected_calibration_md5 <- unname(tools::md5sum(calibration_script))
  expected_shared_md5 <- unname(tools::md5sum(common_manifest))
  expected_mc_size <- suppressWarnings(as.integer(Sys.getenv(
    "REACHES_CV_MC_SIZE", unset = "100000"
  )))
  expected_engine <- Sys.getenv("REACHES_CV_CALIBRATION_ENGINE",
                                unset = "analytic")

  read_selection <- function() {
    if (!file.exists(cv_file)) return(NULL)
    tryCatch(read.csv(cv_file, stringsAsFactors = FALSE,
                      check.names = FALSE), error = function(e) NULL)
  }
  selection_matches <- function(x) {
    required <- c("selected_u", "temperature_input_mode",
                  "temperature_source_md5", "number_of_folds",
                  "variance_units", "measurement_projection_method",
                  "lme_prior_source", "mc_size", "calibration_engine",
                  "calibration_script_md5", "cv_script_md5",
                  "shared_manifest_md5")
    if (is.null(x) || nrow(x) != 1L ||
        !all(required %in% names(x))) return(FALSE)
    u <- suppressWarnings(as.numeric(x$selected_u[1L]))
    length(u) == 1L && is.finite(u) && u >= 0 &&
      identical(as.character(x$temperature_input_mode[1L]), "original") &&
      identical(as.character(x$temperature_source_md5[1L]),
                expected_source_md5) &&
      identical(as.integer(x$number_of_folds[1L]), 5L) &&
      identical(as.character(x$variance_units[1L]), "celsius_squared") &&
      identical(as.character(x$measurement_projection_method[1L]),
                "empirical_reference_joint_mc_v1") &&
      identical(as.character(x$lme_prior_source[1L]), "generated") &&
      identical(as.integer(x$mc_size[1L]), expected_mc_size) &&
      identical(as.character(x$calibration_engine[1L]), expected_engine) &&
      identical(as.character(x$calibration_script_md5[1L]),
                expected_calibration_md5) &&
      identical(as.character(x$cv_script_md5[1L]), expected_cv_md5) &&
      identical(as.character(x$shared_manifest_md5[1L]), expected_shared_md5)
  }

  chosen <- read_selection()
  if (!selection_matches(chosen)) {
    message("\nEstimating Original-input measurement variance via ",
            "five-block CV (before either reconstruction).")
    Sys.setenv(
      REACHES_TEMPERATURE_INPUT = "original",
      REACHES_CV_PROJECTION_METHOD = "empirical_reference_joint_mc_v1",
      REACHES_CV_SHARED_MANIFEST_MD5 = expected_shared_md5
    )
    run_script_in_workspace(
      original_workspace, "Code/cv_observation_variance.R", character()
    )
    chosen <- read_selection()
    if (!selection_matches(chosen)) {
      stop("Original blocked-CV output is missing or inconsistent: ",
           cv_file)
    }
  } else {
    message("Reusing verified five-block Original observation-variance CV.")
  }

  fixed_u <<- as.numeric(chosen$selected_u[1L])
  variance_source <<- normalizePath(cv_file, winslash = "/")
  message("Common Original-input observation variance: u = ",
          signif(fixed_u, 7), " Celsius^2.")
}

# Remove only generated version-specific outputs, not linked shared data.
clear_generated_contents <- function(path, preserve = character()) {
  if (!dir.exists(path)) return(invisible(NULL))
  if (is_link(path)) stop("Refusing to clear linked directory: ", path)
  entries <- list.files(path, all.files = TRUE, no.. = TRUE,
                        full.names = TRUE)
  to_remove <- entries[!basename(entries) %in% preserve]
  if (any(vapply(to_remove, is_link, logical(1)))) {
    stop("Refusing to clear symlinked output under: ", path)
  }
  for (entry in to_remove) {
    unlink(entry, recursive = TRUE, force = TRUE)
    if (file.exists(entry) || dir.exists(entry) || is_link(entry)) {
      stop("Could not replace generated output: ", entry)
    }
  }
  invisible(NULL)
}

reset_variant_outputs <- function(name) {
  if (!name %in% c("original", "inferred-zero")) {
    stop("Unknown reconstruction version: ", name)
  }
  workspace <- prepare_workspace(name)
  output_dir <- file.path(workspace, "Output")
  intermediate_dir <- file.path(output_dir, "Intermediate")
  if (is_link(output_dir) || is_link(intermediate_dir)) {
    stop("Refusing to clear a linked version output: ", workspace)
  }
  # LME and Prior are links to the shared workspace. Keep both links.
  # Original observation-variance CV, including selected_u.csv, also
  # remains available to be verified/reused on the next full run.
  clear_generated_contents(
    intermediate_dir,
    preserve = c("LME", "Prior",
                 if (name == "original") "ObservationVariance"
                 else character())
  )
  clear_generated_contents(output_dir, preserve = "Intermediate")
  manifest <- file.path(workspace, "version_manifest.csv")
  if (is_link(manifest)) {
    stop("Refusing to remove linked version manifest: ", manifest)
  }
  if (file.exists(manifest)) {
    unlink(manifest)
    if (file.exists(manifest)) {
      stop("Could not replace version manifest: ", manifest)
    }
  }
  message("Replacing generated ", name, " outputs; shared LME/Prior ",
          "and Original observation-variance CV remain available.")
  invisible(NULL)
}

run_variant <- function(name) {
  check_shared()
  temperature_mode <- if (name == "inferred-zero") "augmented" else "original"
  workspace <- prepare_workspace(name)
  Sys.setenv(
    REPRODUCTION_MODE = reproduction_mode,
    REACHES_VERSIONED_RUN = name,
    REACHES_TEMPERATURE_INPUT = temperature_mode,
    REACHES_WRITE_VALIDATION_COPY = "0",
    REACHES_MEASUREMENT_PROJECTION_METHOD =
      "empirical_reference_joint_mc_v1",
    REACHES_EXTRA_VARIANCE_FIXED = sprintf("%.17g", fixed_u),
    REACHES_EXTRA_VARIANCE_FILE = ""
  )
  message("\nStarting ", name, " full reconstruction ",
          "(shared LME/prior reused; original measurement equation).")
  run_in_workspace(workspace, "--skip-shared")

  manifest_file <- file.path(workspace, "version_manifest.csv")
  result <- data.frame(
    variant = name,
    documentary_input = temperature_mode,
    role = if (name == "inferred-zero") {
      "primary_inferred_zero"
    } else {
      "original_record_sensitivity"
    },
    shared_prior_dir = file.path(common_root, "Prior"),
    shared_lme_dir = file.path(common_root, "LME"),
    shared_manifest_md5 = unname(tools::md5sum(common_manifest)),
    fixed_u = fixed_u,
    u_source = variance_source,
    projection_method = "empirical_reference_joint_mc_v1",
    reproduction_mode = reproduction_mode,
    completed_at = as.character(Sys.time())
  )
  write.csv(result, manifest_file, row.names = FALSE)
  message("Reconstruction complete: ", workspace, "/Output")

  # Full-grid snapshot also contains all three city reconstructions.
  for (stage in c("city", "grid")) {
    run_script_in_workspace(
      workspace,
      "Code/Workflow/snapshot_augmentation_reconstruction.R",
      c(temperature_mode, stage)
    )
  }
  invisible(NULL)
}

compare_versions <- function() {
  manifests <- lapply(c("inferred-zero", "original"), function(name) {
    p <- file.path(reconstruction_root, name, "version_manifest.csv")
    if (!file.exists(p)) stop("Missing completed version manifest: ", p)
    m <- read.csv(p, stringsAsFactors = FALSE)
    if (nrow(m) != 1L ||
        !identical(as.character(m$variant[1L]), name)) {
      stop("Invalid version metadata for ", name)
    }
    m
  })
  a <- manifests[[1L]]
  b <- manifests[[2L]]
  same <- c("shared_manifest_md5", "fixed_u", "projection_method",
            "reproduction_mode")
  if (!all(same %in% names(a)) || !all(same %in% names(b)) ||
      !identical(as.list(a[1L, same]), as.list(b[1L, same])) ||
      !identical(as.character(a$role[1L]), "primary_inferred_zero") ||
      !identical(as.character(b$role[1L]),
                 "original_record_sensitivity")) {
    stop("Version manifests are not compatible; the two runs must ",
         "use the same LME/prior, fixed u, projection and mode.")
  }
  # Replace the previous comparison outputs, not the shared reconstruction.
  comparison_dir <- file.path(reconstruction_root, "Comparison")
  if (is_link(comparison_dir)) {
    stop("Refusing to clear linked comparison output: ", comparison_dir)
  }
  clear_generated_contents(comparison_dir)
  Sys.setenv(REACHES_COMPARISON_VERSION_ROOT = reconstruction_root)
  for (stage in c("city", "grid")) {
    message("\nComparing ", stage, " reconstructions ...")
    previous <- getwd()
    status <- system2(
      rscript,
      args = c(
        "--vanilla",
        shQuote(file.path(
          repository_root,
          "Code", "Supplementary", "FigureS6-8.R"
        )),
        stage
      ),
      stdout = "", stderr = "", wait = TRUE
    )
    if (!identical(as.integer(status), 0L)) {
      stop("Comparison failed for ", stage,
           "; inspect the versioned snapshot manifests.")
    }
  }
  message("Main figures: ", file.path(
    reconstruction_root, "inferred-zero", "Output"
  ))
  message("Original sensitivity figures: ", file.path(
    reconstruction_root, "original", "Output"
  ))
  message("Comparisons: ", file.path(
    reconstruction_root, "Comparison"
  ))
}

build_figure_s9 <- function() {
  script <- file.path(repository_root, "Code", "Supplementary", "FigureS9.py")
  output <- file.path(reconstruction_root, "original", "Output",
                      "Supplementary", "FigureS9.pdf")
  message("\nRendering Figure S9 from archived temperature-only reliability bins.")
  status <- system2(
    python3,
    args = c(shQuote(script), "--repository", shQuote(repository_root),
             "--output", shQuote(output)),
    stdout = "", stderr = "", wait = TRUE
  )
  if (!identical(as.integer(status), 0L) || !file.exists(output) ||
      file.info(output)$size <= 0) {
    stop("Figure S9 rendering failed. See Code/README.md (Figure S9).")
  }
  message("Figure S9: ", output)
  invisible(NULL)
}

if (actions["compare_only"]) {
  compare_versions()
} else {
  prepare_shared(rebuild = "--rebuild-shared" %in% arguments)
  if (actions["all"] || actions["variant"]) resolve_variance()
  if (actions["all"]) {
    # Clear both variants before rebuilding either, so failed reruns do
    # not leave an old version appearing comparable to a new one.
    reset_variant_outputs("inferred-zero")
    reset_variant_outputs("original")
    run_variant("inferred-zero")
    run_variant("original")
    compare_versions()
    build_figure_s9()
  } else if (actions["variant"]) {
    reset_variant_outputs(requested_variant)
    run_variant(requested_variant)
  }
}
