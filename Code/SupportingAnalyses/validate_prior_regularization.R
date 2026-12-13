here::i_am("Code/SupportingAnalyses/validate_prior_regularization.R")

# Fixed-lambda diagnostic only. No reconstruction files or checkpoints
# are written. The old model is read from the immutable v2.0.2 commit.
root <- here::here()
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || (length(args) && !startsWith(args, "--baseline-dir="))) {
  stop("Usage: Rscript --vanilla Code/SupportingAnalyses/validate_prior_regularization.R [--baseline-dir=/path/to/Intermediate]")
}
baseline <- if (length(args)) path.expand(sub("^--baseline-dir=", "", args)) else
  here::here("Output", "Reconstructions", "shared", "Output", "Intermediate")
old_city_file <- file.path(baseline, "LME", "WorldClim_Corrected", "lme_city3_annual_1368_1911.csv")
old_grid_file <- file.path(baseline, "LME", "lme_annual_1368_1911.rds")
lambda_file <- file.path(baseline, "Prior", "prior_best_lambdas.csv")
needed <- c(old_city_file, old_grid_file, lambda_file)
if (any(!file.exists(needed))) {
  stop("Missing v2.0.2 baseline intermediates; supply --baseline-dir=... before rebuilding: ",
       paste(needed[!file.exists(needed)], collapse = "; "))
}

source(here::here("Code", "DataPreparation", "station_config.R"))
stations <- station_config()
years <- 1368:1911
# Evaluate only named function assignments, not a script's top-level workflow.
load_functions <- function(exprs, names) {
  env <- new.env(parent = globalenv())
  for (nm in names) {
    matches <- Filter(function(x) {
      is.call(x) && length(x) == 3L &&
        identical(x[[1L]], as.name("<-")) &&
        identical(x[[2L]], as.name(nm)) &&
        is.call(x[[3L]]) && identical(x[[3L]][[1L]], as.name("function"))
    }, as.list(exprs))
    if (length(matches) != 1L) stop("Cannot find unique function: ", nm)
    eval(matches[[1L]], envir = env)
  }
  env
}

model_functions <- c("build_D", "ell_one_series", "compute_St", "solve_r2_cubic",
                     "update_M", "update_mu", "update_r2", "fit_theta_once")
git <- Sys.which("git")
if (!nzchar(git)) stop("Git is required to read the archived v2.0.2 implementation.")
old_ref <- "c0a102c51fedd0f3ebcfce6ae59e3ec7797d5ab5"
old_src <- system2(git, c("-C", shQuote(root), "show",
  paste0(old_ref, ":Code/Prior.R")), stdout = TRUE)
if (!is.null(attr(old_src, "status"))) stop("Cannot read v2.0.2 Prior.R; fetch repository history.")
old_model <- load_functions(parse(text = old_src), model_functions)
new_model <- load_functions(parse(file = here::here("Code", "Prior.R")), model_functions)
grid_model <- load_functions(parse(file = here::here("Code", "Assimilation_grid.R")), model_functions)
# Verify identical implementation in city and grid, ignoring formatting.
for (nm in model_functions) {
  stopifnot(identical(formals(new_model[[nm]]), formals(grid_model[[nm]])),
            identical(body(new_model[[nm]]), body(grid_model[[nm]])))
}
# Independent local checks: initial variance is floor-bounded S1 and
# the innovation update cannot depend on the previous initial variance.
Xtest <- rbind(c(0, 1, 2, 3), c(1, 2, 1, 3), c(2, 2, 3, 4), c(2, 4, 3, 5))
mutest <- rowMeans(Xtest)
Mtest <- c(0.3, 0.2, 0.1)
rtest <- c(1, 0.5, 0.7, 0.8)
a <- new_model$update_r2(Xtest, mutest, Mtest, rtest, 100)
rtest[1L] <- 50
b <- new_model$update_r2(Xtest, mutest, Mtest, rtest, 100)
stopifnot(isTRUE(all.equal(a, b, tolerance = 1e-12)),
          abs(a[1L] - mean((Xtest[1L, ] - mutest[1L])^2)) < 1e-12)
Xfloor <- Xtest
Xfloor[1L, ] <- 1
floor_fit <- new_model$update_r2(Xfloor, rowMeans(Xfloor), Mtest, rtest, 100)
stopifnot(floor_fit[1L] == 1e-10)
# T=2 has a single unpenalized innovation variance.
short <- Xtest[1:2, , drop = FALSE]
s2 <- new_model$compute_St(short, rowMeans(short), Mtest[1L])
stopifnot(isTRUE(all.equal(new_model$update_r2(short, rowMeans(short),
  Mtest[1L], c(1, 1), 100), pmax(s2, 1e-10), tolerance = 1e-12)))

old_city <- read.csv(old_city_file, stringsAsFactors = FALSE)
lambdas <- read.csv(lambda_file, stringsAsFactors = FALSE)
stopifnot(all(c("city", "long", "lati", "year", "member", "temperature_kelvin") %in% names(old_city)),
          nrow(old_city) == 3L * 544L * 13L,
          !anyDuplicated(old_city[c("city", "year", "member")]),
          all(is.finite(old_city$temperature_kelvin)),
          all(c("city", "lambda1", "lambda2", "lambda3") %in% names(lambdas)),
          nrow(lambdas) == 3L, setequal(lambdas$city, stations$city))
old_stations <- stations
old_stations$lat[old_stations$city == "HongKong"] <- 22.333
old_coords <- unique(old_city[c("city", "long", "lati")])
ix <- match(old_stations$city, old_coords$city)
stopifnot(nrow(old_coords) == 3L, !anyNA(ix),
          all(abs(old_coords$long[ix] - old_stations$long) < 1e-8),
          all(abs(old_coords$lati[ix] - old_stations$lat) < 1e-8))

# Obtain new station series without overwriting the baseline or preparing
# the whole LME pipeline. The exact production spline and native annual
# archive are used; first reproduce the old corrected city temperatures.
archive <- readRDS(old_grid_file)
members <- as.character(archive$members)
stopifnot(identical(archive$units, "Kelvin"),
          identical(as.integer(archive$years), years),
          length(members) == 13L, !anyDuplicated(members),
          identical(as.integer(dim(archive$annual_kelvin)), c(266L, 544L, 13L)),
          all(is.finite(archive$annual_kelvin)))
spline <- load_functions(parse(file = here::here("Code", "DataPreparation",
  "prepare_worldclim_bias_correction.R")), c("lme_coordinate_key", "build_lme_spline_operator"))
native <- archive$coordinates[, c("long", "lati")]
offsets <- read.csv(here::here("Data", "WorldClim", "worldclim_offsets_all_269.csv"),
                    stringsAsFactors = FALSE)
oi <- match(stations$city, offsets$site)
stopifnot(!anyNA(oi), all(offsets$worldclim_available[oi]),
          all(abs(offsets$longitude[oi] - stations$long) < 1e-8),
          all(abs(offsets$latitude[oi] - stations$lat) < 1e-8))
old_offsets <- offsets$d_C[oi]
old_offsets[stations$city == "HongKong"] <- 0.630806098627374
targets <- rbind(data.frame(long = old_stations$long, lati = old_stations$lat),
                 data.frame(long = stations$long, lati = stations$lat))
op <- spline$build_lme_spline_operator(native, targets)$operator
pred <- op %*% matrix(archive$annual_kelvin, nrow = 266L)
old_pred <- array(sweep(pred[1:3, , drop = FALSE], 1L, old_offsets, "+"),
                  dim = c(3L, 544L, 13L))
new_pred <- array(sweep(pred[4:6, , drop = FALSE], 1L, offsets$d_C[oi], "+"),
                  dim = c(3L, 544L, 13L))

get_old_matrix <- function(city) {
  z <- old_city[old_city$city == city, , drop = FALSE]
  # Match the exact lexicographic member ordering used by Prior.R.
  sorted_members <- sort(members)
  stopifnot(nrow(z) == 544L * 13L, setequal(z$member, sorted_members))
  vapply(sorted_members, function(m) {
    q <- z[z$member == m, ]
    stopifnot(nrow(q) == 544L, setequal(q$year, years))
    q$temperature_kelvin[match(years, q$year)] - 273.15
  }, numeric(544L))
}
to_matrix <- function(a, i) {
  matrix(a[i, , match(sort(members), members), drop = FALSE] - 273.15,
         nrow = 544L, ncol = 13L)
}
prior_variance <- function(f) {
  v <- f$r2
  for (t in 2:length(v)) v[t] <- f$M[t-1L]^2 * v[t-1L] + f$r2[t]
  v
}
objective <- function(env, X, fit, l, innovations_only) {
  sum(vapply(seq_len(ncol(X)), function(j)
    env$ell_one_series(X[, j], fit$mu, fit$M, fit$r2), numeric(1))) +
    l[1L] * sum(diff(fit$M)^2) + l[2L] * sum(diff(fit$mu)^2) +
    l[3L] * sum(diff(if (innovations_only) fit$r2[-1L] else fit$r2)^2)
}
fit_model <- function(env, X, l, new) {
  f <- env$fit_theta_once(X, l[1L], l[2L], l[3L], max_iter = 100L, tol = 1e-6)
  stopifnot(all(is.finite(c(f$M, f$mu, f$r2, f$obj))), all(f$r2 >= 1e-10),
            abs(objective(env, X, f, l, new) - f$obj) <= 1e-7 * (1 + abs(f$obj)))
  if (new) {
    s1 <- mean((X[1L, ] - f$mu[1L])^2)
    stopifnot(abs(f$r2[1L] - max(s1, 1e-10)) < 1e-10,
              all(is.finite(f$objective_history)))
    increments <- diff(f$objective_history)
    if (any(increments > 1e-8 * (1 + abs(head(f$objective_history, -1L))))) {
      stop("Revised objective increased beyond numerical tolerance.")
    }
  }
  f
}
archived_parameter <- function(code, prefix, expected_years) {
  path <- file.path(baseline, "Prior", paste0(prefix, code, ".csv"))
  z <- read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  z <- z[z$coefficient == "Penalized ML", ]
  stopifnot(nrow(z) == length(expected_years), !anyDuplicated(z$year),
            setequal(z$year, expected_years))
  z$value[match(expected_years, z$year)]
}
rows <- list()
traces <- list()
details <- list()
for (i in seq_len(nrow(stations))) {
  city <- stations$city[i]
  message("Fixed-lambda audit: ", city)
  X <- get_old_matrix(city)
  Xnew <- to_matrix(new_pred, i)
  spline_error <- max(abs(X - to_matrix(old_pred, i)))
  stopifnot(spline_error <= 1e-5)
  l <- as.numeric(unlist(lambdas[lambdas$city == city, c("lambda1", "lambda2", "lambda3")]))
  stopifnot(length(l) == 3L, all(is.finite(l)), all(l >= 0))
  old <- fit_model(old_model, X, l, FALSE)
  old_fit_error <- max(abs(c(old$M - archived_parameter(stations$code[i], "mt", years[-length(years)]),
    old$mu - archived_parameter(stations$code[i], "mu", years),
    old$r2 - archived_parameter(stations$code[i], "rt", years))))
  if (!is.finite(old_fit_error) || old_fit_error > 1e-5) {
    stop("Old fit does not reproduce archived Prior at ", city, ": ", old_fit_error)
  }
  revised <- fit_model(new_model, X, l, TRUE)
  # For unchanged cities, use exactly the same old matrix to avoid roundoff.
  if (city != "HongKong") {
    stopifnot(max(abs(Xnew - X)) <= 1e-5)
    updated <- revised
  } else updated <- fit_model(new_model, Xnew, l, TRUE)
  for (scenario in c("regularization_only", "regularization_and_coordinates")) {
    new <- if (scenario == "regularization_only") revised else updated
    XX <- if (scenario == "regularization_only" || city != "HongKong") X else Xnew
    rows[[length(rows) + 1L]] <- data.frame(city = city, scenario = scenario,
      lambda1 = l[1L], lambda2 = l[2L], lambda3 = l[3L],
      old_spline_max_error_C = spline_error, old_fit_max_error = old_fit_error,
      max_input_change_C = max(abs(XX - X)),
      max_mu_change_C = max(abs(new$mu - old$mu)),
      max_M_change = max(abs(new$M - old$M)),
      old_r1_squared = old$r2[1L], new_r1_squared = new$r2[1L],
      r1_squared_change = new$r2[1L] - old$r2[1L],
      max_innovation_variance_change = max(abs(new$r2[-1L] - old$r2[-1L])),
      max_marginal_variance_change = max(abs(prior_variance(new) - prior_variance(old))),
      old_objective_under_old_penalty = old$obj,
      new_objective_under_new_penalty = new$obj,
      old_objective_under_new_penalty = if (scenario == "regularization_only")
        objective(new_model, X, old, l, TRUE) else NA_real_,
      old_iterations = old$iters, new_iterations = new$iters,
      old_converged = old$converged, new_converged = new$converged,
      max_objective_increase = max(c(0, diff(new$objective_history))))
    traces[[length(traces) + 1L]] <- data.frame(city = city, scenario = scenario,
      iteration = seq_along(new$objective_history) - 1L, objective = new$objective_history)
    details[[length(details) + 1L]] <- data.frame(city = city, scenario = scenario,
      year = years, old_mu = old$mu, new_mu = new$mu,
      old_M = c(old$M, NA_real_), new_M = c(new$M, NA_real_),
      old_r_squared = old$r2, new_r_squared = new$r2,
      old_marginal_variance = prior_variance(old), new_marginal_variance = prior_variance(new))
  }
}
summary <- do.call(rbind, rows)
out <- here::here("Output", "Stage3_Prior")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(summary, file.path(out, "stage3_fixed_lambda_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, traces), file.path(out, "stage3_objective_history.csv"), row.names = FALSE)
write.csv(do.call(rbind, details), file.path(out, "stage3_parameter_comparison.csv"), row.names = FALSE)
print(summary[, c("city", "scenario", "max_mu_change_C", "old_r1_squared",
                  "new_r1_squared", "new_converged")], row.names = FALSE)
if (any(!summary$new_converged)) warning("Some revised fits reached the iteration limit; review convergence before full CV.")
message("Stage 3 diagnostic complete: fixed-lambda fits and structural/numerical checks passed. Review the comparison CSVs before starting full CV.")
