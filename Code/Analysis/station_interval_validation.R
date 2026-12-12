# Table S10: station-specific and shared-year nominal 95% intervals.
# Import the original quantile-mapping functions without running the
# plotting script. No model is refitted and no reference figure is changed.
write_station_interval_comparison <- function(workspace = ".") {
  workspace <- normalizePath(workspace, mustWork = TRUE)
  p <- file.path(workspace, "Output")
  read <- function(path) {
    if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
    readr::read_csv(path, show_col_types = FALSE)
  }
  funcs <- new.env(parent = globalenv())
  needed <- c("Fx_hat", "FY_hat", "Fx_inv")
  for (expr in parse(file.path(workspace, "Code", "Figure7-8.R"))) {
    if (is.call(expr) && length(expr) == 3L &&
        identical(expr[[1L]], as.name("<-")) && is.symbol(expr[[2L]]) &&
        as.character(expr[[2L]]) %in% needed) eval(expr, funcs)
  }
  stopifnot(all(vapply(needed, exists, logical(1), envir = funcs, inherits = FALSE)))
  normalize_city <- function(x) tolower(gsub("[[:space:]_-]", "", x))
  q <- read(file.path(p, "Figure7-8", "Figure7-8_quantile_mapping_values.csv"))
  g <- read(file.path(p, "Figure10", "Figure10_plot_data.csv"))
  g <- g[g$Method == "Assimilated", c("city", "year", "GHCN")]
  l <- read(file.path(p, "Intermediate", "LME", "WorldClim_Corrected",
                      "lme_city3_annual_1368_1911.csv"))
  l$city <- normalize_city(l$city)
  l$member <- as.character(l$member)
  l <- l[l$year >= 1368 & l$year <= 1911, ]
  l <- l[order(l$city, l$member, l$year), ]
  cities <- c("Beijing", "Shanghai", "HongKong")
  matched <- setNames(lapply(cities, function(city) {
    z <- g[g$city == city, c("year", "GHCN")]
    z <- z[order(z$year), ]
    stopifnot(nrow(z) >= 2L, !anyDuplicated(z$year),
              all(is.finite(z$year)), all(is.finite(z$GHCN)))
    z
  }), cities)
  common_years <- sort(Reduce(intersect, lapply(matched, function(z) z$year)))
  stopifnot(length(common_years) >= 2L)
  # Enforce exactly the matched years already used for Table S9.
  metrics <- read(file.path(p, "Figure10", "Figure10_city_metrics.csv"))
  shared <- read(file.path(p, "Figure10", "Figure10_shared_years.csv"))
  stopifnot(identical(as.integer(common_years), as.integer(sort(shared$year))))
  summary_interval <- function(city, interval, g, lower, upper) {
    stopifnot(length(lower) == nrow(g), length(upper) == nrow(g),
              all(is.finite(c(lower, upper, g$GHCN))), all(lower <= upper))
    summarize <- function(i) {
      n <- sum(i)
      inside <- sum(g$GHCN[i] >= lower[i] & g$GHCN[i] <= upper[i])
      c(inside = inside, n = n, percent = 100 * inside / n,
        width_C = mean(upper[i] - lower[i]))
    }
    a <- summarize(rep(TRUE, nrow(g)))
    b <- summarize(g$year %in% common_years)
    data.frame(station = if (city == "HongKong") "Hong Kong" else city,
      interval = interval,
      station_specific_inside = a[["inside"]], station_specific_n = a[["n"]],
      station_specific_percent = a[["percent"]], station_specific_width_C = a[["width_C"]],
      common_years_inside = b[["inside"]], common_years_n = b[["n"]],
      common_years_percent = b[["percent"]], common_years_width_C = b[["width_C"]])
  }
  results <- list()
  for (city in cities) {
    message("Table S10 interval comparison: ", city)
    g <- matched[[city]]
    m <- metrics[metrics$city == city, ]
    stopifnot(nrow(m) == 4L, all(m$n_years == nrow(g)))
    a <- read(file.path(p, "Intermediate", "Assimilation", paste0("assimilation_", city, ".csv")))
    a <- a[order(a$year), ]
    stopifnot(identical(as.integer(a$year), 1368:1911),
              all(is.finite(a$prior_mean)),
              all(is.finite(a$prior_innovation_variance)),
              all(a$prior_innovation_variance >= 0),
              all(is.finite(head(a$transition_M, -1L))))
    j <- match(g$year, a$year)
    stopifnot(!anyNA(j), all(is.finite(a$smoothed_variance[j])),
              all(a$smoothed_variance[j] >= 0))
    # Unconditional marginal prior variance, not dynamic Kalman prediction.
    V <- numeric(nrow(a))
    V[1] <- a$prior_innovation_variance[1]
    for (t in 2:nrow(a)) {
      V[t] <- a$transition_M[t - 1L]^2 * V[t - 1L] + a$prior_innovation_variance[t]
    }
    half <- 1.96 * sqrt(V[j])
    results[[length(results) + 1L]] <- summary_interval(city, "Fitted prior", g,
      a$prior_mean[j] - half, a$prior_mean[j] + half)
    z <- q[q$city == city, ]
    z <- z[order(z$year), ]
    stopifnot(nrow(z) > 0L, !anyDuplicated(z$year),
              all(is.finite(z$reaches_index_mean)), all(is.finite(z$reaches_index_sd)),
              all(z$reaches_index_sd >= 0))
    k <- match(g$year, z$year)
    stopifnot(!anyNA(k))
    x <- l$temperature_kelvin[l$city == normalize_city(city)] - 273.15
    stopifnot(length(x) == 13L * 544L, all(is.finite(x)))
    bw <- np::npudistbw(dat = data.frame(x = x))
    transform <- function(y) funcs$Fx_inv(funcs$FY_hat(y, z$reaches_index_mean,
                                                      z$reaches_index_sd), x, bw)
    y <- z$reaches_index_mean[k]
    sd <- z$reaches_index_sd[k]
    point_error <- max(abs(transform(y) - z$mapped_temperature_celsius[k]))
    if (!is.finite(point_error) || point_error > 1e-4) {
      stop("Quantile-mapping point estimates do not reproduce for ", city,
           "; max absolute error: ", point_error)
    }
    results[[length(results) + 1L]] <- summary_interval(city, "Calibrated REACHES", g,
      transform(y - 1.96 * sd), transform(y + 1.96 * sd))
    half <- stats::qnorm(0.975) * sqrt(a$smoothed_variance[j])
    results[[length(results) + 1L]] <- summary_interval(city, "Assimilated", g,
      a$smoothed_temperature_celsius[j] - half, a$smoothed_temperature_celsius[j] + half)
  }
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  stopifnot(nrow(out) == 9L)
  file <- file.path(p, "Figure10", "Figure10_interval_comparison.csv")
  readr::write_csv(out, file)
  message("Saved: ", file)
  invisible(out)
}
