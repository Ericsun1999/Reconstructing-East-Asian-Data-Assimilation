# Single authoritative definition of validation stations.
# Order is retained for legacy city-specific LME/kriging products.
# Coordinates in decimal degrees; Hong Kong Observatory replaces King's Park.
station_config <- function() {
  data.frame(
    city = c("HongKong", "Shanghai", "Beijing"),
    code = c("H", "S", "B"),
    station_id = c("CHM00045005", "CHM00058367", "CHM00054511"),
    long = c(114.167, 121.433, 116.283),
    lat = c(22.300, 31.167, 39.933),
    expected_n = c(47L, 58L, 47L),
    stringsAsFactors = FALSE
  )
}

station_model_config <- function(stations = station_config()) {
  setNames(lapply(seq_len(nrow(stations)), function(i) {
    list(code = stations$code[i], long = stations$long[i], lat = stations$lat[i])
  }), stations$city)
}

# GHCNv4.xlsx contains station ID, YEAR, ELEMENT, and 12 triplets
# of temperature value, quality flag, and source flag. Retain the ID
# and element explicitly. Temperatures are stored in hundredths of C.
read_ghcn_workbook <- function(path) {
  if (!file.exists(path)) stop("GHCN workbook not found: ", path)
  z <- readxl::read_excel(path,
    col_types = c("text", "numeric", "text", rep(c("numeric", "skip", "skip"), 12L)),
    na = c("", "NA", "-9999"))
  expected <- c("ID", "YEAR", "ELEMENT", paste0("VALUE", 1:12))
  if (!identical(names(z), expected)) {
    stop("Unexpected GHCN workbook headers: ", paste(names(z), collapse = ", "))
  }
  names(z) <- c("station_id", "year", "element", paste0("month", 1:12))
  z
}

prepare_ghcn_city <- function(ghcn_data, station_id, city_name,
                              first_year = 1368L, last_year = 1911L) {
  selected <- which(ghcn_data$station_id == station_id &
    ghcn_data$element == "TAVG" & is.finite(ghcn_data$year) &
    ghcn_data$year >= first_year & ghcn_data$year <= last_year)
  z <- ghcn_data[selected, , drop = FALSE]
  if (!nrow(z)) stop("No in-period TAVG records for ", city_name, " (", station_id, ").")
  if (anyDuplicated(z$year) || any(z$year != as.integer(z$year))) {
    stop("Duplicate or invalid station-years for ", city_name, ".")
  }
  monthly <- as.matrix(z[, paste0("month", 1:12), drop = FALSE])
  storage.mode(monthly) <- "double"
  complete <- rowSums(is.finite(monthly) & monthly != -9999) == 12L
  result <- data.frame(year = as.integer(z$year[complete]),
    GHCN = rowMeans(monthly[complete, , drop = FALSE]) / 100)
  result <- result[order(result$year), , drop = FALSE]
  rownames(result) <- NULL
  if (!nrow(result) || any(!is.finite(result$GHCN))) {
    stop("Invalid annual GHCN temperatures for ", city_name, ".")
  }
  result
}
