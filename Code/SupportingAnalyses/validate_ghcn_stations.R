here::i_am("Code/SupportingAnalyses/validate_ghcn_stations.R")
source(here::here("Code", "DataPreparation", "station_config.R"))

stations <- station_config()
ghcn <- read_ghcn_workbook(here::here("Data", "GHCNv4.xlsx"))
annual <- setNames(lapply(seq_len(nrow(stations)), function(i) {
  prepare_ghcn_city(ghcn, stations$station_id[i], stations$city[i])
}), stations$city)
common_years <- sort(Reduce(intersect, lapply(annual, function(z) z$year)))
summary <- data.frame(city = stations$city, station_id = stations$station_id,
  longitude = stations$long, latitude = stations$lat,
  expected_years = stations$expected_n,
  observed_years = vapply(annual, nrow, integer(1)),
  first_year = vapply(annual, function(z) min(z$year), integer(1)),
  last_year = vapply(annual, function(z) max(z$year), integer(1)),
  row.names = NULL)
summary$pass <- summary$expected_years == summary$observed_years
print(summary, row.names = FALSE)
message("Common GHCN years: ", length(common_years))
stopifnot(all(summary$pass), length(common_years) == 30L,
          1847L %in% annual$Shanghai$year,
          1853L %in% annual$HongKong$year,
          1853L %in% common_years)

offsets <- read.csv(here::here("Data", "WorldClim",
  "worldclim_offsets_all_269.csv"), stringsAsFactors = FALSE)
ix <- match(stations$city, offsets$site)
stopifnot(!anyNA(ix),
          all(offsets$type[ix] == "station"),
          all(abs(stations$long - offsets$longitude[ix]) < 1e-8),
          all(abs(stations$lat - offsets$latitude[ix]) < 1e-8),
          all(offsets$worldclim_available[ix]))
out <- here::here("Output", "Stage2_GHCN")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(summary, file.path(out, "stage2_station_summary.csv"), row.names = FALSE)
write.csv(data.frame(year = common_years), file.path(out, "stage2_common_years.csv"),
          row.names = FALSE)
all_annual <- do.call(rbind, lapply(names(annual), function(city) {
  data.frame(city = city, annual[[city]], row.names = NULL)
}))
write.csv(all_annual, file.path(out, "stage2_ghcn_annual.csv"), row.names = FALSE)
message("Stage 2 PASS: station IDs, complete GHCN years, common years, and WorldClim coordinates verified.")
