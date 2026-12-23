# Reading of the inputs and preparation of the data used by the models.

# Wide matrix (days x ids) of one column of a long table.
to_matrix <- function(long, id_column, value_column, ids, dates) {
  wide <- dcast(long, as.formula(paste("date ~", id_column)), value.var = value_column)
  wide <- wide[match(dates, wide$date)]
  as.matrix(wide[, ids, with = FALSE])
}

# Reads data/ and returns a list with everything the models need:
#   subbasins, area, stations         identifiers and areas (km2)
#   dates, n_warmup                   days of the run without the warm-up year, and length of the warm-up
#   P[[forcing]], PET                 rainfall and potential evapotranspiration, days x subbasins (mm/d, with warm-up)
#   P_basin[[forcing]], PET_basin     area-weighted means over the basin, for the lumped model
#   Q                                 observed streamflow, days x stations (mm/d, without warm-up; NA when not usable)
#   attributes                        covariates of each subbasin, with the mean annual rainfall of each forcing
#   W                                 routing weights (see routing_weights)
prepare_data <- function(forcings = FORCINGS) {
  subbasins <- fread(file.path(DATA_DIR, "subbasins.csv"))[order(subbasin)]
  land_cover <- fread(file.path(DATA_DIR, "land_cover.csv"))[year %in% COVARIATE_YEARS][order(subbasin, year)]
  stations  <- fread(file.path(DATA_DIR, "stations.csv"), encoding = "UTF-8")
  forcing   <- fread(file.path(DATA_DIR, "forcing_subbasins.csv"))[, date := as.Date(date)]
  flow      <- fread(file.path(DATA_DIR, "streamflow_stations.csv"))[, date := as.Date(date)]

  S <- subbasins$subbasin
  dates_all <- seq(WARMUP[1], RUN[2], by = "day")
  n_warmup  <- sum(in_period(dates_all, WARMUP))
  dates     <- dates_all[-seq_len(n_warmup)]

  D <- list(subbasins = S, area = setNames(subbasins$area_km2, S), stations = stations$station,
            dates = dates, n_warmup = n_warmup)
  D$P   <- lapply(forcings, function(column) to_matrix(forcing, "subbasin", column, S, dates_all))
  D$PET <- to_matrix(forcing, "subbasin", "PET_mm", S, dates_all)
  D$Q   <- to_matrix(flow, "station", "Q_mm", D$stations, dates)

  weight <- D$area / sum(D$area)
  D$P_basin   <- lapply(D$P, function(m) drop(m %*% weight))
  D$PET_basin <- drop(D$PET %*% weight)

  # covariates: mean land-cover fractions over COVARIATE_YEARS, mean elevation in km, slope and bedrock as fractions
  cover <- land_cover[, .(paramo = mean(paramo), forest = mean(forest)), by = subbasin][match(S, subbasin)]
  D$attributes <- data.table(subbasin = S, area_km2 = subbasins$area_km2, paramo = cover$paramo, forest = cover$forest,
                             elevation_km = subbasins$mean_elevation_m / 1000, slope = subbasins$mean_slope_pct / 100,
                             bedrock = subbasins$bedrock_pct / 100)
  for (f in names(forcings)) {
    mean_rain <- forcing[year(date) %in% COVARIATE_YEARS, .(p = mean(get(forcings[[f]])) * 365.25), by = subbasin]
    D$attributes[, paste0("rainfall_mm_", f) := mean_rain[match(S, subbasin)]$p]
  }
  D$W <- routing_weights(subbasins, stations)
  D
}

# Weight of each subbasin at each station, split between whole-day lags (0, 1 and 2 days). The streamflow of a
# station is the area-weighted sum of the runoff of its contributing subbasins, each one delayed according to its
# channel distance to the station and the fixed velocity.
routing_weights <- function(subbasins, stations) {
  S <- subbasins$subbasin
  area <- setNames(subbasins$area_km2, S)
  distance <- setNames(subbasins$distance_to_outlet_km, S)
  W <- replicate(3, matrix(0, length(S), nrow(stations), dimnames = list(S, stations$station)), simplify = FALSE)
  for (i in seq_len(nrow(stations))) {
    st <- stations$station[i]
    contributing <- strsplit(stations$contributing_subbasins[i], " ")[[1]]
    lag_days <- (distance[contributing] - distance[[stations$node_subbasin[i]]]) / (VELOCITY_M_S * 86.4)
    stopifnot(all(lag_days >= 0), all(lag_days < 2))
    whole <- floor(lag_days); fraction <- lag_days - whole
    w <- area[contributing] / stations$area_km2[i]
    for (j in seq_along(contributing)) {
      W[[whole[j] + 1]][contributing[j], st] <- W[[whole[j] + 1]][contributing[j], st] + w[j] * (1 - fraction[j])
      W[[whole[j] + 2]][contributing[j], st] <- W[[whole[j] + 2]][contributing[j], st] + w[j] * fraction[j]
    }
  }
  W
}

# Covariates of the subbasins (rows) centered on their area-weighted mean over the basin. The mean rainfall is
# that of the forcing in use, relative to the basin mean.
covariates <- function(D, forcing) {
  a <- D$attributes
  rain <- a[[paste0("rainfall_mm_", forcing)]]
  m <- cbind(paramo = a$paramo, forest = a$forest, elevation_km = a$elevation_km,
             rainfall_rel = rain / weighted.mean(rain, a$area_km2) - 1, slope = a$slope, bedrock = a$bedrock)
  rownames(m) <- D$subbasins
  sweep(m, 2, apply(m, 2, weighted.mean, w = a$area_km2))
}

# Stations that calibrate in a period: the candidates with enough days of streamflow in it.
calibration_stations <- function(D, period_name) {
  candidates <- CALIBRATION_STATIONS[[period_name]]
  inside <- in_period(D$dates, PERIODS[[period_name]])
  candidates[vapply(candidates, function(s) sum(!is.na(D$Q[inside, s])) >= MIN_DAYS_CALIBRATION, TRUE)]
}

read_reference <- function() fread(file.path(REFERENCE_DIR, "final_results.csv"))

round_numeric <- function(table, digits = 3) {
  columns <- names(table)[sapply(table, is.double)]
  table[, (columns) := lapply(.SD, round, digits), .SDcols = columns]
  table
}
