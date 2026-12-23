# Calibration: the criterion is the KGE of the square root of streamflow, at the outlet for the lumped model and
# averaged over the calibration stations for the semi-distributed configurations.

kge_sqrt <- function(obs, sim) {
  ok <- !is.na(obs); o <- sqrt(obs[ok]); s <- sqrt(sim[ok])
  1 - sqrt((cor(o, s) - 1)^2 + (sd(s) / sd(o) - 1)^2 + (mean(s) / mean(o) - 1)^2)
}

# Global search: differential evolution (DEoptim) followed by a Nelder-Mead refinement. The vectors in `start` are
# placed in the initial population and are also refined, so that a variant that contains an already calibrated one
# never ends below it. Minimizes `objective` and returns the best vector (theta) and the value of the objective.
search_optimum <- function(objective, lower, upper, start = list(), seed = 1) {
  bounded <- function(theta) if (any(!is.finite(theta)) || any(theta < lower | theta > upper)) PENALTY else objective(theta)
  clamp <- function(theta) pmin(pmax(theta, lower), upper)
  set.seed(seed)
  n_pop <- SEARCH_CONTROL$population_per_parameter * length(lower)
  population <- matrix(runif(n_pop * length(lower), rep(lower, each = n_pop), rep(upper, each = n_pop)), n_pop)
  for (i in seq_along(start)) population[i, ] <- clamp(start[[i]])
  # DEoptim warns that the population is below ten times the number of parameters; the size is the one used in the study
  de <- suppressWarnings(DEoptim(bounded, lower, upper, control = DEoptim.control(NP = n_pop, itermax = SEARCH_CONTROL$iterations, initialpop = population, trace = FALSE)))
  best <- list(par = unname(de$optim$bestmem), value = de$optim$bestval)
  for (theta0 in c(list(best$par), lapply(start, clamp))) {
    nm <- optim(theta0, bounded, method = "Nelder-Mead", control = list(maxit = SEARCH_CONTROL$refinement, reltol = 1e-8))
    if (nm$value < best$value) best <- list(par = nm$par, value = nm$value)
  }
  list(theta = best$par, value = best$value)
}

# Calibrates one semi-distributed variant against all the calibration stations at once.
# Returns the search vector (theta) and the criterion: mean KGE(sqrt(Q)) of the calibration stations.
calibrate_network <- function(D, variant, C, forcing, period_name, stations, start = list(), seed = 1) {
  obs <- D$Q[, stations, drop = FALSE]
  obs[!in_period(D$dates, PERIODS[[period_name]]), ] <- NA
  objective <- function(theta) {
    if (any(!is.finite(theta))) return(PENALTY)
    p <- unpack_parameters(theta, variant); x <- subbasin_parameters(p, variant, C)
    if (outside_limits(p, x)) return(PENALTY)
    sim <- simulate_network(D, p, x, forcing)
    value <- -mean(vapply(stations, function(s) kge_sqrt(obs[, s], sim[, s]), 0))
    if (is.finite(value)) value else PENALTY
  }
  n1 <- length(variant$x1); n2 <- length(variant$x2); B <- SEARCH_BOUNDS
  r <- search_optimum(objective, c(B$base_lower, rep(-B$b, n1), rep(-B$c, n2)), c(B$base_upper, rep(B$b, n1), rep(B$c, n2)), start, seed)
  list(theta = r$theta, criterion = -r$value)
}

# Calibrates the lumped model at the outlet. Returns the parameters and the criterion, KGE(sqrt(Q)).
calibrate_lumped <- function(D, forcing, period_name, seed = 1) {
  P <- D$P_basin[[forcing]]; E <- D$PET_basin; run <- -seq_len(D$n_warmup)
  obs <- mask_period(D$Q[, OUTLET], D$dates, period_name)
  ok <- !is.na(obs); sqrt_obs <- sqrt(obs[ok])
  simulate <- function(theta) gr4j_lumped(P, E, exp(theta[1]), theta[2], exp(theta[3]), 0.5 + exp(theta[4]))[run]
  objective <- function(theta) {
    if (any(!is.finite(theta))) return(PENALTY)
    s <- sqrt(simulate(theta)[ok])
    value <- sqrt((cor(sqrt_obs, s) - 1)^2 + (sd(s) / sd(sqrt_obs) - 1)^2 + (mean(s) / mean(sqrt_obs) - 1)^2)
    if (is.finite(value)) value else PENALTY
  }
  best <- NULL
  for (k in seq_len(LUMPED_RESTARTS)) {
    r <- search_optimum(objective, SEARCH_BOUNDS$base_lower, SEARCH_BOUNDS$base_upper, seed = seed + 1000 * (k - 1))
    if (is.null(best) || r$value < best$value) best <- r
  }
  list(parameters = unpack_parameters(best$theta, VARIANTS$US), criterion = 1 - best$value)
}

# Calibrates the uniform configuration and then each family as a chain (US -> RS1 -> RS2), every variant starting
# from the solution of the previous one. Returns a named list of search vectors and criteria.
# `seed` is the seed of US; the seed of each variant is derived from it and from the position of the variant.
calibrate_chain <- function(D, C, forcing, period_name, stations, families, seed = 1) {
  out <- list(US = calibrate_network(D, VARIANTS$US, C, forcing, period_name, stations, seed = seed))
  for (family in families) {
    start <- out$US$theta
    for (name in FAMILIES[[family]]) {
      variant <- VARIANTS[[name]]
      padded <- c(start, rep(0, 4 + length(variant$x1) + length(variant$x2) - length(start)))   # new coefficients start at zero
      out[[name]] <- calibrate_network(D, variant, C, forcing, period_name, stations, list(padded), seed = seed + 100 * match(name, names(VARIANTS)))
      start <- out[[name]]$theta
    }
  }
  out
}
