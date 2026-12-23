# Performance criteria.

# Kling-Gupta efficiency (Gupta et al., 2009) and its bias ratio (beta). With on_sqrt = TRUE it is computed on the
# square root of streamflow. Days without an observation or a simulation are ignored.
kge <- function(obs, sim, on_sqrt = FALSE) {
  ok <- is.finite(obs) & is.finite(sim)
  obs <- obs[ok]; sim <- sim[ok]
  if (on_sqrt) { obs <- sqrt(obs); sim <- sqrt(sim) }
  r <- cor(obs, sim); alpha <- sd(sim) / sd(obs); beta <- mean(sim) / mean(obs)
  c(KGE = 1 - sqrt((r - 1)^2 + (alpha - 1)^2 + (beta - 1)^2), beta = beta)
}

# Nash-Sutcliffe efficiency (Nash and Sutcliffe, 1970).
nse <- function(obs, sim) {
  ok <- is.finite(obs) & is.finite(sim)
  obs <- obs[ok]; sim <- sim[ok]
  1 - sum((sim - obs)^2) / sum((obs - mean(obs))^2)
}

# All the criteria of one simulated series, or NULL when there are fewer than MIN_DAYS_EVALUATION days in common.
criteria <- function(obs, sim) {
  n <- sum(is.finite(obs) & is.finite(sim))
  if (n < MIN_DAYS_EVALUATION) return(NULL)
  k <- kge(obs, sim)
  data.table(days = n, KGE = k[["KGE"]], KGE_sqrt = kge(obs, sim, on_sqrt = TRUE)[["KGE"]], NSE = nse(obs, sim),
             bias_pct = 100 * (k[["beta"]] - 1))
}

in_period <- function(dates, period) dates >= period[1] & dates <= period[2]
other_period <- function(period_name) setdiff(names(PERIODS), period_name)
# A series with NA outside the period.
mask_period <- function(x, dates, period_name) ifelse(in_period(dates, PERIODS[[period_name]]), x, NA)
