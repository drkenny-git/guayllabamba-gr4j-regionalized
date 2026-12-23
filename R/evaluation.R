# Evaluation of a calibrated model and summary of the results.

# Criteria of a semi-distributed solution at every station and period. `role` is "calibration" or "validation"
# for the stations that calibrated (in the calibration period and in the other one) and "control" for the rest.
# Returns the criteria, the parameters and the x1 and x2 of each subbasin.
evaluate_network <- function(D, p, variant, C, forcing, period_name, stations) {
  x <- subbasin_parameters(p, variant, C)
  sim <- simulate_network(D, p, x, forcing)
  rows <- list()
  for (st in D$stations) for (ev in names(PERIODS)) {
    k <- criteria(mask_period(D$Q[, st], D$dates, ev), sim[, st])
    if (is.null(k)) next
    role <- if (!st %in% stations) "control" else if (ev == period_name) "calibration" else "validation"
    rows[[length(rows) + 1]] <- cbind(data.table(station = st, period = ev, role = role), k)
  }
  list(criteria = rbindlist(rows), subbasins = data.table(subbasin = D$subbasins, x1_mm = x$x1, x2_mm_d = x$x2))
}

# Criteria of a lumped solution at the outlet in both periods.
evaluate_lumped <- function(D, p, forcing, period_name) {
  sim <- simulate_lumped(D, p, forcing)
  rows <- lapply(names(PERIODS), function(ev)
    cbind(data.table(station = OUTLET, period = ev, role = if (ev == period_name) "calibration" else "validation"),
          criteria(mask_period(D$Q[, OUTLET], D$dates, ev), sim)))
  list(criteria = rbindlist(rows), subbasins = NULL)
}

# One row with the summary of an evaluation: criteria at the outlet in validation and mean KGE(sqrt(Q))
# of the control stations over both periods (NA for the lumped model, which has no interior stations).
summarize_evaluation <- function(evaluation, period_name) {
  cr <- evaluation$criteria
  outlet <- cr[station == OUTLET & period == other_period(period_name)]
  control <- cr[role == "control" & !station %in% EXCLUDED_FROM_CONTROL]
  data.table(KGE_outlet_validation = outlet$KGE, NSE_outlet_validation = outlet$NSE, bias_outlet_validation_pct = outlet$bias_pct,
             KGE_sqrt_control = if (nrow(control)) mean(control$KGE_sqrt) else NA_real_)
}

# Parameters as one row of a table, with the coefficients named after their covariate (b_bedrock, c_bedrock, ...).
parameters_row <- function(p, variant = VARIANTS$US) {
  coefficients <- c(if (length(variant$x1)) setNames(p$b, paste0("b_", variant$x1)), if (length(variant$x2)) setNames(p$c, paste0("c_", variant$x2)))
  cbind(data.table(x1_0 = p$x1_0, x2_0 = p$x2_0, x3 = p$x3, x4 = p$x4), as.data.table(as.list(coefficients)))
}

# Parameters of one row of reference/final_results.csv.
final_parameters <- function(row, variant = VARIANTS$US) list(
  x1_0 = row$x1_0, x2_0 = row$x2_0, x3 = row$x3, x4 = row$x4,
  b = if (length(variant$x1)) unlist(row[, paste0("b_", variant$x1), with = FALSE]) else numeric(0),
  c = if (length(variant$x2)) unlist(row[, paste0("c_", variant$x2), with = FALSE]) else numeric(0))

# Largest absolute difference between each of `columns` and the column of the same name with suffix "_reference".
# A value missing on one side only counts as an infinite difference.
largest_differences <- function(table, columns)
  vapply(setNames(columns, columns), function(k) {
    new <- table[[k]]; reference <- table[[paste0(k, "_reference")]]
    if (any(is.na(new) != is.na(reference))) Inf else max(abs(new - reference), na.rm = TRUE)
  }, 0)
