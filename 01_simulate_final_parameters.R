# Level 1. Run the models with the final parameters and compute the main results of the study
#
# No calibration. Each model is run with the calibrated parameters of reference/final_results.csv and its criteria
# are computed and shown next to the values of that file:
#   - KGE, NSE and bias at the basin outlet (H0146) in validation, for the lumped (L), uniform semi-distributed (US)
#     and regionalized semi-distributed configurations (RS2-LC, RS2-G), with the three forcings;
#   - mean KGE(sqrt(Q)) at the control stations;
#   - x1 and x2 of each subbasin in the regionalized configurations.
#
# Run from the root of the repository (a few seconds):
#   Rscript 01_simulate_final_parameters.R
#
# Outputs (output/): outlet_validation.csv, subbasin_parameters.csv, outlet_kge.png
if (!file.exists("R/load.R")) stop("Run this script from the root of the repository")
source("R/load.R")

MODELS <- MAIN_MODELS

# Runs one model with its final parameters and returns its summary row and the parameters of each subbasin.
run_final <- function(D, row) {
  if (row$model == "L") {
    evaluation <- evaluate_lumped(D, final_parameters(row), row$forcing, row$calibration_period)
  } else {
    variant <- VARIANTS[[row$model]]
    evaluation <- evaluate_network(D, final_parameters(row, variant), variant, covariates(D, row$forcing), row$forcing,
                                   row$calibration_period, calibration_stations(D, row$calibration_period))
  }
  id <- data.table(forcing = row$forcing, calibration_period = row$calibration_period, model = row$model)
  list(summary = cbind(id, summarize_evaluation(evaluation, row$calibration_period)),
       subbasins = if (!is.null(evaluation$subbasins)) cbind(id, evaluation$subbasins))
}

# Summary table, one row per forcing and model, values for the models calibrated in P1 / in P2.
summary_table <- function(results) {
  results <- results[order(calibration_period)]
  pair <- function(x, format) if (all(is.na(x))) "--" else paste(sprintf(format, x), collapse = " / ")
  results[, .(KGE = pair(KGE_outlet_validation, "%.2f"), NSE = pair(NSE_outlet_validation, "%.2f"), `bias (%)` = pair(bias_outlet_validation_pct, "%+.0f"),
              `control KGE(sqrt Q)` = pair(KGE_sqrt_control, "%.2f")), by = .(forcing = FORCING_LABELS[forcing], model)]
}

plot_outlet_kge <- function(results, file) {
  png(file, width = 1800, height = 700, res = 200)
  par(mfrow = c(1, length(FORCINGS)), mar = c(3, 3.6, 2.2, 0.5), mgp = c(2.2, 0.7, 0), cex = 0.75)
  for (f in names(FORCINGS)) {
    d <- results[forcing == f]; first <- d$calibration_period == "P1"
    plot(match(d$model, MODELS) + ifelse(first, -0.12, 0.12), d$KGE_outlet_validation, pch = ifelse(first, 16, 1), xlim = c(0.5, length(MODELS) + 0.5),
         ylim = range(results$KGE_outlet_validation) + c(-0.05, 0.05), xaxt = "n", xlab = "", ylab = "KGE at the outlet (validation)", main = FORCING_LABELS[[f]])
    axis(1, seq_along(MODELS), MODELS, cex.axis = 0.85); grid(nx = NA, ny = NULL)
    if (f == names(FORCINGS)[1]) legend("bottomright", c("calibrated in P1", "calibrated in P2"), pch = c(16, 1), bty = "n", cex = 0.9)
  }
  invisible(dev.off())
}

# ----------------------------------------------------------------------------- run
dir.create(OUTPUT_DIR, showWarnings = FALSE)
D <- prepare_data()
reference <- read_reference()[model %in% MODELS]
runs <- lapply(seq_len(nrow(reference)), function(i) run_final(D, reference[i]))

compared <- c("KGE_outlet_validation", "NSE_outlet_validation", "bias_outlet_validation_pct", "KGE_sqrt_control")
results <- rbindlist(lapply(runs, `[[`, "summary"))
results <- cbind(results, setnames(reference[, ..compared], paste0(compared, "_reference")))
results <- results[order(match(forcing, names(FORCINGS)), match(model, MODELS), calibration_period)]
subbasins <- rbindlist(lapply(runs, `[[`, "subbasins"))

fwrite(round_numeric(copy(results)), file.path(OUTPUT_DIR, "outlet_validation.csv"))
fwrite(round_numeric(copy(subbasins)), file.path(OUTPUT_DIR, "subbasin_parameters.csv"))
plot_outlet_kge(results, file.path(OUTPUT_DIR, "outlet_kge.png"))

options(width = 200)
cat("\nOutlet (H0146) in validation. Values for the models calibrated in P1 / in P2:\n")
print(summary_table(results), row.names = FALSE)

x2_range <- subbasins[model == "RS2-G" & forcing != "chelsa", .(min = min(x2_mm_d), max = max(x2_mm_d)),
                      by = .(forcing = FORCING_LABELS[forcing], subbasins = ifelse(subbasin %in% BEDROCK_SUBBASINS, "S11 to S15", "other subbasins"))]
cat("\nx2 of RS2-G (mm/d), range over both calibration periods:\n")
print(round_numeric(x2_range, 1), row.names = FALSE)

difference <- largest_differences(results, compared)
cat("\nLargest difference from the reference values:\n"); print(round(difference, 4))
cat(sprintf("Files written to %s/\n", OUTPUT_DIR))
