# Level 2. Calibrate the main configurations
#
# For the rain-gauge and RAIN4PE forcings and the two calibration periods (P1, 1990-2000; P2, 2006-2013), calibrates:
#   L        lumped GR4J at the outlet
#   US       semi-distributed with uniform parameters
#   RS2-LC   semi-distributed, x1 and x2 as functions of the paramo and forest fractions (through RS1-LC)
#   RS2-G    semi-distributed, x1 and x2 as functions of the bedrock fraction (through RS1-G)
# with the search, the calibration chain and the seeds used in the study, and shows the criteria next to those of
# reference/final_results.csv.
#
# Run from the root of the repository:
#   Rscript 02_recalibrate.R           (about 5 minutes on four cores)
#
# Output (output/): recalibration.csv
if (!file.exists("R/load.R")) stop("Run this script from the root of the repository")
source("R/load.R")

RECALIBRATED_FORCINGS <- c("gauges", "rain4pe")
RECALIBRATED_FAMILIES <- c("G", "LC")
available <- detectCores(); if (is.na(available)) available <- 1
CORES <- if (.Platform$OS.type == "windows") 1 else min(4, max(1, available - 1))   # mclapply cannot fork on Windows

# Calibrates and evaluates every model of one forcing and calibration period. `seed` identifies the case.
calibrate_case <- function(D, forcing, period_name, seed) {
  id <- function(model, criterion) data.table(forcing = forcing, calibration_period = period_name, model = model, calibration_criterion = criterion)
  lumped <- calibrate_lumped(D, forcing, period_name, seed = seed)
  rows <- list(cbind(id("L", lumped$criterion), summarize_evaluation(evaluate_lumped(D, lumped$parameters, forcing, period_name), period_name),
                     parameters_row(lumped$parameters)))
  C <- covariates(D, forcing); stations <- calibration_stations(D, period_name)
  chain <- calibrate_chain(D, C, forcing, period_name, stations, RECALIBRATED_FAMILIES, seed = seed)
  for (name in names(chain)) {
    variant <- VARIANTS[[name]]; p <- unpack_parameters(chain[[name]]$theta, variant)
    evaluation <- evaluate_network(D, p, variant, C, forcing, period_name, stations)
    rows[[length(rows) + 1]] <- cbind(id(name, chain[[name]]$criterion), summarize_evaluation(evaluation, period_name), parameters_row(p, variant))
  }
  rbindlist(rows, fill = TRUE)
}

# ----------------------------------------------------------------------------- run
dir.create(OUTPUT_DIR, showWarnings = FALSE)
D <- prepare_data(FORCINGS[RECALIBRATED_FORCINGS])
cases <- CJ(forcing = RECALIBRATED_FORCINGS, period = names(PERIODS), sorted = FALSE)   # the row number is the seed used in the study

cat(sprintf("Calibrating %d cases (forcing x period) on %d core(s)...\n", nrow(cases), CORES)); start_time <- Sys.time()
calibrated <- mclapply(seq_len(nrow(cases)), function(i) calibrate_case(D, cases$forcing[i], cases$period[i], seed = i), mc.cores = CORES)
failed <- sapply(calibrated, inherits, "try-error"); if (any(failed)) stop(calibrated[[which(failed)[1]]])
calibrated <- rbindlist(calibrated, fill = TRUE)
cat(sprintf("%d calibrations in %.1f min\n", nrow(calibrated), as.numeric(difftime(Sys.time(), start_time, units = "mins"))))

keys <- c("forcing", "calibration_period", "model")
compared <- c("calibration_criterion", "KGE_outlet_validation", "NSE_outlet_validation", "bias_outlet_validation_pct", "KGE_sqrt_control")
reference <- read_reference()[, c(keys, compared), with = FALSE]
setnames(reference, compared, paste0(compared, "_reference"))
results <- merge(calibrated, reference, by = keys, sort = FALSE)
stopifnot(nrow(results) == nrow(calibrated))
fwrite(round_numeric(copy(results)), file.path(OUTPUT_DIR, "recalibration.csv"))

MODELS <- MAIN_MODELS      # the table printed leaves out the intermediate RS1 variants, which are in recalibration.csv
shown <- results[model %in% MODELS][order(match(forcing, RECALIBRATED_FORCINGS), calibration_period, match(model, MODELS)), .(forcing = FORCING_LABELS[forcing], period = calibration_period, model,
                 criterion = calibration_criterion, criterion_ref = calibration_criterion_reference,
                 KGE_outlet = KGE_outlet_validation, KGE_outlet_ref = KGE_outlet_validation_reference,
                 KGE_control = KGE_sqrt_control, KGE_control_ref = KGE_sqrt_control_reference)]
options(width = 200)
print(round_numeric(shown), row.names = FALSE)

difference <- largest_differences(results, compared)
cat("\nLargest difference from the reference values:\n"); print(round(difference, 4))
cat(sprintf("Table written to %s/recalibration.csv\n", OUTPUT_DIR))
