# Experimental design: periods, stations, parameter bounds, search settings and model variants.
# The constants of the study are defined here; each script only adds, at its top, what it chooses to run.

DATA_DIR     <- "data"
REFERENCE_DIR <- "reference"
OUTPUT_DIR   <- "output"

# The models run continuously from 1981 to 2015. The first year is discarded as a warm-up period.
WARMUP <- as.Date(c("1981-01-01", "1981-12-31"))
RUN    <- as.Date(c("1982-01-01", "2015-12-31"))

# Calibration and validation periods: the two blocks with verified streamflow at the outlet.
PERIODS <- list(P1 = as.Date(c("1990-01-01", "2000-12-31")),
                P2 = as.Date(c("2006-01-01", "2013-12-31")))

OUTLET <- "H0146"
# Stations that may be used for calibration in each period. The others are control stations: they are simulated
# and compared with the observations, but never used for calibration.
CALIBRATION_STATIONS <- list(P1 = c("H0159", "H0143", "H0150", "H0146"),
                             P2 = c("H0159", "H0143", "H0148", "H0149", "H0150", "H0146"))
# H0158 is neither calibrated nor counted as a control station: GR4J cannot reproduce its streamflow.
EXCLUDED_FROM_CONTROL <- "H0158"
MIN_DAYS_CALIBRATION <- 730   # a station calibrates in a period only with at least this many days of streamflow
MIN_DAYS_EVALUATION  <- 365   # and a criterion is reported only with at least this many

# Rainfall forcings: name used in the code -> column of data/forcing_subbasins.csv
FORCINGS <- c(gauges = "P_gauges_mm", rain4pe = "P_rain4pe_mm", chelsa = "P_chelsa_mm")
FORCING_LABELS <- c(gauges = "Rain gauges", rain4pe = "RAIN4PE", chelsa = "CHELSA-scaled")
COVARIATE_YEARS <- 1990:2013  # years over which the mean rainfall and land cover of each subbasin are computed

# Fixed flow velocity between nodes (m/s). The farthest node (161 km) reaches the outlet in 1.2 days.
VELOCITY_M_S <- 1.5

# Model variants. Each one lists the covariates of x1 and of x2 (none in the uniform configuration, US).
# RS1: only x1 varies among subbasins. RS2: x1 and x2 vary.
VARIANTS <- list(
  "US"     = list(x1 = NULL,                  x2 = NULL),
  "RS1-LC" = list(x1 = c("paramo", "forest"), x2 = NULL),
  "RS2-LC" = list(x1 = c("paramo", "forest"), x2 = c("paramo", "forest")),
  "RS1-Z"  = list(x1 = "elevation_km",        x2 = NULL),
  "RS2-Z"  = list(x1 = "elevation_km",        x2 = "elevation_km"),
  "RS1-P"  = list(x1 = "rainfall_rel",        x2 = NULL),
  "RS2-P"  = list(x1 = "rainfall_rel",        x2 = "rainfall_rel"),
  "RS1-SL" = list(x1 = "slope",               x2 = NULL),
  "RS2-SL" = list(x1 = "slope",               x2 = "slope"),
  "RS1-G"  = list(x1 = "bedrock",             x2 = NULL),
  "RS2-G"  = list(x1 = "bedrock",             x2 = "bedrock"))
# Calibration chain of each family: RS2 starts from the solution of RS1, which starts from that of US.
FAMILIES <- list(LC = c("RS1-LC", "RS2-LC"), Z = c("RS1-Z", "RS2-Z"), P = c("RS1-P", "RS2-P"),
                 SL = c("RS1-SL", "RS2-SL"), G = c("RS1-G", "RS2-G"))

# Bounds of the parameters of each subbasin. x1 is not allowed below 100 mm.
X1_MIN <- 100
PARAMETER_LIMITS <- list(x1 = c(X1_MIN, 21000), x2 = c(-20, 20), x3 = c(1, 5000), x4 = c(0.5, 10))
# Bounds of the search vector: log(x1_0), x2_0, log(x3), log(x4 - 0.5); then the coefficients of x1 (b) and of x2 (c).
SEARCH_BOUNDS <- list(base_lower = c(log(X1_MIN), -15, log(5), log(0.01)),
                      base_upper = c(log(20000), 15, log(3000), log(9.4)), b = 12, c = 50)
# Differential evolution (population per parameter, iterations) and iterations of the Nelder-Mead refinement.
SEARCH_CONTROL <- list(population_per_parameter = 8, iterations = 120, refinement = 800)
LUMPED_RESTARTS <- 5          # the lumped model is cheap: the search is repeated and the best solution is kept
PENALTY <- 10                 # value of the objective function outside the bounds

# Models shown by the scripts
MAIN_MODELS <- c("L", "US", "RS2-LC", "RS2-G")
# Subbasins where the Western Cordillera bedrock covers more than half of the area
BEDROCK_SUBBASINS <- sprintf("S%02d", 11:15)
