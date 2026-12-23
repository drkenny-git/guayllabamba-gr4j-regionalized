# Regionalized GR4J parameters in the upper Guayllabamba basin (Ecuador)

Code and model inputs of the study

The study compares three configurations of the daily GR4J rainfall-runoff model in the upper Guayllabamba basin
(6437 km², outlet at station H0146):

- **L**, lumped;
- **US**, semi-distributed (15 subbasins) with uniform parameters;
- **RS**, semi-distributed with regionalized parameters: the production store capacity (x1) and the water exchange
  coefficient (x2) of each subbasin are functions of a covariate (land cover, elevation, mean rainfall, slope or
  bedrock fraction). In RS1 only x1 varies among subbasins; in RS2 both x1 and x2 vary.

The models are calibrated in one period and validated in the other (P1 = 1990-2000, P2 = 2006-2013), with three
rainfall forcings: rain gauges, RAIN4PE, and the rain-gauge forcing rescaled with the spatial pattern of CHELSA.

## Quick start

R (4.4 was used) with the packages `data.table`, `DEoptim` (2.2.8) and `Rcpp`. `Rcpp` compiles the model, so a C++
compiler is needed (Rtools on Windows, Xcode command line tools on macOS).

```r
install.packages(c("data.table", "DEoptim", "Rcpp"))
```

From the root of the repository:

```
Rscript 01_simulate_final_parameters.R   # level 1
Rscript 02_recalibrate.R                 # level 2
```

## What the scripts do

| Level | Script | What it does | Output (`output/`) |
| --- | --- | --- | --- |
| 1 | `01_simulate_final_parameters.R` | Runs L, US, RS2-LC and RS2-G with the final parameters and the three forcings. Computes the KGE, NSE and bias at the outlet in validation, the mean KGE(√Q) at the control stations, and x1 and x2 of each subbasin | `outlet_validation.csv`, `subbasin_parameters.csv`, `outlet_kge.png` |
| 2 | `02_recalibrate.R` | Calibrates L, US, RS2-LC and RS2-G (and the intermediate variants RS1-LC and RS1-G) with the rain-gauge and RAIN4PE forcings in the two periods, and evaluates them in the other period | `recalibration.csv` |

Both scripts print their results next to the values of `reference/final_results.csv`, which are also written to the
output tables for comparison. The search of level 2 is stochastic (differential evolution followed by a Nelder-Mead
refinement, with fixed seeds), so the calibrated values may differ slightly between platforms and package versions.
On Windows level 2 runs on one core and takes longer.

## Structure

```
01_simulate_final_parameters.R   level 1
02_recalibrate.R                 level 2
R/
  load.R                   loads the packages and the files below
  config.R                 periods, stations, parameter bounds, search settings and model variants
  criteria.R               KGE, NSE and bias
  data.R                   reading of the inputs, routing weights and covariates
  model.R                  lumped and semi-distributed GR4J
  calibration.R            search algorithm and calibration of each configuration
  evaluation.R             criteria at the stations and summary of the results
src/gr4j.cpp               GR4J in C++, same equations as the airGR package
data/                      model inputs
reference/                 final parameters and criteria
```

The model, the calibration and the evaluation are functions in `R/`. Each script defines only the steps of its own
level and calls those functions. The constants of the experiment (periods, calibration stations, bounds, search
settings) are in `R/config.R`, and each script states at its top what it runs.

## Data

| File | Content |
| --- | --- |
| `data/forcing_subbasins.csv` | Daily rainfall of the three forcings (`P_gauges_mm`, `P_rain4pe_mm`, `P_chelsa_mm`) and potential evapotranspiration (`PET_mm`) of the 15 subbasins, 1981-2015 |
| `data/streamflow_stations.csv` | Daily streamflow (`Q_mm`, mm/d over the contributing area) at nine gauging stations. Only the days retained after the verification process of the study, flagged `ok` (original value) or `recomputed` (from the stage record with another rating curve) |
| `data/subbasins.csv` | Area, channel distance to the outlet, mean elevation (m), mean slope (%) and percentage of Western Cordillera bedrock of each subbasin |
| `data/land_cover.csv` | Annual fractions of páramo and forest of each subbasin, 1990-2013, from the MapBiomas Ecuador maps. The covariates are their means over those years |
| `data/stations.csv` | Gauging stations: name, contributing area, subbasin at whose outlet the station is located, and contributing subbasins |
| `reference/final_results.csv` | Final calibrated parameters and their criteria, by forcing, calibration period and model. `b_*` and `c_*` are the coefficients of x1 and x2 on each covariate |

The rainfall and streamflow series were derived from records of the Instituto Nacional de Meteorología e
Hidrología (INAMHI) of Ecuador. The original records are not distributed here and must be requested from INAMHI.
RAIN4PE, CHELSA V2.1 and MapBiomas Ecuador are public datasets.

## License

MIT License (see `LICENSE`).
