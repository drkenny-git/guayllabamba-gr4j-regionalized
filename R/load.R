# Loads the packages and every function of the repository. The scripts are run from the root of the repository
# and start with source("R/load.R").
suppressPackageStartupMessages({ library(data.table); library(DEoptim); library(parallel) })
for (file in c("config.R", "criteria.R", "data.R", "model.R", "calibration.R", "evaluation.R")) source(file.path("R", file))
