# The lumped and semi-distributed GR4J configurations.
#
# In the semi-distributed configurations GR4J runs in each of the 15 subbasins with its own rainfall and potential
# evapotranspiration. x3 and x4 are common to the basin. x1 and x2 of subbasin i come from covariates C_ik with
# coefficients common to all subbasins:
#     x1_i = x1_0 * exp( sum_k b_k * (C_ik - mean of C_k) )        x2_i = x2_0 + sum_k c_k * (C_ik - mean of C_k)
# In the uniform configuration (US) there are no covariates, so every subbasin takes x1_0 and x2_0.

Rcpp::sourceCpp("src/gr4j.cpp")

# Search vector -> parameters. The search works on log(x1_0), x2_0, log(x3), log(x4 - 0.5), b and c.
unpack_parameters <- function(theta, variant) {
  n1 <- length(variant$x1); n2 <- length(variant$x2)
  list(x1_0 = exp(theta[1]), x2_0 = theta[2], x3 = exp(theta[3]), x4 = 0.5 + exp(theta[4]),
       b = theta[4 + seq_len(n1)], c = theta[4 + n1 + seq_len(n2)])
}

# x1 and x2 of each subbasin, given the parameters and the centered covariates C.
subbasin_parameters <- function(p, variant, C) list(
  x1 = p$x1_0 * (if (length(variant$x1)) exp(drop(C[, variant$x1, drop = FALSE] %*% p$b)) else rep(1, nrow(C))),
  x2 = p$x2_0 + (if (length(variant$x2)) drop(C[, variant$x2, drop = FALSE] %*% p$c) else rep(0, nrow(C))))

outside_limits <- function(p, x) {
  L <- PARAMETER_LIMITS
  p$x3 < L$x3[1] || p$x3 > L$x3[2] || p$x4 > L$x4[2] ||
    any(x$x1 < L$x1[1] | x$x1 > L$x1[2] | x$x2 < L$x2[1] | x$x2 > L$x2[2])
}

# Simulated streamflow (mm/d) at every station, days x stations, without the warm-up year.
simulate_network <- function(D, p, x, forcing) {
  q <- gr4j_network(D$P[[forcing]], D$PET, x$x1, x$x2, p$x3, p$x4, D$W[[1]], D$W[[2]], D$W[[3]], D$n_warmup)
  colnames(q) <- D$stations
  q
}

# Simulated streamflow (mm/d) at the outlet with the lumped model, without the warm-up year.
simulate_lumped <- function(D, p, forcing)
  gr4j_lumped(D$P_basin[[forcing]], D$PET_basin, p$x1_0, p$x2_0, p$x3, p$x4)[-seq_len(D$n_warmup)]
