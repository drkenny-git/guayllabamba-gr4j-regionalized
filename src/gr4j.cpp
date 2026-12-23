// Daily GR4J in C++ (Perrin et al., 2003), with the same equations as the airGR package (frun_GR4J.f90).
//   gr4j_lumped   one catchment.
//   gr4j_network  several subbasins, each with its own x1 and x2, and lag routing of their runoff to the stations.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace Rcpp;

static const int NH = 20;   // maximum length of the unit hydrographs (days)

// Runs GR4J over n days. P and E are rainfall and potential evapotranspiration (mm/d); Q receives the runoff (mm/d).
static void gr4j_core(const double* P, const double* E, double x1, double x2, double x3, double x4, int n, double* Q) {
  const double B = 0.9, D = 2.5;
  double o1[NH], o2[2 * NH], u1[NH], u2[2 * NH];
  auto ss1 = [&](double i) { return i <= 0 ? 0.0 : (i < x4 ? std::pow(i / x4, D) : 1.0); };
  auto ss2 = [&](double i) { return i <= 0 ? 0.0 : (i <= x4 ? 0.5 * std::pow(i / x4, D) : (i < 2 * x4 ? 1.0 - 0.5 * std::pow(2.0 - i / x4, D) : 1.0)); };
  for (int i = 0; i < NH; i++) { o1[i] = ss1(i + 1) - ss1(i); u1[i] = 0; }
  for (int i = 0; i < 2 * NH; i++) { o2[i] = ss2(i + 1) - ss2(i); u2[i] = 0; }
  const int k1 = std::max(1, std::min(NH - 1, (int)(x4 + 1.0))), k2 = std::max(1, std::min(2 * NH - 1, 2 * (int)(x4 + 1.0)));
  double S = 0.3 * x1, R = 0.5 * x3;                    // initial levels of the production and routing stores
  for (int t = 0; t < n; t++) {
    // production store
    if (S > x1) S = x1;
    double PR, Sr = S / x1;
    if (P[t] <= E[t]) {
      double ws = std::min((E[t] - P[t]) / x1, 13.0), tw = std::tanh(ws);
      S -= S * (2.0 - Sr) * tw / (1.0 + (1.0 - Sr) * tw);
      PR = 0.0;
    } else {
      double pn = P[t] - E[t], ws = std::min(pn / x1, 13.0), tw = std::tanh(ws);
      double ps = x1 * (1.0 - Sr * Sr) * tw / (1.0 + Sr * tw);
      S += ps; PR = pn - ps;
    }
    if (S < 0) S = 0;
    // percolation
    Sr = S / x1; Sr = Sr * Sr; Sr = Sr * Sr;
    double perc = S * (1.0 - 1.0 / std::sqrt(std::sqrt(1.0 + Sr / 25.62891)));
    S -= perc; PR += perc;
    // unit hydrographs
    for (int k = 0; k < k1; k++) u1[k] = u1[k + 1] + o1[k] * PR * B;
    u1[NH - 1] = o1[NH - 1] * PR * B;
    for (int k = 0; k < k2; k++) u2[k] = u2[k + 1] + o2[k] * PR * (1.0 - B);
    u2[2 * NH - 1] = o2[2 * NH - 1] * PR * (1.0 - B);
    // water exchange and routing store
    double rr = R / x3, ex = x2 * rr * rr * rr * std::sqrt(rr);
    R = std::max(0.0, R + u1[0] + ex);
    rr = R / x3; rr = rr * rr; rr = rr * rr;
    double qr = R * (1.0 - 1.0 / std::sqrt(std::sqrt(1.0 + rr)));
    R -= qr;
    Q[t] = qr + std::max(0.0, u2[0] + ex);
  }
}

// [[Rcpp::export]]
NumericVector gr4j_lumped(NumericVector P, NumericVector E, double x1, double x2, double x3, double x4) {
  const int n = P.size();
  if (E.size() != n) stop("P and E must have the same length");
  NumericVector Q(n);
  gr4j_core(P.begin(), E.begin(), x1, x2, x3, x4, n, Q.begin());
  return Q;
}

// P, E: days x subbasins. x1, x2: one value per subbasin. W0, W1, W2: subbasins x stations, weight of each subbasin
// at each station with a lag of 0, 1 and 2 days. Returns days x stations, without the first n_warmup days.
// [[Rcpp::export]]
NumericMatrix gr4j_network(NumericMatrix P, NumericMatrix E, NumericVector x1, NumericVector x2, double x3, double x4,
                           NumericMatrix W0, NumericMatrix W1, NumericMatrix W2, int n_warmup) {
  const int n = P.nrow(), ns = P.ncol(), ne = W0.ncol();
  if (E.nrow() != n || E.ncol() != ns || x1.size() != ns || x2.size() != ns || W0.nrow() != ns || W1.nrow() != ns || W2.nrow() != ns ||
      W1.ncol() != ne || W2.ncol() != ne || n_warmup < 2 || n_warmup >= n) stop("incompatible dimensions in gr4j_network");
  NumericMatrix out(n - n_warmup, ne);
  std::vector<double> q(n);
  for (int i = 0; i < ns; i++) {
    gr4j_core(&P(0, i), &E(0, i), x1[i], x2[i], x3, x4, n, q.data());
    for (int e = 0; e < ne; e++) {
      const double w0 = W0(i, e), w1 = W1(i, e), w2 = W2(i, e);
      if (w0 == 0 && w1 == 0 && w2 == 0) continue;
      double* col = &out(0, e);
      for (int t = n_warmup; t < n; t++) col[t - n_warmup] += w0 * q[t] + w1 * q[t - 1] + w2 * q[t - 2];
    }
  }
  return out;
}
