// star_kernel.cpp -- C++ kernel for the collapsed GMRF + STAR likelihood (star_collapsed.R).
// Per spectral mode j: scalar Kalman filter of an AR(1) observed with noise, applied to y and to
// every column of X at once (gains do not depend on the data).  Instead of returning the whitened
// series it accumulates the sufficient statistics of the beta-integrated likelihood:
//   slf = sum_tj log F_tj,  yy = sum y~^2,  Xy = X~' y~ (p),  XX = X~' X~ (p x p).
// Zy: T x n (column-major); Zxc: X coefficients in the cache-friendly layout p x T x n
// (covariate fastest, then time, then mode: index k + p (t + T j)); lam, phi: n.
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
List star_kalman_ss(NumericMatrix Zy, NumericVector Zxc, NumericVector lam, NumericVector phi,
                    double se2, double sq, int p) {
  const int T = Zy.nrow(), n = Zy.ncol();
  NumericMatrix XX(p, p); NumericVector Xy(p);
  double slf = 0.0, yy = 0.0;
  std::vector<double> vx(p), ax(p);
  for (int j = 0; j < n; ++j) {
    const double q = sq / lam[j], ph = phi[j];
    double P = q / (1.0 - ph * ph), ay = 0.0;
    std::fill(ax.begin(), ax.end(), 0.0);
    for (int t = 0; t < T; ++t) {
      const double F = P + se2, iF = 1.0 / F, K = P * iF;
      const double vy = Zy(t, j) - ay;
      const double* zx = &Zxc[(size_t)p * (t + (size_t)T * j)];
      for (int k = 0; k < p; ++k) vx[k] = zx[k] - ax[k];
      slf += std::log(F); yy += vy * vy * iF;
      for (int k = 0; k < p; ++k) {
        Xy[k] += vx[k] * vy * iF;
        for (int l = 0; l <= k; ++l) XX(k, l) += vx[k] * vx[l] * iF;
      }
      ay = ph * (ay + K * vy);
      for (int k = 0; k < p; ++k) ax[k] = ph * (ax[k] + K * vx[k]);
      P = ph * ph * P * (1.0 - K) + q;
    }
  }
  for (int k = 0; k < p; ++k) for (int l = 0; l < k; ++l) XX(l, k) = XX(k, l);
  return List::create(_["slf"] = slf, _["yy"] = yy, _["Xy"] = Xy, _["XX"] = XX);
}
