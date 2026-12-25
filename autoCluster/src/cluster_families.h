#ifndef AUTOCLUSTER_FAMILIES_H
#define AUTOCLUSTER_FAMILIES_H

#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>

namespace ac {

constexpr double EPS = 1e-12;
constexpr double LOG_2PI = 1.8378770664093453;
constexpr double INV_SQRT_2PI = 0.3989422804014327;
constexpr double INV_SQRT_2 = 0.7071067811865475;

// Family IDs (harmonised across the auto-suite):
//  0 = Gaussian
//  1 = Poisson
//  2 = Binomial / Bernoulli
//  3 = Gamma
//  4 = Inverse Gaussian
//  5 = Negative Binomial (NB2)
//  6 = Student-t (outlier-robust continuous, param = df nu)
//  7 = Zero-Inflated Poisson (ZIP)
//  8 = Zero-Inflated Negative Binomial (ZINB)
//  9 = Overdispersed Dirichlet-Multinomial (DM, row-level compositional)
// 10 = Categorical / Multinomial (1..L_j integer levels)
// 11 = Ordinal (Cumulative logit, 1..L_j integer levels)
// 12 = Tobit left-censored Gaussian (censoring threshold = lod_j)

inline double log1pexp(double x) {
  if (x > 30.0) return x;
  if (x < -30.0) return std::exp(x);
  return std::log1p(std::exp(x));
}

inline double log_add_exp(double a, double b) {
  if (!std::isfinite(a)) return b;
  if (!std::isfinite(b)) return a;
  if (a < b) std::swap(a, b);
  return a + std::log1p(std::exp(b - a));
}

inline double sigmoid(double x) {
  if (x >= 0.0) {
    double e = std::exp(-x);
    return 1.0 / (1.0 + e);
  } else {
    double e = std::exp(x);
    return e / (1.0 + e);
  }
}

// Standard normal log-CDF and inverse Mills ratio phi(z) / Phi(z) (stable down to z = -30)
inline double norm_log_cdf(double z) {
  if (z > -6.0) {
    double p = 0.5 * std::erfc(-z * INV_SQRT_2);
    return std::log(std::max(1e-300, p));
  }
  // Asymptotic Mills expansion for deep left tail
  double invz = 1.0 / z;
  double invz2 = invz * invz;
  double series = 1.0 - invz2 + 3.0 * invz2 * invz2;
  return -0.5 * z * z - 0.5 * LOG_2PI + std::log(std::max(1e-300, -invz * series));
}

inline double norm_inv_mills(double z) {
  // Returns phi(z) / Phi(z) stably for all z
  if (z > -6.0) {
    double p = 0.5 * std::erfc(-z * INV_SQRT_2);
    if (p < 1e-300) return -z;
    double pdf = INV_SQRT_2PI * std::exp(-0.5 * z * z);
    return pdf / p;
  }
  // Asymptotic: phi(z)/Phi(z) ~ -z - 1/z + 2/z^3
  double invz = 1.0 / z;
  return -z - invz + 2.0 * invz * invz * invz;
}

// Digamma and trigamma via R's exact mathlib
inline double digamma_fn(double x) { return R::digamma(std::max(1e-12, x)); }
inline double trigamma_fn(double x) { return R::trigamma(std::max(1e-12, x)); }

// Exact scalar log-density for cell (i, j) in cluster k
// Parameters:
//  mu   : mean (or location for Gaussian/Student-t/Tobit/Ordinal)
//  disp : variance sigma^2 (Gaussian/Student-t/Tobit), dispersion phi (Gamma/IG),
//         size theta (NB2/ZINB), or df nu (Student-t passes nu in param2)
//  pi0  : structural zero probability in [0, 1) for ZIP/ZINB
//  param2: extra column parameter (df nu for Student-t, lod for Tobit)
//  wt   : observation weight / binomial trials (default 1)
//  off  : offset (additive on linear/log scale for Poisson/NB2/ZIP/ZINB -> multiplies mean by exp(off))
inline double cell_loglik(int fid, double y, double wt, double off,
                          double mu, double disp, double pi0, double param2) {
  if (!std::isfinite(y) || wt <= 0.0) return 0.0;
  switch (fid) {
    case 0: { // Gaussian
      double s2 = std::max(1e-8, disp);
      double r = y - (mu + off);
      return -0.5 * wt * (LOG_2PI + std::log(s2) + (r * r) / s2);
    }
    case 1: { // Poisson
      double lam = std::max(1e-10, mu * std::exp(std::max(-20.0, std::min(20.0, off))));
      double yc = std::max(0.0, y);
      return wt * (yc * std::log(lam) - lam - std::lgamma(yc + 1.0));
    }
    case 2: { // Binomial (y is proportion in [0,1], wt = trials)
      double p = std::max(1e-10, std::min(1.0 - 1e-10, mu));
      double yc = std::max(0.0, std::min(1.0, y));
      double k = yc * wt;
      double cnst = (wt > 1.0 + 1e-9) ? (std::lgamma(wt + 1.0) - std::lgamma(k + 1.0) - std::lgamma(wt - k + 1.0)) : 0.0;
      return cnst + k * std::log(p) + (wt - k) * std::log(1.0 - p);
    }
    case 3: { // Gamma (disp = dispersion phi, shape = 1/phi)
      double m = std::max(1e-10, mu * std::exp(std::max(-20.0, std::min(20.0, off))));
      double yc = std::max(1e-10, y);
      double shape = 1.0 / std::max(1e-6, disp);
      return wt * (shape * (std::log(shape / m) + std::log(yc) - yc / m) - std::log(yc) - std::lgamma(shape));
    }
    case 4: { // Inverse Gaussian (disp = dispersion phi)
      double m = std::max(1e-10, mu);
      double yc = std::max(1e-10, y);
      double phi = std::max(1e-8, disp);
      double diff = yc - m;
      return wt * (-0.5 * (LOG_2PI + std::log(phi) + 3.0 * std::log(yc)) - (diff * diff) / (2.0 * phi * m * m * yc));
    }
    case 5: { // Negative Binomial NB2 (disp = size theta)
      double m = std::max(1e-10, mu * std::exp(std::max(-20.0, std::min(20.0, off))));
      double yc = std::max(0.0, y);
      double th = std::max(1e-4, disp);
      return wt * (std::lgamma(yc + th) - std::lgamma(th) - std::lgamma(yc + 1.0) +
                   th * std::log(th / (th + m)) + yc * std::log(m / (th + m)));
    }
    case 6: { // Student-t (disp = scale^2, param2 = df nu)
      double s2 = std::max(1e-8, disp);
      double nu = std::max(1.5, param2);
      double r = y - (mu + off);
      double cnst = std::lgamma(0.5 * (nu + 1.0)) - std::lgamma(0.5 * nu) - 0.5 * std::log(nu * M_PI * s2);
      return wt * (cnst - 0.5 * (nu + 1.0) * std::log1p((r * r) / (nu * s2)));
    }
    case 7: { // Zero-Inflated Poisson (ZIP)
      double lam = std::max(1e-10, mu * std::exp(std::max(-20.0, std::min(20.0, off))));
      double p0 = std::max(1e-9, std::min(1.0 - 1e-9, pi0));
      double yc = std::max(0.0, y);
      if (yc <= 1e-12) {
        return wt * log_add_exp(std::log(p0), std::log(1.0 - p0) - lam);
      }
      return wt * (std::log(1.0 - p0) + yc * std::log(lam) - lam - std::lgamma(yc + 1.0));
    }
    case 8: { // Zero-Inflated Negative Binomial (ZINB)
      double m = std::max(1e-10, mu * std::exp(std::max(-20.0, std::min(20.0, off))));
      double th = std::max(1e-4, disp);
      double p0 = std::max(1e-9, std::min(1.0 - 1e-9, pi0));
      double yc = std::max(0.0, y);
      double log_nb0 = th * std::log(th / (th + m));
      if (yc <= 1e-12) {
        return wt * log_add_exp(std::log(p0), std::log(1.0 - p0) + log_nb0);
      }
      double lnb = std::lgamma(yc + th) - std::lgamma(th) - std::lgamma(yc + 1.0) +
                   log_nb0 + yc * std::log(m / (th + m));
      return wt * (std::log(1.0 - p0) + lnb);
    }
    case 12: { // Left-censored Tobit Gaussian (param2 = lod)
      double s2 = std::max(1e-8, disp);
      double sd = std::sqrt(s2);
      double loc = mu + off;
      double lod = param2;
      if (y <= lod + 1e-12) {
        return wt * norm_log_cdf((lod - loc) / sd);
      }
      double r = y - loc;
      return -0.5 * wt * (LOG_2PI + std::log(s2) + (r * r) / s2);
    }
    default:
      return 0.0;
  }
}

// Exact scalar unit deviance d(y, mu) for Bregman clustering / glmDist / glmCluster
inline double unit_deviance(int fid, double y, double mu, double theta) {
  switch (fid) {
    case 0: { // Gaussian
      double d = y - mu;
      return d * d;
    }
    case 1: { // Poisson
      double m = std::max(1e-12, mu);
      if (y <= 1e-12) return 2.0 * m;
      return 2.0 * (y * std::log(y / m) - (y - m));
    }
    case 2: { // Binomial (y in [0,1])
      double m = std::max(1e-12, std::min(1.0 - 1e-12, mu));
      double t1 = (y > 1e-12) ? (y * std::log(y / m)) : 0.0;
      double t2 = (1.0 - y > 1e-12) ? ((1.0 - y) * std::log((1.0 - y) / (1.0 - m))) : 0.0;
      return 2.0 * (t1 + t2);
    }
    case 3: { // Gamma
      double yc = std::max(1e-12, y);
      double m = std::max(1e-12, mu);
      return 2.0 * (-std::log(yc / m) + (yc - m) / m);
    }
    case 4: { // Inverse Gaussian
      double yc = std::max(1e-12, y);
      double m = std::max(1e-12, mu);
      double d = yc - m;
      return (d * d) / (m * m * yc);
    }
    case 5: { // NB2
      double m = std::max(1e-12, mu);
      double th = std::max(1e-4, theta);
      double t1 = (y > 1e-12) ? (y * std::log(y / m)) : 0.0;
      double t2 = (y + th) * std::log((y + th) / (m + th));
      return 2.0 * (t1 - t2);
    }
    default: {
      double d = y - mu;
      return d * d;
    }
  }
}

// Exact Dirichlet-Multinomial row log-likelihood for observation y_i[0..p-1] under alpha[0..p-1]
inline double dm_row_loglik(const double* y_row, int p, const double* alpha) {
  double N = 0.0, A = 0.0;
  double sum_lg_y = 0.0, sum_lg_ya = 0.0, sum_lg_a = 0.0;
  for (int j = 0; j < p; ++j) {
    double yj = y_row[j];
    if (!std::isfinite(yj)) continue;
    yj = std::max(0.0, yj);
    double aj = std::max(1e-8, alpha[j]);
    N += yj;
    A += aj;
    sum_lg_y += std::lgamma(yj + 1.0);
    sum_lg_ya += std::lgamma(yj + aj);
    sum_lg_a += std::lgamma(aj);
  }
  if (A <= 0.0) return 0.0;
  return std::lgamma(N + 1.0) - sum_lg_y + std::lgamma(A) - std::lgamma(N + A) + sum_lg_ya - sum_lg_a;
}

} // namespace ac

#endif
