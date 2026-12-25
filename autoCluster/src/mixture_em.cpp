#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "cluster_families.h"

using namespace Rcpp;

inline double get_mat_entry(const double* ptr, int nrow, int ncol, int i, int j) {
  if (nrow == 1 && ncol == 1) return ptr[0];
  if (ncol == 1) return ptr[i];
  if (nrow == 1) return ptr[j];
  return ptr[size_t(j) * nrow + i];
}

// Compute exact single-column M-step and null (K=1) parameters for column j
// Supports families 0..8 and 10..12 (family 9 = DM is handled row-wise jointly)
struct ColParams {
  std::vector<double> mu;     // length K (for fid 0..8, 11, 12)
  std::vector<double> disp;   // length K (sigma^2 for 0,6,12; phi for 3,4; theta for 5,8)
  std::vector<double> pi0;    // length K (ZIP/ZINB structural zero prob)
  std::vector<double> cat_p;  // length L * K (for fid == 10)
  std::vector<double> cuts;   // length L - 1 (for fid == 11)
  int n_levels = 0;
};

static void fit_col_params(
    int fid, int n, int K, const double* yj, const double* W, int wn, int wm,
    const double* O, int on, int om, int j, const std::vector<double>& gamma,
    double param2, int cov_type, bool est_disp, ColParams& cp) {

  const double EPS_W = 1e-12;
  if (fid == 10) {
    // Categorical (levels 1..L)
    int L = cp.n_levels;
    cp.cat_p.assign(size_t(L) * K, 0.0);
    for (int k = 0; k < K; ++k) {
      double tot = 0.0;
      for (int l = 0; l < L; ++l) cp.cat_p[size_t(k) * L + l] = 0.05; // tiny Dirichlet(0.05) smoothing
      tot = 0.05 * L;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        int lv = static_cast<int>(std::round(yv)) - 1;
        if (lv < 0 || lv >= L) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        cp.cat_p[size_t(k) * L + lv] += g;
        tot += g;
      }
      for (int l = 0; l < L; ++l) cp.cat_p[size_t(k) * L + l] /= std::max(EPS_W, tot);
    }
    return;
  }

  if (fid == 11) {
    // Ordinal cumulative logit: fixed marginal cutpoints, update cluster shift mu[k] via 1-D Newton
    int L = cp.n_levels;
    for (int k = 0; k < K; ++k) {
      double eta = cp.mu[k];
      for (int it = 0; it < 6; ++it) {
        double grad = 0.0, hess = 1e-4;
        for (int i = 0; i < n; ++i) {
          double yv = yj[i];
          if (!std::isfinite(yv)) continue;
          int lv = static_cast<int>(std::round(yv));
          if (lv < 1 || lv > L) continue;
          double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
          if (g <= 1e-14) continue;
          double off = get_mat_entry(O, on, om, i, j);
          double s_hi = (lv == L) ? 1.0 : ac::sigmoid(cp.cuts[lv - 1] - eta - off);
          double s_lo = (lv == 1) ? 0.0 : ac::sigmoid(cp.cuts[lv - 2] - eta - off);
          double pr = std::max(1e-10, s_hi - s_lo);
          // d/d(eta) (s_hi - s_lo) = -(s_hi*(1-s_hi) - s_lo*(1-s_lo))
          double d1 = -(s_hi * (1.0 - s_hi) - s_lo * (1.0 - s_lo));
          double r = d1 / pr;
          grad += g * r;
          hess += g * (r * r); // Gauss-Newton / Fisher weight >= 0
        }
        double step = std::max(-2.0, std::min(2.0, grad / hess));
        eta = std::max(-8.0, std::min(8.0, eta + step));
        if (std::abs(step) < 1e-5) break;
      }
      cp.mu[k] = eta;
    }
    return;
  }

  // Families 0..8 and 12
  double pooled_ss = 0.0, pooled_wt = 0.0;
  for (int k = 0; k < K; ++k) {
    if (fid == 0) {
      // Gaussian
      double sw = 0.0, sy = 0.0;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        double off = get_mat_entry(O, on, om, i, j);
        sw += g;
        sy += g * (yv - off);
      }
      if (sw > EPS_W) cp.mu[k] = sy / sw;
      if (est_disp) {
        double ss = 0.0;
        for (int i = 0; i < n; ++i) {
          double yv = yj[i];
          if (!std::isfinite(yv)) continue;
          double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
          double r = (yv - get_mat_entry(O, on, om, i, j)) - cp.mu[k];
          ss += g * r * r;
        }
        pooled_ss += ss;
        pooled_wt += sw;
        if (cov_type == 0) cp.disp[k] = std::max(1e-4, (ss + 1e-3) / (sw + 1e-3));
      }
    } else if (fid == 6) {
      // Student-t exact scale-mixture EM (param2 = nu)
      double nu = std::max(1.5, param2);
      double s2_old = std::max(1e-4, cp.disp[k]);
      double mu_old = cp.mu[k];
      double swu = 0.0, syu = 0.0, sw = 0.0;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        double off = get_mat_entry(O, on, om, i, j);
        double r = (yv - off) - mu_old;
        double u = (nu + 1.0) / (nu + (r * r) / s2_old);
        swu += g * u;
        syu += g * u * (yv - off);
        sw += g;
      }
      if (swu > EPS_W) cp.mu[k] = syu / swu;
      if (est_disp) {
        double ss = 0.0;
        for (int i = 0; i < n; ++i) {
          double yv = yj[i];
          if (!std::isfinite(yv)) continue;
          double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
          double off = get_mat_entry(O, on, om, i, j);
          double r0 = (yv - off) - mu_old;
          double u = (nu + 1.0) / (nu + (r0 * r0) / s2_old);
          double r1 = (yv - off) - cp.mu[k];
          ss += g * u * r1 * r1;
        }
        pooled_ss += ss;
        pooled_wt += sw;
        if (cov_type == 0) cp.disp[k] = std::max(1e-4, (ss + 1e-3) / (sw + 1e-3));
      }
    } else if (fid == 12) {
      // Left-censored Tobit Gaussian exact EM (param2 = lod)
      double lod = param2;
      double s2_old = std::max(1e-4, cp.disp[k]);
      double sd_old = std::sqrt(s2_old);
      double mu_old = cp.mu[k];
      double sw = 0.0, sy = 0.0, sy2 = 0.0;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        double off = get_mat_entry(O, on, om, i, j);
        double y_imp, y2_imp;
        if (yv <= lod + 1e-12) {
          double z = (lod - (mu_old + off)) / sd_old;
          double m = ac::norm_inv_mills(z);
          y_imp = mu_old - sd_old * m;
          double v_cond = s2_old * std::max(1e-6, 1.0 - z * m - m * m);
          y2_imp = y_imp * y_imp + v_cond;
        } else {
          y_imp = yv - off;
          y2_imp = y_imp * y_imp;
        }
        sw += g;
        sy += g * y_imp;
        sy2 += g * y2_imp;
      }
      if (sw > EPS_W) {
        cp.mu[k] = sy / sw;
        if (est_disp) {
          double ss = std::max(0.0, sy2 - sw * cp.mu[k] * cp.mu[k]);
          pooled_ss += ss;
          pooled_wt += sw;
          if (cov_type == 0) cp.disp[k] = std::max(1e-4, (ss + 1e-3) / (sw + 1e-3));
        }
      }
    } else if (fid == 1) {
      // Poisson (exact closed form with offset)
      double num = 1e-4, den = 1e-4;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        double eoff = std::exp(std::max(-20.0, std::min(20.0, get_mat_entry(O, on, om, i, j))));
        num += g * std::max(0.0, yv);
        den += g * eoff;
      }
      cp.mu[k] = std::max(1e-6, num / std::max(EPS_W, den));
    } else if (fid == 2) {
      // Binomial / Bernoulli (exact closed form with tiny Beta smoothing)
      double num = 1e-3, den = 2e-3;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double wt = get_mat_entry(W, wn, wm, i, j);
        double g = gamma[size_t(k) * n + i] * wt;
        num += g * std::max(0.0, std::min(1.0, yv));
        den += g;
      }
      cp.mu[k] = std::max(1e-5, std::min(1.0 - 1e-5, num / std::max(EPS_W, den)));
    } else if (fid == 3 || fid == 4) {
      // Gamma or Inverse Gaussian
      double num = 1e-4, den = 1e-4;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        double eoff = (fid == 3) ? std::exp(std::max(-20.0, std::min(20.0, get_mat_entry(O, on, om, i, j)))) : 1.0;
        num += g * std::max(1e-8, yv) / eoff;
        den += g;
      }
      cp.mu[k] = std::max(1e-6, num / std::max(EPS_W, den));
    } else if (fid == 5) {
      // Negative Binomial NB2 (exact weighted 1-D Newton on log(mu_jk))
      double th = std::max(1e-4, cp.disp[k]);
      double eta = std::log(std::max(1e-6, cp.mu[k]));
      for (int it = 0; it < 5; ++it) {
        double grad = 0.0, hess = 1e-4;
        double mu_k = std::exp(eta);
        for (int i = 0; i < n; ++i) {
          double yv = yj[i];
          if (!std::isfinite(yv)) continue;
          double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
          if (g <= 1e-14) continue;
          double eoff = std::exp(std::max(-20.0, std::min(20.0, get_mat_entry(O, on, om, i, j))));
          double m_ij = mu_k * eoff;
          double w_nb = th / (th + m_ij);
          grad += g * (std::max(0.0, yv) - m_ij) * w_nb;
          hess += g * m_ij * w_nb;
        }
        double step = std::max(-2.0, std::min(2.0, grad / hess));
        eta = std::max(-14.0, std::min(14.0, eta + step));
        if (std::abs(step) < 1e-5) break;
      }
      cp.mu[k] = std::exp(eta);
    } else if (fid == 7) {
      // Zero-Inflated Poisson (ZIP) exact nested EM
      double mu_old = std::max(1e-6, cp.mu[k]);
      double p0_old = std::max(1e-6, std::min(1.0 - 1e-6, cp.pi0[k]));
      double sum_tau = 0.02, sum_g = 0.04;
      double num = 1e-4, den = 1e-4;
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        if (g <= 1e-14) continue;
        double eoff = std::exp(std::max(-20.0, std::min(20.0, get_mat_entry(O, on, om, i, j))));
        double lam = mu_old * eoff;
        double tau = 0.0;
        if (yv <= 1e-12) {
          double lp0 = std::log(p0_old);
          double lp1 = std::log(1.0 - p0_old) - lam;
          tau = std::exp(lp0 - ac::log_add_exp(lp0, lp1));
        }
        sum_tau += g * tau;
        sum_g += g;
        double act = g * (1.0 - tau);
        num += act * std::max(0.0, yv);
        den += act * eoff;
      }
      cp.pi0[k] = std::max(1e-5, std::min(0.995, sum_tau / sum_g));
      cp.mu[k] = std::max(1e-6, num / std::max(EPS_W, den));
    } else if (fid == 8) {
      // Zero-Inflated Negative Binomial (ZINB) exact nested EM + Newton M-step
      double mu_old = std::max(1e-6, cp.mu[k]);
      double th = std::max(1e-4, cp.disp[k]);
      double p0_old = std::max(1e-6, std::min(1.0 - 1e-6, cp.pi0[k]));
      double sum_tau = 0.02, sum_g = 0.04;
      std::vector<double> act_w(n, 0.0);
      for (int i = 0; i < n; ++i) {
        double yv = yj[i];
        if (!std::isfinite(yv)) continue;
        double g = gamma[size_t(k) * n + i] * get_mat_entry(W, wn, wm, i, j);
        if (g <= 1e-14) continue;
        double eoff = std::exp(std::max(-20.0, std::min(20.0, get_mat_entry(O, on, om, i, j))));
        double m_ij = mu_old * eoff;
        double tau = 0.0;
        if (yv <= 1e-12) {
          double lp0 = std::log(p0_old);
          double lp1 = std::log(1.0 - p0_old) + th * std::log(th / (th + m_ij));
          tau = std::exp(lp0 - ac::log_add_exp(lp0, lp1));
        }
        sum_tau += g * tau;
        sum_g += g;
        act_w[i] = g * (1.0 - tau);
      }
      cp.pi0[k] = std::max(1e-5, std::min(0.995, sum_tau / sum_g));
      double eta = std::log(mu_old);
      for (int it = 0; it < 4; ++it) {
        double grad = 0.0, hess = 1e-4;
        double mu_k = std::exp(eta);
        for (int i = 0; i < n; ++i) {
          double aw = act_w[i];
          if (aw <= 1e-14) continue;
          double eoff = std::exp(std::max(-20.0, std::min(20.0, get_mat_entry(O, on, om, i, j))));
          double m_ij = mu_k * eoff;
          double w_nb = th / (th + m_ij);
          grad += aw * (std::max(0.0, yj[i]) - m_ij) * w_nb;
          hess += aw * m_ij * w_nb;
        }
        double step = std::max(-2.0, std::min(2.0, grad / hess));
        eta = std::max(-14.0, std::min(14.0, eta + step));
        if (std::abs(step) < 1e-5) break;
      }
      cp.mu[k] = std::exp(eta);
    }
  }

  // Shared variance across clusters when cov_type == 1
  if ((fid == 0 || fid == 6 || fid == 12) && est_disp && cov_type == 1) {
    double s2_sh = std::max(1e-4, (pooled_ss + 1e-3) / (pooled_wt + 1e-3));
    for (int k = 0; k < K; ++k) cp.disp[k] = s2_sh;
  }
}

static double eval_col_cell_ll(int fid, double y, double wt, double off,
                               const ColParams& cp, int k, double param2) {
  if (!std::isfinite(y) || wt <= 0.0) return 0.0;
  if (fid == 10) {
    int lv = static_cast<int>(std::round(y)) - 1;
    if (lv < 0 || lv >= cp.n_levels) return 0.0;
    return wt * std::log(std::max(1e-12, cp.cat_p[size_t(k) * cp.n_levels + lv]));
  }
  if (fid == 11) {
    int lv = static_cast<int>(std::round(y));
    int L = cp.n_levels;
    if (lv < 1 || lv > L) return 0.0;
    double eta = cp.mu[k] + off;
    double s_hi = (lv == L) ? 1.0 : ac::sigmoid(cp.cuts[lv - 1] - eta);
    double s_lo = (lv == 1) ? 0.0 : ac::sigmoid(cp.cuts[lv - 2] - eta);
    return wt * std::log(std::max(1e-12, s_hi - s_lo));
  }
  return ac::cell_loglik(fid, y, wt, off, cp.mu[k], cp.disp[k], cp.pi0[k], param2);
}

// Unified OpenMP Exponential-Family, Mixed-Type, Feature-Sparse & Dirichlet-Multinomial EM
// [[Rcpp::export]]
List mixture_em_cpp(
    const NumericMatrix& Y, const NumericMatrix& O, const NumericMatrix& W,
    const IntegerVector& fid_vec, const NumericVector& init_disp,
    const NumericVector& param2_vec, const IntegerVector& n_levels_vec,
    const List& cuts_list, const NumericMatrix& init_gamma,
    int K, int cov_type, bool hard_mode, bool sparse_features,
    const NumericVector& feat_price, int max_iter, double tol, int ncores) {

  const int n = Y.nrow();
  const int p = Y.ncol();
  const int on = O.nrow(), om = O.ncol();
  const int wn = W.nrow(), wm = W.ncol();
  const double* yp = Y.begin();
  const double* op = O.begin();
  const double* wp = W.begin();
  const bool is_dm = (p > 0 && fid_vec[0] == 9);

  std::vector<double> gamma(size_t(n) * K, 0.0);
  for (int k = 0; k < K; ++k) {
    for (int i = 0; i < n; ++i) gamma[size_t(k) * n + i] = init_gamma(i, k);
  }
  std::vector<double> pi_k(K, 1.0 / K);

  // =========================================================================
  // SPECIAL PATH: Overdispersed Dirichlet-Multinomial (DM) Row-Level Mixture
  // =========================================================================
  if (is_dm) {
    // Row-major copy for fast row-wise DM loglik and Minka fixed-point M-step
    std::vector<double> Y_rm(size_t(n) * p, 0.0);
    std::vector<double> row_N(n, 0.0);
    for (int i = 0; i < n; ++i) {
      double s = 0.0;
      for (int j = 0; j < p; ++j) {
        double v = yp[size_t(j) * n + i];
        Y_rm[size_t(i) * p + j] = v;
        if (std::isfinite(v)) s += std::max(0.0, v);
      }
      row_N[i] = s;
    }

    // Initialise alpha_dm (p x K, column-major: cluster k -> offset k*p)
    std::vector<double> alpha_dm(size_t(p) * K, 1.0);
    for (int k = 0; k < K; ++k) {
      double tot_w = 0.0;
      std::vector<double> mean_p(p, 1e-4);
      for (int i = 0; i < n; ++i) {
        double g = gamma[size_t(k) * n + i];
        if (g <= 1e-12 || row_N[i] <= 0.0) continue;
        tot_w += g;
        for (int j = 0; j < p; ++j) {
          double v = Y_rm[size_t(i) * p + j];
          if (std::isfinite(v)) mean_p[j] += g * std::max(0.0, v) / row_N[i];
        }
      }
      double sum_p = 0.0;
      for (int j = 0; j < p; ++j) sum_p += mean_p[j];
      double init_prec = std::min(50.0, std::max(2.0, double(p) * 0.5));
      for (int j = 0; j < p; ++j) {
        alpha_dm[size_t(k) * p + j] = std::max(1e-3, init_prec * mean_p[j] / std::max(1e-12, sum_p));
      }
    }

    double prev_ll = -std::numeric_limits<double>::infinity();
    bool converged = false;
    int iter_used = 0;

    for (int it = 0; it < max_iter; ++it) {
      iter_used = it + 1;
      // M-step: Minka's monotone fixed-point update for Dirichlet-Multinomial alpha_k
      for (int k = 0; k < K; ++k) {
        double nk = 0.0;
        for (int i = 0; i < n; ++i) nk += gamma[size_t(k) * n + i];
        pi_k[k] = std::max(1e-6, nk / n);
        double* ak = alpha_dm.data() + size_t(k) * p;
        for (int m_it = 0; m_it < 8; ++m_it) {
          double A_k = 0.0;
          for (int j = 0; j < p; ++j) A_k += ak[j];
          double dig_A = ac::digamma_fn(A_k);
          double den = 1e-12;
          for (int i = 0; i < n; ++i) {
            double g = gamma[size_t(k) * n + i];
            if (g <= 1e-14 || row_N[i] <= 0.0) continue;
            den += g * (ac::digamma_fn(row_N[i] + A_k) - dig_A);
          }
          double max_rel = 0.0;
          for (int j = 0; j < p; ++j) {
            double aj = ak[j];
            double dig_a = ac::digamma_fn(aj);
            double num = 0.0;
            for (int i = 0; i < n; ++i) {
              double g = gamma[size_t(k) * n + i];
              if (g <= 1e-14) continue;
              double yij = Y_rm[size_t(i) * p + j];
              if (!std::isfinite(yij) || yij <= 0.0) continue;
              num += g * (ac::digamma_fn(yij + aj) - dig_a);
            }
            double aj_new = std::max(1e-4, std::min(1e4, aj * (num + 1e-8) / den));
            max_rel = std::max(max_rel, std::abs(aj_new - aj) / std::max(1e-6, aj));
            ak[j] = aj_new;
          }
          if (max_rel < 1e-4) break;
        }
      }
      double sum_pi = std::accumulate(pi_k.begin(), pi_k.end(), 0.0);
      for (int k = 0; k < K; ++k) pi_k[k] /= sum_pi;

      // E-step in parallel across observations
      double ll_tot = 0.0;
      #ifdef _OPENMP
      #pragma omp parallel for reduction(+:ll_tot) num_threads(std::max(1, ncores))
      #endif
      for (int i = 0; i < n; ++i) {
        const double* y_row = Y_rm.data() + size_t(i) * p;
        std::vector<double> lps(K, 0.0);
        double mx = -std::numeric_limits<double>::infinity();
        int best_k = 0;
        for (int k = 0; k < K; ++k) {
          double v = std::log(pi_k[k]) + ac::dm_row_loglik(y_row, p, alpha_dm.data() + size_t(k) * p);
          lps[k] = v;
          if (v > mx) { mx = v; best_k = k; }
        }
        if (hard_mode) {
          ll_tot += mx;
          for (int k = 0; k < K; ++k) gamma[size_t(k) * n + i] = (k == best_k) ? 1.0 : 0.0;
        } else {
          double sum_e = 0.0;
          for (int k = 0; k < K; ++k) sum_e += std::exp(lps[k] - mx);
          double lse = mx + std::log(sum_e);
          ll_tot += lse;
          for (int k = 0; k < K; ++k) gamma[size_t(k) * n + i] = std::exp(lps[k] - lse);
        }
      }
      if (it > 1 && std::abs(ll_tot - prev_ll) <= tol * (1.0 + std::abs(prev_ll))) {
        prev_ll = ll_tot;
        converged = true;
        break;
      }
      prev_ll = ll_tot;
    }

    NumericMatrix G_out(n, K), A_out(p, K), MU_out(p, K);
    IntegerVector cl_out(n);
    for (int i = 0; i < n; ++i) {
      int bk = 0; double bv = -1.0;
      for (int k = 0; k < K; ++k) {
        double g = gamma[size_t(k) * n + i];
        G_out(i, k) = g;
        if (g > bv) { bv = g; bk = k; }
      }
      cl_out[i] = bk + 1;
    }
    for (int k = 0; k < K; ++k) {
      double Ak = 0.0;
      for (int j = 0; j < p; ++j) {
        A_out(j, k) = alpha_dm[size_t(k) * p + j];
        Ak += A_out(j, k);
      }
      for (int j = 0; j < p; ++j) MU_out(j, k) = A_out(j, k) / std::max(1e-12, Ak);
    }
    LogicalVector act_feat(p, true);
    return List::create(
      Named("loglik") = prev_ll,
      Named("gamma") = G_out,
      Named("cluster") = cl_out,
      Named("pi") = NumericVector(pi_k.begin(), pi_k.end()),
      Named("mu") = MU_out,
      Named("alpha_dm") = A_out,
      Named("active_features") = act_feat,
      Named("iterations") = iter_used,
      Named("converged") = converged
    );
  }

  // =========================================================================
  // UNIFIED PATH: All Column-Factorised EDF, Robust, Zero-Inflated, Censored,
  // Categorical, Ordinal & Mixed-Type Tables (with Group-L0 Feature Selection!)
  // =========================================================================
  std::vector<ColParams> cols(p), null_cols(p);
  std::vector<double> null_col_ll(p, 0.0);
  std::vector<bool> active_feat(p, true);
  std::vector<double> ones_gamma(n, 1.0);

  // Initialise column parameters and fit exact K=1 null model per column
  for (int j = 0; j < p; ++j) {
    int fid = fid_vec[j];
    const double* yj = yp + size_t(j) * n;
    cols[j].mu.assign(K, 0.0);
    cols[j].disp.assign(K, std::max(1e-4, init_disp[j]));
    cols[j].pi0.assign(K, 0.2);
    cols[j].n_levels = n_levels_vec[j];
    if (fid == 11 && !Rf_isNull(cuts_list[j])) {
      NumericVector cv = as<NumericVector>(cuts_list[j]);
      cols[j].cuts.assign(cv.begin(), cv.end());
    }
    // Null (K = 1) fit
    null_cols[j].mu.assign(1, (fid == 1 || fid == 3 || fid == 4 || fid == 5 || fid == 7 || fid == 8) ? 1.0 :
                              (fid == 2 ? 0.5 : 0.0));
    null_cols[j].disp.assign(1, std::max(1e-4, init_disp[j]));
    null_cols[j].pi0.assign(1, 0.2);
    null_cols[j].n_levels = n_levels_vec[j];
    null_cols[j].cuts = cols[j].cuts;
    for (int nit = 0; nit < ((fid == 6 || fid == 7 || fid == 8 || fid == 12) ? 10 : 2); ++nit) {
      fit_col_params(fid, n, 1, yj, wp, wn, wm, op, on, om, j, ones_gamma,
                     param2_vec[j], 0, (fid == 0 || fid == 6 || fid == 12), null_cols[j]);
    }
    double l0 = 0.0;
    for (int i = 0; i < n; ++i) {
      l0 += eval_col_cell_ll(fid, yj[i], get_mat_entry(wp, wn, wm, i, j),
                             get_mat_entry(op, on, om, i, j), null_cols[j], 0, param2_vec[j]);
    }
    null_col_ll[j] = l0;
    // Warm-start cluster columns from null values
    for (int k = 0; k < K; ++k) {
      cols[j].mu[k] = null_cols[j].mu[0];
      cols[j].disp[k] = null_cols[j].disp[0];
      cols[j].pi0[k] = null_cols[j].pi0[0];
    }
  }

  double prev_ll = -std::numeric_limits<double>::infinity();
  bool converged = false;
  int iter_used = 0;

  for (int it = 0; it < max_iter; ++it) {
    iter_used = it + 1;
    // Update mixing weights pi_k
    for (int k = 0; k < K; ++k) {
      double nk = 0.0;
      for (int i = 0; i < n; ++i) nk += gamma[size_t(k) * n + i];
      pi_k[k] = std::max(1e-6, nk / n);
    }
    double sum_pi = std::accumulate(pi_k.begin(), pi_k.end(), 0.0);
    for (int k = 0; k < K; ++k) pi_k[k] /= sum_pi;

    // M-step: update all p columns in parallel via OpenMP!
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 4) num_threads(std::max(1, ncores))
    #endif
    for (int j = 0; j < p; ++j) {
      int fid = fid_vec[j];
      const double* yj = yp + size_t(j) * n;
      bool est_d = (fid == 0 || fid == 6 || fid == 12);
      fit_col_params(fid, n, K, yj, wp, wn, wm, op, on, om, j, gamma,
                     param2_vec[j], cov_type, est_d, cols[j]);

      // Group-L0 feature selection: compare cluster-specific vs null log-likelihood
      if (sparse_features && K > 1 && it >= 1) {
        double ll_cl = 0.0;
        for (int k = 0; k < K; ++k) {
          for (int i = 0; i < n; ++i) {
            double g = gamma[size_t(k) * n + i];
            if (g <= 1e-14) continue;
            ll_cl += g * eval_col_cell_ll(fid, yj[i], get_mat_entry(wp, wn, wm, i, j),
                                          get_mat_entry(op, on, om, i, j), cols[j], k, param2_vec[j]);
          }
        }
        double gain2 = 2.0 * (ll_cl - null_col_ll[j]);
        if (gain2 <= feat_price[j]) {
          active_feat[j] = false;
          // Pool inactive feature cleanly to its K=1 null parameters
          for (int k = 0; k < K; ++k) {
            cols[j].mu[k] = null_cols[j].mu[0];
            cols[j].disp[k] = null_cols[j].disp[0];
            cols[j].pi0[k] = null_cols[j].pi0[0];
          }
          if (fid == 10) {
            int L = cols[j].n_levels;
            for (int k = 0; k < K; ++k) {
              for (int l = 0; l < L; ++l) cols[j].cat_p[size_t(k) * L + l] = null_cols[j].cat_p[l];
            }
          }
        } else {
          active_feat[j] = true;
        }
      }
    }

    // Spherical covariance pooling (cov_type == 2) across continuous columns
    if (cov_type == 2) {
      double tot_s2 = 0.0; int cnt_c = 0;
      for (int j = 0; j < p; ++j) {
        if (fid_vec[j] == 0 || fid_vec[j] == 6 || fid_vec[j] == 12) {
          for (int k = 0; k < K; ++k) { tot_s2 += cols[j].disp[k]; cnt_c++; }
        }
      }
      if (cnt_c > 0) {
        double sph = std::max(1e-4, tot_s2 / cnt_c);
        for (int j = 0; j < p; ++j) {
          if (fid_vec[j] == 0 || fid_vec[j] == 6 || fid_vec[j] == 12) {
            for (int k = 0; k < K; ++k) cols[j].disp[k] = sph;
          }
        }
      }
    }

    // E-step: compute exact observation x cluster log-likelihoods in parallel!
    double ll_tot = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:ll_tot) num_threads(std::max(1, ncores))
    #endif
    for (int i = 0; i < n; ++i) {
      std::vector<double> lps(K, 0.0);
      for (int k = 0; k < K; ++k) lps[k] = std::log(pi_k[k]);
      double const_inactive = 0.0;
      for (int j = 0; j < p; ++j) {
        double yij = yp[size_t(j) * n + i];
        if (!std::isfinite(yij)) continue;
        double wij = get_mat_entry(wp, wn, wm, i, j);
        double oij = get_mat_entry(op, on, om, i, j);
        if (!active_feat[j]) {
          const_inactive += eval_col_cell_ll(fid_vec[j], yij, wij, oij, null_cols[j], 0, param2_vec[j]);
        } else {
          for (int k = 0; k < K; ++k) {
            lps[k] += eval_col_cell_ll(fid_vec[j], yij, wij, oij, cols[j], k, param2_vec[j]);
          }
        }
      }
      double mx = -std::numeric_limits<double>::infinity();
      int best_k = 0;
      for (int k = 0; k < K; ++k) {
        lps[k] += const_inactive;
        if (lps[k] > mx) { mx = lps[k]; best_k = k; }
      }
      if (hard_mode) {
        ll_tot += mx;
        for (int k = 0; k < K; ++k) gamma[size_t(k) * n + i] = (k == best_k) ? 1.0 : 0.0;
      } else {
        double sum_e = 0.0;
        for (int k = 0; k < K; ++k) sum_e += std::exp(lps[k] - mx);
        double lse = mx + std::log(sum_e);
        ll_tot += lse;
        for (int k = 0; k < K; ++k) gamma[size_t(k) * n + i] = std::exp(lps[k] - lse);
      }
    }

    if (it > 2 && std::abs(ll_tot - prev_ll) <= tol * (1.0 + std::abs(prev_ll))) {
      prev_ll = ll_tot;
      converged = true;
      break;
    }
    prev_ll = ll_tot;
  }

  // Pack outputs
  NumericMatrix G_out(n, K), MU_out(p, K), DISP_out(p, K), PI0_out(p, K);
  NumericVector NULL_MU(p), NULL_DISP(p), NULL_PI0(p);
  List CAT_P(p), NULL_CAT_P(p);
  IntegerVector cl_out(n);
  LogicalVector act_out(p);

  for (int i = 0; i < n; ++i) {
    int bk = 0; double bv = -1.0;
    for (int k = 0; k < K; ++k) {
      double g = gamma[size_t(k) * n + i];
      G_out(i, k) = g;
      if (g > bv) { bv = g; bk = k; }
    }
    cl_out[i] = bk + 1;
  }
  for (int j = 0; j < p; ++j) {
    act_out[j] = active_feat[j];
    NULL_MU[j] = null_cols[j].mu[0];
    NULL_DISP[j] = null_cols[j].disp[0];
    NULL_PI0[j] = null_cols[j].pi0[0];
    for (int k = 0; k < K; ++k) {
      MU_out(j, k) = cols[j].mu[k];
      DISP_out(j, k) = cols[j].disp[k];
      PI0_out(j, k) = cols[j].pi0[k];
    }
    if (fid_vec[j] == 10) {
      int L = cols[j].n_levels;
      NumericMatrix cp_m(L, K);
      for (int k = 0; k < K; ++k)
        for (int l = 0; l < L; ++l) cp_m(l, k) = cols[j].cat_p[size_t(k) * L + l];
      CAT_P[j] = cp_m;
      NULL_CAT_P[j] = NumericVector(null_cols[j].cat_p.begin(), null_cols[j].cat_p.end());
    }
  }

  return List::create(
    Named("loglik") = prev_ll,
    Named("gamma") = G_out,
    Named("cluster") = cl_out,
    Named("pi") = NumericVector(pi_k.begin(), pi_k.end()),
    Named("mu") = MU_out,
    Named("disp") = DISP_out,
    Named("pi0") = PI0_out,
    Named("cat_p") = CAT_P,
    Named("null_mu") = NULL_MU,
    Named("null_disp") = NULL_DISP,
    Named("null_pi0") = NULL_PI0,
    Named("null_cat_p") = NULL_CAT_P,
    Named("active_features") = act_out,
    Named("iterations") = iter_used,
    Named("converged") = converged
  );
}

// Fast exact evaluation of a fitted mixture model on new/validation data
// Returns per-observation loglik, total loglik, and posterior responsibilities gamma
// [[Rcpp::export]]
List eval_mixture_loglik_cpp(
    const NumericMatrix& Y, const NumericMatrix& O, const NumericMatrix& W,
    const IntegerVector& fid_vec, const NumericVector& pi_k,
    const NumericMatrix& mu, const NumericMatrix& disp, const NumericMatrix& pi0,
    const NumericMatrix& alpha_dm, const NumericVector& param2_vec,
    const List& cat_p_list, const List& cuts_list, int ncores) {

  const int n = Y.nrow();
  const int p = Y.ncol();
  const int K = pi_k.size();
  const int on = O.nrow(), om = O.ncol();
  const int wn = W.nrow(), wm = W.ncol();
  const double* yp = Y.begin();
  const double* op = O.begin();
  const double* wp = W.begin();
  const bool is_dm = (p > 0 && fid_vec[0] == 9);

  NumericVector obs_ll(n);
  NumericMatrix gamma_out(n, K);
  IntegerVector cl_out(n);

  if (is_dm) {
    std::vector<double> Y_rm(size_t(n) * p);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < p; ++j) Y_rm[size_t(i) * p + j] = yp[size_t(j) * n + i];
    double tot = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:tot) num_threads(std::max(1, ncores))
    #endif
    for (int i = 0; i < n; ++i) {
      std::vector<double> lps(K);
      double mx = -std::numeric_limits<double>::infinity();
      int bk = 0;
      for (int k = 0; k < K; ++k) {
        double v = std::log(std::max(1e-12, pi_k[k])) +
                   ac::dm_row_loglik(Y_rm.data() + size_t(i) * p, p, alpha_dm.begin() + size_t(k) * p);
        lps[k] = v;
        if (v > mx) { mx = v; bk = k; }
      }
      double se = 0.0;
      for (int k = 0; k < K; ++k) se += std::exp(lps[k] - mx);
      double lse = mx + std::log(se);
      obs_ll[i] = lse;
      tot += lse;
      cl_out[i] = bk + 1;
      for (int k = 0; k < K; ++k) gamma_out(i, k) = std::exp(lps[k] - lse);
    }
    return List::create(Named("loglik") = tot, Named("obs_loglik") = obs_ll,
                        Named("gamma") = gamma_out, Named("cluster") = cl_out);
  }

  // Unpack categorical / ordinal metadata
  std::vector<ColParams> cols(p);
  for (int j = 0; j < p; ++j) {
    cols[j].mu.resize(K); cols[j].disp.resize(K); cols[j].pi0.resize(K);
    for (int k = 0; k < K; ++k) {
      cols[j].mu[k] = mu(j, k);
      cols[j].disp[k] = disp(j, k);
      cols[j].pi0[k] = pi0(j, k);
    }
    if (fid_vec[j] == 10 && !Rf_isNull(cat_p_list[j])) {
      NumericMatrix cm = as<NumericMatrix>(cat_p_list[j]);
      cols[j].n_levels = cm.nrow();
      cols[j].cat_p.assign(cm.begin(), cm.end());
    }
    if (fid_vec[j] == 11 && !Rf_isNull(cuts_list[j])) {
      NumericVector cv = as<NumericVector>(cuts_list[j]);
      cols[j].cuts.assign(cv.begin(), cv.end());
      cols[j].n_levels = cv.size() + 1;
    }
  }

  double tot = 0.0;
  #ifdef _OPENMP
  #pragma omp parallel for reduction(+:tot) num_threads(std::max(1, ncores))
  #endif
  for (int i = 0; i < n; ++i) {
    std::vector<double> lps(K);
    for (int k = 0; k < K; ++k) lps[k] = std::log(std::max(1e-12, pi_k[k]));
    for (int j = 0; j < p; ++j) {
      double yij = yp[size_t(j) * n + i];
      if (!std::isfinite(yij)) continue;
      double wij = get_mat_entry(wp, wn, wm, i, j);
      double oij = get_mat_entry(op, on, om, i, j);
      for (int k = 0; k < K; ++k) {
        lps[k] += eval_col_cell_ll(fid_vec[j], yij, wij, oij, cols[j], k, param2_vec[j]);
      }
    }
    double mx = -std::numeric_limits<double>::infinity();
    int bk = 0;
    for (int k = 0; k < K; ++k) {
      if (lps[k] > mx) { mx = lps[k]; bk = k; }
    }
    double se = 0.0;
    for (int k = 0; k < K; ++k) se += std::exp(lps[k] - mx);
    double lse = mx + std::log(se);
    obs_ll[i] = lse;
    tot += lse;
    cl_out[i] = bk + 1;
    for (int k = 0; k < K; ++k) gamma_out(i, k) = std::exp(lps[k] - lse);
  }
  return List::create(Named("loglik") = tot, Named("obs_loglik") = obs_ll,
                      Named("gamma") = gamma_out, Named("cluster") = cl_out);
}

// Latent Block Model (LBM) Variational EM Co-Clustering (Kr row clusters x Kc col clusters)
// Supports Gaussian (0), Poisson (1), Binomial (2), NB2 (5), ZIP (7), ZINB (8) + native NAs!
// [[Rcpp::export]]
List bicluster_em_cpp(const NumericMatrix& Y, int fid, double disp_init,
                      const NumericMatrix& init_U, const NumericMatrix& init_V,
                      int max_iter, double tol, int ncores) {
  const int n = Y.nrow();
  const int p = Y.ncol();
  const int Kr = init_U.ncol();
  const int Kc = init_V.ncol();
  const double* yp = Y.begin();

  std::vector<double> U(init_U.begin(), init_U.end()); // n x Kr
  std::vector<double> V(init_V.begin(), init_V.end()); // p x Kc
  std::vector<double> pi_r(Kr, 1.0 / Kr), pi_c(Kc, 1.0 / Kc);
  std::vector<double> C_mu(Kr * Kc, (fid == 0) ? 0.0 : (fid == 2 ? 0.5 : 1.0));
  std::vector<double> C_disp(Kr * Kc, std::max(1e-4, disp_init));
  std::vector<double> C_pi0(Kr * Kc, 0.15);

  double prev_elbo = -std::numeric_limits<double>::infinity();
  bool converged = false;
  int iter_used = 0;

  for (int it = 0; it < max_iter; ++it) {
    iter_used = it + 1;
    for (int r = 0; r < Kr; ++r) {
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += U[size_t(r) * n + i];
      pi_r[r] = std::max(1e-6, s / n);
    }
    for (int c = 0; c < Kc; ++c) {
      double s = 0.0;
      for (int j = 0; j < p; ++j) s += V[size_t(c) * p + j];
      pi_c[c] = std::max(1e-6, s / p);
    }

    // M-step for Kr x Kc block parameters
    for (int r = 0; r < Kr; ++r) {
      for (int c = 0; c < Kc; ++c) {
        int b = r * Kc + c;
        double sw = 1e-4, sy = 0.0, ss = 0.0, stau = 0.02, sg = 0.04;
        double m0 = C_mu[b], p0 = C_pi0[b], th = C_disp[b];
        for (int j = 0; j < p; ++j) {
          double vjc = V[size_t(c) * p + j];
          if (vjc <= 1e-12) continue;
          const double* yj = yp + size_t(j) * n;
          for (int i = 0; i < n; ++i) {
            double yij = yj[i];
            if (!std::isfinite(yij)) continue;
            double g = U[size_t(r) * n + i] * vjc;
            if (g <= 1e-14) continue;
            if (fid == 7 || fid == 8) {
              double tau = 0.0;
              if (yij <= 1e-12) {
                double lp0 = std::log(p0);
                double lp1 = std::log(1.0 - p0) + ((fid == 7) ? -m0 : th * std::log(th / (th + m0)));
                tau = std::exp(lp0 - ac::log_add_exp(lp0, lp1));
              }
              stau += g * tau; sg += g;
              double act = g * (1.0 - tau);
              sw += act; sy += act * std::max(0.0, yij);
            } else {
              sw += g; sy += g * yij;
            }
          }
        }
        if (fid == 0) {
          C_mu[b] = sy / sw;
          for (int j = 0; j < p; ++j) {
            double vjc = V[size_t(c) * p + j];
            if (vjc <= 1e-12) continue;
            const double* yj = yp + size_t(j) * n;
            for (int i = 0; i < n; ++i) {
              double yij = yj[i];
              if (!std::isfinite(yij)) continue;
              double d = yij - C_mu[b];
              ss += U[size_t(r) * n + i] * vjc * d * d;
            }
          }
          C_disp[b] = std::max(1e-4, (ss + 1e-3) / (sw + 1e-3));
        } else if (fid == 2) {
          C_mu[b] = std::max(1e-4, std::min(1.0 - 1e-4, (sy + 1e-3) / (sw + 2e-3)));
        } else {
          C_mu[b] = std::max(1e-5, (sy + 1e-4) / sw);
          if (fid == 7 || fid == 8) C_pi0[b] = std::max(1e-4, std::min(0.99, stau / sg));
        }
      }
    }

    // E-step rows U
    double elbo = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:elbo) num_threads(std::max(1, ncores))
    #endif
    for (int i = 0; i < n; ++i) {
      std::vector<double> lr(Kr, 0.0);
      for (int r = 0; r < Kr; ++r) lr[r] = std::log(pi_r[r]);
      for (int j = 0; j < p; ++j) {
        double yij = yp[size_t(j) * n + i];
        if (!std::isfinite(yij)) continue;
        for (int c = 0; c < Kc; ++c) {
          double vjc = V[size_t(c) * p + j];
          if (vjc <= 1e-12) continue;
          for (int r = 0; r < Kr; ++r) {
            int b = r * Kc + c;
            lr[r] += vjc * ac::cell_loglik(fid, yij, 1.0, 0.0, C_mu[b], C_disp[b], C_pi0[b], 0.0);
          }
        }
      }
      double mx = *std::max_element(lr.begin(), lr.end());
      double se = 0.0;
      for (int r = 0; r < Kr; ++r) se += std::exp(lr[r] - mx);
      double lse = mx + std::log(se);
      elbo += lse;
      for (int r = 0; r < Kr; ++r) U[size_t(r) * n + i] = std::exp(lr[r] - lse);
    }

    // E-step columns V
    #ifdef _OPENMP
    #pragma omp parallel for num_threads(std::max(1, ncores))
    #endif
    for (int j = 0; j < p; ++j) {
      std::vector<double> lc(Kc, 0.0);
      for (int c = 0; c < Kc; ++c) lc[c] = std::log(pi_c[c]);
      const double* yj = yp + size_t(j) * n;
      for (int i = 0; i < n; ++i) {
        double yij = yj[i];
        if (!std::isfinite(yij)) continue;
        for (int r = 0; r < Kr; ++r) {
          double uir = U[size_t(r) * n + i];
          if (uir <= 1e-12) continue;
          for (int c = 0; c < Kc; ++c) {
            int b = r * Kc + c;
            lc[c] += uir * ac::cell_loglik(fid, yij, 1.0, 0.0, C_mu[b], C_disp[b], C_pi0[b], 0.0);
          }
        }
      }
      double mx = *std::max_element(lc.begin(), lc.end());
      double se = 0.0;
      for (int c = 0; c < Kc; ++c) se += std::exp(lc[c] - mx);
      double lse = mx + std::log(se);
      for (int c = 0; c < Kc; ++c) V[size_t(c) * p + j] = std::exp(lc[c] - lse);
    }

    // Add column mixing entropy to ELBO
    for (int j = 0; j < p; ++j) {
      for (int c = 0; c < Kc; ++c) {
        double v = V[size_t(c) * p + j];
        if (v > 1e-14) elbo += v * (std::log(pi_c[c]) - std::log(v));
      }
    }

    if (it > 2 && std::abs(elbo - prev_elbo) <= tol * (1.0 + std::abs(prev_elbo))) {
      prev_elbo = elbo;
      converged = true;
      break;
    }
    prev_elbo = elbo;
  }

  NumericMatrix U_out(n, Kr), V_out(p, Kc), C_out(Kr, Kc);
  IntegerVector r_cl(n), c_cl(p);
  for (int i = 0; i < n; ++i) {
    int br = 0; double bv = -1.0;
    for (int r = 0; r < Kr; ++r) {
      U_out(i, r) = U[size_t(r) * n + i];
      if (U_out(i, r) > bv) { bv = U_out(i, r); br = r; }
    }
    r_cl[i] = br + 1;
  }
  for (int j = 0; j < p; ++j) {
    int bc = 0; double bv = -1.0;
    for (int c = 0; c < Kc; ++c) {
      V_out(j, c) = V[size_t(c) * p + j];
      if (V_out(j, c) > bv) { bv = V_out(j, c); bc = c; }
    }
    c_cl[j] = bc + 1;
  }
  for (int r = 0; r < Kr; ++r)
    for (int c = 0; c < Kc; ++c) C_out(r, c) = C_mu[r * Kc + c];

  return List::create(
    Named("elbo") = prev_elbo,
    Named("U") = U_out, Named("V") = V_out,
    Named("row_cluster") = r_cl, Named("col_cluster") = c_cl,
    Named("block_mean") = C_out,
    Named("pi_row") = NumericVector(pi_r.begin(), pi_r.end()),
    Named("pi_col") = NumericVector(pi_c.begin(), pi_c.end()),
    Named("iterations") = iter_used, Named("converged") = converged
  );
}
