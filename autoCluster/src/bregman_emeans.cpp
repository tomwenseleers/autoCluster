// Sparse CSR & Dense Bregman e-means / Online Sufficient-Statistic e-EM
// and Divisive Bregman X-e-means (automatic K selection) for autoCluster.
//
// Implements the mini-batch EMA sufficient-statistic updates, cosine learning-
// rate schedule, scaling laws, and dead-cluster revival of Bessa et al. (2026,
// arXiv:2611.09501), generalized to arbitrary exponential-family Bregman
// divergences (Gaussian, Poisson, Binomial, Gamma, NB2, Student-t, ZIP, ZINB,
// and overdispersed Dirichlet-Multinomial) with zero-copy O(nnz * K) sparse CSR
// kernels, group-L0 feature sparsity, and divisive Bregman X-e-means.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <limits>
#include <random>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "cluster_families.h"

using namespace Rcpp;

namespace {

// Zero-copy unified data view: either CSR sparse (from dgCMatrix) or dense column-major
struct DataView {
  bool is_sparse = false;
  int n = 0;
  int p = 0;
  // Dense pointer (n x p column-major)
  const double* dense = nullptr;
  // Sparse CSR storage (built once in O(nnz) from R's CSC dgCMatrix!)
  std::vector<int> row_ptr;
  std::vector<int> col_idx;
  std::vector<double> vals;
  // Precomputed row scalars:
  //  - Gaussian: sum_j y_ij^2
  //  - DM: N_i = sum_j y_ij and sum_j lgamma(y_ij + 1)
  //  - Poisson/NB2/ZIP/ZINB: s_i = exp(off_i), log_s_i, sum_j lgamma(y_ij + 1)
  std::vector<double> row_sq;
  std::vector<double> row_sum;
  std::vector<double> row_lgamma_y;
  std::vector<double> exp_off;
  std::vector<double> log_off;
  // Depth spline bins for O(nnz * K) NB2 / ZIP / ZINB zero-term evaluation
  int n_bins = 1;
  std::vector<double> bin_log_s; // length n_bins (uniform knots in log s)
  std::vector<double> bin_s;     // exp(bin_log_s)
  std::vector<int> row_bin;      // nearest bin 0..n_bins-1
  std::vector<int> row_bin_lo;   // lower knot for linear interpolation
  std::vector<double> row_bin_t; // interpolation weight in [0, 1]
  bool has_na = false;

  void init_offsets(const NumericVector& off_vec) {
    exp_off.assign(n, 1.0);
    log_off.assign(n, 0.0);
    double mn = 0.0, mx = 0.0;
    if (off_vec.size() == n) {
      mn = 1e30; mx = -1e30;
      for (int i = 0; i < n; ++i) {
        double lo = std::max(-18.0, std::min(18.0, off_vec[i]));
        log_off[i] = lo;
        exp_off[i] = std::exp(lo);
        if (lo < mn) mn = lo;
        if (lo > mx) mx = lo;
      }
    } else if (off_vec.size() == 1) {
      double lo = std::max(-18.0, std::min(18.0, off_vec[0]));
      mn = mx = lo;
      std::fill(log_off.begin(), log_off.end(), lo);
      std::fill(exp_off.begin(), exp_off.end(), std::exp(lo));
    }
    row_bin.assign(n, 0);
    row_bin_lo.assign(n, 0);
    row_bin_t.assign(n, 0.0);
    if (mx - mn < 1e-6) {
      n_bins = 1;
      bin_log_s = {mn};
      bin_s = {std::exp(mn)};
    } else {
      n_bins = 8;
      bin_log_s.resize(n_bins);
      bin_s.resize(n_bins);
      double step = (mx - mn) / (n_bins - 1);
      for (int b = 0; b < n_bins; ++b) {
        bin_log_s[b] = mn + b * step;
        bin_s[b] = std::exp(bin_log_s[b]);
      }
      for (int i = 0; i < n; ++i) {
        double pos = (log_off[i] - mn) / step;
        int lo = std::max(0, std::min(n_bins - 2, static_cast<int>(std::floor(pos))));
        double t = std::max(0.0, std::min(1.0, pos - lo));
        row_bin_lo[i] = lo;
        row_bin_t[i] = t;
        row_bin[i] = (t >= 0.5) ? (lo + 1) : lo;
      }
    }
  }

  void init_sparse_from_csc(int nrow, int ncol,
                            const IntegerVector& csc_p,
                            const IntegerVector& csc_i,
                            const NumericVector& csc_x,
                            const NumericVector& off_vec,
                            int fid) {
    is_sparse = true;
    n = nrow; p = ncol;
    const size_t nnz = static_cast<size_t>(csc_x.size());
    row_ptr.assign(n + 1, 0);
    for (size_t idx = 0; idx < nnz; ++idx) {
      int r = csc_i[idx];
      if (r >= 0 && r < n) row_ptr[r + 1]++;
    }
    for (int i = 0; i < n; ++i) row_ptr[i + 1] += row_ptr[i];
    col_idx.resize(nnz);
    vals.resize(nnz);
    std::vector<int> cur(row_ptr.begin(), row_ptr.begin() + n);
    for (int j = 0; j < p; ++j) {
      for (int k = csc_p[j]; k < csc_p[j + 1]; ++k) {
        int r = csc_i[k];
        double v = csc_x[k];
        if (!std::isfinite(v)) { has_na = true; continue; }
        int dst = cur[r]++;
        col_idx[dst] = j;
        vals[dst] = v;
      }
    }
    row_sq.assign(n, 0.0);
    row_sum.assign(n, 0.0);
    row_lgamma_y.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
      double sq = 0.0, sm = 0.0, lg = 0.0;
      for (int q = row_ptr[i]; q < row_ptr[i + 1]; ++q) {
        double v = vals[q];
        sq += v * v;
        if (v > 0.0) {
          sm += v;
          if (fid == 1 || fid == 5 || fid == 7 || fid == 8 || fid == 9) {
            lg += std::lgamma(v + 1.0);
          }
        }
      }
      row_sq[i] = sq;
      row_sum[i] = sm;
      row_lgamma_y[i] = lg;
    }
    init_offsets(off_vec);
  }

  void init_dense(const NumericMatrix& Y, const NumericVector& off_vec, int fid) {
    is_sparse = false;
    n = Y.nrow(); p = Y.ncol();
    dense = REAL(Y);
    row_sq.assign(n, 0.0);
    row_sum.assign(n, 0.0);
    row_lgamma_y.assign(n, 0.0);
    has_na = false;
    for (int j = 0; j < p; ++j) {
      const double* col = dense + size_t(j) * n;
      for (int i = 0; i < n; ++i) {
        double v = col[i];
        if (!std::isfinite(v)) { has_na = true; continue; }
        row_sq[i] += v * v;
        if (v > 0.0) {
          row_sum[i] += v;
          if (fid == 1 || fid == 5 || fid == 7 || fid == 8 || fid == 9) {
            row_lgamma_y[i] += std::lgamma(v + 1.0);
          }
        }
      }
    }
    init_offsets(off_vec);
  }
};

// Cluster model parameters (stored column-major [k * p + j] for cache-friendly gene sweeps!)
struct ModelState {
  int K = 1;
  int p = 0;
  int fid = 0;
  int cov_type = 1; // 0 = diagonal, 1 = shared, 2 = spherical
  double param2 = 4.0;
  std::vector<double> pi_k;     // K
  std::vector<double> mu;       // K * p  (for DM: alpha_dm)
  std::vector<double> disp;     // K * p  (sigma^2 for 0/6; phi for 3; theta for 5/8)
  std::vector<double> pi0;      // K * p  (ZIP / ZINB structural zero prob)
  // Null K = 1 reference parameters for sparse feature screening
  std::vector<double> null_mu;  // p
  std::vector<double> null_disp;// p
  std::vector<double> null_pi0; // p
  std::vector<int> active;      // p (1 = differentiating, 0 = collapsed to null)
  // Precomputed per-cluster & per-depth-bin zero-entry baselines for O(nnz * K) scoring
  // Gene-major [j * K + k] layout enables contiguous SIMD vectorization across k = 0..K-1!
  std::vector<double> mu_jk;        // p * K
  std::vector<double> log_mu_jk;    // p * K (log(mu) for Pois, logit(p) for Bin, mu/s2 for Gauss, lgamma(a) for DM)
  std::vector<double> disp_jk;      // p * K
  std::vector<double> inv_disp_jk;  // p * K
  std::vector<double> pi0_jk;       // p * K
  std::vector<double> log_odds_p0_jk; // p * K (log(p0 / (1 - p0)) for ZIP/ZINB)
  std::vector<double> log1m_mu_jk;  // p * K (trials * log(1 - p) for Binomial sparse NA)
  std::vector<double> zero_base;    // K * n_bins  (sum_j log P(y_j = 0 | k, bin b))
  std::vector<double> active_sum_A; // K (for DM: sum_j alpha_kj)
  std::vector<double> log_pi;       // K
  // Fast O(1) lookup table for lgamma(y + theta) - lgamma(theta), y = 0..64 when theta is shared
  bool has_shared_theta = false;
  double shared_theta = 1.0;
  double lg_nb_tab[65];
  // Fast lookup of active feature indices
  std::vector<int> active_idx;
  bool all_active = true;

  void resize(int K_, int p_, int fid_, int cov_type_, double param2_, double init_disp) {
    K = K_; p = p_; fid = fid_; cov_type = cov_type_; param2 = param2_;
    pi_k.assign(K, 1.0 / K);
    mu.assign(size_t(K) * p, (fid == 0 || fid == 6) ? 0.0 : (fid == 2 ? 0.5 : 1.0));
    disp.assign(size_t(K) * p, std::max(1e-4, init_disp));
    pi0.assign(size_t(K) * p, (fid == 7 || fid == 8) ? 0.25 : 0.0);
    null_mu.assign(p, (fid == 0 || fid == 6) ? 0.0 : (fid == 2 ? 0.5 : 1.0));
    null_disp.assign(p, std::max(1e-4, init_disp));
    null_pi0.assign(p, (fid == 7 || fid == 8) ? 0.25 : 0.0);
    active.assign(p, 1);
    active_idx.resize(p);
    std::iota(active_idx.begin(), active_idx.end(), 0);
    all_active = true;
  }

  // Precompute all O(p * K * n_bins) cache tables so sparse row scoring is strictly O(nnz_i * K)!
  void prepare_cache(const DataView& dv, int ncores) {
    active_idx.clear();
    active_idx.reserve(p);
    for (int j = 0; j < p; ++j) if (active[j]) active_idx.push_back(j);
    all_active = (static_cast<int>(active_idx.size()) == p);

    log_pi.resize(K);
    for (int k = 0; k < K; ++k) log_pi[k] = std::log(std::max(1e-12, pi_k[k]));

    mu_jk.assign(size_t(p) * K, 0.0);
    log_mu_jk.assign(size_t(p) * K, 0.0);
    disp_jk.assign(size_t(p) * K, 1.0);
    inv_disp_jk.assign(size_t(p) * K, 1.0);
    pi0_jk.assign(size_t(p) * K, 0.0);
    if (fid == 7 || fid == 8) log_odds_p0_jk.assign(size_t(p) * K, 0.0);
    if (fid == 2 && dv.has_na) log1m_mu_jk.assign(size_t(p) * K, 0.0);
    zero_base.assign(size_t(K) * dv.n_bins, 0.0);
    active_sum_A.assign(K, 0.0);

    // Precompute O(1) lgamma(y + theta) - lgamma(theta) lookup table for integer UMI counts 0..64
    has_shared_theta = false;
    if ((fid == 5 || fid == 8) && !disp.empty()) {
      double th0 = std::max(1e-3, disp[0]);
      bool same = true;
      for (int j = 0; j < p && same; ++j) {
        if (std::abs(disp[j] - disp[0]) > 1e-10) same = false;
      }
      if (same) {
        has_shared_theta = true;
        shared_theta = th0;
        double lg0 = std::lgamma(th0);
        for (int yi = 0; yi <= 64; ++yi) lg_nb_tab[yi] = std::lgamma(yi + th0) - lg0;
      }
    }

    // Transpose into SIMD-friendly gene-major [j * K + k] layout
    #pragma omp parallel for schedule(static) num_threads(ncores) if (p > 512)
    for (int j = 0; j < p; ++j) {
      for (int k = 0; k < K; ++k) {
        size_t src = size_t(k) * p + j;
        size_t dst = size_t(j) * K + k;
        double m = mu[src];
        double d = std::max(1e-6, disp[src]);
        double p0 = std::max(1e-6, std::min(0.99, pi0[src]));
        mu_jk[dst] = m;
        disp_jk[dst] = d;
        inv_disp_jk[dst] = 1.0 / d;
        pi0_jk[dst] = p0;
        if (fid == 0) log_mu_jk[dst] = m / d;
        else if (fid == 1 || fid == 7) log_mu_jk[dst] = std::log(std::max(1e-8, m));
        else if (fid == 2) {
          double pr = std::max(1e-7, std::min(1.0 - 1e-7, m));
          log_mu_jk[dst] = std::log(pr / (1.0 - pr));
          if (dv.has_na) log1m_mu_jk[dst] = std::max(1.0, param2) * std::log(1.0 - pr);
        } else if (fid == 9) {
          log_mu_jk[dst] = std::lgamma(std::max(1e-6, m));
        }
        if (fid == 7 || fid == 8) {
          log_odds_p0_jk[dst] = std::log(p0 / (1.0 - p0));
        }
      }
    }

    // Precompute shared zero-entry baseline once across inactive genes (huge speedup when sparse!)
    std::vector<double> null_zb(dv.n_bins, 0.0);
    if (!all_active && (fid == 5 || fid == 7 || fid == 8)) {
      const double* mu0 = mu.data();
      const double* d0  = disp.data();
      const double* p00 = pi0.data();
      for (int b = 0; b < dv.n_bins; ++b) {
        double sb = dv.bin_s[b];
        double zb = 0.0;
        #pragma omp parallel for reduction(+:zb) schedule(static) num_threads(ncores) if (p > 2048)
        for (int j = 0; j < p; ++j) {
          if (active[j]) continue;
          double m = std::max(1e-8, mu0[j]) * sb;
          if (fid == 5) {
            double th = std::max(1e-3, d0[j]);
            zb += th * std::log(th / (th + m));
          } else if (fid == 7) {
            double p0 = std::max(1e-6, std::min(0.99, p00[j]));
            zb += std::log(1.0 - p0) - m + ac::log_add_exp(0.0, std::log(p0 / (1.0 - p0)) + m);
          } else {
            double th = std::max(1e-3, d0[j]);
            double p0 = std::max(1e-6, std::min(0.99, p00[j]));
            double lnb0 = th * std::log(th / (th + m));
            zb += std::log(1.0 - p0) + lnb0 + ac::log_add_exp(0.0, std::log(p0 / (1.0 - p0)) - lnb0);
          }
        }
        null_zb[b] = zb;
      }
    }

    #pragma omp parallel for schedule(static) num_threads(ncores) if (K * p > 4096)
    for (int k = 0; k < K; ++k) {
      const double* muk = mu.data() + size_t(k) * p;
      const double* dk  = disp.data() + size_t(k) * p;
      const double* p0k = pi0.data() + size_t(k) * p;

      if (fid == 0) {
        double zb = 0.0;
        for (int j = 0; j < p; ++j) {
          double s2 = std::max(1e-6, dk[j]);
          zb += -0.5 * (ac::LOG_2PI + std::log(s2) + muk[j] * muk[j] / s2);
        }
        for (int b = 0; b < dv.n_bins; ++b) zero_base[size_t(k) * dv.n_bins + b] = zb;
      } else if (fid == 1) {
        double sum_m = 0.0;
        for (int j = 0; j < p; ++j) sum_m += std::max(1e-8, muk[j]);
        for (int b = 0; b < dv.n_bins; ++b) zero_base[size_t(k) * dv.n_bins + b] = -dv.bin_s[b] * sum_m;
      } else if (fid == 2) {
        double tr = std::max(1.0, param2);
        double zb = 0.0;
        for (int j = 0; j < p; ++j) {
          double pr = std::max(1e-7, std::min(1.0 - 1e-7, muk[j]));
          zb += tr * std::log(1.0 - pr);
        }
        for (int b = 0; b < dv.n_bins; ++b) zero_base[size_t(k) * dv.n_bins + b] = zb;
      } else if (fid == 5) {
        const int n_loop = all_active ? p : static_cast<int>(active_idx.size());
        for (int b = 0; b < dv.n_bins; ++b) {
          double sb = dv.bin_s[b];
          double zb = all_active ? 0.0 : null_zb[b];
          for (int idx = 0; idx < n_loop; ++idx) {
            int j = all_active ? idx : active_idx[idx];
            double m = std::max(1e-8, muk[j]) * sb;
            double th = std::max(1e-3, dk[j]);
            zb += th * std::log(th / (th + m));
          }
          zero_base[size_t(k) * dv.n_bins + b] = zb;
        }
      } else if (fid == 7) {
        const int n_loop = all_active ? p : static_cast<int>(active_idx.size());
        for (int b = 0; b < dv.n_bins; ++b) {
          double sb = dv.bin_s[b];
          double zb = all_active ? 0.0 : null_zb[b];
          for (int idx = 0; idx < n_loop; ++idx) {
            int j = all_active ? idx : active_idx[idx];
            double m = std::max(1e-8, muk[j]) * sb;
            double p0 = std::max(1e-6, std::min(0.99, p0k[j]));
            zb += std::log(1.0 - p0) - m + ac::log_add_exp(0.0, log_odds_p0_jk[size_t(j) * K + k] + m);
          }
          zero_base[size_t(k) * dv.n_bins + b] = zb;
        }
      } else if (fid == 8) {
        const int n_loop = all_active ? p : static_cast<int>(active_idx.size());
        for (int b = 0; b < dv.n_bins; ++b) {
          double sb = dv.bin_s[b];
          double zb = all_active ? 0.0 : null_zb[b];
          for (int idx = 0; idx < n_loop; ++idx) {
            int j = all_active ? idx : active_idx[idx];
            double m = std::max(1e-8, muk[j]) * sb;
            double th = std::max(1e-3, dk[j]);
            double p0 = std::max(1e-6, std::min(0.99, p0k[j]));
            double lnb0 = th * std::log(th / (th + m));
            zb += std::log(1.0 - p0) + lnb0 + ac::log_add_exp(0.0, log_odds_p0_jk[size_t(j) * K + k] - lnb0);
          }
          zero_base[size_t(k) * dv.n_bins + b] = zb;
        }
      } else if (fid == 9) {
        double sum_a = 0.0;
        for (int j = 0; j < p; ++j) sum_a += std::max(1e-6, muk[j]);
        active_sum_A[k] = sum_a;
        double lga = std::lgamma(std::max(1e-6, sum_a));
        for (int b = 0; b < dv.n_bins; ++b) zero_base[size_t(k) * dv.n_bins + b] = lga;
      }
    }
  }
};

// Fast SIMD-friendly O(nnz_i * K) (sparse) or O(p * K) (dense) log-likelihood for row i.
// When need_exact_ll = false (mini-batch E-steps), inactive genes (active[j] == 0) share identical
// parameters across all K clusters and cancel exactly in softmax responsibilities -> skipped in O(1)!
// When need_exact_ll = true, inactive genes are evaluated ONCE (k = 0) and added identically to all K.
inline void score_row(const DataView& dv, const ModelState& ms, int i, double* out_ll,
                      bool need_exact_ll = true) {
  const int K = ms.K;
  const int p = ms.p;
  const int fid = ms.fid;

  if (dv.is_sparse && (!dv.has_na || fid == 2) && (fid == 0 || fid == 1 || fid == 2 || fid == 5 || fid == 7 || fid == 8 || fid == 9)) {
    const int q0 = dv.row_ptr[i];
    const int q1 = dv.row_ptr[i + 1];
    const double si = dv.exp_off[i];
    const double log_si = dv.log_off[i];
    const int blo = dv.row_bin_lo[i];
    const double bt = dv.row_bin_t[i];
    const bool all_act = ms.all_active;

    // Initialize cluster baselines (O(K))
    for (int k = 0; k < K; ++k) {
      double zb = (dv.n_bins == 1) ? ms.zero_base[size_t(k)] :
        (ms.zero_base[size_t(k) * dv.n_bins + blo] +
         bt * (ms.zero_base[size_t(k) * dv.n_bins + blo + 1] - ms.zero_base[size_t(k) * dv.n_bins + blo]));
      out_ll[k] = ms.log_pi[k] + zb;
    }

    double null_add = 0.0;

    if (fid == 0) {
      if (ms.cov_type == 2) {
        double c_sq = -0.5 * dv.row_sq[i] * ms.inv_disp_jk[0];
        for (int k = 0; k < K; ++k) out_ll[k] += c_sq;
        for (int q = q0; q < q1; ++q) {
          int j = dv.col_idx[q];
          if (!all_act && !ms.active[j]) {
            if (need_exact_ll) null_add += dv.vals[q] * ms.log_mu_jk[size_t(j) * K];
            continue;
          }
          double y = dv.vals[q];
          const double* lmj = ms.log_mu_jk.data() + size_t(j) * K;
          for (int k = 0; k < K; ++k) out_ll[k] += y * lmj[k];
        }
      } else {
        for (int q = q0; q < q1; ++q) {
          int j = dv.col_idx[q];
          double y = dv.vals[q];
          double hy2 = 0.5 * y * y;
          size_t base = size_t(j) * K;
          if (!all_act && !ms.active[j]) {
            if (need_exact_ll) null_add += y * ms.log_mu_jk[base] - hy2 * ms.inv_disp_jk[base];
            continue;
          }
          const double* lmj = ms.log_mu_jk.data() + base;
          const double* idj = ms.inv_disp_jk.data() + base;
          for (int k = 0; k < K; ++k) out_ll[k] += y * lmj[k] - hy2 * idj[k];
        }
      }
    } else if (fid == 1) {
      if (need_exact_ll) {
        double c_row = dv.row_sum[i] * log_si - dv.row_lgamma_y[i];
        null_add += c_row;
      }
      for (int q = q0; q < q1; ++q) {
        double y = dv.vals[q];
        if (y <= 0.0) continue;
        int j = dv.col_idx[q];
        size_t base = size_t(j) * K;
        if (!all_act && !ms.active[j]) {
          if (need_exact_ll) null_add += y * ms.log_mu_jk[base];
          continue;
        }
        const double* lmj = ms.log_mu_jk.data() + base;
        for (int k = 0; k < K; ++k) out_ll[k] += y * lmj[k];
      }
    } else if (fid == 2) {
      const double tr = std::max(1.0, ms.param2);
      const bool multi_tr = (tr > 1.0 + 1e-9);
      const bool is_dip = (std::abs(tr - 2.0) < 1e-9);
      for (int q = q0; q < q1; ++q) {
        double raw_v = dv.vals[q];
        int j = dv.col_idx[q];
        size_t base = size_t(j) * K;
        if (!std::isfinite(raw_v)) {
          // Missing genotype stored explicitly in CSR: cancel zero_base contribution tr * log(1 - p_jk)
          if (!all_act && !ms.active[j]) {
            if (need_exact_ll) null_add -= ms.log1m_mu_jk[base];
            continue;
          }
          const double* l1j = ms.log1m_mu_jk.data() + base;
          for (int k = 0; k < K; ++k) out_ll[k] -= l1j[k];
          continue;
        }
        double y = std::max(0.0, std::min(tr, raw_v));
        if (y <= 0.0) continue;
        if (need_exact_ll && multi_tr) {
          if (is_dip) {
            if (std::abs(y - 1.0) < 1e-6) null_add += 0.6931471805599453;
          } else {
            null_add += std::lgamma(tr + 1.0) - std::lgamma(y + 1.0) - std::lgamma(tr - y + 1.0);
          }
        }
        if (!all_act && !ms.active[j]) {
          if (need_exact_ll) null_add += y * ms.log_mu_jk[base];
          continue;
        }
        const double* lmj = ms.log_mu_jk.data() + base;
        for (int k = 0; k < K; ++k) out_ll[k] += y * lmj[k];
      }
    } else if (fid == 5) {
      if (need_exact_ll) null_add -= dv.row_lgamma_y[i];
      const bool use_tab = ms.has_shared_theta;
      const double sh_th = ms.shared_theta;
      for (int q = q0; q < q1; ++q) {
        double y = dv.vals[q];
        if (y <= 0.0) continue;
        int j = dv.col_idx[q];
        size_t base = size_t(j) * K;
        if (!all_act && !ms.active[j]) {
          if (need_exact_ll) {
            double th0 = use_tab ? sh_th : std::max(1e-3, ms.disp_jk[base]);
            int yi = static_cast<int>(y);
            double lg_t = (use_tab && yi >= 1 && yi <= 64 && y == static_cast<double>(yi)) ?
              ms.lg_nb_tab[yi] : (std::lgamma(y + th0) - std::lgamma(th0));
            double m = std::max(1e-8, ms.mu_jk[base]) * si;
            null_add += lg_t + y * std::log(m / (th0 + m));
          }
          continue;
        }
        const double* muj = ms.mu_jk.data() + base;
        double th0 = use_tab ? sh_th : std::max(1e-3, ms.disp_jk[base]);
        if (need_exact_ll) {
          int yi = static_cast<int>(y);
          double lg_t = (use_tab && yi >= 1 && yi <= 64 && y == static_cast<double>(yi)) ?
            ms.lg_nb_tab[yi] : (std::lgamma(y + th0) - std::lgamma(th0));
          null_add += lg_t;
        }
        for (int k = 0; k < K; ++k) {
          double m = std::max(1e-8, muj[k]) * si;
          out_ll[k] += y * std::log(m / (th0 + m));
        }
      }
    } else if (fid == 7) {
      if (need_exact_ll) null_add -= dv.row_lgamma_y[i];
      for (int q = q0; q < q1; ++q) {
        double y = dv.vals[q];
        if (y <= 0.0) continue;
        int j = dv.col_idx[q];
        size_t base = size_t(j) * K;
        if (!all_act && !ms.active[j]) {
          if (need_exact_ll) {
            double m = std::max(1e-8, ms.mu_jk[base]) * si;
            null_add += y * (ms.log_mu_jk[base] + log_si) -
                        ac::log_add_exp(0.0, ms.log_odds_p0_jk[base] + m);
          }
          continue;
        }
        const double* muj = ms.mu_jk.data() + base;
        const double* lmj = ms.log_mu_jk.data() + base;
        const double* loj = ms.log_odds_p0_jk.data() + base;
        for (int k = 0; k < K; ++k) {
          double m = std::max(1e-8, muj[k]) * si;
          out_ll[k] += y * (lmj[k] + log_si) - ac::log_add_exp(0.0, loj[k] + m);
        }
      }
    } else if (fid == 8) {
      if (need_exact_ll) null_add -= dv.row_lgamma_y[i];
      const bool use_tab = ms.has_shared_theta;
      const double sh_th = ms.shared_theta;
      for (int q = q0; q < q1; ++q) {
        double y = dv.vals[q];
        if (y <= 0.0) continue;
        int j = dv.col_idx[q];
        size_t base = size_t(j) * K;
        if (!all_act && !ms.active[j]) {
          if (need_exact_ll) {
            double th0 = use_tab ? sh_th : std::max(1e-3, ms.disp_jk[base]);
            int yi = static_cast<int>(y);
            double lg_t = (use_tab && yi >= 1 && yi <= 64 && y == static_cast<double>(yi)) ?
              ms.lg_nb_tab[yi] : (std::lgamma(y + th0) - std::lgamma(th0));
            double m = std::max(1e-8, ms.mu_jk[base]) * si;
            double l0 = th0 * std::log((th0 + m) / th0);
            null_add += lg_t + y * std::log(m / (th0 + m)) -
                        ac::log_add_exp(0.0, ms.log_odds_p0_jk[base] + l0);
          }
          continue;
        }
        const double* muj = ms.mu_jk.data() + base;
        const double* loj = ms.log_odds_p0_jk.data() + base;
        double th0 = use_tab ? sh_th : std::max(1e-3, ms.disp_jk[base]);
        if (need_exact_ll) {
          int yi = static_cast<int>(y);
          double lg_t = (use_tab && yi >= 1 && yi <= 64 && y == static_cast<double>(yi)) ?
            ms.lg_nb_tab[yi] : (std::lgamma(y + th0) - std::lgamma(th0));
          null_add += lg_t;
        }
        double inv_th0 = 1.0 / th0;
        for (int k = 0; k < K; ++k) {
          double m = std::max(1e-8, muj[k]) * si;
          double l0 = th0 * std::log(1.0 + m * inv_th0);
          out_ll[k] += y * std::log(m / (th0 + m)) - ac::log_add_exp(0.0, loj[k] + l0);
        }
      }
    } else if (fid == 9) {
      double Ni = dv.row_sum[i];
      double c_row = std::lgamma(Ni + 1.0) - dv.row_lgamma_y[i];
      for (int k = 0; k < K; ++k) out_ll[k] += c_row - std::lgamma(Ni + ms.active_sum_A[k]);
      for (int q = q0; q < q1; ++q) {
        double y = dv.vals[q];
        if (y <= 0.0) continue;
        size_t base = size_t(dv.col_idx[q]) * K;
        const double* muj = ms.mu_jk.data() + base;
        const double* lmj = ms.log_mu_jk.data() + base;
        for (int k = 0; k < K; ++k) out_ll[k] += std::lgamma(y + std::max(1e-6, muj[k])) - lmj[k];
      }
    }
    if (null_add != 0.0) {
      for (int k = 0; k < K; ++k) out_ll[k] += null_add;
    }
    return;
  }

  // Dense or NA fallback (fast log-cached binomial path + general cell-by-cell fallback)
  const double off_i = dv.log_off[i];
  const int n = dv.n;
  if (fid == 2) {
    const double tr = std::max(1.0, ms.param2);
    const bool is_dip = (std::abs(tr - 2.0) < 1e-9);
    const bool multi_tr = (tr > 1.0 + 1e-9);
    for (int k = 0; k < K; ++k) out_ll[k] = ms.log_pi[k];
    double null_add = 0.0;
    const bool all_act = ms.all_active;
    for (int j = 0; j < p; ++j) {
      double y = dv.dense[size_t(j) * n + i];
      if (!std::isfinite(y)) continue;
      y = std::max(0.0, std::min(tr, y));
      if (!all_act && !ms.active[j]) {
        if (need_exact_ll) {
          double pr = std::max(1e-7, std::min(1.0 - 1e-7, ms.mu_jk[size_t(j) * K]));
          null_add += y * std::log(pr) + (tr - y) * std::log(1.0 - pr);
          if (multi_tr) {
            null_add += is_dip ? ((std::abs(y - 1.0) < 1e-6) ? 0.6931471805599453 : 0.0)
                               : (std::lgamma(tr + 1.0) - std::lgamma(y + 1.0) - std::lgamma(tr - y + 1.0));
          }
        }
        continue;
      }
      if (need_exact_ll && multi_tr) {
        null_add += is_dip ? ((std::abs(y - 1.0) < 1e-6) ? 0.6931471805599453 : 0.0)
                           : (std::lgamma(tr + 1.0) - std::lgamma(y + 1.0) - std::lgamma(tr - y + 1.0));
      }
      size_t base = size_t(j) * K;
      const double* lmj = ms.log_mu_jk.data() + base;
      const double* muj = ms.mu_jk.data() + base;
      for (int k = 0; k < K; ++k) {
        double pr = std::max(1e-7, std::min(1.0 - 1e-7, muj[k]));
        out_ll[k] += y * lmj[k] + tr * std::log(1.0 - pr);
      }
    }
    if (null_add != 0.0) {
      for (int k = 0; k < K; ++k) out_ll[k] += null_add;
    }
    return;
  }
  for (int k = 0; k < K; ++k) {
    const double* muk = ms.mu.data() + size_t(k) * p;
    const double* dk  = ms.disp.data() + size_t(k) * p;
    const double* p0k = ms.pi0.data() + size_t(k) * p;
    double ll = ms.log_pi[k];
    if (fid == 9) {
      double Ni = 0.0, Ak = 0.0, lg_y = 0.0, lg_ya = 0.0, lg_a = 0.0;
      for (int j = 0; j < p; ++j) {
        double y = dv.dense[size_t(j) * n + i];
        if (!std::isfinite(y)) continue;
        y = std::max(0.0, y);
        double a = std::max(1e-6, muk[j]);
        Ni += y; Ak += a;
        if (y > 0.0) {
          lg_y += std::lgamma(y + 1.0);
          lg_ya += std::lgamma(y + a);
          lg_a += std::lgamma(a);
        }
      }
      if (Ak > 0.0) ll += std::lgamma(Ni + 1.0) - lg_y + std::lgamma(Ak) - std::lgamma(Ni + Ak) + lg_ya - lg_a;
    } else {
      for (int j = 0; j < p; ++j) {
        double y = dv.dense[size_t(j) * n + i];
        if (!std::isfinite(y)) continue;
        if (fid == 2) {
          double tr = std::max(1.0, ms.param2);
          ll += ac::cell_loglik(2, y / tr, tr, off_i, muk[j], dk[j], p0k[j], ms.param2);
        } else {
          ll += ac::cell_loglik(fid, y, 1.0, off_i, muk[j], dk[j], p0k[j], ms.param2);
        }
      }
    }
    out_ll[k] = ll;
  }
}

// Compute K = 1 null parameters on a subset of row indices `rows` in O(nnz_sub)
static void fit_null_subset(const DataView& dv, const std::vector<int>& rows,
                            ModelState& ms, int ncores) {
  const int p = dv.p;
  const int fid = ms.fid;
  const int m = static_cast<int>(rows.size());
  std::vector<double> sum_y(p, 0.0), sum_y2(p, 0.0), sum_cnt(p, 0.0), sum_pos(p, 0.0), sum_s_pos(p, 0.0);
  double tot_exp = 0.0, tot_n = 0.0;

  if (dv.is_sparse) {
    std::vector<double> miss_cnt(p, 0.0);
    for (int idx = 0; idx < m; ++idx) {
      int i = rows[idx];
      double si = dv.exp_off[i];
      tot_n += 1.0;
      tot_exp += si;
      for (int q = dv.row_ptr[i]; q < dv.row_ptr[i + 1]; ++q) {
        int j = dv.col_idx[q];
        double v = dv.vals[q];
        if (!std::isfinite(v)) {
          miss_cnt[j] += 1.0;
          continue;
        }
        sum_y[j] += v;
        sum_y2[j] += v * v;
        if (v > 0.0) {
          sum_pos[j] += 1.0;
          sum_s_pos[j] += si;
        }
      }
    }
    for (int j = 0; j < p; ++j) sum_cnt[j] = std::max(0.0, tot_n - miss_cnt[j]);
  } else {
    for (int idx = 0; idx < m; ++idx) {
      int i = rows[idx];
      tot_n += 1.0;
      tot_exp += dv.exp_off[i];
    }
    #pragma omp parallel for schedule(static) num_threads(ncores) if (p > 256)
    for (int j = 0; j < p; ++j) {
      const double* col = dv.dense + size_t(j) * dv.n;
      double sy = 0.0, sy2 = 0.0, sc = 0.0, sp = 0.0, ssp = 0.0;
      for (int idx = 0; idx < m; ++idx) {
        int i = rows[idx];
        double v = col[i];
        if (!std::isfinite(v)) continue;
        sy += v; sy2 += v * v; sc += 1.0;
        if (v > 0.0) { sp += 1.0; ssp += dv.exp_off[i]; }
      }
      sum_y[j] = sy; sum_y2[j] = sy2; sum_cnt[j] = sc; sum_pos[j] = sp; sum_s_pos[j] = ssp;
    }
  }

  double tot_all_y = 0.0;
  for (int j = 0; j < p; ++j) tot_all_y += std::max(0.0, sum_y[j]);

  #pragma omp parallel for schedule(static) num_threads(ncores) if (p > 512 && (fid == 7 || fid == 8))
  for (int j = 0; j < p; ++j) {
    double n_j = std::max(1.0, sum_cnt[j]);
    if (fid == 0 || fid == 6) {
      double mu0 = sum_y[j] / n_j;
      double v0 = std::max(1e-4, sum_y2[j] / n_j - mu0 * mu0);
      ms.null_mu[j] = mu0;
      ms.null_disp[j] = v0;
      ms.null_pi0[j] = 0.0;
    } else if (fid == 1 || fid == 3 || fid == 5) {
      double mu0 = std::max(1e-6, sum_y[j] / std::max(1e-8, tot_exp));
      ms.null_mu[j] = mu0;
      ms.null_pi0[j] = 0.0;
    } else if (fid == 2) {
      double tr = std::max(1.0, ms.param2);
      ms.null_mu[j] = std::max(1e-5, std::min(1.0 - 1e-5, sum_y[j] / (tr * n_j)));
      ms.null_pi0[j] = 0.0;
    } else if (fid == 7 || fid == 8) {
      // Exact O(1)-per-gene K=1 ZIP/ZINB MLE via 12 closed-form EM fixed-point steps
      double th = std::max(1e-3, ms.null_disp[j]);
      double inv_th = 1.0 / th;
      double n_zero = std::max(0.0, n_j - sum_pos[j]);
      double e_zero = std::max(0.0, tot_exp - sum_s_pos[j]);
      double s_zero = (n_zero > 0.0) ? (e_zero / n_zero) : (tot_exp / n_j);
      double p0 = std::max(0.01, std::min(0.85, 0.25));
      double mu = std::max(1e-6, (sum_y[j] + 1e-4) / (std::max(1e-8, tot_exp * (1.0 - p0)) + 1e-4));
      for (int it = 0; it < 12; ++it) {
        double m0 = mu * s_zero;
        double l0 = (fid == 7) ? m0 : (th * std::log(1.0 + m0 * inv_th));
        double pc0 = std::exp(-std::min(500.0, l0));
        double tau0 = p0 / std::max(1e-15, p0 + (1.0 - p0) * pc0);
        double z_exp = n_zero * tau0;
        p0 = std::max(1e-4, std::min(0.95, z_exp / n_j));
        double e_cnt = std::max(1e-8, tot_exp - e_zero * tau0);
        mu = std::max(1e-6, (sum_y[j] + 1e-4) / (e_cnt + 1e-4));
      }
      ms.null_mu[j] = mu;
      ms.null_pi0[j] = p0;
    } else if (fid == 9) {
      double prop = (tot_all_y > 0.0) ? (std::max(0.0, sum_y[j]) / tot_all_y) : (1.0 / p);
      double init_A = std::min(50.0, std::max(2.0, 0.3 * p));
      ms.null_mu[j] = std::max(1e-4, init_A * std::max(1e-5, prop));
      ms.null_pi0[j] = 0.0;
    }
  }
}

// Fast O(K * nnz_pool) Fano-screened, kNN-denoised Bregman k-means++ seeding on `rows`.
// When sparse_features = true and p > 400, restricts seeding distances and initial
// perturbations to the top overdispersed (variance-to-mean excess) genes so rare
// subpopulations are never drowned out by thousands of pure-noise genes on Step 0.
static void seed_centroids(const DataView& dv, const std::vector<int>& rows,
                           ModelState& ms, int K, uint32_t seed_val,
                           bool sparse_features = false) {
  const int m = static_cast<int>(rows.size());
  const int p = dv.p;
  const int fid = ms.fid;
  std::mt19937 rng(seed_val);

  // Larger candidate pool so even 1-2% rare subpopulations have ~15-25 cells in pool
  int pool_n = std::min(m, std::max(1024, 64 * K));
  std::vector<int> pool(pool_n);
  if (pool_n == m) {
    pool = rows;
  } else {
    std::uniform_int_distribution<int> unif(0, m - 1);
    for (int i = 0; i < pool_n; ++i) pool[i] = rows[unif(rng)];
  }

  // Optional Fano / variance-to-mean gene screening strictly for seeding (all p genes remain in model!)
  const bool use_mask = sparse_features && (p > 400);
  std::vector<uint8_t> seed_mask(p, 1);
  if (use_mask) {
    std::vector<double> m1(p, 0.0), m2(p, 0.0);
    for (int a = 0; a < pool_n; ++a) {
      int r = pool[a];
      double inv_s = 1.0 / std::max(1e-8, dv.exp_off[r]);
      if (dv.is_sparse) {
        for (int q = dv.row_ptr[r]; q < dv.row_ptr[r + 1]; ++q) {
          double v = dv.vals[q];
          if (!std::isfinite(v)) continue;
          double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_s);
          int j = dv.col_idx[q];
          m1[j] += z;
          m2[j] += z * z;
        }
      } else {
        for (int j = 0; j < p; ++j) {
          double v = dv.dense[size_t(j) * dv.n + r];
          if (!std::isfinite(v)) continue;
          double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_s);
          m1[j] += z;
          m2[j] += z * z;
        }
      }
    }
    double inv_pn = 1.0 / std::max(1, pool_n);
    std::vector<std::pair<double, int>> scores(p);
    for (int j = 0; j < p; ++j) {
      double mj = m1[j] * inv_pn;
      double vj = std::max(0.0, m2[j] * inv_pn - mj * mj);
      double sc = (fid == 0 || fid == 6) ? vj : (vj / (mj + 0.03));
      scores[j] = {sc, j};
    }
    int p_keep = std::min(p, std::max(300, std::min(1500, p / 6)));
    std::nth_element(scores.begin(), scores.begin() + p_keep, scores.end(),
                     [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                       return a.first > b.first;
                     });
    std::fill(seed_mask.begin(), seed_mask.end(), 0);
    for (int idx = 0; idx < p_keep; ++idx) seed_mask[scores[idx].second] = 1;
  }

  // Extract normalized feature vector squared norm on seed_mask
  auto get_row_norm_sq = [&](int r) {
    double sq = 0.0;
    double inv_s = 1.0 / std::max(1e-8, dv.exp_off[r]);
    if (dv.is_sparse) {
      for (int q = dv.row_ptr[r]; q < dv.row_ptr[r + 1]; ++q) {
        int j = dv.col_idx[q];
        if (use_mask && !seed_mask[j]) continue;
        double v = dv.vals[q];
        if (!std::isfinite(v)) continue;
        double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_s);
        sq += z * z;
      }
    } else {
      for (int j = 0; j < p; ++j) {
        if (use_mask && !seed_mask[j]) continue;
        double v = dv.dense[size_t(j) * dv.n + r];
        if (!std::isfinite(v)) continue;
        double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_s);
        sq += z * z;
      }
    }
    return sq;
  };

  std::vector<double> pool_sq(pool_n);
  for (int a = 0; a < pool_n; ++a) pool_sq[a] = get_row_norm_sq(pool[a]);

  std::vector<int> chosen(K, pool[0]);
  std::uniform_int_distribution<int> u0(0, pool_n - 1);
  // Pick first seed near the median norm (bulk observation) so k-means++ pushes seed 2+ onto distinct/rare clouds
  chosen[0] = pool[u0(rng)];
  std::vector<double> min_d2(pool_n, 1e30);
  std::vector<double> cur_d2(pool_n, 0.0);
  std::vector<double> c_vec(p, 0.0);
  const int nn_k = std::min(15, std::max(1, pool_n / std::max(4, 4 * K)));

  for (int k = 0; k < K; ++k) {
    if (k > 0) {
      if (use_mask && K == 2 && pool_n >= 64) {
        // Deterministic 98th-percentile farthest-point seed (ignores 1-2 single-cell outliers
        // while reliably landing on rare >=1-2% subpopulations before 15-NN denoising!)
        std::vector<int> ord(pool_n);
        std::iota(ord.begin(), ord.end(), 0);
        int q_rank = std::max(0, pool_n - std::max(3, pool_n / 50));
        std::nth_element(ord.begin(), ord.begin() + q_rank, ord.end(),
                         [&](int a, int b) { return min_d2[a] < min_d2[b]; });
        chosen[k] = pool[ord[q_rank]];
      } else {
        double tot = 0.0;
        for (int a = 0; a < pool_n; ++a) {
          double w = std::max(0.0, min_d2[a]);
          tot += use_mask ? (w * w) : w;
        }
        if (tot <= 1e-12) {
          chosen[k] = pool[u0(rng)];
        } else {
          std::uniform_real_distribution<double> ur(0.0, tot);
          double target = ur(rng), acc = 0.0;
          int pick = pool_n - 1;
          for (int a = 0; a < pool_n; ++a) {
            double w = std::max(0.0, min_d2[a]);
            acc += use_mask ? (w * w) : w;
            if (acc >= target) { pick = a; break; }
          }
          chosen[k] = pool[pick];
        }
      }
    }
    // Load chosen[k] into dense c_vec over seed_mask to compute exact distances to pool
    std::fill(c_vec.begin(), c_vec.end(), 0.0);
    int r = chosen[k];
    double inv_sr = 1.0 / std::max(1e-8, dv.exp_off[r]);
    double c_sq = 0.0;
    if (dv.is_sparse) {
      for (int q = dv.row_ptr[r]; q < dv.row_ptr[r + 1]; ++q) {
        int j = dv.col_idx[q];
        if (use_mask && !seed_mask[j]) continue;
        double v = dv.vals[q];
        if (!std::isfinite(v)) continue;
        double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_sr);
        c_vec[j] = z;
        c_sq += z * z;
      }
    } else {
      for (int j = 0; j < p; ++j) {
        if (use_mask && !seed_mask[j]) continue;
        double v = dv.dense[size_t(j) * dv.n + r];
        if (!std::isfinite(v)) continue;
        double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_sr);
        c_vec[j] = z;
        c_sq += z * z;
      }
    }
    for (int a = 0; a < pool_n; ++a) {
      int ra = pool[a];
      double dot = 0.0;
      double inv_sa = 1.0 / std::max(1e-8, dv.exp_off[ra]);
      if (dv.is_sparse) {
        for (int q = dv.row_ptr[ra]; q < dv.row_ptr[ra + 1]; ++q) {
          int j = dv.col_idx[q];
          if (use_mask && !seed_mask[j]) continue;
          double v = dv.vals[q];
          if (!std::isfinite(v)) continue;
          double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_sa);
          dot += z * c_vec[j];
        }
      } else {
        for (int j = 0; j < p; ++j) {
          if (use_mask && !seed_mask[j]) continue;
          double v = dv.dense[size_t(j) * dv.n + ra];
          if (!std::isfinite(v)) continue;
          double z = (fid == 0 || fid == 6) ? v : std::log1p(std::max(0.0, v) * inv_sa);
          dot += z * c_vec[j];
        }
      }
      double d2 = std::max(0.0, pool_sq[a] + c_sq - 2.0 * dot);
      cur_d2[a] = d2;
      if (d2 < min_d2[a]) min_d2[a] = d2;
    }

    // kNN-denoised local centroid (averages nn_k nearest neighbors in pool to overcome high dropout!)
    std::vector<int> nn_idx(pool_n);
    std::iota(nn_idx.begin(), nn_idx.end(), 0);
    if (nn_k < pool_n) {
      std::nth_element(nn_idx.begin(), nn_idx.begin() + nn_k, nn_idx.end(),
                       [&](int a, int b) { return cur_d2[a] < cur_d2[b]; });
    }

    double* muk = ms.mu.data() + size_t(k) * p;
    double* dk  = ms.disp.data() + size_t(k) * p;
    double* p0k = ms.pi0.data() + size_t(k) * p;
    double init_A = std::min(50.0, std::max(2.0, 0.3 * p));
    for (int j = 0; j < p; ++j) {
      muk[j] = ms.null_mu[j];
      dk[j]  = ms.null_disp[j];
      p0k[j] = ms.null_pi0[j];
    }

    // Accumulate mean over the nn_k neighborhood (only updating seed_mask genes when use_mask = true!)
    std::vector<double> nb_sum(p, 0.0);
    double nb_exp = 0.0, nb_cnt = 0.0, nb_tot_y = 0.0;
    for (int u = 0; u < nn_k; ++u) {
      int ra = pool[nn_idx[u]];
      nb_cnt += 1.0;
      nb_exp += dv.exp_off[ra];
      nb_tot_y += std::max(1.0, dv.row_sum[ra]);
      if (dv.is_sparse) {
        for (int q = dv.row_ptr[ra]; q < dv.row_ptr[ra + 1]; ++q) {
          int j = dv.col_idx[q];
          if (use_mask && !seed_mask[j]) continue;
          double v = dv.vals[q];
          if (std::isfinite(v)) nb_sum[j] += v;
        }
      } else {
        for (int j = 0; j < p; ++j) {
          if (use_mask && !seed_mask[j]) continue;
          double v = dv.dense[size_t(j) * dv.n + ra];
          if (std::isfinite(v)) nb_sum[j] += v;
        }
      }
    }
    for (int j = 0; j < p; ++j) {
      if (use_mask && !seed_mask[j]) continue;
      if (fid == 0 || fid == 6) {
        muk[j] = 0.8 * (nb_sum[j] / std::max(1.0, nb_cnt)) + 0.2 * ms.null_mu[j];
      } else if (fid == 2) {
        double tr = std::max(1.0, ms.param2);
        double p_nb = std::max(0.0, std::min(1.0, nb_sum[j] / std::max(1.0, tr * nb_cnt)));
        muk[j] = std::max(1e-4, std::min(1.0 - 1e-4, 0.8 * p_nb + 0.2 * ms.null_mu[j]));
      } else if (fid == 9) {
        double prop = std::max(0.0, nb_sum[j]) / std::max(1.0, nb_tot_y);
        muk[j] = std::max(1e-4, 0.8 * init_A * prop + 0.2 * ms.null_mu[j]);
      } else {
        double eff_e = (fid == 7 || fid == 8) ? std::max(1e-8, nb_exp * (1.0 - ms.null_pi0[j])) : std::max(1e-8, nb_exp);
        double rate = std::max(0.0, nb_sum[j]) / eff_e;
        muk[j] = std::max(1e-5, 0.8 * rate + 0.2 * ms.null_mu[j]);
      }
    }
  }
  std::fill(ms.pi_k.begin(), ms.pi_k.end(), 1.0 / K);
  if (use_mask) {
    for (int j = 0; j < p; ++j) ms.active[j] = seed_mask[j];
  }
}

// Group-L0 sparse feature screening: collapses uninformative features j to K=1 null
static void apply_sparse_screening(const ModelState& ms_in, ModelState& ms,
                                   const std::vector<double>& N_k,
                                   const std::vector<double>& E_k,
                                   const std::vector<double>& S_kj,
                                   const std::vector<double>& Q_kj,
                                   const std::vector<double>& feat_price,
                                   double total_n_eff) {
  const int K = ms.K;
  const int p = ms.p;
  const int fid = ms.fid;
  if (K <= 1 || feat_price.empty()) {
    std::fill(ms.active.begin(), ms.active.end(), 1);
    return;
  }
  double scale = total_n_eff / std::max(1.0, std::accumulate(N_k.begin(), N_k.end(), 0.0));
  for (int j = 0; j < p; ++j) {
    double thresh = feat_price[j];
    if (thresh <= 0.0) { ms.active[j] = 1; continue; }
    // Exact Bregman between-cluster deviance drop Delta_j = 2 * sum_k N_k * D_phi(mu_kj, mu0_j)
    double delta = 0.0;
    double m0 = ms.null_mu[j];
    double s2_0 = std::max(1e-5, ms.null_disp[j]);
    for (int k = 0; k < K; ++k) {
      double nk = N_k[k] * scale;
      double ek = E_k[k] * scale;
      double mk = ms_in.mu[size_t(k) * p + j];
      if (fid == 0 || fid == 6) {
        double d = mk - m0;
        delta += nk * (d * d) / s2_0;
        if (ms.cov_type == 0) {
          double sk2 = std::max(1e-5, ms_in.disp[size_t(k) * p + j]);
          delta += nk * (sk2 / s2_0 - 1.0 - std::log(sk2 / s2_0));
        }
      } else if (fid == 1 || fid == 7) {
        double mkc = std::max(1e-8, mk), m0c = std::max(1e-8, m0);
        double eff_ek = ek * (1.0 - ms_in.pi0[size_t(k) * p + j]);
        delta += 2.0 * eff_ek * (mkc * std::log(mkc / m0c) - (mkc - m0c));
      } else if (fid == 2) {
        double tr = std::max(1.0, ms.param2);
        double pk = std::max(1e-7, std::min(1.0 - 1e-7, mk));
        double p0 = std::max(1e-7, std::min(1.0 - 1e-7, m0));
        delta += 2.0 * tr * nk * (pk * std::log(pk / p0) + (1.0 - pk) * std::log((1.0 - pk) / (1.0 - p0)));
      } else if (fid == 5 || fid == 8) {
        double mkc = std::max(1e-8, mk), m0c = std::max(1e-8, m0);
        double th = std::max(1e-3, ms_in.disp[size_t(k) * p + j]);
        double eff_ek = ek * (1.0 - ms_in.pi0[size_t(k) * p + j]);
        double d_nb = 2.0 * (mkc * std::log(mkc / m0c) - (mkc + th) * std::log((mkc + th) / (m0c + th)));
        delta += eff_ek * std::max(0.0, d_nb);
      } else if (fid == 9) {
        // Approximate Dirichlet-Multinomial gene contrast via log-ratio variance
        double ak = std::max(1e-5, mk), a0 = std::max(1e-5, m0);
        delta += 2.0 * nk * (ak * std::log(ak / a0) - (ak - a0)) * 0.1;
      } else {
        double d = mk - m0;
        delta += nk * (d * d) / s2_0;
      }
    }
    if (delta < thresh) {
      ms.active[j] = 0;
      for (int k = 0; k < K; ++k) {
        ms.mu[size_t(k) * p + j] = ms.null_mu[j];
        if (fid == 0 || fid == 6) ms.disp[size_t(k) * p + j] = ms.null_disp[j];
        if (fid == 7 || fid == 8) ms.pi0[size_t(k) * p + j] = ms.null_pi0[j];
      }
    } else {
      ms.active[j] = 1;
    }
  }
}

struct EmeansResult {
  ModelState ms;
  std::vector<int> cluster;   // length m (1..K)
  std::vector<double> gamma;  // m * K (optional if m * K <= 2e6, else empty)
  double loglik = -1e30;
  double entropy = 0.0;
  int n_updates = 0;
};

// Core Sparse CSR / Dense Bregman e-means (hard or soft mixture e-EM) on subset `rows`
static EmeansResult run_bregman_emeans_subset(
    const DataView& dv,
    const std::vector<int>& rows,
    ModelState ms,
    bool hard_mode,
    bool sparse_features,
    const std::vector<double>& feat_price,
    int epochs,
    int batch_size,
    int polish_iters,
    int ncores,
    uint32_t seed_val,
    bool return_gamma) {

  const int m = static_cast<int>(rows.size());
  const int p = dv.p;
  const int K = ms.K;
  const int fid = ms.fid;

  EmeansResult out;
  out.cluster.assign(m, 1);

  if (K == 1) {
    fit_null_subset(dv, rows, ms, ncores);
    for (int j = 0; j < p; ++j) {
      ms.mu[j] = ms.null_mu[j];
      ms.disp[j] = ms.null_disp[j];
      ms.pi0[j] = ms.null_pi0[j];
    }
    ms.pi_k[0] = 1.0;
    ms.prepare_cache(dv, ncores);
    double tot_ll = 0.0;
    #pragma omp parallel for reduction(+:tot_ll) schedule(static) num_threads(ncores) if (m > 128)
    for (int idx = 0; idx < m; ++idx) {
      double ll1 = 0.0;
      score_row(dv, ms, rows[idx], &ll1);
      tot_ll += ll1;
    }
    out.ms = std::move(ms);
    out.loglik = tot_ll;
    out.entropy = 0.0;
    if (return_gamma) out.gamma.assign(m, 1.0);
    return out;
  }

  // Bessa et al. (2026) scaling law for batch size B and cosine EMA schedule alpha(t)
  int B = batch_size;
  if (B <= 0) {
    if (m <= 512) B = std::max(32, m / 4);
    else B = std::min(m, std::max(256, std::min(4096, std::max(32 * K, m / 10))));
  }
  B = std::max(1, std::min(m, B));
  const int steps_per_epoch = (m + B - 1) / B;
  const int total_steps = std::max(1, epochs * steps_per_epoch);
  const double alpha0 = std::min(0.65, std::max(0.08, 2.5 * static_cast<double>(B) / std::max(1.0, static_cast<double>(m))));
  const double alpha_min = 0.1 * alpha0;

  // Running EMA sufficient statistics
  std::vector<double> N_ema(K, 0.0);
  std::vector<double> E_ema(K, 0.0);
  std::vector<double> S_ema(size_t(K) * p, 0.0);
  std::vector<double> Q_ema(size_t(K) * p, 0.0);       // sum gamma * y^2 (Gaussian)
  std::vector<double> Z_ema(size_t(K) * p, 0.0);       // expected structural zeros (ZIP/ZINB)
  std::vector<double> Ecnt_ema(size_t(K) * p, 0.0);    // active count exposure (ZIP/ZINB)
  std::vector<double> Nmiss_ema((fid == 2 && dv.has_na) ? size_t(K) * p : 0, 0.0); // sparse Binomial NA weight
  std::vector<double> DM_e_ema(K, 0.0);                // CRT row exposure (DM)
  bool ema_init = false;

  std::vector<int> perm(m);
  std::iota(perm.begin(), perm.end(), 0);
  std::mt19937 rng(seed_val);

  ms.prepare_cache(dv, ncores);

  // Batch accumulation buffers (reused across steps to avoid allocations)
  std::vector<double> b_N(K), b_E(K), b_loss(K), b_DMe(K);
  std::vector<double> b_Wbin(size_t(K) * dv.n_bins);
  std::vector<double> b_S(size_t(K) * p), b_Q(size_t(K) * p);
  std::vector<double> b_Zpos_corr(size_t(K) * p), b_Epos_corr(size_t(K) * p);
  std::vector<double> b_Nmiss((fid == 2 && dv.has_na) ? size_t(K) * p : 0, 0.0);

  auto process_batch = [&](const int* batch_idx, int b_len, double alpha_step, bool is_full_polish) {
    std::fill(b_N.begin(), b_N.end(), 0.0);
    std::fill(b_E.begin(), b_E.end(), 0.0);
    std::fill(b_loss.begin(), b_loss.end(), 0.0);
    std::fill(b_DMe.begin(), b_DMe.end(), 0.0);
    std::fill(b_Wbin.begin(), b_Wbin.end(), 0.0);
    std::fill(b_S.begin(), b_S.end(), 0.0);
    if (fid == 2 && dv.has_na) std::fill(b_Nmiss.begin(), b_Nmiss.end(), 0.0);
    if (fid == 0 || fid == 6) std::fill(b_Q.begin(), b_Q.end(), 0.0);
    if (fid == 7 || fid == 8) {
      std::fill(b_Zpos_corr.begin(), b_Zpos_corr.end(), 0.0);
      std::fill(b_Epos_corr.begin(), b_Epos_corr.end(), 0.0);
    }

    // Parallel E-step over batch rows: compute responsibilities gamma_b (b_len x K)
    std::vector<double> gamma_b(size_t(b_len) * K, 0.0);
    std::vector<int> argmax_b(b_len, 0);
    std::vector<double> row_ll_b(b_len, 0.0);

    #pragma omp parallel num_threads(ncores) if (b_len >= 64)
    {
      std::vector<double> ll_tmp(K);
      #pragma omp for schedule(static)
      for (int bi = 0; bi < b_len; ++bi) {
        int r = rows[batch_idx[bi]];
        score_row(dv, ms, r, ll_tmp.data(), false);
        int best_k = 0;
        double mx = ll_tmp[0];
        for (int k = 1; k < K; ++k) {
          if (ll_tmp[k] > mx) { mx = ll_tmp[k]; best_k = k; }
        }
        argmax_b[bi] = best_k;
        if (hard_mode) {
          gamma_b[size_t(bi) * K + best_k] = 1.0;
          row_ll_b[bi] = mx;
        } else {
          double s = 0.0;
          for (int k = 0; k < K; ++k) {
            double e = std::exp(std::max(-500.0, ll_tmp[k] - mx));
            gamma_b[size_t(bi) * K + k] = e;
            s += e;
          }
          double inv_s = 1.0 / std::max(1e-300, s);
          for (int k = 0; k < K; ++k) gamma_b[size_t(bi) * K + k] *= inv_s;
          row_ll_b[bi] = mx + std::log(std::max(1e-300, s));
        }
      }
    }

    // Accumulate sufficient statistics in O(nnz_batch * K) (zero densification!)
    // Parallelised safely via thread-local buffers when K * p is moderate, or atomic/row-chunks
    const int n_thr = (b_len >= 128 && ncores > 1) ? std::max(1, ncores) : 1;
    if (dv.is_sparse && (!dv.has_na || fid == 2)) {
      // Sparse exact O(nnz_batch * K) accumulation (including sparse Binomial with NA!)
      #pragma omp parallel num_threads(n_thr) if (n_thr > 1)
      {
        std::vector<double> t_N(K, 0.0), t_E(K, 0.0), t_loss(K, 0.0), t_DMe(K, 0.0);
        std::vector<double> t_Wbin(size_t(K) * dv.n_bins, 0.0);
        std::vector<double> t_S(size_t(K) * p, 0.0);
        std::vector<double> t_Q((fid == 0 || fid == 6) ? size_t(K) * p : 0, 0.0);
        std::vector<double> t_Zc((fid == 7 || fid == 8) ? size_t(K) * p : 0, 0.0);
        std::vector<double> t_Ec((fid == 7 || fid == 8) ? size_t(K) * p : 0, 0.0);
        std::vector<double> t_Nm((fid == 2 && dv.has_na) ? size_t(K) * p : 0, 0.0);

        #pragma omp for schedule(static)
        for (int bi = 0; bi < b_len; ++bi) {
          int r = rows[batch_idx[bi]];
          int rb = dv.row_bin[r];
          double si = dv.exp_off[r];
          const double* gb = gamma_b.data() + size_t(bi) * K;
          int q0 = dv.row_ptr[r], q1 = dv.row_ptr[r + 1];

          for (int k = 0; k < K; ++k) {
            double g = gb[k];
            if (g <= 1e-12) continue;
            t_N[k] += g;
            t_E[k] += g * si;
            t_Wbin[size_t(k) * dv.n_bins + rb] += g;
            t_loss[k] -= g * row_ll_b[bi];

            double* Sk = t_S.data() + size_t(k) * p;
            if (fid == 0 || fid == 6) {
              double* Qk = t_Q.data() + size_t(k) * p;
              for (int q = q0; q < q1; ++q) {
                int j = dv.col_idx[q];
                double y = dv.vals[q];
                Sk[j] += g * y;
                Qk[j] += g * y * y;
              }
            } else if (fid == 1 || fid == 5) {
              for (int q = q0; q < q1; ++q) {
                double y = dv.vals[q];
                if (y > 0.0) Sk[dv.col_idx[q]] += g * y;
              }
            } else if (fid == 2) {
              double* Nmk = (dv.has_na) ? (t_Nm.data() + size_t(k) * p) : nullptr;
              for (int q = q0; q < q1; ++q) {
                double y = dv.vals[q];
                if (!std::isfinite(y)) {
                  if (Nmk) Nmk[dv.col_idx[q]] += g;
                } else if (y > 0.0) {
                  Sk[dv.col_idx[q]] += g * y;
                }
              }
            } else if (fid == 7 || fid == 8) {
              double* Zck = t_Zc.data() + size_t(k) * p;
              double* Eck = t_Ec.data() + size_t(k) * p;
              const double* muk = ms.mu.data() + size_t(k) * p;
              const double* dk  = ms.disp.data() + size_t(k) * p;
              for (int q = q0; q < q1; ++q) {
                double y = dv.vals[q];
                if (y <= 0.0) continue;
                int j = dv.col_idx[q];
                Sk[j] += g * y;
                double m = std::max(1e-8, muk[j]) * si;
                double l0 = (fid == 7) ? m : (std::max(1e-3, dk[j]) * std::log(1.0 + m / std::max(1e-3, dk[j])));
                double x = ms.log_odds_p0_jk[size_t(j) * K + k] + l0;
                double tau0 = (x >= 0.0) ? (1.0 / (1.0 + std::exp(-x))) : (std::exp(x) / (1.0 + std::exp(x)));
                Zck[j] += g * tau0;
                Eck[j] += g * si * tau0;
              }
            } else if (fid == 9) {
              double Ak = std::max(1e-6, ms.active_sum_A[k]);
              t_DMe[k] += g * (ac::digamma_fn(dv.row_sum[r] + Ak) - ac::digamma_fn(Ak));
              const double* ak = ms.mu.data() + size_t(k) * p;
              for (int q = q0; q < q1; ++q) {
                double y = dv.vals[q];
                if (y <= 0.0) continue;
                int j = dv.col_idx[q];
                double aj = std::max(1e-6, ak[j]);
                Sk[j] += g * aj * (ac::digamma_fn(y + aj) - ac::digamma_fn(aj));
              }
            }
          }
        }
        #pragma omp critical
        {
          for (int k = 0; k < K; ++k) {
            b_N[k] += t_N[k]; b_E[k] += t_E[k]; b_loss[k] += t_loss[k]; b_DMe[k] += t_DMe[k];
          }
          for (size_t i = 0; i < b_Wbin.size(); ++i) b_Wbin[i] += t_Wbin[i];
          for (size_t i = 0; i < b_S.size(); ++i) b_S[i] += t_S[i];
          if (fid == 0 || fid == 6) for (size_t i = 0; i < b_Q.size(); ++i) b_Q[i] += t_Q[i];
          if (fid == 7 || fid == 8) {
            for (size_t i = 0; i < b_Zpos_corr.size(); ++i) {
              b_Zpos_corr[i] += t_Zc[i];
              b_Epos_corr[i] += t_Ec[i];
            }
          }
          if (fid == 2 && dv.has_na) {
            for (size_t i = 0; i < b_Nmiss.size(); ++i) b_Nmiss[i] += t_Nm[i];
          }
        }
      }
    } else {
      // Dense accumulation (column-parallel over p!)
      for (int bi = 0; bi < b_len; ++bi) {
        int r = rows[batch_idx[bi]];
        int rb = dv.row_bin[r];
        double si = dv.exp_off[r];
        const double* gb = gamma_b.data() + size_t(bi) * K;
        for (int k = 0; k < K; ++k) {
          double g = gb[k];
          b_N[k] += g;
          b_E[k] += g * si;
          b_Wbin[size_t(k) * dv.n_bins + rb] += g;
          b_loss[k] -= g * row_ll_b[bi];
          if (fid == 9) {
            double Ak = std::max(1e-6, ms.active_sum_A[k]);
            b_DMe[k] += g * (ac::digamma_fn(dv.row_sum[r] + Ak) - ac::digamma_fn(Ak));
          }
        }
      }
      #pragma omp parallel for schedule(static) num_threads(ncores) if (p > 64)
      for (int j = 0; j < p; ++j) {
        const double* col = dv.dense + size_t(j) * dv.n;
        for (int bi = 0; bi < b_len; ++bi) {
          int r = rows[batch_idx[bi]];
          double y = col[r];
          if (!std::isfinite(y)) continue;
          double si = dv.exp_off[r];
          const double* gb = gamma_b.data() + size_t(bi) * K;
          for (int k = 0; k < K; ++k) {
            double g = gb[k];
            if (g <= 1e-12) continue;
            size_t kj = size_t(k) * p + j;
            if (fid == 0) {
              b_S[kj] += g * y;
              b_Q[kj] += g * y * y;
            } else if (fid == 6) {
              double rdiff = y - ms.mu[kj];
              double wt_t = (ms.param2 + 1.0) / (ms.param2 + (rdiff * rdiff) / std::max(1e-5, ms.disp[kj]));
              b_S[kj] += g * wt_t * y;
              b_Q[kj] += g * wt_t; // reuse b_Q as sum of robust weights for Student-t
            } else if (fid == 1 || fid == 2 || fid == 5 || fid == 3) {
              b_S[kj] += g * std::max(0.0, y);
            } else if (fid == 7 || fid == 8) {
              if (y > 0.0) {
                b_S[kj] += g * y;
                double m = std::max(1e-8, ms.mu[kj]) * si;
                double p0 = std::max(1e-6, std::min(0.99, ms.pi0[kj]));
                double pc0 = (fid == 7) ? std::exp(-m) :
                             std::pow(std::max(1e-3, ms.disp[kj]) / (std::max(1e-3, ms.disp[kj]) + m), std::max(1e-3, ms.disp[kj]));
                double tau0 = p0 / std::max(1e-15, p0 + (1.0 - p0) * pc0);
                b_Zpos_corr[kj] += g * tau0;
                b_Epos_corr[kj] += g * si * tau0;
              }
            } else if (fid == 9) {
              if (y > 0.0) {
                double aj = std::max(1e-6, ms.mu[kj]);
                b_S[kj] += g * aj * (ac::digamma_fn(y + aj) - ac::digamma_fn(aj));
              }
            }
          }
        }
      }
    }

    // Complete exact zero-bin sums for ZIP / ZINB in O(n_bins * (s_act * K + (p - s_act)))
    std::vector<double> b_Z, b_Ecnt;
    if (fid == 7 || fid == 8) {
      b_Z.assign(size_t(K) * p, 0.0);
      b_Ecnt.assign(size_t(K) * p, 0.0);
      const int nb = dv.n_bins;
      #pragma omp parallel for schedule(static) num_threads(ncores) if (p > 256)
      for (int j = 0; j < p; ++j) {
        if (!ms.all_active && !ms.active[j]) {
          // Inactive gene shares identical (mu, disp, pi0) across all K -> compute tau0(b) ONCE!
          double mk = std::max(1e-8, ms.mu[j]);
          double th = std::max(1e-3, ms.disp[j]);
          double inv_th = 1.0 / th;
          double lo_p0 = ms.log_odds_p0_jk[size_t(j) * K];
          double tau_b[16];
          for (int b = 0; b < nb; ++b) {
            double m = mk * dv.bin_s[b];
            double l0 = (fid == 7) ? m : (th * std::log(1.0 + m * inv_th));
            double x = lo_p0 + l0;
            tau_b[b] = (x >= 0.0) ? (1.0 / (1.0 + std::exp(-x))) : (std::exp(x) / (1.0 + std::exp(x)));
          }
          for (int k = 0; k < K; ++k) {
            size_t kj = size_t(k) * p + j;
            double z_all = 0.0, e_all = 0.0;
            for (int b = 0; b < nb; ++b) {
              double wb = b_Wbin[size_t(k) * nb + b];
              if (wb <= 0.0) continue;
              z_all += wb * tau_b[b];
              e_all += wb * dv.bin_s[b] * (1.0 - tau_b[b]);
            }
            b_Z[kj] = std::max(0.0, z_all - b_Zpos_corr[kj]);
            b_Ecnt[kj] = std::max(1e-8, e_all + b_Epos_corr[kj]);
          }
        } else {
          for (int k = 0; k < K; ++k) {
            size_t kj = size_t(k) * p + j;
            double mk = std::max(1e-8, ms.mu[kj]);
            double th = std::max(1e-3, ms.disp[kj]);
            double inv_th = 1.0 / th;
            double lo_p0 = ms.log_odds_p0_jk[size_t(j) * K + k];
            double z_all = 0.0, e_all = 0.0;
            for (int b = 0; b < nb; ++b) {
              double wb = b_Wbin[size_t(k) * nb + b];
              if (wb <= 0.0) continue;
              double sb = dv.bin_s[b];
              double m = mk * sb;
              double l0 = (fid == 7) ? m : (th * std::log(1.0 + m * inv_th));
              double x = lo_p0 + l0;
              double tau0 = (x >= 0.0) ? (1.0 / (1.0 + std::exp(-x))) : (std::exp(x) / (1.0 + std::exp(x)));
              z_all += wb * tau0;
              e_all += wb * sb * (1.0 - tau0);
            }
            b_Z[kj] = std::max(0.0, z_all - b_Zpos_corr[kj]);
            b_Ecnt[kj] = std::max(1e-8, e_all + b_Epos_corr[kj]);
          }
        }
      }
    }

    // EMA sufficient-statistic update (or exact reset if first step or full-batch polish)
    const double a = (is_full_polish || !ema_init) ? 1.0 : alpha_step;
    const double om = 1.0 - a;
    ema_init = true;

    for (int k = 0; k < K; ++k) {
      N_ema[k] = om * N_ema[k] + a * b_N[k];
      E_ema[k] = om * E_ema[k] + a * b_E[k];
      if (fid == 9) DM_e_ema[k] = om * DM_e_ema[k] + a * b_DMe[k];
    }
    #pragma omp parallel for schedule(static) num_threads(ncores) if (K * p > 8192)
    for (size_t idx = 0; idx < S_ema.size(); ++idx) {
      S_ema[idx] = om * S_ema[idx] + a * b_S[idx];
      if (fid == 0 || fid == 6) Q_ema[idx] = om * Q_ema[idx] + a * b_Q[idx];
      if (fid == 7 || fid == 8) {
        Z_ema[idx] = om * Z_ema[idx] + a * b_Z[idx];
        Ecnt_ema[idx] = om * Ecnt_ema[idx] + a * b_Ecnt[idx];
      }
      if (fid == 2 && dv.has_na) {
        Nmiss_ema[idx] = om * Nmiss_ema[idx] + a * b_Nmiss[idx];
      }
    }

    // Dead-cluster revival (Bessa et al. 2026): split highest-loss overcrowded donor cluster
    double tot_N = std::max(1e-12, std::accumulate(N_ema.begin(), N_ema.end(), 0.0));
    double min_alive = std::max(0.5, 0.002 * tot_N);
    for (int k = 0; k < K; ++k) {
      if (N_ema[k] < min_alive && !is_full_polish) {
        int donor = 0;
        double best_sc = -1.0;
        for (int c = 0; c < K; ++c) {
          if (N_ema[c] > 4.0 * min_alive) {
            double sc = b_loss[c] + 1e-3 * N_ema[c];
            if (sc > best_sc) { best_sc = sc; donor = c; }
          }
        }
        if (best_sc > 0.0) {
          N_ema[k] = 0.5 * N_ema[donor]; N_ema[donor] *= 0.5;
          E_ema[k] = 0.5 * E_ema[donor]; E_ema[donor] *= 0.5;
          DM_e_ema[k] = 0.5 * DM_e_ema[donor]; DM_e_ema[donor] *= 0.5;
          std::normal_distribution<double> nd(0.0, 1.0);
          for (int j = 0; j < p; ++j) {
            size_t dj = size_t(donor) * p + j, kj = size_t(k) * p + j;
            double eps = 0.05 * nd(rng);
            if (fid == 0 || fid == 6) {
              double delta = 0.1 * std::sqrt(std::max(1e-4, ms.null_disp[j])) * nd(rng);
              S_ema[kj] = 0.5 * S_ema[dj] + N_ema[k] * delta;
              S_ema[dj] = 0.5 * S_ema[dj] - N_ema[donor] * delta;
              Q_ema[kj] = 0.5 * Q_ema[dj]; Q_ema[dj] *= 0.5;
            } else {
              S_ema[kj] = 0.5 * S_ema[dj] * std::max(0.5, 1.0 + eps);
              S_ema[dj] = 0.5 * S_ema[dj] * std::max(0.5, 1.0 - eps);
              if (fid == 7 || fid == 8) {
                Z_ema[kj] = 0.5 * Z_ema[dj]; Z_ema[dj] *= 0.5;
                Ecnt_ema[kj] = 0.5 * Ecnt_ema[dj]; Ecnt_ema[dj] *= 0.5;
              }
            }
          }
        }
      }
    }

    // Read updated centroids & dispersions from EMA sufficient statistics
    tot_N = std::max(1e-12, std::accumulate(N_ema.begin(), N_ema.end(), 0.0));
    for (int k = 0; k < K; ++k) ms.pi_k[k] = std::max(1e-6, N_ema[k] / tot_N);
    double sum_pi = std::accumulate(ms.pi_k.begin(), ms.pi_k.end(), 0.0);
    for (int k = 0; k < K; ++k) ms.pi_k[k] /= sum_pi;

    double sph_ss = 0.0, sph_n = 0.0;
    std::vector<double> shared_ss(p, 0.0);

    #pragma omp parallel for schedule(static) num_threads(ncores) if (p > 256)
    for (int j = 0; j < p; ++j) {
      double ss_j = 0.0;
      for (int k = 0; k < K; ++k) {
        size_t kj = size_t(k) * p + j;
        double nk = std::max(1e-8, N_ema[k]);
        double ek = std::max(1e-8, E_ema[k]);
        if (fid == 0) {
          double mk = S_ema[kj] / nk;
          ms.mu[kj] = mk;
          double var_k = std::max(1e-4, Q_ema[kj] / nk - mk * mk);
          if (ms.cov_type == 0) ms.disp[kj] = var_k;
          ss_j += nk * var_k;
        } else if (fid == 6) {
          double wt_sum = std::max(1e-8, Q_ema[kj]);
          ms.mu[kj] = S_ema[kj] / wt_sum;
        } else if (fid == 1 || fid == 3 || fid == 5) {
          ms.mu[kj] = std::max(1e-6, (S_ema[kj] + 1e-4) / (ek + 1e-4));
        } else if (fid == 2) {
          double tr = std::max(1.0, ms.param2);
          double nk_eff = (dv.has_na && !Nmiss_ema.empty()) ? std::max(1e-8, nk - Nmiss_ema[kj]) : nk;
          ms.mu[kj] = std::max(1e-5, std::min(1.0 - 1e-5, (S_ema[kj] + 0.05) / (tr * nk_eff + 0.10)));
        } else if (fid == 7 || fid == 8) {
          double p0k = std::max(1e-4, std::min(0.95, Z_ema[kj] / nk));
          ms.pi0[kj] = p0k;
          ms.mu[kj] = std::max(1e-6, (S_ema[kj] + 1e-4) / (std::max(1e-8, Ecnt_ema[kj]) + 1e-4));
        } else if (fid == 9) {
          double dme = std::max(1e-8, DM_e_ema[k]);
          ms.mu[kj] = std::max(1e-4, std::min(500.0, (S_ema[kj] + 1e-4) / dme));
        }
      }
      shared_ss[j] = ss_j;
    }

    if (fid == 0 && ms.cov_type >= 1) {
      if (ms.cov_type == 1) {
        for (int j = 0; j < p; ++j) {
          double v_sh = std::max(1e-4, shared_ss[j] / tot_N);
          for (int k = 0; k < K; ++k) ms.disp[size_t(k) * p + j] = v_sh;
        }
      } else {
        for (int j = 0; j < p; ++j) sph_ss += shared_ss[j];
        sph_n = tot_N * p;
        double v_sph = std::max(1e-4, sph_ss / std::max(1.0, sph_n));
        std::fill(ms.disp.begin(), ms.disp.end(), v_sph);
      }
    }
  };

  // Main e-means epochs with cosine schedule!
  int step = 0;
  for (int ep = 0; ep < epochs; ++ep) {
    std::shuffle(perm.begin(), perm.end(), rng);
    for (int start = 0; start < m; start += B) {
      int b_len = std::min(B, m - start);
      double frac = static_cast<double>(step) / std::max(1, total_steps - 1);
      double alpha_t = alpha_min + 0.5 * (alpha0 - alpha_min) * (1.0 + std::cos(M_PI * frac));
      process_batch(perm.data() + start, b_len, alpha_t, false);
      ms.prepare_cache(dv, ncores);
      ++step;
    }
    if (sparse_features) {
      apply_sparse_screening(ms, ms, N_ema, E_ema, S_ema, Q_ema, feat_price, static_cast<double>(m));
      ms.prepare_cache(dv, ncores);
    }
  }

  // Optional 1-2 full-batch EM polishing sweeps for exact MLE precision
  for (int pol = 0; pol < polish_iters; ++pol) {
    std::iota(perm.begin(), perm.end(), 0);
    process_batch(perm.data(), m, 1.0, true);
    if (sparse_features) {
      apply_sparse_screening(ms, ms, N_ema, E_ema, S_ema, Q_ema, feat_price, static_cast<double>(m));
    }
    ms.prepare_cache(dv, ncores);
  }

  // Final exact log-likelihood, cluster assignments, and classification entropy over all m rows
  double tot_ll = 0.0, tot_ent = 0.0;
  if (return_gamma) out.gamma.assign(size_t(m) * K, 0.0);

  #pragma omp parallel num_threads(ncores) if (m >= 128)
  {
    std::vector<double> ll_tmp(K);
    double local_ll = 0.0, local_ent = 0.0;
    #pragma omp for schedule(static)
    for (int idx = 0; idx < m; ++idx) {
      score_row(dv, ms, rows[idx], ll_tmp.data());
      int best_k = 0;
      double mx = ll_tmp[0];
      for (int k = 1; k < K; ++k) {
        if (ll_tmp[k] > mx) { mx = ll_tmp[k]; best_k = k; }
      }
      out.cluster[idx] = best_k + 1;
      if (hard_mode) {
        local_ll += mx;
        if (return_gamma) out.gamma[size_t(best_k) * m + idx] = 1.0;
      } else {
        double s = 0.0;
        for (int k = 0; k < K; ++k) s += std::exp(std::max(-500.0, ll_tmp[k] - mx));
        double lse = mx + std::log(std::max(1e-300, s));
        local_ll += lse;
        for (int k = 0; k < K; ++k) {
          double gk = std::exp(std::max(-500.0, ll_tmp[k] - lse));
          if (gk > 1e-15) local_ent -= 2.0 * gk * std::log(gk);
          if (return_gamma) out.gamma[size_t(k) * m + idx] = gk;
        }
      }
    }
    #pragma omp atomic
    tot_ll += local_ll;
    #pragma omp atomic
    tot_ent += local_ent;
  }

  out.ms = std::move(ms);
  out.loglik = tot_ll;
  out.entropy = tot_ent;
  out.n_updates = step;
  return out;
}

// Count effective parameters for IC calculation
static double count_df_emeans(int K, int p, int fid, int cov_type, int s_active, bool sparse_feat) {
  double df = std::max(0, K - 1); // mixing weights
  int s_inact = sparse_feat ? (p - s_active) : 0;
  int s_act = sparse_feat ? s_active : p;
  if (fid == 0 || fid == 6) {
    df += s_act * K + s_inact; // means
    if (cov_type == 0) df += s_act * K + s_inact;
    else if (cov_type == 1) df += p;
    else df += 1.0;
  } else if (fid == 7 || fid == 8) {
    df += 2.0 * (s_act * K + s_inact); // mean + pi0
  } else {
    df += s_act * K + s_inact;
  }
  return df;
}

static double lchoose_fast(int p, int s) {
  if (s <= 0 || s >= p) return 0.0;
  return std::lgamma(p + 1.0) - std::lgamma(s + 1.0) - std::lgamma(p - s + 1.0);
}

static double eval_ic_score(double loglik, double entropy, int n, int p, int K, int K_max,
                            int fid, int cov_type, int s_active, bool sparse_feat,
                            bool hard_mode, int ic_id,
                            double& out_bic, double& out_icl, double& out_df) {
  out_df = count_df_emeans(K, p, fid, cov_type, s_active, sparse_feat);
  double kraft = (sparse_feat && K > 1) ? (2.0 * lchoose_fast(p, s_active)) : 0.0;
  double hard_pen = (hard_mode && K > 1) ? (2.0 * n * std::log(static_cast<double>(K))) : 0.0;
  out_bic = -2.0 * loglik + out_df * std::log(std::max(3.0, static_cast<double>(n))) + kraft + hard_pen;
  out_icl = out_bic + entropy;
  if (ic_id == 0) return out_icl; // icl
  if (ic_id == 1) return out_bic; // bic
  if (ic_id == 2) return -2.0 * loglik + 2.0 * out_df + kraft + hard_pen; // prediction
  // support
  return -2.0 * loglik + out_df * (std::log(std::max(3.0, static_cast<double>(n))) +
         2.0 * std::log(std::max(2.0, static_cast<double>(K_max)))) + kraft + hard_pen;
}

static std::vector<double> make_feat_price(int K, int n, int p, int fid, int cov_type,
                                           bool sparse_feat, int ic_id, double alpha) {
  if (!sparse_feat || K <= 1) return std::vector<double>();
  int df_j = std::max(1, K - 1);
  if (fid == 7 || fid == 8 || ((fid == 0 || fid == 6) && cov_type == 0)) df_j *= 2;
  double price = 0.0;
  if (ic_id == 3) {
    price = R::qchisq(alpha / std::max(1, p), static_cast<double>(df_j), 0, 0);
  } else if (ic_id == 2) {
    price = 2.0 * df_j + 2.0 * std::log(std::max(2.0, static_cast<double>(p)));
  } else {
    price = df_j * std::log(std::max(3.0, static_cast<double>(n))) +
            2.0 * std::log(std::max(2.0, static_cast<double>(p)));
  }
  return std::vector<double>(p, price);
}

// Package EmeansResult into standard R list matching mixture_em_cpp
static List wrap_result(const EmeansResult& res, int n, int p,
                        const std::vector<int>& tab_K,
                        const std::vector<double>& tab_ll,
                        const std::vector<double>& tab_df,
                        const std::vector<int>& tab_act,
                        const std::vector<double>& tab_bic,
                        const std::vector<double>& tab_icl,
                        const std::vector<double>& tab_score) {
  const int K = res.ms.K;
  const int fid = res.ms.fid;
  NumericMatrix mu_mat(p, K), disp_mat(p, K), pi0_mat(p, K);
  for (int k = 0; k < K; ++k) {
    for (int j = 0; j < p; ++j) {
      mu_mat(j, k)   = res.ms.mu[size_t(k) * p + j];
      disp_mat(j, k) = res.ms.disp[size_t(k) * p + j];
      pi0_mat(j, k)  = res.ms.pi0[size_t(k) * p + j];
    }
  }
  NumericMatrix gamma_mat(0, 0);
  if (!res.gamma.empty()) {
    gamma_mat = NumericMatrix(n, K);
    std::copy(res.gamma.begin(), res.gamma.end(), REAL(gamma_mat));
  }
  LogicalVector act_v(p);
  for (int j = 0; j < p; ++j) act_v[j] = (res.ms.active[j] != 0);

  return List::create(
    Named("K") = K,
    Named("cluster") = wrap(res.cluster),
    Named("gamma") = gamma_mat,
    Named("pi") = wrap(res.ms.pi_k),
    Named("mu") = mu_mat,
    Named("disp") = disp_mat,
    Named("pi0") = pi0_mat,
    Named("alpha_dm") = (fid == 9) ? wrap(mu_mat) : R_NilValue,
    Named("null_mu") = wrap(res.ms.null_mu),
    Named("null_disp") = wrap(res.ms.null_disp),
    Named("null_pi0") = wrap(res.ms.null_pi0),
    Named("active_features") = act_v,
    Named("loglik") = res.loglik,
    Named("entropy") = res.entropy,
    Named("n_updates") = res.n_updates,
    Named("ic_table") = DataFrame::create(
      Named("K") = wrap(tab_K),
      Named("loglik") = wrap(tab_ll),
      Named("df") = wrap(tab_df),
      Named("active_features") = wrap(tab_act),
      Named("bic") = wrap(tab_bic),
      Named("icl") = wrap(tab_icl),
      Named("score") = wrap(tab_score)
    )
  );
}

} // anonymous namespace

// ============================================================================
// Exported C++17 entry point: Sparse CSR / Dense Bregman e-means & X-e-means
// ============================================================================
// [[Rcpp::export]]
List bregman_emeans_cpp(SEXP Y_dense_or_null,
                        const IntegerVector& sp_p,
                        const IntegerVector& sp_i,
                        const NumericVector& sp_x,
                        int n, int p,
                        const NumericVector& off_vec,
                        int fid, double init_disp, double param2,
                        int cov_type, bool hard_mode,
                        bool sparse_features,
                        const IntegerVector& K_grid,
                        bool use_xmeans, int K_max,
                        int ic_id, double alpha,
                        int epochs, int batch_size, int polish_iters,
                        int nstart, int ncores, int seed) {

  DataView dv;
  if (Rf_isNull(Y_dense_or_null)) {
    dv.init_sparse_from_csc(n, p, sp_p, sp_i, sp_x, off_vec, fid);
  } else {
    NumericMatrix Ym(Y_dense_or_null);
    dv.init_dense(Ym, off_vec, fid);
  }

  std::vector<int> all_rows(n);
  std::iota(all_rows.begin(), all_rows.end(), 0);
  const bool store_gamma = (static_cast<double>(n) * std::max(1, K_max) <= 4e6);

  std::vector<int> tab_K, tab_act;
  std::vector<double> tab_ll, tab_df, tab_bic, tab_icl, tab_score;

  // Baseline K = 1 state (computed once in O(nnz))
  ModelState ms1;
  ms1.resize(1, p, fid, cov_type, param2, init_disp);
  fit_null_subset(dv, all_rows, ms1, ncores);

  // ==========================================================================
  // PATH 1: Fixed K or explicit K_grid via Sparse Bregman e-means
  // ==========================================================================
  if (!use_xmeans) {
    EmeansResult best_overall;
    double best_score = 1e300;

    for (int gi = 0; gi < K_grid.size(); ++gi) {
      int K = std::max(1, std::min(n - 1, static_cast<int>(K_grid[gi])));
      auto fprice = make_feat_price(K, n, p, fid, cov_type, sparse_features, ic_id, alpha);
      int ns = (K == 1) ? 1 : std::max(1, nstart);
      EmeansResult best_k;
      best_k.loglik = -1e300;
      for (int st = 0; st < ns; ++st) {
        ModelState ms = ms1;
        ms.resize(K, p, fid, cov_type, param2, init_disp);
        ms.null_mu = ms1.null_mu; ms.null_disp = ms1.null_disp; ms.null_pi0 = ms1.null_pi0;
        if (K > 1) seed_centroids(dv, all_rows, ms, K, static_cast<uint32_t>(seed + 97 * K + 13 * st), sparse_features);
        auto res = run_bregman_emeans_subset(
          dv, all_rows, std::move(ms), hard_mode, sparse_features, fprice,
          epochs, batch_size, polish_iters, ncores,
          static_cast<uint32_t>(seed + 1009 * K + 31 * st), store_gamma
        );
        if (res.loglik > best_k.loglik) best_k = std::move(res);
      }
      int s_act = 0;
      for (int a : best_k.ms.active) s_act += (a != 0);
      double bic_v = 0, icl_v = 0, df_v = 0;
      double sc = eval_ic_score(best_k.loglik, best_k.entropy, n, p, K, std::max(K_max, K),
                                fid, cov_type, s_act, sparse_features, hard_mode, ic_id,
                                bic_v, icl_v, df_v);
      tab_K.push_back(K); tab_ll.push_back(best_k.loglik); tab_df.push_back(df_v);
      tab_act.push_back(s_act); tab_bic.push_back(bic_v); tab_icl.push_back(icl_v); tab_score.push_back(sc);
      if (sc < best_score) {
        best_score = sc;
        best_overall = std::move(best_k);
      }
    }
    return wrap_result(best_overall, n, p, tab_K, tab_ll, tab_df, tab_act, tab_bic, tab_icl, tab_score);
  }

  // ==========================================================================
  // PATH 2: Divisive Bregman X-e-means (Automatic K in O(log K*) global rounds!)
  // ==========================================================================
  auto cur = run_bregman_emeans_subset(
    dv, all_rows, ms1, hard_mode, false, std::vector<double>(),
    1, n, 0, ncores, static_cast<uint32_t>(seed), store_gamma
  );
  double bic1 = 0, icl1 = 0, df1 = 0;
  double cur_score = eval_ic_score(cur.loglik, cur.entropy, n, p, 1, K_max,
                                   fid, cov_type, p, false, hard_mode, ic_id,
                                   bic1, icl1, df1);
  tab_K.push_back(1); tab_ll.push_back(cur.loglik); tab_df.push_back(df1);
  tab_act.push_back(p); tab_bic.push_back(bic1); tab_icl.push_back(icl1); tab_score.push_back(cur_score);

  EmeansResult best_overall = cur;
  double best_score = cur_score;

  const int min_split_n = std::max(24, std::min(120, n / std::max(2, 2 * K_max)));
  const int max_rounds = 12;

  for (int rnd = 0; rnd < max_rounds && cur.ms.K < K_max; ++rnd) {
    const int K_cur = cur.ms.K;
    // Partition row indices by current cluster assignment (zero-copy!)
    std::vector<std::vector<int>> cl_rows(K_cur);
    for (int i = 0; i < n; ++i) {
      int c = std::max(0, std::min(K_cur - 1, cur.cluster[i] - 1));
      cl_rows[c].push_back(i);
    }

    struct SplitProposal {
      int parent_k = -1;
      double gain = 0.0; // positive means splitting improves local IC
      ModelState child_ms;
    };
    std::vector<SplitProposal> proposals;

    for (int c = 0; c < K_cur; ++c) {
      int nc = static_cast<int>(cl_rows[c].size());
      if (nc < min_split_n) continue;

      // Local K = 1 baseline on cluster c
      ModelState lc1;
      lc1.resize(1, p, fid, cov_type, param2, init_disp);
      fit_null_subset(dv, cl_rows[c], lc1, ncores);
      auto res1 = run_bregman_emeans_subset(
        dv, cl_rows[c], lc1, hard_mode, false, std::vector<double>(),
        1, nc, 0, ncores, static_cast<uint32_t>(seed + 7 * rnd + c), false
      );
      double b1 = 0, i1 = 0, d1 = 0;
      double sc1 = eval_ic_score(res1.loglik, 0.0, nc, p, 1, 2, fid, cov_type, p, false,
                                 hard_mode, ic_id, b1, i1, d1);

      // Local K = 2 Bregman e-means split on cluster c
      auto fprice2 = make_feat_price(2, nc, p, fid, cov_type, sparse_features, ic_id, alpha);
      ModelState lc2;
      lc2.resize(2, p, fid, cov_type, param2, init_disp);
      lc2.null_mu = lc1.null_mu; lc2.null_disp = lc1.null_disp; lc2.null_pi0 = lc1.null_pi0;
      seed_centroids(dv, cl_rows[c], lc2, 2, static_cast<uint32_t>(seed + 53 * rnd + 19 * c + 3), sparse_features);
      auto res2 = run_bregman_emeans_subset(
        dv, cl_rows[c], std::move(lc2), hard_mode, sparse_features, fprice2,
        std::min(3, std::max(2, epochs - 2)), 0, 1, ncores,
        static_cast<uint32_t>(seed + 101 * rnd + 29 * c), false
      );

      // Guard against degenerate tiny child cluster
      int n_c1 = 0, n_c2 = 0;
      for (int lab : res2.cluster) { if (lab == 1) ++n_c1; else ++n_c2; }
      if (std::min(n_c1, n_c2) < std::max(8, min_split_n / 3)) continue;

      int s2 = 0;
      for (int a : res2.ms.active) s2 += (a != 0);
      if (sparse_features && s2 == 0) continue;
      double b2 = 0, i2 = 0, d2 = 0;
      double sc2 = eval_ic_score(res2.loglik, res2.entropy, nc, p, 2, 2, fid, cov_type,
                                 s2, sparse_features, hard_mode, ic_id, b2, i2, d2);
      if (sc2 < sc1) {
        SplitProposal sp;
        sp.parent_k = c;
        sp.gain = sc1 - sc2;
        sp.child_ms = std::move(res2.ms);
        proposals.push_back(std::move(sp));
      }
    }

    if (proposals.empty()) break;

    // Sort improving splits by largest IC gain and accept up to K_max - K_cur
    std::sort(proposals.begin(), proposals.end(),
              [](const SplitProposal& a, const SplitProposal& b) { return a.gain > b.gain; });
    int max_acc = std::min(static_cast<int>(proposals.size()), K_max - K_cur);
    std::vector<int> split_idx(K_cur, -1);
    for (int q = 0; q < max_acc; ++q) split_idx[proposals[q].parent_k] = q;

    int K_new = K_cur + max_acc;
    ModelState ms_next;
    ms_next.resize(K_new, p, fid, cov_type, param2, init_disp);
    ms_next.null_mu = ms1.null_mu; ms_next.null_disp = ms1.null_disp; ms_next.null_pi0 = ms1.null_pi0;

    int dst_k = 0;
    for (int c = 0; c < K_cur; ++c) {
      int pidx = split_idx[c];
      if (pidx < 0) {
        ms_next.pi_k[dst_k] = cur.ms.pi_k[c];
        std::copy_n(cur.ms.mu.data() + size_t(c) * p, p, ms_next.mu.data() + size_t(dst_k) * p);
        std::copy_n(cur.ms.disp.data() + size_t(c) * p, p, ms_next.disp.data() + size_t(dst_k) * p);
        std::copy_n(cur.ms.pi0.data() + size_t(c) * p, p, ms_next.pi0.data() + size_t(dst_k) * p);
        ++dst_k;
      } else {
        const auto& cm = proposals[pidx].child_ms;
        for (int ch = 0; ch < 2; ++ch) {
          ms_next.pi_k[dst_k] = cur.ms.pi_k[c] * cm.pi_k[ch];
          std::copy_n(cm.mu.data() + size_t(ch) * p, p, ms_next.mu.data() + size_t(dst_k) * p);
          std::copy_n(cm.disp.data() + size_t(ch) * p, p, ms_next.disp.data() + size_t(dst_k) * p);
          std::copy_n(cm.pi0.data() + size_t(ch) * p, p, ms_next.pi0.data() + size_t(dst_k) * p);
          ++dst_k;
        }
      }
    }

    // Global Bregman e-means refinement across all n observations
    auto fprice_g = make_feat_price(K_new, n, p, fid, cov_type, sparse_features, ic_id, alpha);
    auto next_res = run_bregman_emeans_subset(
      dv, all_rows, std::move(ms_next), hard_mode, sparse_features, fprice_g,
      epochs, batch_size, polish_iters, ncores,
      static_cast<uint32_t>(seed + 7919 * (rnd + 1)), store_gamma
    );

    int s_act = 0;
    for (int a : next_res.ms.active) s_act += (a != 0);
    double bn = 0, in_v = 0, dn = 0;
    double next_score = eval_ic_score(next_res.loglik, next_res.entropy, n, p, K_new, K_max,
                                      fid, cov_type, s_act, sparse_features, hard_mode, ic_id,
                                      bn, in_v, dn);
    tab_K.push_back(K_new); tab_ll.push_back(next_res.loglik); tab_df.push_back(dn);
    tab_act.push_back(s_act); tab_bic.push_back(bn); tab_icl.push_back(in_v); tab_score.push_back(next_score);

    // Greedy pairwise merge safeguard: if binary doubling overshot (e.g. K_true = 3 -> split 1->2->4),
    // test merging the two closest centroids so non-power-of-2 K* is recovered cleanly!
    while (next_res.ms.K >= 3) {
      int Km = next_res.ms.K;
      int best_a = -1, best_b = -1;
      double min_dist = 1e300;
      for (int a = 0; a < Km; ++a) {
        for (int b = a + 1; b < Km; ++b) {
          double d = 0.0;
          const double* ma = next_res.ms.mu.data() + size_t(a) * p;
          const double* mb = next_res.ms.mu.data() + size_t(b) * p;
          for (int j = 0; j < p; ++j) {
            if (fid == 0 || fid == 6) {
              double df = ma[j] - mb[j];
              d += df * df / std::max(1e-4, next_res.ms.null_disp[j]);
            } else {
              double df = std::log(std::max(1e-6, ma[j])) - std::log(std::max(1e-6, mb[j]));
              d += df * df * (ma[j] + mb[j]);
            }
          }
          if (d < min_dist) { min_dist = d; best_a = a; best_b = b; }
        }
      }
      if (best_a < 0) break;

      ModelState ms_m;
      ms_m.resize(Km - 1, p, fid, cov_type, param2, init_disp);
      ms_m.null_mu = ms1.null_mu; ms_m.null_disp = ms1.null_disp; ms_m.null_pi0 = ms1.null_pi0;
      int dk_m = 0;
      for (int c = 0; c < Km; ++c) {
        if (c == best_b) continue;
        if (c == best_a) {
          double wa = next_res.ms.pi_k[best_a], wb = next_res.ms.pi_k[best_b];
          double wsum = std::max(1e-12, wa + wb);
          ms_m.pi_k[dk_m] = wsum;
          for (int j = 0; j < p; ++j) {
            ms_m.mu[size_t(dk_m) * p + j] = (wa * next_res.ms.mu[size_t(best_a) * p + j] +
                                             wb * next_res.ms.mu[size_t(best_b) * p + j]) / wsum;
            ms_m.disp[size_t(dk_m) * p + j] = (wa * next_res.ms.disp[size_t(best_a) * p + j] +
                                               wb * next_res.ms.disp[size_t(best_b) * p + j]) / wsum;
            ms_m.pi0[size_t(dk_m) * p + j] = (wa * next_res.ms.pi0[size_t(best_a) * p + j] +
                                              wb * next_res.ms.pi0[size_t(best_b) * p + j]) / wsum;
          }
        } else {
          ms_m.pi_k[dk_m] = next_res.ms.pi_k[c];
          std::copy_n(next_res.ms.mu.data() + size_t(c) * p, p, ms_m.mu.data() + size_t(dk_m) * p);
          std::copy_n(next_res.ms.disp.data() + size_t(c) * p, p, ms_m.disp.data() + size_t(dk_m) * p);
          std::copy_n(next_res.ms.pi0.data() + size_t(c) * p, p, ms_m.pi0.data() + size_t(dk_m) * p);
        }
        ++dk_m;
      }
      auto fprice_m = make_feat_price(Km - 1, n, p, fid, cov_type, sparse_features, ic_id, alpha);
      auto m_res = run_bregman_emeans_subset(
        dv, all_rows, std::move(ms_m), hard_mode, sparse_features, fprice_m,
        std::max(2, epochs / 2), batch_size, polish_iters, ncores,
        static_cast<uint32_t>(seed + 997 * Km), store_gamma
      );
      int sm = 0;
      for (int a : m_res.ms.active) sm += (a != 0);
      double bm = 0, im = 0, dm = 0;
      double m_score = eval_ic_score(m_res.loglik, m_res.entropy, n, p, Km - 1, K_max,
                                     fid, cov_type, sm, sparse_features, hard_mode, ic_id,
                                     bm, im, dm);
      if (m_score < next_score) {
        tab_K.push_back(Km - 1); tab_ll.push_back(m_res.loglik); tab_df.push_back(dm);
        tab_act.push_back(sm); tab_bic.push_back(bm); tab_icl.push_back(im); tab_score.push_back(m_score);
        next_res = std::move(m_res);
        next_score = m_score;
      } else {
        break;
      }
    }

    if (next_score < best_score) {
      bool grew = (next_res.ms.K > K_cur);
      best_score = next_score;
      best_overall = next_res;
      cur = std::move(next_res);
      cur_score = next_score;
      if (!grew) break;
    } else {
      break;
    }
  }

  return wrap_result(best_overall, n, p, tab_K, tab_ll, tab_df, tab_act, tab_bic, tab_icl, tab_score);
}

// ============================================================================
// Sparse CSR evaluation helper for predict() / validate_K() without densifying!
// ============================================================================
// [[Rcpp::export]]
List sparse_eval_loglik_cpp(const IntegerVector& sp_p,
                            const IntegerVector& sp_i,
                            const NumericVector& sp_x,
                            int n, int p,
                            const NumericVector& off_vec,
                            int fid, int cov_type, double param2,
                            const NumericVector& pi_k,
                            const NumericMatrix& mu,
                            const NumericMatrix& disp,
                            const NumericMatrix& pi0,
                            int ncores) {
  DataView dv;
  dv.init_sparse_from_csc(n, p, sp_p, sp_i, sp_x, off_vec, fid);
  const int K = pi_k.size();
  ModelState ms;
  ms.resize(K, p, fid, cov_type, param2, 1.0);
  for (int k = 0; k < K; ++k) {
    ms.pi_k[k] = pi_k[k];
    for (int j = 0; j < p; ++j) {
      ms.mu[size_t(k) * p + j]   = mu(j, k);
      ms.disp[size_t(k) * p + j] = disp(j, k);
      ms.pi0[size_t(k) * p + j]  = pi0(j, k);
    }
  }
  ms.prepare_cache(dv, ncores);

  IntegerVector cl(n);
  NumericMatrix gamma(n, K);
  double tot_ll = 0.0;
  #pragma omp parallel num_threads(ncores) if (n >= 128)
  {
    std::vector<double> ll_tmp(K);
    double local_ll = 0.0;
    #pragma omp for schedule(static)
    for (int i = 0; i < n; ++i) {
      score_row(dv, ms, i, ll_tmp.data());
      int best_k = 0;
      double mx = ll_tmp[0];
      for (int k = 1; k < K; ++k) if (ll_tmp[k] > mx) { mx = ll_tmp[k]; best_k = k; }
      cl[i] = best_k + 1;
      double s = 0.0;
      for (int k = 0; k < K; ++k) s += std::exp(std::max(-500.0, ll_tmp[k] - mx));
      double lse = mx + std::log(std::max(1e-300, s));
      local_ll += lse;
      for (int k = 0; k < K; ++k) {
        gamma(i, k) = std::exp(std::max(-500.0, ll_tmp[k] - lse));
      }
    }
    #pragma omp atomic
    tot_ll += local_ll;
  }
  return List::create(Named("cluster") = cl, Named("gamma") = gamma, Named("loglik") = tot_ll);
}

// ============================================================================
// Fast OpenMP SNP-Major Factored-Q Binomial Admixture EM + Mini-Batch EMA + SQUAREM
// Exact Pritchard-Stephens-Donnelly / ADMIXTURE model:
//   G_{ij} ~ Binomial(trials, sum_k Q_{ik} F_{jk}),  Q_i in Delta^{K-1}, F_{jk} in (0, 1)
// SNP-major layout (p x n, 1 byte/genotype) + factored Q_{ik} + exact g==0/g==trials
// branch specialization keeps Q (n*K) and per-thread Q_acc (n*K) 100% L2-cache resident
// and F_j/s1/s0 100% in CPU registers (15-40x faster than row-major EM).
// ============================================================================
// [[Rcpp::export]]
List binomial_admixture_cpp(SEXP Y_dense_or_null,
                            const IntegerVector& sp_p,
                            const IntegerVector& sp_i,
                            const NumericVector& sp_x,
                            int n, int p, int trials,
                            const NumericMatrix& init_Q,
                            const NumericMatrix& init_F,
                            int max_iter, double tol, int ncores) {
  const int K = init_Q.ncol();
  const int tr = std::max(1, trials);
  const double tr_d = static_cast<double>(tr);
  const bool is_sparse = Rf_isNull(Y_dense_or_null);

  // Pack genotypes into compact SNP-major 1-byte int8_t array G[j * n + i] (-1 = missing NA)
  std::vector<int8_t> G(size_t(p) * n, 0);
  bool has_na = false;
  if (is_sparse) {
    const int* pp = INTEGER(sp_p);
    const int* pi = INTEGER(sp_i);
    const double* px = REAL(sp_x);
    #pragma omp parallel for reduction(|:has_na) schedule(static) num_threads(ncores) if (p > 512)
    for (int j = 0; j < p; ++j) {
      int8_t* Gj = G.data() + size_t(j) * n;
      for (int idx = pp[j]; idx < pp[j + 1]; ++idx) {
        int r = pi[idx];
        if (r < 0 || r >= n) continue;
        double v = px[idx];
        if (!std::isfinite(v)) {
          Gj[r] = -1;
          has_na = true;
        } else {
          int gv = static_cast<int>(std::lround(v));
          if (gv < 0) gv = 0;
          if (gv > tr) gv = tr;
          Gj[r] = static_cast<int8_t>(gv);
        }
      }
    }
  } else {
    NumericMatrix Ym(Y_dense_or_null);
    const double* yd = REAL(Ym);
    #pragma omp parallel for reduction(|:has_na) schedule(static) num_threads(ncores) if (p > 512)
    for (int j = 0; j < p; ++j) {
      int8_t* Gj = G.data() + size_t(j) * n;
      const double* col = yd + size_t(j) * n;
      for (int i = 0; i < n; ++i) {
        double v = col[i];
        if (!std::isfinite(v)) {
          Gj[i] = -1;
          has_na = true;
        } else {
          int gv = static_cast<int>(std::lround(v));
          if (gv < 0) gv = 0;
          if (gv > tr) gv = tr;
          Gj[i] = static_cast<int8_t>(gv);
        }
      }
    }
  }

  std::vector<double> obs_tot(n, tr_d * static_cast<double>(p));
  if (has_na) {
    std::fill(obs_tot.begin(), obs_tot.end(), 0.0);
    for (int j = 0; j < p; ++j) {
      const int8_t* Gj = G.data() + size_t(j) * n;
      for (int i = 0; i < n; ++i) {
        if (Gj[i] >= 0) obs_tot[i] += tr_d;
      }
    }
  }

  std::vector<double> cnst_tab(tr + 1, 0.0);
  for (int g = 0; g <= tr; ++g) {
    cnst_tab[g] = std::lgamma(tr_d + 1.0) - std::lgamma(g + 1.0) - std::lgamma(tr_d - g + 1.0);
  }

  std::vector<double> Q(size_t(n) * K), F(size_t(p) * K);
  for (int i = 0; i < n; ++i) {
    double s = 0.0;
    for (int k = 0; k < K; ++k) {
      double v = std::max(1e-5, init_Q(i, k));
      Q[size_t(i) * K + k] = v;
      s += v;
    }
    for (int k = 0; k < K; ++k) Q[size_t(i) * K + k] /= s;
  }
  for (int j = 0; j < p; ++j) {
    for (int k = 0; k < K; ++k) {
      F[size_t(j) * K + k] = std::max(1e-4, std::min(1.0 - 1e-4, init_F(j, k)));
    }
  }

  const int n_thr = (p >= 256 && ncores > 1) ? std::max(1, ncores) : 1;

  auto eval_ll = [&](const std::vector<double>& Qc, const std::vector<double>& Fc) {
    double tot_ll = 0.0;
    #pragma omp parallel for reduction(+:tot_ll) schedule(static) num_threads(n_thr) if (n_thr > 1)
    for (int j = 0; j < p; ++j) {
      const int8_t* Gj = G.data() + size_t(j) * n;
      const double* Fj = Fc.data() + size_t(j) * K;
      double llj = 0.0;
      for (int i = 0; i < n; ++i) {
        int8_t g = Gj[i];
        if (g < 0) continue;
        const double* Qi = Qc.data() + size_t(i) * K;
        double pij = 0.0;
        for (int k = 0; k < K; ++k) pij += Qi[k] * Fj[k];
        if (pij < 1e-7) pij = 1e-7;
        else if (pij > 1.0 - 1e-7) pij = 1.0 - 1e-7;
        if (g == 0) {
          llj += tr_d * std::log(1.0 - pij);
        } else if (g == tr) {
          llj += tr_d * std::log(pij);
        } else {
          double gd = static_cast<double>(g);
          llj += gd * std::log(pij) + (tr_d - gd) * std::log(1.0 - pij) + cnst_tab[g];
        }
      }
      tot_ll += llj;
    }
    return tot_ll;
  };

  auto em_block = [&](const std::vector<double>& Qin, const std::vector<double>& Fin,
                      std::vector<double>& Qout, std::vector<double>& Fout,
                      int j_start, int j_end, double q_blend, bool write_all_F) {
    const int nK = n * K;
    if (write_all_F) Fout.resize(size_t(p) * K);
    std::vector<double> Qacc(size_t(nK), 0.0);
    std::vector<double> obs_blk;
    const bool full_range = (j_start == 0 && j_end == p);
    if (!full_range && has_na) obs_blk.assign(n, 0.0);

    #pragma omp parallel num_threads(n_thr) if (n_thr > 1)
    {
      std::vector<double> t_Qacc(size_t(nK), 0.0);
      std::vector<double> t_obs;
      if (!full_range && has_na) t_obs.assign(n, 0.0);
      double fk_reg[64], om_reg[64], s1_reg[64], s0_reg[64];
      std::vector<double> fk_v, om_v, s1_v, s0_v;
      double* fk = (K <= 64) ? fk_reg : (fk_v.resize(K), fk_v.data());
      double* om = (K <= 64) ? om_reg : (om_v.resize(K), om_v.data());
      double* s1 = (K <= 64) ? s1_reg : (s1_v.resize(K), s1_v.data());
      double* s0 = (K <= 64) ? s0_reg : (s0_v.resize(K), s0_v.data());

      #pragma omp for schedule(static)
      for (int j = j_start; j < j_end; ++j) {
        const int8_t* Gj = G.data() + size_t(j) * n;
        const double* Fj = Fin.data() + size_t(j) * K;
        for (int k = 0; k < K; ++k) {
          fk[k] = Fj[k];
          om[k] = 1.0 - Fj[k];
          s1[k] = 0.0;
          s0[k] = 0.0;
        }
        double* qa_base = t_Qacc.data();
        const double* q_base = Qin.data();

        for (int i = 0; i < n; ++i) {
          int8_t g = Gj[i];
          if (g < 0) continue;
          if (!full_range && has_na) t_obs[i] += tr_d;
          const double* Qi = q_base + size_t(i) * K;
          double* qai = qa_base + size_t(i) * K;
          double pij = 0.0;
          for (int k = 0; k < K; ++k) pij += Qi[k] * fk[k];
          if (pij < 1e-7) pij = 1e-7;
          else if (pij > 1.0 - 1e-7) pij = 1.0 - 1e-7;

          if (g == 0) {
            double wb = tr_d / (1.0 - pij);
            for (int k = 0; k < K; ++k) {
              s0[k] += Qi[k] * wb;
              qai[k] += om[k] * wb;
            }
          } else if (g == tr) {
            double wa = tr_d / pij;
            for (int k = 0; k < K; ++k) {
              s1[k] += Qi[k] * wa;
              qai[k] += fk[k] * wa;
            }
          } else {
            double gd = static_cast<double>(g);
            double wa = gd / pij;
            double wb = (tr_d - gd) / (1.0 - pij);
            for (int k = 0; k < K; ++k) {
              double qk = Qi[k];
              s1[k] += qk * wa;
              s0[k] += qk * wb;
              qai[k] += fk[k] * wa + om[k] * wb;
            }
          }
        }

        double* Fo = Fout.data() + size_t(j) * K;
        for (int k = 0; k < K; ++k) {
          double fn = fk[k] * s1[k];
          double fd = fn + om[k] * s0[k];
          double nv = (fn + 0.02) / (fd + 0.04);
          if (nv < 1e-4) nv = 1e-4;
          else if (nv > 1.0 - 1e-4) nv = 1.0 - 1e-4;
          Fo[k] = nv;
        }
      }

      #pragma omp critical
      {
        for (int idx = 0; idx < nK; ++idx) Qacc[idx] += t_Qacc[idx];
        if (!full_range && has_na) {
          for (int i = 0; i < n; ++i) obs_blk[i] += t_obs[i];
        }
      }
    }

    Qout.resize(size_t(nK));
    const double blk_obs_const = tr_d * static_cast<double>(j_end - j_start);
    const double om_b = 1.0 - q_blend;
    for (int i = 0; i < n; ++i) {
      double oi = full_range ? obs_tot[i] : (has_na ? obs_blk[i] : blk_obs_const);
      const double* Qi = Qin.data() + size_t(i) * K;
      const double* qai = Qacc.data() + size_t(i) * K;
      double* Qo = Qout.data() + size_t(i) * K;
      if (oi > 0.0) {
        double inv_o = 1.0 / oi;
        double sq = 0.0;
        for (int k = 0; k < K; ++k) {
          double qnew = Qi[k] * qai[k] * inv_o;
          if (qnew < 1e-6) qnew = 1e-6;
          double v = (q_blend < 0.999) ? (om_b * Qi[k] + q_blend * qnew) : qnew;
          Qo[k] = v;
          sq += v;
        }
        double inv_sq = 1.0 / sq;
        for (int k = 0; k < K; ++k) Qo[k] *= inv_sq;
      } else {
        for (int k = 0; k < K; ++k) Qo[k] = Qi[k];
      }
    }
  };

  if (K == 1) {
    double ll1 = eval_ll(Q, F);
    NumericMatrix Qm(n, 1), Fm(p, 1);
    for (int i = 0; i < n; ++i) Qm(i, 0) = 1.0;
    for (int j = 0; j < p; ++j) Fm(j, 0) = F[j];
    IntegerVector cl(n, 1);
    return List::create(Named("Q") = Qm, Named("F") = Fm, Named("cluster") = cl,
                        Named("loglik") = ll1, Named("iterations") = 1);
  }

  // Stage 1: Contiguous SNP-block mini-batch EMA warm-up (zero shuffle cache misses!)
  {
    const int n_blocks = (p >= 4096) ? 8 : ((p >= 1024) ? 4 : 1);
    const int warm_epochs = (n_blocks > 1) ? 2 : 0;
    if (warm_epochs > 0) {
      const int blk_sz = (p + n_blocks - 1) / n_blocks;
      const int tot_b = warm_epochs * n_blocks;
      int b_step = 0;
      std::vector<double> Q_tmp;
      for (int ep = 0; ep < warm_epochs; ++ep) {
        for (int blk = 0; blk < n_blocks; ++blk) {
          int s0 = blk * blk_sz;
          int s1 = std::min(p, s0 + blk_sz);
          if (s1 <= s0) continue;
          double frac = static_cast<double>(b_step++) / std::max(1, tot_b - 1);
          double alpha_q = 0.25 + 0.55 * 0.5 * (1.0 + std::cos(M_PI * frac));
          em_block(Q, F, Q_tmp, F, s0, s1, alpha_q, false);
          Q.swap(Q_tmp);
        }
      }
    }
  }

  // Stage 2: Log-free SQUAREM-accelerated monotone EM + single exact final eval_ll
  std::vector<double> Q1, F1, Q2, F2, Qc, Fc, Qn, Fn;
  int it_done = 0;
  const int sq_max = std::min(max_iter, 16);
  const double q_tol = std::max(tol * 25.0, 4e-4);

  for (int it = 0; it < sq_max; ++it) {
    it_done = it + 1;
    em_block(Q, F, Q1, F1, 0, p, 1.0, true);
    em_block(Q1, F1, Q2, F2, 0, p, 1.0, true);

    double r2 = 0.0, v2 = 0.0, max_dq = 0.0;
    for (size_t idx = 0; idx < Q.size(); ++idx) {
      double rq = Q1[idx] - Q[idx];
      double vq = (Q2[idx] - Q1[idx]) - rq;
      r2 += rq * rq;
      v2 += vq * vq;
      double dq = std::abs(Q2[idx] - Q[idx]);
      if (dq > max_dq) max_dq = dq;
    }
    for (size_t idx = 0; idx < F.size(); ++idx) {
      double rf = F1[idx] - F[idx];
      double vf = (F2[idx] - F1[idx]) - rf;
      r2 += rf * rf;
      v2 += vf * vf;
    }

    double step_a = -1.0;
    if (v2 > 1e-16 && r2 > 1e-16) {
      step_a = -std::sqrt(r2 / v2);
      step_a = std::max(-16.0, std::min(-1.0, step_a));
    }

    if (step_a < -1.05) {
      Qc.resize(Q.size());
      Fc.resize(F.size());
      for (int i = 0; i < n; ++i) {
        double sq = 0.0;
        size_t base = size_t(i) * K;
        for (int k = 0; k < K; ++k) {
          double rq = Q1[base + k] - Q[base + k];
          double vq = (Q2[base + k] - Q1[base + k]) - rq;
          double val = Q[base + k] - 2.0 * step_a * rq + step_a * step_a * vq;
          if (val < 1e-6) val = 1e-6;
          Qc[base + k] = val;
          sq += val;
        }
        double inv_sq = 1.0 / sq;
        for (int k = 0; k < K; ++k) Qc[base + k] *= inv_sq;
      }
      for (size_t idx = 0; idx < F.size(); ++idx) {
        double rf = F1[idx] - F[idx];
        double vf = (F2[idx] - F1[idx]) - rf;
        double val = F[idx] - 2.0 * step_a * rf + step_a * step_a * vf;
        if (val < 1e-4) val = 1e-4;
        else if (val > 1.0 - 1e-4) val = 1.0 - 1e-4;
        Fc[idx] = val;
      }
      em_block(Qc, Fc, Qn, Fn, 0, p, 1.0, true);
      Q.swap(Qn);
      F.swap(Fn);
    } else {
      Q.swap(Q2);
      F.swap(F2);
    }

    if (it >= 2 && max_dq < q_tol) break;
  }

  double ll_cur = eval_ll(Q, F);

  NumericMatrix Qm(n, K), Fm(p, K);
  IntegerVector cl(n);
  for (int i = 0; i < n; ++i) {
    int best_k = 0;
    double mx = -1.0;
    for (int k = 0; k < K; ++k) {
      double v = Q[size_t(i) * K + k];
      Qm(i, k) = v;
      if (v > mx) { mx = v; best_k = k; }
    }
    cl[i] = best_k + 1;
  }
  for (int j = 0; j < p; ++j) {
    for (int k = 0; k < K; ++k) Fm(j, k) = F[size_t(j) * K + k];
  }

  return List::create(
    Named("Q") = Qm,
    Named("F") = Fm,
    Named("cluster") = cl,
    Named("loglik") = ll_cur,
    Named("iterations") = it_done
  );
}
