#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <queue>
#include <algorithm>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "cluster_families.h"
#include "poissondist.h"

using namespace Rcpp;

// Helper to get weight for cell (i, j) when W has length 1, n, or n*m
inline double get_w(const double* w, int wlen, int n, int i, int j) {
  if (wlen == 1) return w[0];
  if (wlen == n) return w[i];
  return w[size_t(j) * n + i];
}

// 1. OpenMP Witten (2011) size-adjusted Gamma(1,1)-smoothed Poisson dissimilarity
// [[Rcpp::export]]
NumericVector poissondist_cpp(const NumericMatrix& Y, const NumericVector& W,
                              const NumericVector& size_fac, int ncores) {
  const int n = Y.nrow();
  const int m = Y.ncol();
  const int wlen = W.size();
  const double* yp = Y.begin();
  const double* wp = W.begin();
  const double* sp = size_fac.begin();
  const size_t npairs = (size_t(m) * (m - 1)) / 2;
  NumericVector out(npairs);
  double* op = out.begin();

#ifdef AC_VECTOR_DISTANCE
  bool vector_ok=(n>=64 && m>1 && wlen==1 && wp[0]==1. &&
                  __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"));
  if (vector_ok) {
    for(int j=0;j<m;++j) if(!(sp[j]>1.e-18 && sp[j]<=1.e100)) {vector_ok=false;break;}
    if(vector_ok) for(size_t k=0;k<(size_t)n*m;++k)
      if(!(yp[k]>=0 && yp[k]<1.e100)){vector_ok=false;break;}
  }
#endif
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 4) num_threads(std::max(1, ncores))
  #endif
  for (int a = 0; a < m - 1; ++a) {
    const double sa = sp[a];
    const double* ya = yp + size_t(a) * n;
    for (int b = a + 1; b < m; ++b) {
      const double sb = sp[b];
      const double* yb = yp + size_t(b) * n;
#ifdef AC_VECTOR_DISTANCE
      if(vector_ok){
        const size_t idx=size_t(m)*a - size_t(a)*(a+1)/2+(b-a-1);
        op[idx]=std::max(0.,ac_unit_dist(ya,yb,n,sa,sb));
        continue;
      }
#endif
      double d_ab = 0.0;
      for (int i = 0; i < n; ++i) {
        double yia = ya[i], yib = yb[i];
        if (!std::isfinite(yia) || !std::isfinite(yib)) continue;
        double wa = get_w(wp, wlen, n, i, a);
        double wb = get_w(wp, wlen, n, i, b);
        double den = wa * sa + wb * sb;
        if (den <= 1e-18) continue;
        double ci = (wa * yia + wb * yib) / den;
        if (wa > 0.0 && sa > 0.0) {
          double mia = sa * ci;
          double ria = (wa * yia + 1.0) / (wa * mia + 1.0);
          d_ab += wa * (mia - mia * ria + yia * std::log(ria));
        }
        if (wb > 0.0 && sb > 0.0) {
          double mib = sb * ci;
          double rib = (wb * yib + 1.0) / (wb * mib + 1.0);
          d_ab += wb * (mib - mib * rib + yib * std::log(rib));
        }
      }
      // Packed lower-triangular index (column a, row b with b > a)
      size_t idx = size_t(m) * a - (size_t(a) * (a + 1)) / 2 + (b - a - 1);
      op[idx] = std::max(0.0, d_ab);
    }
  }
  return out;
}

// 2. OpenMP Pooled-Deviance Bregman dissimilarity matrix (handles NAs natively!)
// [[Rcpp::export]]
NumericVector deviance_dist_cpp(const NumericMatrix& Y, const NumericVector& W,
                                int fid, double theta, int ncores) {
  const int n = Y.nrow();
  const int m = Y.ncol();
  const int wlen = W.size();
  const double* yp = Y.begin();
  const double* wp = W.begin();
  const size_t npairs = (size_t(m) * (m - 1)) / 2;
  NumericVector out(npairs);
  double* op = out.begin();

  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 4) num_threads(std::max(1, ncores))
  #endif
  for (int a = 0; a < m - 1; ++a) {
    const double* ya = yp + size_t(a) * n;
    for (int b = a + 1; b < m; ++b) {
      const double* yb = yp + size_t(b) * n;
      double d_ab = 0.0;
      for (int i = 0; i < n; ++i) {
        double yia = ya[i], yib = yb[i];
        if (!std::isfinite(yia) || !std::isfinite(yib)) continue;
        double wa = get_w(wp, wlen, n, i, a);
        double wb = get_w(wp, wlen, n, i, b);
        double tot = wa + wb;
        if (tot <= 1e-18) continue;
        double mu = (wa * yia + wb * yib) / tot;
        d_ab += wa * ac::unit_deviance(fid, yia, mu, theta) +
                wb * ac::unit_deviance(fid, yib, mu, theta);
      }
      size_t idx = size_t(m) * a - (size_t(a) * (a + 1)) / 2 + (b - a - 1);
      op[idx] = std::max(0.0, d_ab);
    }
  }
  return out;
}

// Exact cluster sufficient-statistic Bregman potential sum for cluster with sums (S_y, S_w)
// Computes exact merge cost L(A U B) - L(A) - L(B) using sufficient statistics!
// For Gaussian/Poisson/Binomial/Gamma/IG: exact convex dual difference in O(n)!
// For NB2: exact 1-D sum over members (or fast pooled-mean exact divergence).
inline double bregman_merge_cost(int n, int fid, double theta,
                                 const double* syA, const double* swA,
                                 const double* syB, const double* swB) {
  double cost = 0.0;
  for (int i = 0; i < n; ++i) {
    double wa = swA[i], wb = swB[i];
    if (wa <= 1e-18 || wb <= 1e-18) continue;
    double wab = wa + wb;
    double ma = syA[i] / wa;
    double mb = syB[i] / wb;
    double mab = (syA[i] + syB[i]) / wab;
    cost += wa * ac::unit_deviance(fid, ma, mab, theta) +
            wb * ac::unit_deviance(fid, mb, mab, theta);
  }
  return std::max(0.0, cost);
}

// 3. Exact Priority-Queue Agglomerative Bregman Tree (Banerjee et al. 2005; Telgarsky & Dasgupta 2012)
// Returns hclust-compatible list(merge, height, order)
// [[Rcpp::export]]
List bregman_tree_cpp(const NumericMatrix& Y, const NumericVector& W,
                      const NumericVector& size_fac, int fid, double theta, int ncores) {
  const int n = Y.nrow();
  const int m = Y.ncol();
  const int wlen = W.size();
  const double* yp = Y.begin();
  const double* wp = W.begin();
  const double* sp = size_fac.begin();

  // Sufficient stats per active node (max 2*m - 1 nodes)
  const int max_nodes = 2 * m - 1;
  std::vector<std::vector<double>> sy(max_nodes, std::vector<double>(n, 0.0));
  std::vector<std::vector<double>> sw(max_nodes, std::vector<double>(n, 0.0));
  std::vector<bool> active(max_nodes, false);
  std::vector<int> hclust_id(max_nodes, 0); // negative for leaves (-1..-m), positive for merges (1..m-1)

  for (int j = 0; j < m; ++j) {
    active[j] = true;
    hclust_id[j] = -(j + 1);
    const double* yj = yp + size_t(j) * n;
    double sj = sp[j];
    for (int i = 0; i < n; ++i) {
      if (!std::isfinite(yj[i])) continue;
      double wij = get_w(wp, wlen, n, i, j);
      if (wij <= 0.0) continue;
      if (fid == 1) {
        sy[j][i] = wij * yj[i];
        sw[j][i] = wij * sj;
      } else {
        sy[j][i] = wij * yj[i];
        sw[j][i] = wij;
      }
    }
  }

  struct PairItem {
    double cost;
    int a, b;
    bool operator>(const PairItem& o) const { return cost > o.cost; }
  };

  // Compute all initial pairwise merge costs in parallel
  const size_t npairs = (size_t(m) * (m - 1)) / 2;
  std::vector<PairItem> init_items(npairs);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 4) num_threads(std::max(1, ncores))
  #endif
  for (int a = 0; a < m - 1; ++a) {
    for (int b = a + 1; b < m; ++b) {
      double c = bregman_merge_cost(n, fid, theta, sy[a].data(), sw[a].data(), sy[b].data(), sw[b].data());
      size_t idx = size_t(m) * a - (size_t(a) * (a + 1)) / 2 + (b - a - 1);
      init_items[idx] = {c, a, b};
    }
  }

  std::priority_queue<PairItem, std::vector<PairItem>, std::greater<PairItem>> pq(
    init_items.begin(), init_items.end()
  );

  IntegerMatrix merge_mat(m - 1, 2);
  NumericVector height(m - 1);
  double cum_h = 0.0;
  std::vector<std::vector<int>> members(max_nodes);
  for (int j = 0; j < m; ++j) members[j] = {j + 1};

  for (int step = 0; step < m - 1; ++step) {
    PairItem best{0.0, -1, -1};
    while (!pq.empty()) {
      best = pq.top();
      pq.pop();
      if (active[best.a] && active[best.b]) break;
    }
    int a = best.a, b = best.b;
    if (a < 0 || b < 0) break;
    int nw = m + step;
    active[a] = false;
    active[b] = false;
    active[nw] = true;
    hclust_id[nw] = step + 1;

    merge_mat(step, 0) = hclust_id[a];
    merge_mat(step, 1) = hclust_id[b];
    cum_h += best.cost;
    height[step] = cum_h;

    for (int i = 0; i < n; ++i) {
      sy[nw][i] = sy[a][i] + sy[b][i];
      sw[nw][i] = sw[a][i] + sw[b][i];
    }
    members[nw] = members[a];
    members[nw].insert(members[nw].end(), members[b].begin(), members[b].end());

    // Push merge costs from new node to all remaining active nodes
    std::vector<int> act_list;
    act_list.reserve(m);
    for (int u = 0; u < nw; ++u) if (active[u]) act_list.push_back(u);
    std::vector<double> new_costs(act_list.size(), 0.0);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(std::max(1, ncores)) if(act_list.size() > 16)
    #endif
    for (int idx = 0; idx < static_cast<int>(act_list.size()); ++idx) {
      int u = act_list[idx];
      new_costs[idx] = bregman_merge_cost(n, fid, theta, sy[nw].data(), sw[nw].data(), sy[u].data(), sw[u].data());
    }
    for (size_t idx = 0; idx < act_list.size(); ++idx) {
      pq.push({new_costs[idx], act_list[idx], nw});
    }
  }

  IntegerVector ord(m);
  const auto& root_mem = members[max_nodes - 1];
  for (int j = 0; j < m; ++j) ord[j] = root_mem[j];

  return List::create(
    Named("merge") = merge_mat,
    Named("height") = height,
    Named("order") = ord
  );
}

// 4. Exact Profile Deviance & Centroids across candidate cut label matrix (m x n_cuts)
// [[Rcpp::export]]
List cluster_profile_cpp(const NumericMatrix& Y, const NumericVector& W,
                         const NumericVector& size_fac, const IntegerMatrix& labels,
                         int fid, double theta, int ncores) {
  const int n = Y.nrow();
  const int m = Y.ncol();
  const int wlen = W.size();
  const int n_cuts = labels.ncol();
  const double* yp = Y.begin();
  const double* wp = W.begin();
  const double* sp = size_fac.begin();

  NumericVector dev_out(n_cuts);
  IntegerVector df_out(n_cuts);
  NumericMatrix last_centres;

  for (int c = 0; c < n_cuts; ++c) {
    int K = 0;
    for (int j = 0; j < m; ++j) K = std::max(K, labels(j, c));
    NumericMatrix C(n, K);
    std::vector<double> sy(size_t(n) * K, 0.0);
    std::vector<double> sw(size_t(n) * K, 0.0);
    for (int j = 0; j < m; ++j) {
      int g = labels(j, c) - 1;
      if (g < 0 || g >= K) continue;
      const double* yj = yp + size_t(j) * n;
      double sj = sp[j];
      for (int i = 0; i < n; ++i) {
        if (!std::isfinite(yj[i])) continue;
        double wij = get_w(wp, wlen, n, i, j);
        if (wij <= 0.0) continue;
        sy[size_t(g) * n + i] += wij * yj[i];
        sw[size_t(g) * n + i] += (fid == 1) ? (wij * sj) : wij;
      }
    }
    int df_c = 0;
    for (int g = 0; g < K; ++g) {
      for (int i = 0; i < n; ++i) {
        double den = sw[size_t(g) * n + i];
        if (den > 1e-18) {
          C(i, g) = sy[size_t(g) * n + i] / den;
          df_c++;
        } else {
          C(i, g) = 0.0;
        }
      }
    }
    double tot_dev = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:tot_dev) num_threads(std::max(1, ncores))
    #endif
    for (int j = 0; j < m; ++j) {
      int g = labels(j, c) - 1;
      if (g < 0 || g >= K) continue;
      const double* yj = yp + size_t(j) * n;
      double sj = sp[j];
      double dj = 0.0;
      for (int i = 0; i < n; ++i) {
        if (!std::isfinite(yj[i])) continue;
        double wij = get_w(wp, wlen, n, i, j);
        if (wij <= 0.0) continue;
        double mu_ij = (fid == 1) ? (sj * C(i, g)) : C(i, g);
        dj += wij * ac::unit_deviance(fid, yj[i], mu_ij, theta);
      }
      tot_dev += dj;
    }
    dev_out[c] = tot_dev;
    df_out[c] = df_c;
    if (c == n_cuts - 1) last_centres = C;
  }

  return List::create(
    Named("deviance") = dev_out,
    Named("df") = df_out,
    Named("centres") = last_centres
  );
}
