// High-performance C++/BLAS kernels for MEDuSA's Subspace-Debiased Adaptive-POET
// and Multi-Lag / LTZ-Gated Dynamic Covariance-Regression Engine (`R/poet_covreg.R`):
//   1. Sparse CSR readout & prewhitening operators (`poet_sparse_rows_mult_cpp()`,
//      `poet_csr_transpose_mult_cpp()`, `poet_tr_MM_factored_cpp()`).
//   2. Adaptive factored (`LeftStratumCache` + 192 MiB `RightStratumCache`, idempotent
//      diagonal `M_A^2 = M_A` fast path) vs. 2D-tiled dense BLAS (`DenseStratumOps`,
//      boustrophedon tile order, 384 MiB cross-band LRU cache, L2-bounded high-lag
//      strip buffers, canonical `(min, max)` symmetry) pair-design & streaming exact
//      refit engines (`poet_build_pair_designs_batch_cpp()`, `poet_fit_exact_nonhac_cpp()`).
//   3. Blocked BLAS cross-product contraction (`poet_build_Xty_bulk_cpp()`) and
//      vectorized pair screening (`poet_fit_pair_batch_cpp()`).
//   4. Stage E trial covariance assembly (`poet_stage_e_component_svec_cpp()`,
//      `poet_build_trial_Ci_cpp()`): 1e-14 row-space compression (`dsyrk` +
//      Rayleigh-bounded positive-range MRRR `dsyevr` skipping exact zeros),
//      symmetric half-lag contractions, and split non-zero upper-triangular `dsyrk`.
//   5. Certified Block-PAF factor extraction (`extract_psd_factors_inplace()`,
//      `poet_extract_psd_factors_cpp()`): Kronecker-preserving within-parcel lag
//      correlation cap (`0.9998` within parcel vs. `0.98` cross-parcel with
//      `n_lags x n_lags` Cholesky/PSD block guards) plus a 3-tier indefinite repair
//      for `q_m > 512` (Tier 1 spike-deflated Block-Krylov certified by `arma::chol`,
//      Tier 2 strictly-negative `(vl, -2e-5]` MRRR `dsyevr` skipping zero-bulk modes,
//      Tier 3 `poet_safe_eig_sym()` `dsyev` fallback). Strictly single-threaded and
//      free of LAPACK divide-and-conquer (`dgesdd` / `dsyevd`).

#include "medusa.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#if !defined(ARMA_BLAS_CAPITALS)
  #define medusa_dsyevr dsyevr
#else
  #define medusa_dsyevr DSYEVR
#endif

extern "C" {
#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
  void arma_fortran(medusa_dsyevr)(
      const char* jobz, const char* range, const char* uplo,
      const arma::blas_int* n, double* a, const arma::blas_int* lda,
      const double* vl, const double* vu,
      const arma::blas_int* il, const arma::blas_int* iu,
      const double* abstol, arma::blas_int* m, double* w,
      double* z, const arma::blas_int* ldz, arma::blas_int* isuppz,
      double* work, const arma::blas_int* lwork,
      arma::blas_int* iwork, const arma::blas_int* liwork,
      arma::blas_int* info,
      arma::blas_len jobz_len, arma::blas_len range_len, arma::blas_len uplo_len);
#else
  void arma_fortran(medusa_dsyevr)(
      const char* jobz, const char* range, const char* uplo,
      const arma::blas_int* n, double* a, const arma::blas_int* lda,
      const double* vl, const double* vu,
      const arma::blas_int* il, const arma::blas_int* iu,
      const double* abstol, arma::blas_int* m, double* w,
      double* z, const arma::blas_int* ldz, arma::blas_int* isuppz,
      double* work, const arma::blas_int* lwork,
      arma::blas_int* iwork, const arma::blas_int* liwork,
      arma::blas_int* info);
#endif
}

namespace {

struct CsrMat {
  arma::uword n_rows = 0;
  arma::uword n_cols = 0;
  std::vector<int> row_ptr;
  std::vector<int> col_idx;
  std::vector<double> val;
};

inline CsrMat parse_csr_components(
    const Rcpp::IntegerVector& row_ptr_r,
    const Rcpp::IntegerVector& col_idx_r,
    const Rcpp::NumericVector& val_r,
    arma::uword n_rows,
    arma::uword n_cols
) {
  CsrMat out;
  out.n_rows = n_rows;
  out.n_cols = n_cols;
  out.row_ptr.assign(row_ptr_r.begin(), row_ptr_r.end());
  out.col_idx.assign(col_idx_r.begin(), col_idx_r.end());
  out.val.assign(val_r.begin(), val_r.end());
  if (out.row_ptr.size() < n_rows + 1) {
    out.row_ptr.resize(n_rows + 1, static_cast<int>(out.val.size()));
  }
  return out;
}

inline void csr_mult_dense_into(const CsrMat& W, const arma::mat& X, arma::mat& out) {
  out.zeros(W.n_rows, X.n_cols);
  if (W.n_rows == 0 || X.n_cols == 0 || W.val.empty()) return;
  for (arma::uword c = 0; c < X.n_cols; ++c) {
    const double* __restrict__ xc = X.colptr(c);
    double* __restrict__ yc = out.colptr(c);
    for (arma::uword i = 0; i < W.n_rows; ++i) {
      double acc = 0.0;
      const int p_end = W.row_ptr[i + 1];
      for (int p = W.row_ptr[i]; p < p_end; ++p) {
        acc += W.val[p] * xc[W.col_idx[p]];
      }
      yc[i] = acc;
    }
  }
}

inline arma::mat csr_trans_mult_dense(const CsrMat& W, const arma::mat& X) {
  arma::mat out(W.n_cols, X.n_cols, arma::fill::zeros);
  if (W.n_rows == 0 || W.n_cols == 0 || X.n_cols == 0 || W.val.empty()) return out;
  const arma::uword r_lim = std::min(W.n_rows, X.n_rows);
  for (arma::uword c = 0; c < X.n_cols; ++c) {
    const double* xc = X.colptr(c);
    double* yc = out.colptr(c);
    for (arma::uword i = 0; i < r_lim; ++i) {
      const double xi = xc[i];
      if (xi == 0.0) continue;
      const int p_end = W.row_ptr[i + 1];
      for (int p = W.row_ptr[i]; p < p_end; ++p) {
        yc[W.col_idx[p]] += W.val[p] * xi;
      }
    }
  }
  return out;
}

inline void accum_csr_f_csr_entry(
    const CsrMat& W_A,
    const CsrMat& W_B,
    arma::uword i1,
    arma::uword i2,
    double weight,
    arma::uword obs_row,
    arma::uword col_obs_base,
    const std::vector<arma::uword>& act_j,
    const arma::mat& f_dyn_obs,
    arma::mat& X_out
) {
  if (i1 >= W_A.n_rows || i2 >= W_B.n_rows) return;
  int pa = W_A.row_ptr[i1];
  const int pa_end = W_A.row_ptr[i1 + 1];
  int pb = W_B.row_ptr[i2];
  const int pb_end = W_B.row_ptr[i2 + 1];
  if (pa >= pa_end || pb >= pb_end) return;
  if (W_A.col_idx[pa_end - 1] < W_B.col_idx[pb] ||
      W_B.col_idx[pb_end - 1] < W_A.col_idx[pa]) {
    return;
  }
  const arma::uword nj = act_j.size();
  while (pa < pa_end && pb < pb_end) {
    const int ca = W_A.col_idx[pa];
    const int cb = W_B.col_idx[pb];
    if (ca == cb) {
      const double prod = weight * W_A.val[pa] * W_B.val[pb];
      const arma::uword t = static_cast<arma::uword>(ca);
      for (arma::uword jj = 0; jj < nj; ++jj) {
        const arma::uword j = act_j[jj];
        X_out(obs_row, col_obs_base + j) += prod * f_dyn_obs(t, j);
      }
      ++pa;
      ++pb;
    } else if (ca < cb) {
      ++pa;
    } else {
      ++pb;
    }
  }
}

inline arma::mat mat_from_raw(const double* ptr, arma::uword nr, arma::uword nc) {
  if (ptr == nullptr || nr == 0 || nc == 0) {
    return arma::mat(nr, nc, arma::fill::zeros);
  }
  return arma::mat(ptr, nr, nc);
}

struct CompactStratumFac {
  arma::uword m = 0;
  Rcpp::NumericMatrix q_keep;
  const double* q_ptr = nullptr;
  arma::uword r_q = 0;
  CsrMat W_b;
  arma::mat VH_Q;
  bool has_woodbury = false;
  Rcpp::NumericMatrix u_we_keep;
  Rcpp::NumericMatrix mu_we_keep;
  Rcpp::NumericMatrix p_we_keep;
  const double* u_we_ptr = nullptr;
  const double* mu_we_ptr = nullptr;
  const double* p_we_ptr = nullptr;
  arma::uword k_w = 0;
  arma::vec fac_we;
};

struct StratumFactors {
  arma::uword m = 0;
  arma::mat Q;
  arma::mat UG;
  arma::mat VG;
  arma::mat UH;
  arma::mat VH;
  CsrMat W_b;
  bool has_woodbury = false;
};

inline CompactStratumFac parse_compact_stratum_factors(const Rcpp::List& fac_r) {
  CompactStratumFac cf;
  cf.m = static_cast<arma::uword>(std::max(0, Rcpp::as<int>(fac_r["m"])));
  cf.q_keep = Rcpp::as<Rcpp::NumericMatrix>(fac_r["Q"]);
  cf.r_q = static_cast<arma::uword>(std::max(0, cf.q_keep.ncol()));
  if (cf.m > 0 && cf.r_q > 0) {
    if (static_cast<arma::uword>(cf.q_keep.nrow()) < cf.m) {
      Rcpp::stop("CompactStratumFac Q row dimension is smaller than m");
    }
    cf.q_ptr = cf.q_keep.begin();
  }

  cf.W_b = parse_csr_components(
    Rcpp::as<Rcpp::IntegerVector>(fac_r["W_row_ptr"]),
    Rcpp::as<Rcpp::IntegerVector>(fac_r["W_col_idx"]),
    Rcpp::as<Rcpp::NumericVector>(fac_r["W_val"]),
    cf.m, cf.m
  );

  if (fac_r.containsElementNamed("VH_Q") && !Rf_isNull(fac_r["VH_Q"])) {
    Rcpp::NumericMatrix vh_nm = Rcpp::as<Rcpp::NumericMatrix>(fac_r["VH_Q"]);
    cf.VH_Q = mat_from_raw(vh_nm.begin(),
                           static_cast<arma::uword>(std::max(0, vh_nm.nrow())),
                           static_cast<arma::uword>(std::max(0, vh_nm.ncol())));
  } else if (cf.r_q > 0 && cf.q_ptr != nullptr) {
    const arma::mat Q_view(const_cast<double*>(cf.q_ptr), cf.m, cf.r_q, false, true);
    cf.VH_Q = csr_trans_mult_dense(cf.W_b, Q_view);
  } else {
    cf.VH_Q.zeros(cf.m, 0);
  }

  cf.has_woodbury = fac_r.containsElementNamed("has_woodbury") &&
                    Rcpp::as<bool>(fac_r["has_woodbury"]);
  if (cf.has_woodbury) {
    cf.u_we_keep = Rcpp::as<Rcpp::NumericMatrix>(fac_r["u_we"]);
    cf.mu_we_keep = Rcpp::as<Rcpp::NumericMatrix>(fac_r["MU_we"]);
    cf.p_we_keep = Rcpp::as<Rcpp::NumericMatrix>(fac_r["P_we"]);
    cf.k_w = static_cast<arma::uword>(std::max(0, cf.u_we_keep.ncol()));
    if (cf.m > 0 && cf.k_w > 0) {
      if (static_cast<arma::uword>(cf.u_we_keep.nrow()) < cf.m ||
          static_cast<arma::uword>(cf.mu_we_keep.nrow()) < cf.m ||
          static_cast<arma::uword>(cf.p_we_keep.nrow()) < cf.m ||
          static_cast<arma::uword>(cf.mu_we_keep.ncol()) < cf.k_w ||
          static_cast<arma::uword>(cf.p_we_keep.ncol()) < cf.k_w) {
        Rcpp::stop("CompactStratumFac Woodbury factor dimensions are inconsistent");
      }
      cf.u_we_ptr = cf.u_we_keep.begin();
      cf.mu_we_ptr = cf.mu_we_keep.begin();
      cf.p_we_ptr = cf.p_we_keep.begin();
    }
    cf.fac_we = Rcpp::as<arma::vec>(fac_r["fac_we"]);
  }
  return cf;
}

inline StratumFactors expand_stratum_factors(const CompactStratumFac& cf) {
  StratumFactors sf;
  sf.m = cf.m;
  sf.Q = mat_from_raw(cf.q_ptr, cf.m, cf.r_q);
  sf.W_b = cf.W_b;
  sf.has_woodbury = cf.has_woodbury;
  if (cf.has_woodbury) {
    const arma::uword r_q = cf.r_q;
    const arma::uword k_w = cf.k_w;

    sf.UG.zeros(cf.m, r_q + k_w);
    sf.VG.zeros(cf.m, r_q + k_w);
    sf.UH.zeros(cf.m, r_q + k_w);
    sf.VH.zeros(cf.m, r_q + k_w);
    if (r_q > 0) {
      sf.UG.cols(0, r_q - 1) = sf.Q;
      sf.VG.cols(0, r_q - 1) = sf.Q;
      sf.UH.cols(0, r_q - 1) = sf.Q;
      sf.VH.cols(0, r_q - 1) = cf.VH_Q;
    }
    if (k_w > 0 && cf.u_we_ptr != nullptr && cf.mu_we_ptr != nullptr && cf.p_we_ptr != nullptr) {
      const arma::mat u_we_v(const_cast<double*>(cf.u_we_ptr), cf.m, k_w, false, true);
      const arma::mat mu_we_v(const_cast<double*>(cf.mu_we_ptr), cf.m, k_w, false, true);
      const arma::mat p_we_v(const_cast<double*>(cf.p_we_ptr), cf.m, k_w, false, true);
      arma::mat neg_MU_scaled = -mu_we_v;
      neg_MU_scaled.each_row() %= cf.fac_we.t();
      sf.UG.cols(r_q, r_q + k_w - 1) = neg_MU_scaled;
      sf.VG.cols(r_q, r_q + k_w - 1) = u_we_v;
      sf.UH.cols(r_q, r_q + k_w - 1) = -mu_we_v;
      sf.VH.cols(r_q, r_q + k_w - 1) = p_we_v;
    }
  } else {
    sf.VH = cf.VH_Q;
  }
  return sf;
}

inline StratumFactors parse_stratum_factors(const Rcpp::List& fac_r) {
  const CompactStratumFac cf = parse_compact_stratum_factors(fac_r);
  return expand_stratum_factors(cf);
}

struct LagSpan {
  arma::uword s0;
  arma::uword s1;
  arma::uword len;
};

inline std::vector<std::vector<LagSpan>> build_lag_spans(
    const std::vector<arma::umat>& lag_pairs0,
    arma::uword m,
    bool skip_diag = false
) {
  std::vector<std::vector<LagSpan>> out(lag_pairs0.size());
  for (std::size_t d = 0; d < lag_pairs0.size(); ++d) {
    const arma::umat& pd = lag_pairs0[d];
    const arma::uword n_p = pd.n_rows;
    if (n_p == 0) continue;
    const arma::uword* p0 = pd.colptr(0);
    const arma::uword* p1 = pd.colptr(1);
    std::vector<std::pair<arma::uword, arma::uword>> pts;
    pts.reserve(n_p);
    for (arma::uword r = 0; r < n_p; ++r) {
      const arma::uword i0 = p0[r];
      const arma::uword i1 = p1[r];
      if (i0 < m && i1 < m && (!skip_diag || i0 != i1)) {
        pts.emplace_back(i0, i1);
      }
    }
    if (pts.empty()) continue;
    std::sort(pts.begin(), pts.end(), [](const std::pair<arma::uword, arma::uword>& a,
                                         const std::pair<arma::uword, arma::uword>& b) {
      const long long da = static_cast<long long>(a.first) - static_cast<long long>(a.second);
      const long long db = static_cast<long long>(b.first) - static_cast<long long>(b.second);
      if (da != db) return da < db;
      if (a.first != b.first) return a.first < b.first;
      return a.second < b.second;
    });
    std::vector<LagSpan>& sp = out[d];
    LagSpan cur{pts[0].first, pts[0].second, 1};
    for (std::size_t r = 1; r < pts.size(); ++r) {
      if (pts[r].first == cur.s0 + cur.len && pts[r].second == cur.s1 + cur.len) {
        ++cur.len;
      } else {
        sp.push_back(cur);
        cur = LagSpan{pts[r].first, pts[r].second, 1};
      }
    }
    sp.push_back(cur);
  }
  return out;
}

inline arma::mat build_Jt_U_single_spans(
    const arma::mat& U,
    const std::vector<LagSpan>& spans_d,
    arma::uword m
) {
  arma::mat Jt_U(m, U.n_cols, arma::fill::zeros);
  if (U.n_cols == 0 || spans_d.empty()) return Jt_U;
  for (arma::uword c = 0; c < U.n_cols; ++c) {
    const double* src = U.colptr(c);
    double* dst = Jt_U.colptr(c);
    for (std::size_t s = 0; s < spans_d.size(); ++s) {
      const double* sp_src = src + spans_d[s].s0;
      double* sp_dst = dst + spans_d[s].s1;
      const arma::uword len = spans_d[s].len;
      for (arma::uword k = 0; k < len; ++k) {
        sp_dst[k] += sp_src[k];
      }
    }
  }
  return Jt_U;
}

inline void fill_J_V_single_spans_into(
    const arma::mat& V,
    const std::vector<LagSpan>& spans_d,
    arma::uword m,
    arma::mat& J_V
) {
  J_V.zeros(m, V.n_cols);
  if (V.n_cols == 0 || spans_d.empty()) return;
  for (arma::uword c = 0; c < V.n_cols; ++c) {
    const double* __restrict__ src = V.colptr(c);
    double* __restrict__ dst = J_V.colptr(c);
    for (std::size_t s = 0; s < spans_d.size(); ++s) {
      const double* __restrict__ sp_src = src + spans_d[s].s1;
      double* __restrict__ sp_dst = dst + spans_d[s].s0;
      const arma::uword len = spans_d[s].len;
      for (arma::uword k = 0; k < len; ++k) {
        sp_dst[k] += sp_src[k];
      }
    }
  }
}

inline std::vector<arma::mat> build_Jt_U_list_spans(
    const arma::mat& U,
    const std::vector<std::vector<LagSpan>>& lag_spans,
    arma::uword m,
    arma::uword L_max
) {
  std::vector<arma::mat> out(L_max);
  for (arma::uword d = 1; d <= L_max; ++d) {
    if ((d - 1) < lag_spans.size()) {
      out[d - 1] = build_Jt_U_single_spans(U, lag_spans[d - 1], m);
    } else {
      out[d - 1].zeros(m, U.n_cols);
    }
  }
  return out;
}

inline void fill_J_V_list_spans_into(
    const arma::mat& V,
    const std::vector<std::vector<LagSpan>>& lag_spans,
    arma::uword m,
    arma::uword L_max,
    std::vector<arma::mat>& out
) {
  if (out.size() != L_max) out.resize(L_max);
  for (arma::uword d = 1; d <= L_max; ++d) {
    if ((d - 1) < lag_spans.size()) {
      fill_J_V_single_spans_into(V, lag_spans[d - 1], m, out[d - 1]);
    } else {
      out[d - 1].zeros(m, V.n_cols);
    }
  }
}

// Subtracts extract_obs_vec(X * Y^T) into col_ptr using precomputed J_{d'}^T X (when mode_JtX = true)
// or J_{d'} Y (when mode_JtX = false) for d' = 2..L_max.
inline void subtract_uv_obs(
    double* __restrict__ col_ptr,
    const arma::mat& X,
    const arma::mat& Y,
    const std::vector<arma::mat>& J_cache,
    bool cache_is_JtX,
    const arma::uvec& adj_idx0,
    const std::vector<arma::umat>& lag_pairs0,
    arma::uword m,
    arma::uword L_max,
    bool adj_is_contig = false
) {
  const arma::uword k = X.n_cols;
  if (k == 0 || Y.n_cols != k || m == 0) return;

  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  const arma::uword n_adj = adj_idx0.n_elem;

  if (adj_is_contig) {
    double* __restrict__ c_adj = col_ptr + m;
    for (arma::uword c = 0; c < k; ++c) {
      const double* __restrict__ xc = X.colptr(c);
      const double* __restrict__ yc = Y.colptr(c);
      for (arma::uword i = 0; i < m; ++i) {
        col_ptr[i] -= xc[i] * yc[i];
      }
      for (arma::uword i = 0; i + 1 < m; ++i) {
        c_adj[i] -= (xc[i + 1] * yc[i] + xc[i] * yc[i + 1]) * inv_sqrt2;
      }
    }
  } else {
    for (arma::uword c = 0; c < k; ++c) {
      const double* __restrict__ xc = X.colptr(c);
      const double* __restrict__ yc = Y.colptr(c);
      for (arma::uword i = 0; i < m; ++i) {
        col_ptr[i] -= xc[i] * yc[i];
      }
      for (arma::uword idx = 0; idx < n_adj; ++idx) {
        const arma::uword i0 = adj_idx0(idx);
        if (i0 + 1 < m) {
          col_ptr[m + i0] -= (xc[i0 + 1] * yc[i0] + xc[i0] * yc[i0 + 1]) * inv_sqrt2;
        }
      }
    }
  }

  if (L_max >= 2) {
    for (arma::uword dp = 2; dp <= L_max; ++dp) {
      const arma::umat& pd = lag_pairs0[dp - 1];
      const double N_d = 0.5 * static_cast<double>(pd.n_rows);
      if (N_d > 0.0) {
        const double acc = cache_is_JtX
          ? arma::dot(J_cache[dp - 1], Y)
          : arma::dot(X, J_cache[dp - 1]);
        col_ptr[2 * m - 1 + (dp - 2)] -= acc / std::sqrt(2.0 * N_d);
      }
    }
  }
}

// Selective extraction of extract_obs_vec(A * B_right) from A^T (m x m) and B_right (m x m)
// without forming the m x m product matrix C = A * B_right.
inline arma::vec extract_prod_obs_selective(
    const arma::mat& A_t,
    const arma::mat& B_right,
    const arma::uvec& adj_idx0,
    const std::vector<arma::umat>& lag_pairs0,
    arma::uword L_max
) {
  const arma::uword m = A_t.n_cols;
  if (m == 0) return arma::vec();
  const arma::uword n_hi = (L_max >= 2) ? (L_max - 1) : 0;
  const arma::uword n_obs = 2 * m - 1 + n_hi;
  arma::vec out(n_obs, arma::fill::zeros);

  auto dot_col = [m](const double* p1, const double* p2) -> double {
    double s = 0.0;
    for (arma::uword k = 0; k < m; ++k) s += p1[k] * p2[k];
    return s;
  };

  for (arma::uword i = 0; i < m; ++i) {
    out(i) = dot_col(A_t.colptr(i), B_right.colptr(i));
  }

  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  for (arma::uword k = 0; k < adj_idx0.n_elem; ++k) {
    const arma::uword i0 = adj_idx0(k);
    if (i0 + 1 < m) {
      const double c_10 = dot_col(A_t.colptr(i0 + 1), B_right.colptr(i0));
      const double c_01 = dot_col(A_t.colptr(i0), B_right.colptr(i0 + 1));
      out(m + i0) = (c_10 + c_01) * inv_sqrt2;
    }
  }

  if (L_max >= 2) {
    for (arma::uword d = 2; d <= L_max; ++d) {
      const arma::umat& pd = lag_pairs0[d - 1];
      const double N_d = 0.5 * static_cast<double>(pd.n_rows);
      if (N_d > 0.0) {
        double acc = 0.0;
        for (arma::uword r = 0; r < pd.n_rows; ++r) {
          const arma::uword i1 = pd(r, 0);
          const arma::uword i2 = pd(r, 1);
          if (i1 < m && i2 < m) {
            acc += dot_col(A_t.colptr(i1), B_right.colptr(i2));
          }
        }
        out(2 * m - 1 + (d - 2)) = acc / std::sqrt(2.0 * N_d);
      }
    }
  }
  return out;
}

// Selective extraction of extract_obs_vec(A * diag(fk) * B^T) from A^T (m x m), B^T (m x m), and fk (m).
inline arma::vec extract_weighted_obs_selective(
    const arma::mat& A_t,
    const arma::mat& B_t,
    const arma::vec& fk,
    const arma::uvec& adj_idx0,
    const std::vector<arma::umat>& lag_pairs0,
    arma::uword L_max
) {
  const arma::uword m = A_t.n_cols;
  if (m == 0) return arma::vec();
  const arma::uword n_hi = (L_max >= 2) ? (L_max - 1) : 0;
  const arma::uword n_obs = 2 * m - 1 + n_hi;
  arma::vec out(n_obs, arma::fill::zeros);
  const double* fp = fk.memptr();

  auto wdot_col = [m, fp](const double* p1, const double* p2) -> double {
    double s = 0.0;
    for (arma::uword k = 0; k < m; ++k) s += p1[k] * fp[k] * p2[k];
    return s;
  };

  for (arma::uword i = 0; i < m; ++i) {
    out(i) = wdot_col(A_t.colptr(i), B_t.colptr(i));
  }

  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  for (arma::uword k = 0; k < adj_idx0.n_elem; ++k) {
    const arma::uword i0 = adj_idx0(k);
    if (i0 + 1 < m) {
      const double c_10 = wdot_col(A_t.colptr(i0 + 1), B_t.colptr(i0));
      const double c_01 = wdot_col(A_t.colptr(i0), B_t.colptr(i0 + 1));
      out(m + i0) = (c_10 + c_01) * inv_sqrt2;
    }
  }

  if (L_max >= 2) {
    for (arma::uword d = 2; d <= L_max; ++d) {
      const arma::umat& pd = lag_pairs0[d - 1];
      const double N_d = 0.5 * static_cast<double>(pd.n_rows);
      if (N_d > 0.0) {
        double acc = 0.0;
        for (arma::uword r = 0; r < pd.n_rows; ++r) {
          const arma::uword i1 = pd(r, 0);
          const arma::uword i2 = pd(r, 1);
          if (i1 < m && i2 < m) {
            acc += wdot_col(A_t.colptr(i1), B_t.colptr(i2));
          }
        }
        out(2 * m - 1 + (d - 2)) = acc / std::sqrt(2.0 * N_d);
      }
    }
  }
  return out;
}

inline arma::vec extract_y_vec_impl(
    const double* eg,
    const double* eh,
    const arma::uword m,
    const arma::uvec& adj_idx0,
    const std::vector<arma::umat>& lag_pairs0,
    const arma::uword L_max
) {
  if (m == 0) return arma::vec();
  const arma::uword n_hi = (L_max >= 2) ? (L_max - 1) : 0;
  const arma::uword n_obs = 2 * m - 1 + n_hi;
  arma::vec out(n_obs, arma::fill::zeros);

  for (arma::uword i = 0; i < m; ++i) {
    out(i) = eg[i] * eh[i];
  }

  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  for (arma::uword k = 0; k < adj_idx0.n_elem; ++k) {
    const arma::uword i0 = adj_idx0(k);
    if (i0 + 1 < m) {
      out(m + i0) = (eg[i0 + 1] * eh[i0] + eg[i0] * eh[i0 + 1]) * inv_sqrt2;
    }
  }

  if (L_max >= 2) {
    for (arma::uword d = 2; d <= L_max; ++d) {
      const arma::umat& pd = lag_pairs0[d - 1];
      const double N_d = 0.5 * static_cast<double>(pd.n_rows);
      if (N_d > 0.0) {
        double acc = 0.0;
        for (arma::uword r = 0; r < pd.n_rows; ++r) {
          const arma::uword i1 = pd(r, 0);
          const arma::uword i2 = pd(r, 1);
          if (i1 < m && i2 < m) {
            acc += eg[i1] * eh[i2];
          }
        }
        out(2 * m - 1 + (d - 2)) = acc / std::sqrt(2.0 * N_d);
      }
    }
  }

  return out;
}

inline arma::uvec to_zero_based_uvec(const Rcpp::IntegerVector& iv) {
  arma::uvec out(iv.size());
  for (R_xlen_t i = 0; i < iv.size(); ++i) {
    out(static_cast<arma::uword>(i)) = static_cast<arma::uword>(std::max(1, iv[i]) - 1);
  }
  return out;
}

inline std::vector<arma::umat> to_zero_based_lag_pairs(const Rcpp::List& lag_pairs_r, arma::uword L_max) {
  std::vector<arma::umat> out(L_max);
  for (arma::uword d = 0; d < L_max; ++d) {
    if (static_cast<R_xlen_t>(d) < lag_pairs_r.size() && !Rf_isNull(lag_pairs_r[d])) {
      Rcpp::IntegerMatrix pm = Rcpp::as<Rcpp::IntegerMatrix>(lag_pairs_r[d]);
      arma::umat um(static_cast<arma::uword>(pm.nrow()), 2);
      for (int r = 0; r < pm.nrow(); ++r) {
        um(static_cast<arma::uword>(r), 0) = static_cast<arma::uword>(std::max(1, pm(r, 0)) - 1);
        um(static_cast<arma::uword>(r), 1) = static_cast<arma::uword>(std::max(1, pm(r, 1)) - 1);
      }
      out[d] = std::move(um);
    } else {
      out[d] = arma::umat(0, 2);
    }
  }
  return out;
}

inline void symmetrize_inplace(arma::mat& M) {
  const arma::uword n = M.n_rows;
  for (arma::uword j = 0; j < n; ++j) {
    double* cj = M.colptr(j);
    if (!std::isfinite(cj[j])) cj[j] = 0.0;
    for (arma::uword i = j + 1; i < n; ++i) {
      double a = cj[i];
      double b = M(j, i);
      if (!std::isfinite(a)) a = 0.0;
      if (!std::isfinite(b)) b = 0.0;
      const double avg = 0.5 * (a + b);
      cj[i] = avg;
      M(j, i) = avg;
    }
  }
}

// Symmetric eigendecomposition using LAPACK QR-iteration ("std" -> dsyev) rather
// than divide-and-conquer ("dc" -> dsyevd / dlaed2), and guaranteeing n x n
// output dimensions even on pathological inputs so callers never index 0 x 0
// matrices under ARMA_NO_DEBUG.
inline bool poet_safe_eig_sym(arma::vec& eigval, arma::mat& eigvec, const arma::mat& X) {
  const arma::uword n = X.n_rows;
  if (n == 0 || X.n_cols != n) {
    eigval.reset();
    eigvec.reset();
    return false;
  }
  arma::mat X_clean = X;
  symmetrize_inplace(X_clean);
  if (arma::eig_sym(eigval, eigvec, X_clean, "std") &&
      eigval.n_elem == n && eigvec.n_rows == n && eigvec.n_cols == n) {
    return true;
  }
  arma::vec d = X_clean.diag();
  arma::uvec ord = arma::sort_index(d, "ascend");
  eigval = d.elem(ord);
  eigvec.zeros(n, n);
  for (arma::uword j = 0; j < n; ++j) {
    eigvec(ord(j), j) = 1.0;
  }
  return false;
}

inline void blas_syrk_upper(
    char trans,
    arma::uword n,
    arma::uword k,
    double alpha,
    const double* a_ptr,
    arma::uword lda,
    double beta,
    double* c_ptr,
    arma::uword ldc
) {
  if (n == 0) return;
  if (k == 0 || alpha == 0.0) {
    if (beta == 0.0) {
      for (arma::uword j = 0; j < n; ++j) {
        std::memset(c_ptr + j * ldc, 0, static_cast<std::size_t>(j + 1) * sizeof(double));
      }
    } else if (beta != 1.0) {
      for (arma::uword j = 0; j < n; ++j) {
        double* col = c_ptr + j * ldc;
        for (arma::uword i = 0; i <= j; ++i) col[i] *= beta;
      }
    }
    return;
  }
  const char uplo = 'U';
  const arma::blas_int n_b = static_cast<arma::blas_int>(n);
  const arma::blas_int k_b = static_cast<arma::blas_int>(k);
  const arma::blas_int lda_b = static_cast<arma::blas_int>(std::max<arma::uword>(1, lda));
  const arma::blas_int ldc_b = static_cast<arma::blas_int>(std::max<arma::uword>(1, ldc));
  arma::blas::syrk<double>(&uplo, &trans, &n_b, &k_b, &alpha, a_ptr, &lda_b, &beta, c_ptr, &ldc_b);
}

inline void mirror_upper_to_lower_inplace(arma::mat& M) {
  const arma::uword n = M.n_rows;
  for (arma::uword j = 0; j < n; ++j) {
    const double* cj = M.colptr(j);
    for (arma::uword i = 0; i < j; ++i) {
      M(j, i) = cj[i];
    }
  }
}

// Symmetric eigendecomposition via LAPACK MRRR (dsyevr, never divide-and-conquer dsyevd/dlaed2).
// Supports either full spectrum ('A') or upper-bounded interval (vl, vu] ('V') for fast negative-tail repair.
inline bool lapack_syevr_impl(
    arma::vec& eigval,
    arma::mat& eigvec,
    const arma::mat& X,
    bool range_val,
    double vl,
    double vu
) {
  const arma::uword n = X.n_rows;
  if (n == 0 || X.n_cols != n || !X.is_finite()) return false;
  arma::mat A = X;
  const char jobz = 'V';
  const char range = range_val ? 'V' : 'A';
  const char uplo = 'U';
  const arma::blas_int n_l = static_cast<arma::blas_int>(n);
  const arma::blas_int lda = n_l;
  const arma::blas_int il = 1, iu = n_l;
  const double abstol = 0.0;
  arma::blas_int m_found = 0;
  arma::vec w_buf(n);
  arma::mat z_buf(n, n);
  std::vector<arma::blas_int> isuppz(static_cast<std::size_t>(2 * std::max<arma::uword>(1, n)));
  double work_q = 0.0;
  arma::blas_int iwork_q = 0;
  arma::blas_int lwork = -1, liwork = -1, info = 0;

#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
  arma_fortran(medusa_dsyevr)(&jobz, &range, &uplo, &n_l, A.memptr(), &lda,
                              &vl, &vu, &il, &iu, &abstol, &m_found, w_buf.memptr(),
                              z_buf.memptr(), &n_l, isuppz.data(),
                              &work_q, &lwork, &iwork_q, &liwork, &info, 1, 1, 1);
#else
  arma_fortran(medusa_dsyevr)(&jobz, &range, &uplo, &n_l, A.memptr(), &lda,
                              &vl, &vu, &il, &iu, &abstol, &m_found, w_buf.memptr(),
                              z_buf.memptr(), &n_l, isuppz.data(),
                              &work_q, &lwork, &iwork_q, &liwork, &info);
#endif
  if (info != 0) return false;
  lwork = std::max<arma::blas_int>(static_cast<arma::blas_int>(26 * n), static_cast<arma::blas_int>(work_q) + 1);
  liwork = std::max<arma::blas_int>(static_cast<arma::blas_int>(10 * n), iwork_q + 1);
  std::vector<double> work(static_cast<std::size_t>(lwork));
  std::vector<arma::blas_int> iwork(static_cast<std::size_t>(liwork));

#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
  arma_fortran(medusa_dsyevr)(&jobz, &range, &uplo, &n_l, A.memptr(), &lda,
                              &vl, &vu, &il, &iu, &abstol, &m_found, w_buf.memptr(),
                              z_buf.memptr(), &n_l, isuppz.data(),
                              work.data(), &lwork, iwork.data(), &liwork, &info, 1, 1, 1);
#else
  arma_fortran(medusa_dsyevr)(&jobz, &range, &uplo, &n_l, A.memptr(), &lda,
                              &vl, &vu, &il, &iu, &abstol, &m_found, w_buf.memptr(),
                              z_buf.memptr(), &n_l, isuppz.data(),
                              work.data(), &lwork, iwork.data(), &liwork, &info);
#endif
  if (info != 0 || m_found < 0 || static_cast<arma::uword>(m_found) > n) return false;
  const arma::uword mf = static_cast<arma::uword>(m_found);
  if (!range_val && mf != n) return false;
  eigval = (mf > 0) ? w_buf.head(mf) : arma::vec();
  eigvec = (mf > 0) ? z_buf.cols(0, mf - 1) : arma::mat(n, 0);
  return eigval.is_finite() && eigvec.is_finite();
}

inline arma::mat damped_sym_inv(const arma::mat& A, double ridge) {
  if (A.n_rows == 0 || A.n_cols == 0) {
    return arma::mat(A.n_rows, A.n_cols);
  }
  arma::mat As = A;
  symmetrize_inplace(As);
  const double r_floor = std::max(ridge, 1e-12);
  As.diag() += r_floor;
  arma::mat invA;
  if (arma::inv_sympd(invA, As)) {
    return invA;
  }
  if (arma::solve(invA, As, arma::eye<arma::mat>(As.n_rows, As.n_cols),
                  arma::solve_opts::likely_sympd + arma::solve_opts::no_approx)) {
    return invA;
  }
  arma::vec eg_val;
  arma::mat eg_vec;
  poet_safe_eig_sym(eg_val, eg_vec, As);
  arma::vec inv_ev = 1.0 / arma::clamp(eg_val, r_floor, arma::datum::inf);
  arma::mat V_sc = eg_vec;
  V_sc.each_row() %= inv_ev.t();
  return V_sc * eg_vec.t();
}

inline std::vector<uint64_t> encode_sorted_pair_keys(
    const arma::umat& pd,
    arma::uword m,
    bool skip_diag
) {
  std::vector<uint64_t> keys;
  keys.reserve(pd.n_rows);
  for (arma::uword r = 0; r < pd.n_rows; ++r) {
    const arma::uword i1 = pd(r, 0);
    const arma::uword i2 = pd(r, 1);
    if (i1 < m && i2 < m && (!skip_diag || i1 != i2)) {
      keys.push_back((static_cast<uint64_t>(i1) << 32) | static_cast<uint64_t>(i2));
    }
  }
  std::sort(keys.begin(), keys.end());
  return keys;
}

inline double count_sorted_key_overlap(
    const std::vector<uint64_t>& a,
    const std::vector<uint64_t>& b
) {
  std::size_t ia = 0, ib = 0;
  double cnt = 0.0;
  while (ia < a.size() && ib < b.size()) {
    if (a[ia] == b[ib]) {
      const uint64_t kv = a[ia];
      std::size_t ca = 0, cb = 0;
      while (ia < a.size() && a[ia] == kv) { ++ca; ++ia; }
      while (ib < b.size() && b[ib] == kv) { ++cb; ++ib; }
      cnt += static_cast<double>(ca) * static_cast<double>(cb);
    } else if (a[ia] < b[ib]) {
      ++ia;
    } else {
      ++ib;
    }
  }
  return cnt;
}

} // namespace

// [[Rcpp::export]]
arma::mat poet_csr_transpose_mult_cpp(
    const Rcpp::IntegerVector& row_ptr,
    const Rcpp::IntegerVector& col_idx,
    const Rcpp::NumericVector& val,
    int n_rows,
    int n_cols,
    const arma::mat& X
) {
  const CsrMat W = parse_csr_components(
    row_ptr, col_idx, val,
    static_cast<arma::uword>(std::max(0, n_rows)),
    static_cast<arma::uword>(std::max(0, n_cols))
  );
  return csr_trans_mult_dense(W, X);
}

// [[Rcpp::export]]
arma::mat poet_sparse_rows_mult_cpp(
    const Rcpp::IntegerVector& row_ptr,
    const Rcpp::IntegerVector& col_idx,
    const Rcpp::NumericVector& val,
    int n_rows,
    int n_cols,
    const arma::mat& X
) {
  const CsrMat S = parse_csr_components(
    row_ptr, col_idx, val,
    static_cast<arma::uword>(std::max(0, n_rows)),
    static_cast<arma::uword>(std::max(0, n_cols))
  );
  arma::mat out;
  csr_mult_dense_into(S, X, out);
  return out;
}

// [[Rcpp::export]]
arma::mat poet_tr_MM_factored_cpp(
    const Rcpp::List& Q_list,
    int m_in
) {
  const arma::uword S = static_cast<arma::uword>(Q_list.size());
  const arma::uword m = static_cast<arma::uword>(std::max(0, m_in));
  arma::mat tr_MM(S, S, arma::fill::zeros);
  if (S == 0 || m == 0) return tr_MM;

  std::vector<arma::mat> Q_vec(S);
  arma::uword max_r = 0;
  for (arma::uword s = 0; s < S; ++s) {
    Rcpp::NumericMatrix qm = Rcpp::as<Rcpp::NumericMatrix>(Q_list[s]);
    Q_vec[s] = arma::mat(qm.begin(), static_cast<arma::uword>(qm.nrow()),
                         static_cast<arma::uword>(qm.ncol()), false, true);
    if (Q_vec[s].n_cols > max_r) max_r = Q_vec[s].n_cols;
  }

  // Fast O(S^2 m r^2) direct trace path when S is small or rank r is small
  if (S <= 8 || (max_r * max_r * 2 <= m)) {
    arma::vec q_norm2(S, arma::fill::zeros);
    for (arma::uword s = 0; s < S; ++s) {
      q_norm2(s) = arma::accu(arma::square(Q_vec[s]));
    }
    for (arma::uword a = 0; a < S; ++a) {
      for (arma::uword b = a; b < S; ++b) {
        double cross_f2 = 0.0;
        if (Q_vec[a].n_cols > 0 && Q_vec[b].n_cols > 0) {
          const arma::mat QtQ = Q_vec[a].t() * Q_vec[b];
          cross_f2 = arma::accu(arma::square(QtQ));
        }
        const double val = static_cast<double>(m) - q_norm2(a) - q_norm2(b) + cross_f2;
        tr_MM(a, b) = val;
        tr_MM(b, a) = val;
      }
    }
    return tr_MM;
  }

  // Blocked upper-triangular BLAS dsyrk path: O(0.5 * m^2 * S^2) with <= ~112 MiB buffer
  const arma::uword row_blk = 32;
  const double sqrt2 = std::sqrt(2.0);
  const arma::uword max_pairs = row_blk * m;
  arma::mat B_chunk(max_pairs, S);

  for (arma::uword i0 = 0; i0 < m; i0 += row_blk) {
    const arma::uword i1 = std::min(m, i0 + row_blk);
    arma::uword n_pairs_blk = 0;
    for (arma::uword r = i0; r < i1; ++r) {
      n_pairs_blk += (m - r);
    }
    arma::subview<double> B_sub = B_chunk.rows(0, n_pairs_blk - 1);

    for (arma::uword s = 0; s < S; ++s) {
      double* col_p = B_sub.colptr(s);
      const arma::mat& Qs = Q_vec[s];
      arma::mat M_rows(i1 - i0, m, arma::fill::zeros);
      if (Qs.n_cols > 0) {
        M_rows = -(Qs.rows(i0, i1 - 1) * Qs.t());
      }
      for (arma::uword r = i0; r < i1; ++r) {
        M_rows(r - i0, r) += 1.0;
      }
      arma::uword cursor = 0;
      for (arma::uword r = i0; r < i1; ++r) {
        const arma::uword rr = r - i0;
        col_p[cursor++] = M_rows(rr, r);
        for (arma::uword c = r + 1; c < m; ++c) {
          col_p[cursor++] = sqrt2 * M_rows(rr, c);
        }
      }
    }
    tr_MM += B_sub.t() * B_sub;
  }

  return 0.5 * (tr_MM + tr_MM.t());
}

// [[Rcpp::export]]
arma::mat poet_build_pair_X_cpp(
    const arma::mat& M_A,
    const arma::mat& M_B,
    const arma::mat& G_A,
    const arma::mat& G_B,
    const arma::mat& H_A,
    const arma::mat& H_B,
    const Rcpp::IntegerVector& adj_idx1,
    const Rcpp::List& lag_pairs,
    const arma::mat& f_dyn,
    int L_max_in
) {
  const arma::uword m = M_A.n_rows;
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword L1 = L_max + 1;
  const arma::uword M_dyn = f_dyn.n_cols;
  const arma::uword B_tot = L1 + 2 * M_dyn;
  if (m == 0) return arma::mat(0, B_tot);
  const arma::uword n_hi = (L_max >= 2) ? (L_max - 1) : 0;
  const arma::uword n_obs = 2 * m - 1 + n_hi;

  const arma::uvec adj_idx0 = to_zero_based_uvec(adj_idx1);
  const std::vector<arma::umat> lag_pairs0 = to_zero_based_lag_pairs(lag_pairs, L_max);

  arma::mat X_out(n_obs, B_tot, arma::fill::zeros);

  const arma::mat M_At = M_A.t();
  X_out.col(0) = extract_prod_obs_selective(M_At, M_B, adj_idx0, lag_pairs0, L_max);

  arma::mat Jd_MB(m, M_B.n_cols);
  for (arma::uword d = 1; d <= L_max; ++d) {
    const arma::umat& pd = lag_pairs0[d - 1];
    Jd_MB.zeros();
    for (arma::uword r = 0; r < pd.n_rows; ++r) {
      const arma::uword i1 = pd(r, 0);
      const arma::uword i2 = pd(r, 1);
      if (i1 != i2 && i1 < m && i2 < M_B.n_rows) {
        Jd_MB.row(i1) += M_B.row(i2);
      }
    }
    X_out.col(d) = extract_prod_obs_selective(M_At, Jd_MB, adj_idx0, lag_pairs0, L_max);
  }

  if (M_dyn > 0) {
    const arma::mat G_At = G_A.t();
    const arma::mat G_Bt = G_B.t();
    const arma::mat H_At = H_A.t();
    const arma::mat H_Bt = H_B.t();
    for (arma::uword j = 0; j < M_dyn; ++j) {
      const arma::vec fk = f_dyn.col(j);
      if (arma::all(fk == 0.0)) continue;
      X_out.col(L1 + j) = extract_weighted_obs_selective(G_At, G_Bt, fk, adj_idx0, lag_pairs0, L_max);
      X_out.col(L1 + M_dyn + j) = extract_weighted_obs_selective(H_At, H_Bt, fk, adj_idx0, lag_pairs0, L_max);
    }
  }

  return X_out;
}

namespace {

struct RunPairDesignCtx {
  arma::uword m = 0;
  arma::uword L_max = 1;
  arma::uword L1 = 2;
  arma::uword M_dyn = 0;
  arma::uword B_tot = 2;
  arma::uword n_obs = 0;
  bool include_mlag = true;
  bool any_pd_diag = false;
  bool adj_is_contig = false;
  bool all_pd_sym = true;

  arma::uvec adj_idx0;
  std::vector<arma::umat> lag_pairs0;
  std::vector<std::vector<LagSpan>> spans_obs;
  std::vector<std::vector<LagSpan>> spans_nodiag;
  std::vector<bool> pd_has_diag;
  std::vector<bool> is_std_lag;
  std::vector<double> wt_hi;

  arma::mat f_dyn_inn;
  arma::mat f_dyn_obs;
  std::vector<arma::uword> act_j_inn;
  std::vector<arma::uword> act_j_obs;
  arma::mat f_inn_act;
  arma::mat f_obs_act;
  std::vector<arma::uword> col_targets_inn;
  std::vector<arma::uword> col_targets_obs;
  bool inn_targets_contig = false;
  bool obs_targets_contig = false;

  arma::vec c0_base;
  arma::mat cd_base;
  arma::mat ci_base;
};

inline RunPairDesignCtx init_run_pair_design_ctx(
    arma::uword m,
    const Rcpp::IntegerVector& adj_idx1,
    const Rcpp::List& lag_pairs,
    const arma::mat& f_dyn_inn_in,
    const arma::mat& f_dyn_obs_in,
    int L_max_in,
    bool include_mlag
) {
  RunPairDesignCtx ctx;
  ctx.m = m;
  ctx.L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  ctx.L1 = ctx.L_max + 1;
  ctx.M_dyn = f_dyn_obs_in.n_cols;
  ctx.B_tot = ctx.L1 + 2 * ctx.M_dyn;
  ctx.include_mlag = include_mlag;
  if (m == 0) return ctx;

  const arma::uword n_hi = (ctx.L_max >= 2) ? (ctx.L_max - 1) : 0;
  ctx.n_obs = 2 * m - 1 + n_hi;
  ctx.adj_idx0 = to_zero_based_uvec(adj_idx1);
  if (m >= 2 && ctx.adj_idx0.n_elem == m - 1) {
    ctx.adj_is_contig = true;
    for (arma::uword k = 0; k < m - 1; ++k) {
      if (ctx.adj_idx0(k) != k) {
        ctx.adj_is_contig = false;
        break;
      }
    }
  }
  ctx.lag_pairs0 = to_zero_based_lag_pairs(lag_pairs, ctx.L_max);
  ctx.spans_obs = build_lag_spans(ctx.lag_pairs0, m, false);
  ctx.pd_has_diag.assign(ctx.L_max, false);
  ctx.is_std_lag.assign(ctx.L_max, false);
  ctx.wt_hi.assign(n_hi, 0.0);
  for (arma::uword d = 1; d <= ctx.L_max; ++d) {
    const arma::umat& pd = ctx.lag_pairs0[d - 1];
    std::vector<uint64_t> fwd_k, rev_k;
    fwd_k.reserve(pd.n_rows);
    rev_k.reserve(pd.n_rows);
    for (arma::uword r = 0; r < pd.n_rows; ++r) {
      const arma::uword i1 = pd(r, 0);
      const arma::uword i2 = pd(r, 1);
      if (i1 < m && i2 < m) {
        if (i1 == i2) {
          ctx.pd_has_diag[d - 1] = true;
          ctx.any_pd_diag = true;
        }
        fwd_k.push_back((static_cast<uint64_t>(i1) << 32) | static_cast<uint64_t>(i2));
        rev_k.push_back((static_cast<uint64_t>(i2) << 32) | static_cast<uint64_t>(i1));
      }
    }
    if (ctx.all_pd_sym) {
      std::sort(fwd_k.begin(), fwd_k.end());
      std::sort(rev_k.begin(), rev_k.end());
      if (fwd_k != rev_k) ctx.all_pd_sym = false;
    }
    if (!ctx.pd_has_diag[d - 1] && m > d &&
        pd.n_rows == 2 * (m - d) && ctx.spans_obs[d - 1].size() == 2) {
      const LagSpan& sp0 = ctx.spans_obs[d - 1][0];
      const LagSpan& sp1 = ctx.spans_obs[d - 1][1];
      if (sp0.s0 == 0 && sp0.s1 == d && sp0.len == m - d &&
          sp1.s0 == d && sp1.s1 == 0 && sp1.len == m - d) {
        ctx.is_std_lag[d - 1] = true;
      }
    }
    if (d >= 2) {
      const double N_d = 0.5 * static_cast<double>(pd.n_rows);
      ctx.wt_hi[d - 2] = (N_d > 0.0) ? (1.0 / std::sqrt(2.0 * N_d)) : 0.0;
    }
  }
  if (ctx.include_mlag && ctx.any_pd_diag) {
    ctx.spans_nodiag = build_lag_spans(ctx.lag_pairs0, m, true);
  }

  ctx.f_dyn_inn = mat_from_raw(f_dyn_inn_in.memptr(), f_dyn_inn_in.n_rows, f_dyn_inn_in.n_cols);
  ctx.f_dyn_obs = mat_from_raw(f_dyn_obs_in.memptr(), f_dyn_obs_in.n_rows, f_dyn_obs_in.n_cols);
  if (ctx.M_dyn > 0) {
    ctx.act_j_inn.reserve(ctx.M_dyn);
    ctx.act_j_obs.reserve(ctx.M_dyn);
    for (arma::uword j = 0; j < ctx.M_dyn; ++j) {
      if (j < ctx.f_dyn_inn.n_cols && !arma::all(ctx.f_dyn_inn.col(j) == 0.0)) ctx.act_j_inn.push_back(j);
      if (!arma::all(ctx.f_dyn_obs.col(j) == 0.0)) ctx.act_j_obs.push_back(j);
    }
    if (!ctx.act_j_inn.empty()) {
      ctx.f_inn_act.set_size(m, ctx.act_j_inn.size());
      ctx.col_targets_inn.resize(ctx.act_j_inn.size());
      ctx.inn_targets_contig = true;
      for (arma::uword jj = 0; jj < ctx.act_j_inn.size(); ++jj) {
        const arma::uword j = ctx.act_j_inn[jj];
        ctx.f_inn_act.col(jj) = ctx.f_dyn_inn.col(j);
        ctx.col_targets_inn[jj] = ctx.L1 + j;
        if (jj > 0 && ctx.col_targets_inn[jj] != ctx.col_targets_inn[jj - 1] + 1) {
          ctx.inn_targets_contig = false;
        }
      }
    }
    if (!ctx.act_j_obs.empty()) {
      ctx.f_obs_act.set_size(m, ctx.act_j_obs.size());
      ctx.col_targets_obs.resize(ctx.act_j_obs.size());
      ctx.obs_targets_contig = true;
      for (arma::uword jj = 0; jj < ctx.act_j_obs.size(); ++jj) {
        const arma::uword j = ctx.act_j_obs[jj];
        ctx.f_obs_act.col(jj) = ctx.f_dyn_obs.col(j);
        ctx.col_targets_obs[jj] = ctx.L1 + ctx.M_dyn + j;
        if (jj > 0 && ctx.col_targets_obs[jj] != ctx.col_targets_obs[jj - 1] + 1) {
          ctx.obs_targets_contig = false;
        }
      }
    }
  }

  // Precompute run-invariant base column 0
  ctx.c0_base.zeros(ctx.n_obs);
  for (arma::uword i = 0; i < m; ++i) ctx.c0_base(i) = 1.0;
  if (ctx.L_max >= 2) {
    for (arma::uword dp = 2; dp <= ctx.L_max; ++dp) {
      const arma::umat& pd = ctx.lag_pairs0[dp - 1];
      const double N_d = 0.5 * static_cast<double>(pd.n_rows);
      if (N_d > 0.0 && ctx.pd_has_diag[dp - 1]) {
        double diag_cnt = 0.0;
        for (arma::uword r = 0; r < pd.n_rows; ++r) {
          if (pd(r, 0) == pd(r, 1) && pd(r, 0) < m) diag_cnt += 1.0;
        }
        if (diag_cnt > 0.0) ctx.c0_base(2 * m - 1 + (dp - 2)) += diag_cnt / std::sqrt(2.0 * N_d);
      }
    }
  }

  // Precompute run-invariant stationary lag columns 1..L_max once per run (zero sorting per pair!)
  if (ctx.include_mlag) {
    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    ctx.cd_base.zeros(ctx.n_obs, ctx.L_max);
    std::vector<std::vector<uint64_t>> obs_keys(ctx.L_max);
    if (ctx.L_max >= 2) {
      for (arma::uword dp = 2; dp <= ctx.L_max; ++dp) {
        obs_keys[dp - 1] = encode_sorted_pair_keys(ctx.lag_pairs0[dp - 1], m, false);
      }
    }
    arma::vec jd_adj(m);
    for (arma::uword d = 1; d <= ctx.L_max; ++d) {
      const arma::umat& pd = ctx.lag_pairs0[d - 1];
      double* cd = ctx.cd_base.colptr(d - 1);
      jd_adj.zeros();
      for (arma::uword r = 0; r < pd.n_rows; ++r) {
        const arma::uword i1 = pd(r, 0);
        const arma::uword i2 = pd(r, 1);
        if (i1 != i2 && i1 < m && i2 < m) {
          if (i1 == i2 + 1) jd_adj(i2) += 1.0;
          if (i2 == i1 + 1) jd_adj(i1) += 1.0;
        }
      }
      for (arma::uword k = 0; k < ctx.adj_idx0.n_elem; ++k) {
        const arma::uword i0 = ctx.adj_idx0(k);
        if (i0 + 1 < m && jd_adj(i0) != 0.0) {
          cd[m + i0] += jd_adj(i0) * inv_sqrt2;
        }
      }
      if (ctx.L_max >= 2 && pd.n_rows > 0) {
        const std::vector<uint64_t> jd_keys = encode_sorted_pair_keys(pd, m, true);
        for (arma::uword dp = 2; dp <= ctx.L_max; ++dp) {
          const double N_dp = 0.5 * static_cast<double>(ctx.lag_pairs0[dp - 1].n_rows);
          if (N_dp > 0.0) {
            const double ov = count_sorted_key_overlap(jd_keys, obs_keys[dp - 1]);
            if (ov > 0.0) cd[2 * m - 1 + (dp - 2)] += ov / std::sqrt(2.0 * N_dp);
          }
        }
      }
    }
  }

  // Precompute run-invariant innovation base columns once per run
  if (!ctx.act_j_inn.empty()) {
    ctx.ci_base.zeros(ctx.n_obs, ctx.act_j_inn.size());
    for (arma::uword jj = 0; jj < ctx.act_j_inn.size(); ++jj) {
      const arma::uword j = ctx.act_j_inn[jj];
      const arma::vec fk = ctx.f_dyn_inn.col(j);
      double* ci = ctx.ci_base.colptr(jj);
      for (arma::uword i = 0; i < m; ++i) ci[i] = fk(i);
      if (ctx.L_max >= 2) {
        for (arma::uword dp = 2; dp <= ctx.L_max; ++dp) {
          const arma::umat& pd = ctx.lag_pairs0[dp - 1];
          const double N_d = 0.5 * static_cast<double>(pd.n_rows);
          if (N_d > 0.0 && ctx.pd_has_diag[dp - 1]) {
            double acc_d = 0.0;
            for (arma::uword r = 0; r < pd.n_rows; ++r) {
              if (pd(r, 0) == pd(r, 1) && pd(r, 0) < m) acc_d += fk(pd(r, 0));
            }
            if (acc_d != 0.0) ci[2 * m - 1 + (dp - 2)] += acc_d / std::sqrt(2.0 * N_d);
          }
        }
      }
    }
  }

  return ctx;
}

inline void copy_scale_cols_into(const arma::mat& src, const arma::vec& fk, arma::mat& dst) {
  const arma::uword nr = src.n_rows;
  const arma::uword nc = src.n_cols;
  dst.set_size(nr, nc);
  if (nr == 0 || nc == 0) return;
  const double* __restrict__ fp = fk.memptr();
  for (arma::uword c = 0; c < nc; ++c) {
    const double* __restrict__ sp = src.colptr(c);
    double* __restrict__ dp = dst.colptr(c);
    for (arma::uword r = 0; r < nr; ++r) {
      dp[r] = sp[r] * fp[r];
    }
  }
}

struct LeftStratumCache {
  arma::uword s_idx = std::numeric_limits<arma::uword>::max();
  StratumFactors sf;
  std::vector<arma::mat> Jt_QA_obs;
  std::vector<arma::mat> Jt_QA_nodiag;
  std::vector<arma::mat> Jt_UGA;
  std::vector<arma::mat> Jt_UHA;
  // Hoisted A-only precomputed terms (invariant across all right strata B)
  arma::vec c0_A;
  arma::mat cd_A;
  arma::mat ci_A;
  std::vector<arma::mat> EA_list;
};

inline void populate_left_stratum_cache(
    LeftStratumCache& lc,
    arma::uword s_idx,
    StratumFactors&& sf_in,
    const RunPairDesignCtx& ctx
) {
  lc.s_idx = s_idx;
  lc.sf = std::move(sf_in);
  lc.Jt_QA_obs = build_Jt_U_list_spans(lc.sf.Q, ctx.spans_obs, ctx.m, ctx.L_max);
  if (ctx.include_mlag && ctx.any_pd_diag) {
    lc.Jt_QA_nodiag = build_Jt_U_list_spans(lc.sf.Q, ctx.spans_nodiag, ctx.m, ctx.L_max);
  } else {
    lc.Jt_QA_nodiag.clear();
  }
  if (lc.sf.has_woodbury && !ctx.act_j_inn.empty()) {
    lc.Jt_UGA = build_Jt_U_list_spans(lc.sf.UG, ctx.spans_obs, ctx.m, ctx.L_max);
  } else {
    lc.Jt_UGA.clear();
  }
  if (lc.sf.has_woodbury && !ctx.act_j_obs.empty()) {
    lc.Jt_UHA = build_Jt_U_list_spans(lc.sf.UH, ctx.spans_obs, ctx.m, ctx.L_max);
  } else {
    lc.Jt_UHA.clear();
  }

  // Hoist A-only subtractions once per left stratum A
  lc.c0_A = ctx.c0_base;
  if (ctx.m > 0) {
    subtract_uv_obs(
      lc.c0_A.memptr(), lc.sf.Q, lc.sf.Q, lc.Jt_QA_obs, true,
      ctx.adj_idx0, ctx.lag_pairs0, ctx.m, ctx.L_max, ctx.adj_is_contig
    );
  }
  if (ctx.include_mlag && ctx.m > 0) {
    lc.cd_A = ctx.cd_base;
    for (arma::uword d = 1; d <= ctx.L_max; ++d) {
      const arma::mat& W_d = ctx.pd_has_diag[d - 1] ? lc.Jt_QA_nodiag[d - 1] : lc.Jt_QA_obs[d - 1];
      subtract_uv_obs(
        lc.cd_A.colptr(d - 1), lc.sf.Q, W_d, lc.Jt_QA_obs, true,
        ctx.adj_idx0, ctx.lag_pairs0, ctx.m, ctx.L_max, ctx.adj_is_contig
      );
    }
  } else {
    lc.cd_A.reset();
  }
  if (!ctx.act_j_inn.empty() && ctx.m > 0) {
    lc.ci_A = ctx.ci_base;
    const arma::mat& UGA = lc.sf.has_woodbury ? lc.sf.UG : lc.sf.Q;
    const arma::mat& VGA = lc.sf.has_woodbury ? lc.sf.VG : lc.sf.Q;
    const std::vector<arma::mat>& Jt_UGA = lc.sf.has_woodbury ? lc.Jt_UGA : lc.Jt_QA_obs;
    arma::mat FA_tmp;
    for (arma::uword jj = 0; jj < ctx.act_j_inn.size(); ++jj) {
      const arma::uword j = ctx.act_j_inn[jj];
      copy_scale_cols_into(VGA, ctx.f_dyn_inn.col(j), FA_tmp);
      subtract_uv_obs(
        lc.ci_A.colptr(jj), UGA, FA_tmp, Jt_UGA, true,
        ctx.adj_idx0, ctx.lag_pairs0, ctx.m, ctx.L_max, ctx.adj_is_contig
      );
    }
  } else {
    lc.ci_A.reset();
  }
  lc.EA_list.clear();
  if (!ctx.act_j_obs.empty() && ctx.m > 0) {
    const arma::mat& UHA = lc.sf.has_woodbury ? lc.sf.UH : lc.sf.Q;
    if (UHA.n_cols > 0) {
      lc.EA_list.resize(ctx.act_j_obs.size());
      for (arma::uword jj = 0; jj < ctx.act_j_obs.size(); ++jj) {
        copy_scale_cols_into(lc.sf.VH, ctx.f_dyn_obs.col(ctx.act_j_obs[jj]), lc.EA_list[jj]);
      }
    }
  }
}

struct RightStratumCache {
  StratumFactors sf;
  bool has_j_obs = false;
  bool has_j_ug = false;
  bool has_j_uh = false;
  std::vector<arma::mat> J_QB_obs;
  std::vector<arma::mat> J_UGB;
  std::vector<arma::mat> J_UHB;
};

struct PairDesignScratch {
  std::vector<arma::mat> J_QB_obs;
  std::vector<arma::mat> J_UGB;
  std::vector<arma::mat> J_UHB;
  arma::mat X2_0;
  arma::mat Z_d;
  arma::mat FB;
  arma::mat WB_EA;
  arma::mat EB;
  arma::mat X2_obs;
  arma::mat M_small;
};

inline void fill_pair_X_from_ctx(
    const RunPairDesignCtx& ctx,
    const LeftStratumCache& lc,
    const StratumFactors& B,
    arma::mat& X_out,
    PairDesignScratch& ws,
    RightStratumCache* rc_opt = nullptr
) {
  const arma::uword m = ctx.m;
  const arma::uword L_max = ctx.L_max;
  const arma::uword L1 = ctx.L1;
  const arma::uword M_dyn = ctx.M_dyn;
  X_out.zeros(ctx.n_obs, ctx.B_tot);
  if (m == 0) return;

  const StratumFactors& A = lc.sf;
  const bool same_ab = (&A == &B);
  const bool reuse_sym_J = same_ab && ctx.all_pd_sym;
  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  const std::vector<arma::mat>& Jt_QA_obs = lc.Jt_QA_obs;
  const std::vector<arma::mat>* J_QB_ptr = nullptr;
  if (reuse_sym_J) {
    J_QB_ptr = &Jt_QA_obs;
  } else if (rc_opt != nullptr) {
    if (!rc_opt->has_j_obs) {
      fill_J_V_list_spans_into(B.Q, ctx.spans_obs, m, L_max, rc_opt->J_QB_obs);
      rc_opt->has_j_obs = true;
    }
    J_QB_ptr = &rc_opt->J_QB_obs;
  } else {
    fill_J_V_list_spans_into(B.Q, ctx.spans_obs, m, L_max, ws.J_QB_obs);
    J_QB_ptr = &ws.J_QB_obs;
  }
  const std::vector<arma::mat>& J_QB_obs = *J_QB_ptr;

  // Column 0: C0 = M_A * M_B = I_m - Q_A Q_A^T - (Q_B - Q_A (Q_A^T Q_B)) Q_B^T
  // When A == B, Q_A^T Q_A = I => X2_0 = 0 identically (idempotency M_A^2 = M_A).
  X_out.col(0) = lc.c0_A;
  if (!same_ab && B.Q.n_cols > 0) {
    double* c0 = X_out.colptr(0);
    ws.X2_0 = B.Q;
    if (A.Q.n_cols > 0) {
      ws.M_small = A.Q.t() * B.Q;
      ws.X2_0 -= A.Q * ws.M_small;
    }
    subtract_uv_obs(c0, ws.X2_0, B.Q, J_QB_obs, false, ctx.adj_idx0, ctx.lag_pairs0, m, L_max, ctx.adj_is_contig);
  }

  // Columns 1..L_max: Cd = M_A * (J_d * M_B) = J_d - Q_A W_d^T - (Z_d - Q_A (Q_A^T Z_d)) Q_B^T
  if (ctx.include_mlag) {
    X_out.cols(1, L_max) = lc.cd_A;
    for (arma::uword d = 1; d <= L_max; ++d) {
      double* cd = X_out.colptr(d);
      if (ctx.pd_has_diag[d - 1]) {
        fill_J_V_single_spans_into(B.Q, ctx.spans_nodiag[d - 1], m, ws.Z_d);
      } else {
        ws.Z_d = J_QB_obs[d - 1];
      }
      if (A.Q.n_cols > 0 && ws.Z_d.n_cols > 0) {
        ws.M_small = A.Q.t() * ws.Z_d;
        ws.Z_d -= A.Q * ws.M_small;
      }
      subtract_uv_obs(cd, ws.Z_d, B.Q, J_QB_obs, false, ctx.adj_idx0, ctx.lag_pairs0, m, L_max, ctx.adj_is_contig);
    }
  }

  if (M_dyn > 0) {
    // 1. Innovation: C_inn = G_A * diag(f_inn) * G_B^T
    if (!ctx.act_j_inn.empty()) {
      const arma::mat& UGA = A.has_woodbury ? A.UG : A.Q;
      const arma::mat& VGA = A.has_woodbury ? A.VG : A.Q;
      const arma::mat& UGB = B.has_woodbury ? B.UG : B.Q;
      const arma::mat& VGB = B.has_woodbury ? B.VG : B.Q;

      const std::vector<arma::mat>& Jt_UGA = A.has_woodbury ? lc.Jt_UGA : Jt_QA_obs;
      const std::vector<arma::mat>* J_UGB_ptr = nullptr;
      if (!B.has_woodbury) {
        J_UGB_ptr = &J_QB_obs;
      } else if (reuse_sym_J) {
        J_UGB_ptr = &Jt_UGA;
      } else if (rc_opt != nullptr) {
        if (!rc_opt->has_j_ug) {
          fill_J_V_list_spans_into(UGB, ctx.spans_obs, m, L_max, rc_opt->J_UGB);
          rc_opt->has_j_ug = true;
        }
        J_UGB_ptr = &rc_opt->J_UGB;
      } else {
        fill_J_V_list_spans_into(UGB, ctx.spans_obs, m, L_max, ws.J_UGB);
        J_UGB_ptr = &ws.J_UGB;
      }
      const std::vector<arma::mat>& J_UGB = *J_UGB_ptr;

      for (arma::uword jj = 0; jj < ctx.act_j_inn.size(); ++jj) {
        const arma::uword j = ctx.act_j_inn[jj];
        const arma::vec fk = ctx.f_dyn_inn.col(j);
        X_out.col(L1 + j) = lc.ci_A.col(jj);
        double* ci = X_out.colptr(L1 + j);

        copy_scale_cols_into(VGB, fk, ws.FB);
        if (ws.FB.n_cols > 0 && UGA.n_cols > 0) {
          ws.M_small = VGA.t() * ws.FB;
          ws.FB -= UGA * ws.M_small;
        }
        subtract_uv_obs(ci, ws.FB, UGB, J_UGB, false, ctx.adj_idx0, ctx.lag_pairs0, m, L_max, ctx.adj_is_contig);
      }
    }

    // 2. Observation: C_obs = H_A * diag(f_obs) * H_B^T, where H_s = W_b_s - U_H_s * V_H_s^T
    if (!ctx.act_j_obs.empty()) {
      const arma::uword col_obs_base = L1 + M_dyn;

      for (arma::uword i = 0; i < m; ++i) {
        accum_csr_f_csr_entry(A.W_b, B.W_b, i, i, 1.0, i, col_obs_base, ctx.act_j_obs, ctx.f_dyn_obs, X_out);
      }
      for (arma::uword k = 0; k < ctx.adj_idx0.n_elem; ++k) {
        const arma::uword i0 = ctx.adj_idx0(k);
        if (i0 + 1 < m) {
          if (same_ab) {
            accum_csr_f_csr_entry(A.W_b, B.W_b, i0 + 1, i0, 2.0 * inv_sqrt2, m + i0, col_obs_base, ctx.act_j_obs, ctx.f_dyn_obs, X_out);
          } else {
            accum_csr_f_csr_entry(A.W_b, B.W_b, i0 + 1, i0, inv_sqrt2, m + i0, col_obs_base, ctx.act_j_obs, ctx.f_dyn_obs, X_out);
            accum_csr_f_csr_entry(A.W_b, B.W_b, i0, i0 + 1, inv_sqrt2, m + i0, col_obs_base, ctx.act_j_obs, ctx.f_dyn_obs, X_out);
          }
        }
      }
      if (L_max >= 2) {
        for (arma::uword dp = 2; dp <= L_max; ++dp) {
          const double wt_d = ctx.wt_hi[dp - 2];
          if (wt_d <= 0.0) continue;
          const arma::uword obs_r = 2 * m - 1 + (dp - 2);
          const std::vector<LagSpan>& sp_obs = ctx.spans_obs[dp - 1];
          const bool half_sym = same_ab && ctx.all_pd_sym && !ctx.pd_has_diag[dp - 1];
          for (std::size_t s = 0; s < sp_obs.size(); ++s) {
            const arma::uword s0 = sp_obs[s].s0;
            const arma::uword s1 = sp_obs[s].s1;
            if (half_sym && s0 > s1) continue;
            const double wt_eff = (half_sym && s0 < s1) ? (2.0 * wt_d) : wt_d;
            const arma::uword len = sp_obs[s].len;
            for (arma::uword k = 0; k < len; ++k) {
              accum_csr_f_csr_entry(A.W_b, B.W_b, s0 + k, s1 + k, wt_eff, obs_r, col_obs_base, ctx.act_j_obs, ctx.f_dyn_obs, X_out);
            }
          }
        }
      }

      const arma::mat& UHA = A.has_woodbury ? A.UH : A.Q;
      const arma::mat& VHA = A.VH;
      const arma::mat& UHB = B.has_woodbury ? B.UH : B.Q;
      const arma::mat& VHB = B.VH;

      const std::vector<arma::mat>& Jt_UHA = A.has_woodbury ? lc.Jt_UHA : Jt_QA_obs;
      const std::vector<arma::mat>* J_UHB_ptr = nullptr;
      if (!B.has_woodbury) {
        J_UHB_ptr = &J_QB_obs;
      } else if (reuse_sym_J) {
        J_UHB_ptr = &Jt_UHA;
      } else if (rc_opt != nullptr) {
        if (!rc_opt->has_j_uh) {
          fill_J_V_list_spans_into(UHB, ctx.spans_obs, m, L_max, rc_opt->J_UHB);
          rc_opt->has_j_uh = true;
        }
        J_UHB_ptr = &rc_opt->J_UHB;
      } else {
        fill_J_V_list_spans_into(UHB, ctx.spans_obs, m, L_max, ws.J_UHB);
        J_UHB_ptr = &ws.J_UHB;
      }
      const std::vector<arma::mat>& J_UHB = *J_UHB_ptr;

      for (arma::uword jj = 0; jj < ctx.act_j_obs.size(); ++jj) {
        const arma::uword j = ctx.act_j_obs[jj];
        const arma::vec fk = ctx.f_dyn_obs.col(j);
        double* co = X_out.colptr(col_obs_base + j);

        if (UHA.n_cols > 0) {
          csr_mult_dense_into(B.W_b, lc.EA_list[jj], ws.WB_EA);
          subtract_uv_obs(co, UHA, ws.WB_EA, Jt_UHA, true, ctx.adj_idx0, ctx.lag_pairs0, m, L_max, ctx.adj_is_contig);
        }

        if (UHB.n_cols > 0) {
          if (same_ab && UHA.n_cols > 0) {
            ws.X2_obs = ws.WB_EA;
            ws.M_small = VHA.t() * lc.EA_list[jj];
            ws.X2_obs -= UHA * ws.M_small;
          } else {
            copy_scale_cols_into(VHB, fk, ws.EB);
            csr_mult_dense_into(A.W_b, ws.EB, ws.X2_obs);
            if (UHA.n_cols > 0) {
              ws.M_small = VHA.t() * ws.EB;
              ws.X2_obs -= UHA * ws.M_small;
            }
          }
          subtract_uv_obs(co, ws.X2_obs, UHB, J_UHB, false, ctx.adj_idx0, ctx.lag_pairs0, m, L_max, ctx.adj_is_contig);
        }
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Single-threaded exact tiled dense-operator engine (zero approximation)
// ---------------------------------------------------------------------------
// Forms per-stratum dense operators M = I - Q Q^T, G (Woodbury only), and H = W_b - U_H V_H^T
// in bounded-RAM 2D tiles over (A_tile, B_tile), then evaluates all M_dyn covariates and
// stationary lag rows in one L1-cached column pass plus strip-batched BLAS high-lag contractions.

struct DenseStratumOps {
  arma::uword m = 0;
  bool g_eq_m = true;
  arma::mat M; // m x m symmetric
  arma::mat G; // m x m (only populated if !g_eq_m && need_G)
  arma::mat H; // m x m (only populated if need_H)
};

inline DenseStratumOps build_dense_stratum_ops(
    const CompactStratumFac& cf,
    bool need_G,
    bool need_H
) {
  DenseStratumOps op;
  const arma::uword m = cf.m;
  op.m = m;
  if (m == 0) return op;

  const bool has_Q = (cf.r_q > 0 && cf.q_ptr != nullptr);
  const bool has_wb_cols = (cf.has_woodbury && cf.k_w > 0 &&
                            cf.u_we_ptr != nullptr && cf.mu_we_ptr != nullptr &&
                            cf.p_we_ptr != nullptr && cf.fac_we.n_elem >= cf.k_w);

  if (has_Q) {
    const arma::mat Q_view(const_cast<double*>(cf.q_ptr), m, cf.r_q, false, true);
    op.M.set_size(m, m);
    blas_syrk_upper('N', m, cf.r_q, -1.0, cf.q_ptr, m, 0.0, op.M.memptr(), m);
    op.M.diag() += 1.0;
    mirror_upper_to_lower_inplace(op.M);
    if (need_H) {
      if (cf.VH_Q.n_rows == m && cf.VH_Q.n_cols == cf.r_q) {
        op.H = -(Q_view * cf.VH_Q.t());
      } else {
        op.H.zeros(m, m);
      }
    }
  } else {
    op.M.eye(m, m);
    if (need_H) op.H.zeros(m, m);
  }

  if (need_H) {
    for (arma::uword i = 0; i < m; ++i) {
      const int p0 = cf.W_b.row_ptr[i];
      const int p1 = cf.W_b.row_ptr[i + 1];
      for (int p = p0; p < p1; ++p) {
        const arma::uword j = static_cast<arma::uword>(cf.W_b.col_idx[p]);
        if (j < m) op.H(i, j) += cf.W_b.val[p];
      }
    }
  }

  if (has_wb_cols) {
    op.g_eq_m = false;
    const arma::mat mu_we_v(const_cast<double*>(cf.mu_we_ptr), m, cf.k_w, false, true);
    if (need_G) {
      const arma::mat u_we_v(const_cast<double*>(cf.u_we_ptr), m, cf.k_w, false, true);
      arma::mat mu_sc = mu_we_v;
      for (arma::uword c = 0; c < cf.k_w; ++c) mu_sc.col(c) *= cf.fac_we(c);
      op.G = op.M + mu_sc * u_we_v.t();
    }
    if (need_H) {
      const arma::mat p_we_v(const_cast<double*>(cf.p_we_ptr), m, cf.k_w, false, true);
      op.H += mu_we_v * p_we_v.t();
    }
  } else {
    op.g_eq_m = true;
  }

  return op;
}

inline double dot_contig_4way(const double* __restrict__ a, const double* __restrict__ b, arma::uword n) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  arma::uword i = 0;
  for (; i + 4 <= n; i += 4) {
    s0 += a[i] * b[i];
    s1 += a[i + 1] * b[i + 1];
    s2 += a[i + 2] * b[i + 2];
    s3 += a[i + 3] * b[i + 3];
  }
  double s = (s0 + s1) + (s2 + s3);
  for (; i < n; ++i) s += a[i] * b[i];
  return s;
}

inline double eval_spans_dot(
    const double* __restrict__ a,
    const double* __restrict__ b,
    const std::vector<LagSpan>& sp
) {
  double s = 0.0;
  for (std::size_t k = 0; k < sp.size(); ++k) {
    s += dot_contig_4way(a + sp[k].s0, b + sp[k].s1, sp[k].len);
  }
  return s;
}

inline double eval_std_lag_diag_4way(
    const double* __restrict__ a0,
    const double* __restrict__ b0,
    arma::uword m,
    arma::uword d,
    bool same_ab
) {
  if (m <= d) return 0.0;
  const arma::uword n = m - d;
  if (same_ab) {
    return 2.0 * dot_contig_4way(a0, a0 + d, n);
  }
  return dot_contig_4way(a0, b0 + d, n) + dot_contig_4way(a0 + d, b0, n);
}

inline void eval_std_lag_diag_adj_4way(
    const double* __restrict__ a0,
    const double* __restrict__ b0,
    const double* __restrict__ a1,
    const double* __restrict__ b1,
    arma::uword m,
    arma::uword d,
    bool same_ab,
    double& out_diag,
    double& out_adj
) {
  if (m <= d) {
    out_diag = 0.0;
    out_adj = 0.0;
    return;
  }
  const arma::uword n = m - d;
  if (same_ab) {
    out_diag = 2.0 * dot_contig_4way(a0, a0 + d, n);
    out_adj = 2.0 * (dot_contig_4way(a1, a0 + d, n) + dot_contig_4way(a1 + d, a0, n));
    return;
  }
  const double* __restrict__ a0d = a0 + d;
  const double* __restrict__ b0d = b0 + d;
  const double* __restrict__ a1d = a1 + d;
  const double* __restrict__ b1d = b1 + d;
  double sd0 = 0.0, sd1 = 0.0, sd2 = 0.0, sd3 = 0.0;
  double sa0 = 0.0, sa1 = 0.0, sa2 = 0.0, sa3 = 0.0;
  arma::uword u = 0;
  for (; u + 4 <= n; u += 4) {
    const double x0 = a0[u], x1 = a0[u + 1], x2 = a0[u + 2], x3 = a0[u + 3];
    const double xd0 = a0d[u], xd1 = a0d[u + 1], xd2 = a0d[u + 2], xd3 = a0d[u + 3];
    const double y0 = b0[u], y1 = b0[u + 1], y2 = b0[u + 2], y3 = b0[u + 3];
    const double yd0 = b0d[u], yd1 = b0d[u + 1], yd2 = b0d[u + 2], yd3 = b0d[u + 3];
    sd0 += x0 * yd0 + xd0 * y0;
    sd1 += x1 * yd1 + xd1 * y1;
    sd2 += x2 * yd2 + xd2 * y2;
    sd3 += x3 * yd3 + xd3 * y3;
    sa0 += a1[u] * yd0 + a1d[u] * y0 + x0 * b1d[u] + xd0 * b1[u];
    sa1 += a1[u + 1] * yd1 + a1d[u + 1] * y1 + x1 * b1d[u + 1] + xd1 * b1[u + 1];
    sa2 += a1[u + 2] * yd2 + a1d[u + 2] * y2 + x2 * b1d[u + 2] + xd2 * b1[u + 2];
    sa3 += a1[u + 3] * yd3 + a1d[u + 3] * y3 + x3 * b1d[u + 3] + xd3 * b1[u + 3];
  }
  out_diag = (sd0 + sd1) + (sd2 + sd3);
  out_adj = (sa0 + sa1) + (sa2 + sa3);
  for (; u < n; ++u) {
    const double x0 = a0[u], xd0 = a0d[u], y0 = b0[u], yd0 = b0d[u];
    out_diag += x0 * yd0 + xd0 * y0;
    out_adj += a1[u] * yd0 + a1d[u] * y0 + x0 * b1d[u] + xd0 * b1[u];
  }
}

struct DensePairScratch {
  arma::mat P_diag_blk;
  arma::mat P_adj_blk;
  arma::mat Q_hi;
  arma::mat F_sub;
  arma::mat tmp_diag;
  arma::mat tmp_adj;
  arma::mat tmp_hi;
  arma::mat A_strip;
  arma::mat B_strip;
};

// Evaluates C_j = U_A diag(f_j) U_B^T (and optionally Col 0 and C_1..C_L_max diag/adj for symmetric M_A, M_B)
// in one L1-cached pass over columns t = 0..m-1 with zero m x m scratch allocation.
inline void eval_weighted_block_l1(
    const RunPairDesignCtx& ctx,
    const arma::mat& UA,
    const arma::mat& UB,
    const arma::mat& F_mat,
    const std::vector<arma::uword>& col_targets,
    bool targets_contig,
    bool also_col0,
    bool also_mlag_diag_adj,
    arma::mat& X_out,
    DensePairScratch& dws
) {
  const arma::uword m = ctx.m;
  const arma::uword L_max = ctx.L_max;
  const arma::uword n_F = F_mat.n_cols;
  const arma::uword n_adj = ctx.adj_idx0.n_elem;
  const arma::uword n_hi = (L_max >= 2) ? (L_max - 1) : 0;
  const bool same_ab = (&UA == &UB);
  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
  const double sqrt2 = std::sqrt(2.0);
  const arma::uword BLK = 64;

  if (n_F > 0) {
    dws.P_diag_blk.set_size(m, BLK);
    if (n_adj > 0) dws.P_adj_blk.set_size(n_adj, BLK);
    if (!targets_contig) {
      dws.tmp_diag.zeros(m, n_F);
    }
    if (n_adj > 0 && (!ctx.adj_is_contig || !targets_contig)) {
      dws.tmp_adj.zeros(n_adj, n_F);
    }
  }
  if (n_hi > 0 && (n_F > 0 || also_col0)) {
    dws.Q_hi.set_size(m, n_hi);
  }

  double* c0 = also_col0 ? X_out.colptr(0) : nullptr;
  const arma::uword col_base = (n_F > 0) ? col_targets[0] : 0;

  for (arma::uword t0 = 0; t0 < m; t0 += BLK) {
    const arma::uword tb = std::min(BLK, m - t0);
    for (arma::uword bi = 0; bi < tb; ++bi) {
      const arma::uword t = t0 + bi;
      const double* __restrict__ a = UA.colptr(t);
      const double* __restrict__ b = UB.colptr(t);

      // 1. Diagonal rows 0..m-1
      if (n_F > 0 && also_col0) {
        double* __restrict__ pcol = dws.P_diag_blk.colptr(bi);
        for (arma::uword i = 0; i < m; ++i) {
          const double v = a[i] * b[i];
          pcol[i] = v;
          c0[i] += v;
        }
      } else if (n_F > 0) {
        double* __restrict__ pcol = dws.P_diag_blk.colptr(bi);
        for (arma::uword i = 0; i < m; ++i) pcol[i] = a[i] * b[i];
      } else if (also_col0) {
        for (arma::uword i = 0; i < m; ++i) c0[i] += a[i] * b[i];
      }

      // 2. Lag-1 rows m..2m-2
      if (n_adj > 0 && m >= 2) {
        if (ctx.adj_is_contig) {
          const arma::uword nm1 = m - 1;
          if (same_ab) {
            if (n_F > 0 && also_col0) {
              double* __restrict__ qcol = dws.P_adj_blk.colptr(bi);
              double* __restrict__ c0_adj = c0 + m;
              for (arma::uword i = 0; i < nm1; ++i) {
                const double v = a[i + 1] * a[i] * sqrt2;
                qcol[i] = v;
                c0_adj[i] += v;
              }
            } else if (n_F > 0) {
              double* __restrict__ qcol = dws.P_adj_blk.colptr(bi);
              for (arma::uword i = 0; i < nm1; ++i) qcol[i] = a[i + 1] * a[i] * sqrt2;
            } else if (also_col0) {
              double* __restrict__ c0_adj = c0 + m;
              for (arma::uword i = 0; i < nm1; ++i) c0_adj[i] += a[i + 1] * a[i] * sqrt2;
            }
          } else {
            if (n_F > 0 && also_col0) {
              double* __restrict__ qcol = dws.P_adj_blk.colptr(bi);
              double* __restrict__ c0_adj = c0 + m;
              for (arma::uword i = 0; i < nm1; ++i) {
                const double v = (a[i + 1] * b[i] + a[i] * b[i + 1]) * inv_sqrt2;
                qcol[i] = v;
                c0_adj[i] += v;
              }
            } else if (n_F > 0) {
              double* __restrict__ qcol = dws.P_adj_blk.colptr(bi);
              for (arma::uword i = 0; i < nm1; ++i) {
                qcol[i] = (a[i + 1] * b[i] + a[i] * b[i + 1]) * inv_sqrt2;
              }
            } else if (also_col0) {
              double* __restrict__ c0_adj = c0 + m;
              for (arma::uword i = 0; i < nm1; ++i) {
                c0_adj[i] += (a[i + 1] * b[i] + a[i] * b[i + 1]) * inv_sqrt2;
              }
            }
          }
        } else {
          double* qcol = (n_F > 0) ? dws.P_adj_blk.colptr(bi) : nullptr;
          for (arma::uword k = 0; k < n_adj; ++k) {
            const arma::uword i0 = ctx.adj_idx0(k);
            if (i0 + 1 < m) {
              const double v = (a[i0 + 1] * b[i0] + a[i0] * b[i0 + 1]) * inv_sqrt2;
              if (qcol) qcol[k] = v;
              if (also_col0) c0[m + i0] += v;
            } else if (qcol) {
              qcol[k] = 0.0;
            }
          }
        }
      }

      // 3. High-lag Q_hi rows (d' = 2..L_max) and optional C_1..C_L_max diag + adj
      if (also_mlag_diag_adj) {
        const bool do_adj = ctx.adj_is_contig && (t + 1 < m);
        const double* __restrict__ a1 = do_adj ? UA.colptr(t + 1) : nullptr;
        const double* __restrict__ b1 = do_adj ? UB.colptr(t + 1) : nullptr;
        for (arma::uword d = 1; d <= L_max; ++d) {
          double s_diag = 0.0;
          if (ctx.is_std_lag[d - 1]) {
            if (do_adj) {
              double s_adj = 0.0;
              eval_std_lag_diag_adj_4way(a, b, a1, b1, m, d, same_ab, s_diag, s_adj);
              X_out(m + t, d) = s_adj * inv_sqrt2;
            } else {
              s_diag = eval_std_lag_diag_4way(a, b, m, d, same_ab);
            }
            X_out(t, d) = s_diag;
            if (d >= 2 && (n_F > 0 || also_col0)) {
              dws.Q_hi(t, d - 2) = s_diag * ctx.wt_hi[d - 2];
            }
          } else {
            const std::vector<LagSpan>& sp_d = ctx.pd_has_diag[d - 1]
              ? ctx.spans_nodiag[d - 1]
              : ctx.spans_obs[d - 1];
            s_diag = eval_spans_dot(a, b, sp_d);
            X_out(t, d) = s_diag;
            if (do_adj) {
              X_out(m + t, d) = (eval_spans_dot(a1, b, sp_d) + eval_spans_dot(a, b1, sp_d)) * inv_sqrt2;
            }
            if (d >= 2 && (n_F > 0 || also_col0)) {
              const double s_obs = ctx.pd_has_diag[d - 1] ? eval_spans_dot(a, b, ctx.spans_obs[d - 1]) : s_diag;
              dws.Q_hi(t, d - 2) = s_obs * ctx.wt_hi[d - 2];
            }
          }
        }
      } else if (n_hi > 0 && (n_F > 0 || also_col0)) {
        for (arma::uword dp = 2; dp <= L_max; ++dp) {
          const double s_obs = ctx.is_std_lag[dp - 1]
            ? eval_std_lag_diag_4way(a, b, m, dp, same_ab)
            : eval_spans_dot(a, b, ctx.spans_obs[dp - 1]);
          dws.Q_hi(t, dp - 2) = s_obs * ctx.wt_hi[dp - 2];
        }
      }
    }

    // Flush L2-resident micro-block with BLAS dgemm
    if (n_F > 0) {
      dws.F_sub = F_mat.rows(t0, t0 + tb - 1);
      if (targets_contig) {
        X_out.submat(0, col_base, m - 1, col_base + n_F - 1) += dws.P_diag_blk.cols(0, tb - 1) * dws.F_sub;
      } else {
        dws.tmp_diag += dws.P_diag_blk.cols(0, tb - 1) * dws.F_sub;
      }
      if (n_adj > 0 && m >= 2) {
        if (ctx.adj_is_contig && targets_contig) {
          X_out.submat(m, col_base, 2 * m - 2, col_base + n_F - 1) += dws.P_adj_blk.cols(0, tb - 1) * dws.F_sub;
        } else {
          dws.tmp_adj += dws.P_adj_blk.cols(0, tb - 1) * dws.F_sub;
        }
      }
    }
  }

  if (n_F > 0) {
    if (!targets_contig) {
      for (arma::uword jj = 0; jj < n_F; ++jj) {
        X_out.submat(0, col_targets[jj], m - 1, col_targets[jj]) = dws.tmp_diag.col(jj);
      }
    }
    if (n_adj > 0 && m >= 2 && (!ctx.adj_is_contig || !targets_contig)) {
      if (ctx.adj_is_contig) {
        for (arma::uword jj = 0; jj < n_F; ++jj) {
          X_out.submat(m, col_targets[jj], 2 * m - 2, col_targets[jj]) = dws.tmp_adj.col(jj);
        }
      } else {
        for (arma::uword k = 0; k < n_adj; ++k) {
          const arma::uword i0 = ctx.adj_idx0(k);
          if (i0 + 1 < m) {
            for (arma::uword jj = 0; jj < n_F; ++jj) {
              X_out(m + i0, col_targets[jj]) = dws.tmp_adj(k, jj);
            }
          }
        }
      }
    }
  }

  if (also_mlag_diag_adj && !ctx.adj_is_contig && m >= 2) {
    for (arma::uword k = 0; k < n_adj; ++k) {
      const arma::uword i0 = ctx.adj_idx0(k);
      if (i0 + 1 < m) {
        const double* a0 = UA.colptr(i0);
        const double* a1 = UA.colptr(i0 + 1);
        const double* b0 = UB.colptr(i0);
        const double* b1 = UB.colptr(i0 + 1);
        for (arma::uword d = 1; d <= L_max; ++d) {
          const std::vector<LagSpan>& sp_d = ctx.pd_has_diag[d - 1]
            ? ctx.spans_nodiag[d - 1]
            : ctx.spans_obs[d - 1];
          X_out(m + i0, d) = (eval_spans_dot(a1, b0, sp_d) + eval_spans_dot(a0, b1, sp_d)) * inv_sqrt2;
        }
      }
    }
  }

  if (n_hi > 0) {
    if (also_col0) {
      for (arma::uword h = 0; h < n_hi; ++h) {
        X_out(2 * m - 1 + h, 0) = arma::accu(dws.Q_hi.col(h));
      }
    }
    if (n_F > 0) {
      if (targets_contig) {
        X_out.submat(2 * m - 1, col_base, 2 * m - 1 + n_hi - 1, col_base + n_F - 1) = dws.Q_hi.t() * F_mat;
      } else {
        dws.tmp_hi = dws.Q_hi.t() * F_mat;
        for (arma::uword jj = 0; jj < n_F; ++jj) {
          X_out.submat(2 * m - 1, col_targets[jj], 2 * m - 1 + n_hi - 1, col_targets[jj]) = dws.tmp_hi.col(jj);
        }
      }
    }
  }
}

// Evaluates the (L_max - 1) x L_max high-lag stationary block for all unique (ia, ib) pairs in a tile
// using L2-sized strip-batched BLAS dgemm with persistent scratch buffers (zero per-tile heap allocations).
inline std::vector<arma::mat> eval_mlag_hi_tile_batched(
    const RunPairDesignCtx& ctx,
    const std::vector<const arma::mat*>& MA_list,
    const std::vector<const arma::mat*>& MB_list,
    const std::vector<std::pair<arma::uword, arma::uword>>& tile_pairs,
    DensePairScratch& dws
) {
  const arma::uword n_A = static_cast<arma::uword>(MA_list.size());
  const arma::uword n_B = static_cast<arma::uword>(MB_list.size());
  const arma::uword n_pairs = static_cast<arma::uword>(tile_pairs.size());
  const arma::uword L_max = ctx.L_max;
  const arma::uword n_hi = (L_max >= 2) ? (L_max - 1) : 0;
  std::vector<arma::mat> out(n_pairs);
  if (n_A == 0 || n_B == 0 || n_pairs == 0 || n_hi == 0) return out;

  const arma::uword m = ctx.m;
  const bool use_full_dgemm = (n_pairs * 2 >= n_A * n_B) && (n_pairs > 1);

  // Fast L2-resident single-pair / diagonal-only path when each stratum appears in at most one pair
  bool no_stratum_reuse = !use_full_dgemm && (n_pairs <= n_A) && (n_pairs <= n_B);
  if (no_stratum_reuse && n_pairs > 1) {
    std::vector<arma::uword> cnt_a(n_A, 0), cnt_b(n_B, 0);
    for (arma::uword p = 0; p < n_pairs; ++p) {
      if (++cnt_a[tile_pairs[p].first] > 1 || ++cnt_b[tile_pairs[p].second] > 1) {
        no_stratum_reuse = false;
        break;
      }
    }
  }
  if (no_stratum_reuse) {
    const arma::uword jb_one = std::min<arma::uword>(16, std::max<arma::uword>(1, m));
    const std::size_t need_a = static_cast<std::size_t>(m) * jb_one * n_hi;
    const std::size_t need_b = static_cast<std::size_t>(m) * jb_one * L_max;
    if (dws.A_strip.n_elem < need_a) dws.A_strip.set_size(m * jb_one, n_hi);
    if (dws.B_strip.n_elem < need_b) dws.B_strip.set_size(m * jb_one, L_max);

    for (arma::uword p = 0; p < n_pairs; ++p) {
      out[p].zeros(n_hi, L_max);
      const arma::mat& MA = *MA_list[tile_pairs[p].first];
      const arma::mat& MB = *MB_list[tile_pairs[p].second];
      for (arma::uword j0 = 0; j0 < m; j0 += jb_one) {
        const arma::uword jb = std::min(jb_one, m - j0);
        const arma::uword j1 = j0 + jb;
        const arma::uword nrows = m * jb;

        arma::mat A_view(dws.A_strip.memptr(), nrows, n_hi, false, true);
        A_view.zeros();
        for (arma::uword dp = 2; dp <= L_max; ++dp) {
          const double wt = ctx.wt_hi[dp - 2];
          const std::vector<LagSpan>& sp = ctx.spans_obs[dp - 1];
          double* col_base = A_view.colptr(dp - 2);
          for (std::size_t s = 0; s < sp.size(); ++s) {
            const arma::uword dst_lo = std::max(sp[s].s1, j0);
            const arma::uword dst_hi = std::min(sp[s].s1 + sp[s].len, j1);
            if (dst_lo >= dst_hi) continue;
            const arma::uword k_start = dst_lo - sp[s].s1;
            const arma::uword k_cnt = dst_hi - dst_lo;
            for (arma::uword kk = 0; kk < k_cnt; ++kk) {
              const double* __restrict__ src = MA.colptr(sp[s].s0 + k_start + kk);
              double* __restrict__ dst = col_base + (dst_lo - j0 + kk) * m;
              for (arma::uword r = 0; r < m; ++r) dst[r] += wt * src[r];
            }
          }
        }

        arma::mat B_view(dws.B_strip.memptr(), nrows, L_max, false, true);
        B_view.zeros();
        for (arma::uword d = 1; d <= L_max; ++d) {
          const std::vector<LagSpan>& sp_d = ctx.pd_has_diag[d - 1]
            ? ctx.spans_nodiag[d - 1]
            : ctx.spans_obs[d - 1];
          double* col_base = B_view.colptr(d - 1);
          for (arma::uword k = 0; k < jb; ++k) {
            const double* __restrict__ src = MB.colptr(j0 + k);
            double* __restrict__ dst = col_base + k * m;
            for (std::size_t s = 0; s < sp_d.size(); ++s) {
              const double* __restrict__ s_src = src + sp_d[s].s1;
              double* __restrict__ s_dst = dst + sp_d[s].s0;
              const arma::uword len = sp_d[s].len;
              for (arma::uword u = 0; u < len; ++u) s_dst[u] += s_src[u];
            }
          }
        }

        out[p] += A_view.t() * B_view;
      }
    }
    return out;
  }

  // Adaptive strip width keeping (A_view + B_view) inside ~6 MB L2/SLC cache
  const std::size_t tot_cols = static_cast<std::size_t>(n_A) * n_hi + static_cast<std::size_t>(n_B) * L_max;
  const std::size_t bytes_per_j = std::max<std::size_t>(1, static_cast<std::size_t>(m) * tot_cols * sizeof(double));
  const std::size_t target_cache_bytes = 6ULL * 1024ULL * 1024ULL;
  const arma::uword JBLK = static_cast<arma::uword>(
    std::min<std::size_t>(64, std::max<std::size_t>(8, target_cache_bytes / bytes_per_j))
  );

  arma::mat hi_all;
  if (use_full_dgemm) {
    hi_all.zeros(n_A * n_hi, n_B * L_max);
  } else {
    for (arma::uword p = 0; p < n_pairs; ++p) out[p].zeros(n_hi, L_max);
  }

  const std::size_t need_a_tot = static_cast<std::size_t>(m) * JBLK * n_A * n_hi;
  const std::size_t need_b_tot = static_cast<std::size_t>(m) * JBLK * n_B * L_max;
  if (dws.A_strip.n_elem < need_a_tot) dws.A_strip.set_size(m * JBLK, n_A * n_hi);
  if (dws.B_strip.n_elem < need_b_tot) dws.B_strip.set_size(m * JBLK, n_B * L_max);

  for (arma::uword j0 = 0; j0 < m; j0 += JBLK) {
    const arma::uword jb = std::min(JBLK, m - j0);
    const arma::uword j1 = j0 + jb;
    const arma::uword nrows = m * jb;

    arma::mat A_view(dws.A_strip.memptr(), nrows, n_A * n_hi, false, true);
    A_view.zeros();
    for (arma::uword ia = 0; ia < n_A; ++ia) {
      const arma::mat& MA = *MA_list[ia];
      for (arma::uword dp = 2; dp <= L_max; ++dp) {
        const double wt = ctx.wt_hi[dp - 2];
        const std::vector<LagSpan>& sp = ctx.spans_obs[dp - 1];
        double* col_base = A_view.colptr(ia * n_hi + (dp - 2));
        for (std::size_t s = 0; s < sp.size(); ++s) {
          const arma::uword dst_lo = std::max(sp[s].s1, j0);
          const arma::uword dst_hi = std::min(sp[s].s1 + sp[s].len, j1);
          if (dst_lo >= dst_hi) continue;
          const arma::uword k_start = dst_lo - sp[s].s1;
          const arma::uword k_cnt = dst_hi - dst_lo;
          for (arma::uword kk = 0; kk < k_cnt; ++kk) {
            const double* __restrict__ src = MA.colptr(sp[s].s0 + k_start + kk);
            double* __restrict__ dst = col_base + (dst_lo - j0 + kk) * m;
            for (arma::uword r = 0; r < m; ++r) dst[r] += wt * src[r];
          }
        }
      }
    }

    arma::mat B_view(dws.B_strip.memptr(), nrows, n_B * L_max, false, true);
    B_view.zeros();
    for (arma::uword ib = 0; ib < n_B; ++ib) {
      const arma::mat& MB = *MB_list[ib];
      for (arma::uword d = 1; d <= L_max; ++d) {
        const std::vector<LagSpan>& sp_d = ctx.pd_has_diag[d - 1]
          ? ctx.spans_nodiag[d - 1]
          : ctx.spans_obs[d - 1];
        double* col_base = B_view.colptr(ib * L_max + (d - 1));
        for (arma::uword k = 0; k < jb; ++k) {
          const double* __restrict__ src = MB.colptr(j0 + k);
          double* __restrict__ dst = col_base + k * m;
          for (std::size_t s = 0; s < sp_d.size(); ++s) {
            const double* __restrict__ s_src = src + sp_d[s].s1;
            double* __restrict__ s_dst = dst + sp_d[s].s0;
            const arma::uword len = sp_d[s].len;
            for (arma::uword u = 0; u < len; ++u) s_dst[u] += s_src[u];
          }
        }
      }
    }

    if (use_full_dgemm) {
      hi_all += A_view.t() * B_view;
    } else {
      for (arma::uword p = 0; p < n_pairs; ++p) {
        const arma::uword ia = tile_pairs[p].first;
        const arma::uword ib = tile_pairs[p].second;
        const arma::mat A_sub(A_view.colptr(ia * n_hi), nrows, n_hi, false, true);
        const arma::mat B_sub(B_view.colptr(ib * L_max), nrows, L_max, false, true);
        out[p] += A_sub.t() * B_sub;
      }
    }
  }

  if (use_full_dgemm) {
    for (arma::uword p = 0; p < n_pairs; ++p) {
      const arma::uword ia = tile_pairs[p].first;
      const arma::uword ib = tile_pairs[p].second;
      out[p] = hi_all.submat(ia * n_hi, ib * L_max, (ia + 1) * n_hi - 1, (ib + 1) * L_max - 1);
    }
  }
  return out;
}

inline void fill_pair_X_dense(
    const RunPairDesignCtx& ctx,
    const DenseStratumOps& A,
    const DenseStratumOps& B,
    const arma::mat* hi_mlag_opt,
    arma::mat& X_out,
    DensePairScratch& dws
) {
  const arma::uword m = ctx.m;
  const arma::uword L_max = ctx.L_max;
  const arma::uword n_hi = (L_max >= 2) ? (L_max - 1) : 0;
  X_out.zeros(ctx.n_obs, ctx.B_tot);
  if (m == 0) return;

  const arma::mat empty_f(m, 0);
  const std::vector<arma::uword> empty_targets;
  const bool fuse_inn = A.g_eq_m && B.g_eq_m && !ctx.act_j_inn.empty();

  if (fuse_inn) {
    eval_weighted_block_l1(
      ctx, A.M, B.M, ctx.f_inn_act, ctx.col_targets_inn, ctx.inn_targets_contig,
      true, ctx.include_mlag, X_out, dws
    );
  } else {
    eval_weighted_block_l1(
      ctx, A.M, B.M, empty_f, empty_targets, true,
      true, ctx.include_mlag, X_out, dws
    );
    if (!ctx.act_j_inn.empty()) {
      const arma::mat& GA = A.g_eq_m ? A.M : A.G;
      const arma::mat& GB = B.g_eq_m ? B.M : B.G;
      eval_weighted_block_l1(
        ctx, GA, GB, ctx.f_inn_act, ctx.col_targets_inn, ctx.inn_targets_contig,
        false, false, X_out, dws
      );
    }
  }

  if (!ctx.act_j_obs.empty()) {
    eval_weighted_block_l1(
      ctx, A.H, B.H, ctx.f_obs_act, ctx.col_targets_obs, ctx.obs_targets_contig,
      false, false, X_out, dws
    );
  }

  if (ctx.include_mlag && n_hi > 0 && hi_mlag_opt != nullptr &&
      hi_mlag_opt->n_rows == n_hi && hi_mlag_opt->n_cols == L_max) {
    X_out.submat(2 * m - 1, 1, 2 * m - 1 + n_hi - 1, L_max) = *hi_mlag_opt;
  }
}

inline bool should_use_dense_pair_engine(
    const RunPairDesignCtx& ctx,
    const std::vector<CompactStratumFac>& cf_vec,
    const std::vector<bool>& needed,
    arma::uword n_unique_pairs,
    arma::uword& tile_sz_out
) {
  tile_sz_out = 12;
  if (ctx.m == 0 || ctx.m > 2500 || n_unique_pairs == 0) return false;

  double sum_rank_squared = 0.0;
  std::size_t n_needed = 0;
  bool any_wb = false;
  for (std::size_t s = 0; s < cf_vec.size(); ++s) {
    if (!needed[s]) continue;
    const arma::uword rk = cf_vec[s].r_q + (cf_vec[s].has_woodbury ? cf_vec[s].k_w : 0);
    sum_rank_squared += static_cast<double>(rk) * rk;
    ++n_needed;
    if (cf_vec[s].has_woodbury && cf_vec[s].k_w > 0) any_wb = true;
  }

  // Factored contractions grow with rank squared. Dense operators grow with m squared,
  // but can reuse a column pass across dynamic covariates and stationary lags.
  const double lag_columns = ctx.include_mlag ? ctx.L_max : 1;
  const double reuse = std::min(4.0, 1.0 + (lag_columns - 1.0 +
    ctx.act_j_inn.size() + ctx.act_j_obs.size()) / 4.0);
  const double min_rank = n_unique_pairs < 4 ? 48.0 : 24.0;
  if (!n_needed || sum_rank_squared / n_needed <
      std::max(min_rank * min_rank, 6.0 * ctx.m / reuse)) return false;

  // Bound cached DenseStratumOps memory across (A_tile + B_tile) to <= ~384 MB.
  const std::size_t n_mats = 1 + (!ctx.act_j_obs.empty() ? 1 : 0) + ((any_wb && !ctx.act_j_inn.empty()) ? 1 : 0);
  const std::size_t bytes_per_stratum =
    n_mats * static_cast<std::size_t>(ctx.m) * static_cast<std::size_t>(ctx.m) * sizeof(double);
  const std::size_t budget_bytes = 384ULL * 1024ULL * 1024ULL;
  const std::size_t denom = std::max<std::size_t>(1, 2 * bytes_per_stratum);
  std::size_t tsz = budget_bytes / denom;
  if (tsz == 0) return false;
  if (tsz > 24) tsz = 24;
  tile_sz_out = static_cast<arma::uword>(tsz);
  return true;
}

// Generic single-threaded 2D-tiled dense pair-design driver shared by batch design building and exact non-HAC fitting.
// For each unique (sa0, sb0) pair, invokes callback(sa0, sb0, pair_group_idx, X_mat).
template <typename PairCallback>
inline void run_dense_pair_tiles(
    const RunPairDesignCtx& ctx,
    const std::vector<CompactStratumFac>& cf_vec,
    const std::vector<arma::uword>& uniq_sa,
    const std::vector<arma::uword>& uniq_sb,
    arma::uword tile_sz,
    PairCallback&& on_pair
) {
  const arma::uword S_cnt = static_cast<arma::uword>(cf_vec.size());
  const arma::uword n_up = static_cast<arma::uword>(uniq_sa.size());
  if (n_up == 0 || ctx.m == 0) return;

  const bool need_G = !ctx.act_j_inn.empty();
  const bool need_H = !ctx.act_j_obs.empty();
  const arma::uword n_hi = (ctx.L_max >= 2) ? (ctx.L_max - 1) : 0;

  bool any_wb = false;
  for (std::size_t s = 0; s < cf_vec.size(); ++s) {
    if (cf_vec[s].has_woodbury && cf_vec[s].k_w > 0) {
      any_wb = true;
      break;
    }
  }
  const std::size_t n_mats = 1 + (need_H ? 1 : 0) + ((any_wb && need_G) ? 1 : 0);
  const std::size_t bytes_per_stratum = std::max<std::size_t>(
    1, n_mats * static_cast<std::size_t>(ctx.m) * static_cast<std::size_t>(ctx.m) * sizeof(double)
  );
  const std::size_t budget_bytes = 384ULL * 1024ULL * 1024ULL;
  const std::size_t max_cached_strata = std::min<std::size_t>(
    48, std::max<std::size_t>(2 * tile_sz, budget_bytes / bytes_per_stratum)
  );

  // Snake (boustrophedon) tb ordering across ta bands maximizes cross-band B-cache hits
  std::vector<arma::uword> p_ord(n_up);
  for (arma::uword p = 0; p < n_up; ++p) p_ord[p] = p;
  std::sort(p_ord.begin(), p_ord.end(), [&](arma::uword i, arma::uword j) {
    const arma::uword ta_i = uniq_sa[i] / tile_sz, ta_j = uniq_sa[j] / tile_sz;
    if (ta_i != ta_j) return ta_i < ta_j;
    const arma::uword tb_i = uniq_sb[i] / tile_sz, tb_j = uniq_sb[j] / tile_sz;
    if (tb_i != tb_j) return (ta_i & 1U) ? (tb_i > tb_j) : (tb_i < tb_j);
    if (uniq_sa[i] != uniq_sa[j]) return uniq_sa[i] < uniq_sa[j];
    return uniq_sb[i] < uniq_sb[j];
  });

  // Fixed-capacity pointer-stable LRU cache of B DenseStratumOps across ta bands within the 384 MB budget
  std::vector<DenseStratumOps> b_pool(max_cached_strata);
  std::vector<int> b_pool_id(max_cached_strata, -1);
  std::vector<uint64_t> b_pool_stamp(max_cached_strata, 0);
  std::vector<int> b_pool_for_s(S_cnt, -1);
  std::size_t b_pool_live = 0;
  uint64_t lru_clock = 0;

  auto evict_b_slot = [&](std::size_t sl) {
    const int old_id = b_pool_id[sl];
    if (old_id >= 0) {
      b_pool_for_s[static_cast<std::size_t>(old_id)] = -1;
      b_pool_id[sl] = -1;
      b_pool_stamp[sl] = 0;
      b_pool[sl] = DenseStratumOps();
      if (b_pool_live > 0) --b_pool_live;
    }
  };

  std::vector<int> a_slot(S_cnt, -1), b_slot(S_cnt, -1);
  arma::mat X_buf;
  DensePairScratch dws;

  arma::uword band_start = 0;
  while (band_start < n_up) {
    const arma::uword ta = uniq_sa[p_ord[band_start]] / tile_sz;
    arma::uword band_end = band_start + 1;
    while (band_end < n_up && (uniq_sa[p_ord[band_end]] / tile_sz) == ta) ++band_end;
    const arma::uword next_min_s = (band_end < n_up) ? uniq_sa[p_ord[band_end]] : S_cnt;

    // Collect unique A strata in this ta band and trim b_pool if needed to stay within max_cached_strata
    std::vector<arma::uword> band_a_ids;
    for (arma::uword u = band_start; u < band_end; ++u) {
      const arma::uword a_id = uniq_sa[p_ord[u]];
      if (a_slot[a_id] < 0) {
        a_slot[a_id] = static_cast<int>(band_a_ids.size());
        band_a_ids.push_back(a_id);
      }
    }
    const std::size_t b_cap_band = (max_cached_strata > band_a_ids.size())
      ? std::max<std::size_t>(tile_sz, max_cached_strata - band_a_ids.size())
      : tile_sz;

    std::vector<DenseStratumOps> band_a_ops(band_a_ids.size());
    for (std::size_t i = 0; i < band_a_ids.size(); ++i) {
      const arma::uword a_id = band_a_ids[i];
      if (b_pool_for_s[a_id] >= 0) {
        const std::size_t sl = static_cast<std::size_t>(b_pool_for_s[a_id]);
        band_a_ops[i] = std::move(b_pool[sl]);
        evict_b_slot(sl);
      } else {
        band_a_ops[i] = build_dense_stratum_ops(cf_vec[a_id], need_G, need_H);
      }
    }

    arma::uword t_start = band_start;
    while (t_start < band_end) {
      const arma::uword tb = uniq_sb[p_ord[t_start]] / tile_sz;
      arma::uword t_end = t_start + 1;
      while (t_end < band_end && (uniq_sb[p_ord[t_end]] / tile_sz) == tb) ++t_end;

      // Resolve B strata from band_a_ops or persistent cross-band b_pool
      std::vector<arma::uword> tile_b_ids;
      std::vector<const DenseStratumOps*> b_ptr_for_id;
      for (arma::uword u = t_start; u < t_end; ++u) {
        const arma::uword b_id = uniq_sb[p_ord[u]];
        if (b_slot[b_id] < 0) {
          b_slot[b_id] = static_cast<int>(tile_b_ids.size());
          tile_b_ids.push_back(b_id);
        }
      }
      b_ptr_for_id.resize(tile_b_ids.size(), nullptr);
      for (std::size_t j = 0; j < tile_b_ids.size(); ++j) {
        const arma::uword b_id = tile_b_ids[j];
        if (a_slot[b_id] >= 0) {
          b_ptr_for_id[j] = &band_a_ops[static_cast<std::size_t>(a_slot[b_id])];
        } else if (b_pool_for_s[b_id] >= 0) {
          const std::size_t sl = static_cast<std::size_t>(b_pool_for_s[b_id]);
          b_pool_stamp[sl] = ++lru_clock;
          b_ptr_for_id[j] = &b_pool[sl];
        } else {
          // Find a free slot or evict (preferring b_id < next_min_s and never evicting another b_id in this tile!)
          std::size_t use_sl = max_cached_strata;
          if (b_pool_live < b_cap_band) {
            for (std::size_t sl = 0; sl < max_cached_strata; ++sl) {
              if (b_pool_id[sl] < 0) { use_sl = sl; break; }
            }
          }
          if (use_sl == max_cached_strata) {
            bool best_dead = false;
            uint64_t best_st = std::numeric_limits<uint64_t>::max();
            for (std::size_t sl = 0; sl < max_cached_strata; ++sl) {
              const int cid = b_pool_id[sl];
              if (cid < 0) continue;
              if (b_slot[static_cast<std::size_t>(cid)] >= 0) continue; // pinned by current tile!
              const bool is_dead = (static_cast<arma::uword>(cid) < next_min_s);
              if (use_sl == max_cached_strata || (is_dead && !best_dead) ||
                  (is_dead == best_dead && b_pool_stamp[sl] < best_st)) {
                use_sl = sl;
                best_dead = is_dead;
                best_st = b_pool_stamp[sl];
              }
            }
            if (use_sl < max_cached_strata) evict_b_slot(use_sl);
          }
          if (use_sl == max_cached_strata) {
            // Fallback if b_cap_band was tight: use any empty slot
            for (std::size_t sl = 0; sl < max_cached_strata; ++sl) {
              if (b_pool_id[sl] < 0) { use_sl = sl; break; }
            }
          }
          b_pool[use_sl] = build_dense_stratum_ops(cf_vec[b_id], need_G, need_H);
          b_pool_id[use_sl] = static_cast<int>(b_id);
          b_pool_stamp[use_sl] = ++lru_clock;
          b_pool_for_s[b_id] = static_cast<int>(use_sl);
          ++b_pool_live;
          b_ptr_for_id[j] = &b_pool[use_sl];
        }
      }

      // Compute strip-batched high-lag stationary blocks for all active pairs in this tile
      std::vector<arma::mat> hi_blocks;
      if (ctx.include_mlag && n_hi > 0) {
        std::vector<arma::uword> tile_a_ids;
        std::vector<int> local_a_pos(band_a_ids.size(), -1);
        std::vector<std::pair<arma::uword, arma::uword>> tile_pairs;
        tile_pairs.reserve(t_end - t_start);
        for (arma::uword u = t_start; u < t_end; ++u) {
          const arma::uword pid = p_ord[u];
          const std::size_t a_band_idx = static_cast<std::size_t>(a_slot[uniq_sa[pid]]);
          if (local_a_pos[a_band_idx] < 0) {
            local_a_pos[a_band_idx] = static_cast<int>(tile_a_ids.size());
            tile_a_ids.push_back(a_band_idx);
          }
          const arma::uword ia_loc = static_cast<arma::uword>(local_a_pos[a_band_idx]);
          const arma::uword ib_loc = static_cast<arma::uword>(b_slot[uniq_sb[pid]]);
          tile_pairs.emplace_back(ia_loc, ib_loc);
        }
        std::vector<const arma::mat*> MA_list(tile_a_ids.size()), MB_list(tile_b_ids.size());
        for (std::size_t i = 0; i < tile_a_ids.size(); ++i) MA_list[i] = &band_a_ops[tile_a_ids[i]].M;
        for (std::size_t j = 0; j < tile_b_ids.size(); ++j) MB_list[j] = &b_ptr_for_id[j]->M;
        hi_blocks = eval_mlag_hi_tile_batched(ctx, MA_list, MB_list, tile_pairs, dws);
      }

      for (arma::uword u = t_start; u < t_end; ++u) {
        const arma::uword pid = p_ord[u];
        const arma::uword a_id = uniq_sa[pid];
        const arma::uword b_id = uniq_sb[pid];
        const DenseStratumOps& A_op = band_a_ops[static_cast<std::size_t>(a_slot[a_id])];
        const DenseStratumOps& B_op = *b_ptr_for_id[static_cast<std::size_t>(b_slot[b_id])];
        const arma::mat* hi_ptr = (!hi_blocks.empty()) ? &hi_blocks[u - t_start] : nullptr;
        fill_pair_X_dense(ctx, A_op, B_op, hi_ptr, X_buf, dws);
        on_pair(a_id, b_id, pid, X_buf);
      }

      for (std::size_t j = 0; j < tile_b_ids.size(); ++j) b_slot[tile_b_ids[j]] = -1;
      t_start = t_end;
    }

    // Donate any band_a_ops strata that may appear as B strata in future bands (a_id >= next_min_s)
    for (std::size_t i = 0; i < band_a_ids.size(); ++i) {
      const arma::uword a_id = band_a_ids[i];
      a_slot[a_id] = -1;
      if (a_id >= next_min_s && b_pool_for_s[a_id] < 0 && b_pool_live < max_cached_strata) {
        for (std::size_t sl = 0; sl < max_cached_strata; ++sl) {
          if (b_pool_id[sl] < 0) {
            b_pool[sl] = std::move(band_a_ops[i]);
            b_pool_id[sl] = static_cast<int>(a_id);
            b_pool_stamp[sl] = ++lru_clock;
            b_pool_for_s[a_id] = static_cast<int>(sl);
            ++b_pool_live;
            break;
          }
        }
      }
    }
    band_start = band_end;
  }
}

} // namespace

// [[Rcpp::export]]
arma::mat poet_build_pair_X_factored_cpp(
    const Rcpp::List& fac_A_r,
    const Rcpp::List& fac_B_r,
    const Rcpp::IntegerVector& adj_idx1,
    const Rcpp::List& lag_pairs,
    const arma::mat& f_dyn_inn,
    const arma::mat& f_dyn_obs,
    int L_max_in,
    bool include_mlag = true
) {
  StratumFactors A = parse_stratum_factors(fac_A_r);
  const StratumFactors B = parse_stratum_factors(fac_B_r);
  const RunPairDesignCtx ctx = init_run_pair_design_ctx(
    A.m, adj_idx1, lag_pairs, f_dyn_inn, f_dyn_obs, L_max_in, include_mlag
  );
  if (ctx.m == 0) return arma::mat(0, ctx.B_tot);
  LeftStratumCache lc;
  populate_left_stratum_cache(lc, 0, std::move(A), ctx);
  PairDesignScratch ws;
  arma::mat X_out;
  fill_pair_X_from_ctx(ctx, lc, B, X_out, ws);
  return X_out;
}

// [[Rcpp::export]]
Rcpp::List poet_build_pair_designs_batch_cpp(
    const Rcpp::List& op_fac_strata,
    const Rcpp::IntegerVector& adj_idx1,
    const Rcpp::List& lag_pairs,
    const arma::mat& f_dyn_inn,
    const arma::mat& f_dyn_obs,
    int L_max_in,
    const Rcpp::IntegerVector& sa_idx1,
    const Rcpp::IntegerVector& sb_idx1,
    bool include_mlag = true
) {
  const arma::uword S_cnt = static_cast<arma::uword>(op_fac_strata.size());
  const arma::uword n_req = static_cast<arma::uword>(sa_idx1.size());
  Rcpp::List out(n_req);
  if (n_req == 0) return out;

  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword B_tot_empty = (L_max + 1) + 2 * f_dyn_obs.n_cols;
  if (S_cnt == 0) {
    for (arma::uword k = 0; k < n_req; ++k) {
      out[k] = Rcpp::NumericMatrix(0, static_cast<int>(B_tot_empty));
    }
    return out;
  }

  Rcpp::List fac0 = Rcpp::as<Rcpp::List>(op_fac_strata[0]);
  const arma::uword m = static_cast<arma::uword>(std::max(0, Rcpp::as<int>(fac0["m"])));
  const RunPairDesignCtx ctx = init_run_pair_design_ctx(
    m, adj_idx1, lag_pairs, f_dyn_inn, f_dyn_obs, L_max_in, include_mlag
  );
  if (m == 0) {
    for (arma::uword k = 0; k < n_req; ++k) {
      out[k] = Rcpp::NumericMatrix(0, static_cast<int>(ctx.B_tot));
    }
    return out;
  }

  std::vector<bool> needed(S_cnt, false);
  std::vector<arma::uword> sa0_vec(n_req), sb0_vec(n_req);
  for (arma::uword k = 0; k < n_req; ++k) {
    arma::uword sa0 = std::min(S_cnt - 1, static_cast<arma::uword>(std::max(1, sa_idx1[k]) - 1));
    arma::uword sb0 = std::min(S_cnt - 1, static_cast<arma::uword>(std::max(1, sb_idx1[k]) - 1));
    if (ctx.all_pd_sym && sa0 > sb0) std::swap(sa0, sb0);
    sa0_vec[k] = sa0;
    sb0_vec[k] = sb0;
    needed[sa0] = true;
    needed[sb0] = true;
  }

  std::vector<CompactStratumFac> cf_vec(S_cnt);
  for (arma::uword s = 0; s < S_cnt; ++s) {
    if (needed[s]) {
      cf_vec[s] = parse_compact_stratum_factors(Rcpp::as<Rcpp::List>(op_fac_strata[s]));
    }
  }

  std::vector<arma::uword> ord(n_req);
  for (arma::uword k = 0; k < n_req; ++k) ord[k] = k;
  std::sort(ord.begin(), ord.end(), [&](arma::uword i, arma::uword j) {
    if (sa0_vec[i] != sa0_vec[j]) return sa0_vec[i] < sa0_vec[j];
    if (sb0_vec[i] != sb0_vec[j]) return sb0_vec[i] < sb0_vec[j];
    return i < j;
  });

  // Group duplicate (sa0, sb0) requests
  std::vector<arma::uword> uniq_sa, uniq_sb;
  std::vector<std::pair<arma::uword, arma::uword>> uniq_ranges;
  for (arma::uword idx = 0; idx < n_req; ) {
    const arma::uword sa0 = sa0_vec[ord[idx]];
    const arma::uword sb0 = sb0_vec[ord[idx]];
    arma::uword idx_end = idx + 1;
    while (idx_end < n_req && sa0_vec[ord[idx_end]] == sa0 && sb0_vec[ord[idx_end]] == sb0) {
      ++idx_end;
    }
    uniq_sa.push_back(sa0);
    uniq_sb.push_back(sb0);
    uniq_ranges.emplace_back(idx, idx_end);
    idx = idx_end;
  }

  arma::uword tile_sz = 12;
  if (should_use_dense_pair_engine(ctx, cf_vec, needed, static_cast<arma::uword>(uniq_sa.size()), tile_sz)) {
    run_dense_pair_tiles(
      ctx, cf_vec, uniq_sa, uniq_sb, tile_sz,
      [&](arma::uword /*sa0*/, arma::uword /*sb0*/, arma::uword pid, const arma::mat& X_buf) {
        Rcpp::NumericMatrix xm = Rcpp::no_init_matrix(
          static_cast<int>(ctx.n_obs), static_cast<int>(ctx.B_tot)
        );
        if (X_buf.n_elem > 0) {
          std::memcpy(REAL(xm), X_buf.memptr(), static_cast<std::size_t>(X_buf.n_elem) * sizeof(double));
        }
        const arma::uword r0 = uniq_ranges[pid].first;
        const arma::uword r1 = uniq_ranges[pid].second;
        for (arma::uword u = r0; u < r1; ++u) out[ord[u]] = xm;
      }
    );
    return out;
  }

  // Hoisted factored path with bounded-RAM RightStratumCache (reusing both StratumFactors and J_QB_obs)
  LeftStratumCache lc;
  PairDesignScratch ws;
  arma::uword sum_rk = 0, cnt_rk = 0;
  for (arma::uword s = 0; s < S_cnt; ++s) {
    if (needed[s]) { sum_rk += std::max<arma::uword>(1, cf_vec[s].r_q + cf_vec[s].k_w); ++cnt_rk; }
  }
  const std::size_t avg_rk = cnt_rk ? static_cast<std::size_t>(sum_rk / cnt_rk) : 32;
  const std::size_t bytes_per_rc = std::max<std::size_t>(
    1, static_cast<std::size_t>(m) * avg_rk * (3 + ctx.L_max) * sizeof(double)
  );
  const std::size_t max_rc_cache = std::min<std::size_t>(
    S_cnt, std::max<std::size_t>(32, (192ULL * 1024ULL * 1024ULL) / bytes_per_rc)
  );
  std::vector<int> rc_slot(S_cnt, -1);
  std::vector<RightStratumCache> rc_cache;
  rc_cache.reserve(max_rc_cache);
  RightStratumCache rc_b_tmp;
  arma::mat X_buf;

  for (std::size_t pid = 0; pid < uniq_sa.size(); ++pid) {
    const arma::uword sa0 = uniq_sa[pid];
    const arma::uword sb0 = uniq_sb[pid];
    if (sa0 != lc.s_idx) {
      if (rc_slot[sa0] >= 0) {
        StratumFactors sf_copy = rc_cache[static_cast<std::size_t>(rc_slot[sa0])].sf;
        populate_left_stratum_cache(lc, sa0, std::move(sf_copy), ctx);
      } else {
        populate_left_stratum_cache(lc, sa0, expand_stratum_factors(cf_vec[sa0]), ctx);
      }
    }
    const StratumFactors* b_ptr = nullptr;
    RightStratumCache* rc_ptr = nullptr;
    if (sb0 == sa0) {
      b_ptr = &lc.sf;
    } else if (rc_slot[sb0] >= 0) {
      rc_ptr = &rc_cache[static_cast<std::size_t>(rc_slot[sb0])];
      b_ptr = &rc_ptr->sf;
    } else if (rc_cache.size() < max_rc_cache) {
      rc_slot[sb0] = static_cast<int>(rc_cache.size());
      RightStratumCache rc_new;
      rc_new.sf = expand_stratum_factors(cf_vec[sb0]);
      rc_cache.push_back(std::move(rc_new));
      rc_ptr = &rc_cache.back();
      b_ptr = &rc_ptr->sf;
    } else {
      rc_b_tmp = RightStratumCache();
      rc_b_tmp.sf = expand_stratum_factors(cf_vec[sb0]);
      rc_ptr = &rc_b_tmp;
      b_ptr = &rc_b_tmp.sf;
    }
    fill_pair_X_from_ctx(ctx, lc, *b_ptr, X_buf, ws, rc_ptr);
    Rcpp::NumericMatrix xm = Rcpp::no_init_matrix(
      static_cast<int>(ctx.n_obs), static_cast<int>(ctx.B_tot)
    );
    if (X_buf.n_elem > 0) {
      std::memcpy(REAL(xm), X_buf.memptr(), static_cast<std::size_t>(X_buf.n_elem) * sizeof(double));
    }
    const arma::uword r0 = uniq_ranges[pid].first;
    const arma::uword r1 = uniq_ranges[pid].second;
    for (arma::uword u = r0; u < r1; ++u) out[ord[u]] = xm;
  }

  return out;
}

// [[Rcpp::export]]
arma::mat poet_extract_Xty_diag_cpp(
    const Rcpp::List& E_runs,
    const Rcpp::List& X_diag_runs,
    const Rcpp::IntegerVector& sig_idx,
    const Rcpp::List& adj_idx1_runs,
    const Rcpp::List& lag_pairs_runs,
    int L_max_in,
    int B_tot_in
) {
  const arma::uword n_runs = static_cast<arma::uword>(E_runs.size());
  const arma::uword P = static_cast<arma::uword>(sig_idx.size());
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword B_tot = static_cast<arma::uword>(B_tot_in);

  arma::mat Xty_diag(B_tot, P, arma::fill::zeros);
  if (n_runs == 0 || P == 0) return Xty_diag;

  for (arma::uword r = 0; r < n_runs; ++r) {
    Rcpp::NumericMatrix E_nm = Rcpp::as<Rcpp::NumericMatrix>(E_runs[r]);
    const arma::mat E_r(E_nm.begin(), static_cast<arma::uword>(E_nm.nrow()),
                        static_cast<arma::uword>(E_nm.ncol()), false, true);
    const Rcpp::List X_list_r = Rcpp::as<Rcpp::List>(X_diag_runs[r]);
    const arma::uvec adj_idx0 = to_zero_based_uvec(Rcpp::as<Rcpp::IntegerVector>(adj_idx1_runs[r]));
    const std::vector<arma::umat> lag_pairs0 = to_zero_based_lag_pairs(Rcpp::as<Rcpp::List>(lag_pairs_runs[r]), L_max);
    const arma::uword m = E_r.n_rows;

    const arma::uword G_sig = static_cast<arma::uword>(X_list_r.size());
    std::vector<arma::mat> X_views(G_sig);
    for (arma::uword a = 0; a < G_sig; ++a) {
      Rcpp::NumericMatrix X_nm = Rcpp::as<Rcpp::NumericMatrix>(X_list_r[a]);
      X_views[a] = arma::mat(X_nm.begin(), static_cast<arma::uword>(X_nm.nrow()),
                             static_cast<arma::uword>(X_nm.ncol()), false, true);
    }

    for (arma::uword g = 0; g < P; ++g) {
      const arma::uword ag = static_cast<arma::uword>(std::max(1, sig_idx[g]) - 1);
      if (ag >= G_sig || g >= E_r.n_cols || m == 0) continue;
      const double* eg = E_r.colptr(g);
      const arma::vec yr = extract_y_vec_impl(eg, eg, m, adj_idx0, lag_pairs0, L_max);
      Xty_diag.col(g) += X_views[ag].t() * yr;
    }
  }

  return Xty_diag;
}

// [[Rcpp::export]]
Rcpp::List poet_fit_pair_batch_cpp(
    const Rcpp::List& E_runs,
    const Rcpp::List& adj_idx1_runs,
    const Rcpp::List& lag_pairs_runs,
    const Rcpp::List& slot_XtX_list,
    const Rcpp::List& slot_X_runs_list,
    const arma::mat& A_tie_use,
    int L_max_in,
    int L_act_in,
    int M_dyn_in,
    int M_core_in,
    const Rcpp::IntegerVector& vc_col_idx,
    const arma::vec& sig0_sd,
    const arma::mat& R_poet,
    const Rcpp::IntegerVector& pair_g,
    const Rcpp::IntegerVector& pair_h,
    const Rcpp::IntegerVector& pair_slot,
    const Rcpp::LogicalVector& pair_do_hac,
    const Rcpp::LogicalVector& pair_has_rhs,
    const arma::mat& rhs_override
) {
  const arma::uword n_runs = static_cast<arma::uword>(E_runs.size());
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword L_act = static_cast<arma::uword>(L_act_in);
  const arma::uword M_dyn = static_cast<arma::uword>(M_dyn_in);
  const arma::uword M_core = static_cast<arma::uword>(M_core_in);
  const arma::uword n_p = L_act + M_dyn;
  const arma::uword B_tot = A_tie_use.n_rows;
  const arma::uword n_vc = static_cast<arma::uword>(vc_col_idx.size());
  const arma::uword n_slots = static_cast<arma::uword>(slot_XtX_list.size());
  const arma::uword n_pairs = static_cast<arma::uword>(pair_g.size());

  std::vector<arma::mat> E_vec(n_runs);
  std::vector<arma::uvec> adj_vec(n_runs);
  std::vector<std::vector<arma::umat>> lp_vec(n_runs);
  for (arma::uword r = 0; r < n_runs; ++r) {
    Rcpp::NumericMatrix E_nm = Rcpp::as<Rcpp::NumericMatrix>(E_runs[r]);
    E_vec[r] = arma::mat(E_nm.begin(), static_cast<arma::uword>(E_nm.nrow()),
                         static_cast<arma::uword>(E_nm.ncol()), false, true);
    adj_vec[r] = to_zero_based_uvec(Rcpp::as<Rcpp::IntegerVector>(adj_idx1_runs[r]));
    lp_vec[r] = to_zero_based_lag_pairs(Rcpp::as<Rcpp::List>(lag_pairs_runs[r]), L_max);
  }

  arma::uvec idx_sc(L_act + M_core);
  for (arma::uword i = 0; i < L_act + M_core; ++i) idx_sc(i) = i;
  arma::uvec idx_vc(n_vc);
  for (arma::uword j = 0; j < n_vc; ++j) {
    idx_vc(j) = L_act + static_cast<arma::uword>(std::max(1, vc_col_idx[j]) - 1);
  }

  // Determine per-slot usage so X_runs views are only bound when needed and X_rt_runs
  // is only materialized for slots referenced by at least one HAC pair.
  std::vector<bool> slot_needs_X(n_slots, false);
  std::vector<bool> slot_needs_hac(n_slots, false);
  for (arma::uword p = 0; p < n_pairs; ++p) {
    const arma::uword s = static_cast<arma::uword>(std::max(1, pair_slot[p]) - 1);
    if (s >= n_slots) continue;
    const bool do_hac = (pair_do_hac[p] == TRUE);
    const bool has_rhs = (pair_has_rhs[p] == TRUE);
    if (!has_rhs || do_hac) slot_needs_X[s] = true;
    if (do_hac) slot_needs_hac[s] = true;
  }

  struct SlotCache {
    bool has_act = false;
    arma::uword n_act = 0;
    arma::mat XtX_t_inv;
    arma::mat R_sd;
    arma::mat XtX_stat_inv;
    arma::mat inv_sc;
    arma::mat R_cv;
    std::vector<arma::mat> X_runs;
    std::vector<arma::mat> X_rt_runs;
  };

  std::vector<SlotCache> slots(n_slots);
  for (arma::uword s = 0; s < n_slots; ++s) {
    SlotCache& sc = slots[s];
    const arma::mat XtX = Rcpp::as<arma::mat>(slot_XtX_list[s]);
    const arma::mat XtX_t = A_tie_use.t() * XtX * A_tie_use;
    sc.XtX_stat_inv = damped_sym_inv(XtX.submat(0, 0, L_act - 1, L_act - 1), 1e-8);

    const arma::uvec act_k = arma::find(XtX_t.diag() > 1e-8);
    sc.n_act = act_k.n_elem;
    sc.has_act = (sc.n_act > 0);
    sc.XtX_t_inv.zeros(n_p, n_p);
    sc.R_sd.zeros(L_act, M_dyn);
    sc.R_cv.zeros(M_core, n_vc);

    if (sc.has_act) {
      sc.XtX_t_inv.submat(act_k, act_k) = damped_sym_inv(XtX_t.submat(act_k, act_k), 1e-8);
      if (M_dyn > 0) {
        const arma::mat XtX_ss_inv = damped_sym_inv(XtX_t.submat(0, 0, L_act - 1, L_act - 1), 1e-8);
        sc.R_sd = XtX_ss_inv * XtX_t.submat(0, L_act, L_act - 1, n_p - 1);
      }

      if (n_vc >= 1 && M_core > 0) {
        sc.inv_sc = damped_sym_inv(XtX_t.submat(idx_sc, idx_sc), 1e-8);
        const arma::mat R_sc_vc = sc.inv_sc * XtX_t.submat(idx_sc, idx_vc);
        sc.R_cv = R_sc_vc.rows(L_act, L_act + M_core - 1);
      }
    }

    if (slot_needs_X[s] && static_cast<R_xlen_t>(s) < slot_X_runs_list.size() && !Rf_isNull(slot_X_runs_list[s])) {
      const Rcpp::List X_r_list = Rcpp::as<Rcpp::List>(slot_X_runs_list[s]);
      sc.X_runs.resize(n_runs);
      const bool build_rt = slot_needs_hac[s] && sc.has_act && (sc.n_act > L_act) && (M_dyn > 0);
      if (build_rt) sc.X_rt_runs.resize(n_runs);
      for (arma::uword r = 0; r < n_runs; ++r) {
        Rcpp::NumericMatrix X_nm = Rcpp::as<Rcpp::NumericMatrix>(X_r_list[r]);
        sc.X_runs[r] = arma::mat(X_nm.begin(), static_cast<arma::uword>(X_nm.nrow()),
                                 static_cast<arma::uword>(X_nm.ncol()), false, true);
        if (build_rt) {
          sc.X_rt_runs[r] = sc.X_runs[r] * A_tie_use;
        }
      }
    }
  }

  arma::mat b_dyn_mat(M_dyn, n_pairs, arma::fill::zeros);
  arma::mat v_dyn_mat(M_dyn, n_pairs, arma::fill::zeros);
  arma::mat v_gauss_mat(M_dyn, n_pairs, arma::fill::zeros);
  arma::mat gam_unc_mat(L_act, n_pairs, arma::fill::zeros);
  arma::mat R_sd_flat(L_act * M_dyn, n_pairs, arma::fill::zeros);
  arma::mat R_cv_flat(M_core * n_vc, n_pairs, arma::fill::zeros);
  arma::mat b_core_al_mat(M_core, n_pairs, arma::fill::zeros);
  arma::mat v_core_al_mat(M_core, n_pairs, arma::fill::zeros);

  const arma::mat A_tie_t = A_tie_use.t();

  for (arma::uword p = 0; p < n_pairs; ++p) {
    const arma::uword g = static_cast<arma::uword>(std::max(1, pair_g[p]) - 1);
    const arma::uword h = static_cast<arma::uword>(std::max(1, pair_h[p]) - 1);
    const arma::uword s = static_cast<arma::uword>(std::max(1, pair_slot[p]) - 1);
    if (s >= n_slots) continue;
    const bool do_hac = (pair_do_hac[p] == TRUE);
    const bool has_rhs = (pair_has_rhs[p] == TRUE);
    const SlotCache& sc = slots[s];

    arma::vec rhs_full(B_tot, arma::fill::zeros);
    if (has_rhs) {
      rhs_full = rhs_override.col(p);
    } else {
      for (arma::uword r = 0; r < n_runs; ++r) {
        if (g >= E_vec[r].n_cols || h >= E_vec[r].n_cols) continue;
        const arma::uword m = E_vec[r].n_rows;
        const arma::vec yr = extract_y_vec_impl(
          E_vec[r].colptr(g), E_vec[r].colptr(h), m, adj_vec[r], lp_vec[r], L_max
        );
        rhs_full += sc.X_runs[r].t() * yr;
      }
    }

    gam_unc_mat.col(p) = sc.XtX_stat_inv * rhs_full.head(L_act);
    if (!sc.has_act || M_dyn == 0) continue;

    const arma::vec rhs_t = A_tie_t * rhs_full;
    const arma::vec b_t = sc.XtX_t_inv * rhs_t;
    b_dyn_mat.col(p) = b_t.subvec(L_act, n_p - 1);
    R_sd_flat.col(p) = arma::vectorise(sc.R_sd);

    if (M_core > 0) {
      arma::vec b_core_al = b_t.subvec(L_act, L_act + M_core - 1);
      if (n_vc >= 1) {
        R_cv_flat.col(p) = arma::vectorise(sc.R_cv);
        const arma::vec b_sc = sc.inv_sc * rhs_t.head(L_act + M_core);
        b_core_al = b_sc.subvec(L_act, L_act + M_core - 1);
      }
      b_core_al_mat.col(p) = b_core_al;
    }

    const double r_gh = R_poet(g, h);
    const double v_scale = (1.0 + r_gh * r_gh) * (sig0_sd(g) * sig0_sd(g)) * (sig0_sd(h) * sig0_sd(h));
    for (arma::uword j = 0; j < M_dyn; ++j) {
      v_gauss_mat(j, p) = v_scale * sc.XtX_t_inv(L_act + j, L_act + j);
    }

    if (!do_hac || sc.n_act <= L_act) {
      v_dyn_mat.col(p) = v_gauss_mat.col(p);
      if (n_vc >= 1) {
        for (arma::uword jc = 0; jc < M_core; ++jc) {
          v_core_al_mat(jc, p) = v_scale * sc.inv_sc(L_act + jc, L_act + jc);
        }
      } else {
        v_core_al_mat.col(p) = v_gauss_mat.col(p).head(M_core);
      }
      continue;
    }

    const arma::vec th_full = A_tie_use * b_t;
    arma::mat meat_t(n_p, n_p, arma::fill::zeros);
    for (arma::uword r = 0; r < n_runs; ++r) {
      const arma::uword m = E_vec[r].n_rows;
      const arma::mat& X_r = sc.X_runs[r];
      const arma::mat& X_rt = sc.X_rt_runs[r];
      const arma::vec y_r = extract_y_vec_impl(
        E_vec[r].colptr(g), E_vec[r].colptr(h), m, adj_vec[r], lp_vec[r], L_max
      );
      const arma::vec u_r = y_r - X_r * th_full;

      arma::mat S_t = X_rt.rows(0, m - 1);
      S_t.each_col() %= u_r.head(m);
      if (m >= 2) {
        arma::mat S_l1 = X_rt.rows(m, 2 * m - 2);
        S_l1.each_col() %= u_r.subvec(m, 2 * m - 2);
        S_t.rows(1, m - 1) += S_l1;
      }
      meat_t += S_t.t() * S_t;

      if (X_rt.n_rows >= 2 * m) {
        for (arma::uword rr = 2 * m - 1; rr < X_rt.n_rows; ++rr) {
          const arma::rowvec xr_u = X_rt.row(rr) * u_r(rr);
          meat_t += xr_u.t() * xr_u;
        }
      }

      for (arma::uword lh = 1; lh <= 3; ++lh) {
        if (m > lh + 2) {
          const double wb_h = 1.0 - static_cast<double>(lh) / 4.0;
          const arma::mat Gm = S_t.rows(lh, m - 1).t() * S_t.rows(0, m - lh - 1);
          meat_t += wb_h * (Gm + Gm.t());
        }
      }
    }

    const arma::mat V_t = sc.XtX_t_inv * meat_t * sc.XtX_t_inv;
    for (arma::uword j = 0; j < M_dyn; ++j) {
      v_dyn_mat(j, p) = V_t(L_act + j, L_act + j);
    }
    if (n_vc >= 1) {
      const arma::mat V_sc = sc.inv_sc * meat_t.submat(idx_sc, idx_sc) * sc.inv_sc;
      for (arma::uword jc = 0; jc < M_core; ++jc) {
        v_core_al_mat(jc, p) = V_sc(L_act + jc, L_act + jc);
      }
    } else {
      v_core_al_mat.col(p) = v_dyn_mat.col(p).head(M_core);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("b_dyn") = b_dyn_mat,
    Rcpp::Named("v_dyn") = v_dyn_mat,
    Rcpp::Named("v_gauss") = v_gauss_mat,
    Rcpp::Named("gam_unc") = gam_unc_mat,
    Rcpp::Named("R_sd_flat") = R_sd_flat,
    Rcpp::Named("R_cv_flat") = R_cv_flat,
    Rcpp::Named("b_core_alone") = b_core_al_mat,
    Rcpp::Named("v_core_alone") = v_core_al_mat
  );
}

// [[Rcpp::export]]
Rcpp::List poet_fit_exact_nonhac_cpp(
    const Rcpp::List& op_fac_runs,
    const Rcpp::List& E_runs,
    const Rcpp::List& adj_idx1_runs,
    const Rcpp::List& lag_pairs_runs,
    const Rcpp::List& f_inn_runs,
    const Rcpp::List& f_obs_runs,
    const Rcpp::IntegerMatrix& slot_sa_runs,
    const Rcpp::IntegerMatrix& slot_sb_runs,
    const Rcpp::IntegerVector& pair_slot,
    const arma::mat& A_tie_use,
    int L_max_in,
    int L_act_in,
    int M_dyn_in,
    int M_core_in,
    const Rcpp::IntegerVector& vc_col_idx,
    const arma::vec& sig0_sd,
    const arma::mat& R_poet,
    const Rcpp::IntegerVector& pair_g,
    const Rcpp::IntegerVector& pair_h,
    bool include_mlag
) {
  const arma::uword n_runs = static_cast<arma::uword>(E_runs.size());
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword L_act = static_cast<arma::uword>(L_act_in);
  const arma::uword M_dyn = static_cast<arma::uword>(M_dyn_in);
  const arma::uword M_core = static_cast<arma::uword>(M_core_in);
  const arma::uword n_p = L_act + M_dyn;
  const arma::uword B_tot = A_tie_use.n_rows;
  const arma::uword n_vc = static_cast<arma::uword>(vc_col_idx.size());
  const arma::uword n_slots = static_cast<arma::uword>(slot_sa_runs.nrow());
  const arma::uword n_pairs = static_cast<arma::uword>(pair_g.size());

  arma::mat b_dyn_mat(M_dyn, n_pairs, arma::fill::zeros);
  arma::mat v_dyn_mat(M_dyn, n_pairs, arma::fill::zeros);
  arma::mat v_gauss_mat(M_dyn, n_pairs, arma::fill::zeros);
  arma::mat gam_unc_mat(L_act, n_pairs, arma::fill::zeros);
  arma::mat R_sd_flat(L_act * M_dyn, n_pairs, arma::fill::zeros);
  arma::mat R_cv_flat(M_core * n_vc, n_pairs, arma::fill::zeros);
  arma::mat b_core_al_mat(M_core, n_pairs, arma::fill::zeros);
  arma::mat v_core_al_mat(M_core, n_pairs, arma::fill::zeros);

  if (n_runs == 0 || n_slots == 0 || n_pairs == 0) {
    return Rcpp::List::create(
      Rcpp::Named("b_dyn") = b_dyn_mat,
      Rcpp::Named("v_dyn") = v_dyn_mat,
      Rcpp::Named("v_gauss") = v_gauss_mat,
      Rcpp::Named("gam_unc") = gam_unc_mat,
      Rcpp::Named("R_sd_flat") = R_sd_flat,
      Rcpp::Named("R_cv_flat") = R_cv_flat,
      Rcpp::Named("b_core_alone") = b_core_al_mat,
      Rcpp::Named("v_core_alone") = v_core_al_mat
    );
  }

  std::vector<std::vector<arma::uword>> slot_pairs(n_slots);
  for (arma::uword p = 0; p < n_pairs; ++p) {
    const arma::uword s = static_cast<arma::uword>(std::max(1, pair_slot[p]) - 1);
    if (s < n_slots) slot_pairs[s].push_back(p);
  }

  std::vector<arma::mat> XtX_slots(n_slots, arma::mat(B_tot, B_tot, arma::fill::zeros));
  arma::mat rhs_mat(B_tot, n_pairs, arma::fill::zeros);

  // Stream run-by-run so only ONE run's compact stratum factors and ONE n_obs x B_tot
  // design matrix X_r exist in memory at a time, while grouping by (sa_r, sb_r) within each run!
  for (arma::uword r = 0; r < n_runs; ++r) {
    Rcpp::NumericMatrix E_nm = Rcpp::as<Rcpp::NumericMatrix>(E_runs[r]);
    const arma::mat E_r(E_nm.begin(), static_cast<arma::uword>(E_nm.nrow()),
                        static_cast<arma::uword>(E_nm.ncol()), false, true);
    const arma::uword m = E_r.n_rows;
    const Rcpp::List op_fac_r = Rcpp::as<Rcpp::List>(op_fac_runs[r]);
    const arma::uword S_cnt_r = static_cast<arma::uword>(op_fac_r.size());
    if (m == 0 || S_cnt_r == 0) continue;

    const arma::mat f_inn_r = Rcpp::as<arma::mat>(f_inn_runs[r]);
    const arma::mat f_obs_r = Rcpp::as<arma::mat>(f_obs_runs[r]);
    const RunPairDesignCtx ctx_r = init_run_pair_design_ctx(
      m,
      Rcpp::as<Rcpp::IntegerVector>(adj_idx1_runs[r]),
      Rcpp::as<Rcpp::List>(lag_pairs_runs[r]),
      f_inn_r, f_obs_r, L_max_in, include_mlag
    );

    std::vector<bool> needed_r(S_cnt_r, false);
    std::vector<arma::uword> sa0_r(n_slots), sb0_r(n_slots);
    for (arma::uword s = 0; s < n_slots; ++s) {
      arma::uword sa0 = std::min(S_cnt_r - 1, static_cast<arma::uword>(std::max(1, slot_sa_runs(s, r)) - 1));
      arma::uword sb0 = std::min(S_cnt_r - 1, static_cast<arma::uword>(std::max(1, slot_sb_runs(s, r)) - 1));
      if (ctx_r.all_pd_sym && sa0 > sb0) std::swap(sa0, sb0);
      sa0_r[s] = sa0;
      sb0_r[s] = sb0;
      needed_r[sa0] = true;
      needed_r[sb0] = true;
    }

    std::vector<CompactStratumFac> cf_vec(S_cnt_r);
    for (arma::uword st = 0; st < S_cnt_r; ++st) {
      if (needed_r[st]) {
        cf_vec[st] = parse_compact_stratum_factors(Rcpp::as<Rcpp::List>(op_fac_r[st]));
      }
    }

    std::vector<arma::uword> s_ord(n_slots);
    for (arma::uword s = 0; s < n_slots; ++s) s_ord[s] = s;
    std::sort(s_ord.begin(), s_ord.end(), [&](arma::uword i, arma::uword j) {
      if (sa0_r[i] != sa0_r[j]) return sa0_r[i] < sa0_r[j];
      if (sb0_r[i] != sb0_r[j]) return sb0_r[i] < sb0_r[j];
      return i < j;
    });

    std::vector<arma::uword> uniq_sa, uniq_sb;
    std::vector<std::pair<arma::uword, arma::uword>> uniq_ranges;
    for (arma::uword idx = 0; idx < n_slots; ) {
      const arma::uword sa0 = sa0_r[s_ord[idx]];
      const arma::uword sb0 = sb0_r[s_ord[idx]];
      arma::uword idx_end = idx + 1;
      while (idx_end < n_slots && sa0_r[s_ord[idx_end]] == sa0 && sb0_r[s_ord[idx_end]] == sb0) {
        ++idx_end;
      }
      uniq_sa.push_back(sa0);
      uniq_sb.push_back(sb0);
      uniq_ranges.emplace_back(idx, idx_end);
      idx = idx_end;
    }

    auto accumulate_pair_X = [&](arma::uword pid, const arma::mat& X_r) {
      const arma::mat XtX_r = X_r.t() * X_r;
      const arma::uword r0 = uniq_ranges[pid].first;
      const arma::uword r1 = uniq_ranges[pid].second;
      for (arma::uword u = r0; u < r1; ++u) {
        const arma::uword s = s_ord[u];
        XtX_slots[s] += XtX_r;
        const std::vector<arma::uword>& p_list = slot_pairs[s];
        for (std::size_t pi = 0; pi < p_list.size(); ++pi) {
          const arma::uword p = p_list[pi];
          const arma::uword g = static_cast<arma::uword>(std::max(1, pair_g[p]) - 1);
          const arma::uword h = static_cast<arma::uword>(std::max(1, pair_h[p]) - 1);
          if (g >= E_r.n_cols || h >= E_r.n_cols) continue;
          const arma::vec yr = extract_y_vec_impl(
            E_r.colptr(g), E_r.colptr(h), m, ctx_r.adj_idx0, ctx_r.lag_pairs0, L_max
          );
          rhs_mat.col(p) += X_r.t() * yr;
        }
      }
    };

    arma::uword tile_sz = 12;
    if (should_use_dense_pair_engine(ctx_r, cf_vec, needed_r, static_cast<arma::uword>(uniq_sa.size()), tile_sz)) {
      run_dense_pair_tiles(
        ctx_r, cf_vec, uniq_sa, uniq_sb, tile_sz,
        [&](arma::uword /*sa0*/, arma::uword /*sb0*/, arma::uword pid, const arma::mat& X_r) {
          accumulate_pair_X(pid, X_r);
        }
      );
    } else {
      LeftStratumCache lc_r;
      PairDesignScratch ws_r;
      arma::uword sum_rk = 0, cnt_rk = 0;
      for (arma::uword s = 0; s < S_cnt_r; ++s) {
        if (needed_r[s]) { sum_rk += std::max<arma::uword>(1, cf_vec[s].r_q + cf_vec[s].k_w); ++cnt_rk; }
      }
      const std::size_t avg_rk = cnt_rk ? static_cast<std::size_t>(sum_rk / cnt_rk) : 32;
      const std::size_t bytes_per_rc = std::max<std::size_t>(
        1, static_cast<std::size_t>(m) * avg_rk * (3 + ctx_r.L_max) * sizeof(double)
      );
      const std::size_t max_rc_cache = std::min<std::size_t>(
        S_cnt_r, std::max<std::size_t>(32, (192ULL * 1024ULL * 1024ULL) / bytes_per_rc)
      );
      std::vector<int> rc_slot(S_cnt_r, -1);
      std::vector<RightStratumCache> rc_cache;
      rc_cache.reserve(max_rc_cache);
      RightStratumCache rc_b_tmp;
      arma::mat X_r;

      for (std::size_t pid = 0; pid < uniq_sa.size(); ++pid) {
        const arma::uword sa0 = uniq_sa[pid];
        const arma::uword sb0 = uniq_sb[pid];
        if (sa0 != lc_r.s_idx) {
          if (rc_slot[sa0] >= 0) {
            StratumFactors sf_copy = rc_cache[static_cast<std::size_t>(rc_slot[sa0])].sf;
            populate_left_stratum_cache(lc_r, sa0, std::move(sf_copy), ctx_r);
          } else {
            populate_left_stratum_cache(lc_r, sa0, expand_stratum_factors(cf_vec[sa0]), ctx_r);
          }
        }
        const StratumFactors* b_ptr = nullptr;
        RightStratumCache* rc_ptr = nullptr;
        if (sb0 == sa0) {
          b_ptr = &lc_r.sf;
        } else if (rc_slot[sb0] >= 0) {
          rc_ptr = &rc_cache[static_cast<std::size_t>(rc_slot[sb0])];
          b_ptr = &rc_ptr->sf;
        } else if (rc_cache.size() < max_rc_cache) {
          rc_slot[sb0] = static_cast<int>(rc_cache.size());
          RightStratumCache rc_new;
          rc_new.sf = expand_stratum_factors(cf_vec[sb0]);
          rc_cache.push_back(std::move(rc_new));
          rc_ptr = &rc_cache.back();
          b_ptr = &rc_ptr->sf;
        } else {
          rc_b_tmp = RightStratumCache();
          rc_b_tmp.sf = expand_stratum_factors(cf_vec[sb0]);
          rc_ptr = &rc_b_tmp;
          b_ptr = &rc_b_tmp.sf;
        }
        fill_pair_X_from_ctx(ctx_r, lc_r, *b_ptr, X_r, ws_r, rc_ptr);
        accumulate_pair_X(static_cast<arma::uword>(pid), X_r);
      }
    }
  }

  arma::uvec idx_sc(L_act + M_core);
  for (arma::uword i = 0; i < L_act + M_core; ++i) idx_sc(i) = i;
  arma::uvec idx_vc(n_vc);
  for (arma::uword j = 0; j < n_vc; ++j) {
    idx_vc(j) = L_act + static_cast<arma::uword>(std::max(1, vc_col_idx[j]) - 1);
  }
  const arma::mat A_tie_t = A_tie_use.t();

  for (arma::uword s = 0; s < n_slots; ++s) {
    const std::vector<arma::uword>& p_list = slot_pairs[s];
    if (p_list.empty()) continue;

    const arma::mat& XtX = XtX_slots[s];
    const arma::mat XtX_t = A_tie_t * XtX * A_tie_use;
    const arma::mat XtX_stat_inv = damped_sym_inv(XtX.submat(0, 0, L_act - 1, L_act - 1), 1e-8);

    const arma::uvec act_k = arma::find(XtX_t.diag() > 1e-8);
    const arma::uword n_act = act_k.n_elem;
    const bool has_act = (n_act > 0);
    arma::mat XtX_t_inv(n_p, n_p, arma::fill::zeros);
    arma::mat R_sd(L_act, M_dyn, arma::fill::zeros);
    arma::mat inv_sc;
    arma::mat R_cv(M_core, n_vc, arma::fill::zeros);

    if (has_act) {
      XtX_t_inv.submat(act_k, act_k) = damped_sym_inv(XtX_t.submat(act_k, act_k), 1e-8);
      if (M_dyn > 0) {
        const arma::mat XtX_ss_inv = damped_sym_inv(XtX_t.submat(0, 0, L_act - 1, L_act - 1), 1e-8);
        R_sd = XtX_ss_inv * XtX_t.submat(0, L_act, L_act - 1, n_p - 1);
      }
      if (n_vc >= 1 && M_core > 0) {
        inv_sc = damped_sym_inv(XtX_t.submat(idx_sc, idx_sc), 1e-8);
        const arma::mat R_sc_vc = inv_sc * XtX_t.submat(idx_sc, idx_vc);
        R_cv = R_sc_vc.rows(L_act, L_act + M_core - 1);
      }
    }

    const arma::vec r_sd_vec = arma::vectorise(R_sd);
    const arma::vec r_cv_vec = arma::vectorise(R_cv);

    for (std::size_t pi = 0; pi < p_list.size(); ++pi) {
      const arma::uword p = p_list[pi];
      const arma::uword g = static_cast<arma::uword>(std::max(1, pair_g[p]) - 1);
      const arma::uword h = static_cast<arma::uword>(std::max(1, pair_h[p]) - 1);
      const arma::subview_col<double> rhs_full = rhs_mat.col(p);

      gam_unc_mat.col(p) = XtX_stat_inv * rhs_full.head(L_act);
      if (!has_act || M_dyn == 0) continue;

      const arma::vec rhs_t = A_tie_t * rhs_full;
      const arma::vec b_t = XtX_t_inv * rhs_t;
      b_dyn_mat.col(p) = b_t.subvec(L_act, n_p - 1);
      R_sd_flat.col(p) = r_sd_vec;

      if (M_core > 0) {
        arma::vec b_core_al = b_t.subvec(L_act, L_act + M_core - 1);
        if (n_vc >= 1) {
          R_cv_flat.col(p) = r_cv_vec;
          const arma::vec b_sc = inv_sc * rhs_t.head(L_act + M_core);
          b_core_al = b_sc.subvec(L_act, L_act + M_core - 1);
        }
        b_core_al_mat.col(p) = b_core_al;
      }

      const double r_gh = R_poet(g, h);
      const double v_scale = (1.0 + r_gh * r_gh) * (sig0_sd(g) * sig0_sd(g)) * (sig0_sd(h) * sig0_sd(h));
      for (arma::uword j = 0; j < M_dyn; ++j) {
        v_gauss_mat(j, p) = v_scale * XtX_t_inv(L_act + j, L_act + j);
      }
      v_dyn_mat.col(p) = v_gauss_mat.col(p);
      if (n_vc >= 1) {
        for (arma::uword jc = 0; jc < M_core; ++jc) {
          v_core_al_mat(jc, p) = v_scale * inv_sc(L_act + jc, L_act + jc);
        }
      } else {
        v_core_al_mat.col(p) = v_gauss_mat.col(p).head(M_core);
      }
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("b_dyn") = b_dyn_mat,
    Rcpp::Named("v_dyn") = v_dyn_mat,
    Rcpp::Named("v_gauss") = v_gauss_mat,
    Rcpp::Named("gam_unc") = gam_unc_mat,
    Rcpp::Named("R_sd_flat") = R_sd_flat,
    Rcpp::Named("R_cv_flat") = R_cv_flat,
    Rcpp::Named("b_core_alone") = b_core_al_mat,
    Rcpp::Named("v_core_alone") = v_core_al_mat
  );
}

// [[Rcpp::export]]
arma::mat poet_build_trial_Ci_cpp(
    const arma::mat& U_ti,
    const arma::mat& V_ti,
    const Rcpp::IntegerVector& map_s_idx1,
    const Rcpp::List& G_stat_sub,
    const Rcpp::List& B_dyn_sub,
    const Rcpp::List& lag_pairs,
    const arma::mat& f_dyn_r,
    const arma::vec& gm_vec,
    const arma::vec& run_scale_Cu,
    const arma::mat& s2_diag_mat,
    int n_lags_in,
    int n_sC_in,
    int L_max_in
) {
  const arma::uword nC = static_cast<arma::uword>(map_s_idx1.size());
  const arma::uword n_lags = static_cast<arma::uword>(std::max(1, n_lags_in));
  const arma::uword n_sC = static_cast<arma::uword>(std::max(1, n_sC_in));
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword q_m = nC * n_lags;
  const arma::uword q_sC = n_sC * n_lags;
  const arma::uword m = U_ti.n_rows;

  arma::mat Ci(q_m, q_m, arma::fill::zeros);
  if (nC == 0 || m == 0) return Ci;

  arma::uvec map_s0 = to_zero_based_uvec(map_s_idx1);
  const std::vector<arma::umat> lag_pairs0 = to_zero_based_lag_pairs(lag_pairs, L_max);
  const std::vector<std::vector<LagSpan>> lag_spans = build_lag_spans(lag_pairs0, m);

  // mode == 0: T_s has valid upper triangle; mode == 1: symmetric sum T_s + T_s^T; mode == 2: full T_s
  auto add_tiled_term_upper = [&](const arma::mat& M_coeff, const arma::mat& T_s, int mode) {
    for (arma::uword lb = 0; lb < n_lags; ++lb) {
      for (arma::uword ib = 0; ib < nC; ++ib) {
        const arma::uword col_ci = lb * nC + ib;
        const arma::uword col_ts = lb * n_sC + map_s0(ib);
        const double* mc_col = M_coeff.colptr(ib);
        for (arma::uword la = 0; la < lb; ++la) {
          double* ci_blk = Ci.colptr(col_ci) + la * nC;
          const double* ts_blk = T_s.colptr(col_ts) + la * n_sC;
          if (mode == 1) {
            for (arma::uword ia = 0; ia < nC; ++ia) {
              const arma::uword sa = map_s0(ia);
              ci_blk[ia] += mc_col[ia] * (ts_blk[sa] + T_s(col_ts, la * n_sC + sa));
            }
          } else {
            for (arma::uword ia = 0; ia < nC; ++ia) {
              ci_blk[ia] += mc_col[ia] * ts_blk[map_s0(ia)];
            }
          }
        }
        {
          double* ci_blk = Ci.colptr(col_ci) + lb * nC;
          const arma::uword sb = map_s0(ib);
          const arma::uword base_ts = lb * n_sC;
          if (mode == 0) {
            for (arma::uword ia = 0; ia <= ib; ++ia) {
              const arma::uword sa = map_s0(ia);
              const double tv = (sa <= sb) ? T_s(base_ts + sa, base_ts + sb) : T_s(base_ts + sb, base_ts + sa);
              ci_blk[ia] += mc_col[ia] * tv;
            }
          } else if (mode == 1) {
            for (arma::uword ia = 0; ia <= ib; ++ia) {
              const arma::uword sa = map_s0(ia);
              ci_blk[ia] += mc_col[ia] * (T_s(base_ts + sa, base_ts + sb) + T_s(base_ts + sb, base_ts + sa));
            }
          } else {
            for (arma::uword ia = 0; ia <= ib; ++ia) {
              ci_blk[ia] += mc_col[ia] * T_s(base_ts + map_s0(ia), base_ts + sb);
            }
          }
        }
      }
    }
  };

  arma::mat T_buf(q_sC, q_sC, arma::fill::zeros);
  if (G_stat_sub.size() >= 1) {
    Rcpp::NumericMatrix g0_nm = Rcpp::as<Rcpp::NumericMatrix>(G_stat_sub[0]);
    const arma::mat G0(g0_nm.begin(), nC, nC, false, true);
    blas_syrk_upper('T', q_sC, m, 1.0, U_ti.memptr(), m, 0.0, T_buf.memptr(), q_sC);
    add_tiled_term_upper(G0, T_buf, 0);
  }

  for (arma::uword d = 1; d <= L_max; ++d) {
    if (static_cast<R_xlen_t>(d) >= G_stat_sub.size() || (d - 1) >= lag_spans.size()) break;
    Rcpp::NumericMatrix gd_nm = Rcpp::as<Rcpp::NumericMatrix>(G_stat_sub[d]);
    const arma::mat Gd(gd_nm.begin(), nC, nC, false, true);
    if (!arma::any(arma::abs(arma::vectorise(Gd)) > 1e-14)) continue;
    const std::vector<LagSpan>& sp_all = lag_spans[d - 1];
    if (sp_all.empty()) continue;

    bool all_paired = (sp_all.size() <= 16);
    std::vector<LagSpan> h_sp;
    if (all_paired) {
      for (std::size_t s = 0; s < sp_all.size(); ++s) {
        const LagSpan& a = sp_all[s];
        if (a.s0 == a.s1) { all_paired = false; break; }
        bool found_rev = false;
        for (std::size_t t = 0; t < sp_all.size(); ++t) {
          if (sp_all[t].s0 == a.s1 && sp_all[t].s1 == a.s0 && sp_all[t].len == a.len) { found_rev = true; break; }
        }
        if (!found_rev) { all_paired = false; break; }
        if (a.s0 < a.s1) h_sp.push_back(a);
      }
    }
    if (all_paired && !h_sp.empty()) {
      for (std::size_t s = 0; s < h_sp.size(); ++s) {
        const LagSpan& sp = h_sp[s];
        if (s == 0) T_buf = U_ti.rows(sp.s0, sp.s0 + sp.len - 1).t() * U_ti.rows(sp.s1, sp.s1 + sp.len - 1);
        else T_buf += U_ti.rows(sp.s0, sp.s0 + sp.len - 1).t() * U_ti.rows(sp.s1, sp.s1 + sp.len - 1);
      }
      add_tiled_term_upper(Gd, T_buf, 1);
    } else {
      const arma::umat& pd = lag_pairs0[d - 1];
      if (pd.n_rows > 0) {
        T_buf = U_ti.rows(pd.col(0)).t() * U_ti.rows(pd.col(1));
        add_tiled_term_upper(Gd, T_buf, 2);
      }
    }
  }

  arma::mat W_sc(m, q_sC);
  auto accum_dyn_syrk = [&](const arma::mat& X_in, const arma::vec& fj, double wt, double beta_in) -> double {
    double cur_beta = beta_in;
    if (wt == 0.0 || X_in.n_cols != q_sC) return cur_beta;
    std::vector<arma::uword> pi, ni;
    std::vector<double> ps, ns;
    for (arma::uword r = 0; r < m; ++r) {
      if (fj(r) > 0.0) { pi.push_back(r); ps.push_back(std::sqrt(fj(r))); }
      else if (fj(r) < 0.0) { ni.push_back(r); ns.push_back(std::sqrt(-fj(r))); }
    }
    if (!pi.empty()) {
      const arma::uword kp = static_cast<arma::uword>(pi.size());
      for (arma::uword c = 0; c < q_sC; ++c) {
        const double* xp = X_in.colptr(c);
        double* wp = W_sc.colptr(c);
        for (arma::uword r = 0; r < kp; ++r) wp[r] = xp[pi[r]] * ps[r];
      }
      blas_syrk_upper('T', q_sC, kp, wt, W_sc.memptr(), m, cur_beta, T_buf.memptr(), q_sC);
      cur_beta = 1.0;
    }
    if (!ni.empty()) {
      const arma::uword kn = static_cast<arma::uword>(ni.size());
      for (arma::uword c = 0; c < q_sC; ++c) {
        const double* xp = X_in.colptr(c);
        double* wp = W_sc.colptr(c);
        for (arma::uword r = 0; r < kn; ++r) wp[r] = xp[ni[r]] * ns[r];
      }
      blas_syrk_upper('T', q_sC, kn, -wt, W_sc.memptr(), m, cur_beta, T_buf.memptr(), q_sC);
      cur_beta = 1.0;
    }
    return cur_beta;
  };

  const arma::uword M_dyn = static_cast<arma::uword>(B_dyn_sub.size());
  for (arma::uword j = 0; j < M_dyn; ++j) {
    if (j >= f_dyn_r.n_cols || j >= gm_vec.n_elem) break;
    Rcpp::NumericMatrix bj_nm = Rcpp::as<Rcpp::NumericMatrix>(B_dyn_sub[j]);
    const arma::mat Bj(bj_nm.begin(), nC, nC, false, true);
    if (!arma::any(arma::abs(arma::vectorise(Bj)) > 1e-14)) continue;

    const arma::vec fj = f_dyn_r.col(j);
    const double gm_j = gm_vec(j);
    double tb_beta = 0.0;
    if (gm_j < 1.0) tb_beta = accum_dyn_syrk(U_ti, fj, 1.0 - gm_j, tb_beta);
    if (gm_j > 0.0) tb_beta = accum_dyn_syrk(V_ti, fj, gm_j, tb_beta);
    if (tb_beta > 0.0) add_tiled_term_upper(Bj, T_buf, 0);
  }

  if (run_scale_Cu.n_elem == nC) {
    for (arma::uword lb = 0; lb < n_lags; ++lb) {
      for (arma::uword ib = 0; ib < nC; ++ib) {
        const double sc_b = run_scale_Cu(ib);
        double* ci_col = Ci.colptr(lb * nC + ib);
        for (arma::uword la = 0; la < lb; ++la) {
          double* ci_blk = ci_col + la * nC;
          for (arma::uword ia = 0; ia < nC; ++ia) ci_blk[ia] *= run_scale_Cu(ia) * sc_b;
        }
        double* ci_diag_blk = ci_col + lb * nC;
        for (arma::uword ia = 0; ia <= ib; ++ia) ci_diag_blk[ia] *= run_scale_Cu(ia) * sc_b;
      }
    }
  }

  if (s2_diag_mat.n_rows == nC && s2_diag_mat.n_cols == n_lags) {
    for (arma::uword la = 0; la < n_lags; ++la) {
      for (arma::uword ia = 0; ia < nC; ++ia) {
        const arma::uword idx_d = la * nC + ia;
        Ci(idx_d, idx_d) = s2_diag_mat(ia, la);
      }
    }
  }
  mirror_upper_to_lower_inplace(Ci);

  return Ci;
}

namespace {

inline void csr_trans_mult_vec(const CsrMat& W, const double* x, double* y) {
  std::memset(y, 0, static_cast<std::size_t>(W.n_cols) * sizeof(double));
  if (W.n_rows == 0 || W.n_cols == 0 || W.val.empty()) return;
  for (arma::uword i = 0; i < W.n_rows; ++i) {
    const double xi = x[i];
    if (xi == 0.0) continue;
    const int p_end = W.row_ptr[i + 1];
    for (int p = W.row_ptr[i]; p < p_end; ++p) {
      y[W.col_idx[p]] += W.val[p] * xi;
    }
  }
}

inline arma::mat project_trial_err_psd_impl(const arma::mat& C_mat, double max_cor = 0.98) {
  const arma::uword k = C_mat.n_rows;
  arma::mat C_sym = C_mat;
  symmetrize_inplace(C_sym);
  arma::vec d_targ = arma::clamp(C_sym.diag(), 0.0, arma::datum::inf);
  arma::uvec idx = arma::find(d_targ > 1e-16);
  arma::mat C_out(k, k, arma::fill::zeros);
  if (idx.n_elem == 0) return C_out;
  if (idx.n_elem == 1) {
    C_out(idx(0), idx(0)) = d_targ(idx(0));
    return C_out;
  }

  const arma::uword np = idx.n_elem;
  const arma::vec sd_v = arma::sqrt(d_targ.elem(idx));
  arma::mat R_sub = C_sym.submat(idx, idx);
  for (arma::uword j = 0; j < np; ++j) {
    R_sub(j, j) = 1.0;
    for (arma::uword i = j + 1; i < np; ++i) {
      const double v = std::min(max_cor, std::max(-max_cor, R_sub(i, j) / (sd_v(i) * sd_v(j))));
      R_sub(i, j) = v;
      R_sub(j, i) = v;
    }
  }

  arma::vec eg_val;
  arma::mat eg_vec;
  poet_safe_eig_sym(eg_val, eg_vec, R_sub);
  arma::vec ev_cl = arma::clamp(eg_val, 1e-4, arma::datum::inf);
  arma::mat V_sc = eg_vec;
  V_sc.each_row() %= ev_cl.t();
  arma::mat R_psd = V_sc * eg_vec.t();
  const double eps = std::numeric_limits<double>::epsilon();
  arma::vec d_r = arma::sqrt(arma::clamp(R_psd.diag(), eps, arma::datum::inf));
  for (arma::uword j = 0; j < np; ++j) {
    R_psd(j, j) = sd_v(j) * sd_v(j);
    for (arma::uword i = j + 1; i < np; ++i) {
      const double rc = std::min(max_cor, std::max(-max_cor, R_psd(i, j) / (d_r(i) * d_r(j))));
      const double cv = rc * sd_v(i) * sd_v(j);
      R_psd(i, j) = cv;
      R_psd(j, i) = cv;
    }
  }
  C_out.submat(idx, idx) = R_psd;
  return C_out;
}

// In-place Block-PAF factor extraction matching .extract_psd_factors() with minimal memory footprint.
// Note: mutates C_work in-place when np == q to avoid allocating extra q x q matrices.
inline arma::mat extract_psd_factors_inplace(
    arma::mat& C_work,
    arma::uword k_rank,
    arma::uword nC,
    arma::uword n_lags,
    const arma::mat* probe_ptr,
    Rcpp::IntegerVector* counts = nullptr,
    bool mrrr_first = false
) {
  const arma::uword q = C_work.n_rows;
  arma::mat F_out(k_rank, q, arma::fill::zeros);
  if (q == 0 || k_rank == 0) return F_out;

  symmetrize_inplace(C_work);
  const arma::vec d_ci = C_work.diag();
  const arma::uvec pos_c = arma::find(d_ci > 1e-14);
  const arma::uword np = pos_c.n_elem;
  if (np == 0) return F_out;
  if (np == 1) {
    F_out(0, pos_c(0)) = std::sqrt(d_ci(pos_c(0)));
    return F_out;
  }

  const arma::vec sd_c = arma::sqrt(d_ci.elem(pos_c));
  arma::mat R_sub;
  const bool use_c_inplace = (np == q);
  if (!use_c_inplace) {
    R_sub = C_work.submat(pos_c, pos_c);
  }
  arma::mat& R_work = use_c_inplace ? C_work : R_sub;

  const bool has_parcel_lag_blocks = (nC >= 2 && n_lags >= 2 && q == nC * n_lags);
  for (arma::uword j = 0; j < np; ++j) {
    double* cj = R_work.colptr(j);
    cj[j] = 1.0;
    const double sj = sd_c(j);
    const arma::uword uj = has_parcel_lag_blocks ? (pos_c(j) % nC) : 0;
    for (arma::uword i = j + 1; i < np; ++i) {
      const double cap = (has_parcel_lag_blocks && (pos_c(i) % nC) == uj) ? 0.9998 : 0.98;
      const double rv = std::min(cap, std::max(-cap, cj[i] / (sd_c(i) * sj)));
      cj[i] = rv;
      R_work(j, i) = rv;
    }
  }

  const double eps = std::numeric_limits<double>::epsilon();

  if (np <= k_rank) {
    arma::vec eg_val;
    arma::mat eg_vec;
    poet_safe_eig_sym(eg_val, eg_vec, R_work);
    if (eg_val.n_elem > 0 && eg_val(0) < -1e-8) {
      arma::vec ev_p = arma::clamp(eg_val, 0.0, arma::datum::inf);
      arma::mat V_sc = eg_vec;
      V_sc.each_row() %= ev_p.t();
      arma::mat R_p = V_sc * eg_vec.t();
      arma::vec dr_p = arma::sqrt(arma::clamp(R_p.diag(), eps, arma::datum::inf));
      for (arma::uword j = 0; j < np; ++j) {
        R_p(j, j) = 1.0;
        for (arma::uword i = j + 1; i < np; ++i) {
          const double v = R_p(i, j) / (dr_p(i) * dr_p(j));
          R_p(i, j) = v;
          R_p(j, i) = v;
        }
      }
      poet_safe_eig_sym(eg_val, eg_vec, R_p);
    }
    arma::uword k_use = 0;
    for (arma::uword j = 0; j < eg_val.n_elem; ++j) {
      if (eg_val(eg_val.n_elem - 1 - j) > 1e-12 && k_use < k_rank) ++k_use;
    }
    for (arma::uword j = 0; j < k_use; ++j) {
      const arma::uword src_col = eg_val.n_elem - 1 - j;
      const double sc_ev = std::sqrt(eg_val(src_col));
      const double* v_ptr = eg_vec.colptr(src_col);
      for (arma::uword r = 0; r < np; ++r) {
        F_out(j, pos_c(r)) = v_ptr[r] * sc_ev * sd_c(r);
      }
    }
    return F_out;
  }

  std::vector<arma::uvec> u_blocks;
  if (nC >= 2 && q == nC * n_lags) {
    std::vector<std::vector<arma::uword>> buckets(nC);
    for (arma::uword r = 0; r < np; ++r) {
      buckets[pos_c(r) % nC].push_back(r);
    }
    u_blocks.reserve(nC);
    for (arma::uword u = 0; u < nC; ++u) {
      if (!buckets[u].empty()) {
        u_blocks.emplace_back(buckets[u]);
      }
    }
  } else {
    u_blocks.resize(np);
    for (arma::uword r = 0; r < np; ++r) {
      u_blocks[r] = arma::uvec({r});
    }
  }

  // Elementwise 0.98 correlation clipping can turn smooth 1-TR within-parcel lag blocks
  // (where r_{l,l+1} > 0.98 while r_{l,l+2} <= 0.98) slightly indefinite (~ -0.007).
  // Projecting only affected n_lags x n_lags parcel diagonal blocks back to PSD (>= 2e-4)
  // takes < 0.5 ms and leaves valid blocks untouched.
  auto repair_parcel_lag_blocks = [&](arma::mat& M_cor) {
    if (!(np > 512 && nC >= 2 && n_lags >= 2 && q == nC * n_lags)) return;
    arma::vec ev_b;
    arma::mat vc_b;
    arma::mat L_chk_b;
    for (std::size_t b = 0; b < u_blocks.size(); ++b) {
      const arma::uvec& idx_b = u_blocks[b];
      if (idx_b.n_elem < 2) continue;
      arma::mat Rb = M_cor.submat(idx_b, idx_b);
      arma::mat Rb_chk = Rb;
      Rb_chk.diag() -= 2e-4;
      if (arma::chol(L_chk_b, Rb_chk, "upper")) continue;
      if (poet_safe_eig_sym(ev_b, vc_b, Rb) && ev_b.n_elem == idx_b.n_elem) {
        arma::vec ev_c = arma::clamp(ev_b, 2e-4, arma::datum::inf);
        arma::mat V_s = vc_b;
        V_s.each_row() %= ev_c.t();
        Rb = V_s * vc_b.t();
        arma::vec d_b = arma::sqrt(arma::clamp(Rb.diag(), eps, arma::datum::inf));
        for (arma::uword j = 0; j < idx_b.n_elem; ++j) {
          Rb(j, j) = 1.0;
          for (arma::uword i = j + 1; i < idx_b.n_elem; ++i) {
            const double v = std::min(0.9998, std::max(-0.9998, Rb(i, j) / (d_b(i) * d_b(j))));
            Rb(i, j) = v;
            Rb(j, i) = v;
          }
        }
        M_cor.submat(idx_b, idx_b) = Rb;
      }
    }
  };

  repair_parcel_lag_blocks(R_work);

  if (counts) {
    ++(*counts)[0];
    if (np > 512) ++(*counts)[2];
  }
  arma::mat R_inv = R_work;
  R_inv.diag() += 1e-3;
  if (!arma::inv_sympd(R_inv, R_inv)) {
    if (counts) {
      ++(*counts)[1];
      if (np > 512) ++(*counts)[3];
    }
    auto rescale_cor_capped = [&](arma::mat& M_cor) {
      arma::vec dr_p = arma::sqrt(arma::clamp(M_cor.diag(), eps, arma::datum::inf));
      for (arma::uword j = 0; j < np; ++j) {
        double* cj = M_cor.colptr(j);
        cj[j] = 1.0;
        const arma::uword uj = has_parcel_lag_blocks ? (pos_c(j) % nC) : 0;
        for (arma::uword i = j + 1; i < np; ++i) {
          const double cap = (has_parcel_lag_blocks && (pos_c(i) % nC) == uj) ? 0.9998 : 0.98;
          const double rv = std::min(cap, std::max(-cap, cj[i] / (dr_p(i) * dr_p(j))));
          cj[i] = rv;
          M_cor(j, i) = rv;
        }
      }
      repair_parcel_lag_blocks(M_cor);
    };

    bool repaired_ok = false;
    if (np > 512 && R_work.is_finite()) {
      // Tier 1: Spike-deflated Block-Krylov negative-tail repair, certified by Rayleigh-Ritz
      // spike orthogonality, Ky Fan trace bound, and exact Cholesky positive-definiteness.
      auto krylov_repair_sym = [&](const arma::mat& M_sym, arma::mat& M_out, double chol_shift) -> bool {
        const arma::uword r_pos = std::min<arma::uword>(
          np / 5, std::max<arma::uword>(64, k_rank * 4)
        );
        const arma::uword b_sz = 24;
        const arma::uword max_k = std::min<arma::uword>(np, r_pos + 576);
        arma::mat Q_bas(np, max_k);
        arma::mat AQ_bas(np, max_k);
        arma::uword k_cur = 0;

        // 1. Seed Q_bas with top r_pos positive factor spikes via 2 subspace-iteration steps
        //    so all dominant positive modes lie in Q_bas and negative Ritz vectors are orthogonal to them.
        if (r_pos > 0 && r_pos + b_sz <= max_k) {
          arma::mat Om_pos(np, r_pos);
          arma::uword c_copied = 0;
          if (probe_ptr != nullptr && probe_ptr->n_rows >= np && probe_ptr->n_cols > 0) {
            c_copied = std::min<arma::uword>(r_pos, probe_ptr->n_cols);
            Om_pos.cols(0, c_copied - 1) = probe_ptr->submat(0, 0, np - 1, c_copied - 1);
          }
          for (arma::uword j = c_copied; j < r_pos; ++j) {
            const double jd = static_cast<double>(j + 1);
            double* col_o = Om_pos.colptr(j);
            for (arma::uword r = 0; r < np; ++r) {
              col_o[r] = std::sin((static_cast<double>(r + 1) * 1.6180339887 + jd) * (jd + 0.5));
            }
          }
          arma::mat Q_p, R_p;
          arma::mat Y_p = M_sym * Om_pos + Om_pos;
          if (arma::qr_econ(Q_p, R_p, Y_p) && Q_p.n_cols > 0) {
            Y_p = M_sym * Q_p + Q_p;
            if (arma::qr_econ(Q_p, R_p, Y_p) && Q_p.n_cols > 0) {
              const arma::uword kp = std::min<arma::uword>(Q_p.n_cols, max_k);
              Q_bas.cols(0, kp - 1) = Q_p.cols(0, kp - 1);
              AQ_bas.cols(0, kp - 1) = M_sym * Q_p.cols(0, kp - 1);
              k_cur = kp;
            }
          }
        }

        // 2. Build initial negative-tail probe block orthogonalized against Q_bas
        arma::mat V0(np, b_sz);
        for (arma::uword r = 0; r < np; ++r) {
          const double* col_r = M_sym.colptr(r);
          double l1_off = -1.0;
          for (arma::uword i = 0; i < np; ++i) l1_off += std::abs(col_r[i]);
          const double sgn = (r & 1U) ? -1.0 : 1.0;
          V0(r, 0) = sgn * std::max(0.0, l1_off) + 1e-3 * std::sin(static_cast<double>(r + 1) * 1.6180339887);
        }
        for (arma::uword j = 1; j < b_sz; ++j) {
          const double jd = static_cast<double>(j + 101);
          double* col_v = V0.colptr(j);
          for (arma::uword r = 0; r < np; ++r) {
            col_v[r] = std::sin((static_cast<double>(r + 1) * 1.6180339887 + jd) * jd);
          }
        }
        if (k_cur > 0) {
          const arma::subview<double> Q_init = Q_bas.cols(0, k_cur - 1);
          V0 -= Q_init * (Q_init.t() * V0);
          V0 -= Q_init * (Q_init.t() * V0);
        }
        arma::mat Q_blk, R_qr;
        arma::qr_econ(Q_blk, R_qr, V0);

        const arma::uword step_targets[3] = {6, 14, 24};
        arma::uword step_done = 0;

        for (int pass = 0; pass < 3; ++pass) {
          const arma::uword target_s = step_targets[pass];
          for (; step_done < target_s && Q_blk.n_cols > 0 && k_cur < max_k; ++step_done) {
            const arma::uword add_c = std::min<arma::uword>(Q_blk.n_cols, max_k - k_cur);
            if (add_c < Q_blk.n_cols) Q_blk = Q_blk.cols(0, add_c - 1);
            arma::mat AQ_blk = M_sym * Q_blk;
            Q_bas.cols(k_cur, k_cur + add_c - 1) = Q_blk;
            AQ_bas.cols(k_cur, k_cur + add_c - 1) = AQ_blk;
            k_cur += add_c;
            // Prepare the next orthogonal block at intermediate checkpoints so a
            // failed certificate resumes with a fresh block and an advanced step.
            if (step_done + 1 >= step_targets[2] || k_cur >= max_k) break;

            const arma::subview<double> Q_all = Q_bas.cols(0, k_cur - 1);
            arma::mat W_next = AQ_blk - Q_all * (Q_all.t() * AQ_blk);
            W_next -= Q_all * (Q_all.t() * W_next);
            arma::mat R_cand_qr;
            if (!arma::qr_econ(Q_blk, R_cand_qr, W_next)) {
              Q_blk.reset();
              break;
            }
            std::vector<arma::uword> keep_c;
            for (arma::uword c = 0; c < R_cand_qr.n_rows && c < R_cand_qr.n_cols; ++c) {
              if (std::abs(R_cand_qr(c, c)) > 1e-11) keep_c.push_back(c);
            }
            if (keep_c.empty()) {
              Q_blk.reset();
              break;
            }
            if (keep_c.size() < Q_blk.n_cols) {
              Q_blk = Q_blk.cols(arma::uvec(keep_c));
            }
          }

          if (k_cur < 2) break;
          const arma::subview<double> Q_sub = Q_bas.cols(0, k_cur - 1);
          const arma::subview<double> AQ_sub = AQ_bas.cols(0, k_cur - 1);
          arma::mat H_k = Q_sub.t() * AQ_sub;
          symmetrize_inplace(H_k);
          arma::vec ritz_val;
          arma::mat ritz_vec;
          if (!poet_safe_eig_sym(ritz_val, ritz_vec, H_k)) break;

          arma::uword m_strict_neg = 0;
          while (m_strict_neg < ritz_val.n_elem && ritz_val(m_strict_neg) < 0.0) ++m_strict_neg;
          arma::uword m_lt_1e4 = m_strict_neg;
          while (m_lt_1e4 < ritz_val.n_elem && ritz_val(m_lt_1e4) < 1e-4) ++m_lt_1e4;

          const bool small_defect = (m_lt_1e4 > 0 && m_lt_1e4 <= 8 && m_lt_1e4 + 4 <= k_cur);
          const arma::uword m_use = small_defect ? m_lt_1e4 : m_strict_neg;
          if (m_use == 0 || (m_strict_neg + 4 > k_cur && Q_blk.n_cols > 0)) continue;

          const arma::mat V_neg = ritz_vec.cols(0, m_use - 1);
          arma::mat U_neg = Q_sub * V_neg;
          if (small_defect) {
            arma::mat Res_neg = AQ_sub * V_neg;
            double max_res = 0.0;
            for (arma::uword j = 0; j < m_use; ++j) {
              const double th = ritz_val(j);
              const double* up = U_neg.colptr(j);
              const double* rp = Res_neg.colptr(j);
              double r2 = 0.0;
              for (arma::uword r = 0; r < np; ++r) {
                const double d = rp[r] - th * up[r];
                r2 += d * d;
              }
              max_res = std::max(max_res, std::sqrt(r2));
            }
            if (max_res > 5e-5 && Q_blk.n_cols > 0 && pass < 2) continue;
          }

          for (arma::uword j = 0; j < m_use; ++j) {
            U_neg.col(j) *= std::sqrt(std::max(0.0, 1e-4 - ritz_val(j)));
          }
          M_out = M_sym;
          blas_syrk_upper('N', np, m_use, 1.0, U_neg.memptr(), np, 1.0, M_out.memptr(), np);
          mirror_upper_to_lower_inplace(M_out);

          // Exact Cholesky certificate that lambda_min(M_out) > -chol_shift
          arma::mat M_chk = M_out;
          if (chol_shift > 0.0) M_chk.diag() += chol_shift;
          arma::mat L_chk;
          if (arma::chol(L_chk, M_chk, "upper")) return true;
        }
        return false;
      };

      auto invert_clamped_at_1e4 = [&](const arma::mat& M_sym, arma::mat& M_inv_out) -> bool {
        arma::mat M_try = M_sym;
        M_try.diag() += 1e-4;
        if (arma::inv_sympd(M_inv_out, M_try)) return true;
        // Fast Krylov negative-tail repair if 0.98 clipping nudged an eigenvalue slightly below -1e-4
        if (krylov_repair_sym(M_sym, M_try, 8e-5)) {
          if (!arma::inv_sympd(M_inv_out, M_try)) {
            M_try.diag() += 1e-4;
            if (arma::inv_sympd(M_inv_out, M_try)) return true;
          } else {
            return true;
          }
        }
        // Strictly negative MRRR range (vl, -2e-5] avoids degenerate zero-eigenvalue clusters in dsyevr
        const double n1 = arma::norm(M_sym, 1);
        const double vl_m = -2.0 * std::max(1.0, n1) - 1.0;
        arma::vec ev_n;
        arma::mat vc_n;
        if (lapack_syevr_impl(ev_n, vc_n, M_sym, true, vl_m, -2e-5)) {
          M_try = M_sym;
          if (ev_n.n_elem > 0) {
            for (arma::uword j = 0; j < ev_n.n_elem; ++j) {
              vc_n.col(j) *= std::sqrt(std::max(0.0, -ev_n(j)));
            }
            blas_syrk_upper('N', np, ev_n.n_elem, 1.0, vc_n.memptr(), np, 1.0, M_try.memptr(), np);
            mirror_upper_to_lower_inplace(M_try);
          }
          M_try.diag() += 1e-4;
          if (arma::inv_sympd(M_inv_out, M_try)) return true;
        }
        return false;
      };

      const auto try_krylov = [&](const arma::mat& original) {
        arma::mat candidate;
        if (!krylov_repair_sym(original, candidate, 3e-5)) return false;
        rescale_cor_capped(candidate);
        if (!invert_clamped_at_1e4(candidate, R_inv)) return false;
        R_work = std::move(candidate);
        return true;
      };

      // Use only the negative tail and skip the near-zero bulk in dsyevr.
      const auto try_mrrr = [&]() {
        const double norm1 = arma::norm(R_work, 1);
        const double vl = -2.0 * std::max(1.0, norm1) - 1.0;
        arma::vec eg_neg;
        arma::mat vec_neg;
        if (!lapack_syevr_impl(eg_neg, vec_neg, R_work, true, vl, -2e-5)) return false;
        if (eg_neg.n_elem > 0) {
          for (arma::uword j = 0; j < eg_neg.n_elem; ++j) {
            vec_neg.col(j) *= std::sqrt(std::max(0.0, 1e-4 - eg_neg(j)));
          }
          blas_syrk_upper('N', np, eg_neg.n_elem, 1.0, vec_neg.memptr(), np, 1.0, R_work.memptr(), np);
          mirror_upper_to_lower_inplace(R_work);
        }
        rescale_cor_capped(R_work);
        return invert_clamped_at_1e4(R_work, R_inv);
      };

      if (mrrr_first) {
        // A failed MRRR attempt may change R_work. Give Krylov the original
        // matrix and retain the MRRR candidate for the full-spectrum fallback.
        const arma::mat original = R_work;
        repaired_ok = try_mrrr() || try_krylov(original);
      } else {
        repaired_ok = try_krylov(R_work) || try_mrrr();
      }
    }

    // Tier 3: Unconditional full-spectrum fallback (used for np <= 512 or extreme clipping edge cases)
    if (!repaired_ok) {
      arma::vec eg_val;
      arma::mat eg_vec;
      poet_safe_eig_sym(eg_val, eg_vec, R_work);
      arma::vec ev_cl = arma::clamp(eg_val, 1e-4, arma::datum::inf);
      arma::mat V_sc = eg_vec;
      V_sc.each_row() %= ev_cl.t();
      R_work = V_sc * eg_vec.t();
      rescale_cor_capped(R_work);
      arma::mat R_try = R_work;
      R_try.diag() += 1e-4;
      if (!arma::inv_sympd(R_inv, R_try)) {
        poet_safe_eig_sym(eg_val, eg_vec, R_work);
        arma::vec inv_ev = 1.0 / arma::clamp(eg_val, 1e-4, arma::datum::inf);
        V_sc = eg_vec;
        V_sc.each_row() %= inv_ev.t();
        R_inv = V_sc * eg_vec.t();
      }
    }
  }

  for (std::size_t b = 0; b < u_blocks.size(); ++b) {
    const arma::uvec& idx_b = u_blocks[b];
    if (idx_b.n_elem == 1) {
      const arma::uword ib = idx_b(0);
      const double cond_b = 1.0 / std::max(R_inv(ib, ib), 1.0);
      R_work(ib, ib) = std::max(0.0, 1.0 - 0.98 * cond_b);
    } else {
      const arma::mat R_bb = R_inv.submat(idx_b, idx_b);
      const arma::mat Prec_bb = 0.5 * (R_bb + R_bb.t());
      const arma::mat Cond_bb = damped_sym_inv(Prec_bb, 1e-6);
      R_work.submat(idx_b, idx_b) -= 0.98 * Cond_bb;
    }
  }
  R_inv.reset();

  arma::mat Omega;
  if (np > 512) {
    const arma::uword r_sub = std::min(np, k_rank + static_cast<arma::uword>(12));
    if (probe_ptr != nullptr && probe_ptr->n_rows >= np && probe_ptr->n_cols >= r_sub) {
      Omega = probe_ptr->submat(0, 0, np - 1, r_sub - 1);
    } else {
      arma::mat raw_om(np, r_sub);
      for (arma::uword j = 0; j < r_sub; ++j) {
        const double jd = static_cast<double>(j + 1);
        double* col_o = raw_om.colptr(j);
        for (arma::uword i = 0; i < np; ++i) {
          const double id = static_cast<double>(i + 1);
          col_o[i] = std::sin((id * 1.6180339887 + jd) * jd);
        }
      }
      arma::mat R_qr;
      arma::qr_econ(Omega, R_qr, raw_om);
    }
  }

  arma::mat F_cor;
  arma::uword k_use = 0;
  for (int it = 0; it < 3; ++it) {
    symmetrize_inplace(R_work);
    if (np <= 512) {
      arma::vec eg_val;
      arma::mat eg_vec;
      poet_safe_eig_sym(eg_val, eg_vec, R_work);
      k_use = 0;
      for (arma::uword j = 0; j < eg_val.n_elem; ++j) {
        if (eg_val(eg_val.n_elem - 1 - j) > 1e-6 && k_use < k_rank) ++k_use;
      }
      if (k_use < 1) break;
      F_cor.set_size(np, k_use);
      for (arma::uword j = 0; j < k_use; ++j) {
        const arma::uword src_col = eg_val.n_elem - 1 - j;
        F_cor.col(j) = eg_vec.col(src_col) * std::sqrt(eg_val(src_col));
      }
    } else {
      arma::mat Q_it, R_qr;
      arma::mat Y_it = R_work * Omega + Omega;
      arma::qr_econ(Q_it, R_qr, Y_it);
      Y_it = R_work * Q_it + Q_it;
      arma::qr_econ(Q_it, R_qr, Y_it);
      Y_it = R_work * Q_it + Q_it;
      arma::qr_econ(Q_it, R_qr, Y_it);
      Y_it = R_work * Q_it + Q_it;
      arma::mat B_sm = Q_it.t() * Y_it;
      B_sm = 0.5 * (B_sm + B_sm.t());
      arma::vec eg_val;
      arma::mat eg_vec;
      poet_safe_eig_sym(eg_val, eg_vec, B_sm);
      k_use = 0;
      for (arma::uword j = 0; j < eg_val.n_elem; ++j) {
        const double vu = eg_val(eg_val.n_elem - 1 - j) - 1.0;
        if (vu > 1e-6 && k_use < k_rank) ++k_use;
      }
      if (k_use < 1) break;
      arma::mat evecs_top(eg_vec.n_rows, k_use);
      arma::rowvec scales_top(k_use);
      for (arma::uword j = 0; j < k_use; ++j) {
        const arma::uword src_col = eg_val.n_elem - 1 - j;
        evecs_top.col(j) = eg_vec.col(src_col);
        scales_top(j) = std::sqrt(eg_val(src_col) - 1.0);
      }
      F_cor = Q_it * evecs_top;
      F_cor.each_row() %= scales_top;
    }

    for (arma::uword r = 0; r < np; ++r) {
      double rn2 = 0.0;
      for (arma::uword j = 0; j < k_use; ++j) {
        const double v = F_cor(r, j);
        rn2 += v * v;
      }
      const double rn = std::sqrt(rn2);
      if (rn > 0.995) {
        const double mult = 0.995 / rn;
        for (arma::uword j = 0; j < k_use; ++j) F_cor(r, j) *= mult;
      }
    }

    if (it < 2) {
      for (std::size_t b = 0; b < u_blocks.size(); ++b) {
        const arma::uvec& idx_b = u_blocks[b];
        const arma::mat F_b = F_cor.rows(idx_b);
        R_work.submat(idx_b, idx_b) = F_b * F_b.t();
      }
    }
  }

  if (k_use >= 1) {
    for (arma::uword j = 0; j < k_use; ++j) {
      const double* fc_col = F_cor.colptr(j);
      for (arma::uword r = 0; r < np; ++r) {
        F_out(j, pos_c(r)) = fc_col[r] * sd_c(r);
      }
    }
  }

  return F_out;
}

inline void eval_sem_basis_profiles(
    const arma::mat& UL,
    const arma::mat& UR,
    const arma::mat& VL,
    const arma::mat& VR,
    const std::vector<std::vector<LagSpan>>& lag_spans,
    const arma::mat& f_u,
    const arma::mat& f_v,
    bool any_fu,
    bool any_fv,
    bool need_mlag,
    arma::uword L_max,
    arma::mat& W_prod,
    arma::mat& T_stat,
    arma::mat& T_dyn
) {
  const arma::uword m = UL.n_rows;
  const arma::uword k_c = UL.n_cols;
  const arma::uword L1 = L_max + 1;
  const arma::uword M_dyn = f_u.n_cols;
  T_stat.zeros(k_c, L1);
  T_dyn.zeros(k_c, M_dyn);
  if (m == 0 || k_c == 0) return;

  W_prod.set_size(m, k_c);
  for (arma::uword c = 0; c < k_c; ++c) {
    const double* ul = UL.colptr(c);
    const double* ur = UR.colptr(c);
    double* wp = W_prod.colptr(c);
    double s0 = 0.0;
    for (arma::uword t = 0; t < m; ++t) {
      const double p = ul[t] * ur[t];
      wp[t] = p;
      s0 += p;
    }
    T_stat(c, 0) = s0;
  }

  if (need_mlag) {
    for (arma::uword d = 1; d <= L_max && (d - 1) < lag_spans.size(); ++d) {
      const std::vector<LagSpan>& spans_d = lag_spans[d - 1];
      if (spans_d.empty()) continue;
      for (arma::uword c = 0; c < k_c; ++c) {
        const double* ul = UL.colptr(c);
        const double* ur = UR.colptr(c);
        double acc = 0.0;
        for (std::size_t s = 0; s < spans_d.size(); ++s) {
          const double* a = ul + spans_d[s].s0;
          const double* b = ur + spans_d[s].s1;
          const arma::uword len = spans_d[s].len;
          for (arma::uword k = 0; k < len; ++k) acc += a[k] * b[k];
        }
        T_stat(c, d) = acc;
      }
    }
  }

  if (M_dyn > 0) {
    if (any_fu) {
      T_dyn = W_prod.t() * f_u;
    }
    const bool has_V = (VL.n_rows == m && VR.n_rows == m && VL.n_cols == k_c && VR.n_cols == k_c);
    if (any_fv && has_V) {
      for (arma::uword c = 0; c < k_c; ++c) {
        const double* vl = VL.colptr(c);
        const double* vr = VR.colptr(c);
        double* wp = W_prod.colptr(c);
        for (arma::uword t = 0; t < m; ++t) wp[t] = vl[t] * vr[t];
      }
      T_dyn += W_prod.t() * f_v;
    }
  }
}

inline arma::mat center_trial_op_cols(const arma::mat& U_in, const arma::uvec& ok_idx) {
  const arma::uword m = U_in.n_rows;
  const arma::uword m_t = U_in.n_cols;
  arma::mat U_out(m, m_t, arma::fill::zeros);
  const arma::uword m_ok = ok_idx.n_elem;
  if (m == 0 || m_ok == 0) return U_out;
  if (m_ok == 1) {
    U_out.col(ok_idx(0)) = U_in.col(ok_idx(0));
    return U_out;
  }
  arma::vec mu(m, arma::fill::zeros);
  for (arma::uword k = 0; k < m_ok; ++k) {
    mu += U_in.col(ok_idx(k));
  }
  mu /= static_cast<double>(m_ok);
  const double inv_sc = 1.0 / std::sqrt(1.0 - 1.0 / static_cast<double>(m_ok));
  for (arma::uword k = 0; k < m_ok; ++k) {
    const arma::uword c = ok_idx(k);
    U_out.col(c) = (U_in.col(c) - mu) * inv_sc;
  }
  return U_out;
}

} // namespace

// [[Rcpp::export]]
arma::cube poet_build_Xty_bulk_cpp(
    const Rcpp::List& E_runs,
    const Rcpp::List& X_rep_runs,
    const Rcpp::IntegerVector& rep_grp,
    const arma::mat& Xty_diag,
    const Rcpp::List& adj_idx1_runs,
    const Rcpp::List& lag_pairs_runs,
    int G_rep_in,
    int L_max_in,
    int B_tot_in
) {
  const arma::uword n_runs = static_cast<arma::uword>(E_runs.size());
  const arma::uword P = static_cast<arma::uword>(rep_grp.size());
  const arma::uword G_rep = static_cast<arma::uword>(std::max(1, G_rep_in));
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword B_tot = static_cast<arma::uword>(B_tot_in);

  // Store with slice = P, col = P, row = B_tot so layout matches R array(dim = c(B_tot, P, P))!
  arma::cube Xty_bulk(B_tot, P, P, arma::fill::zeros);
  if (n_runs == 0 || P == 0 || B_tot == 0) return Xty_bulk;

  std::vector<arma::uvec> grp_cols(G_rep);
  for (arma::uword k = 0; k < G_rep; ++k) {
    std::vector<arma::uword> tmp;
    for (arma::uword g = 0; g < P; ++g) {
      if (static_cast<arma::uword>(std::max(1, rep_grp[g]) - 1) == k) tmp.push_back(g);
    }
    grp_cols[k] = arma::uvec(tmp);
  }

  const double inv_sqrt2 = 1.0 / std::sqrt(2.0);

  for (arma::uword r = 0; r < n_runs; ++r) {
    Rcpp::NumericMatrix E_nm = Rcpp::as<Rcpp::NumericMatrix>(E_runs[r]);
    const arma::mat E_r(E_nm.begin(), static_cast<arma::uword>(E_nm.nrow()),
                        static_cast<arma::uword>(E_nm.ncol()), false, true);
    const arma::uword m = E_r.n_rows;
    if (m == 0) continue;

    const arma::uvec adj_idx0 = to_zero_based_uvec(Rcpp::as<Rcpp::IntegerVector>(adj_idx1_runs[r]));
    const std::vector<arma::umat> lag_pairs0 = to_zero_based_lag_pairs(Rcpp::as<Rcpp::List>(lag_pairs_runs[r]), L_max);
    const Rcpp::List X_list_r = Rcpp::as<Rcpp::List>(X_rep_runs[r]);

    // Precompute normalized lag-d residual cross-product matrices C_d (P x P) once per run!
    std::vector<arma::mat> C_lag(L_max + 1);
    if (L_max >= 2) {
      for (arma::uword d = 2; d <= L_max; ++d) {
        const arma::umat& pd = lag_pairs0[d - 1];
        const double N_d = 0.5 * static_cast<double>(pd.n_rows);
        if (N_d > 0.0) {
          C_lag[d] = (1.0 / std::sqrt(2.0 * N_d)) * (E_r.rows(pd.col(0)).t() * E_r.rows(pd.col(1)));
        }
      }
    }

    for (arma::uword ka = 0; ka < G_rep; ++ka) {
      const arma::uvec& ca = grp_cols[ka];
      if (ca.n_elem == 0) continue;
      const arma::mat EA = E_r.cols(ca);

      for (arma::uword kb = ka; kb < G_rep; ++kb) {
        const arma::uvec& cb = grp_cols[kb];
        if (cb.n_elem == 0) continue;
        const arma::mat EB = E_r.cols(cb);
        const arma::uword slot_idx = ka * G_rep + kb;
        Rcpp::NumericMatrix X_nm = Rcpp::as<Rcpp::NumericMatrix>(X_list_r[slot_idx]);
        const arma::mat Xr(X_nm.begin(), static_cast<arma::uword>(X_nm.nrow()),
                           static_cast<arma::uword>(X_nm.ncol()), false, true);

        arma::mat Z_ell(m, cb.n_elem);
        for (arma::uword ell = 0; ell < B_tot; ++ell) {
          if (arma::all(Xr.col(ell) == 0.0)) continue;
          const double* x_col = Xr.colptr(ell);
          Z_ell = EB;
          for (arma::uword c = 0; c < cb.n_elem; ++c) {
            double* zc = Z_ell.colptr(c);
            for (arma::uword t = 0; t < m; ++t) zc[t] *= x_col[t];
          }
          for (arma::uword k = 0; k < adj_idx0.n_elem; ++k) {
            const arma::uword i0 = adj_idx0(k);
            if (i0 + 1 < m) {
              const double w1 = x_col[m + i0] * inv_sqrt2;
              if (w1 != 0.0) {
                for (arma::uword c = 0; c < cb.n_elem; ++c) {
                  Z_ell(i0 + 1, c) += w1 * EB(i0, c);
                  Z_ell(i0, c) += w1 * EB(i0 + 1, c);
                }
              }
            }
          }

          arma::mat M_ell = EA.t() * Z_ell;
          if (L_max >= 2) {
            for (arma::uword d = 2; d <= L_max; ++d) {
              const double wd = x_col[2 * m - 1 + (d - 2)];
              if (std::abs(wd) > 1e-14 && C_lag[d].n_rows == P) {
                M_ell += wd * C_lag[d].submat(ca, cb);
              }
            }
          }

          for (arma::uword jb = 0; jb < cb.n_elem; ++jb) {
            const arma::uword h = cb(jb);
            for (arma::uword ia = 0; ia < ca.n_elem; ++ia) {
              const arma::uword g = ca(ia);
              const double val = M_ell(ia, jb);
              Xty_bulk(ell, g, h) += val;
              if (ka != kb) Xty_bulk(ell, h, g) += val;
            }
          }
        }
      }
    }
  }

  for (arma::uword g = 0; g < P; ++g) {
    if (g < Xty_diag.n_cols) {
      for (arma::uword ell = 0; ell < B_tot; ++ell) {
        Xty_bulk(ell, g, g) = Xty_diag(ell, g);
      }
    }
  }

  return Xty_bulk;
}

// [[Rcpp::export]]
arma::mat poet_extract_psd_factors_cpp(
    const arma::mat& C_in,
    int k_rank_in,
    int nC_in = 0,
    int n_lags_in = 1,
    Rcpp::Nullable<Rcpp::NumericMatrix> probe_cache_r = R_NilValue
) {
  arma::mat C_work = C_in;
  arma::mat probe_mat;
  const arma::mat* probe_ptr = nullptr;
  if (probe_cache_r.isNotNull()) {
    Rcpp::NumericMatrix pm(probe_cache_r);
    probe_mat = arma::mat(pm.begin(), static_cast<arma::uword>(pm.nrow()),
                          static_cast<arma::uword>(pm.ncol()), false, true);
    probe_ptr = &probe_mat;
  }
  return extract_psd_factors_inplace(
    C_work,
    static_cast<arma::uword>(std::max(0, k_rank_in)),
    static_cast<arma::uword>(std::max(0, nC_in)),
    static_cast<arma::uword>(std::max(1, n_lags_in)),
    probe_ptr
  );
}

namespace {

struct VspInfo {
  bool has_rwls = false;
  int mode = 0; // 0 = none, 1 = scale, 2 = woodbury
  arma::vec sqrt_w;
  arma::mat ua;
  arma::vec inv_fac;
  bool has_udiff = false;
  arma::vec u_diff;
  std::vector<arma::vec> b_row_sums;
  CsrMat W_obs;
};

inline VspInfo parse_vsp_info(const Rcpp::List& vl, arma::uword m, arma::uword n_lags) {
  VspInfo info;
  Rcpp::List w_csr = Rcpp::as<Rcpp::List>(vl["W_obs_csr"]);
  info.W_obs = parse_csr_components(
    Rcpp::as<Rcpp::IntegerVector>(w_csr["row_ptr"]),
    Rcpp::as<Rcpp::IntegerVector>(w_csr["col_idx"]),
    Rcpp::as<Rcpp::NumericVector>(w_csr["val"]),
    m, m
  );
  info.has_rwls = vl.containsElementNamed("has_rwls") && Rcpp::as<bool>(vl["has_rwls"]);
  if (info.has_rwls) {
    const std::string rmode = Rcpp::as<std::string>(vl["rwls_mode"]);
    if (rmode == "scale" && !Rf_isNull(vl["sqrt_w_use"])) {
      info.mode = 1;
      info.sqrt_w = Rcpp::as<arma::vec>(vl["sqrt_w_use"]);
    } else if (rmode == "woodbury" && !Rf_isNull(vl["ua"])) {
      info.mode = 2;
      info.ua = Rcpp::as<arma::mat>(vl["ua"]);
      info.inv_fac = Rcpp::as<arma::vec>(vl["inv_fac_a"]);
    }
    if (!Rf_isNull(vl["u_diff"]) && !Rf_isNull(vl["b_row_sums"])) {
      info.has_udiff = true;
      info.u_diff = Rcpp::as<arma::vec>(vl["u_diff"]);
      Rcpp::List brs = Rcpp::as<Rcpp::List>(vl["b_row_sums"]);
      info.b_row_sums.resize(n_lags);
      for (arma::uword la = 0; la < n_lags; ++la) {
        if (static_cast<R_xlen_t>(la) < brs.size() && !Rf_isNull(brs[la])) {
          info.b_row_sums[la] = Rcpp::as<arma::vec>(brs[la]);
        }
      }
    }
  }
  return info;
}

inline arma::mat reconstruct_V_obs_from_vsp(
    const arma::mat& Uu,
    const arma::uvec& ok_idx,
    const VspInfo& info,
    arma::uword li
) {
  const arma::uword m = Uu.n_rows;
  const arma::uword m_t = Uu.n_cols;
  arma::mat V_out(m, m_t, arma::fill::zeros);
  if (ok_idx.n_elem == 0 || m == 0) return V_out;

  arma::mat U0_ok = Uu.cols(ok_idx);
  if (info.has_rwls) {
    if (info.mode == 1 && info.sqrt_w.n_elem == m) {
      U0_ok.each_col() %= info.sqrt_w;
    } else if (info.mode == 2 && info.ua.n_cols > 0) {
      arma::mat Ut = info.ua.t() * U0_ok;
      Ut.each_col() %= info.inv_fac;
      U0_ok += info.ua * Ut;
    }
    if (info.has_udiff && li < info.b_row_sums.size() && info.b_row_sums[li].n_elem >= m_t) {
      const arma::vec s_ok = info.b_row_sums[li].elem(ok_idx);
      U0_ok -= info.u_diff * s_ok.t();
    }
  }
  V_out.cols(ok_idx) = csr_trans_mult_dense(info.W_obs, U0_ok);
  return V_out;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List poet_stage_e_stratum_moments_cpp(
    const Rcpp::List& U_si,
    const Rcpp::List& V_si,
    const Rcpp::List& ok_si,
    const Rcpp::List& lag_pairs,
    const arma::mat& f_dyn_r,
    const arma::vec& gm_vec,
    const arma::mat& Gamma_stat_cols,
    const arma::mat& B_dyn_cols,
    const arma::vec& sig0_rob_cols,
    const arma::vec& rsc2_cols,
    int L_max_in,
    int K_tcor_in,
    int D_lag_in,
    bool return_panel,
    Rcpp::Nullable<Rcpp::List> vsp_si_r = R_NilValue
) {
  const arma::uword n_lags = static_cast<arma::uword>(U_si.size());
  const arma::uword n_u = Gamma_stat_cols.n_cols;
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword K_tcor = static_cast<arma::uword>(std::max(1, K_tcor_in));
  const arma::uword D_lag = static_cast<arma::uword>(std::max(1, D_lag_in));

  arma::uword m_t = 0;
  if (n_lags > 0) {
    Rcpp::NumericMatrix u0 = Rcpp::as<Rcpp::NumericMatrix>(U_si[0]);
    m_t = static_cast<arma::uword>(u0.ncol());
  }

  Rcpp::NumericVector s2_r(static_cast<R_xlen_t>(m_t * n_u * n_lags), R_NaReal);
  s2_r.attr("dim") = Rcpp::IntegerVector::create(m_t, n_u, n_lags);
  Rcpp::NumericVector se_r(static_cast<R_xlen_t>(m_t * n_u * n_lags), R_NaReal);
  se_r.attr("dim") = Rcpp::IntegerVector::create(m_t, n_u, n_lags);
  double* s2_ptr = REAL(s2_r);
  double* se_ptr = REAL(se_r);

  Rcpp::NumericVector tcor_r;
  double* tcor_ptr = nullptr;
  if (return_panel) {
    tcor_r = Rcpp::NumericVector(static_cast<R_xlen_t>(K_tcor * m_t * n_u * n_lags), 0.0);
    tcor_r.attr("dim") = Rcpp::IntegerVector::create(K_tcor, m_t, n_u, n_lags);
    tcor_ptr = REAL(tcor_r);
  }

  Rcpp::NumericVector lvec_r;
  double* lvec_ptr = nullptr;
  if (return_panel && n_lags >= 2) {
    lvec_r = Rcpp::NumericVector(static_cast<R_xlen_t>(D_lag * m_t * n_u * n_lags), 0.0);
    lvec_r.attr("dim") = Rcpp::IntegerVector::create(D_lag, m_t, n_u, n_lags);
    lvec_ptr = REAL(lvec_r);
  }

  if (n_lags == 0 || n_u == 0 || m_t == 0) {
    return Rcpp::List::create(
      Rcpp::Named("s2_trial") = s2_r,
      Rcpp::Named("se") = se_r,
      Rcpp::Named("tcor") = return_panel ? SEXP(tcor_r) : R_NilValue,
      Rcpp::Named("lvec") = (return_panel && n_lags >= 2) ? SEXP(lvec_r) : R_NilValue
    );
  }

  Rcpp::NumericMatrix u0_nm = Rcpp::as<Rcpp::NumericMatrix>(U_si[0]);
  const arma::uword m_rows = static_cast<arma::uword>(u0_nm.nrow());
  const std::vector<arma::umat> lag_pairs0 = to_zero_based_lag_pairs(lag_pairs, L_max);
  const std::vector<std::vector<LagSpan>> lag_spans = build_lag_spans(lag_pairs0, m_rows);
  const bool need_mlag = (Gamma_stat_cols.n_rows > 1) &&
    arma::any(arma::abs(arma::vectorise(Gamma_stat_cols.rows(1, Gamma_stat_cols.n_rows - 1))) > 1e-14);

  const arma::uword M_dyn = f_dyn_r.n_cols;
  arma::mat f_u(m_rows, M_dyn, arma::fill::zeros);
  arma::mat f_v(m_rows, M_dyn, arma::fill::zeros);
  bool any_fu = false;
  bool any_fv = false;
  const bool need_dyn = (B_dyn_cols.n_elem > 0) &&
    arma::any(arma::abs(arma::vectorise(B_dyn_cols)) > 1e-14);
  if (need_dyn && m_rows > 0) {
    for (arma::uword j = 0; j < M_dyn && j < gm_vec.n_elem; ++j) {
      const double gm_j = gm_vec(j);
      const double wu = 1.0 - gm_j;
      if (std::abs(wu) > 1e-14) {
        f_u.col(j) = wu * f_dyn_r.col(j);
        any_fu = true;
      }
      if (std::abs(gm_j) > 1e-14) {
        f_v.col(j) = gm_j * f_dyn_r.col(j);
        any_fv = true;
      }
    }
  }

  const bool has_vsp = vsp_si_r.isNotNull();
  VspInfo vsp_info;
  if (has_vsp) {
    vsp_info = parse_vsp_info(Rcpp::List(vsp_si_r), m_rows, n_lags);
  }

  std::vector<arma::mat> U_cent_l(n_lags);
  std::vector<arma::mat> V_cent_l(n_lags);
  arma::mat W_prod, T_stat, T_dyn;

  for (arma::uword li = 0; li < n_lags; ++li) {
    Rcpp::NumericMatrix u_nm = Rcpp::as<Rcpp::NumericMatrix>(U_si[li]);
    const arma::mat Uu(u_nm.begin(), static_cast<arma::uword>(u_nm.nrow()),
                       static_cast<arma::uword>(u_nm.ncol()), false, true);

    std::vector<arma::uword> ok_vec;
    if (!Rf_isNull(ok_si[li])) {
      Rcpp::LogicalVector okl = Rcpp::as<Rcpp::LogicalVector>(ok_si[li]);
      for (int c = 0; c < okl.size(); ++c) {
        if (okl[c] == TRUE) ok_vec.push_back(static_cast<arma::uword>(c));
      }
    } else {
      ok_vec.resize(m_t);
      for (arma::uword c = 0; c < m_t; ++c) ok_vec[c] = c;
    }
    const arma::uvec ok_idx(ok_vec);

    arma::mat Vu_built;
    arma::mat Vu_view;
    const bool use_v_list = (static_cast<R_xlen_t>(li) < V_si.size()) && !Rf_isNull(V_si[li]);
    if (use_v_list) {
      Rcpp::NumericMatrix v_nm = Rcpp::as<Rcpp::NumericMatrix>(V_si[li]);
      Vu_view = arma::mat(v_nm.begin(), static_cast<arma::uword>(v_nm.nrow()),
                          static_cast<arma::uword>(v_nm.ncol()), false, true);
    } else if (has_vsp) {
      Vu_built = reconstruct_V_obs_from_vsp(Uu, ok_idx, vsp_info, li);
    } else {
      Vu_built.zeros(m_rows, m_t);
    }
    const arma::mat& Vu = use_v_list ? Vu_view : Vu_built;

    U_cent_l[li] = center_trial_op_cols(Uu, ok_idx);
    V_cent_l[li] = center_trial_op_cols(Vu, ok_idx);

    if (ok_idx.n_elem == 0) continue;

    const arma::mat Uc = U_cent_l[li].cols(ok_idx);
    const arma::mat Vc = V_cent_l[li].cols(ok_idx);
    eval_sem_basis_profiles(Uc, Uc, Vc, Vc, lag_spans, f_u, f_v, any_fu, any_fv, need_mlag, L_max, W_prod, T_stat, T_dyn);
    const arma::mat raw_m = T_stat * Gamma_stat_cols + T_dyn * B_dyn_cols;

    for (arma::uword u = 0; u < n_u; ++u) {
      const double rsc2 = rsc2_cols(u);
      const double s2_rob = sig0_rob_cols(u) * sig0_rob_cols(u) * rsc2;
      for (arma::uword k = 0; k < ok_idx.n_elem; ++k) {
        const arma::uword ti = ok_idx(k);
        const double v_base = std::max(1e-10, s2_rob * T_stat(k, 0));
        const double v_dyn = std::max(0.15 * v_base, rsc2 * raw_m(k, u));
        const R_xlen_t idx_s = static_cast<R_xlen_t>(ti) + m_t * (u + n_u * li);
        s2_ptr[idx_s] = v_dyn;
        se_ptr[idx_s] = std::sqrt(v_dyn);
      }
    }

    if (return_panel && m_t >= 2) {
      eval_sem_basis_profiles(Uu, Uu, Vu, Vu, lag_spans, f_u, f_v, any_fu, any_fv, need_mlag, L_max, W_prod, T_stat, T_dyn);
      const arma::mat raw_u = T_stat * Gamma_stat_cols + T_dyn * B_dyn_cols;
      arma::mat vu_dyn(m_t, n_u);
      for (arma::uword u = 0; u < n_u; ++u) {
        const double rsc2 = rsc2_cols(u);
        const double s2_rob = sig0_rob_cols(u) * sig0_rob_cols(u) * rsc2;
        for (arma::uword ti = 0; ti < m_t; ++ti) {
          const double vub = std::max(1e-12, s2_rob * T_stat(ti, 0));
          vu_dyn(ti, u) = std::max(0.15 * vub, rsc2 * raw_u(ti, u));
        }
      }

      std::vector<bool> ok_mask(m_t, false);
      for (arma::uword k = 0; k < ok_idx.n_elem; ++k) ok_mask[ok_idx(k)] = true;

      const arma::uword kd_max = std::min(K_tcor, m_t - 1);
      for (arma::uword kd = 1; kd <= kd_max; ++kd) {
        std::vector<arma::uword> ia_v, ib_v;
        for (arma::uword i = 0; i + kd < m_t; ++i) {
          if (ok_mask[i] && ok_mask[i + kd]) {
            ia_v.push_back(i);
            ib_v.push_back(i + kd);
          }
        }
        if (ia_v.empty()) continue;
        const arma::uvec ia_u(ia_v), ib_u(ib_v);
        eval_sem_basis_profiles(
          Uu.cols(ia_u), Uu.cols(ib_u), Vu.cols(ia_u), Vu.cols(ib_u),
          lag_spans, f_u, f_v, any_fu, any_fv, need_mlag, L_max, W_prod, T_stat, T_dyn
        );
        const arma::mat c_mat = T_stat * Gamma_stat_cols + T_dyn * B_dyn_cols;
        for (arma::uword u = 0; u < n_u; ++u) {
          const double rsc2 = rsc2_cols(u);
          for (arma::uword k = 0; k < ia_u.n_elem; ++k) {
            const arma::uword ia = ia_u(k);
            const arma::uword ib = ib_u(k);
            const double c_kd = rsc2 * c_mat(k, u);
            const double den = std::sqrt(std::max(1e-20, vu_dyn(ia, u) * vu_dyn(ib, u)));
            const double tc = std::min(0.95, std::max(-0.95, c_kd / den));
            const R_xlen_t idx_tc = static_cast<R_xlen_t>(kd - 1) + K_tcor * (ia + m_t * (u + n_u * li));
            tcor_ptr[idx_tc] = tc;
          }
        }
      }
    }
  }

  if (return_panel && n_lags >= 2) {
    // Cross-lag covariances for each pair (la, lb), then per-(u, ti) PSD projection + eigendecomposition
    std::vector<arma::cube> Cg_u(n_u, arma::cube(n_lags, n_lags, m_t, arma::fill::zeros));
    for (arma::uword la = 0; la < n_lags; ++la) {
      for (arma::uword u = 0; u < n_u; ++u) {
        for (arma::uword ti = 0; ti < m_t; ++ti) {
          const double v = s2_ptr[ti + m_t * (u + n_u * la)];
          Cg_u[u](la, la, ti) = std::isfinite(v) ? v : 0.0;
        }
      }
      for (arma::uword lb = la + 1; lb < n_lags; ++lb) {
        eval_sem_basis_profiles(
          U_cent_l[la], U_cent_l[lb], V_cent_l[la], V_cent_l[lb],
          lag_spans, f_u, f_v, any_fu, any_fv, need_mlag, L_max, W_prod, T_stat, T_dyn
        );
        const arma::mat cab_m = T_stat * Gamma_stat_cols + T_dyn * B_dyn_cols;
        for (arma::uword u = 0; u < n_u; ++u) {
          const double rsc2 = rsc2_cols(u);
          for (arma::uword ti = 0; ti < m_t; ++ti) {
            const double cab = rsc2 * cab_m(ti, u);
            Cg_u[u](la, lb, ti) = cab;
            Cg_u[u](lb, la, ti) = cab;
          }
        }
      }
    }

    arma::vec eg_val;
    arma::mat eg_vec;
    for (arma::uword u = 0; u < n_u; ++u) {
      for (arma::uword ti = 0; ti < m_t; ++ti) {
        const arma::mat Ci = project_trial_err_psd_impl(Cg_u[u].slice(ti), 0.98);
        poet_safe_eig_sym(eg_val, eg_vec, Ci);
        arma::uword k_l = 0;
        for (arma::uword j = 0; j < eg_val.n_elem; ++j) {
          if (eg_val(eg_val.n_elem - 1 - j) > 1e-12 && k_l < D_lag) ++k_l;
        }
        for (arma::uword j = 0; j < k_l; ++j) {
          const arma::uword src_col = eg_val.n_elem - 1 - j;
          const double sc_ev = std::sqrt(eg_val(src_col));
          const double* v_ptr = eg_vec.colptr(src_col);
          for (arma::uword la = 0; la < n_lags; ++la) {
            const R_xlen_t idx_lv = static_cast<R_xlen_t>(j) + D_lag * (ti + m_t * (u + n_u * la));
            lvec_ptr[idx_lv] = v_ptr[la] * sc_ev;
          }
        }
      }
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("s2_trial") = s2_r,
    Rcpp::Named("se") = se_r,
    Rcpp::Named("tcor") = return_panel ? SEXP(tcor_r) : R_NilValue,
    Rcpp::Named("lvec") = (return_panel && n_lags >= 2) ? SEXP(lvec_r) : R_NilValue
  );
}

// [[Rcpp::export]]
Rcpp::NumericVector poet_stage_e_component_svec_cpp(
    const Rcpp::List& U_sub_strata,
    const Rcpp::List& ok_sub_strata,
    const Rcpp::List& vsp_sub_strata,
    const Rcpp::IntegerVector& map_s_idx1,
    const Rcpp::List& G_stat_sub,
    const Rcpp::List& B_dyn_sub,
    const Rcpp::List& lag_pairs,
    const arma::mat& f_dyn_r,
    const arma::vec& gm_vec,
    const arma::vec& run_scale_Cu,
    const Rcpp::NumericVector& s2_comp_arr,
    Rcpp::Nullable<Rcpp::NumericMatrix> probe_cache_r,
    int d_m_in,
    int m_t_in,
    int n_lags_in,
    int L_max_in
) {
  const arma::uword n_sC = static_cast<arma::uword>(U_sub_strata.size());
  const arma::uword nC = static_cast<arma::uword>(map_s_idx1.size());
  const arma::uword d_m = static_cast<arma::uword>(std::max(1, d_m_in));
  const arma::uword m_t = static_cast<arma::uword>(std::max(1, m_t_in));
  const arma::uword n_lags = static_cast<arma::uword>(std::max(1, n_lags_in));
  const arma::uword L_max = static_cast<arma::uword>(std::max(1, L_max_in));
  const arma::uword q_m = nC * n_lags;
  const arma::uword q_sC = n_sC * n_lags;

  Rcpp::NumericVector svec_out(static_cast<R_xlen_t>(d_m * m_t * nC * n_lags), 0.0);
  svec_out.attr("dim") = Rcpp::IntegerVector::create(d_m, m_t, nC, n_lags);
  Rcpp::IntegerVector counts(4);
  svec_out.attr("repair_counts") = counts;
  if (nC == 0 || n_sC == 0) return svec_out;

  Rcpp::List u0_list = Rcpp::as<Rcpp::List>(U_sub_strata[0]);
  Rcpp::NumericMatrix u00 = Rcpp::as<Rcpp::NumericMatrix>(u0_list[0]);
  const arma::uword m = static_cast<arma::uword>(u00.nrow());
  if (m == 0) return svec_out;

  std::vector<VspInfo> vsp(n_sC);
  for (arma::uword isi = 0; isi < n_sC; ++isi) {
    vsp[isi] = parse_vsp_info(Rcpp::as<Rcpp::List>(vsp_sub_strata[isi]), m, n_lags);
  }

  // Bind zero-copy views to U_sub_strata and precompute per-(la, isi) centering means & scales
  std::vector<arma::mat> U_views(q_sC);
  std::vector<std::vector<bool>> ok_masks(q_sC, std::vector<bool>(m_t, false));
  arma::uvec m_ok_vec(q_sC, arma::fill::zeros);
  arma::vec inv_sc_vec(q_sC, arma::fill::ones);
  arma::mat mu_U(m, q_sC, arma::fill::zeros);
  arma::vec mu_s(q_sC, arma::fill::zeros);

  for (arma::uword isi = 0; isi < n_sC; ++isi) {
    Rcpp::List u_l = Rcpp::as<Rcpp::List>(U_sub_strata[isi]);
    Rcpp::List ok_l = Rcpp::as<Rcpp::List>(ok_sub_strata[isi]);
    for (arma::uword la = 0; la < n_lags; ++la) {
      const arma::uword col_k = la * n_sC + isi;
      Rcpp::NumericMatrix unm = Rcpp::as<Rcpp::NumericMatrix>(u_l[la]);
      U_views[col_k] = arma::mat(unm.begin(), m, m_t, false, true);
      arma::uword cnt = 0;
      if (!Rf_isNull(ok_l[la])) {
        Rcpp::LogicalVector okl = Rcpp::as<Rcpp::LogicalVector>(ok_l[la]);
        for (arma::uword ti = 0; ti < m_t && static_cast<R_xlen_t>(ti) < okl.size(); ++ti) {
          if (okl[ti] == TRUE) {
            ok_masks[col_k][ti] = true;
            ++cnt;
            mu_U.col(col_k) += U_views[col_k].col(ti);
            if (vsp[isi].has_udiff && vsp[isi].b_row_sums[la].n_elem > ti) {
              mu_s(col_k) += vsp[isi].b_row_sums[la](ti);
            }
          }
        }
      }
      m_ok_vec(col_k) = cnt;
      if (cnt > 1) {
        mu_U.col(col_k) /= static_cast<double>(cnt);
        mu_s(col_k) /= static_cast<double>(cnt);
        inv_sc_vec(col_k) = 1.0 / std::sqrt(1.0 - 1.0 / static_cast<double>(cnt));
      }
    }
  }

  arma::mat probe_mat;
  const arma::mat* probe_ptr = nullptr;
  if (probe_cache_r.isNotNull()) {
    Rcpp::NumericMatrix pm(probe_cache_r);
    probe_mat = arma::mat(pm.begin(), static_cast<arma::uword>(pm.nrow()),
                          static_cast<arma::uword>(pm.ncol()), false, true);
    probe_ptr = &probe_mat;
  }

  const arma::uvec map_s0 = to_zero_based_uvec(map_s_idx1);
  bool identity_map = (n_sC == nC);
  if (identity_map) {
    for (arma::uword i = 0; i < nC; ++i) {
      if (map_s0(i) != i) {
        identity_map = false;
        break;
      }
    }
  }
  const std::vector<arma::umat> lag_pairs0 = to_zero_based_lag_pairs(lag_pairs, L_max);
  const std::vector<std::vector<LagSpan>> lag_spans = build_lag_spans(lag_pairs0, m);
  const double* s2_in_ptr = REAL(s2_comp_arr);
  double* svec_ptr = REAL(svec_out);

  // Pre-parse and pre-scale (nC x nC) coefficient matrices once outside the trial loop!
  const bool has_rsc = (run_scale_Cu.n_elem == nC);
  auto scale_coeff_mat = [&](const arma::mat& M_in) {
    if (!has_rsc) return M_in;
    arma::mat M_sc = M_in;
    M_sc.each_col() %= run_scale_Cu;
    M_sc.each_row() %= run_scale_Cu.t();
    return M_sc;
  };
  const arma::uword n_gstat = static_cast<arma::uword>(G_stat_sub.size());
  std::vector<arma::mat> G_mats(n_gstat);
  std::vector<bool> G_active(n_gstat, false);
  for (arma::uword d = 0; d < n_gstat; ++d) {
    Rcpp::NumericMatrix g_nm = Rcpp::as<Rcpp::NumericMatrix>(G_stat_sub[d]);
    const arma::mat Gm(g_nm.begin(), nC, nC, false, true);
    if (d == 0 || arma::any(arma::abs(arma::vectorise(Gm)) > 1e-14)) {
      G_mats[d] = scale_coeff_mat(Gm);
      G_active[d] = true;
    }
  }
  const arma::uword M_dyn = static_cast<arma::uword>(B_dyn_sub.size());
  std::vector<arma::mat> B_mats(M_dyn);
  std::vector<bool> B_active(M_dyn, false);
  for (arma::uword j = 0; j < M_dyn; ++j) {
    if (j >= f_dyn_r.n_cols || j >= gm_vec.n_elem) break;
    Rcpp::NumericMatrix b_nm = Rcpp::as<Rcpp::NumericMatrix>(B_dyn_sub[j]);
    const arma::mat Bm(b_nm.begin(), nC, nC, false, true);
    if (arma::any(arma::abs(arma::vectorise(Bm)) > 1e-14)) {
      B_mats[j] = scale_coeff_mat(Bm);
      B_active[j] = true;
    }
  }

  // Pre-classify symmetric lag span pairs (so (s0,s1) + (s1,s0) needs only 1 dgemm instead of 2)
  std::vector<std::vector<LagSpan>> half_spans(lag_spans.size());
  std::vector<bool> lag_is_sym_half(lag_spans.size(), false);
  arma::uword n_active_lags = 0;
  for (arma::uword d = 1; d <= L_max && d < n_gstat; ++d) {
    if (!G_active[d] || (d - 1) >= lag_spans.size()) continue;
    ++n_active_lags;
    const std::vector<LagSpan>& sp_all = lag_spans[d - 1];
    if (sp_all.empty() || sp_all.size() > 16) continue;
    bool all_paired = true;
    std::vector<LagSpan> h_sp;
    for (std::size_t s = 0; s < sp_all.size(); ++s) {
      const LagSpan& a = sp_all[s];
      if (a.s0 == a.s1) {
        all_paired = false;
        break;
      }
      bool found_rev = false;
      for (std::size_t t = 0; t < sp_all.size(); ++t) {
        if (sp_all[t].s0 == a.s1 && sp_all[t].s1 == a.s0 && sp_all[t].len == a.len) {
          found_rev = true;
          break;
        }
      }
      if (!found_rev) {
        all_paired = false;
        break;
      }
      if (a.s0 < a.s1) h_sp.push_back(a);
    }
    if (all_paired && !h_sp.empty()) {
      half_spans[d - 1] = std::move(h_sp);
      lag_is_sym_half[d - 1] = true;
    }
  }

  // Pre-split dynamic profiles into positive and negative square-root row weights (skipping zeros!)
  std::vector<arma::uvec> dyn_pos_idx(M_dyn), dyn_neg_idx(M_dyn);
  std::vector<arma::vec> dyn_pos_sqrt(M_dyn), dyn_neg_sqrt(M_dyn);
  arma::uword n_active_u_dyn = 0, n_active_v_dyn = 0;
  for (arma::uword j = 0; j < M_dyn; ++j) {
    if (!B_active[j]) continue;
    if (gm_vec(j) < 1.0) ++n_active_u_dyn;
    if (gm_vec(j) > 0.0) ++n_active_v_dyn;
    const double* fj = f_dyn_r.colptr(j);
    std::vector<arma::uword> pi, ni;
    std::vector<double> ps, ns;
    for (arma::uword r = 0; r < m; ++r) {
      if (fj[r] > 0.0) {
        pi.push_back(r);
        ps.push_back(std::sqrt(fj[r]));
      } else if (fj[r] < 0.0) {
        ni.push_back(r);
        ns.push_back(std::sqrt(-fj[r]));
      }
    }
    dyn_pos_idx[j] = arma::uvec(pi);
    dyn_neg_idx[j] = arma::uvec(ni);
    dyn_pos_sqrt[j] = arma::vec(ps);
    dyn_neg_sqrt[j] = arma::vec(ns);
  }

  // Single reusable trial buffers across all m_t trials (zero per-trial heap allocations!)
  arma::mat U_ti(m, q_sC, arma::fill::zeros);
  arma::mat V_ti(m, q_sC, arma::fill::zeros);
  arma::mat W_sc(m, q_sC, arma::fill::zeros);
  arma::mat U_p0, U_p1, G_row(m, m), Q_u, R_u, Q_v, R_v, W_proj;
  arma::vec u0_buf(m);
  arma::mat Ci(q_m, q_m, arma::fill::zeros);
  arma::mat T_buf(q_sC, q_sC, arma::fill::zeros);

  // mode == 0: T_s is symmetric with valid UPPER triangle (from blas_syrk_upper)
  // mode == 1: desired symmetric term is T_s + T_s^T
  // mode == 2: T_s is full matrix
  auto add_tiled_term_upper = [&](const arma::mat& M_coeff, const arma::mat& T_s, int mode) {
    if (identity_map) {
      for (arma::uword lb = 0; lb < n_lags; ++lb) {
        for (arma::uword ib = 0; ib < nC; ++ib) {
          const arma::uword col_ci = lb * nC + ib;
          const double* mc_col = M_coeff.colptr(ib);
          // Strictly off-diagonal lag blocks (la < lb => row_ts < col_ts always!)
          for (arma::uword la = 0; la < lb; ++la) {
            double* ci_blk = Ci.colptr(col_ci) + la * nC;
            const double* ts_blk = T_s.colptr(col_ci) + la * nC;
            if (mode == 1) {
              for (arma::uword ia = 0; ia < nC; ++ia) {
                ci_blk[ia] += mc_col[ia] * (ts_blk[ia] + T_s(col_ci, la * nC + ia));
              }
            } else {
              for (arma::uword ia = 0; ia < nC; ++ia) {
                ci_blk[ia] += mc_col[ia] * ts_blk[ia];
              }
            }
          }
          // Diagonal lag block (la == lb, ia <= ib)
          {
            double* ci_blk = Ci.colptr(col_ci) + lb * nC;
            const double* ts_blk = T_s.colptr(col_ci) + lb * nC;
            if (mode == 1) {
              for (arma::uword ia = 0; ia <= ib; ++ia) {
                ci_blk[ia] += mc_col[ia] * (ts_blk[ia] + T_s(col_ci, lb * nC + ia));
              }
            } else {
              for (arma::uword ia = 0; ia <= ib; ++ia) {
                ci_blk[ia] += mc_col[ia] * ts_blk[ia];
              }
            }
          }
        }
      }
    } else {
      for (arma::uword lb = 0; lb < n_lags; ++lb) {
        for (arma::uword ib = 0; ib < nC; ++ib) {
          const arma::uword col_ci = lb * nC + ib;
          const arma::uword col_ts = lb * n_sC + map_s0(ib);
          const double* mc_col = M_coeff.colptr(ib);
          // Strictly off-diagonal lag blocks (la < lb => la * n_sC + map_s0(ia) < col_ts always!)
          for (arma::uword la = 0; la < lb; ++la) {
            double* ci_blk = Ci.colptr(col_ci) + la * nC;
            const double* ts_blk = T_s.colptr(col_ts) + la * n_sC;
            if (mode == 1) {
              for (arma::uword ia = 0; ia < nC; ++ia) {
                const arma::uword sa = map_s0(ia);
                ci_blk[ia] += mc_col[ia] * (ts_blk[sa] + T_s(col_ts, la * n_sC + sa));
              }
            } else {
              for (arma::uword ia = 0; ia < nC; ++ia) {
                ci_blk[ia] += mc_col[ia] * ts_blk[map_s0(ia)];
              }
            }
          }
          // Diagonal lag block (la == lb, ia <= ib; map_s0(ia) may be > map_s0(ib))
          {
            double* ci_blk = Ci.colptr(col_ci) + lb * nC;
            const arma::uword sb = map_s0(ib);
            const arma::uword base_ts = lb * n_sC;
            if (mode == 0) {
              for (arma::uword ia = 0; ia <= ib; ++ia) {
                const arma::uword sa = map_s0(ia);
                const double t_val = (sa <= sb) ? T_s(base_ts + sa, base_ts + sb)
                                                : T_s(base_ts + sb, base_ts + sa);
                ci_blk[ia] += mc_col[ia] * t_val;
              }
            } else if (mode == 1) {
              for (arma::uword ia = 0; ia <= ib; ++ia) {
                const arma::uword sa = map_s0(ia);
                ci_blk[ia] += mc_col[ia] * (T_s(base_ts + sa, base_ts + sb) + T_s(base_ts + sb, base_ts + sa));
              }
            } else {
              for (arma::uword ia = 0; ia <= ib; ++ia) {
                ci_blk[ia] += mc_col[ia] * T_s(base_ts + map_s0(ia), base_ts + sb);
              }
            }
          }
        }
      }
    }
  };

  // Accumulate wt * X_in^T diag(fj) X_in into UPPER triangle of T_buf via BLAS dsyrk on non-zero rows
  auto accum_weighted_syrk_upper = [&](const arma::mat& X_in, arma::uword j, double wt, double beta_in) -> double {
    double cur_beta = beta_in;
    if (wt == 0.0) return cur_beta;
    const arma::uvec& p_idx = dyn_pos_idx[j];
    const arma::vec& p_sq = dyn_pos_sqrt[j];
    if (p_idx.n_elem > 0) {
      const arma::uword kp = p_idx.n_elem;
      const arma::uword* pi = p_idx.memptr();
      const double* ps = p_sq.memptr();
      for (arma::uword c = 0; c < q_sC; ++c) {
        const double* xp = X_in.colptr(c);
        double* wp = W_sc.colptr(c);
        for (arma::uword r = 0; r < kp; ++r) wp[r] = xp[pi[r]] * ps[r];
      }
      blas_syrk_upper('T', q_sC, kp, wt, W_sc.memptr(), m, cur_beta, T_buf.memptr(), q_sC);
      cur_beta = 1.0;
    }
    const arma::uvec& n_idx = dyn_neg_idx[j];
    const arma::vec& n_sq = dyn_neg_sqrt[j];
    if (n_idx.n_elem > 0) {
      const arma::uword kn = n_idx.n_elem;
      const arma::uword* ni = n_idx.memptr();
      const double* ns = n_sq.memptr();
      for (arma::uword c = 0; c < q_sC; ++c) {
        const double* xp = X_in.colptr(c);
        double* wp = W_sc.colptr(c);
        for (arma::uword r = 0; r < kn; ++r) wp[r] = xp[ni[r]] * ns[r];
      }
      blas_syrk_upper('T', q_sC, kn, -wt, W_sc.memptr(), m, cur_beta, T_buf.memptr(), q_sC);
      cur_beta = 1.0;
    }
    return cur_beta;
  };

  auto compress_row_space = [&](const arma::mat& X_in, arma::mat& Q_out, arma::mat& R_out) -> bool {
    blas_syrk_upper('N', m, q_sC, 1.0, X_in.memptr(), m, 0.0, G_row.memptr(), m);
    mirror_upper_to_lower_inplace(G_row);
    double tr_g = 0.0;
    double max_diag = 0.0;
    for (arma::uword i = 0; i < m; ++i) {
      const double di = G_row(i, i);
      tr_g += di;
      if (di > max_diag) max_diag = di;
    }
    if (!(tr_g > 0.0) || !std::isfinite(tr_g)) {
      Q_out.zeros(m, 0);
      R_out.zeros(0, q_sC);
      return true;
    }
    arma::vec v_pw(m);
    for (arma::uword i = 0; i < m; ++i) {
      v_pw(i) = G_row(i, 0) + 1e-3 * std::sin(static_cast<double>(i + 1));
    }
    double ev_lb = max_diag;
    const double vn = arma::norm(v_pw, 2);
    if (vn > 0.0) {
      v_pw /= vn;
      for (int it = 0; it < 3; ++it) {
        const arma::vec w_pw = G_row * v_pw;
        const double rq = arma::dot(v_pw, w_pw);
        if (rq > ev_lb) ev_lb = rq;
        const double wn = arma::norm(w_pw, 2);
        if (!(wn > 0.0)) break;
        v_pw = w_pw / wn;
      }
    }
    const double vl_pos = 0.5e-14 * ev_lb;
    const double vu_pos = 2.0 * tr_g + 1.0;
    arma::vec ev;
    arma::mat evec;
    if (!lapack_syevr_impl(ev, evec, G_row, vl_pos > 0.0, vl_pos, vu_pos)) return false;
    if (ev.n_elem == 0) {
      Q_out.zeros(m, 0);
      R_out.zeros(0, q_sC);
      return true;
    }
    const double ev_max = ev(ev.n_elem - 1);
    if (ev_max <= 0.0) {
      Q_out.zeros(m, 0);
      R_out.zeros(0, q_sC);
      return true;
    }
    const double cutoff = 1e-14 * ev_max;
    arma::uword r_keep = 0;
    while (r_keep < ev.n_elem && ev(ev.n_elem - 1 - r_keep) > cutoff) ++r_keep;
    if (r_keep == 0) {
      Q_out.zeros(m, 0);
      R_out.zeros(0, q_sC);
      return true;
    }
    if (r_keep > (m * 3) / 5) return false;
    Q_out = evec.cols(ev.n_elem - r_keep, ev.n_elem - 1);
    R_out = Q_out.t() * X_in;
    return true;
  };

  auto accum_projected_sym_upper = [&](const arma::mat& R_x, const arma::mat& K_core, double beta_in) -> double {
    double cur_beta = beta_in;
    if (R_x.n_rows == 0 || K_core.n_rows == 0) return cur_beta;
    arma::mat Ks = K_core;
    symmetrize_inplace(Ks);
    arma::vec kv;
    arma::mat kvec;
    if (!poet_safe_eig_sym(kv, kvec, Ks) || kv.n_elem == 0) return cur_beta;
    const double tol = 1e-15 * arma::max(arma::abs(kv));
    std::vector<arma::uword> p_cols, n_cols;
    for (arma::uword i = 0; i < kv.n_elem; ++i) {
      if (kv(i) > tol) p_cols.push_back(i);
      else if (kv(i) < -tol) n_cols.push_back(i);
    }
    if (!p_cols.empty()) {
      arma::mat Lp = kvec.cols(arma::uvec(p_cols));
      for (std::size_t c = 0; c < p_cols.size(); ++c) Lp.col(c) *= std::sqrt(kv(p_cols[c]));
      W_proj = Lp.t() * R_x;
      blas_syrk_upper('T', q_sC, W_proj.n_rows, 1.0, W_proj.memptr(), W_proj.n_rows, cur_beta, T_buf.memptr(), q_sC);
      cur_beta = 1.0;
    }
    if (!n_cols.empty()) {
      arma::mat Ln = kvec.cols(arma::uvec(n_cols));
      for (std::size_t c = 0; c < n_cols.size(); ++c) Ln.col(c) *= std::sqrt(-kv(n_cols[c]));
      W_proj = Ln.t() * R_x;
      blas_syrk_upper('T', q_sC, W_proj.n_rows, -1.0, W_proj.memptr(), W_proj.n_rows, cur_beta, T_buf.memptr(), q_sC);
      cur_beta = 1.0;
    }
    return cur_beta;
  };

  const arma::uword n_u_ops = ((n_gstat >= 1 && G_active[0]) ? 1 : 0) + n_active_lags + n_active_u_dyn;
  bool try_u_compress = (q_sC >= 512 && m >= 96 && n_u_ops >= 3);
  bool try_v_compress = (q_sC >= 512 && m >= 96 && n_active_v_dyn >= 3);

  const SEXP repair_option = Rf_GetOption1(Rf_install("medusa.poet_mrrr_first"));
  const bool mrrr_first = Rf_isLogical(repair_option) &&
    XLENGTH(repair_option) == 1 && LOGICAL(repair_option)[0] == TRUE;

  for (arma::uword ti = 0; ti < m_t; ++ti) {
    bool any_col_ok = false;
    for (arma::uword la = 0; la < n_lags; ++la) {
      for (arma::uword isi = 0; isi < n_sC; ++isi) {
        const arma::uword col_k = la * n_sC + isi;
        double* u_dst = U_ti.colptr(col_k);
        double* v_dst = V_ti.colptr(col_k);
        if (!ok_masks[col_k][ti] || m_ok_vec(col_k) == 0) {
          std::memset(u_dst, 0, static_cast<std::size_t>(m) * sizeof(double));
          std::memset(v_dst, 0, static_cast<std::size_t>(m) * sizeof(double));
          continue;
        }
        any_col_ok = true;
        const double* u_src = U_views[col_k].colptr(ti);
        if (m_ok_vec(col_k) == 1) {
          std::memcpy(u_dst, u_src, static_cast<std::size_t>(m) * sizeof(double));
        } else {
          const double* mu_p = mu_U.colptr(col_k);
          const double sc = inv_sc_vec(col_k);
          for (arma::uword r = 0; r < m; ++r) u_dst[r] = (u_src[r] - mu_p[r]) * sc;
        }

        const VspInfo& info = vsp[isi];
        if (!info.has_rwls) {
          csr_trans_mult_vec(info.W_obs, u_dst, v_dst);
        } else {
          double* u0p = u0_buf.memptr();
          if (info.mode == 1) {
            const double* sw = info.sqrt_w.memptr();
            for (arma::uword r = 0; r < m; ++r) u0p[r] = u_dst[r] * sw[r];
          } else if (info.mode == 2 && info.ua.n_cols > 0) {
            std::memcpy(u0p, u_dst, static_cast<std::size_t>(m) * sizeof(double));
            for (arma::uword k = 0; k < info.ua.n_cols; ++k) {
              const double* uak = info.ua.colptr(k);
              double dot_v = 0.0;
              for (arma::uword r = 0; r < m; ++r) dot_v += uak[r] * u_dst[r];
              const double mult = dot_v * info.inv_fac(k);
              for (arma::uword r = 0; r < m; ++r) u0p[r] += mult * uak[r];
            }
          } else {
            std::memcpy(u0p, u_dst, static_cast<std::size_t>(m) * sizeof(double));
          }
          if (info.has_udiff && info.b_row_sums[la].n_elem > ti) {
            const double s_raw = info.b_row_sums[la](ti);
            const double s_c = (m_ok_vec(col_k) > 1) ? ((s_raw - mu_s(col_k)) * inv_sc_vec(col_k)) : s_raw;
            const double* udp = info.u_diff.memptr();
            for (arma::uword r = 0; r < m; ++r) u0p[r] -= s_c * udp[r];
          }
          csr_trans_mult_vec(info.W_obs, u0p, v_dst);
        }
      }
    }

    Ci.zeros();
    if (any_col_ok) {
      bool u_comp_ok = false;
      if (try_u_compress) {
        u_comp_ok = compress_row_space(U_ti, Q_u, R_u);
        if (!u_comp_ok) try_u_compress = false;
      }
      bool v_comp_ok = false;
      if (try_v_compress) {
        v_comp_ok = compress_row_space(V_ti, Q_v, R_v);
        if (!v_comp_ok) try_v_compress = false;
      }

      if (n_gstat >= 1 && G_active[0]) {
        if (u_comp_ok) {
          if (R_u.n_rows > 0) {
            blas_syrk_upper('T', q_sC, R_u.n_rows, 1.0, R_u.memptr(), R_u.n_rows, 0.0, T_buf.memptr(), q_sC);
            add_tiled_term_upper(G_mats[0], T_buf, 0);
          }
        } else {
          blas_syrk_upper('T', q_sC, m, 1.0, U_ti.memptr(), m, 0.0, T_buf.memptr(), q_sC);
          add_tiled_term_upper(G_mats[0], T_buf, 0);
        }
      }

      for (arma::uword d = 1; d <= L_max && d < n_gstat; ++d) {
        if (!G_active[d] || (d - 1) >= lag_spans.size()) continue;
        const std::vector<LagSpan>& spans_d = lag_spans[d - 1];
        if (spans_d.empty()) continue;

        if (u_comp_ok) {
          if (R_u.n_rows == 0) continue;
          arma::mat K_d(Q_u.n_cols, Q_u.n_cols, arma::fill::zeros);
          if (lag_is_sym_half[d - 1]) {
            const std::vector<LagSpan>& h_sp = half_spans[d - 1];
            for (std::size_t s = 0; s < h_sp.size(); ++s) {
              const LagSpan& sp = h_sp[s];
              K_d += Q_u.rows(sp.s0, sp.s0 + sp.len - 1).t() * Q_u.rows(sp.s1, sp.s1 + sp.len - 1);
            }
            K_d += K_d.t();
          } else if (spans_d.size() <= 16) {
            for (std::size_t s = 0; s < spans_d.size(); ++s) {
              const LagSpan& sp = spans_d[s];
              K_d += Q_u.rows(sp.s0, sp.s0 + sp.len - 1).t() * Q_u.rows(sp.s1, sp.s1 + sp.len - 1);
            }
          } else {
            const arma::umat& pd = lag_pairs0[d - 1];
            const arma::uword n_p = pd.n_rows;
            arma::mat Q_p0(n_p, Q_u.n_cols), Q_p1(n_p, Q_u.n_cols);
            const arma::uword* p0 = pd.colptr(0);
            const arma::uword* p1 = pd.colptr(1);
            for (arma::uword c = 0; c < Q_u.n_cols; ++c) {
              const double* qc = Q_u.colptr(c);
              double* d0 = Q_p0.colptr(c);
              double* d1 = Q_p1.colptr(c);
              for (arma::uword r = 0; r < n_p; ++r) {
                d0[r] = (p0[r] < m) ? qc[p0[r]] : 0.0;
                d1[r] = (p1[r] < m) ? qc[p1[r]] : 0.0;
              }
            }
            K_d = Q_p0.t() * Q_p1;
          }
          if (accum_projected_sym_upper(R_u, K_d, 0.0) > 0.0) {
            add_tiled_term_upper(G_mats[d], T_buf, 0);
          }
        } else if (lag_is_sym_half[d - 1]) {
          const std::vector<LagSpan>& h_sp = half_spans[d - 1];
          for (std::size_t s = 0; s < h_sp.size(); ++s) {
            const LagSpan& sp = h_sp[s];
            if (s == 0) {
              T_buf = U_ti.rows(sp.s0, sp.s0 + sp.len - 1).t() * U_ti.rows(sp.s1, sp.s1 + sp.len - 1);
            } else {
              T_buf += U_ti.rows(sp.s0, sp.s0 + sp.len - 1).t() * U_ti.rows(sp.s1, sp.s1 + sp.len - 1);
            }
          }
          add_tiled_term_upper(G_mats[d], T_buf, 1);
        } else if (spans_d.size() <= 16) {
          T_buf.zeros(q_sC, q_sC);
          for (std::size_t s = 0; s < spans_d.size(); ++s) {
            const LagSpan& sp = spans_d[s];
            T_buf += U_ti.rows(sp.s0, sp.s0 + sp.len - 1).t() * U_ti.rows(sp.s1, sp.s1 + sp.len - 1);
          }
          add_tiled_term_upper(G_mats[d], T_buf, 2);
        } else {
          const arma::umat& pd = lag_pairs0[d - 1];
          const arma::uword n_p = pd.n_rows;
          U_p0.set_size(n_p, q_sC);
          U_p1.set_size(n_p, q_sC);
          const arma::uword* p0 = pd.colptr(0);
          const arma::uword* p1 = pd.colptr(1);
          for (arma::uword c = 0; c < q_sC; ++c) {
            const double* uc = U_ti.colptr(c);
            double* d0 = U_p0.colptr(c);
            double* d1 = U_p1.colptr(c);
            for (arma::uword r = 0; r < n_p; ++r) {
              d0[r] = (p0[r] < m) ? uc[p0[r]] : 0.0;
              d1[r] = (p1[r] < m) ? uc[p1[r]] : 0.0;
            }
          }
          T_buf = U_p0.t() * U_p1;
          add_tiled_term_upper(G_mats[d], T_buf, 2);
        }
      }

      arma::mat Q_sc_tmp;
      for (arma::uword j = 0; j < M_dyn; ++j) {
        if (!B_active[j]) continue;
        const double* fj = f_dyn_r.colptr(j);
        const double gm_j = gm_vec(j);
        double beta_t = 0.0;
        if (gm_j < 1.0) {
          const double wu = 1.0 - gm_j;
          if (u_comp_ok) {
            if (Q_u.n_cols > 0) {
              Q_sc_tmp.set_size(m, Q_u.n_cols);
              for (arma::uword c = 0; c < Q_u.n_cols; ++c) {
                const double* qp = Q_u.colptr(c);
                double* sp = Q_sc_tmp.colptr(c);
                for (arma::uword r = 0; r < m; ++r) sp[r] = qp[r] * (wu * fj[r]);
              }
              const arma::mat K_u = Q_u.t() * Q_sc_tmp;
              beta_t = accum_projected_sym_upper(R_u, K_u, beta_t);
            }
          } else {
            beta_t = accum_weighted_syrk_upper(U_ti, j, wu, beta_t);
          }
        }
        if (gm_j > 0.0) {
          if (v_comp_ok) {
            if (Q_v.n_cols > 0) {
              Q_sc_tmp.set_size(m, Q_v.n_cols);
              for (arma::uword c = 0; c < Q_v.n_cols; ++c) {
                const double* qp = Q_v.colptr(c);
                double* sp = Q_sc_tmp.colptr(c);
                for (arma::uword r = 0; r < m; ++r) sp[r] = qp[r] * (gm_j * fj[r]);
              }
              const arma::mat K_v = Q_v.t() * Q_sc_tmp;
              beta_t = accum_projected_sym_upper(R_v, K_v, beta_t);
            }
          } else {
            beta_t = accum_weighted_syrk_upper(V_ti, j, gm_j, beta_t);
          }
        }
        if (beta_t > 0.0) {
          add_tiled_term_upper(B_mats[j], T_buf, 0);
        }
      }
    }

    for (arma::uword la = 0; la < n_lags; ++la) {
      for (arma::uword ia = 0; ia < nC; ++ia) {
        const double v = s2_in_ptr[ti + m_t * (ia + nC * la)];
        Ci(la * nC + ia, la * nC + ia) = std::isfinite(v) ? v : 0.0;
      }
    }
    mirror_upper_to_lower_inplace(Ci);

    const arma::mat F_ti = extract_psd_factors_inplace(
        Ci, d_m, nC, n_lags, probe_ptr, &counts, mrrr_first
    );
    for (arma::uword la = 0; la < n_lags; ++la) {
      for (arma::uword ia = 0; ia < nC; ++ia) {
        const double* src_f = F_ti.colptr(la * nC + ia);
        double* dst_f = svec_ptr + static_cast<R_xlen_t>(d_m) * (ti + m_t * (ia + nC * la));
        std::memcpy(dst_f, src_f, static_cast<std::size_t>(d_m) * sizeof(double));
      }
    }
  }

  return svec_out;
}

// [[Rcpp::export]]
Rcpp::List poet_cols_to_list_cpp(const Rcpp::NumericMatrix& M) {
  const R_xlen_t nr = M.nrow();
  const R_xlen_t nc = M.ncol();
  Rcpp::List out(nc);
  const double* src = M.begin();
  const std::size_t nbytes = static_cast<std::size_t>(nr) * sizeof(double);
  for (R_xlen_t j = 0; j < nc; ++j) {
    Rcpp::NumericVector v = Rcpp::no_init(nr);
    if (nr > 0) std::memcpy(REAL(v), src + j * nr, nbytes);
    out[j] = v;
  }
  return out;
}
