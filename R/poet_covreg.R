# Subspace-Debiased Adaptive-POET + Multi-Lag Toeplitz & General-W_s
# LTZ-Gated Continuous Covariance Regression (v3 Architecture)
# and Post-Hoc Voxel-to-Parcel Panel Aggregation
#
# Computational architecture (Stages A-E):
#   Stage A (`medusa_fit_shared_error_covreg()`, `R/poet_covreg.R`):
#     Prewhitens per-run series under stratum AR(p) + Woodbury rWLS observation
#     weights (reusing Woodbury SVDs by unique AR vector), projects out convolved
#     condition/HRF-derivative/drift and top trial-design subspaces M_s = I - Q_s Q_s^T
#     via Gram eigendecomposition with SVD boundary fallback (`.hrf_design_space()`,
#     `.poet_top_left_basis()`), harmonizes cross-run noise scales via Empirical
#     Bayes (`run_scale`), immediately evaluates exact factored degrees-of-freedom
#     overlaps tr(M_a M_b) (`poet_tr_MM_factored_cpp()`), and frees Q_s lists.
#   Stage B (`poet_shrink_spikes()`, `poet_regularize_cor()`):
#     Forms df-debiased correlation `R0_debiased`, shrinks delocalized spikes above
#     the Marchenko-Pastur + Tracy-Widom bulk edge (Fan, Liao & Mincheva, 2013),
#     applies Fisher-z firm thresholding (`S_local`) with PSD correlation projection,
#     and partitions active support (`|R_poet| > 1e-3`) into connected components.
#   Stage C (`src/poet_covreg.cpp`, `.poet_rep_savings_seconds()`, `.poet_cluster_design_space()`):
#     Evaluates exact diagonal signature designs (`X_diag_cache`), selects `gamma_obs`
#     and the multi-lag portmanteau gate `w_res_global` strictly from exact diagonals,
#     and dispatches off-diagonal C++ pair batches dynamically between a hoisted
#     factored engine (`LeftStratumCache` + 192 MiB `RightStratumCache`) and a
#     2D-tiled dense BLAS engine (`run_dense_pair_tiles()`, boustrophedon tile order,
#     384 MiB cross-band LRU `DenseStratumOps` cache, L2-bounded high-lag strip
#     buffers, canonical `(min, max)` symmetry). Off-diagonal pairs are fit 100%
#     exactly unless hybrid representative screening plus selective exact refitting
#     is estimated to save > 30 s on the single-core reference calibration
#     (`medusa.poet_rep_min_savings_seconds`, overridable via `medusa.poet_rep_trigger_pairs`,
#     recorded in `rep_diagnostics`; calibrated using within-run canonical `(min, max)`
#     deduplication, excluding common <= 120 HAC pairs, and overlap-adjusted
#     multi-envelope promotion `1 + 0.45 * (M_dyn - 1)`). When hybrid mode triggers,
#     Ward + weighted-PAM medoids in tied `X_diag` Gram space upper-bound cross-pair
#     relative design error (`<= 0.025` target) and `poet_build_Xty_bulk_cpp()`
#     contracts all P x P right-hand sides via blocked BLAS.
#   Stage D (`poet_fit_pair_batch_cpp()`, `poet_fit_exact_nonhac_cpp()`):
#     Screens non-HAC pairs in Pass 1 and promotes to 100% exact streaming C++ refits
#     in Pass 2: all <= 120 strongest-|R| Bartlett-HAC pairs, top `|S_local|` pairs,
#     top unsigned/signed |Z| LTZ gate-driving pairs per dynamic envelope, and outlier
#     parcels. Applies LTZ spatial-chi-square firm gating across task, covariate,
#     rWLS, and `variance_confounds` envelopes with exact Schur-complement baseline
#     restoration, dynamic PSD cone headrooms, and 256-point Tukey-Hanning FFT tapering.
#   Stage E (`poet_stage_e_stratum_moments_cpp()`, `poet_stage_e_component_svec_cpp()`,
#            `poet_extract_psd_factors_cpp()`, `aggregate_decon_panel()`):
#     Streams exact per-trial SEs, `trial_cor_vec`, and `lag_noise_vec`, builds per-trial
#     q_m x q_m (`q_m = n_C * n_lags`) covariance blocks via 1e-14 row-space compression
#     (`dsyrk` + Rayleigh-bounded positive-range MRRR `dsyevr` skipping exact zeros),
#     symmetric half-lag spans, and split non-zero upper-triangular `dsyrk` updates,
#     and extracts `shared_noise_vec` via 3-iteration Block-PAF. On multi-lag blocks
#     (`q_m > 512`), preserves Kronecker PSD structure (`0.9998` within-parcel lag cap
#     vs. `0.98` cross-parcel cap with `n_lags x n_lags` Cholesky/PSD block guards) and
#     repairs cross-parcel indefiniteness via a certified 3-tier solver: Tier 1
#     spike-deflated Block-Krylov negative-tail deflation certified by `arma::chol`,
#     Tier 2 strictly-negative `(vl, -2e-5]` MRRR `dsyevr` skipping zero-bulk modes,
#     and Tier 3 `poet_safe_eig_sym()` `dsyev` fallback (never invoking LAPACK
#     divide-and-conquer `dgesdd`/`dsyevd`). Above `max_exact_units = 512L`,
#     automatically switches to `mode = "lowrank_voxel"` (`bold_obs` <= 16,384 voxels;
#     `whitened_sketch` > 16,384 voxels) without allocating V x V matrices.

.poet_top_left_basis <- function(X, sv_tol, rk_max) {
  m <- nrow(X)
  p <- ncol(X)
  if (!m || !p) return(list(U = matrix(0, m, 0L), n_want = 0L, rk = 0L))
  if (all(is.finite(X)) && sv_tol >= 1e-2) {
    G <- if (p <= m) crossprod(X) else tcrossprod(X)
    eg <- tryCatch(eigen(G, symmetric = TRUE), error = function(e) NULL)
    if (!is.null(eg) && all(is.finite(eg$values))) {
      lambda <- pmax(eg$values, 0)
      cutoff <- sv_tol^2 * lambda[1L]
      n_want <- sum(lambda > cutoff)
      rk <- min(rk_max, n_want)
      # A Gram matrix squares the condition number. Resolve ambiguous rank
      # decisions and ties across a truncation boundary on X itself.
      margin <- 16 * .Machine$double.eps * max(m, p) * lambda[1L]
      separated <- rk == 0L || rk == length(lambda) || lambda[rk] - lambda[rk + 1L] > margin
      if (separated && all(abs(lambda - cutoff) > margin)) {
        U <- eg$vectors[, seq_len(rk), drop = FALSE]
        if (p <= m && rk > 0L) U <- X %*% sweep(U, 2L, sqrt(lambda[seq_len(rk)]), "/")
        if (!rk) U <- matrix(0, m, 0L)
        return(list(U = U, n_want = n_want, rk = rk))
      }
    }
  }
  sv <- hrf_safe_svd(X, nv = 0L)
  n_want <- sum(sv$d > sv_tol * sv$d[1L])
  rk <- min(rk_max, n_want)
  list(U = sv$u[, seq_len(rk), drop = FALSE], n_want = n_want, rk = rk)
}

.poet_firm_threshold <- function(x, t1, t2) {
  ax <- abs(x)
  out <- numeric(length(x))
  if (t2 <= t1) {
    keep <- is.finite(ax) & (ax > t1)
    out[keep] <- x[keep]
    return(out)
  }
  mid <- is.finite(ax) & (ax > t1) & (ax < t2)
  hi <- is.finite(ax) & (ax >= t2)
  if (any(mid)) {
    out[mid] <- sign(x[mid]) * t2 * ((ax[mid] - t1) / (t2 - t1))
  }
  if (any(hi)) {
    out[hi] <- x[hi]
  }
  out
}

.poet_firm_gate <- function(w_stat, lo = 2.2, hi = 6.5) {
  if (!is.finite(w_stat) || w_stat <= lo) return(0.0)
  if (w_stat >= hi) return(1.0)
  (w_stat - lo) / max(hi - lo, 1e-8)
}

.poet_project_cor_psd <- function(R_in, eig_floor = 1e-3, max_off = 0.985) {
  P <- nrow(R_in)
  R_sym <- 0.5 * (R_in + t(R_in))
  R_sym[!is.finite(R_sym)] <- 0.0
  off <- row(R_sym) != col(R_sym)
  R_sym[off] <- pmin(max_off, pmax(-max_off, R_sym[off]))
  diag(R_sym) <- 1.0
  dimnames(R_sym) <- dimnames(R_in)
  if (P <= 1L) return(R_sym)
  eg <- eigen(R_sym, symmetric = TRUE)
  if (min(eg$values) >= eig_floor) {
    return(R_sym)
  }
  R_psd <- eg$vectors %*% (pmax(eg$values, eig_floor) * t(eg$vectors))
  d <- sqrt(pmax(diag(R_psd), .Machine$double.eps))
  R_out <- R_psd / outer(d, d)
  R_out <- 0.5 * (R_out + t(R_out))
  R_out[off] <- pmin(max_off, pmax(-max_off, R_out[off]))
  diag(R_out) <- 1.0
  dimnames(R_out) <- dimnames(R_in)
  R_out
}

poet_shrink_spikes <- function(vals, vecs, P, df_eff, k_max = 12L, poet_mode = "adaptive_logp") {
  gamma_aspect <- P / df_eff
  tw_margin <- if (identical(poet_mode, "adaptive_logp")) {
    max(0.12, 2.2 * ((1.0 + sqrt(gamma_aspect))^(4.0 / 3.0)) * (max(gamma_aspect, 1e-4)^(1.0 / 6.0)) / (df_eff^(2.0 / 3.0)))
  } else {
    0.12
  }
  mp_edge <- (1.0 + sqrt(gamma_aspect))^2 + tw_margin
  k_cap <- min(as.integer(k_max), length(vals), as.integer(floor(P / 3L)))
  min_ipr <- if (identical(poet_mode, "adaptive_logp")) max(2.8, min(6.0, 0.12 * P)) else 2.25

  keep_f <- integer(0L)
  if (k_cap >= 1L) {
    for (k in seq_len(k_cap)) {
      if (vals[k] <= max(1.55, mp_edge)) break
      vk2 <- vecs[, k]^2
      ipr_n <- 1.0 / max(sum(vk2^2), 1e-12)
      top2_share <- if (P >= 6L) sum(utils::head(sort(vk2, decreasing = TRUE), 2L)) else 0.0
      top2_cap <- min(0.48, max(0.20, 3.5 / sqrt(P)))
      is_pervasive <- if (identical(poet_mode, "adaptive_logp") && P >= 8L) {
        (ipr_n > min_ipr) && (top2_share < top2_cap)
      } else {
        (ipr_n > 2.25)
      }
      if (is_pervasive) {
        keep_f <- c(keep_f, k)
      }
    }
  }

  K_sel <- length(keep_f)
  if (K_sel > 0L) {
    sum_kept <- sum(vals[keep_f])
    rem_cnt <- max(1L, P - K_sel)
    bulk_mean <- min(1.0, max(0.05, (P - sum_kept) / rem_cnt))
    if (length(vals) == P) {
      rem_idx <- setdiff(seq_len(P), keep_f)
      if (length(rem_idx)) bulk_mean <- min(1.0, max(0.05, mean(vals[rem_idx])))
    }
    if (identical(poet_mode, "adaptive_logp") && gamma_aspect > 0.02) {
      shrunk_vals <- numeric(K_sel)
      sp_edge <- 1.0 + sqrt(gamma_aspect)
      for (ki in seq_len(K_sel)) {
        ell_k <- vals[keep_f[ki]] / bulk_mean
        if (ell_k > sp_edge + 1e-6) {
          b_term <- ell_k + 1.0 - gamma_aspect
          disc <- max(0.0, b_term^2 - 4.0 * ell_k)
          tau_k <- 0.5 * (b_term + sqrt(disc)) - 1.0
          cos2_k <- if (tau_k > sqrt(gamma_aspect)) {
            (1.0 - gamma_aspect / (tau_k^2)) / (1.0 + gamma_aspect / tau_k)
          } else 0.0
          shrunk_vals[ki] <- max(0.0, bulk_mean * tau_k * cos2_k)
        } else {
          shrunk_vals[ki] <- max(0.0, vals[keep_f[ki]] - bulk_mean)
        }
      }
    } else {
      shrunk_vals <- pmax(0.0, vals[keep_f] - bulk_mean)
    }
    L_mat <- sweep(vecs[, keep_f, drop = FALSE], 2L, sqrt(shrunk_vals), "*")
    comm <- rowSums(L_mat^2)
    over <- comm > 0.96
    if (any(over)) {
      L_mat[over, ] <- sweep(L_mat[over, , drop = FALSE], 1L, sqrt(0.96 / comm[over]), "*")
    }
  } else {
    L_mat <- matrix(0.0, P, 0L)
  }
  list(K = K_sel, L = L_mat, keep_f = keep_f)
}

poet_regularize_cor <- function(
  R_raw,
  df_u,
  k_max = 12L,
  poet_mode = c("adaptive_logp", "fixed_v1")
) {
  poet_mode <- match.arg(poet_mode)
  P <- nrow(R_raw)
  dn <- dimnames(R_raw)
  R_sym <- 0.5 * (R_raw + t(R_raw))
  R_sym[!is.finite(R_sym)] <- 0.0
  off <- row(R_sym) != col(R_sym)
  R_sym[off] <- pmin(0.985, pmax(-0.985, R_sym[off]))
  diag(R_sym) <- 1.0
  df_eff <- max(20.0, as.numeric(df_u)[1L])
  df_z <- max(10.0, df_eff - 3.0)

  if (P <= 3L) {
    R_reg <- R_sym
    if (identical(poet_mode, "fixed_v1")) {
      R_reg[off] <- .poet_firm_threshold(R_sym[off], 1.65 / sqrt(df_eff), 3.00 / sqrt(df_eff))
    } else {
      z_off <- sqrt(df_z) * atanh(pmin(0.999, pmax(-0.999, R_sym[off])))
      z_thr <- .poet_firm_threshold(z_off, 1.68, 3.00)
      R_reg[off] <- tanh(z_thr / sqrt(df_z))
    }
    R_psd <- .poet_project_cor_psd(R_reg)
    return(list(R = R_psd, K = 0L, L = matrix(0.0, P, 0L), S_local = R_psd - diag(P)))
  }

  eg <- eigen(R_sym, symmetric = TRUE)
  vals <- pmax(eg$values, 0.0)
  vecs <- eg$vectors
  sp_fit <- poet_shrink_spikes(vals, vecs, P = P, df_eff = df_eff, k_max = k_max, poet_mode = poet_mode)
  K_sel <- sp_fit$K
  L_mat <- sp_fit$L
  LLt <- if (K_sel > 0L) tcrossprod(L_mat) else matrix(0.0, P, P)

  E_res <- R_sym - LLt
  d_res <- sqrt(pmax(0.04, 1.0 - diag(LLt)))
  C_res <- E_res / outer(d_res, d_res)
  C_res[!is.finite(C_res)] <- 0.0
  C_res[off] <- pmin(0.999, pmax(-0.999, C_res[off]))

  C_thr <- matrix(0.0, P, P)
  if (identical(poet_mode, "fixed_v1")) {
    t1 <- 1.80 / sqrt(df_eff)
    t2 <- 3.20 / sqrt(df_eff)
    C_thr[off] <- .poet_firm_threshold(C_res[off], t1, t2)
  } else {
    z1 <- max(1.85, sqrt(max(0.0, 3.0 * log(P) - 0.80)))
    z2 <- z1 + 1.35
    z_off <- sqrt(df_z) * atanh(C_res[off])
    z_thr <- .poet_firm_threshold(z_off, z1, z2)
    C_thr[off] <- tanh(z_thr / sqrt(df_z))
  }

  S_loc <- C_thr * outer(d_res, d_res)
  S_loc <- 0.5 * (S_loc + t(S_loc))
  diag(S_loc) <- 0.0

  R_comb <- LLt + S_loc
  diag(R_comb) <- 1.0
  dimnames(R_comb) <- dn
  R_psd <- .poet_project_cor_psd(R_comb)
  list(R = R_psd, K = K_sel, L = L_mat, S_local = S_loc)
}

.ltz_from_cor_quad <- function(z_vec, R_spatial, p_lo = 0.25, p_hi = 0.01) {
  ok <- is.finite(z_vec)
  z <- z_vec[ok]
  m_p <- length(z)
  if (m_p == 0L) return(0.0)
  R_sub <- R_spatial[ok, ok, drop = FALSE]
  Sigma_z <- R_sub * R_sub
  diag(Sigma_z) <- 1.0
  ev <- eigen(0.5 * (Sigma_z + t(Sigma_z)), symmetric = TRUE, only.values = TRUE)$values
  ev <- ev[is.finite(ev) & ev > 1e-10]
  if (!length(ev)) return(0.0)
  s1 <- sum(ev); s2 <- sum(ev^2); s3 <- sum(ev^3)
  c1 <- s3 / max(s2, 1e-12)
  nu_s <- max(0.5, (s2^3) / max(s3^2, 1e-18))
  c0 <- s1 - c1 * nu_s
  q_lo <- c0 + c1 * stats::qchisq(1.0 - p_lo, df = nu_s)
  q_hi <- c0 + c1 * stats::qchisq(1.0 - p_hi, df = nu_s)
  Q_val <- sum(z^2)
  .poet_firm_gate(Q_val, lo = q_lo, hi = max(q_lo + 0.5, q_hi))
}

.ltz_from_factor_quad <- function(z_vec, L_poet, p_lo = 0.25, p_hi = 0.01) {
  ok <- is.finite(z_vec)
  z <- z_vec[ok]
  V <- length(z)
  if (V == 0L) return(0.0)
  L_sub <- if (!is.null(L_poet) && nrow(L_poet) == length(z_vec) && ncol(L_poet) > 0L) {
    L_poet[ok, , drop = FALSE]
  } else {
    matrix(0.0, V, 0L)
  }
  K <- ncol(L_sub)
  s1 <- as.numeric(V)
  if (K == 0L) {
    s2 <- as.numeric(V)
    s3 <- as.numeric(V)
  } else {
    comm <- rowSums(L_sub^2)
    d_diag <- 1.0 - comm^2
    # Exact trace(Sigma_z^2) and trace(Sigma_z^3) in O(V K^2) without forming V x V!
    # Sigma_z = (L L') o (L L') + diag(1 - comm^2), where A o A = B B' with B_{v, (a,b)} = L_{v,a} L_{v,b}.
    B_kr <- matrix(0.0, V, K * K)
    col_i <- 0L
    for (a in seq_len(K)) {
      for (b in seq_len(K)) {
        col_i <- col_i + 1L
        B_kr[, col_i] <- L_sub[, a] * L_sub[, b]
      }
    }
    G_b <- crossprod(B_kr)
    tr_A2 <- sum(G_b^2)
    s2 <- tr_A2 + 2.0 * sum(d_diag * (comm^2)) + sum(d_diag^2)
    G_b_d <- crossprod(B_kr, d_diag * B_kr)
    tr_A3 <- sum(G_b * (G_b %*% G_b))
    tr_A2_D <- sum(G_b * G_b_d)
    s3 <- tr_A3 + 3.0 * tr_A2_D + 3.0 * sum((d_diag^2) * (comm^2)) + sum(d_diag^3)
  }
  c1 <- s3 / max(s2, 1e-12)
  nu_s <- max(0.5, (s2^3) / max(s3^2, 1e-18))
  c0 <- s1 - c1 * nu_s
  q_lo <- c0 + c1 * stats::qchisq(1.0 - p_lo, df = nu_s)
  q_hi <- c0 + c1 * stats::qchisq(1.0 - p_hi, df = nu_s)
  .poet_firm_gate(sum(z^2), lo = q_lo, hi = max(q_lo + 0.5, q_hi))
}

.project_trial_err_psd <- function(C_mat, var_floors = NULL, max_cor = 0.98) {
  k <- nrow(C_mat)
  C_sym <- 0.5 * (C_mat + t(C_mat))
  C_sym[!is.finite(C_sym)] <- 0.0
  d_raw <- diag(C_sym)
  d_targ <- if (!is.null(var_floors)) pmax(var_floors, d_raw, 0.0) else pmax(d_raw, 0.0)
  pos <- d_targ > 1e-16
  if (!any(pos)) return(matrix(0.0, k, k))
  C_out <- matrix(0.0, k, k)
  if (sum(pos) == 1L) {
    C_out[pos, pos] <- d_targ[pos]
    return(C_out)
  }
  idx <- which(pos)
  sd_v <- sqrt(d_targ[idx])
  R_sub <- C_sym[idx, idx, drop = FALSE] / outer(sd_v, sd_v)
  off <- row(R_sub) != col(R_sub)
  R_sub[off] <- pmin(max_cor, pmax(-max_cor, R_sub[off]))
  diag(R_sub) <- 1.0
  eg <- eigen(0.5 * (R_sub + t(R_sub)), symmetric = TRUE)
  R_psd <- eg$vectors %*% (pmax(eg$values, 1e-4) * t(eg$vectors))
  d_r <- sqrt(pmax(diag(R_psd), .Machine$double.eps))
  R_psd <- R_psd / outer(d_r, d_r)
  R_psd[off] <- pmin(max_cor, pmax(-max_cor, R_psd[off]))
  diag(R_psd) <- 1.0
  C_out[idx, idx] <- R_psd * outer(sd_v, sd_v)
  0.5 * (C_out + t(C_out))
}

.proj_cross_diag <- function(c_vec, M_L, M_R = M_L) {
  c_use <- ifelse(is.finite(c_vec), c_vec, 0.0)
  if (is.null(M_L) || ncol(M_L) == 0L || is.null(M_R) || ncol(M_R) == 0L) {
    return(c_use)
  }
  h_L <- rowSums(M_L^2)
  if (identical(M_L, M_R)) {
    cross_term <- rowSums((M_L %*% crossprod(M_L, c_use * M_L)) * M_L)
    return(c_use * (1.0 - 2.0 * h_L) + cross_term)
  }
  h_R <- rowSums(M_R^2)
  p_L <- ncol(M_L); p_R <- ncol(M_R)
  cross_term <- numeric(length(c_use))
  for (a in seq_len(p_L)) {
    la <- M_L[, a]
    for (b in seq_len(p_R)) {
      rb <- M_R[, b]
      cross_term <- cross_term + sum(la * rb * c_use) * (la * rb)
    }
  }
  c_use * (1.0 - h_L - h_R) + cross_term
}

.extract_psd_factors <- function(C_in, k_rank, nC = NULL, n_lags = 1L, probe_cache = NULL) {
  if (!is.null(probe_cache)) {
    probe_cache <- as.matrix(probe_cache)
    storage.mode(probe_cache) <- "double"
  }
  poet_extract_psd_factors_cpp(
    C_in = C_in,
    k_rank_in = as.integer(k_rank),
    nC_in = if (is.null(nC)) 0L else as.integer(nC),
    n_lags_in = as.integer(n_lags),
    probe_cache_r = probe_cache
  )
}

compute_shared_loading_from_cor <- function(R_cor, unit_ids) {
  P <- length(unit_ids)
  out <- stats::setNames(numeric(P), unit_ids)
  if (is.null(R_cor) || !is.matrix(R_cor) || nrow(R_cor) != P || P < 2L) return(out)
  off_mask <- row(R_cor) != col(R_cor)
  max_off <- max(abs(R_cor[off_mask]))
  if (!is.finite(max_off) || max_off <= 1e-6) return(out)
  if (P == 2L) {
    r12 <- R_cor[1L, 2L]
    out[] <- if (r12 >= 0) c(sqrt(r12), sqrt(r12)) else c(sqrt(-r12), -sqrt(-r12))
    return(out)
  }
  R_pa <- R_cor
  diag(R_pa) <- apply(abs(R_cor - diag(P)), 1L, max)
  for (it_pa in seq_len(4L)) {
    eg_pa <- eigen(0.5 * (R_pa + t(R_pa)), symmetric = TRUE)
    lv_pa <- eg_pa$vectors[, 1L] * sqrt(max(0.0, eg_pa$values[1L]))
    if (sum(lv_pa) < 0) lv_pa <- -lv_pa
    lv_pa <- pmin(0.995, pmax(-0.995, lv_pa))
    diag(R_pa) <- lv_pa^2
  }
  out[] <- lv_pa
  out
}

# Resolve (stat_vec, dyn_vec, rob_pair) for pair (g, h) from exact or lowrank_voxel shared_error_model
.sem_pair_params <- function(sem, g, h) {
  if (identical(sem$mode, "lowrank_voxel")) {
    if (g == h) {
      return(list(
        gam_s = as.numeric(sem$Gamma_stat_diag[, g]),
        b_d = as.numeric(sem$B_dyn_diag[, g])
      ))
    }
    L_p <- sem$L_poet
    if (is.null(L_p) || ncol(L_p) == 0L) {
      return(list(
        gam_s = numeric(sem$L_max + 1L),
        b_d = numeric(sem$M_dyn)
      ))
    }
    sd_g <- sqrt(max(sem$Gamma_stat_diag[1L, g], 1e-10))
    sd_h <- sqrt(max(sem$Gamma_stat_diag[1L, h], 1e-10))
    lg <- L_p[g, ] * sd_g
    lh <- L_p[h, ] * sd_h
    L1 <- sem$L_max + 1L
    gam_s <- numeric(L1)
    for (idx_l in seq_len(L1)) {
      gam_s[idx_l] <- as.numeric(crossprod(lg, matrix(sem$Gamma_stat_fac[idx_l, , ], ncol(L_p), ncol(L_p)) %*% lh))
    }
    b_d <- numeric(sem$M_dyn)
    for (j in seq_len(sem$M_dyn)) {
      b_d[j] <- as.numeric(crossprod(lg, matrix(sem$B_dyn_fac[j, , ], ncol(L_p), ncol(L_p)) %*% lh))
    }
    return(list(gam_s = gam_s, b_d = b_d))
  }
  list(
    gam_s = as.numeric(sem$Gamma_stat_gated[, g, h]),
    b_d = as.numeric(sem$B_dyn_gated[, g, h])
  )
}

.eye_csr <- function(m, diag_val = 1.0) {
  m <- as.integer(m)
  if (m <= 0L) {
    return(list(
      n_rows = 0L, n_cols = 0L,
      row_ptr = 0L, col_idx = integer(0L), val = numeric(0L),
      row_norm2 = numeric(0L), max_bw = 0L
    ))
  }
  dv <- if (length(diag_val) == 1L) rep(as.numeric(diag_val), m) else as.numeric(diag_val)
  list(
    n_rows = m, n_cols = m,
    row_ptr = seq.int(0L, m),
    col_idx = seq.int(0L, m - 1L),
    val = dv,
    row_norm2 = dv * dv,
    max_bw = 0L
  )
}

.dense_to_csr <- function(W) {
  m <- nrow(W)
  n_c <- ncol(W)
  if (m == 0L || n_c == 0L) return(.eye_csr(0L))
  Wt <- t(W)
  keep <- Wt != 0.0
  col_mat <- matrix(seq.int(0L, n_c - 1L), nrow = n_c, ncol = m)
  row_mat <- matrix(rep(seq.int(0L, m - 1L), each = n_c), nrow = n_c, ncol = m)
  c_idx <- as.integer(col_mat[keep])
  r_idx <- as.integer(row_mat[keep])
  has_upper <- any(c_idx > r_idx)
  max_bw <- if (has_upper) m else if (length(c_idx)) max(r_idx - c_idx) else 0L
  list(
    n_rows = m, n_cols = n_c,
    row_ptr = as.integer(c(0L, cumsum(colSums(keep)))),
    col_idx = c_idx,
    val = as.numeric(Wt[keep]),
    row_norm2 = as.numeric(rowSums(W * W)),
    max_bw = as.integer(max_bw)
  )
}

.build_whitening_csr <- function(rows, rho, unit_marginal = FALSE) {
  m <- length(rows)
  if (!length(rho) || m <= 1L) return(.eye_csr(m, 1.0))
  has_psi <- length(rho) >= 2L && any(is.finite(rho[-1L]) & abs(rho[-1L]) > 1e-10)
  if (!has_psi) {
    rho1 <- rho[1L]
    if (!is.finite(rho1) || abs(rho1) <= 1e-12) return(.eye_csr(m, 1.0))
    rho1 <- min(max(rho1, -0.95), 0.95)
    s_u <- sqrt(max(1.0 - rho1 * rho1, 1e-8))
    inv_su <- if (isTRUE(unit_marginal)) (1.0 / s_u) else 1.0
    v1 <- s_u * inv_su
    a_vec <- rho1^diff(rows)
    mult_vec <- (s_u / sqrt(pmax(1.0 - a_vec * a_vec, 1e-12))) * inv_su
    sub_vec <- -a_vec * mult_vec
    return(list(
      n_rows = m, n_cols = m,
      row_ptr = as.integer(c(0L, 1L + 2L * seq.int(0L, m - 1L))),
      col_idx = as.integer(c(0L, rbind(seq.int(0L, m - 2L), seq.int(1L, m - 1L)))),
      val = c(v1, as.numeric(rbind(sub_vec, mult_vec))),
      row_norm2 = c(v1 * v1, sub_vec * sub_vec + mult_vec * mult_vec),
      max_bw = 1L
    ))
  }

  is_contig <- all(diff(rows) == 1L)
  lag_span <- if (is_contig) max(8L, length(rho) + 2L) else max(8L, max(rows) - min(rows))
  info <- hrf_ar_cascade_info(rho, max_lag = lag_span)
  phi <- info$phi
  p <- length(phi)
  if (p == 0L) return(.eye_csr(m, 1.0))
  sig_u <- sqrt(info$sig_u2)

  if (is_contig && m > p) {
    Gamma_p <- matrix(info$acf[abs(outer(seq_len(p), seq_len(p), "-")) + 1L], p, p)
    L_p <- tryCatch(t(chol(Gamma_p)), error = function(e) NULL)
    if (!is.null(L_p)) {
      B_p <- forwardsolve(L_p, diag(p))
      sc_p <- if (isTRUE(unit_marginal)) 1.0 else sig_u
      head_ci <- unlist(lapply(seq_len(p), function(i) seq.int(0L, i - 1L)), use.names = FALSE)
      tail_ci <- as.integer(outer(seq.int(0L, p), seq.int(0L, m - p - 1L), "+"))
      head_vl <- unlist(lapply(seq_len(p), function(i) as.numeric(B_p[i, seq_len(i)] * sc_p)), use.names = FALSE)
      band_tail <- c(-rev(phi) / sig_u, 1.0 / sig_u) * sc_p
      head_rn2 <- vapply(seq_len(p), function(i) sum((B_p[i, seq_len(i)] * sc_p)^2), numeric(1L))
      return(list(
        n_rows = m, n_cols = m,
        row_ptr = as.integer(c(0L, cumsum(c(seq_len(p), rep(p + 1L, m - p))))),
        col_idx = as.integer(c(head_ci, tail_ci)),
        val = c(head_vl, rep(band_tail, times = m - p)),
        row_norm2 = c(head_rn2, rep(sum(band_tail * band_tail), m - p)),
        max_bw = as.integer(p)
      ))
    }
  }

  .dense_to_csr(hrf_whitening_matrix(rows, rho, unit_marginal = unit_marginal))
}

.scale_csr_rows <- function(csr, row_mult) {
  m <- csr$n_rows
  if (m == 0L || length(csr$val) == 0L) return(csr)
  if (length(row_mult) == 1L) {
    sc <- as.numeric(row_mult)
    if (sc == 1.0) return(csr)
    out <- csr
    out$val <- csr$val * sc
    out$row_norm2 <- csr$row_norm2 * (sc * sc)
    return(out)
  }
  rm_vec <- as.numeric(row_mult)
  out <- csr
  out$val <- csr$val * rep.int(rm_vec, diff(csr$row_ptr))
  out$row_norm2 <- csr$row_norm2 * (rm_vec * rm_vec)
  out
}

.merge_weighted_csr <- function(csr_list, weights, m) {
  n_k <- length(csr_list)
  if (n_k == 0L || m == 0L) return(.eye_csr(0L))
  if (n_k == 1L) return(.scale_csr_rows(csr_list[[1L]], weights[1L]))
  bws <- vapply(csr_list, function(cs) if (!is.null(cs$max_bw)) as.integer(cs$max_bw) else as.integer(m), integer(1L))
  max_bw <- max(c(0L, bws))
  if (max_bw <= 16L) {
    nrow_b <- max_bw + 1L
    band_mat <- matrix(0.0, nrow = nrow_b, ncol = m)
    all_banded <- TRUE
    for (k in seq_len(n_k)) {
      wk <- as.numeric(weights[k])
      if (wk == 0.0) next
      cs <- csr_list[[k]]
      if (!length(cs$val)) next
      r0 <- rep.int(seq.int(0L, m - 1L), diff(cs$row_ptr))
      d0 <- r0 - cs$col_idx
      if (any(d0 < 0L | d0 > max_bw)) {
        all_banded <- FALSE
        break
      }
      lin <- (d0 + 1L) + r0 * nrow_b
      band_mat[lin] <- band_mat[lin] + wk * cs$val
    }
    if (all_banded) {
      bm_asc <- band_mat[nrow_b:1L, , drop = FALSE]
      c0_mat <- outer(seq.int(-max_bw, 0L), seq.int(0L, m - 1L), "+")
      keep <- (bm_asc != 0.0) & (c0_mat >= 0L)
      return(list(
        n_rows = m, n_cols = m,
        row_ptr = as.integer(c(0L, cumsum(colSums(keep)))),
        col_idx = as.integer(c0_mat[keep]),
        val = as.numeric(bm_asc[keep]),
        row_norm2 = as.numeric(colSums(bm_asc * bm_asc)),
        max_bw = as.integer(max_bw)
      ))
    }
  }
  W_acc <- matrix(0.0, m, m)
  for (k in seq_len(n_k)) {
    wk <- as.numeric(weights[k])
    if (wk == 0.0) next
    cs <- csr_list[[k]]
    if (!length(cs$val)) next
    r1 <- rep.int(seq_len(m), diff(cs$row_ptr))
    c1 <- cs$col_idx + 1L
    lin <- r1 + (c1 - 1L) * m
    W_acc[lin] <- W_acc[lin] + wk * cs$val
  }
  .dense_to_csr(W_acc)
}

# Reconstruct V_obs operator columns on demand from U_strata + compact V_obs_spec (or return legacy V_obs_strata)
.sem_get_V_obs <- function(rs_sem, si, li, cols = NULL) {
  if (!is.null(rs_sem$V_obs_strata) && length(rs_sem$V_obs_strata) >= si &&
      !is.null(rs_sem$V_obs_strata[[si]]) && length(rs_sem$V_obs_strata[[si]]) >= li &&
      !is.null(rs_sem$V_obs_strata[[si]][[li]])) {
    V_mat <- rs_sem$V_obs_strata[[si]][[li]]
    return(if (is.null(cols)) V_mat else V_mat[, cols, drop = FALSE])
  }
  if (is.null(rs_sem$V_obs_spec) || length(rs_sem$V_obs_spec) < si || is.null(rs_sem$V_obs_spec[[si]])) {
    return(NULL)
  }
  U_full <- rs_sem$U_strata[[si]][[li]]
  ok_full <- rs_sem$ok_strata[[si]][[li]]
  m <- nrow(U_full)
  if (is.null(cols)) {
    n_c <- ncol(U_full)
    ok_sub <- if (is.null(ok_full)) rep(TRUE, n_c) else as.logical(ok_full)
    U_sub_in <- U_full
    col_idx_orig <- seq_len(n_c)
  } else {
    cols_int <- if (is.logical(cols)) which(cols) else as.integer(cols)
    n_c <- length(cols_int)
    if (n_c == 0L) return(matrix(0.0, m, 0L))
    ok_sub <- if (is.null(ok_full)) rep(TRUE, n_c) else as.logical(ok_full[cols_int])
    U_sub_in <- U_full[, cols_int, drop = FALSE]
    col_idx_orig <- cols_int
  }
  V_out <- matrix(0.0, m, n_c)
  if (!any(ok_sub)) return(V_out)

  vsp <- rs_sem$V_obs_spec[[si]]
  U_ok <- U_sub_in[, ok_sub, drop = FALSE]
  if (isTRUE(vsp$has_rwls)) {
    U0_w <- if (identical(vsp$rwls_mode, "scale")) {
      sweep(U_ok, 1L, vsp$sqrt_w_use, "*")
    } else if (identical(vsp$rwls_mode, "woodbury") && !is.null(vsp$ua) && ncol(vsp$ua) > 0L) {
      U_ok + vsp$ua %*% sweep(crossprod(vsp$ua, U_ok), 1L, vsp$inv_fac_a, "*")
    } else {
      U_ok
    }
    if (!is.null(vsp$u_diff) && !is.null(vsp$b_row_sums) && length(vsp$b_row_sums) >= li &&
        !is.null(vsp$b_row_sums[[li]])) {
      s_ok <- vsp$b_row_sums[[li]][col_idx_orig[ok_sub]]
      U0_ok <- U0_w - tcrossprod(vsp$u_diff, s_ok)
    } else {
      U0_ok <- U0_w
    }
  } else {
    U0_ok <- U_ok
  }
  w_csr <- vsp$W_obs_csr
  V_out[, ok_sub] <- poet_csr_transpose_mult_cpp(
    w_csr$row_ptr, w_csr$col_idx, w_csr$val, m, m, U0_ok
  )
  V_out
}

medusa_eval_sem_bilinear <- function(U_L, U_R, V_L, V_R, rs_sem, sem, g, h, stat_floor = FALSE) {
  sc_gh <- if (!is.null(rs_sem$run_scale)) (rs_sem$run_scale[g] * rs_sem$run_scale[h]) else 1.0
  if (stat_floor) {
    sig_fl <- if (!is.null(sem$sig0_rob)) sem$sig0_rob else sem$sig0_sd
    return(sc_gh * (sig_fl[g] * sig_fl[h]) * colSums(U_L * U_R))
  }
  if (is.null(sem$Gamma_stat_gated) && is.null(sem$Gamma_stat_diag) && !is.null(sem$Theta_gated)) {
    m <- rs_sem$m
    K_r <- sem$K_reg; B_t <- sem$B_tot
    th_vec <- sem$Theta_gated[, g, h]
    f_mat <- cbind(1.0, rs_sem$e_task, rs_sem$E_cov_env)
    v0 <- as.numeric(f_mat %*% th_vec[1:K_r])
    f_mat1 <- 0.5 * (f_mat[2:m, , drop = FALSE] + f_mat[1:(m - 1L), , drop = FALSE])
    v1 <- as.numeric(f_mat1 %*% th_vec[(K_r + 1L):B_t])
    return(sc_gh * (colSums(U_L * (v0 * U_R)) +
                      colSums(U_L[2:m, , drop = FALSE] * (v1 * U_R[1:(m - 1L), , drop = FALSE])) +
                      colSums(U_L[1:(m - 1L), , drop = FALSE] * (v1 * U_R[2:m, , drop = FALSE]))))
  }

  pars <- .sem_pair_params(sem, g, h)
  gam_s <- pars$gam_s
  b_d <- pars$b_d
  if (!is.null(sem$kappa_eff_v1)) {
    m <- rs_sem$m
    f_dyn <- cbind(rs_sem$e_task, rs_sem$E_cov_env)
    v0 <- gam_s[1L] + as.numeric(f_dyn %*% b_d)
    f_d1 <- 0.5 * (f_dyn[2:m, , drop = FALSE] + f_dyn[1:(m - 1L), , drop = FALSE])
    v1 <- sem$kappa_eff_v1[g, h] * as.numeric(f_d1 %*% b_d)
    return(sc_gh * (colSums(U_L * (v0 * U_R)) +
                      colSums(U_L[2:m, , drop = FALSE] * (v1 * U_R[1:(m - 1L), , drop = FALSE])) +
                      colSums(U_L[1:(m - 1L), , drop = FALSE] * (v1 * U_R[2:m, , drop = FALSE]))))
  }

  ans <- gam_s[1L] * colSums(U_L * U_R)
  L_m <- sem$L_max
  for (d in seq_len(L_m)) {
    gd <- gam_s[d + 1L]
    if (abs(gd) > 1e-14) {
      pd <- rs_sem$lag_pairs[[d]]
      if (nrow(pd) > 0L) {
        ans <- ans + gd * colSums(U_L[pd[, 1L], , drop = FALSE] * U_R[pd[, 2L], , drop = FALSE])
      }
    }
  }
  if (any(abs(b_d) > 1e-14)) {
    f_dyn <- cbind(rs_sem$e_task, rs_sem$E_cov_env)
    gm_vec <- rep(sem$gamma_obs, length(b_d))
    if (!is.null(sem$j_rwls) && length(sem$j_rwls) == 1L) gm_vec[sem$j_rwls] <- 1.0
    v_inn <- as.numeric(f_dyn %*% ((1.0 - gm_vec) * b_d))
    v_obs <- as.numeric(f_dyn %*% (gm_vec * b_d))
    if (any(abs(v_inn) > 1e-14)) ans <- ans + colSums(U_L * (v_inn * U_R))
    if (any(abs(v_obs) > 1e-14) && !is.null(V_L) && !is.null(V_R)) ans <- ans + colSums(V_L * (v_obs * V_R))
  }
  sc_gh * ans
}

medusa_eval_sem_bilinear_mat <- function(U_L, U_R, V_L, V_R, rs_sem, sem, g, h) {
  sc_gh <- if (!is.null(rs_sem$run_scale)) (rs_sem$run_scale[g] * rs_sem$run_scale[h]) else 1.0
  if (is.null(sem$Gamma_stat_gated) && is.null(sem$Gamma_stat_diag) && !is.null(sem$Theta_gated)) {
    m <- rs_sem$m
    K_r <- sem$K_reg; B_t <- sem$B_tot
    th_vec <- sem$Theta_gated[, g, h]
    f_mat <- cbind(1.0, rs_sem$e_task, rs_sem$E_cov_env)
    v0 <- as.numeric(f_mat %*% th_vec[1:K_r])
    f_mat1 <- 0.5 * (f_mat[2:m, , drop = FALSE] + f_mat[1:(m - 1L), , drop = FALSE])
    v1 <- as.numeric(f_mat1 %*% th_vec[(K_r + 1L):B_t])
    return(sc_gh * (crossprod(U_L, v0 * U_R) +
                      crossprod(U_L[2:m, , drop = FALSE], v1 * U_R[1:(m - 1L), , drop = FALSE]) +
                      crossprod(U_L[1:(m - 1L), , drop = FALSE], v1 * U_R[2:m, , drop = FALSE])))
  }

  pars <- .sem_pair_params(sem, g, h)
  gam_s <- pars$gam_s
  b_d <- pars$b_d
  if (!is.null(sem$kappa_eff_v1)) {
    m <- rs_sem$m
    f_dyn <- cbind(rs_sem$e_task, rs_sem$E_cov_env)
    v0 <- gam_s[1L] + as.numeric(f_dyn %*% b_d)
    f_d1 <- 0.5 * (f_dyn[2:m, , drop = FALSE] + f_dyn[1:(m - 1L), , drop = FALSE])
    v1 <- sem$kappa_eff_v1[g, h] * as.numeric(f_d1 %*% b_d)
    return(sc_gh * (crossprod(U_L, v0 * U_R) +
                      crossprod(U_L[2:m, , drop = FALSE], v1 * U_R[1:(m - 1L), , drop = FALSE]) +
                      crossprod(U_L[1:(m - 1L), , drop = FALSE], v1 * U_R[2:m, , drop = FALSE])))
  }

  ans <- gam_s[1L] * crossprod(U_L, U_R)
  L_m <- sem$L_max
  for (d in seq_len(L_m)) {
    gd <- gam_s[d + 1L]
    if (abs(gd) > 1e-14) {
      pd <- rs_sem$lag_pairs[[d]]
      if (nrow(pd) > 0L) {
        ans <- ans + gd * crossprod(U_L[pd[, 1L], , drop = FALSE], U_R[pd[, 2L], , drop = FALSE])
      }
    }
  }
  if (any(abs(b_d) > 1e-14)) {
    f_dyn <- cbind(rs_sem$e_task, rs_sem$E_cov_env)
    gm_vec <- rep(sem$gamma_obs, length(b_d))
    if (!is.null(sem$j_rwls) && length(sem$j_rwls) == 1L) gm_vec[sem$j_rwls] <- 1.0
    v_inn <- as.numeric(f_dyn %*% ((1.0 - gm_vec) * b_d))
    v_obs <- as.numeric(f_dyn %*% (gm_vec * b_d))
    if (any(abs(v_inn) > 1e-14)) ans <- ans + crossprod(U_L, v_inn * U_R)
    if (any(abs(v_obs) > 1e-14) && !is.null(V_L) && !is.null(V_R)) ans <- ans + crossprod(V_L, v_obs * V_R)
  }
  sc_gh * ans
}

# Resolve variance_confounds input (NULL, medusa_confounds, medusa_nifti_ts, data.frame, or run list)
.resolve_variance_confounds_input <- function(
  variance_confounds,
  run_ids,
  run_col = "run"
) {
  if (is.null(variance_confounds)) return(NULL)
  run_ids <- as.character(run_ids)
  n_runs <- length(run_ids)

  coerce_vc_mat <- function(el, r_lbl) {
    if (is.null(el)) return(NULL)
    if (is.data.frame(el)) {
      if (!is.null(run_col) && nzchar(run_col) && (run_col %in% names(el))) {
        el <- el[, setdiff(names(el), run_col), drop = FALSE]
      }
      if (ncol(el) == 0L) {
        return(matrix(numeric(0L), nrow = nrow(el), ncol = 0L))
      }
      num_ok <- vapply(el, function(col) is.numeric(col) || is.logical(col), logical(1L))
      if (any(!num_ok)) {
        stop(
          "Non-numeric column(s) in variance_confounds[['", r_lbl, "']]: ",
          paste(names(el)[!num_ok], collapse = ", "),
          call. = FALSE
        )
      }
      m_out <- as.matrix(el)
      storage.mode(m_out) <- "double"
      return(m_out)
    }
    if (is.numeric(el) || is.logical(el)) {
      m_out <- as.matrix(el)
      storage.mode(m_out) <- "double"
      return(m_out)
    }
    stop(
      "variance_confounds[['", r_lbl, "']] must be a numeric vector, matrix, or data.frame.",
      call. = FALSE
    )
  }

  if (inherits(variance_confounds, "medusa_nifti_ts")) {
    if (!is.null(variance_confounds$confounds)) {
      variance_confounds <- variance_confounds$confounds
    } else if (!is.null(variance_confounds$variance_confounds)) {
      variance_confounds <- variance_confounds$variance_confounds
    } else {
      stop(
        "'variance_confounds' is a 'medusa_nifti_ts' object without '$confounds'; ",
        "pass a 'medusa_confounds' object from read_fmriprep_confounds() or read_fmriprep_subject().",
        call. = FALSE
      )
    }
  }

  if (inherits(variance_confounds, "medusa_confounds")) {
    vc_src <- variance_confounds$variance_confounds
    if (is.null(vc_src) || !is.list(vc_src)) {
      # Fallback reconstruction for legacy serialized medusa_confounds objects
      fd_src <- variance_confounds$framewise_displacement
      raw_nuis <- attr(variance_confounds, "raw_nuisance", exact = TRUE)
      nuis_src <- if (is.list(raw_nuis)) raw_nuis else variance_confounds$nuisance
      r_names_src <- names(variance_confounds$valid_rows)
      if (is.null(r_names_src)) r_names_src <- names(fd_src)
      n_src <- length(variance_confounds$valid_rows)
      vc_src <- stats::setNames(vector("list", n_src), r_names_src)
      for (ii in seq_len(n_src)) {
        n_v <- length(variance_confounds$valid_rows[[ii]])
        cols_ii <- list()
        if (is.list(fd_src) && length(fd_src) >= ii && !is.null(fd_src[[ii]])) {
          fd_v <- as.numeric(fd_src[[ii]])
          if (length(fd_v) == n_v && any(is.finite(fd_v))) {
            if (!is.finite(fd_v[1L])) fd_v[1L] <- 0.0
            bad_f <- !is.finite(fd_v)
            if (any(bad_f)) fd_v[bad_f] <- stats::median(fd_v[!bad_f])
            fd_v <- pmax(0.0, fd_v)
            if (n_v >= 2L && is.finite(stats::sd(fd_v)) && stats::sd(fd_v) > 1e-10) {
              cols_ii[["framewise_displacement"]] <- fd_v
            }
          }
        }
        if (is.list(nuis_src) && length(nuis_src) >= ii && is.matrix(nuis_src[[ii]])) {
          zm <- nuis_src[[ii]]
          for (cn in intersect(c("std_dvars", "dvars", "rvt", "respiratory_volume_per_time"), colnames(zm))) {
            cv <- as.numeric(zm[, cn])
            if (any(is.finite(cv))) {
              cv[!is.finite(cv)] <- stats::median(cv[is.finite(cv)])
              if (cn %in% c("std_dvars", "dvars")) cv <- pmax(0.0, cv)
              if (n_v >= 2L && is.finite(stats::sd(cv)) && stats::sd(cv) > 1e-10) {
                cols_ii[[cn]] <- cv
              }
            }
          }
        }
        vc_src[[ii]] <- if (length(cols_ii) > 0L) {
          do.call(cbind, cols_ii)
        } else {
          matrix(numeric(0L), nrow = n_v, ncol = 0L)
        }
      }
    }
    src_names <- names(vc_src)
    if (!is.null(src_names) && all(run_ids %in% src_names)) {
      vc_aligned <- vc_src[run_ids]
    } else if (length(vc_src) == n_runs && (is.null(src_names) || !any(nzchar(src_names)) || n_runs == 1L)) {
      vc_aligned <- vc_src
    } else {
      stop(
        sprintf(
          "Run mismatch in 'variance_confounds': medusa_confounds has run(s) [%s], expected [%s].",
          paste(if (is.null(src_names)) seq_along(vc_src) else src_names, collapse = ", "),
          paste(run_ids, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    return(stats::setNames(
      lapply(seq_len(n_runs), function(i) coerce_vc_mat(vc_aligned[[i]], run_ids[i])),
      run_ids
    ))
  }

  if (is.data.frame(variance_confounds)) {
    if (!is.null(run_col) && nzchar(run_col) && (run_col %in% names(variance_confounds))) {
      r_chr <- as.character(variance_confounds[[run_col]])
      if (all(run_ids %in% unique(r_chr))) {
        return(stats::setNames(
          lapply(run_ids, function(rn) {
            sub_df <- variance_confounds[!is.na(r_chr) & r_chr == rn, , drop = FALSE]
            coerce_vc_mat(sub_df, rn)
          }),
          run_ids
        ))
      }
    }
    if (n_runs == 1L) {
      return(stats::setNames(list(coerce_vc_mat(variance_confounds, run_ids[1L])), run_ids))
    }
    stop(
      "Multi-run 'variance_confounds' data.frame must contain a '", run_col,
      "' column matching fitted run_ids (or pass a 'medusa_confounds' object or per-run list).",
      call. = FALSE
    )
  }

  if (is.list(variance_confounds)) {
    v_names <- names(variance_confounds)
    if (!is.null(v_names) && any(nzchar(v_names))) {
      if (!all(run_ids %in% v_names)) {
        stop(
          "Named 'variance_confounds' list is missing run(s): ",
          paste(setdiff(run_ids, v_names), collapse = ", "),
          call. = FALSE
        )
      }
      vc_sub <- variance_confounds[run_ids]
    } else if (length(variance_confounds) == n_runs) {
      vc_sub <- variance_confounds
    } else {
      stop(
        sprintf(
          "'variance_confounds' list length (%d) must match number of runs (%d).",
          length(variance_confounds), n_runs
        ),
        call. = FALSE
      )
    }
    return(stats::setNames(
      lapply(seq_len(n_runs), function(i) coerce_vc_mat(vc_sub[[i]], run_ids[i])),
      run_ids
    ))
  }

  if (is.numeric(variance_confounds) || is.logical(variance_confounds)) {
    if (n_runs == 1L) {
      return(stats::setNames(list(coerce_vc_mat(variance_confounds, run_ids[1L])), run_ids))
    }
    stop(
      "Multi-run 'variance_confounds' must be a 'medusa_confounds' object or a per-run list of matrices/vectors.",
      call. = FALSE
    )
  }

  stop(
    "Unsupported 'variance_confounds' input; supply NULL, a 'medusa_confounds' object, ",
    "a per-run list, or (for single-run fits) a numeric matrix/data.frame/vector.",
    call. = FALSE
  )
}

# Estimate seconds saved against exact off-diagonal fitting on the single-core
# reference workload. A fixed calibration keeps the scientific result independent
# of machine load. Common costs (diagonals, Stage E) cancel.
.poet_rep_savings_seconds <- function(run_store, s_mat, sig_idx, active_off, comp_list,
                                     max_groups, refit_budget, M_dyn, L_max, use_mlag) {
  if (!nrow(active_off)) return(0)
  component <- integer(nrow(s_mat))
  for (i in seq_along(comp_list)) component[comp_list[[i]]] <- i
  # Match the exact fitter's ordering by joint signature, then deduplicate again
  # within each run. Distinct multi-run signatures can share the same run design.
  first <- active_off[, 1L]
  second <- active_off[, 2L]
  swap <- sig_idx[first] > sig_idx[second]
  left <- ifelse(swap, second, first)
  right <- ifelse(swap, first, second)
  component <- component[first]
  k <- min(max(1L, max_groups), max(sig_idx))
  rep_slots <- k * (k + 1) / 2
  lag_terms <- if (use_mlag) L_max else 1L
  savings <- 0
  for (r in seq_along(run_store)) {
    rs <- run_store[[r]]
    a_raw <- s_mat[left, r]
    b_raw <- s_mat[right, r]
    a <- pmin(a_raw, b_raw)
    b <- pmax(a_raw, b_raw)
    # Ignoring same-stratum work is conservative. The manual pair override uses
    # its original count of distinct cross-signature pairs across all runs.
    distinct <- a != b & !duplicated(data.frame(component, a, b))
    m <- rs$m
    screen_seconds <- nrow(s_mat)^2 * m * (L_max + 1 + 2 * M_dyn) / 1.5e10
    savings <- savings - screen_seconds
    if (!any(distinct)) next
    counts <- tabulate(component[distinct], nbins = length(comp_list))
    ranks <- vapply(rs$op_fac_strata, function(f) {
      if (is.null(f)) return(0)
      ncol(f$Q) + length(f$fac_we)
    }, numeric(1))
    rank2 <- (ranks[a[distinct]]^2 + ranks[b[distinct]]^2) / 2
    # Factored contractions grow with m * rank^2, dense ones with m^2.
    # 650 million work units/s fits the 180- and 1,056-row kernel benchmarks.
    contraction_width <- pmax(1, rank2 / 6)
    if (m <= 2500L) contraction_width <- pmin(m, contraction_width)
    slot_seconds <- m * contraction_width * (2 + M_dyn + lag_terms) / 6.5e8
    # Dispersed exact refits have less tile reuse (about 1.5x the dense slot
    # cost in the 444-parcel benchmark). The cap applies within each component.
    retained <- pmin(counts, refit_budget)
    exact_seconds <- sum(slot_seconds)
    retained_seconds <- sum(slot_seconds * (retained / pmax(counts, 1L))[component[distinct]])
    savings <- savings + exact_seconds - 1.5 * retained_seconds -
      rep_slots * mean(slot_seconds)
  }
  max(0, savings)
}

# Adaptive clustering of parcel signatures in actual per-run tied X_diag design space.
# Uses exact pairwise Gram distances across all runs and active tied columns (capturing HRF shape,
# nuisance Q, AR/MA whitening W_b, and run-specific Woodbury/rWLS simultaneously) to select G_rep
# adaptively, choose exact weighted PAM medoids, and measure per-unit relative self-design error.
.poet_cluster_design_space <- function(
  X_diag_cache,
  XtX_diag_sig,
  A_tie_use,
  sig_idx,
  rep_unit_for_sig,
  max_groups = 24L,
  design_tol = 0.025
) {
  P <- length(sig_idx)
  G_sig <- length(rep_unit_for_sig)
  n_runs_act <- length(X_diag_cache)
  max_groups <- max(1L, min(as.integer(max_groups), G_sig))
  design_tol <- max(0.0, as.numeric(design_tol))

  if (G_sig <= 1L || n_runs_act == 0L || ncol(A_tie_use) == 0L) {
    return(list(
      G_rep = 1L,
      rep_grp = rep(1L, P),
      rep_u_vec = as.integer(rep_unit_for_sig[1L]),
      unit_design_err = numeric(P),
      outlier_units = integer(0L),
      max_rel_err = 0.0,
      q95_rel_err = 0.0
    ))
  }

  # Pooled per-column RMS norm across signatures in the tied basis (so static and dynamic cols have equal weight)
  n_p <- ncol(A_tie_use)
  col_norm2 <- matrix(0.0, G_sig, n_p)
  for (a in seq_len(G_sig)) {
    XtX_t <- crossprod(A_tie_use, XtX_diag_sig[[a]] %*% A_tie_use)
    col_norm2[a, ] <- pmax(0.0, diag(XtX_t))
  }
  col_rms2 <- colMeans(col_norm2)
  act_cols <- which(is.finite(col_rms2) & col_rms2 > 1e-10)

  if (!length(act_cols)) {
    return(list(
      G_rep = 1L,
      rep_grp = rep(1L, P),
      rep_u_vec = as.integer(rep_unit_for_sig[1L]),
      unit_design_err = numeric(P),
      outlier_units = integer(0L),
      max_rel_err = 0.0,
      q95_rel_err = 0.0
    ))
  }

  # Exact G_sig x G_sig Gram matrix across all runs and active tied columns (< 15 MB peak RAM at G_sig = 444)
  inv_sc <- 1.0 / sqrt(col_rms2[act_cols])
  Gram <- matrix(0.0, G_sig, G_sig)
  for (r in seq_len(n_runs_act)) {
    Xr_list <- X_diag_cache[[r]]
    if (length(Xr_list) < G_sig || is.null(Xr_list[[1L]])) next
    nr_r <- nrow(Xr_list[[1L]])
    if (nr_r == 0L) next
    for (ic in seq_along(act_cols)) {
      c_idx <- act_cols[ic]
      a_col <- A_tie_use[, c_idx]
      nz <- which(abs(a_col) > 0.0)
      if (!length(nz)) next
      M_rc <- matrix(0.0, nr_r, G_sig)
      if (length(nz) == 1L) {
        j1 <- nz[1L]
        w1 <- a_col[j1] * inv_sc[ic]
        for (a in seq_len(G_sig)) M_rc[, a] <- Xr_list[[a]][, j1] * w1
      } else {
        w_nz <- a_col[nz] * inv_sc[ic]
        for (a in seq_len(G_sig)) {
          M_rc[, a] <- as.numeric(Xr_list[[a]][, nz, drop = FALSE] %*% w_nz)
        }
      }
      Gram <- Gram + crossprod(M_rc)
    }
  }

  diag_g <- pmax(diag(Gram), 0.0)
  d2_mat <- outer(diag_g, diag_g, "+") - 2.0 * Gram
  d2_mat <- 0.5 * (d2_mat + t(d2_mat))
  d2_mat[d2_mat < 0.0] <- 0.0
  diag(d2_mat) <- 0.0

  if (max(d2_mat) <= 1e-14) {
    return(list(
      G_rep = 1L,
      rep_grp = rep(1L, P),
      rep_u_vec = as.integer(rep_unit_for_sig[1L]),
      unit_design_err = numeric(P),
      outlier_units = integer(0L),
      max_rel_err = 0.0,
      q95_rel_err = 0.0
    ))
  }

  # Exact Euclidean distance for Ward's ward.D2, plus self-normalized relative self-design L2 error
  dist_euclid <- sqrt(d2_mat / length(act_cols))
  hc <- stats::hclust(stats::as.dist(dist_euclid), method = "ward.D2")
  sig_counts <- as.numeric(tabulate(sig_idx, nbins = G_sig))
  sig_counts[sig_counts < 1.0] <- 1.0

  G_cand <- unique(sort(c(
    pmin(max_groups, c(2L, 4L, 8L, 12L, 16L, 24L, 32L)),
    max_groups
  )))
  G_cand <- G_cand[G_cand >= 1L & G_cand <= max_groups]

  best_K <- G_cand[1L]
  best_grp_sig <- integer(G_sig)
  best_med_sig <- integer(0L)
  best_err_sig <- rep(Inf, G_sig)

  for (K in G_cand) {
    grp_sig <- if (K >= G_sig) seq_len(G_sig) else as.integer(stats::cutree(hc, k = K))
    med_sig <- integer(K)
    err_sig <- numeric(G_sig)
    for (k in seq_len(K)) {
      idx_k <- which(grp_sig == k)
      if (length(idx_k) == 1L) {
        med_k <- idx_k[1L]
      } else {
        w_dist <- as.numeric(dist_euclid[idx_k, idx_k, drop = FALSE] %*% sig_counts[idx_k])
        med_k <- idx_k[which.min(w_dist)[1L]]
      }
      med_sig[k] <- med_k
      denom_k <- pmax(diag_g[idx_k], diag_g[med_k], 1e-12)
      err_sig[idx_k] <- sqrt(d2_mat[idx_k, med_k] / denom_k)
    }
    best_K <- K
    best_grp_sig <- grp_sig
    best_med_sig <- med_sig
    best_err_sig <- err_sig
    if (max(err_sig) <= design_tol) break
  }

  unit_err <- as.numeric(best_err_sig[sig_idx])
  list(
    G_rep = as.integer(best_K),
    rep_grp = as.integer(best_grp_sig[sig_idx]),
    rep_u_vec = as.integer(rep_unit_for_sig[best_med_sig]),
    unit_design_err = unit_err,
    outlier_units = which(unit_err > design_tol),
    max_rel_err = max(unit_err),
    q95_rel_err = as.numeric(stats::quantile(unit_err, probs = 0.95, names = FALSE))
  )
}

# Core v3 POET + Multi-Lag Toeplitz & General-W_s Covariance-Regression Engine
medusa_fit_shared_error_covreg <- function(
  deconvolution,
  events,
  target_idx_list,
  dur_target_list,
  cov_list = NULL,
  lags = 0,
  readout_width = NULL,
  restore_scale = FALSE,
  source_model = "impulse",
  aggregate_by_parcel = FALSE,
  unit_ids,
  parcel_vox_list = NULL,
  parcel_weights_list = NULL,
  run_stratum_ops,
  variance_confounds = NULL,
  bold = NULL,
  return_panel = TRUE,
  return_epochs = FALSE,
  keep_sem_operators = TRUE,
  max_exact_units = 512L,
  embed_rank = 24L,
  k_max_poet = 12L,
  rep_trigger_pairs = getOption("medusa.poet_rep_trigger_pairs"),
  rep_max_groups = getOption("medusa.poet_rep_max_groups", 24L),
  rep_design_tol = getOption("medusa.poet_rep_design_tol", 0.025),
  rep_exact_local_max = getOption("medusa.poet_rep_exact_local_max", 500L),
  rep_exact_topz_per_cov = getOption("medusa.poet_rep_exact_topz_per_cov", 25L),
  rep_exact_outlier_max = getOption("medusa.poet_rep_exact_outlier_max", 300L),
  rep_min_savings_seconds = getOption("medusa.poet_rep_min_savings_seconds", 30)
) {
  fit <- deconvolution$hrf_fit
  settings <- deconvolution$settings
  tr <- fit$settings$tr
  n_runs <- length(fit$run_ids)
  lags <- as.numeric(lags)
  n_lags <- length(lags)
  P <- length(unit_ids)
  n_vox_tot <- length(fit$voxel_ids)
  L_max <- min(12L, max(8L, as.integer(round(8.0 / tr))))
  L1 <- L_max + 1L
  center_obs <- !identical(settings$scaling, "none")

  diff1_cols <- function(a) {
    if (ncol(a) == 0L || nrow(a) < 2L) return(a)
    rbind(a[2:nrow(a), , drop = FALSE], 0.0) - rbind(0.0, a[1:(nrow(a) - 1L), , drop = FALSE])
  }
  std_env <- function(v) {
    s <- stats::sd(v)
    if (!is.finite(s) || s <= 1e-10) return(rep(0.0, length(v)))
    as.numeric((v - mean(v)) / s)
  }

  q_cov <- if (!is.null(cov_list) && length(cov_list) >= 1L && is.matrix(cov_list[[1L]])) ncol(cov_list[[1L]]) else 0L
  cov_names <- if (q_cov > 0L) colnames(cov_list[[1L]]) else character(0L)
  exact_mode <- (P <= as.integer(max_exact_units))
  vc_resolved <- .resolve_variance_confounds_input(variance_confounds, fit$run_ids)

  is_op_box <- is.environment(run_stratum_ops)
  get_r_op <- function(r_idx) {
    ops_list <- if (is_op_box) run_stratum_ops$ops else run_stratum_ops
    if (is.null(ops_list) || length(ops_list) < r_idx) return(NULL)
    ops_list[[r_idx]]
  }
  release_r_op <- function(r_idx) {
    if (is_op_box && !is.null(run_stratum_ops$ops) && length(run_stratum_ops$ops) >= r_idx) {
      ro_old <- run_stratum_ops$ops[[r_idx]]
      if (is.list(ro_old) && is.environment(ro_old$b_demix_env)) {
        rm(list = ls(envir = ro_old$b_demix_env), envir = ro_old$b_demix_env)
      }
      run_stratum_ops$ops[r_idx] <- list(NULL)
    }
  }

  run_store <- vector("list", n_runs)
  any_saturated <- FALSE
  df_u_tot <- 0.0

  for (r in seq_len(n_runs)) {
    r_op <- get_r_op(r)
    if (is.null(r_op)) next
    n <- fit$n_time[r]
    rows <- r_op$rows
    m <- length(rows)
    ev <- events[[r]]
    offset <- if (length(fit$settings$time_offset) >= r) fit$settings$time_offset[r] else 0.0
    t_idx <- target_idx_list[[r]]
    m_all <- nrow(ev)
    m_target <- length(t_idx)
    duration <- if (is.null(ev$duration)) rep(0.0, m_all) else as.numeric(ev$duration)
    if (!is.null(dur_target_list) && length(dur_target_list) >= r && !is.null(dur_target_list[[r]])) {
      duration[t_idx] <- as.numeric(dur_target_list[[r]])
    }
    dur_target <- duration[t_idx]
    w_src <- if (is.null(readout_width)) 1.5 * tr else readout_width[1L]

    fw_r <- r_op$fw_r
    nuis_raw_r <- if (!is.null(fit$specification$nuisance) &&
                  length(fit$specification$nuisance) >= r &&
                  !is.null(fit$specification$nuisance[[r]])) {
      fit$specification$nuisance[[r]]
    } else {
      NULL
    }
    pcs_cov_r <- if (!is.null(deconvolution$noise_pcs) && length(deconvolution$noise_pcs) >= r) {
      deconvolution$noise_pcs[[r]]
    } else {
      NULL
    }
    nuis_r <- hrf_combine_run_nuisance(nuis_raw_r, pcs_cov_r, n)
    z_r_base <- cbind(intercept = 1, trend = seq(-1, 1, length.out = n), nuis_r)
    mask_bool <- seq_len(n) %in% rows
    dct_cols_r <- hrf_build_dct_drift_cols(n, tr, m, highpass_sec = 128.0)

    sc_df <- deconvolution$scaling[[r]]
    valid_vox <- sc_df$status == "ok"
    div_r <- sc_df$scale
    div_r[!is.finite(div_r) | div_r <= 0] <- 1.0
    scale_mult_vox <- if (isTRUE(restore_scale)) rep(1.0, n_vox_tot) else (1.0 / div_r)

    # Resolve observed BOLD or Step-2 prewhitened residual sketch without requiring raw `bold`
    y_obs_r <- NULL
    if (!is.null(bold) && length(bold) >= r && is.matrix(bold[[r]])) {
      y_obs_r <- if (nrow(bold[[r]]) == n) bold[[r]][rows, , drop = FALSE] else bold[[r]]
    } else if (!is.null(deconvolution$bold_obs) && length(deconvolution$bold_obs) >= r &&
               is.matrix(deconvolution$bold_obs[[r]]) && nrow(deconvolution$bold_obs[[r]]) == m) {
      y_obs_r <- deconvolution$bold_obs[[r]]
    }
    sketch_r <- if (is.null(y_obs_r) && !is.null(deconvolution$whitened_sketch) &&
                    length(deconvolution$whitened_sketch) >= r) {
      deconvolution$whitened_sketch[[r]]
    } else NULL

    # Build unit-level observed matrix Y_unit when y_obs_r is available and exact_mode (or moderate V)
    Y_unit <- NULL
    if (!is.null(y_obs_r)) {
      if (isTRUE(aggregate_by_parcel)) {
        Y_unit <- matrix(0.0, m, P, dimnames = list(NULL, unit_ids))
        for (g in seq_len(P)) {
          vg <- parcel_vox_list[[g]]
          ok_g <- valid_vox[vg] & (colSums(!is.finite(y_obs_r[, vg, drop = FALSE])) == 0L)
          if (!any(ok_g)) next
          v_ok <- vg[ok_g]
          ug <- parcel_weights_list[[g]][ok_g]
          ug <- ug / sum(ug)
          y_sub <- y_obs_r[, v_ok, drop = FALSE]
          if (!isTRUE(restore_scale)) y_sub <- sweep(y_sub, 2L, div_r[v_ok], "/")
          Y_unit[, g] <- as.numeric(y_sub %*% ug)
        }
      } else if (exact_mode) {
        Y_unit <- y_obs_r
        bad_v <- !valid_vox | (colSums(!is.finite(Y_unit)) > 0L)
        if (any(bad_v)) Y_unit[, bad_v] <- 0.0
        if (!isTRUE(restore_scale)) Y_unit <- sweep(Y_unit, 2L, div_r, "/")
        colnames(Y_unit) <- unit_ids
      }
    }

    u_skeys <- r_op$u_skeys
    S_cnt <- length(u_skeys)
    s_idx_by_unit <- r_op$s_idx_by_unit
    stratum_specs <- r_op$stratum_specs
    base_skeys <- sub("\\|dr:.*$", "", as.character(u_skeys))
    rep_si_by_s <- match(base_skeys, base_skeys)
    s_base_by_unit <- ifelse(is.na(s_idx_by_unit) | s_idx_by_unit < 1L, 1L, rep_si_by_s[s_idx_by_unit])
    rho_unit <- vapply(seq_len(P), function(g) {
      si <- s_idx_by_unit[g]
      if (is.na(si) || si < 1L) return(0.0)
      as.numeric(stratum_specs[[si]]$ar[1L])
    }, numeric(1L))

    X_cov_c <- if (q_cov > 0L && nrow(cov_list[[r]]) == m_target) {
      xc <- scale(cov_list[[r]], center = TRUE, scale = FALSE)
      xc[!is.finite(xc)] <- 0.0
      matrix(as.numeric(xc), nrow = m_target, ncol = q_cov, dimnames = list(NULL, cov_names))
    } else {
      matrix(0.0, nrow = m_target, ncol = 0L)
    }

    need_stage_e <- isTRUE(return_panel) || isTRUE(return_epochs)
    Q_strata <- vector("list", S_cnt)
    op_fac_strata <- vector("list", S_cnt)
    W_tilde_0_csr_strata <- if (need_stage_e) vector("list", S_cnt) else NULL
    sat_strata <- logical(S_cnt)
    df_strata <- numeric(S_cnt)
    c_strata <- numeric(S_cnt)
    kpeak_strata <- numeric(S_cnt)
    h_task_accum <- numeric(m)
    x_env_accum <- matrix(0.0, m, ncol(X_cov_c))

    E_unit <- if (exact_mode) matrix(0.0, m, P, dimnames = list(NULL, unit_ids)) else NULL
    E_rob_unit <- if (exact_mode) matrix(0.0, m, P, dimnames = list(NULL, unit_ids)) else NULL
    parcel_idio_s2 <- numeric(P)

    # Low-rank voxel accumulators when P > max_exact_units
    s2_raw_u <- if (!exact_mode) numeric(P) else NULL
    s2_rob_u <- if (!exact_mode) numeric(P) else NULL
    s_blk_u <- if (!exact_mode) numeric(P) else NULL
    df_unit_v <- if (!exact_mode) rep(max(1.0, m - 4.0), P) else NULL
    E_vox_full <- if (!exact_mode && !is.null(y_obs_r)) matrix(0.0, m, P) else NULL
    E_rob_vox_full <- if (!exact_mode && !is.null(y_obs_r)) matrix(0.0, m, P) else NULL

    fw_eff <- if (!is.null(fw_r) && length(fw_r) == m) {
      fw_num <- as.numeric(fw_r)
      fw_out <- ifelse(fw_num < 0.03, fw_num, 1.0)
      if (!is.null(attr(fw_r, "weight_space"))) attr(fw_out, "weight_space") <- attr(fw_r, "weight_space")
      fw_out
    } else NULL
    has_rwls_w <- !is.null(fw_eff) && any(fw_eff < 1.0 - 1e-6)
    rwls_w_sp <- if (has_rwls_w && identical(attr(fw_eff, "weight_space"), "innovation")) "innovation" else "woodbury"
    e_rwls_act <- NULL
    if (has_rwls_w && rwls_w_sp == "woodbury") {
      w_cl <- pmin(pmax(as.numeric(fw_eff), 1e-4), 1.0)
      act_rw <- which(w_cl < 1.0 - 1e-6)
      if (length(act_rw) > 0L) {
        e_rwls_act <- matrix(0.0, m, length(act_rw))
        e_rwls_act[cbind(act_rw, seq_along(act_rw))] <- sqrt(pmax(1.0 / w_cl[act_rw] - 1.0, 0.0))
      }
    }
    sup_r <- if (!is.null(fw_r) && length(fw_r) == m) which(as.numeric(fw_r) < 0.85) else integer(0L)
    w_sup2_r <- if (length(sup_r)) pmin(1.0, pmax(0.0, as.numeric(fw_r[sup_r])^2)) else numeric(0L)

    for (si in seq_len(S_cnt)) {
      sp <- stratum_specs[[si]]
      cols_s <- which(s_idx_by_unit == si)
      w_share <- length(cols_s) / max(1L, P)
      k_vec <- as.numeric(sp$kernel[, 1L])
      ar_op <- sp$ar
      kpeak_strata[si] <- which.max(k_vec)[1L] * tr

      k_pos <- matrix(pmax(k_vec, 0.0), ncol = 1L)
      if (max(k_pos) > 0) k_pos <- k_pos / max(k_pos)
      G_fb_pos <- hrf_event_design_cpp(
        n, tr, offset, ev$onset[t_idx], dur_target, seq_len(m_target), m_target, k_pos
      )[[1L]][rows, , drop = FALSE]
      h_task_accum <- h_task_accum + w_share * rowSums(G_fb_pos)
      if (ncol(X_cov_c) > 0L) {
        x_env_accum <- x_env_accum + w_share * (G_fb_pos %*% X_cov_c)
      }

      # 4A: Duration-aware & df_res-guarded sustained / multi-lag neural protection in M_s
      ev_eff <- ev
      dur_proj <- duration
      if (source_model == "window" && all(dur_proj[t_idx] <= 0.0)) dur_proj[t_idx] <- w_src
      ev_eff$duration <- dur_proj

      md_s <- hrf_build_noise_mean_design(
        n, ev_eff, tr, offset, k_vec, z_r_base, mask_bool,
        dct_cols = dct_cols_r, compute_df = FALSE
      )
      x_gls <- md_s$design[rows, , drop = FALSE]
      is_extra_only <- FALSE
      x_tr_in <- if (!isTRUE(md_s$used_trial_design) && !is.null(md_s$trial_design) && ncol(md_s$trial_design) > 0L) {
        td_full <- md_s$trial_design
        cbind(td_full, diff1_cols(td_full))[rows, , drop = FALSE]
      } else if (isTRUE(md_s$used_trial_design) && m_target >= 1L) {
        extra_parts <- list()
        if (max(lags) >= 1.5 * tr || min(lags) <= -1.5 * tr) {
          lag_shift_ms <- if (max(lags) >= 1.5 * tr) max(lags) else min(lags)
          G_late <- hrf_event_design_cpp(
            n, tr, offset, ev$onset[t_idx] + lag_shift_ms, dur_proj[t_idx],
            seq_len(m_target), m_target, matrix(k_vec, ncol = 1L)
          )[[1L]][rows, , drop = FALSE]
          extra_parts[[length(extra_parts) + 1L]] <- G_late
        }
        if (any(dur_proj[t_idx] > 0.0) && !is.null(md_s$trial_design) && ncol(md_s$trial_design) >= max(t_idx)) {
          td_targ <- md_s$trial_design[, t_idx, drop = FALSE]
          extra_parts[[length(extra_parts) + 1L]] <- diff1_cols(td_targ)[rows, , drop = FALSE]
        }
        if (length(extra_parts) > 0L) {
          is_extra_only <- TRUE
          do.call(cbind, extra_parts)
        } else NULL
      } else NULL

      wy_in <- if (!is.null(Y_unit)) {
        Y_unit[, cols_s, drop = FALSE]
      } else if (!exact_mode && !is.null(y_obs_r) && length(cols_s) > 0L) {
        ys <- y_obs_r[, cols_s, drop = FALSE]
        bad_c <- !valid_vox[cols_s] | (colSums(!is.finite(ys)) > 0L)
        if (any(bad_c)) ys[, bad_c] <- 0.0
        if (!isTRUE(restore_scale)) ys <- sweep(ys, 2L, div_r[cols_s], "/")
        ys
      } else NULL

      rep_si <- rep_si_by_s[si]
      if (rep_si < si && !is.null(op_fac_strata[[rep_si]])) {
        rep_fac <- op_fac_strata[[rep_si]]
        wb <- hrf_apply_whitening(
          list(wy = wy_in),
          rows = rows, ar_vec = ar_op, unit_marginal = TRUE
        )
        if (has_rwls_w && !is.null(wb$wy)) {
          if (rwls_w_sp == "innovation") {
            sw_rw <- sqrt(pmax(as.numeric(fw_eff), 1e-8))
            wb$wy <- sweep(wb$wy, 1L, sw_rw, "*")
          } else if (isTRUE(rep_fac$has_woodbury) && !is.null(rep_fac$u_we) && ncol(rep_fac$u_we) > 0L) {
            u_we <- rep_fac$u_we
            fac_we <- rep_fac$fac_we
            wb$wy <- wb$wy + u_we %*% sweep(crossprod(u_we, wb$wy), 1L, fac_we, "*")
          }
        }
        Q_s <- Q_strata[[rep_si]]
        df_s <- df_strata[rep_si]
        c_s <- c_strata[rep_si]
        sat_strata[si] <- sat_strata[rep_si]
        df_strata[si] <- df_s
        c_strata[si] <- c_s
        Q_strata[[si]] <- Q_s
        op_fac_strata[[si]] <- rep_fac
        if (need_stage_e) W_tilde_0_csr_strata[[si]] <- W_tilde_0_csr_strata[[rep_si]]
      } else {
        wb <- hrf_apply_whitening(
          list(wx = x_gls, wy = wy_in, wt = x_tr_in, we = e_rwls_act),
          rows = rows, ar_vec = ar_op, unit_marginal = TRUE
        )
        apply_rwls_whiten <- function(mat_in) mat_in
        has_wb_s <- FALSE
        u_we_s <- NULL
        fac_we_s <- numeric(0L)
        if (has_rwls_w) {
          if (rwls_w_sp == "innovation") {
            sw_rw <- sqrt(pmax(as.numeric(fw_eff), 1e-8))
            apply_rwls_whiten <- function(mat_in) if (is.null(mat_in)) NULL else sweep(mat_in, 1L, sw_rw, "*")
          } else if (!is.null(wb$we) && ncol(wb$we) > 0L) {
            sv_we <- hrf_safe_svd(wb$we, nv = 0L)
            pos_we <- if (length(sv_we$d)) sv_we$d > 1e-8 else logical(0L)
            if (any(pos_we)) {
              has_wb_s <- TRUE
              u_we_s <- sv_we$u[, pos_we, drop = FALSE]
              fac_we_s <- 1.0 / sqrt(1.0 + sv_we$d[pos_we]^2) - 1.0
              apply_rwls_whiten <- function(mat_in) {
                if (is.null(mat_in)) return(NULL)
                mat_in + u_we_s %*% sweep(crossprod(u_we_s, mat_in), 1L, fac_we_s, "*")
              }
            }
          }
          wb$wx <- apply_rwls_whiten(wb$wx)
          if (!is.null(wb$wy)) wb$wy <- apply_rwls_whiten(wb$wy)
          if (!is.null(wb$wt)) wb$wt <- apply_rwls_whiten(wb$wt)
        }

        cb_wx <- .hrf_design_space(wb$wx, basis = TRUE)
        rk <- cb_wx$rk
        df_res <- m - rk
        Q_tot <- cb_wx$Q
        is_sat <- !isTRUE(md_s$used_trial_design)
        df_floor_ms <- if (is_extra_only) max(120L, as.integer(floor(0.60 * m))) else 24L
        if (!is.null(wb$wt) && df_res > df_floor_ms) {
          wt <- if (rk > 0L) wb$wt - Q_tot %*% crossprod(Q_tot, wb$wt) else wb$wt
          nt <- sqrt(colSums(wt^2)); pos_t <- nt > 1e-8
          if (any(pos_t)) {
            rk_max <- if (is_extra_only) min(m_target, max(0L, df_res - df_floor_ms)) else max(0L, df_res - 24L)
            sv_tol_t <- if (is_extra_only) 0.12 else 0.06
            tb_wt <- .poet_top_left_basis(
              sweep(wt[, pos_t, drop = FALSE], 2L, nt[pos_t], "/"),
              sv_tol = sv_tol_t, rk_max = rk_max
            )
            if (tb_wt$rk > 0L) Q_tot <- cbind(Q_tot, tb_wt$U)
            if (!is_extra_only) is_sat <- (tb_wt$n_want > rk_max)
          }
        }
        sat_strata[si] <- is_sat
        if (is_sat) any_saturated <- TRUE

        Q_s <- Q_tot
        diag_Q2 <- if (ncol(Q_s) > 0L) rowSums(Q_s * Q_s) else numeric(m)
        df_s <- max(1.0, sum(1.0 - diag_Q2))
        df_strata[si] <- df_s
        Q_strata[[si]] <- Q_s

        W_s_csr <- .build_whitening_csr(rows, ar_op, unit_marginal = TRUE)
        c_s <- sqrt(max(mean(W_s_csr$row_norm2), 1e-12))
        W_tilde_0_csr <- .scale_csr_rows(W_s_csr, 1.0 / c_s)
        c_strata[si] <- c_s
        if (need_stage_e) W_tilde_0_csr_strata[[si]] <- W_tilde_0_csr

        W_b_csr <- if (has_rwls_w && rwls_w_sp == "innovation") {
          .scale_csr_rows(W_tilde_0_csr, sqrt(pmax(as.numeric(fw_eff), 1e-8)))
        } else {
          W_tilde_0_csr
        }
        if (has_wb_s) {
          MU_we <- if (ncol(Q_s) > 0L) u_we_s - Q_s %*% crossprod(Q_s, u_we_s) else u_we_s
          P_we <- sweep(
            poet_csr_transpose_mult_cpp(W_tilde_0_csr$row_ptr, W_tilde_0_csr$col_idx, W_tilde_0_csr$val, m, m, u_we_s),
            2L, fac_we_s, "*"
          )
          op_fac_strata[[si]] <- list(
            m = as.integer(m), Q = Q_s,
            W_row_ptr = W_b_csr$row_ptr, W_col_idx = W_b_csr$col_idx, W_val = W_b_csr$val,
            has_woodbury = TRUE, u_we = u_we_s, MU_we = MU_we, fac_we = fac_we_s, P_we = P_we
          )
        } else {
          op_fac_strata[[si]] <- list(
            m = as.integer(m), Q = Q_s,
            W_row_ptr = W_b_csr$row_ptr, W_col_idx = W_b_csr$col_idx, W_val = W_b_csr$val,
            has_woodbury = FALSE
          )
        }
      }

      if (length(cols_s) > 0L) {
        proj_M_s <- function(Y_in) {
          if (ncol(Q_s) > 0L) Y_in - Q_s %*% crossprod(Q_s, Y_in) else Y_in
        }
        if (!is.null(wb$wy)) {
          lev_s <- pmin(0.95, pmax(0.0, if (ncol(Q_s) > 0L) rowSums(Q_s * Q_s) else numeric(m)))
          ok_lev <- (1.0 - lev_s) > 0.10
          E_s <- proj_M_s(wb$wy)
          E_rob_s <- E_s
          if (sum(ok_lev) >= 16L) {
            inv_sd <- 1.0 / sqrt(1.0 - lev_s[ok_lev])
            for (jj in seq_along(cols_s)) {
              zl <- E_s[ok_lev, jj] * inv_sd
              s0 <- stats::mad(zl, center = 0.0)
              if (is.finite(s0) && s0 > .Machine$double.eps) {
                E_rob_s[ok_lev, jj] <- (sign(zl) * pmin(abs(zl), 4.0 * s0) / sqrt(0.99944)) / inv_sd
                E_s[ok_lev, jj] <- (sign(zl) * pmin(abs(zl), 12.0 * s0)) / inv_sd
              }
            }
          }
          if (exact_mode) {
            E_unit[, cols_s] <- E_s
            E_rob_unit[, cols_s] <- E_rob_s
          } else {
            E_vox_full[, cols_s] <- E_s
            E_rob_vox_full[, cols_s] <- E_rob_s
            s2_raw_u[cols_s] <- colSums(E_s^2) / df_s
            s2_rob_u[cols_s] <- colSums(E_rob_s^2) / df_s
            df_unit_v[cols_s] <- df_s
            if (length(sup_r) > 0L) {
              ex_s <- matrix(pmax(0.0, E_s[sup_r, , drop = FALSE]^2 - E_rob_s[sup_r, , drop = FALSE]^2),
                             nrow = length(sup_r), ncol = length(cols_s))
              s_blk_u[cols_s] <- colSums((1.0 - w_sup2_r) * ex_s)
            }
          }
        } else if (!is.null(sketch_r)) {
          # Reconstruct from Step-2 whole-brain prewhitened residual sketch without raw `bold`
          if (isTRUE(aggregate_by_parcel)) {
            for (jj in seq_along(cols_s)) {
              g <- cols_s[jj]
              vg <- parcel_vox_list[[g]]
              ok_g <- valid_vox[vg] & is.finite(sketch_r$s2_raw[vg])
              if (!any(ok_g)) next
              v_ok <- vg[ok_g]
              ug <- parcel_weights_list[[g]][ok_g]
              ug <- ug / sum(ug)
              wt_v <- ug * scale_mult_vox[v_ok]
              b_g <- as.numeric(sketch_r$B_sk[, v_ok, drop = FALSE] %*% wt_v)
              br_g <- as.numeric(sketch_r$B_rob_sk[, v_ok, drop = FALSE] %*% wt_v)
              E_unit[, g] <- as.numeric(proj_M_s(sketch_r$U_sk %*% b_g))
              E_rob_unit[, g] <- as.numeric(proj_M_s(sketch_r$U_sk %*% br_g))
              s2_cap_v <- colSums(sketch_r$B_sk[, v_ok, drop = FALSE]^2) / pmax(sketch_r$df_vox[v_ok], 1.0)
              s2_unexp <- pmax(0.0, sketch_r$s2_raw[v_ok] - s2_cap_v)
              parcel_idio_s2[g] <- parcel_idio_s2[g] + sum((wt_v^2) * s2_unexp)
            }
          } else if (exact_mode) {
            wt_c <- scale_mult_vox[cols_s]
            E_unit[, cols_s] <- proj_M_s(sketch_r$U_sk %*% sweep(sketch_r$B_sk[, cols_s, drop = FALSE], 2L, wt_c, "*"))
            E_rob_unit[, cols_s] <- proj_M_s(sketch_r$U_sk %*% sweep(sketch_r$B_rob_sk[, cols_s, drop = FALSE], 2L, wt_c, "*"))
          } else {
            wt_c <- scale_mult_vox[cols_s]
            s2_raw_u[cols_s] <- ifelse(is.finite(sketch_r$s2_raw[cols_s]), sketch_r$s2_raw[cols_s] * (wt_c^2), 0.0)
            s2_rob_u[cols_s] <- ifelse(is.finite(sketch_r$s2_rob[cols_s]), sketch_r$s2_rob[cols_s] * (wt_c^2), 0.0)
            s_blk_u[cols_s] <- sketch_r$s_blocked[cols_s] * (wt_c^2)
            df_unit_v[cols_s] <- ifelse(is.finite(sketch_r$df_vox[cols_s]), sketch_r$df_vox[cols_s], df_s)
          }
        } else if (!is.null(deconvolution$noise_innovations) && length(deconvolution$noise_innovations) >= r &&
                   is.matrix(deconvolution$noise_innovations[[r]])) {
          # Legacy fallback when crossrun_decon came from an older serialized object without bold_obs
          Z_in <- deconvolution$noise_innovations[[r]]
          nsd_v <- ifelse(is.finite(sc_df$noise_sd) & sc_df$noise_sd > 0, sc_df$noise_sd, div_r) * scale_mult_vox
          if (isTRUE(aggregate_by_parcel)) {
            for (jj in seq_along(cols_s)) {
              g <- cols_s[jj]
              vg <- parcel_vox_list[[g]]
              ok_g <- valid_vox[vg]
              if (!any(ok_g)) next
              v_ok <- vg[ok_g]
              ug <- parcel_weights_list[[g]][ok_g]; ug <- ug / sum(ug)
              e_g <- as.numeric(Z_in[, v_ok, drop = FALSE] %*% (ug * nsd_v[v_ok] * sqrt(df_s)))
              E_unit[, g] <- e_g
              E_rob_unit[, g] <- e_g
            }
          } else if (exact_mode) {
            E_unit[, cols_s] <- sweep(Z_in[, cols_s, drop = FALSE], 2L, nsd_v[cols_s] * sqrt(df_s), "*")
            E_rob_unit[, cols_s] <- E_unit[, cols_s]
          }
        }
      }
    }
    if (!need_stage_e) release_r_op(r)

    e_task <- std_env(h_task_accum)
    E_cov_env <- if (ncol(x_env_accum) > 0L) {
      matrix(vapply(seq_len(ncol(x_env_accum)), function(j) std_env(x_env_accum[, j]), numeric(m)),
             nrow = m, ncol = ncol(x_env_accum))
    } else {
      matrix(0.0, m, 0L)
    }

    vc_raw_mat <- matrix(0.0, m, 0L)
    if (!is.null(vc_resolved) && length(vc_resolved) >= r && !is.null(vc_resolved[[r]])) {
      V_in <- as.matrix(vc_resolved[[r]])
      storage.mode(V_in) <- "double"
      if (nrow(V_in) == n) V_in <- V_in[rows, , drop = FALSE]
      if (ncol(V_in) > 0L && nrow(V_in) != m) {
        stop(
          sprintf(
            "variance_confounds[['%s']] has %d rows, expected %d (full run volumes) or %d (usable uncensored volumes).",
            fit$run_ids[r], nrow(vc_resolved[[r]]), n, m
          ),
          call. = FALSE
        )
      }
      if (nrow(V_in) == m && ncol(V_in) > 0L) {
        for (jc in seq_len(ncol(V_in))) {
          bad_c <- !is.finite(V_in[, jc])
          if (any(bad_c)) {
            mc <- mean(V_in[!bad_c, jc])
            V_in[bad_c, jc] <- if (is.finite(mc)) mc else 0.0
          }
        }
        vc_raw_mat <- V_in
      }
    }

    d_mat_r <- abs(outer(rows, rows, "-"))
    adj_idx1 <- if (m >= 2L) which(abs(rows[2:m] - rows[1:(m - 1L)]) == 1L) else integer(0L)
    lag_pairs_r <- lapply(seq_len(L_max), function(d) which(d_mat_r == d, arr.ind = TRUE))
    fw_vec_r <- if (!is.null(fw_r) && length(fw_r) == m) as.numeric(fw_r) else rep(1.0, m)

    # For lowrank_voxel when y_obs_r was used (512 < P <= 16384), compress run residuals to rank <= 64 sketch
    vox_sketch_r <- sketch_r
    if (!exact_mode && is.null(vox_sketch_r) && !is.null(E_vox_full)) {
      K_sk_r <- min(m, 64L)
      nrm_r_v <- sqrt(pmax(colSums(E_rob_vox_full^2), 1e-16))
      Z_r_tmp <- sweep(E_rob_vox_full, 2L, nrm_r_v, "/")
      G_r_tmp <- tcrossprod(Z_r_tmp)
      eg_r_tmp <- eigen(0.5 * (G_r_tmp + t(G_r_tmp)), symmetric = TRUE)
      U_sk_r <- eg_r_tmp$vectors[, seq_len(K_sk_r), drop = FALSE]
      vox_sketch_r <- list(
        U_sk = U_sk_r,
        B_sk = crossprod(U_sk_r, E_vox_full),
        B_rob_sk = crossprod(U_sk_r, E_rob_vox_full)
      )
    } else if (!exact_mode && !is.null(vox_sketch_r) && !isTRUE(restore_scale)) {
      vox_sketch_r <- list(
        U_sk = vox_sketch_r$U_sk,
        B_sk = sweep(vox_sketch_r$B_sk, 2L, scale_mult_vox, "*"),
        B_rob_sk = sweep(vox_sketch_r$B_rob_sk, 2L, scale_mult_vox, "*")
      )
    }

    df_u_tot <- df_u_tot + mean(df_strata)
    u_base_r_pre <- if (exact_mode) unique(rep_si_by_s) else integer(0L)
    tr_MM_base_pre <- if (exact_mode) poet_tr_MM_factored_cpp(Q_strata[u_base_r_pre], m) else NULL
    Q_strata <- NULL
    run_store[[r]] <- list(
      orig_r = r, m = m, rows = rows, m_target = m_target,
      E = E_unit, E_rob = E_rob_unit, E_vox_full = E_vox_full, vox_sketch = vox_sketch_r,
      s2_raw_u = s2_raw_u, s2_rob_u = s2_rob_u, s_blk_u = s_blk_u, df_unit_v = df_unit_v,
      parcel_idio_s2 = parcel_idio_s2,
      s_idx = s_idx_by_unit, s_base_idx = s_base_by_unit, rep_si_by_s = rep_si_by_s, S_cnt = S_cnt,
      tr_MM_base = tr_MM_base_pre, u_base_r = u_base_r_pre,
      op_fac_strata = op_fac_strata, W_tilde_0_csr_strata = W_tilde_0_csr_strata,
      fw_eff = fw_eff, has_rwls_w = has_rwls_w, rwls_w_sp = rwls_w_sp,
      e_task = e_task, E_cov_env = E_cov_env,
      fw_vec = fw_vec_r, vc_raw_mat = vc_raw_mat, saturated = any(sat_strata),
      rho_unit = rho_unit, df_strata = df_strata, c_strata = c_strata, kpeak_strata = kpeak_strata,
      adj_idx1 = adj_idx1, lag_pairs = lag_pairs_r
    )
    r_op <- NULL
    stratum_specs <- NULL
    sp <- NULL
    wb <- NULL
    Y_unit <- NULL
    y_obs_r <- NULL
    E_unit <- NULL
    E_rob_unit <- NULL
    E_vox_full <- NULL
    E_rob_vox_full <- NULL
    Q_strata <- NULL
    op_fac_strata <- NULL
    W_tilde_0_csr_strata <- NULL
    d_mat_r <- NULL
    lag_pairs_r <- NULL
  }
  keep_runs <- which(!vapply(run_store, is.null, logical(1L)))
  max_S_stage_a <- if (length(keep_runs)) max(vapply(run_store[keep_runs], function(rs) rs$S_cnt, integer(1L))) else 0L
  any_wb_stage_a <- if (length(keep_runs)) {
    any(vapply(run_store[keep_runs], function(rs) {
      any(vapply(rs$op_fac_strata, function(f) isTRUE(f$has_woodbury), logical(1L)))
    }, logical(1L)))
  } else FALSE
  .medusa_mem_log("POET Stage A done", sprintf("P=%d exact=%s max_S=%d has_wb=%s", P, exact_mode, max_S_stage_a, any_wb_stage_a))

  if (!length(keep_runs)) {
    return(list(unit_error_cor = NULL, shared_loading_vec = stats::setNames(numeric(P), unit_ids), shared_error_model = NULL))
  }
  run_store <- run_store[keep_runs]
  run_ids_active <- fit$run_ids[keep_runs]
  n_runs_act <- length(run_store)

  get_run_pair_f <- function(rs) {
    f_obs <- cbind(rs$e_task, rs$E_cov_env)
    if (rs$saturated) f_obs[] <- 0.0
    f_inn <- if (isTRUE(rs$has_rwls_w) && identical(rs$rwls_w_sp, "innovation") && ncol(f_obs) > 0L) {
      sweep(f_obs, 1L, pmax(as.numeric(rs$fw_eff), 1e-8), "*")
    } else {
      f_obs
    }
    list(f_inn = f_inn, f_obs = f_obs)
  }

  build_pair_X_run <- function(rs, sa, sb, include_mlag = TRUE) {
    fp <- get_run_pair_f(rs)
    poet_build_pair_X_factored_cpp(
      rs$op_fac_strata[[sa]], rs$op_fac_strata[[sb]],
      rs$adj_idx1, rs$lag_pairs, fp$f_inn, fp$f_obs, L_max, isTRUE(include_mlag)
    )
  }

  build_pair_X_batch_run <- function(rs, sa_vec, sb_vec, include_mlag = TRUE) {
    fp <- get_run_pair_f(rs)
    poet_build_pair_designs_batch_cpp(
      rs$op_fac_strata, rs$adj_idx1, rs$lag_pairs,
      fp$f_inn, fp$f_obs, L_max,
      as.integer(sa_vec), as.integer(sb_vec), isTRUE(include_mlag)
    )
  }

  # Deferred Stage-E per-run builder: constructs U_strata, transient V_r, and compact V_obs_spec
  # from run_stratum_ops[[orig_r]] while immediately releasing B_demix_list for that run.
  build_run_stage_e_ops <- function(rs) {
    r_op <- get_r_op(rs$orig_r)
    m <- rs$m
    rows <- rs$rows
    m_t <- rs$m_target
    S_cnt <- rs$S_cnt
    U_strata <- vector("list", S_cnt)
    ok_strata <- vector("list", S_cnt)
    V_obs_spec <- vector("list", S_cnt)
    if (is.null(r_op) || is.null(r_op$stratum_specs)) {
      return(list(U_strata = U_strata, ok_strata = ok_strata, V_obs_spec = V_obs_spec))
    }

    stratum_specs <- r_op$stratum_specs
    b_env <- r_op$b_demix_env
    r_op$stratum_specs <- NULL
    r_op$b_demix_env <- NULL
    r_op <- NULL
    if (is_op_box && !is.null(run_stratum_ops$ops) && length(run_stratum_ops$ops) >= rs$orig_r) {
      run_stratum_ops$ops[rs$orig_r] <- list(NULL)
    }
    fw_e <- rs$fw_eff
    has_obs_w_e <- isTRUE(rs$has_rwls_w) && !is.null(fw_e) && length(fw_e) == m &&
      all(is.finite(fw_e)) && any(abs(fw_e - 1.0) > 1e-8)
    w_use_e <- if (has_obs_w_e) pmin(pmax(as.numeric(fw_e), 1e-12), 1.0) else NULL
    sqrt_w_use_e <- if (has_obs_w_e) sqrt(pmax(w_use_e, 1e-12)) else NULL
    diff_row_e <- if (has_obs_w_e && isTRUE(center_obs)) {
      w_pos_e <- pmax(as.numeric(fw_e), 1e-8)
      matrix(1.0 / m - w_pos_e / sum(w_pos_e), nrow = 1L)
    } else NULL
    idx_s_e <- if (has_obs_w_e) which(w_use_e < 1.0 - 1e-8) else integer(0L)
    E_s_w_e <- if (has_obs_w_e && length(idx_s_e) > 0L) {
      em <- matrix(0.0, m, length(idx_s_e))
      em[cbind(idx_s_e, seq_along(idx_s_e))] <- sqrt(pmax(0.0, 1.0 / pmax(w_use_e[idx_s_e], 1e-12) - 1.0))
      em
    } else NULL
    rows_use_e <- if (length(rows) == m) as.integer(rows) else seq_len(m)

    mix_csr_cache <- new.env(parent = emptyenv())
    wb_ar_cache <- new.env(parent = emptyenv())
    get_mix_csr <- function(ms) {
      mk <- as.character(ms$key)[1L]
      if (exists(mk, envir = mix_csr_cache, inherits = FALSE)) {
        return(get(mk, envir = mix_csr_cache, inherits = FALSE))
      }
      cs_m <- .build_whitening_csr(rows, ms$ar, unit_marginal = TRUE)
      assign(mk, cs_m, envir = mix_csr_cache)
      cs_m
    }

    for (si in seq_len(S_cnt)) {
      sp <- stratum_specs[[si]]
      ar_op <- sp$ar
      c_s <- rs$c_strata[si]
      ok_tau_l <- sp$ok_tau_list
      b_key_si <- as.character(si)
      B_demix_l <- if (is.environment(b_env) && exists(b_key_si, envir = b_env, inherits = FALSE)) {
        val_b <- get(b_key_si, envir = b_env, inherits = FALSE)
        rm(list = b_key_si, envir = b_env)
        val_b
      } else {
        sp$B_demix_list
      }

      W_obs_csr <- if (is.null(sp$mix)) {
        if (!is.null(rs$W_tilde_0_csr_strata) && !is.null(rs$W_tilde_0_csr_strata[[si]])) {
          rs$W_tilde_0_csr_strata[[si]]
        } else {
          w0 <- .build_whitening_csr(rows, ar_op, unit_marginal = TRUE)
          .scale_csr_rows(w0, 1.0 / c_s)
        }
      } else {
        cs_list <- lapply(sp$mix, get_mix_csr)
        wt_vec <- vapply(sp$mix, function(ms) as.numeric(ms$weight) / c_s, numeric(1L))
        .merge_weighted_csr(cs_list, wt_vec, m)
      }

      rwls_mode <- "none"
      ua_si <- NULL
      grow_a_si <- NULL
      inv_fac_a_si <- NULL
      u_diff_si <- NULL
      b_row_sums_si <- if (has_obs_w_e && !is.null(diff_row_e)) vector("list", n_lags) else NULL
      ar_spec_e <- prepare_ar1_rwls_spec(rows, ar_op, obs_weights = NULL)

      if (has_obs_w_e) {
        if (!is.null(diff_row_e)) {
          u_diff_si <- as.numeric(compute_ar1_operator_factor(
            diff_row_e, rows, ar_op, center_obs = FALSE, obs_weights = NULL,
            ar_rwls_spec = ar_spec_e
          ))
        }
        rho1 <- if (length(ar_op)) ar_op[1L] else 0.0
        has_ar1 <- is.finite(rho1) && abs(rho1) >= 1e-10
        has_psi <- m >= 2L && length(ar_op) >= 2L && any(is.finite(ar_op[-1L]) & abs(ar_op[-1L]) >= 1e-10)
        if (identical(rs$rwls_w_sp, "innovation") || (!has_ar1 && !has_psi) || m == 1L) {
          rwls_mode <- "scale"
        } else if (!is.null(E_s_w_e)) {
          ar_key_e <- paste(sprintf("%.12g", ar_op), collapse = ",")
          wb_ent <- if (exists(ar_key_e, envir = wb_ar_cache, inherits = FALSE)) {
            get(ar_key_e, envir = wb_ar_cache, inherits = FALSE)
          } else {
            A_mat <- hrf_apply_whitening(E_s_w_e, rows_use_e, ar_op, unit_marginal = TRUE)
            sv_a <- hrf_safe_svd(A_mat, nv = 0L)
            pos_a <- sv_a$d > 1e-12
            ent_new <- if (any(pos_a)) {
              list(
                has_wb = TRUE,
                ua = sv_a$u[, pos_a, drop = FALSE],
                grow = sqrt(1.0 + sv_a$d[pos_a]^2) - 1.0,
                inv_fac = 1.0 / sqrt(1.0 + sv_a$d[pos_a]^2) - 1.0
              )
            } else {
              list(has_wb = FALSE)
            }
            assign(ar_key_e, ent_new, envir = wb_ar_cache)
            ent_new
          }
          if (isTRUE(wb_ent$has_wb)) {
            rwls_mode <- "woodbury"
            ua_si <- wb_ent$ua
            grow_a_si <- wb_ent$grow
            inv_fac_a_si <- wb_ent$inv_fac
          }
        }
      }

      U_l <- vector("list", n_lags)
      for (li in seq_len(n_lags)) {
        ok_t <- ok_tau_l[[li]]
        U_full <- matrix(0.0, m, m_t)
        if (!is.null(ok_t) && any(ok_t) && !is.null(B_demix_l[[li]])) {
          B_li <- B_demix_l[[li]]
          if (length(rows) > 0L && ncol(B_li) > m && max(rows) <= ncol(B_li)) {
            B_li <- B_li[, rows, drop = FALSE]
          }
          U_sub_0 <- compute_ar1_operator_factor(
            B_li, rows, ar_op, center_obs = center_obs, obs_weights = NULL,
            ar_rwls_spec = ar_spec_e
          )
          if (has_obs_w_e) {
            if (!is.null(u_diff_si)) {
              s_ok <- as.numeric(rowSums(B_li))
              s_full <- numeric(m_t)
              s_full[ok_t] <- s_ok
              b_row_sums_si[[li]] <- s_full
              U0_w <- U_sub_0 + tcrossprod(u_diff_si, s_ok)
            } else {
              U0_w <- U_sub_0
            }
            U_sub <- if (identical(rwls_mode, "scale")) {
              sweep(U0_w, 1L, 1.0 / sqrt_w_use_e, "*")
            } else if (identical(rwls_mode, "woodbury")) {
              U0_w + ua_si %*% sweep(crossprod(ua_si, U0_w), 1L, grow_a_si, "*")
            } else {
              U0_w
            }
          } else {
            U_sub <- U_sub_0
          }
          U_full[, ok_t] <- U_sub
        }
        U_l[[li]] <- U_full
      }
      U_strata[[si]] <- U_l
      ok_strata[[si]] <- ok_tau_l
      V_obs_spec[[si]] <- if (has_obs_w_e) {
        list(
          has_rwls = TRUE,
          rwls_mode = rwls_mode,
          sqrt_w_use = if (identical(rwls_mode, "scale")) sqrt_w_use_e else NULL,
          ua = ua_si,
          inv_fac_a = inv_fac_a_si,
          u_diff = u_diff_si,
          b_row_sums = b_row_sums_si,
          W_obs_csr = W_obs_csr
        )
      } else {
        list(has_rwls = FALSE, W_obs_csr = W_obs_csr)
      }
      B_demix_l <- NULL
      ar_spec_e <- NULL
      sp <- NULL
      stratum_specs[si] <- list(NULL)
      if (S_cnt >= 128L && (si %% 128L == 0L)) gc(FALSE)
    }
    if (is.environment(b_env)) rm(list = ls(envir = b_env), envir = b_env)
    b_env <- NULL
    release_r_op(rs$orig_r)
    if (S_cnt >= 128L) gc(FALSE)
    list(U_strata = U_strata, ok_strata = ok_strata, V_obs_spec = V_obs_spec)
  }

  # 3A: Append Step-2 rWLS moderate motion-spike excess variance profile (0.03 <= fw_vec < 1)
  # and optional run-level variance_confounds with pooled SD and quiet-anchor for non-negative profiles
  j_rwls <- integer(0L)
  vc_col_idx <- integer(0L)
  vc_pos_idx <- integer(0L)
  n_mod_rwls <- sum(vapply(run_store, function(rs) {
    sum(is.finite(rs$fw_vec) & rs$fw_vec >= 0.03 & rs$fw_vec < 0.95)
  }, integer(1L)))
  if (n_mod_rwls >= 12L) {
    rwls_prof <- lapply(run_store, function(rs) {
      fw_v <- rs$fw_vec
      ifelse(is.finite(fw_v) & fw_v >= 0.03 & fw_v < 0.999,
             log1p(pmin(50.0, pmax(0.0, 1.0 / pmax(fw_v, 0.03) - 1.0))),
             0.0)
    })
    sd_rwls_pool <- stats::sd(unlist(rwls_prof, use.names = FALSE))
    if (is.finite(sd_rwls_pool) && sd_rwls_pool > 1e-10) {
      f_exist_rw <- do.call(rbind, lapply(run_store, function(rs) cbind(rs$e_task, rs$E_cov_env)))
      rw_all <- unlist(rwls_prof, use.names = FALSE) / sd_rwls_pool
      max_cor_rw <- if (ncol(f_exist_rw) > 0L) max(abs(stats::cor(rw_all, f_exist_rw)), na.rm = TRUE) else 0.0
      if (!is.finite(max_cor_rw) || max_cor_rw < 0.992) {
        for (r in seq_len(n_runs_act)) {
          run_store[[r]]$E_cov_env <- cbind(run_store[[r]]$E_cov_env, rwls_prof[[r]] / sd_rwls_pool)
        }
        j_rwls <- 1L + ncol(run_store[[1L]]$E_cov_env)
        vc_pos_idx <- c(vc_pos_idx, j_rwls)
      }
    }
  }
  k_vc_in <- min(vapply(run_store, function(rs) ncol(rs$vc_raw_mat), integer(1L)))
  if (is.finite(k_vc_in) && k_vc_in >= 1L) {
    for (jc in seq_len(k_vc_in)) {
      raw_jc_all <- unlist(lapply(run_store, function(rs) rs$vc_raw_mat[, jc]), use.names = FALSE)
      is_nonneg_jc <- is.finite(min(raw_jc_all)) && (min(raw_jc_all) >= -1e-8)
      if (is_nonneg_jc) {
        z2_all <- raw_jc_all^2
        q0_jc <- as.numeric(stats::quantile(z2_all, probs = 0.15, names = FALSE))
        vc_prof <- lapply(run_store, function(rs) pmax(0.0, (rs$vc_raw_mat[, jc]^2) - q0_jc))
        sd_vc_pool <- stats::sd(unlist(vc_prof, use.names = FALSE))
      } else {
        vc_prof <- lapply(run_store, function(rs) rs$vc_raw_mat[, jc] - mean(rs$vc_raw_mat[, jc]))
        sd_vc_pool <- stats::sd(unlist(vc_prof, use.names = FALSE))
      }
      if (is.finite(sd_vc_pool) && sd_vc_pool > 1e-10) {
        f_exist <- do.call(rbind, lapply(run_store, function(rs) cbind(rs$e_task, rs$E_cov_env)))
        vc_all <- unlist(vc_prof, use.names = FALSE) / sd_vc_pool
        max_cor_vc <- if (ncol(f_exist) > 0L) max(abs(stats::cor(vc_all, f_exist)), na.rm = TRUE) else 0.0
        if (!is.finite(max_cor_vc) || max_cor_vc < 0.992) {
          for (r in seq_len(n_runs_act)) {
            run_store[[r]]$E_cov_env <- cbind(run_store[[r]]$E_cov_env, vc_prof[[r]] / sd_vc_pool)
          }
          j_new_vc <- 1L + ncol(run_store[[1L]]$E_cov_env)
          vc_col_idx <- c(vc_col_idx, j_new_vc)
          if (is_nonneg_jc) vc_pos_idx <- c(vc_pos_idx, j_new_vc)
        }
      }
    }
  }

  # Empirical-Bayes run-scale heterogeneity standardization across multi-run datasets:
  # When runs have homogeneous noise variance, firm gating yields run_scale == 1.0 identically;
  # when runs differ substantially in scanner/physiological noise SD, standardizing each run
  # prevents noisy runs from dominating POET/covreg and propagates exact per-run SE scales.
  for (r in seq_len(n_runs_act)) run_store[[r]]$run_scale <- rep(1.0, P)
  if (n_runs_act >= 2L && P >= 1L) {
    df_run_m <- matrix(1.0, nrow = n_runs_act, ncol = P)
    vrob_run_m <- matrix(0.0, nrow = n_runs_act, ncol = P)
    for (r in seq_len(n_runs_act)) {
      rs <- run_store[[r]]
      if (exact_mode) {
        s_sf <- ifelse(is.na(rs$s_idx) | rs$s_idx < 1L, 1L, rs$s_idx)
        df_rg <- pmax(1.0, rs$df_strata[s_sf])
        df_run_m[r, ] <- df_rg
        vrob_run_m[r, ] <- colSums(rs$E_rob^2) / df_rg + rs$parcel_idio_s2
      } else {
        df_rg <- pmax(1.0, rs$df_unit_v)
        df_run_m[r, ] <- df_rg
        vrob_run_m[r, ] <- rs$s2_rob_u
      }
    }
    df_col_sum <- pmax(colSums(df_run_m), 1.0)
    v_bar_g <- colSums(df_run_m * vrob_run_m) / df_col_sum
    ok_vg <- is.finite(v_bar_g) & (v_bar_g > 1e-12)
    if (any(ok_vg)) {
      l_mat <- matrix(0.0, nrow = n_runs_act, ncol = P)
      l_mat[, ok_vg] <- 0.5 * log(
        pmax(vrob_run_m[, ok_vg, drop = FALSE], 1e-14) /
          outer(rep(1.0, n_runs_act), pmax(v_bar_g[ok_vg], 1e-14))
      )
      se_l_mat <- sqrt(pmax((1.0 - 1.0 / n_runs_act) / (2.0 * pmax(df_run_m, 4.0)), 1e-8))
      z_run_mat <- abs(l_mat) / se_l_mat
      sh_run <- sqrt(2.0 * log(max(1.0, as.numeric(n_runs_act) * as.numeric(P))))
      w_het_glob <- .poet_firm_gate(max(z_run_mat[, ok_vg, drop = FALSE], na.rm = TRUE) - sh_run, lo = 1.25, hi = 2.60)
      if (w_het_glob > 1e-8) {
        w_eb_m <- w_het_glob * pmax(0.0, 1.0 - (1.5 * (se_l_mat^2)) / pmax(l_mat^2, 1e-12))
        sc_raw <- exp(w_eb_m * l_mat)
        norm_g <- sqrt(pmax(colSums(df_run_m * (sc_raw^2)) / df_col_sum, 1e-8))
        run_sc_m <- sweep(sc_raw, 2L, norm_g, "/")
        run_sc_m[, !ok_vg] <- 1.0
        for (r in seq_len(n_runs_act)) {
          sc_r <- pmin(20.0, pmax(0.05, run_sc_m[r, ]))
          inv_r <- 1.0 / sc_r
          run_store[[r]]$run_scale <- sc_r
          if (exact_mode) {
            run_store[[r]]$E <- sweep(run_store[[r]]$E, 2L, inv_r, "*")
            run_store[[r]]$E_rob <- sweep(run_store[[r]]$E_rob, 2L, inv_r, "*")
            run_store[[r]]$parcel_idio_s2 <- run_store[[r]]$parcel_idio_s2 * (inv_r^2)
          } else {
            run_store[[r]]$s2_raw_u <- run_store[[r]]$s2_raw_u * (inv_r^2)
            run_store[[r]]$s2_rob_u <- run_store[[r]]$s2_rob_u * (inv_r^2)
            run_store[[r]]$s_blk_u <- run_store[[r]]$s_blk_u * (inv_r^2)
            if (!is.null(run_store[[r]]$E_vox_full)) {
              run_store[[r]]$E_vox_full <- sweep(run_store[[r]]$E_vox_full, 2L, inv_r, "*")
            }
            if (!is.null(run_store[[r]]$vox_sketch)) {
              run_store[[r]]$vox_sketch$B_sk <- sweep(run_store[[r]]$vox_sketch$B_sk, 2L, inv_r, "*")
              run_store[[r]]$vox_sketch$B_rob_sk <- sweep(run_store[[r]]$vox_sketch$B_rob_sk, 2L, inv_r, "*")
            }
          }
        }
      }
    }
  }

  # =========================================================================
  # PATH 1: EXACT v3 POET + COVARIANCE REGRESSION ENGINE (P <= max_exact_units)
  # =========================================================================
  if (exact_mode) {
    S_num_1lag <- matrix(0.0, P, P, dimnames = list(unit_ids, unit_ids))
    S_rob_mat <- matrix(0.0, P, P, dimnames = list(unit_ids, unit_ids))
    S_blocked_diag <- numeric(P)
    S_den_1lag <- matrix(0.0, P, P)
    idio_s2_accum <- numeric(P)
    any_rwls_active <- FALSE

    for (r in seq_len(n_runs_act)) {
      rs <- run_store[[r]]
      S_num_1lag <- S_num_1lag + crossprod(rs$E)
      S_rob_mat <- S_rob_mat + crossprod(rs$E_rob)
      sup_idx <- which(rs$fw_vec < 0.85)
      if (length(sup_idx) > 0L) {
        any_rwls_active <- TRUE
        w_sup2 <- pmin(1.0, pmax(0.0, rs$fw_vec[sup_idx]^2))
        ex_sup <- matrix(pmax(0.0, rs$E[sup_idx, , drop = FALSE]^2 - rs$E_rob[sup_idx, , drop = FALSE]^2),
                         nrow = length(sup_idx), ncol = P)
        S_blocked_diag <- S_blocked_diag + colSums((1.0 - w_sup2) * ex_sup)
      }
      map_base_r <- match(rs$rep_si_by_s, rs$u_base_r)
      tr_MM <- rs$tr_MM_base[map_base_r, map_base_r, drop = FALSE]
      run_store[[r]]$tr_MM_base <- NULL
      run_store[[r]]$u_base_r <- NULL
      s_safe <- ifelse(is.na(rs$s_idx) | rs$s_idx < 1L, 1L, rs$s_idx)
      S_den_1lag <- S_den_1lag + tr_MM[s_safe, s_safe, drop = FALSE]
      if (any(rs$parcel_idio_s2 > 0)) {
        idio_s2_accum <- idio_s2_accum + rs$parcel_idio_s2 * diag(tr_MM)[s_safe]
      }
    }
    if (any(idio_s2_accum > 0)) {
      diag(S_num_1lag) <- diag(S_num_1lag) + idio_s2_accum
      diag(S_rob_mat) <- diag(S_rob_mat) + idio_s2_accum
    }

    Sig0_1lag_raw <- S_num_1lag / pmax(S_den_1lag, 1e-8)
    Sig0_1lag_raw <- 0.5 * (Sig0_1lag_raw + t(Sig0_1lag_raw))
    sig0_raw <- sqrt(pmax(diag(Sig0_1lag_raw), 1e-10))
    sig0_rob <- pmin(sig0_raw, sqrt(pmax(diag(S_rob_mat) / pmax(diag(S_den_1lag), 1e-8), 1e-10)))
    sig0_sd <- if (any_rwls_active) {
      sqrt(pmax(sig0_rob^2, (diag(S_num_1lag) - S_blocked_diag) / pmax(diag(S_den_1lag), 1e-8)))
    } else {
      sig0_raw
    }
    if (any_rwls_active) {
      S_rob_cov <- 0.5 * ((S_rob_mat / pmax(S_den_1lag, 1e-8)) + t(S_rob_mat / pmax(S_den_1lag, 1e-8)))
      sd_rob_u <- sqrt(pmax(diag(S_rob_cov), 1e-10))
      R0_debiased <- S_rob_cov / outer(sd_rob_u, sd_rob_u)
    } else {
      R0_debiased <- Sig0_1lag_raw / outer(sig0_raw, sig0_raw)
    }
    poet_fit <- poet_regularize_cor(R0_debiased, df_u = df_u_tot, k_max = k_max_poet, poet_mode = "adaptive_logp")
    R_poet <- poet_fit$R
    shared_loading_vec <- compute_shared_loading_from_cor(R_poet, unit_ids)

    # Fast exit when neither panel nor epochs are requested (univariate summary call)
    if (!isTRUE(return_panel) && !isTRUE(return_epochs)) {
      if (is_op_box) run_stratum_ops$ops <- NULL
      return(list(
        unit_error_cor = R_poet,
        shared_loading_vec = shared_loading_vec,
        shared_error_model = NULL
      ))
    }

    r_supp_tol <- 1e-3
    R_off_abs <- abs(R_poet - diag(diag(R_poet)))
    r_max_by_unit <- if (P >= 2L) apply(R_off_abs, 1L, max) else numeric(P)
    ltz_units <- which(r_max_by_unit > r_supp_tol)

    visited_u <- logical(P)
    comp_list <- list()
    for (g in seq_len(P)) {
      if (visited_u[g]) next
      if (r_max_by_unit[g] <= r_supp_tol) {
        visited_u[g] <- TRUE
        next
      }
      q_bfs <- g
      visited_u[g] <- TRUE
      idx_head <- 1L
      while (idx_head <= length(q_bfs)) {
        cur <- q_bfs[idx_head]; idx_head <- idx_head + 1L
        nbrs <- which(!visited_u & abs(R_poet[cur, ]) > r_supp_tol)
        if (length(nbrs)) {
          visited_u[nbrs] <- TRUE
          q_bfs <- c(q_bfs, nbrs)
        }
      }
      if (length(q_bfs) >= 2L) comp_list[[length(comp_list) + 1L]] <- sort(q_bfs)
    }

    M_dyn <- 1L + ncol(run_store[[1L]]$E_cov_env)
    K_reg <- 1L + M_dyn
    B_tot <- L1 + 2L * M_dyn

    s_mat <- matrix(
      vapply(run_store, function(rs) {
        sb <- if (!is.null(rs$s_base_idx)) rs$s_base_idx else rs$s_idx
        ifelse(is.na(sb) | sb < 1L, 1L, sb)
      }, integer(P)),
      nrow = P, ncol = n_runs_act
    )
    unit_sig <- apply(s_mat, 1L, paste, collapse = ":")
    u_sigs <- unique(unit_sig)
    G_sig <- length(u_sigs)
    sig_idx <- match(unit_sig, u_sigs)
    rep_unit_for_sig <- match(u_sigs, unit_sig)

    active_off <- if (P >= 2L) which(row(R_poet) < col(R_poet) & abs(R_poet) > r_supp_tol, arr.ind = TRUE) else matrix(0L, 0L, 2L)
    n_act_off <- nrow(active_off)
    .medusa_mem_log(
      "POET Stage B cor/POET done",
      sprintf(
        "K=%d n_comp=%d max_comp=%d n_off=%d G_sig=%d",
        poet_fit$K, length(comp_list),
        if (length(comp_list)) max(lengths(comp_list)) else 0L,
        n_act_off, G_sig
      )
    )

    t0_diag_x <- proc.time()[3L]
    X_diag_cache <- lapply(seq_len(n_runs_act), function(r) {
      sa_r <- s_mat[rep_unit_for_sig, r]
      build_pair_X_batch_run(run_store[[r]], sa_r, sa_r, include_mlag = TRUE)
    })
    XtX_diag_sig <- lapply(seq_len(G_sig), function(a) {
      XtX_aa <- matrix(0.0, B_tot, B_tot)
      for (r in seq_len(n_runs_act)) {
        XtX_aa <- XtX_aa + crossprod(X_diag_cache[[r]][[a]])
      }
      XtX_aa
    })

    E_runs_list <- lapply(run_store, function(rs) rs$E)
    adj_runs_list <- lapply(run_store, function(rs) as.integer(rs$adj_idx1))
    lp_runs_list <- lapply(run_store, function(rs) rs$lag_pairs)
    Xty_diag <- poet_extract_Xty_diag_cpp(
      E_runs_list, X_diag_cache, as.integer(sig_idx),
      adj_runs_list, lp_runs_list, L_max, B_tot
    )
    .medusa_mem_log(
      "POET Stage C diag designs done",
      sprintf("G_sig=%d B_tot=%d elapsed=%.2fs", G_sig, B_tot, proc.time()[3L] - t0_diag_x)
    )

    gamma_obs <- 0.80
    eval_units_gam <- if (length(ltz_units) >= 1L) ltz_units else seq_len(P)
    if (!any_saturated && length(eval_units_gam) >= 1L) {
      keep_gam_dyn <- seq_len(min(M_dyn, 1L + q_cov))
      n_gam_dyn <- length(keep_gam_dyn)
      grid_gam <- seq(0.0, 1.0, by = 0.05)
      prior_wt <- 0.0025 * sum(sig0_sd[eval_units_gam]^4)
      obj_gam <- vapply(grid_gam, function(gm) {
        A_gm <- matrix(0.0, B_tot, L1 + n_gam_dyn)
        A_gm[1:L1, 1:L1] <- diag(L1)
        for (ii in seq_len(n_gam_dyn)) {
          j <- keep_gam_dyn[ii]
          A_gm[L1 + j, L1 + ii] <- 1.0 - gm
          A_gm[L1 + M_dyn + j, L1 + ii] <- gm
        }
        ssr_val <- 0.0
        for (g in eval_units_gam) {
          XtX_gg <- XtX_diag_sig[[sig_idx[g]]]
          XtX_r <- crossprod(A_gm, XtX_gg %*% A_gm)
          act_c <- which(diag(XtX_r) > 1e-8)
          if (length(act_c)) {
            rhs_r <- as.numeric(crossprod(A_gm, Xty_diag[, g]))[act_c]
            b_r <- solve(XtX_r[act_c, act_c, drop = FALSE] + 1e-6 * diag(length(act_c)), rhs_r)
            ssr_val <- ssr_val + sum(rhs_r * b_r)
          }
        }
        ssr_val - prior_wt * ((gm - 0.80)^2)
      }, numeric(1L))
      if (any(is.finite(obj_gam))) {
        gamma_obs <- grid_gam[which.max(ifelse(is.finite(obj_gam), obj_gam, -Inf))[1L]]
      }
    }

    A_tie_full <- matrix(0.0, B_tot, L1 + M_dyn)
    A_tie_full[1:L1, 1:L1] <- diag(L1)
    for (j in seq_len(M_dyn)) {
      gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
      A_tie_full[L1 + j, L1 + j] <- 1.0 - gm_j
      A_tie_full[L1 + M_dyn + j, L1 + j] <- gm_j
    }
    A_tie_1lag <- matrix(0.0, B_tot, 1L + M_dyn)
    A_tie_1lag[1L, 1L] <- 1.0
    for (j in seq_len(M_dyn)) {
      gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
      A_tie_1lag[L1 + j, 1L + j] <- 1.0 - gm_j
      A_tie_1lag[L1 + M_dyn + j, 1L + j] <- gm_j
    }

    Q_port <- numeric(P)
    z_tail_g <- numeric(P)
    w_bart_lf <- numeric(L_max)
    if (L_max >= 2L) {
      idx_tl <- 2:min(6L, L_max)
      w_bart_lf[idx_tl] <- 1.0 - (seq_along(idx_tl) - 1.0) / length(idx_tl)
    } else {
      w_bart_lf[1L] <- 1.0
    }
    sig0_mlag_diag <- numeric(P)
    M_core_port <- min(M_dyn, 1L + q_cov + length(j_rwls))
    A_tie_port <- A_tie_full[, seq_len(L1 + M_core_port), drop = FALSE]
    f_port_all <- do.call(rbind, lapply(run_store, function(rs) {
      cbind(rs$e_task, rs$E_cov_env)[, seq_len(M_core_port), drop = FALSE]
    }))
    f_bar_port <- if (!is.null(f_port_all) && nrow(f_port_all) > 0L && ncol(f_port_all) > 0L) {
      colMeans(f_port_all)
    } else {
      numeric(0L)
    }
    for (g in seq_len(P)) {
      XtX_gg <- XtX_diag_sig[[sig_idx[g]]]
      XtX_tf <- crossprod(A_tie_port, XtX_gg %*% A_tie_port)
      act_f <- which(diag(XtX_tf) > 1e-8)
      b_tf <- numeric(L1 + M_core_port)
      if (length(act_f)) {
        rhs_tf <- as.numeric(crossprod(A_tie_port, Xty_diag[, g]))[act_f]
        b_tf[act_f] <- solve(XtX_tf[act_f, act_f, drop = FALSE] + 1e-6 * diag(length(act_f)), rhs_tf)
      }
      XtX_s <- XtX_gg[1:L1, 1:L1, drop = FALSE]
      gam_u <- solve(XtX_s + 1e-6 * diag(L1), Xty_diag[1:L1, g])
      sig0_mlag_diag[g] <- sqrt(max(gam_u[1L], 0.15 * sig0_sd[g]^2))

      b0_mean <- b_tf[1L] + if (length(f_bar_port) > 0L) sum(f_bar_port * b_tf[L1 + seq_len(M_core_port)]) else 0.0
      s2_cg <- max(b0_mean, 0.15 * sig0_sd[g]^2)
      acf_g_raw <- pmin(0.95, pmax(-0.95, b_tf[2:L1] / s2_cg))
      V_inv_sub <- XtX_s[2:L1, 2:L1, drop = FALSE] - XtX_s[2:L1, 1L, drop = FALSE] %*% solve(XtX_s[1L, 1L, drop = FALSE], XtX_s[1L, 2:L1, drop = FALSE])
      gam_sub <- s2_cg * acf_g_raw
      Q_port[g] <- as.numeric(crossprod(gam_sub, V_inv_sub %*% gam_sub)) / (2.0 * (s2_cg^2))
      V_sub_cov_w <- as.numeric(crossprod(w_bart_lf, solve(V_inv_sub + 1e-6 * diag(L_max), w_bart_lf)))
      z_tail_g[g] <- sum(w_bart_lf * acf_g_raw) / sqrt(max(2.0 * V_sub_cov_w, 1e-12))
    }

    r2_bar <- if (P >= 2L) mean((R_poet^2)[row(R_poet) != col(R_poet)]) else 0.0
    p_eff_port <- P / (1.0 + (P - 1.0) * max(0.0, r2_bar))
    z_omni_glob <- (mean(Q_port) - L_max) / max(sqrt(2.0 * L_max / max(1.0, p_eff_port)), 1e-6)
    z_signed_glob <- sqrt(max(1.0, p_eff_port)) * mean(z_tail_g)
    z_comp_max <- -Inf
    if (length(comp_list) >= 1L) {
      shift_comp_port <- sqrt(max(0.0, 2.0 * log(max(1.0, as.numeric(length(comp_list))))))
      for (Cu_p in comp_list) {
        nCp <- length(Cu_p)
        R_Cp <- R_poet[Cu_p, Cu_p, drop = FALSE]
        r2_Cp <- if (nCp >= 2L) mean((R_Cp^2)[row(R_Cp) != col(R_Cp)]) else 0.0
        p_eff_Cp <- nCp / (1.0 + (nCp - 1.0) * max(0.0, r2_Cp))
        z_Cp_omni <- (mean(Q_port[Cu_p]) - L_max) / max(sqrt(2.0 * L_max / max(1.0, p_eff_Cp)), 1e-6) - shift_comp_port
        z_Cp_signed <- abs(sqrt(max(1.0, p_eff_Cp)) * mean(z_tail_g[Cu_p])) - shift_comp_port
        z_comp_max <- max(z_comp_max, z_Cp_omni - 0.35, z_Cp_signed - 0.45)
      }
    }
    z_port <- max(z_omni_glob, abs(z_signed_glob) - 0.15, z_comp_max)
    w_res_global <- .poet_firm_gate(z_port, lo = 1.55, hi = 2.75)

    use_mlag <- (w_res_global > 1e-6)
    A_tie_use <- if (use_mlag) A_tie_full else A_tie_1lag
    L_act <- if (use_mlag) L1 else 1L
    .medusa_mem_log(
      "POET Stage C mlag/gamma done",
      sprintf("use_mlag=%s w_res=%.3f gamma_obs=%.2f M_dyn=%d", use_mlag, w_res_global, gamma_obs, M_dyn)
    )

    build_exact_sig_pair_uncached <- function(a, b) {
      if (a == b) {
        return(list(
          XtX = XtX_diag_sig[[a]],
          X_runs = lapply(seq_len(n_runs_act), function(r) X_diag_cache[[r]][[a]])
        ))
      }
      ia <- min(a, b); ib <- max(a, b)
      ua <- rep_unit_for_sig[ia]; ub <- rep_unit_for_sig[ib]
      XtX_ab <- matrix(0.0, B_tot, B_tot)
      X_runs <- vector("list", n_runs_act)
      for (r in seq_len(n_runs_act)) {
        rs <- run_store[[r]]; sa <- s_mat[ua, r]; sb <- s_mat[ub, r]
        Xr <- build_pair_X_run(rs, sa, sb, include_mlag = use_mlag)
        X_runs[[r]] <- Xr
        XtX_ab <- XtX_ab + crossprod(Xr)
      }
      list(XtX = XtX_ab, X_runs = X_runs)
    }

    u_off_keys <- if (n_act_off > 0L) {
      sa_v <- pmin(sig_idx[active_off[, 1L]], sig_idx[active_off[, 2L]])
      sb_v <- pmax(sig_idx[active_off[, 1L]], sig_idx[active_off[, 2L]])
      unique(paste0(sa_v[sa_v != sb_v], ":", sb_v[sa_v != sb_v]))
    } else character(0L)
    estimated_savings <- NA_real_
    if (is.null(rep_trigger_pairs)) {
      stopifnot(is.numeric(rep_min_savings_seconds), length(rep_min_savings_seconds) == 1L,
                !is.na(rep_min_savings_seconds), rep_min_savings_seconds >= 0)
      # Allow for local, outlier, and signed/unsigned top-Z non-HAC promotions
      # before clustering (HAC pairs are common to both exact and rep modes).
      cap <- function(x) if (is.null(x) || !is.finite(x)) Inf else max(0, trunc(x))
      top_z <- cap(rep_exact_topz_per_cov)
      signed_z <- if (top_z > 0) max(10, ceiling(top_z / 2)) else 0
      # Top-|Z|, local, and outlier promotions overlap across correlated envelopes
      # and with the 120 common HAC pairs (~0.45 marginal increment per extra envelope).
      eff_cov_mult <- if (M_dyn <= 1L) as.numeric(M_dyn) else 1.0 + 0.45 * (M_dyn - 1.0)
      refit_budget <- 0.75 * (cap(rep_exact_local_max) + cap(rep_exact_outlier_max)) +
        eff_cov_mult * ((1 + as.integer(length(vc_col_idx) > 0L)) * top_z + signed_z)
      estimated_savings <- .poet_rep_savings_seconds(
        run_store, s_mat, sig_idx, active_off, comp_list, rep_max_groups, refit_budget,
        M_dyn, L_max, use_mlag
      )
      dense_rep_mode <- estimated_savings > rep_min_savings_seconds
    } else {
      stopifnot(is.numeric(rep_trigger_pairs), length(rep_trigger_pairs) == 1L,
                !is.na(rep_trigger_pairs))
      dense_rep_mode <- is.finite(rep_trigger_pairs) && length(u_off_keys) > trunc(rep_trigger_pairs)
    }
    X_rep_runs <- NULL
    XtX_rep <- NULL
    Xty_bulk <- NULL
    G_rep <- 0L
    rep_grp <- integer(P)
    rep_u_vec <- integer(0L)
    unit_design_err <- numeric(P)
    outlier_units <- integer(0L)
    rep_max_rel_err <- 0.0
    rep_q95_rel_err <- 0.0
    rep_n_exact_local_tot <- 0L
    rep_n_exact_topz_tot <- 0L
    rep_n_exact_outlier_tot <- 0L
    rep_n_exact_nonhac_tot <- 0L
    rep_n_hac_tot <- 0L
    rep_n_fast_only_tot <- 0L

    if (dense_rep_mode) {
      t0_rep <- proc.time()[3L]
      rep_cl <- .poet_cluster_design_space(
        X_diag_cache = X_diag_cache,
        XtX_diag_sig = XtX_diag_sig,
        A_tie_use = A_tie_use,
        sig_idx = sig_idx,
        rep_unit_for_sig = rep_unit_for_sig,
        max_groups = rep_max_groups,
        design_tol = rep_design_tol
      )
      G_rep <- rep_cl$G_rep
      rep_grp <- rep_cl$rep_grp
      rep_u_vec <- rep_cl$rep_u_vec
      unit_design_err <- rep_cl$unit_design_err
      outlier_units <- rep_cl$outlier_units
      rep_max_rel_err <- rep_cl$max_rel_err
      rep_q95_rel_err <- rep_cl$q95_rel_err

      rep_ka <- unlist(lapply(seq_len(G_rep), function(ka) rep.int(ka, G_rep - ka + 1L)), use.names = FALSE)
      rep_kb <- unlist(lapply(seq_len(G_rep), function(ka) seq.int(ka, G_rep)), use.names = FALSE)
      rep_lin <- (rep_ka - 1L) * G_rep + rep_kb
      X_rep_runs <- lapply(seq_len(n_runs_act), function(r) {
        batch_r <- build_pair_X_batch_run(
          run_store[[r]],
          s_mat[rep_u_vec[rep_ka], r],
          s_mat[rep_u_vec[rep_kb], r],
          include_mlag = use_mlag
        )
        xr_out <- vector("list", G_rep * G_rep)
        xr_out[rep_lin] <- batch_r
        xr_out
      })
      XtX_rep <- vector("list", G_rep * G_rep)
      for (ii_r in seq_along(rep_lin)) {
        idr <- rep_lin[ii_r]
        XtX_ab <- matrix(0.0, B_tot, B_tot)
        for (r in seq_len(n_runs_act)) {
          XtX_ab <- XtX_ab + crossprod(X_rep_runs[[r]][[idr]])
        }
        XtX_rep[[idr]] <- XtX_ab
      }
      E_runs_rep <- lapply(run_store, function(rs) rs$E)
      adj_runs_rep <- lapply(run_store, function(rs) as.integer(rs$adj_idx1))
      lp_runs_rep <- lapply(run_store, function(rs) rs$lag_pairs)
      Xty_bulk <- poet_build_Xty_bulk_cpp(
        E_runs_rep, X_rep_runs, as.integer(rep_grp), Xty_diag,
        adj_runs_rep, lp_runs_rep, G_rep, L_max, B_tot
      )
      E_runs_rep <- NULL
      adj_runs_rep <- NULL
      lp_runs_rep <- NULL
      .medusa_mem_log(
        "POET Stage C rep/Xty_bulk done",
        sprintf(
          "u_off=%d G_rep=%d/%d rep_slots=%d max_err=%.4f n_out=%d elapsed=%.2fs",
          length(u_off_keys), G_rep, G_sig, length(rep_lin),
          rep_max_rel_err, length(outlier_units), proc.time()[3L] - t0_rep
        )
      )
    }

    # Stage D: C++-Accelerated Component-Coherent Gating + Schur-Complement VC Restoration + PSD Cone
    B_dyn_gated <- array(0.0, dim = c(M_dyn, P, P))
    w_ltz_global <- numeric(M_dyn)
    all_f_frames <- do.call(rbind, lapply(run_store, function(rs) cbind(rs$e_task, rs$E_cov_env)))

    sig0_use <- if (use_mlag) {
      sqrt((1.0 - w_res_global) * (sig0_sd^2) + w_res_global * (sig0_mlag_diag^2))
    } else {
      sig0_sd
    }
    Gamma_cond_diag <- matrix(0.0, L_act, P)
    for (g in seq_len(P)) {
      Gamma_cond_diag[1L, g] <- sig0_use[g]^2
      if (use_mlag) {
        XtX_s <- XtX_diag_sig[[sig_idx[g]]][1:L1, 1:L1, drop = FALSE]
        gam_u <- solve(XtX_s + 1e-6 * diag(L1), Xty_diag[1:L1, g])
        Gamma_cond_diag[, g] <- gam_u
        Gamma_cond_diag[1L, g] <- sig0_use[g]^2
      }
    }
    Delta0_1lag_all <- matrix(0.0, P, P)
    op_fac_runs_list <- lapply(run_store, function(rs) rs$op_fac_strata)
    fp_runs_list <- lapply(run_store, get_run_pair_f)
    f_inn_runs_list <- lapply(fp_runs_list, `[[`, "f_inn")
    f_obs_runs_list <- lapply(fp_runs_list, `[[`, "f_obs")
    fp_runs_list <- NULL

    for (C_idx in seq_along(comp_list)) {
      C_u <- comp_list[[C_idx]]
      nC <- length(C_u)
      R_C <- R_poet[C_u, C_u, drop = FALSE]
      supp_C <- abs(R_C) > r_supp_tol
      Sig0_C_base <- R_C * outer(sig0_use[C_u], sig0_use[C_u])

      off_pairs_C <- which(row(R_C) < col(R_C) & supp_C, arr.ind = TRUE)
      hac_mask_C <- matrix(FALSE, nC, nC)
      diag(hac_mask_C) <- TRUE
      if (nrow(off_pairs_C) <= 120L) {
        hac_mask_C[supp_C] <- TRUE
      } else {
        r_vals_off <- abs(R_C[off_pairs_C])
        keep_top <- utils::head(order(r_vals_off, decreasing = TRUE), 120L)
        for (kk in keep_top) {
          ia_k <- off_pairs_C[kk, 1L]; ib_k <- off_pairs_C[kk, 2L]
          hac_mask_C[ia_k, ib_k] <- hac_mask_C[ib_k, ia_k] <- TRUE
        }
      }

      M_core_c <- min(M_dyn, 1L + q_cov + length(j_rwls))
      n_vc_c <- length(vc_col_idx)
      B_raw_C <- array(0.0, dim = c(M_dyn, nC, nC))
      Z_C <- array(0.0, dim = c(M_dyn, nC, nC))
      Z_core_al_C <- array(0.0, dim = c(M_core_c, nC, nC))
      R_cv_C <- if (n_vc_c >= 1L) array(0.0, dim = c(M_core_c, n_vc_c, nC, nC)) else NULL
      R_sd_C <- array(0.0, dim = c(L_act, M_dyn, nC, nC))
      gam_unc_C <- array(0.0, dim = c(L_act, nC, nC))

      # 1. Fit diagonal pairs in C_u (all <= 512 reuse X_diag_cache) and compute vif_hac_diag
      diag_slot_map <- new.env(parent = emptyenv())
      diag_XtX_list <- list()
      diag_X_runs_list <- list()
      get_diag_slot_id <- function(a_sig) {
        k_str <- as.character(a_sig)
        if (exists(k_str, envir = diag_slot_map, inherits = FALSE)) {
          return(get(k_str, envir = diag_slot_map, inherits = FALSE))
        }
        sid <- length(diag_XtX_list) + 1L
        diag_XtX_list[[sid]] <<- XtX_diag_sig[[a_sig]]
        diag_X_runs_list[[sid]] <<- lapply(seq_len(n_runs_act), function(r) X_diag_cache[[r]][[a_sig]])
        assign(k_str, sid, envir = diag_slot_map)
        sid
      }
      diag_slot <- vapply(seq_len(nC), function(ia) get_diag_slot_id(sig_idx[C_u[ia]]), integer(1L))
      diag_fit <- poet_fit_pair_batch_cpp(
        E_runs_list, adj_runs_list, lp_runs_list,
        diag_XtX_list, diag_X_runs_list, A_tie_use,
        L_max, L_act, M_dyn, M_core_c, as.integer(vc_col_idx),
        sig0_sd, R_poet,
        as.integer(C_u), as.integer(C_u), as.integer(diag_slot),
        rep(TRUE, nC), rep(TRUE, nC), Xty_diag[, C_u, drop = FALSE]
      )
      diag_XtX_list <- NULL
      diag_X_runs_list <- NULL

      vif_hac_diag <- rep(1.25, M_dyn)
      diag_ratios <- matrix(NA_real_, nC, M_dyn)
      for (ia in seq_len(nC)) {
        B_raw_C[, ia, ia] <- diag_fit$b_dyn[, ia]
        R_sd_C[, , ia, ia] <- matrix(diag_fit$R_sd_flat[, ia], nrow = L_act, ncol = M_dyn)
        if (n_vc_c >= 1L) R_cv_C[, , ia, ia] <- matrix(diag_fit$R_cv_flat[, ia], nrow = M_core_c, ncol = n_vc_c)
        gam_unc_C[, ia, ia] <- diag_fit$gam_unc[, ia]
        for (j in seq_len(M_dyn)) {
          vj <- diag_fit$v_dyn[j, ia]
          vg0 <- diag_fit$v_gauss[j, ia]
          Z_C[j, ia, ia] <- if (is.finite(vj) && vj > 1e-16) diag_fit$b_dyn[j, ia] / sqrt(vj) else 0.0
          if (is.finite(vj) && is.finite(vg0) && vg0 > 1e-16) diag_ratios[ia, j] <- vj / vg0
        }
        if (n_vc_c >= 1L) {
          for (jc0 in seq_len(M_core_c)) {
            va0 <- diag_fit$v_core_alone[jc0, ia]
            Z_core_al_C[jc0, ia, ia] <- if (is.finite(va0) && va0 > 1e-16) diag_fit$b_core_alone[jc0, ia] / sqrt(va0) else Z_C[jc0, ia, ia]
          }
        }
      }
      for (j in seq_len(M_dyn)) {
        ok_r <- is.finite(diag_ratios[, j]) & diag_ratios[, j] > 0
        if (any(ok_r)) vif_hac_diag[j] <- max(1.0, stats::median(diag_ratios[ok_r, j]))
      }
      if (nC >= 16L || C_idx == 1L) {
        .medusa_mem_log(
          "POET Stage D diag fit done",
          sprintf("comp=%d/%d nC=%d n_off=%d", C_idx, length(comp_list), nC, nrow(off_pairs_C))
        )
      }

      # 2. Fit active off-diagonal pairs:
      #    - Non-dense mode: 100% exact on every active pair.
      #    - Dense rep mode (two passes): Pass 1 screens all non-HAC pairs in vectorized C++
      #      using self-design medoids; Pass 2 promotes to 100% exact: all <= 120 HAC pairs,
      #      top |S_local| pairs, top |Z| gate-driving pairs per dynamic covariate, and outlier-parcel pairs.
      n_off_act <- nrow(off_pairs_C)
      if (n_off_act > 0L) {
        ia_off_all <- off_pairs_C[, 1L]
        ib_off_all <- off_pairs_C[, 2L]
        g_off_all <- C_u[ia_off_all]
        h_off_all <- C_u[ib_off_all]
        sa_off_all <- pmin(sig_idx[g_off_all], sig_idx[h_off_all])
        sb_off_all <- pmax(sig_idx[g_off_all], sig_idx[h_off_all])
        hac_off_all <- hac_mask_C[off_pairs_C]

        nC2 <- nC * nC
        dim(B_raw_C) <- c(M_dyn, nC2)
        dim(R_sd_C) <- c(L_act * M_dyn, nC2)
        if (n_vc_c >= 1L) dim(R_cv_C) <- c(M_core_c * n_vc_c, nC2)
        dim(gam_unc_C) <- c(L_act, nC2)
        dim(Z_C) <- c(M_dyn, nC2)
        dim(Z_core_al_C) <- c(M_core_c, nC2)

        scatter_off_fit <- function(kk_sub, off_fit) {
          nb_s <- length(kk_sub)
          ia_s <- ia_off_all[kk_sub]; ib_s <- ib_off_all[kk_sub]
          use_h_s <- hac_off_all[kk_sub]
          lin_ab <- ia_s + (ib_s - 1L) * nC
          lin_ba <- ib_s + (ia_s - 1L) * nC

          B_raw_C[, lin_ab] <<- off_fit$b_dyn
          B_raw_C[, lin_ba] <<- off_fit$b_dyn
          R_sd_C[, lin_ab] <<- off_fit$R_sd_flat
          R_sd_C[, lin_ba] <<- off_fit$R_sd_flat
          if (n_vc_c >= 1L) {
            R_cv_C[, lin_ab] <<- off_fit$R_cv_flat
            R_cv_C[, lin_ba] <<- off_fit$R_cv_flat
          }
          gam_unc_C[, lin_ab] <<- off_fit$gam_unc
          gam_unc_C[, lin_ba] <<- off_fit$gam_unc

          vif_m <- matrix(1.0, nrow = M_dyn, ncol = nb_s)
          if (any(!use_h_s)) vif_m[, !use_h_s] <- vif_hac_diag
          v_eff <- off_fit$v_dyn * vif_m
          ok_v <- is.finite(v_eff) & (v_eff > 1e-16)
          Z_sub <- matrix(0.0, nrow = M_dyn, ncol = nb_s)
          Z_sub[ok_v] <- off_fit$b_dyn[ok_v] / sqrt(v_eff[ok_v])
          Z_C[, lin_ab] <<- Z_sub
          Z_C[, lin_ba] <<- Z_sub

          if (n_vc_c >= 1L) {
            vif_c <- matrix(1.0, nrow = M_core_c, ncol = nb_s)
            if (any(!use_h_s)) vif_c[, !use_h_s] <- vif_hac_diag[seq_len(M_core_c)]
            va_eff <- off_fit$v_core_alone * vif_c
            ok_va <- is.finite(va_eff) & (va_eff > 1e-16)
            Za_sub <- Z_sub[seq_len(M_core_c), , drop = FALSE]
            Za_sub[ok_va] <- off_fit$b_core_alone[ok_va] / sqrt(va_eff[ok_va])
            Z_core_al_C[, lin_ab] <<- Za_sub
            Z_core_al_C[, lin_ba] <<- Za_sub
          }
        }

        if (!dense_rep_mode) {
          exact_off_all <- rep(TRUE, n_off_act)
        } else {
          # Pass 1: Fast vectorized rep-mode screen on all non-HAC off-diagonal pairs
          fast_screen_kk <- which(!hac_off_all)
          if (length(fast_screen_kk) > 0L) {
            t0_fast <- proc.time()[3L]
            rep_slot_lut <- integer(G_rep * G_rep)
            fast_XtX_list <- list()
            for (ka in seq_len(G_rep)) {
              for (kb in seq.int(ka, G_rep)) {
                idr <- (ka - 1L) * G_rep + kb
                sid <- length(fast_XtX_list) + 1L
                fast_XtX_list[[sid]] <- XtX_rep[[idr]]
                rep_slot_lut[idr] <- sid
              }
            }
            fast_X_empty <- vector("list", length(fast_XtX_list))
            ka_f <- pmin(rep_grp[g_off_all[fast_screen_kk]], rep_grp[h_off_all[fast_screen_kk]])
            kb_f <- pmax(rep_grp[g_off_all[fast_screen_kk]], rep_grp[h_off_all[fast_screen_kk]])
            slot_f_all <- rep_slot_lut[(ka_f - 1L) * G_rep + kb_f]
            dim(Xty_bulk) <- c(B_tot, P * P)
            fast_chunk_sz <- 4096L
            n_f_ch <- as.integer(ceiling(length(fast_screen_kk) / fast_chunk_sz))
            for (fc_i in seq_len(n_f_ch)) {
              f_span <- seq.int((fc_i - 1L) * fast_chunk_sz + 1L, min(length(fast_screen_kk), fc_i * fast_chunk_sz))
              kk_f <- fast_screen_kk[f_span]
              gf <- g_off_all[kk_f]; hf <- h_off_all[kk_f]
              rhs_f <- Xty_bulk[, gf + (hf - 1L) * P, drop = FALSE]
              fit_f <- poet_fit_pair_batch_cpp(
                E_runs_list, adj_runs_list, lp_runs_list,
                fast_XtX_list, fast_X_empty, A_tie_use,
                L_max, L_act, M_dyn, M_core_c, as.integer(vc_col_idx),
                sig0_sd, R_poet,
                as.integer(gf), as.integer(hf), as.integer(slot_f_all[f_span]),
                rep(FALSE, length(kk_f)), rep(TRUE, length(kk_f)), rhs_f
              )
              scatter_off_fit(kk_f, fit_f)
            }
            dim(Xty_bulk) <- c(B_tot, P, P)
            if (nC >= 16L || C_idx == 1L) {
              .medusa_mem_log(
                "POET Stage D fast_rep fit done",
                sprintf("comp=%d n_fast=%d elapsed=%.2fs", C_idx, length(fast_screen_kk), proc.time()[3L] - t0_fast)
              )
            }
          }

          # Pass-2 exact promotion set:
          # (a) All <= 120 HAC pairs
          exact_off_all <- hac_off_all

          # (b) Top rep_exact_local_max strongest |S_local| > 1e-5 pairs
          s_loc_abs <- abs(poet_fit$S_local[cbind(g_off_all, h_off_all)])
          s_nz <- which(s_loc_abs > 1e-5)
          if (length(s_nz) > 0L) {
            n_loc_cap <- if (is.null(rep_exact_local_max) || !is.finite(rep_exact_local_max)) {
              length(s_nz)
            } else {
              max(0L, as.integer(rep_exact_local_max))
            }
            if (n_loc_cap > 0L) {
              keep_loc <- if (length(s_nz) > n_loc_cap) {
                s_nz[utils::head(order(s_loc_abs[s_nz], decreasing = TRUE), n_loc_cap)]
              } else {
                s_nz
              }
              exact_off_all[keep_loc] <- TRUE
              rep_n_exact_local_tot <- rep_n_exact_local_tot + length(keep_loc)
            }
          }

          # (c) Top |Z| (and signed R*Z) gate-driving pairs among |R_C| >= 0.10 per dynamic covariate
          r_off_vec <- R_C[off_pairs_C]
          cand_gate_kk <- which(abs(r_off_vec) >= 0.10 & !hac_off_all)
          n_topz_cap <- if (is.null(rep_exact_topz_per_cov) || !is.finite(rep_exact_topz_per_cov)) {
            length(cand_gate_kk)
          } else {
            max(0L, as.integer(rep_exact_topz_per_cov))
          }
          if (length(cand_gate_kk) > 0L && n_topz_cap > 0L && M_dyn > 0L) {
            lin_cand <- ia_off_all[cand_gate_kk] + (ib_off_all[cand_gate_kk] - 1L) * nC
            r_sgn_cand <- sign(r_off_vec[cand_gate_kk])
            topz_union <- integer(0L)
            k_abs <- min(length(cand_gate_kk), n_topz_cap)
            k_pos <- min(length(cand_gate_kk), max(10L, as.integer(ceiling(n_topz_cap / 2.0))))
            for (j in seq_len(M_dyn)) {
              zj_c <- Z_C[j, lin_cand]
              zj_abs <- ifelse(is.finite(zj_c), abs(zj_c), -Inf)
              topz_union <- c(topz_union, cand_gate_kk[order(zj_abs, decreasing = TRUE)[seq_len(k_abs)]])
              if (j == 1L || j %in% vc_pos_idx) {
                zj_pos <- ifelse(is.finite(zj_c), r_sgn_cand * zj_c, -Inf)
                topz_union <- c(topz_union, cand_gate_kk[order(zj_pos, decreasing = TRUE)[seq_len(k_pos)]])
              }
            }
            if (n_vc_c >= 1L && M_core_c >= 1L) {
              for (jc0 in seq_len(M_core_c)) {
                zja_c <- Z_core_al_C[jc0, lin_cand]
                zja_abs <- ifelse(is.finite(zja_c), abs(zja_c), -Inf)
                topz_union <- c(topz_union, cand_gate_kk[order(zja_abs, decreasing = TRUE)[seq_len(k_pos)]])
              }
            }
            topz_new <- setdiff(unique(topz_union), which(exact_off_all))
            if (length(topz_new) > 0L) {
              exact_off_all[topz_new] <- TRUE
              rep_n_exact_topz_tot <- rep_n_exact_topz_tot + length(topz_new)
            }
          }

          # (d) Outlier-parcel pairs exceeding rep_design_tol (prioritized by error * (|R| + 0.1))
          n_out_cap <- if (is.null(rep_exact_outlier_max) || !is.finite(rep_exact_outlier_max)) {
            n_off_act
          } else {
            max(0L, as.integer(rep_exact_outlier_max))
          }
          if (length(outlier_units) > 0L && n_out_cap > 0L) {
            pair_err <- pmax(unit_design_err[g_off_all], unit_design_err[h_off_all])
            out_cand <- which(pair_err > rep_design_tol & !exact_off_all)
            if (length(out_cand) > 0L) {
              keep_out <- if (length(out_cand) > n_out_cap) {
                prio <- pair_err[out_cand] * (abs(r_off_vec[out_cand]) + 0.1)
                out_cand[utils::head(order(prio, decreasing = TRUE), n_out_cap)]
              } else {
                out_cand
              }
              exact_off_all[keep_out] <- TRUE
              rep_n_exact_outlier_tot <- rep_n_exact_outlier_tot + length(keep_out)
            }
          }
          rep_n_fast_only_tot <- rep_n_fast_only_tot + sum(!exact_off_all & !hac_off_all)
        }

        exact_nonhac_kk <- which(exact_off_all & !hac_off_all)
        rep_n_exact_nonhac_tot <- rep_n_exact_nonhac_tot + length(exact_nonhac_kk)
        if (length(exact_nonhac_kk) > 0L) {
          t0_en <- proc.time()[3L]
          sa_en <- sa_off_all[exact_nonhac_kk]
          sb_en <- sb_off_all[exact_nonhac_kk]
          en_keys <- paste0(sa_en, ":", sb_en)
          u_en_keys <- unique(en_keys)
          en_slot <- match(en_keys, u_en_keys)
          first_en <- match(u_en_keys, en_keys)
          ua_slots <- rep_unit_for_sig[sa_en[first_en]]
          ub_slots <- rep_unit_for_sig[sb_en[first_en]]
          slot_sa_runs <- matrix(s_mat[ua_slots, , drop = FALSE], nrow = length(u_en_keys), ncol = n_runs_act)
          slot_sb_runs <- matrix(s_mat[ub_slots, , drop = FALSE], nrow = length(u_en_keys), ncol = n_runs_act)
          if (nC >= 16L || C_idx == 1L) {
            .medusa_mem_log(
              "POET Stage D exact_nonhac start",
              sprintf(
                "comp=%d n_exact=%d n_slots=%d use_mlag=%s has_wb=%s",
                C_idx, length(exact_nonhac_kk), length(u_en_keys), use_mlag, any_wb_stage_a
              )
            )
          }
          fit_en <- poet_fit_exact_nonhac_cpp(
            op_fac_runs_list, E_runs_list, adj_runs_list, lp_runs_list,
            f_inn_runs_list, f_obs_runs_list,
            slot_sa_runs, slot_sb_runs, as.integer(en_slot),
            A_tie_use, L_max, L_act, M_dyn, M_core_c, as.integer(vc_col_idx),
            sig0_sd, R_poet,
            as.integer(g_off_all[exact_nonhac_kk]), as.integer(h_off_all[exact_nonhac_kk]),
            use_mlag
          )
          scatter_off_fit(exact_nonhac_kk, fit_en)
          fit_en <- NULL
          if (nC >= 16L || C_idx == 1L) {
            .medusa_mem_log(
              "POET Stage D exact_nonhac done",
              sprintf(
                "comp=%d n_exact=%d n_slots=%d elapsed=%.2fs",
                C_idx, length(exact_nonhac_kk), length(u_en_keys), proc.time()[3L] - t0_en
              )
            )
          }
        }

        hac_kk <- which(hac_off_all)
        rep_n_hac_tot <- rep_n_hac_tot + length(hac_kk)
        if (length(hac_kk) > 0L) {
          t0_hac <- proc.time()[3L]
          nb_h <- length(hac_kk)
          ch_slot_map <- new.env(parent = emptyenv())
          ch_XtX_list <- list()
          ch_X_runs_list <- list()
          get_ch_slot_id <- function(key_str, sp_info) {
            if (exists(key_str, envir = ch_slot_map, inherits = FALSE)) {
              return(get(key_str, envir = ch_slot_map, inherits = FALSE))
            }
            sid <- length(ch_XtX_list) + 1L
            ch_XtX_list[[sid]] <<- sp_info$XtX
            ch_X_runs_list[[sid]] <<- sp_info$X_runs
            assign(key_str, sid, envir = ch_slot_map)
            sid
          }

          # Batch-build any unique exact off-diagonal (sa < sb) designs among the <= 120 HAC pairs
          ex_hac_sub <- which(exact_off_all[hac_kk] & (sa_off_all[hac_kk] != sb_off_all[hac_kk]))
          if (length(ex_hac_sub) > 0L) {
            kk_eh <- hac_kk[ex_hac_sub]
            eh_keys <- paste0("e:", sa_off_all[kk_eh], ":", sb_off_all[kk_eh])
            u_eh_keys <- unique(eh_keys)
            first_eh <- kk_eh[match(u_eh_keys, eh_keys)]
            ua_eh <- rep_unit_for_sig[sa_off_all[first_eh]]
            ub_eh <- rep_unit_for_sig[sb_off_all[first_eh]]
            eh_X_by_run <- lapply(seq_len(n_runs_act), function(r) {
              build_pair_X_batch_run(run_store[[r]], s_mat[ua_eh, r], s_mat[ub_eh, r], include_mlag = use_mlag)
            })
            for (ii_eh in seq_along(u_eh_keys)) {
              xr_list <- lapply(seq_len(n_runs_act), function(r) eh_X_by_run[[r]][[ii_eh]])
              xtx_eh <- matrix(0.0, B_tot, B_tot)
              for (r in seq_len(n_runs_act)) xtx_eh <- xtx_eh + crossprod(xr_list[[r]])
              get_ch_slot_id(u_eh_keys[ii_eh], list(XtX = xtx_eh, X_runs = xr_list))
            }
            eh_X_by_run <- NULL
          }

          ch_g <- g_off_all[hac_kk]
          ch_h <- h_off_all[hac_kk]
          ch_slot <- integer(nb_h)
          ch_has_rhs <- logical(nb_h)
          ch_rhs_over <- matrix(0.0, B_tot, nb_h)

          for (pp in seq_len(nb_h)) {
            kk <- hac_kk[pp]
            g <- ch_g[pp]; h <- ch_h[pp]
            if (exact_off_all[kk]) {
              sa_i <- sa_off_all[kk]; sb_i <- sb_off_all[kk]
              k_eh <- paste0("e:", sa_i, ":", sb_i)
              if (exists(k_eh, envir = ch_slot_map, inherits = FALSE)) {
                ch_slot[pp] <- get(k_eh, envir = ch_slot_map, inherits = FALSE)
              } else {
                ch_slot[pp] <- get_ch_slot_id(k_eh, build_exact_sig_pair_uncached(sa_i, sb_i))
              }
              ch_has_rhs[pp] <- FALSE
            } else {
              ka <- min(rep_grp[g], rep_grp[h]); kb <- max(rep_grp[g], rep_grp[h])
              id_rep <- (ka - 1L) * G_rep + kb
              k_rp <- paste0("r:", id_rep)
              if (exists(k_rp, envir = ch_slot_map, inherits = FALSE)) {
                ch_slot[pp] <- get(k_rp, envir = ch_slot_map, inherits = FALSE)
              } else {
                ch_slot[pp] <- get_ch_slot_id(k_rp, list(
                  XtX = XtX_rep[[id_rep]],
                  X_runs = lapply(seq_len(n_runs_act), function(r) X_rep_runs[[r]][[id_rep]])
                ))
              }
              ch_has_rhs[pp] <- TRUE
              ch_rhs_over[, pp] <- Xty_bulk[, g, h]
            }
          }

          off_fit <- poet_fit_pair_batch_cpp(
            E_runs_list, adj_runs_list, lp_runs_list,
            ch_XtX_list, ch_X_runs_list, A_tie_use,
            L_max, L_act, M_dyn, M_core_c, as.integer(vc_col_idx),
            sig0_sd, R_poet,
            as.integer(ch_g), as.integer(ch_h), as.integer(ch_slot),
            rep(TRUE, nb_h), ch_has_rhs, ch_rhs_over
          )
          scatter_off_fit(hac_kk, off_fit)
          if (nC >= 16L || C_idx == 1L) {
            .medusa_mem_log(
              "POET Stage D HAC fit done",
              sprintf("comp=%d n_hac=%d elapsed=%.2fs", C_idx, nb_h, proc.time()[3L] - t0_hac)
            )
          }
        }

        dim(B_raw_C) <- c(M_dyn, nC, nC)
        dim(R_sd_C) <- c(L_act, M_dyn, nC, nC)
        if (n_vc_c >= 1L) dim(R_cv_C) <- c(M_core_c, n_vc_c, nC, nC)
        dim(gam_unc_C) <- c(L_act, nC, nC)
        dim(Z_C) <- c(M_dyn, nC, nC)
        dim(Z_core_al_C) <- c(M_core_c, nC, nC)
      }

      off_cand_mask <- (row(R_C) < col(R_C)) & (abs(R_C) >= 0.10)
      n_cand_off <- sum(off_cand_mask)
      r_eff_C <- max(2.0, (sum(diag(R_C))^2) / max(sum(R_C^2), 1e-8))
      m_eff_off <- max(1.0, min(as.numeric(max(1L, n_cand_off)), 0.5 * r_eff_C * (r_eff_C - 1.0)))
      shift_mult <- 2.0 * log(m_eff_off)

      B_gated_C <- vector("list", M_dyn)
      if (!any_saturated) {
        w_vc_max_C <- 0.0
        if (n_vc_c >= 1L) {
          k_vc_mult <- max(1.0, as.numeric(n_vc_c))
          shift_vc <- 2.0 * log(k_vc_mult)
          for (j in vc_col_idx) {
            Bj_sym <- 0.5 * (B_raw_C[j, , ] + t(B_raw_C[j, , ]))
            is_pos_j <- j %in% vc_pos_idx
            sh_j <- shift_mult + shift_vc
            if (is_pos_j) {
              egj <- eigen(Bj_sym, symmetric = TRUE)
              Bj_psd <- egj$vectors %*% (pmax(egj$values, 0.0) * t(egj$vectors))
              Bj_psd[!supp_C] <- 0.0
              zj_diag_pos <- pmax(0.0, diag(Z_C[j, , ]))
              w_ltz_j <- .ltz_from_cor_quad(zj_diag_pos, R_C, p_lo = 0.12 / k_vc_mult, p_hi = 0.004 / k_vc_mult)
              zj_off_pos <- if (n_cand_off > 0L) max(0.0, max((sign(R_C) * Z_C[j, , ])[off_cand_mask])) else 0.0
              w_j <- max(w_ltz_j, .poet_firm_gate(zj_off_pos^2, lo = 2.2 + sh_j, hi = 5.8 + sh_j))
              w_ltz_global[j] <- max(w_ltz_global[j], w_j)
              w_vc_max_C <- max(w_vc_max_C, w_j)
              B_gated_C[[j]] <- w_j * Bj_psd
            } else {
              Bj_sym[!supp_C] <- 0.0
              zj_diag <- diag(Z_C[j, , ])
              w_ltz_j <- .ltz_from_cor_quad(zj_diag, R_C, p_lo = 0.08 / k_vc_mult, p_hi = 0.002 / k_vc_mult)
              z2_off_max <- if (n_cand_off > 0L) max(0.0, max((Z_C[j, , ]^2)[off_cand_mask])) else 0.0
              w_j <- max(w_ltz_j, .poet_firm_gate(z2_off_max, lo = 2.6 + sh_j, hi = 6.2 + sh_j))
              w_ltz_global[j] <- max(w_ltz_global[j], w_j)
              w_vc_max_C <- max(w_vc_max_C, w_j)
              B_gated_C[[j]] <- w_j * Bj_sym
            }
          }
          if (!is.null(R_cv_C)) {
            supp_lin <- which(as.logical(supp_C))
            if (length(supp_lin) > 0L) {
              dim(B_raw_C) <- c(M_dyn, nC * nC)
              dim(Z_C) <- c(M_dyn, nC * nC)
              dim(Z_core_al_C) <- c(M_core_c, nC * nC)
              dim(R_cv_C) <- c(M_core_c * n_vc_c, nC * nC)
              B_core_upd <- B_raw_C[seq_len(M_core_c), supp_lin, drop = FALSE]
              for (jc in seq_len(n_vc_c)) {
                jv <- vc_col_idx[jc]
                diff_jv <- B_raw_C[jv, supp_lin] - as.numeric(B_gated_C[[jv]])[supp_lin]
                rows_jc <- seq.int((jc - 1L) * M_core_c + 1L, jc * M_core_c)
                B_core_upd <- B_core_upd + sweep(R_cv_C[rows_jc, supp_lin, drop = FALSE], 2L, diff_jv, "*")
              }
              B_raw_C[seq_len(M_core_c), supp_lin] <- B_core_upd
              Z_C[seq_len(M_core_c), supp_lin] <- (1.0 - w_vc_max_C) * Z_core_al_C[, supp_lin, drop = FALSE] +
                w_vc_max_C * Z_C[seq_len(M_core_c), supp_lin, drop = FALSE]
              dim(B_raw_C) <- c(M_dyn, nC, nC)
              dim(Z_C) <- c(M_dyn, nC, nC)
              dim(Z_core_al_C) <- c(M_core_c, nC, nC)
              dim(R_cv_C) <- c(M_core_c, n_vc_c, nC, nC)
            }
          }
        }

        B1_sym <- 0.5 * (B_raw_C[1L, , ] + t(B_raw_C[1L, , ]))
        eg1 <- eigen(B1_sym, symmetric = TRUE)
        B1_psd <- eg1$vectors %*% (pmax(eg1$values, 0.0) * t(eg1$vectors))
        B1_psd[!supp_C] <- 0.0
        z1_diag_pos <- pmax(0.0, diag(Z_C[1L, , ]))
        w_ltz_1 <- .ltz_from_cor_quad(z1_diag_pos, R_C, p_lo = 0.25, p_hi = 0.01)
        z1_off_pos <- if (n_cand_off > 0L) max(0.0, max((sign(R_C) * Z_C[1L, , ])[off_cand_mask])) else 0.0
        w_1 <- max(w_ltz_1, .poet_firm_gate(z1_off_pos^2, lo = 1.6 + shift_mult, hi = 5.0 + shift_mult))
        w_ltz_global[1L] <- max(w_ltz_global[1L], w_1)
        B_gated_C[[1L]] <- w_1 * B1_psd

        core_extra <- setdiff(seq_len(M_dyn), c(1L, vc_col_idx))
        if (length(core_extra) >= 1L) {
          for (j in core_extra) {
            Bj_sym <- 0.5 * (B_raw_C[j, , ] + t(B_raw_C[j, , ]))
            if (j %in% vc_pos_idx) {
              egj <- eigen(Bj_sym, symmetric = TRUE)
              Bj_psd <- egj$vectors %*% (pmax(egj$values, 0.0) * t(egj$vectors))
              Bj_psd[!supp_C] <- 0.0
              zj_diag_pos <- pmax(0.0, diag(Z_C[j, , ]))
              w_ltz_j <- .ltz_from_cor_quad(zj_diag_pos, R_C, p_lo = 0.12, p_hi = 0.004)
              zj_off_pos <- if (n_cand_off > 0L) max(0.0, max((sign(R_C) * Z_C[j, , ])[off_cand_mask])) else 0.0
              w_j <- max(w_ltz_j, .poet_firm_gate(zj_off_pos^2, lo = 2.2 + shift_mult, hi = 5.8 + shift_mult))
              w_ltz_global[j] <- max(w_ltz_global[j], w_j)
              B_gated_C[[j]] <- w_j * Bj_psd
            } else {
              Bj_sym[!supp_C] <- 0.0
              zj_diag <- diag(Z_C[j, , ])
              w_ltz_j <- .ltz_from_cor_quad(zj_diag, R_C, p_lo = 0.20, p_hi = 0.005)
              z2_off_max <- if (n_cand_off > 0L) max(0.0, max((Z_C[j, , ]^2)[off_cand_mask])) else 0.0
              w_j <- max(w_ltz_j, .poet_firm_gate(z2_off_max, lo = 1.8 + shift_mult, hi = 5.5 + shift_mult))
              w_ltz_global[j] <- max(w_ltz_global[j], w_j)
              B_gated_C[[j]] <- w_j * Bj_sym
            }
          }
        }
      } else {
        for (j in seq_len(M_dyn)) B_gated_C[[j]] <- matrix(0.0, nC, nC)
      }

      j_zero_anc <- union(j_rwls, vc_pos_idx)
      Delta0_za <- matrix(0.0, nC, nC)
      Delta0_oth <- matrix(0.0, nC, nC)
      for (j in seq_len(M_dyn)) {
        if (j %in% j_zero_anc) {
          Delta0_za <- Delta0_za - matrix(R_sd_C[1L, j, , ], nC, nC) * B_gated_C[[j]]
        } else {
          Delta0_oth <- Delta0_oth - matrix(R_sd_C[1L, j, , ], nC, nC) * B_gated_C[[j]]
        }
      }
      Delta0_za <- 0.5 * (Delta0_za + t(Delta0_za)); Delta0_za[!supp_C] <- 0.0
      Delta0_oth <- 0.5 * (Delta0_oth + t(Delta0_oth)); Delta0_oth[!supp_C] <- 0.0
      Delta0_C <- Delta0_za + Delta0_oth

      if (nrow(all_f_frames) > 0L) {
        Sig0_rob_C <- R_C * outer(sig0_rob[C_u], sig0_rob[C_u])
        eg0 <- eigen(0.5 * (Sig0_rob_C + t(Sig0_rob_C)), symmetric = TRUE)
        S0_isqrt <- eg0$vectors %*% ((1.0 / sqrt(pmax(eg0$values, 1e-10))) * t(eg0$vectors))
        S0_sqrt <- eg0$vectors %*% (sqrt(pmax(eg0$values, 1e-10)) * t(eg0$vectors))
        Base_s <- S0_isqrt %*% Sig0_C_base %*% S0_isqrt
        if (length(j_zero_anc) >= 1L && any(abs(Delta0_za) > 1e-12)) {
          M_za <- 0.5 * ((Base_s + S0_isqrt %*% Delta0_za %*% S0_isqrt) + t(Base_s + S0_isqrt %*% Delta0_za %*% S0_isqrt))
          eg_za <- eigen(M_za, symmetric = TRUE)
          min_base_ev <- min(0.92, min(eigen(0.5 * (Base_s + t(Base_s)), symmetric = TRUE, only.values = TRUE)$values))
          if (min(eg_za$values) < min_base_ev) {
            M_za_cl <- eg_za$vectors %*% (pmax(eg_za$values, min_base_ev) * t(eg_za$vectors))
            Delta0_za <- 0.5 * (((S0_sqrt %*% M_za_cl %*% S0_sqrt) - Sig0_C_base) + t((S0_sqrt %*% M_za_cl %*% S0_sqrt) - Sig0_C_base))
            Delta0_za[!supp_C] <- 0.0
          }
        }
        Delta0_C <- Delta0_za + Delta0_oth
        H_head <- 0.5 * (Base_s + t(Base_s)) - 0.35 * diag(nC)
        h_min_head <- max(0.10, min(eigen(H_head, symmetric = TRUE, only.values = TRUE)$values))
        D0_s <- S0_isqrt %*% Delta0_C %*% S0_isqrt
        Dk_s <- lapply(seq_len(M_dyn), function(j) S0_isqrt %*% B_gated_C[[j]] %*% S0_isqrt)
        if (nC == 2L) {
          a_h <- rep(H_head[1L, 1L] + D0_s[1L, 1L], nrow(all_f_frames))
          d_h <- rep(H_head[2L, 2L] + D0_s[2L, 2L], nrow(all_f_frames))
          b_h <- rep(H_head[1L, 2L] + D0_s[1L, 2L], nrow(all_f_frames))
          a_v <- rep(D0_s[1L, 1L], nrow(all_f_frames))
          d_v <- rep(D0_s[2L, 2L], nrow(all_f_frames))
          b_v <- rep(D0_s[1L, 2L], nrow(all_f_frames))
          for (j in seq_len(M_dyn)) {
            fj <- all_f_frames[, j]; Mj <- Dk_s[[j]]
            a_h <- a_h + fj * Mj[1L, 1L]; d_h <- d_h + fj * Mj[2L, 2L]; b_h <- b_h + fj * Mj[1L, 2L]
            a_v <- a_v + fj * Mj[1L, 1L]; d_v <- d_v + fj * Mj[2L, 2L]; b_v <- b_v + fj * Mj[1L, 2L]
          }
          lam_tot_min <- min(0.5 * ((a_h + d_h) - sqrt((a_h - d_h)^2 + 4.0 * (b_h^2))))
          lam_dyn_min <- min(0.5 * ((a_v + d_v) - sqrt((a_v - d_v)^2 + 4.0 * (b_v^2))))
        } else {
          chk_idx <- unique(as.integer(unlist(lapply(seq_len(M_dyn), function(j) {
            ord_j <- order(all_f_frames[, j])
            c(utils::head(ord_j, 4L), utils::tail(ord_j, 4L))
          }))))
          lam_tot_min <- 0.0; lam_dyn_min <- 0.0
          for (ti_f in chk_idx) {
            Mt <- D0_s
            for (j in seq_len(M_dyn)) Mt <- Mt + all_f_frames[ti_f, j] * Dk_s[[j]]
            ev_v <- eigen(0.5 * (Mt + t(Mt)), symmetric = TRUE, only.values = TRUE)$values
            ev_h <- eigen(0.5 * ((H_head + Mt) + t(H_head + Mt)), symmetric = TRUE, only.values = TRUE)$values
            lam_dyn_min <- min(lam_dyn_min, min(ev_v))
            lam_tot_min <- min(lam_tot_min, min(ev_h))
          }
        }
        if (is.finite(lam_tot_min) && lam_tot_min < 0.0 && is.finite(lam_dyn_min) && lam_dyn_min < -1e-8) {
          sc_cone <- min(1.0, h_min_head / abs(lam_dyn_min))
          Delta0_C <- sc_cone * Delta0_C
          for (j in seq_len(M_dyn)) B_gated_C[[j]] <- sc_cone * B_gated_C[[j]]
        }
      }

      for (ia in seq_len(nC)) {
        g <- C_u[ia]
        b_gg <- vapply(seq_len(M_dyn), function(j) B_gated_C[[j]][ia, ia], numeric(1L))
        rsd_gg <- matrix(R_sd_C[, , ia, ia], nrow = L_act, ncol = M_dyn)
        Gamma_cond_diag[, g] <- gam_unc_C[, ia, ia] - as.numeric(rsd_gg %*% b_gg)
        for (ib in seq_len(nC)) {
          h <- C_u[ib]
          if (!supp_C[ia, ib]) next
          Delta0_1lag_all[g, h] <- Delta0_C[ia, ib]
          for (j in seq_len(M_dyn)) B_dyn_gated[j, g, h] <- B_gated_C[[j]][ia, ib]
        }
      }
    }

    Gamma_stat_gated <- array(0.0, dim = c(L1, P, P))
    Sig0_1lag_cond <- R_poet * outer(sig0_sd, sig0_sd) + Delta0_1lag_all
    diag(Sig0_1lag_cond) <- pmax(0.15 * (sig0_rob^2), diag(Sig0_1lag_cond))

    if (!use_mlag) {
      Gamma_stat_gated[1L, , ] <- Sig0_1lag_cond
    } else {
      N_freq <- 256L
      omega_grid <- 2.0 * pi * (0:(N_freq - 1L)) / N_freq
      cos_grid <- outer(omega_grid, 0:L_max, function(w, d) cos(w * d))
      w_hann <- 0.5 * (1.0 + cos(pi * seq_len(L_max) / (L_max + 1.0)))
      wt_lag <- c(1.0, 2.0 * w_hann)

      sig0_cond_mlag <- sqrt(pmax(Gamma_cond_diag[1L, ], 0.15 * (sig0_rob^2)))
      acf_c_mat <- matrix(0.0, L_max, P)
      Q_port_c <- numeric(P); Q_lf_c <- numeric(P)
      for (g in seq_len(P)) {
        s2_g <- sig0_cond_mlag[g]^2
        acf_c_mat[, g] <- pmin(0.95, pmax(-0.95, Gamma_cond_diag[2:L1, g] / s2_g))
        XtX_s <- XtX_diag_sig[[sig_idx[g]]][1:L1, 1:L1, drop = FALSE]
        V_inv_sub <- XtX_s[2:L1, 2:L1, drop = FALSE] - XtX_s[2:L1, 1L, drop = FALSE] %*% solve(XtX_s[1L, 1L, drop = FALSE], XtX_s[1L, 2:L1, drop = FALSE])
        gam_cg <- s2_g * acf_c_mat[, g]
        Q_port_c[g] <- as.numeric(crossprod(gam_cg, V_inv_sub %*% gam_cg)) / (2.0 * (s2_g^2))
        V_cov_w <- as.numeric(crossprod(w_bart_lf, solve(V_inv_sub + 1e-6 * diag(L_max), w_bart_lf)))
        Q_lf_c[g] <- (sum(w_bart_lf * gam_cg)^2) / max(2.0 * (s2_g^2) * V_cov_w, 1e-12)
      }
      acf_c_mean <- rowMeans(acf_c_mat)
      sqrt_spec_unit <- matrix(1.0, N_freq, P)
      Gamma_mlag <- array(0.0, dim = c(L1, P, P))
      Gamma_mlag_diag <- matrix(0.0, L1, P)

      for (g in seq_len(P)) {
        q_snr_g <- max(Q_port_c[g] / L_max, Q_lf_c[g], 1e-6)
        w_dev_g <- max(0.0, 1.0 - 1.35 / q_snr_g)
        acf_g <- acf_c_mean + w_dev_g * (acf_c_mat[, g] - acf_c_mean)
        sp_g <- pmax(as.numeric(cos_grid %*% (wt_lag * c(1.0, acf_g))), 0.008)
        sp_g <- sp_g / mean(sp_g)
        sqrt_spec_unit[, g] <- sqrt(sp_g)
        r_g_psd <- as.numeric(crossprod(cos_grid, sp_g)) / N_freq
        gam_gg <- (sig0_cond_mlag[g]^2) * r_g_psd
        Gamma_mlag_diag[, g] <- gam_gg
        Gamma_mlag[, g, g] <- gam_gg
      }

      if (nrow(active_off) > 0L) {
        # Dense BLAS pays off when enough off-diagonal pairs are active.
        if (nrow(active_off) < 0.05 * choose(P, 2L)) {
          for (kk in seq_len(nrow(active_off))) {
            g <- active_off[kk, 1L]; h <- active_off[kk, 2L]
            cross_sp <- sqrt_spec_unit[, g] * sqrt_spec_unit[, h]
            r_gh_psd <- as.numeric(crossprod(cos_grid, cross_sp)) / N_freq
            gam_gh <- R_poet[g, h] * sig0_cond_mlag[g] * sig0_cond_mlag[h] * r_gh_psd
            Gamma_mlag[, g, h] <- gam_gh
            Gamma_mlag[, h, g] <- gam_gh
          }
        } else {
          R_sc_mlag <- R_poet * tcrossprod(sig0_cond_mlag)
          supp_off_mask <- matrix(FALSE, P, P)
          supp_off_mask[active_off] <- TRUE
          supp_off_mask[active_off[, c(2L, 1L), drop = FALSE]] <- TRUE
          R_sc_mlag[!supp_off_mask] <- 0.0
          for (idx_l in seq_len(L1)) {
            cross_l <- crossprod(sqrt_spec_unit, cos_grid[, idx_l] * sqrt_spec_unit) / N_freq
            G_l <- R_sc_mlag * (0.5 * (cross_l + t(cross_l)))
            diag(G_l) <- Gamma_mlag_diag[idx_l, ]
            Gamma_mlag[idx_l, , ] <- G_l
          }
        }
      }

      Gamma_stat_gated <- w_res_global * Gamma_mlag
      Gamma_stat_gated[1L, , ] <- Gamma_stat_gated[1L, , ] + (1.0 - w_res_global) * Sig0_1lag_cond
    }

    # Release all Stage A-D working operators, caches, and residual matrices before Stage E
    X_diag_cache <- NULL
    XtX_diag_sig <- NULL
    op_fac_runs_list <- NULL
    f_inn_runs_list <- NULL
    f_obs_runs_list <- NULL
    E_runs_list <- NULL
    X_rep_runs <- NULL
    XtX_rep <- NULL
    Xty_bulk <- NULL
    all_f_frames <- NULL
    for (r in seq_len(n_runs_act)) {
      run_store[[r]]$op_fac_strata <- NULL
      run_store[[r]]$Q_strata <- NULL
      run_store[[r]]$E <- NULL
      run_store[[r]]$E_rob <- NULL
      run_store[[r]]$vc_raw_mat <- NULL
    }
    if (P >= 128L) gc(FALSE)
    .medusa_mem_log(
      "POET Stage D done",
      sprintf(
        "n_comp=%d max_comp=%d use_mlag=%s dense_rep=%s G_rep=%d max_err=%.4f n_ex=%d n_hac=%d n_fast=%d",
        length(comp_list), if (length(comp_list)) max(lengths(comp_list)) else 0L, use_mlag,
        dense_rep_mode, G_rep, rep_max_rel_err, rep_n_exact_nonhac_tot, rep_n_hac_tot, rep_n_fast_only_tot
      )
    )

    shared_error_model <- list(
      version = 3L,
      mode = "exact",
      psd_repair_order = if (isTRUE(getOption("medusa.poet_mrrr_first"))) "mrrr_first" else "krylov_first",
      unit_ids = unit_ids,
      lags = lags,
      run_ids = run_ids_active,
      K_reg = K_reg,
      M_dyn = M_dyn,
      L_max = L_max,
      j_rwls = j_rwls,
      vc_col_idx = vc_col_idx,
      gamma_obs = gamma_obs,
      w_res_global = w_res_global,
      w_ltz_global = w_ltz_global,
      R_poet = R_poet,
      poet_K = poet_fit$K,
      sig0_sd = sig0_sd,
      sig0_rob = sig0_rob,
      Gamma_stat_gated = Gamma_stat_gated,
      B_dyn_gated = B_dyn_gated,
      rep_diagnostics = list(
        dense_rep_mode = dense_rep_mode,
        selection = if (is.null(rep_trigger_pairs)) "estimated_savings" else "pair_override",
        estimated_savings_seconds = estimated_savings,
        G_rep = G_rep,
        G_sig = G_sig,
        max_rel_design_err = rep_max_rel_err,
        q95_rel_design_err = rep_q95_rel_err,
        n_outlier_units = length(outlier_units),
        n_exact_local = rep_n_exact_local_tot,
        n_exact_topz = rep_n_exact_topz_tot,
        n_exact_outlier = rep_n_exact_outlier_tot,
        n_exact_nonhac = rep_n_exact_nonhac_tot,
        n_hac = rep_n_hac_tot,
        n_fast_only = rep_n_fast_only_tot
      ),
      runs = vector("list", n_runs_act)
    )

    # Stage E: Exact trial variances, length-4 cross-trial correlations, lag_noise_vec, and Block-PAF shared_noise_vec
    n_comp <- length(comp_list)
    if (n_comp == 0L) {
      D_emb_tot <- 1L
      comp_slices <- list()
    } else {
      d_want <- vapply(comp_list, function(Cu) min(as.integer(embed_rank), max(2L, length(Cu) * n_lags)), integer(1L))
      D_cap <- max(as.integer(embed_rank), min(64L, sum(d_want)))
      d_alloc <- if (sum(d_want) <= D_cap) d_want else pmax(2L, as.integer(floor(d_want * (D_cap / sum(d_want)))))
      D_emb_tot <- sum(d_alloc)
      ends_c <- cumsum(d_alloc)
      starts_c <- c(1L, utils::head(ends_c, -1L) + 1L)
      comp_slices <- Map(seq.int, starts_c, ends_c)
    }
    D_lag <- min(6L, max(1L, n_lags))
    K_tcor <- 4L
    gm_vec_e <- rep(gamma_obs, M_dyn)
    if (length(j_rwls) == 1L) gm_vec_e[j_rwls] <- 1.0
    Gamma_diag_mat <- matrix(
      vapply(seq_len(P), function(g) Gamma_stat_gated[, g, g], numeric(L1)),
      nrow = L1, ncol = P
    )
    B_diag_mat <- matrix(
      vapply(seq_len(P), function(g) B_dyn_gated[, g, g], numeric(M_dyn)),
      nrow = M_dyn, ncol = P
    )

    run_panel_blocks <- vector("list", n_runs_act)
    for (r in seq_len(n_runs_act)) {
      rs <- run_store[[r]]
      e_ops <- build_run_stage_e_ops(rs)
      run_store[[r]]$W_tilde_0_csr_strata <- NULL
      rs$W_tilde_0_csr_strata <- NULL

      rs_sem <- list(
        m = rs$m, rows = rs$rows, m_target = rs$m_target,
        s_idx = ifelse(is.na(rs$s_idx) | rs$s_idx < 1L, 1L, rs$s_idx),
        U_strata = e_ops$U_strata, ok_strata = e_ops$ok_strata, V_obs_spec = e_ops$V_obs_spec,
        e_task = rs$e_task, E_cov_env = rs$E_cov_env, lag_pairs = rs$lag_pairs,
        run_scale = rs$run_scale
      )
      m_t <- rs$m_target
      repair_counts <- c(attempts = 0L, repairs = 0L, large_attempts = 0L, large_repairs = 0L)
      f_dyn_r <- cbind(rs$e_task, rs$E_cov_env)
      e_ops <- NULL

      se_arr_r <- array(NA_real_, dim = c(m_t, P, n_lags))
      s2_trial_arr <- array(NA_real_, dim = c(m_t, P, n_lags))
      tcor_arr_r <- if (isTRUE(return_panel)) array(0.0, dim = c(K_tcor, m_t, P, n_lags)) else NULL
      lvec_arr_r <- if (isTRUE(return_panel) && n_lags >= 2L) array(0.0, dim = c(D_lag, m_t, P, n_lags)) else NULL
      svec_arr_r <- if (isTRUE(return_panel)) array(0.0, dim = c(D_emb_tot, m_t, P, n_lags)) else NULL

      # Stream per-stratum moments in C++ (reconstructing V_si in C++ for one stratum at a time: zero R V_si allocations!)
      for (si in seq_len(rs$S_cnt)) {
        cols_si <- which(rs_sem$s_idx == si)
        if (!length(cols_si)) next
        rsc2_si <- if (!is.null(rs_sem$run_scale)) as.numeric(rs_sem$run_scale[cols_si]^2) else rep(1.0, length(cols_si))
        mom_si <- poet_stage_e_stratum_moments_cpp(
          rs_sem$U_strata[[si]], list(), rs_sem$ok_strata[[si]],
          rs$lag_pairs, f_dyn_r, gm_vec_e,
          Gamma_diag_mat[, cols_si, drop = FALSE],
          B_diag_mat[, cols_si, drop = FALSE],
          sig0_rob[cols_si], rsc2_si,
          L_max, K_tcor, D_lag, isTRUE(return_panel),
          rs_sem$V_obs_spec[[si]]
        )
        s2_trial_arr[, cols_si, ] <- mom_si$s2_trial
        se_arr_r[, cols_si, ] <- mom_si$se
        if (isTRUE(return_panel)) {
          tcor_arr_r[, , cols_si, ] <- mom_si$tcor
          if (n_lags >= 2L && !is.null(mom_si$lvec)) {
            lvec_arr_r[, , cols_si, ] <- mom_si$lvec
          }
        }
        mom_si <- NULL
      }

      if (isTRUE(return_panel) && n_comp >= 1L) {
        for (cm in seq_len(n_comp)) {
          C_u <- comp_list[[cm]]
          nC <- length(C_u)
          q_m <- nC * n_lags
          sl_idx <- comp_slices[[cm]]
          d_m <- length(sl_idx)

          s_vec_C <- rs_sem$s_idx[C_u]
          u_s_C <- unique(s_vec_C)
          map_s_idx1 <- as.integer(match(s_vec_C, u_s_C))

          probe_m <- if (q_m > 512L) {
            r_sub <- min(q_m, d_m + 12L)
            qr.Q(qr(outer(seq_len(q_m), seq_len(r_sub), function(i, j) sin((i * 1.6180339887 + j) * j))))
          } else NULL
          G_stat_sub <- lapply(seq_len(L1), function(idx_l) {
            matrix(Gamma_stat_gated[idx_l, C_u, C_u], nC, nC)
          })
          B_dyn_sub <- lapply(seq_len(M_dyn), function(j) {
            matrix(B_dyn_gated[j, C_u, C_u], nC, nC)
          })
          rsc_Cu <- if (!is.null(rs_sem$run_scale)) as.numeric(rs_sem$run_scale[C_u]) else numeric(0L)

          svec_cm <- poet_stage_e_component_svec_cpp(
            rs_sem$U_strata[u_s_C], rs_sem$ok_strata[u_s_C], rs_sem$V_obs_spec[u_s_C],
            map_s_idx1, G_stat_sub, B_dyn_sub, rs$lag_pairs, f_dyn_r, gm_vec_e,
            rsc_Cu, s2_trial_arr[, C_u, , drop = FALSE], probe_m,
            d_m, m_t, n_lags, L_max
          )
          repair_counts <- repair_counts + attr(svec_cm, "repair_counts")
          svec_arr_r[sl_idx, , C_u, ] <- svec_cm
          svec_cm <- NULL
        }
      }

      if (!isTRUE(keep_sem_operators)) {
        rs_sem$U_strata <- NULL
        rs_sem$V_obs_spec <- NULL
      }
      shared_error_model$runs[[r]] <- rs_sem
      rs_sem <- NULL

      run_panel_blocks[[r]] <- list(
        orig_r = keep_runs[r],
        se = se_arr_r,
        tcor = tcor_arr_r,
        lvec = lvec_arr_r,
        svec = svec_arr_r
      )
      .medusa_mem_log(sprintf("POET Stage E run %d/%d done", r, n_runs_act), sprintf("keep_ops=%s repairs=%d/%d large_repairs=%d/%d",
        keep_sem_operators, repair_counts[2L], repair_counts[1L], repair_counts[4L], repair_counts[3L]))
    }

    return(list(
      unit_error_cor = R_poet,
      shared_loading_vec = shared_loading_vec,
      shared_error_model = shared_error_model,
      run_panel_blocks = run_panel_blocks
    ))
  }

  # =========================================================================
  # PATH 2: VOXEL-SAFE DUAL-SPACE LOW-RANK ENGINE (P > max_exact_units; zero V x V!)
  # =========================================================================
  df_v_tot <- numeric(P)
  s_num_v <- numeric(P)
  s_rob_v <- numeric(P)
  s_blk_tot <- numeric(P)
  any_rwls_vox <- FALSE

  for (r in seq_len(n_runs_act)) {
    rs <- run_store[[r]]
    df_r <- pmax(1.0, rs$df_unit_v)
    df_v_tot <- df_v_tot + df_r
    s_num_v <- s_num_v + rs$s2_raw_u * df_r
    s_rob_v <- s_rob_v + rs$s2_rob_u * df_r
    if (any(rs$s_blk_u > 0)) {
      any_rwls_vox <- TRUE
      s_blk_tot <- s_blk_tot + rs$s_blk_u
    }
  }
  df_v_tot <- pmax(df_v_tot, 1e-8)
  sig0_raw <- sqrt(pmax(s_num_v / df_v_tot, 1e-10))
  sig0_rob <- pmin(sig0_raw, sqrt(pmax(s_rob_v / df_v_tot, 1e-10)))
  sig0_sd <- if (any_rwls_vox) {
    sqrt(pmax(sig0_rob^2, (s_num_v - s_blk_tot) / df_v_tot))
  } else {
    sig0_raw
  }

  # Dual-space SVD over stacked sketch rows (sum_r K_sk_r x P, <= 64*n_runs x P; NEVER P x P!)
  B_rob_stack <- do.call(rbind, lapply(run_store, function(rs) {
    if (!is.null(rs$vox_sketch)) rs$vox_sketch$B_rob_sk else matrix(0.0, 0L, P)
  }))
  col_nrm_rob <- sqrt(pmax(s_rob_v, colSums(B_rob_stack^2), 1e-16))
  Z_rob_low <- if (nrow(B_rob_stack) > 0L) sweep(B_rob_stack, 2L, col_nrm_rob, "/") else matrix(0.0, 0L, P)

  L_poet <- matrix(0.0, P, 0L, dimnames = list(unit_ids, NULL))
  K_poet <- 0L
  if (nrow(Z_rob_low) >= 2L) {
    G_dual <- tcrossprod(Z_rob_low)
    eg_d <- eigen(0.5 * (G_dual + t(G_dual)), symmetric = TRUE)
    pos_d <- which(eg_d$values > 1e-8)
    if (length(pos_d) >= 1L) {
      vals_d <- eg_d$values[pos_d]
      u_d <- eg_d$vectors[, pos_d, drop = FALSE]
      v_d <- crossprod(Z_rob_low, sweep(u_d, 2L, 1.0 / sqrt(vals_d), "*"))
      sp_v <- poet_shrink_spikes(vals_d, v_d, P = P, df_eff = max(20.0, df_u_tot), k_max = k_max_poet, poet_mode = "adaptive_logp")
      K_poet <- sp_v$K
      L_poet <- sp_v$L
      rownames(L_poet) <- unit_ids
    }
  }
  shared_loading_vec <- if (K_poet >= 1L) {
    lv1 <- L_poet[, 1L]
    if (sum(lv1) < 0) lv1 <- -lv1
    stats::setNames(pmin(0.995, pmax(-0.995, lv1)), unit_ids)
  } else {
    stats::setNames(numeric(P), unit_ids)
  }

  if (!isTRUE(return_panel) && !isTRUE(return_epochs)) {
    if (is_op_box) run_stratum_ops$ops <- NULL
    return(list(unit_error_cor = NULL, shared_loading_vec = shared_loading_vec, shared_error_model = NULL))
  }

  M_dyn <- 1L + ncol(run_store[[1L]]$E_cov_env)
  K_reg <- 1L + M_dyn
  B_tot <- L1 + 2L * M_dyn

  s_mat <- matrix(
    vapply(run_store, function(rs) {
      sb <- if (!is.null(rs$s_base_idx)) rs$s_base_idx else rs$s_idx
      ifelse(is.na(sb) | sb < 1L, 1L, sb)
    }, integer(P)),
    nrow = P, ncol = n_runs_act
  )
  unit_sig <- apply(s_mat, 1L, paste, collapse = ":")
  u_sigs <- unique(unit_sig)
  G_sig <- length(u_sigs)
  sig_idx <- match(unit_sig, u_sigs)
  rep_unit_for_sig <- match(u_sigs, unit_sig)

  X_diag_cache <- lapply(seq_len(n_runs_act), function(r) {
    sa_r <- s_mat[rep_unit_for_sig, r]
    build_pair_X_batch_run(run_store[[r]], sa_r, sa_r, include_mlag = TRUE)
  })
  XtX_diag_sig <- lapply(seq_len(G_sig), function(a) {
    XtX_aa <- matrix(0.0, B_tot, B_tot)
    for (r in seq_len(n_runs_act)) {
      XtX_aa <- XtX_aa + crossprod(X_diag_cache[[r]][[a]])
    }
    XtX_aa
  })

  # Compute Xty_diag (B_tot x P): exact from E_vox_full when available, or fast O(P K_sk^2) from sketch!
  has_full_E_vox <- all(vapply(run_store, function(rs) !is.null(rs$E_vox_full), logical(1L)))
  if (has_full_E_vox) {
    Xty_diag <- poet_extract_Xty_diag_cpp(
      lapply(run_store, function(rs) rs$E_vox_full), X_diag_cache, as.integer(sig_idx),
      lapply(run_store, function(rs) as.integer(rs$adj_idx1)),
      lapply(run_store, function(rs) rs$lag_pairs), L_max, B_tot
    )
  } else {
    Xty_diag <- matrix(0.0, B_tot, P)
    for (r in seq_len(n_runs_act)) {
      rs <- run_store[[r]]; m <- rs$m; idx1 <- rs$adj_idx1
      sk_r <- rs$vox_sketch
      if (is.null(sk_r)) next
      U_sk <- sk_r$U_sk; B_sk <- sk_r$B_sk
      # Unexplained idiosyncratic lag-0 variance adjustment per voxel
      df_r <- pmax(1.0, rs$df_unit_v)
      s2_unexp_r <- pmax(0.0, rs$s2_raw_u - colSums(B_sk^2) / df_r)
      for (a in seq_len(G_sig)) {
        cols_a <- which(sig_idx == a)
        if (!length(cols_a)) next
        Xr <- X_diag_cache[[r]][[a]]
        B_sub <- B_sk[, cols_a, drop = FALSE]
        for (ell in seq_len(B_tot)) {
          w0 <- Xr[1:m, ell]
          K_ell <- crossprod(U_sk, w0 * U_sk)
          if (length(idx1)) {
            w1 <- Xr[m + idx1, ell] / sqrt(2.0)
            K1 <- crossprod(U_sk[idx1 + 1L, , drop = FALSE], w1 * U_sk[idx1, , drop = FALSE])
            K_ell <- K_ell + K1 + t(K1)
          }
          if (L_max >= 2L) {
            for (d in 2:L_max) {
              wd <- Xr[2L * m - 1L + d - 1L, ell]
              if (abs(wd) > 1e-14) {
                pd <- rs$lag_pairs[[d]]; N_d <- 0.5 * nrow(pd)
                if (N_d > 0) {
                  K_ell <- K_ell + (wd / sqrt(2.0 * N_d)) * crossprod(U_sk[pd[, 1L], , drop = FALSE], U_sk[pd[, 2L], , drop = FALSE])
                }
              }
            }
          }
          Xty_diag[ell, cols_a] <- Xty_diag[ell, cols_a] + colSums(B_sub * (K_ell %*% B_sub)) + sum(w0) * s2_unexp_r[cols_a]
        }
      }
    }
  }
  # Free full m x P voxel residual matrices and diagonal design cache once Xty_diag is extracted
  for (r in seq_len(n_runs_act)) run_store[[r]]$E_vox_full <- NULL
  X_diag_cache <- NULL

  # Estimate gamma_obs and Portmanteau w_res_global across voxels
  gamma_obs <- 0.80
  if (!any_saturated) {
    keep_gam_dyn <- seq_len(min(M_dyn, 1L + q_cov))
    n_gam_dyn <- length(keep_gam_dyn)
    grid_gam <- seq(0.0, 1.0, by = 0.05)
    prior_wt <- 0.0025 * sum(sig0_sd^4)
    obj_gam <- vapply(grid_gam, function(gm) {
      A_gm <- matrix(0.0, B_tot, L1 + n_gam_dyn)
      A_gm[1:L1, 1:L1] <- diag(L1)
      for (ii in seq_len(n_gam_dyn)) {
        j <- keep_gam_dyn[ii]
        A_gm[L1 + j, L1 + ii] <- 1.0 - gm
        A_gm[L1 + M_dyn + j, L1 + ii] <- gm
      }
      ssr_val <- 0.0
      for (a in seq_len(G_sig)) {
        cols_a <- which(sig_idx == a)
        if (!length(cols_a)) next
        XtX_r <- crossprod(A_gm, XtX_diag_sig[[a]] %*% A_gm)
        act_c <- which(diag(XtX_r) > 1e-8)
        if (length(act_c)) {
          rhs_a <- crossprod(A_gm, Xty_diag[, cols_a, drop = FALSE])[act_c, , drop = FALSE]
          b_a <- solve(XtX_r[act_c, act_c, drop = FALSE] + 1e-6 * diag(length(act_c)), rhs_a)
          ssr_val <- ssr_val + sum(rhs_a * b_a)
        }
      }
      ssr_val - prior_wt * ((gm - 0.80)^2)
    }, numeric(1L))
    if (any(is.finite(obj_gam))) {
      gamma_obs <- grid_gam[which.max(ifelse(is.finite(obj_gam), obj_gam, -Inf))[1L]]
    }
  }

  A_tie_full <- matrix(0.0, B_tot, L1 + M_dyn)
  A_tie_full[1:L1, 1:L1] <- diag(L1)
  for (j in seq_len(M_dyn)) {
    gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
    A_tie_full[L1 + j, L1 + j] <- 1.0 - gm_j
    A_tie_full[L1 + M_dyn + j, L1 + j] <- gm_j
  }
  A_tie_1lag <- matrix(0.0, B_tot, 1L + M_dyn)
  A_tie_1lag[1L, 1L] <- 1.0
  for (j in seq_len(M_dyn)) {
    gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
    A_tie_1lag[L1 + j, 1L + j] <- 1.0 - gm_j
    A_tie_1lag[L1 + M_dyn + j, 1L + j] <- gm_j
  }

  w_bart_lf <- numeric(L_max)
  if (L_max >= 2L) {
    idx_tl <- 2:min(6L, L_max)
    w_bart_lf[idx_tl] <- 1.0 - (seq_along(idx_tl) - 1.0) / length(idx_tl)
  } else {
    w_bart_lf[1L] <- 1.0
  }

  Q_port <- numeric(P); z_tail_g <- numeric(P)
  sig0_mlag_diag <- numeric(P)
  gam_u_all <- matrix(0.0, L1, P)
  M_core_port <- min(M_dyn, 1L + q_cov + length(j_rwls))
  A_tie_port <- A_tie_full[, seq_len(L1 + M_core_port), drop = FALSE]
  for (a in seq_len(G_sig)) {
    cols_a <- which(sig_idx == a)
    if (!length(cols_a)) next
    XtX_gg <- XtX_diag_sig[[a]]
    XtX_tf <- crossprod(A_tie_port, XtX_gg %*% A_tie_port)
    act_f <- which(diag(XtX_tf) > 1e-8)
    b_tf <- matrix(0.0, L1 + M_core_port, length(cols_a))
    if (length(act_f)) {
      rhs_tf <- crossprod(A_tie_port, Xty_diag[, cols_a, drop = FALSE])[act_f, , drop = FALSE]
      b_tf[act_f, ] <- solve(XtX_tf[act_f, act_f, drop = FALSE] + 1e-6 * diag(length(act_f)), rhs_tf)
    }
    XtX_s <- XtX_gg[1:L1, 1:L1, drop = FALSE]
    gam_u <- solve(XtX_s + 1e-6 * diag(L1), Xty_diag[1:L1, cols_a, drop = FALSE])
    gam_u_all[, cols_a] <- gam_u
    sig0_mlag_diag[cols_a] <- sqrt(pmax(gam_u[1L, ], 0.15 * (sig0_sd[cols_a]^2)))

    s2_cg <- pmax(sig0_sd[cols_a]^2, 0.25 * (sig0_rob[cols_a]^2), 1e-10)
    acf_raw <- matrix(
      pmin(0.95, pmax(-0.95, sweep(b_tf[2:L1, , drop = FALSE], 2L, s2_cg, "/"))),
      nrow = L_max, ncol = length(cols_a)
    )
    V_inv_sub <- XtX_s[2:L1, 2:L1, drop = FALSE] - XtX_s[2:L1, 1L, drop = FALSE] %*% solve(XtX_s[1L, 1L, drop = FALSE], XtX_s[1L, 2:L1, drop = FALSE])
    V_sub_cov_w <- as.numeric(crossprod(w_bart_lf, solve(V_inv_sub + 1e-6 * diag(L_max), w_bart_lf)))
    Q_port[cols_a] <- 0.5 * colSums(acf_raw * (V_inv_sub %*% acf_raw))
    z_tail_g[cols_a] <- as.numeric(crossprod(w_bart_lf, acf_raw)) / sqrt(max(2.0 * V_sub_cov_w, 1e-12))
  }

  r2_bar_v <- if (K_poet >= 1L) {
    G_L <- crossprod(L_poet)
    max(0.0, (sum(G_L^2) - sum(rowSums(L_poet^2)^2)) / max(1.0, as.numeric(P) * (P - 1.0)))
  } else 0.0
  p_eff_port <- P / (1.0 + (P - 1.0) * r2_bar_v)
  z_omni_glob <- (mean(Q_port) - L_max) / max(sqrt(2.0 * L_max / max(1.0, p_eff_port)), 1e-6)
  z_signed_glob <- sqrt(max(1.0, p_eff_port)) * mean(z_tail_g)
  w_res_global <- .poet_firm_gate(max(z_omni_glob, abs(z_signed_glob) - 0.15), lo = 1.55, hi = 2.75)

  use_mlag <- (w_res_global > 1e-6)
  A_tie_use <- if (use_mlag) A_tie_full else A_tie_1lag
  L_act <- if (use_mlag) L1 else 1L
  sig0_use <- if (use_mlag) sqrt((1.0 - w_res_global) * (sig0_sd^2) + w_res_global * (sig0_mlag_diag^2)) else sig0_sd

  # Vectorized diagonal dynamic slope fit + LTZ gating across all P voxels
  b_dyn_raw_v <- matrix(0.0, M_dyn, P)
  z_dyn_v <- matrix(0.0, M_dyn, P)
  r_sd1_v <- matrix(0.0, M_dyn, P)
  R_sd_sig <- vector("list", G_sig)
  M_core_c <- min(M_dyn, 1L + q_cov + length(j_rwls))
  n_vc_c <- length(vc_col_idx)
  b_core_al_v <- matrix(0.0, M_core_c, P)
  z_core_al_v <- matrix(0.0, M_core_c, P)
  R_cv_sig <- vector("list", G_sig)

  for (a in seq_len(G_sig)) {
    cols_a <- which(sig_idx == a)
    if (!length(cols_a)) next
    XtX_t <- crossprod(A_tie_use, XtX_diag_sig[[a]] %*% A_tie_use)
    n_p <- L_act + M_dyn
    act_k <- which(diag(XtX_t) > 1e-8)
    if (!length(act_k)) next
    XtX_t_inv <- matrix(0.0, n_p, n_p)
    XtX_t_inv[act_k, act_k] <- solve(XtX_t[act_k, act_k, drop = FALSE] + 1e-8 * diag(length(act_k)))
    rhs_t <- crossprod(A_tie_use, Xty_diag[, cols_a, drop = FALSE])
    b_t <- XtX_t_inv %*% rhs_t
    b_dyn_raw_v[, cols_a] <- b_t[(L_act + 1L):n_p, , drop = FALSE]
    R_sd_a <- solve(XtX_t[1:L_act, 1:L_act, drop = FALSE] + 1e-8 * diag(L_act), XtX_t[1:L_act, (L_act + 1L):n_p, drop = FALSE])
    R_sd_sig[[a]] <- R_sd_a
    r_sd1_v[, cols_a] <- R_sd_a[1L, ]

    v_sc_cols <- 2.0 * (sig0_sd[cols_a]^4) * 1.25
    for (j in seq_len(M_dyn)) {
      vj <- v_sc_cols * XtX_t_inv[L_act + j, L_act + j]
      z_dyn_v[j, cols_a] <- ifelse(vj > 1e-16, b_dyn_raw_v[j, cols_a] / sqrt(vj), 0.0)
    }
    if (n_vc_c >= 1L) {
      idx_sc <- seq_len(L_act + M_core_c)
      idx_vc <- L_act + vc_col_idx
      inv_sc <- solve(XtX_t[idx_sc, idx_sc, drop = FALSE] + 1e-8 * diag(length(idx_sc)))
      R_cv_sig[[a]] <- inv_sc[(L_act + 1L):(L_act + M_core_c), , drop = FALSE] %*% XtX_t[idx_sc, idx_vc, drop = FALSE]
      b_sc <- inv_sc %*% rhs_t[idx_sc, , drop = FALSE]
      b_core_al_v[, cols_a] <- b_sc[(L_act + 1L):(L_act + M_core_c), , drop = FALSE]
      for (jc0 in seq_len(M_core_c)) {
        vj0 <- v_sc_cols * inv_sc[L_act + jc0, L_act + jc0]
        z_core_al_v[jc0, cols_a] <- ifelse(vj0 > 1e-16, b_core_al_v[jc0, cols_a] / sqrt(vj0), 0.0)
      }
    }
  }

  w_ltz_global <- numeric(M_dyn)
  B_dyn_diag <- matrix(0.0, M_dyn, P)
  if (!any_saturated) {
    w_vc_max <- 0.0
    if (n_vc_c >= 1L) {
      k_vc_mult <- max(1.0, as.numeric(n_vc_c))
      for (j in vc_col_idx) {
        is_pos_j <- j %in% vc_pos_idx
        w_j <- if (is_pos_j) {
          .ltz_from_factor_quad(pmax(0.0, z_dyn_v[j, ]), L_poet, p_lo = 0.12 / k_vc_mult, p_hi = 0.004 / k_vc_mult)
        } else {
          .ltz_from_factor_quad(z_dyn_v[j, ], L_poet, p_lo = 0.08 / k_vc_mult, p_hi = 0.002 / k_vc_mult)
        }
        w_ltz_global[j] <- w_j
        w_vc_max <- max(w_vc_max, w_j)
        B_dyn_diag[j, ] <- w_j * (if (is_pos_j) pmax(0.0, b_dyn_raw_v[j, ]) else b_dyn_raw_v[j, ])
      }
      for (a in seq_len(G_sig)) {
        cols_a <- which(sig_idx == a)
        if (!length(cols_a) || is.null(R_cv_sig[[a]])) next
        diff_vc <- b_dyn_raw_v[vc_col_idx, cols_a, drop = FALSE] - B_dyn_diag[vc_col_idx, cols_a, drop = FALSE]
        b_dyn_raw_v[1:M_core_c, cols_a] <- b_dyn_raw_v[1:M_core_c, cols_a, drop = FALSE] + R_cv_sig[[a]] %*% diff_vc
        z_dyn_v[1:M_core_c, cols_a] <- (1.0 - w_vc_max) * z_core_al_v[, cols_a, drop = FALSE] + w_vc_max * z_dyn_v[1:M_core_c, cols_a, drop = FALSE]
      }
    }
    w_1 <- .ltz_from_factor_quad(pmax(0.0, z_dyn_v[1L, ]), L_poet, p_lo = 0.25, p_hi = 0.01)
    w_ltz_global[1L] <- w_1
    B_dyn_diag[1L, ] <- w_1 * pmax(0.0, b_dyn_raw_v[1L, ])
    core_extra <- setdiff(seq_len(M_dyn), c(1L, vc_col_idx))
    for (j in core_extra) {
      if (j %in% vc_pos_idx) {
        w_j <- .ltz_from_factor_quad(pmax(0.0, z_dyn_v[j, ]), L_poet, p_lo = 0.12, p_hi = 0.004)
        w_ltz_global[j] <- w_j
        B_dyn_diag[j, ] <- w_j * pmax(0.0, b_dyn_raw_v[j, ])
      } else {
        w_j <- .ltz_from_factor_quad(z_dyn_v[j, ], L_poet, p_lo = 0.20, p_hi = 0.005)
        w_ltz_global[j] <- w_j
        B_dyn_diag[j, ] <- w_j * b_dyn_raw_v[j, ]
      }
    }
  }

  # Clamp per-voxel dynamic trajectory so quiet baseline never drops below 0.92 * sig0_rob^2 or < 0.35 * sig0_use^2
  all_f_frames <- do.call(rbind, lapply(run_store, function(rs) cbind(rs$e_task, rs$E_cov_env)))
  delta0_v <- -colSums(r_sd1_v * B_dyn_diag)
  if (length(vc_pos_idx) >= 1L) {
    d_za <- -colSums(r_sd1_v[vc_pos_idx, , drop = FALSE] * B_dyn_diag[vc_pos_idx, , drop = FALSE])
    d_oth <- delta0_v - d_za
    d_za <- pmax(d_za, 0.92 * (sig0_rob^2) - (sig0_use^2))
    delta0_v <- d_za + d_oth
  }
  if (nrow(all_f_frames) > 0L && any(abs(B_dyn_diag) > 1e-12)) {
    v_traj <- outer(rep(1.0, nrow(all_f_frames)), delta0_v) + all_f_frames %*% B_dyn_diag
    v_min <- apply(v_traj, 2L, min)
    head_v <- pmax(0.10 * (sig0_rob^2), (sig0_use^2) - 0.35 * (sig0_rob^2))
    over_v <- which(v_min < -head_v & v_min < -1e-10)
    if (length(over_v)) {
      sc_v <- pmin(1.0, head_v[over_v] / abs(v_min[over_v]))
      delta0_v[over_v] <- delta0_v[over_v] * sc_v
      B_dyn_diag[, over_v] <- sweep(B_dyn_diag[, over_v, drop = FALSE], 2L, sc_v, "*")
    }
  }

  Gamma_stat_diag <- matrix(0.0, L1, P)
  s2_cond_0 <- pmax(0.15 * (sig0_rob^2), (sig0_use^2) + delta0_v)
  if (!use_mlag) {
    Gamma_stat_diag[1L, ] <- s2_cond_0
  } else {
    gam_cond_all <- gam_u_all
    for (a in seq_len(G_sig)) {
      cols_a <- which(sig_idx == a)
      if (!length(cols_a) || is.null(R_sd_sig[[a]])) next
      gam_cond_all[, cols_a] <- gam_u_all[, cols_a, drop = FALSE] - R_sd_sig[[a]] %*% B_dyn_diag[, cols_a, drop = FALSE]
    }
    gam_norm <- sweep(gam_cond_all, 2L, pmax(sig0_sd^2, 1e-10), "/")
    acf_pool <- pmin(0.95, pmax(-0.95, rowMeans(gam_norm[2:L1, , drop = FALSE]) / max(mean(gam_norm[1L, ]), 0.25)))
    N_freq <- 256L
    omega_grid <- 2.0 * pi * (0:(N_freq - 1L)) / N_freq
    cos_grid <- outer(omega_grid, 0:L_max, function(w, d) cos(w * d))
    w_hann <- 0.5 * (1.0 + cos(pi * seq_len(L_max) / (L_max + 1.0)))
    wt_lag <- c(1.0, 2.0 * w_hann)
    sp_pool <- pmax(as.numeric(cos_grid %*% (wt_lag * c(1.0, acf_pool))), 0.008)
    sp_pool <- sp_pool / mean(sp_pool)
    r_pool_psd <- as.numeric(crossprod(cos_grid, sp_pool)) / N_freq
    for (idx_l in seq_len(L1)) {
      Gamma_stat_diag[idx_l, ] <- w_res_global * s2_cond_0 * r_pool_psd[idx_l]
    }
    Gamma_stat_diag[1L, ] <- Gamma_stat_diag[1L, ] + (1.0 - w_res_global) * s2_cond_0
  }
  sig0_stat_v <- sqrt(pmax(Gamma_stat_diag[1L, ], 1e-10))

  # K_poet x K_poet factor-space cross-voxel dynamic & stationary covariance
  Gamma_stat_fac <- array(0.0, dim = c(L1, max(1L, K_poet), max(1L, K_poet)))
  B_dyn_fac <- array(0.0, dim = c(M_dyn, max(1L, K_poet), max(1L, K_poet)))
  if (K_poet >= 1L) {
    Gamma_stat_fac[1L, , ] <- diag(1.0, K_poet)
    if (use_mlag) {
      for (idx_l in 2:L1) Gamma_stat_fac[idx_l, , ] <- r_pool_psd[idx_l] * diag(1.0, K_poet)
    }
    # Project voxel dynamic slopes into factor space aligned with L_sc = L_poet * sig0_stat_v
    L_sc <- sweep(L_poet, 1L, sig0_stat_v, "*")
    LtL_inv <- solve(crossprod(L_sc) + 1e-8 * diag(K_poet))
    for (j in seq_len(M_dyn)) {
      if (w_ltz_global[j] > 1e-6) {
        # Estimate factor dynamic excess from sketch residuals
        B_j_acc <- matrix(0.0, K_poet, K_poet)
        den_j_acc <- 0.0
        for (r in seq_len(n_runs_act)) {
          rs <- run_store[[r]]
          sk_r <- rs$vox_sketch
          if (is.null(sk_r)) next
          fj <- cbind(rs$e_task, rs$E_cov_env)[, j]
          if (all(fj == 0.0)) next
          # Factor time series F_r = U_sk (B_sk L_sc LtL_inv): m x K_poet
          F_r <- sk_r$U_sk %*% (sk_r$B_sk %*% (L_sc %*% LtL_inv))
          B_j_acc <- B_j_acc + crossprod(F_r, fj * F_r)
          den_j_acc <- den_j_acc + sum(fj^2)
        }
        if (den_j_acc > 1e-8) {
          Bj_s <- 0.5 * (B_j_acc + t(B_j_acc)) / den_j_acc
          if (j == 1L || (j %in% vc_pos_idx)) {
            eg_f <- eigen(Bj_s, symmetric = TRUE)
            Bj_s <- eg_f$vectors %*% (pmax(eg_f$values, 0.0) * t(eg_f$vectors))
          }
          B_dyn_fac[j, , ] <- w_ltz_global[j] * Bj_s
        }
      }
    }
  }

  # Release Stage A-D temporaries before Stage E
  XtX_diag_sig <- NULL
  Xty_diag <- NULL
  all_f_frames <- NULL
  for (r in seq_len(n_runs_act)) {
    run_store[[r]]$op_fac_strata <- NULL
    run_store[[r]]$Q_strata <- NULL
    run_store[[r]]$E <- NULL
    run_store[[r]]$E_rob <- NULL
    run_store[[r]]$vc_raw_mat <- NULL
  }

  shared_error_model <- list(
    version = 3L,
    mode = "lowrank_voxel",
    unit_ids = unit_ids,
    lags = lags,
    run_ids = run_ids_active,
    K_reg = K_reg,
    M_dyn = M_dyn,
    L_max = L_max,
    j_rwls = j_rwls,
    vc_col_idx = vc_col_idx,
    gamma_obs = gamma_obs,
    w_res_global = w_res_global,
    w_ltz_global = w_ltz_global,
    L_poet = L_poet,
    poet_K = K_poet,
    df_v_tot = df_v_tot,
    sig0_sd = sig0_sd,
    sig0_rob = sig0_rob,
    Gamma_stat_diag = Gamma_stat_diag,
    Gamma_stat_fac = Gamma_stat_fac,
    B_dyn_diag = B_dyn_diag,
    B_dyn_fac = B_dyn_fac,
    runs = vector("list", n_runs_act)
  )

  # Vectorized Stage E over strata S_cnt << P (fast even at P = 50,000!)
  D_emb_tot <- max(1L, min(as.integer(embed_rank), max(1L, K_poet * n_lags)))
  D_lag <- min(6L, max(1L, n_lags))
  K_tcor <- 4L
  L_sc_global <- if (K_poet >= 1L) sweep(L_poet, 1L, sig0_stat_v, "*") else NULL

  run_panel_blocks <- vector("list", n_runs_act)
  for (r in seq_len(n_runs_act)) {
    rs <- run_store[[r]]
    e_ops <- build_run_stage_e_ops(rs)
    run_store[[r]]$W_tilde_0_csr_strata <- NULL
    rs$W_tilde_0_csr_strata <- NULL

    rs_sem <- list(
      m = rs$m, rows = rs$rows, m_target = rs$m_target,
      s_idx = ifelse(is.na(rs$s_idx) | rs$s_idx < 1L, 1L, rs$s_idx),
      U_strata = e_ops$U_strata, ok_strata = e_ops$ok_strata, V_obs_spec = e_ops$V_obs_spec,
      e_task = rs$e_task, E_cov_env = rs$E_cov_env, lag_pairs = rs$lag_pairs,
      vox_sketch = rs$vox_sketch, run_scale = rs$run_scale
    )
    shared_error_model$runs[[r]] <- rs_sem
    m_t <- rs$m_target
    f_dyn_r <- cbind(rs$e_task, rs$E_cov_env)
    U_r <- e_ops$U_strata
    ok_r <- e_ops$ok_strata
    e_ops <- NULL
    V_r <- lapply(seq_len(rs$S_cnt), function(si) {
      lapply(seq_len(n_lags), function(li) .sem_get_V_obs(rs_sem, si, li))
    })

    center_op_list <- function(op_strata_list) {
      lapply(seq_len(rs$S_cnt), function(si) {
        lapply(seq_len(n_lags), function(li) {
          ok_t <- ok_r[[si]][[li]]
          U_out <- matrix(0.0, rs$m, m_t)
          if (!is.null(ok_t) && sum(ok_t) > 1L) {
            m_ok <- sum(ok_t)
            Q_t <- diag(m_ok) - matrix(1.0 / m_ok, m_ok, m_ok)
            U_out[, ok_t] <- (op_strata_list[[si]][[li]][, ok_t, drop = FALSE] %*% Q_t) / sqrt(1.0 - 1.0 / m_ok)
          } else if (!is.null(ok_t) && sum(ok_t) == 1L) {
            U_out[, ok_t] <- op_strata_list[[si]][[li]][, ok_t, drop = FALSE]
          }
          U_out
        })
      })
    }

    U_cent_s <- center_op_list(U_r)
    V_cent_s <- center_op_list(V_r)

    se_arr_r <- array(NA_real_, dim = c(m_t, P, n_lags))
    s2_trial_arr <- array(NA_real_, dim = c(m_t, P, n_lags))
    tcor_arr_r <- if (isTRUE(return_panel)) array(0.0, dim = c(K_tcor, m_t, P, n_lags)) else NULL
    lvec_arr_r <- if (isTRUE(return_panel) && n_lags >= 2L) array(0.0, dim = c(D_lag, m_t, P, n_lags)) else NULL
    svec_arr_r <- if (isTRUE(return_panel)) array(0.0, dim = c(D_emb_tot, m_t, P, n_lags)) else NULL

    # Vectorized over S_cnt strata (avoids O(P) inner operator crossprods!)
    for (si in seq_len(rs$S_cnt)) {
      cols_si <- which(rs_sem$s_idx == si)
      if (!length(cols_si)) next
      for (li in seq_len(n_lags)) {
        ok_t <- ok_r[[si]][[li]]
        if (is.null(ok_t) || !any(ok_t)) next
        Uc <- U_cent_s[[si]][[li]][, ok_t, drop = FALSE]
        Vc <- V_cent_s[[si]][[li]][, ok_t, drop = FALSE]
        m_ok <- sum(ok_t)

        # Precompute stratum temporal basis profiles (m_ok x (L1 + M_dyn))
        T_stat <- matrix(0.0, m_ok, L1)
        T_stat[, 1L] <- colSums(Uc * Uc)
        for (d in seq_len(L_max)) {
          pd <- rs$lag_pairs[[d]]
          if (nrow(pd) > 0L) T_stat[, d + 1L] <- colSums(Uc[pd[, 1L], , drop = FALSE] * Uc[pd[, 2L], , drop = FALSE])
        }
        T_dyn <- matrix(0.0, m_ok, M_dyn)
        for (j in seq_len(M_dyn)) {
          fj <- f_dyn_r[, j]
          gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
          T_dyn[, j] <- (1.0 - gm_j) * colSums(Uc * (fj * Uc)) + gm_j * colSums(Vc * (fj * Vc))
        }

        rsc2_si <- if (!is.null(rs_sem$run_scale)) (rs_sem$run_scale[cols_si]^2) else rep(1.0, length(cols_si))
        v_base_m <- outer(T_stat[, 1L], (sig0_rob[cols_si]^2) * rsc2_si)
        v_dyn_m <- sweep(
          T_stat %*% Gamma_stat_diag[, cols_si, drop = FALSE] + T_dyn %*% B_dyn_diag[, cols_si, drop = FALSE],
          2L, rsc2_si, "*"
        )
        v_fin_m <- matrix(pmax(1e-10, 0.15 * v_base_m, v_dyn_m), nrow = m_ok, ncol = length(cols_si))
        s2_trial_arr[ok_t, cols_si, li] <- v_fin_m
        se_arr_r[ok_t, cols_si, li] <- sqrt(v_fin_m)

        if (isTRUE(return_panel) && m_t >= 2L) {
          Uu <- U_r[[si]][[li]]
          Vu <- V_r[[si]][[li]]
          Tu_s <- matrix(0.0, m_t, L1)
          Tu_s[, 1L] <- colSums(Uu * Uu)
          for (d in seq_len(L_max)) {
            pd <- rs$lag_pairs[[d]]
            if (nrow(pd) > 0L) Tu_s[, d + 1L] <- colSums(Uu[pd[, 1L], , drop = FALSE] * Uu[pd[, 2L], , drop = FALSE])
          }
          Tu_d <- matrix(0.0, m_t, M_dyn)
          for (j in seq_len(M_dyn)) {
            fj <- f_dyn_r[, j]
            gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
            Tu_d[, j] <- (1.0 - gm_j) * colSums(Uu * (fj * Uu)) + gm_j * colSums(Vu * (fj * Vu))
          }
          vu_fin <- matrix(
            pmax(1e-12, 0.15 * outer(Tu_s[, 1L], sig0_rob[cols_si]^2),
                 Tu_s %*% Gamma_stat_diag[, cols_si, drop = FALSE] + Tu_d %*% B_dyn_diag[, cols_si, drop = FALSE]),
            nrow = m_t, ncol = length(cols_si)
          )
          for (kd in seq_len(min(K_tcor, m_t - 1L))) {
            i_a <- seq_len(m_t - kd); i_b <- i_a + kd
            ok_ab <- ok_t[i_a] & ok_t[i_b]
            if (any(ok_ab)) {
              ia_k <- i_a[ok_ab]; ib_k <- i_b[ok_ab]
              Cu_s <- matrix(0.0, length(ia_k), L1)
              Cu_s[, 1L] <- colSums(Uu[, ia_k, drop = FALSE] * Uu[, ib_k, drop = FALSE])
              for (d in seq_len(L_max)) {
                pd <- rs$lag_pairs[[d]]
                if (nrow(pd) > 0L) Cu_s[, d + 1L] <- colSums(Uu[pd[, 1L], ia_k, drop = FALSE] * Uu[pd[, 2L], ib_k, drop = FALSE])
              }
              Cu_d <- matrix(0.0, length(ia_k), M_dyn)
              for (j in seq_len(M_dyn)) {
                fj <- f_dyn_r[, j]
                gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
                Cu_d[, j] <- (1.0 - gm_j) * colSums(Uu[, ia_k, drop = FALSE] * (fj * Uu[, ib_k, drop = FALSE])) +
                  gm_j * colSums(Vu[, ia_k, drop = FALSE] * (fj * Vu[, ib_k, drop = FALSE]))
              }
              c_mat <- Cu_s %*% Gamma_stat_diag[, cols_si, drop = FALSE] + Cu_d %*% B_dyn_diag[, cols_si, drop = FALSE]
              den_m <- matrix(sqrt(pmax(1e-20, vu_fin[ia_k, , drop = FALSE] * vu_fin[ib_k, , drop = FALSE])), nrow = length(ia_k), ncol = length(cols_si))
              tcor_arr_r[kd, ia_k, cols_si, li] <- matrix(pmin(0.95, pmax(-0.95, c_mat / den_m)), nrow = length(ia_k), ncol = length(cols_si))
            }
          }
        }
      }

      if (isTRUE(return_panel) && n_lags >= 2L) {
        # Stratum unit-variance lag correlation factors scaled per voxel by sqrt(s2_trial_arr)
        R_lag_si <- array(0.0, dim = c(n_lags, n_lags, m_t))
        for (la in seq_len(n_lags)) {
          R_lag_si[la, la, ] <- 1.0
          if (la < n_lags) {
            Ua <- U_cent_s[[si]][[la]]
            na_v <- sqrt(pmax(colSums(Ua * Ua), 1e-16))
            for (lb in seq.int(la + 1L, n_lags)) {
              Ub <- U_cent_s[[si]][[lb]]
              nb_v <- sqrt(pmax(colSums(Ub * Ub), 1e-16))
              rab <- pmin(0.98, pmax(-0.98, colSums(Ua * Ub) / (na_v * nb_v)))
              R_lag_si[la, lb, ] <- rab; R_lag_si[lb, la, ] <- rab
            }
          }
        }
        for (ti in seq_len(m_t)) {
          Ri <- .project_trial_err_psd(R_lag_si[, , ti])
          eg_l <- eigen(Ri, symmetric = TRUE)
          k_l <- min(D_lag, sum(eg_l$values > 1e-12))
          if (k_l >= 1L) {
            Fl_u <- t(sweep(eg_l$vectors[, seq_len(k_l), drop = FALSE], 2L, sqrt(eg_l$values[seq_len(k_l)]), "*"))
            for (la in seq_len(n_lags)) {
              sd_v_ti <- sqrt(pmax(0.0, ifelse(is.finite(s2_trial_arr[ti, cols_si, la]), s2_trial_arr[ti, cols_si, la], 0.0)))
              lvec_arr_r[seq_len(k_l), ti, cols_si, la] <- tcrossprod(Fl_u[, la], sd_v_ti)
            }
          }
        }
      }
    }

    # Factor-space O(P K) shared_noise_vec per trial (never touches P x P!)
    if (isTRUE(return_panel) && K_poet >= 1L) {
      # Map each factor k = 1..K_poet to its dominant stratum (or stratum-weighted readout)
      W_str_fac <- matrix(0.0, rs$S_cnt, K_poet)
      for (si in seq_len(rs$S_cnt)) {
        cols_si <- which(rs_sem$s_idx == si)
        if (length(cols_si)) W_str_fac[si, ] <- colSums(L_poet[cols_si, , drop = FALSE]^2)
      }
      W_str_fac <- sweep(W_str_fac, 2L, pmax(colSums(W_str_fac), 1e-12), "/")
      ones_lag <- matrix(1.0, n_lags, n_lags)
      G_fac_L <- lapply(seq_len(L1), function(idx_l) kronecker(ones_lag, matrix(Gamma_stat_fac[idx_l, , ], K_poet, K_poet)))
      B_fac_L <- lapply(seq_len(M_dyn), function(j) kronecker(ones_lag, matrix(B_dyn_fac[j, , ], K_poet, K_poet)))
      q_f <- K_poet * n_lags

      for (ti in seq_len(m_t)) {
        U_f <- matrix(0.0, rs$m, q_f)
        V_f <- matrix(0.0, rs$m, q_f)
        for (la in seq_len(n_lags)) {
          U_s_la <- vapply(seq_len(rs$S_cnt), function(si) U_cent_s[[si]][[la]][, ti], numeric(rs$m))
          V_s_la <- vapply(seq_len(rs$S_cnt), function(si) V_cent_s[[si]][[la]][, ti], numeric(rs$m))
          if (!is.matrix(U_s_la)) U_s_la <- matrix(U_s_la, nrow = rs$m, ncol = rs$S_cnt)
          if (!is.matrix(V_s_la)) V_s_la <- matrix(V_s_la, nrow = rs$m, ncol = rs$S_cnt)
          cols_la <- (la - 1L) * K_poet + seq_len(K_poet)
          U_f[, cols_la] <- U_s_la %*% W_str_fac
          V_f[, cols_la] <- V_s_la %*% W_str_fac
        }
        Cf <- G_fac_L[[1L]] * crossprod(U_f)
        for (d in seq_len(L_max)) {
          Gd_f <- G_fac_L[[d + 1L]]
          if (any(abs(Gd_f) > 1e-14)) {
            pd <- rs$lag_pairs[[d]]
            if (nrow(pd) > 0L) Cf <- Cf + Gd_f * crossprod(U_f[pd[, 1L], , drop = FALSE], U_f[pd[, 2L], , drop = FALSE])
          }
        }
        for (j in seq_len(M_dyn)) {
          Bj_f <- B_fac_L[[j]]
          if (any(abs(Bj_f) > 1e-14)) {
            fj <- f_dyn_r[, j]
            gm_j <- if (length(j_rwls) == 1L && j == j_rwls) 1.0 else gamma_obs
            Cf <- Cf + Bj_f * ((1.0 - gm_j) * crossprod(U_f, fj * U_f) + gm_j * crossprod(V_f, fj * V_f))
          }
        }
        eg_cf <- eigen(0.5 * (Cf + t(Cf)), symmetric = TRUE)
        k_cf <- min(D_emb_tot, sum(eg_cf$values > 1e-12))
        if (k_cf >= 1L) {
          # F_fac: k_cf x (K_poet * n_lags)
          F_fac <- t(sweep(eg_cf$vectors[, seq_len(k_cf), drop = FALSE], 2L, sqrt(eg_cf$values[seq_len(k_cf)]), "*"))
          L_sc_r <- if (!is.null(rs_sem$run_scale)) sweep(L_sc_global, 1L, rs_sem$run_scale, "*") else L_sc_global
          for (la in seq_len(n_lags)) {
            cols_la <- (la - 1L) * K_poet + seq_len(K_poet)
            emb_v <- F_fac[, cols_la, drop = FALSE] %*% t(L_sc_r)
            # Cap embedding norm at 0.99 * se_arr_r so shared variance never exceeds total trial error variance
            nrm_emb <- sqrt(colSums(emb_v^2))
            se_cap <- 0.99 * ifelse(is.finite(se_arr_r[ti, , la]), se_arr_r[ti, , la], 0.0)
            over_e <- nrm_emb > se_cap & nrm_emb > 1e-14
            if (any(over_e)) {
              emb_v[, over_e] <- sweep(emb_v[, over_e, drop = FALSE], 2L, se_cap[over_e] / nrm_emb[over_e], "*")
            }
            svec_arr_r[seq_len(k_cf), ti, , la] <- emb_v
          }
        }
      }
    }

    V_r <- NULL
    U_cent_s <- NULL
    V_cent_s <- NULL
    if (!isTRUE(keep_sem_operators)) {
      shared_error_model$runs[[r]]$U_strata <- NULL
      shared_error_model$runs[[r]]$V_obs_spec <- NULL
    }

    run_panel_blocks[[r]] <- list(
      orig_r = keep_runs[r],
      se = se_arr_r,
      tcor = tcor_arr_r,
      lvec = lvec_arr_r,
      svec = svec_arr_r
    )
  }

  list(
    unit_error_cor = NULL,
    shared_loading_vec = shared_loading_vec,
    shared_error_model = shared_error_model,
    run_panel_blocks = run_panel_blocks
  )
}

# Collapse an exact or lowrank_voxel shared_error_model from voxels to parcels
.collapse_sem_to_parcels <- function(sem, parcel_ids, vox_idx_list, w_vox_list) {
  if (is.null(sem)) return(NULL)
  P_par <- length(parcel_ids)
  V <- length(sem$unit_ids)
  n_lags <- length(sem$lags)
  L_max <- sem$L_max
  L1 <- L_max + 1L
  M_dyn <- sem$M_dyn

  # Build V x P_par weight matrix W_vp
  W_vp <- matrix(0.0, V, P_par, dimnames = list(sem$unit_ids, parcel_ids))
  for (g in seq_len(P_par)) {
    vg <- vox_idx_list[[g]]
    if (length(vg)) W_vp[vg, g] <- w_vox_list[[g]]
  }

  if (identical(sem$mode, "exact") && !is.null(sem$Gamma_stat_gated)) {
    Sig0_rob_v <- sem$R_poet * outer(sem$sig0_rob, sem$sig0_rob)
    Sig0_sd_v <- sem$R_poet * outer(sem$sig0_sd, sem$sig0_sd)
    C_rob_p <- crossprod(W_vp, Sig0_rob_v %*% W_vp)
    C_sd_p <- crossprod(W_vp, Sig0_sd_v %*% W_vp)
    sig0_rob_p <- sqrt(pmax(diag(C_rob_p), 1e-10))
    sig0_sd_p <- sqrt(pmax(diag(C_sd_p), 1e-10))
    R_poet_p <- .poet_project_cor_psd(C_sd_p / outer(sig0_sd_p, sig0_sd_p))

    Gamma_p <- array(0.0, dim = c(L1, P_par, P_par))
    for (idx_l in seq_len(L1)) {
      Gamma_p[idx_l, , ] <- crossprod(W_vp, matrix(sem$Gamma_stat_gated[idx_l, , ], V, V) %*% W_vp)
    }
    B_dyn_p <- array(0.0, dim = c(M_dyn, P_par, P_par))
    for (j in seq_len(M_dyn)) {
      B_dyn_p[j, , ] <- crossprod(W_vp, matrix(sem$B_dyn_gated[j, , ], V, V) %*% W_vp)
    }
  } else {
    # Collapse lowrank_voxel sem (using run vox_sketch for exact within-parcel local spatial correlation when present!)
    has_sk <- all(vapply(sem$runs, function(rs) !is.null(rs$vox_sketch), logical(1L)))
    if (has_sk) {
      B_rob_all <- do.call(rbind, lapply(sem$runs, function(rs) rs$vox_sketch$B_rob_sk))
      df_vec <- if (!is.null(sem$df_v_tot) && length(sem$df_v_tot) == V) {
        pmax(1.0, sem$df_v_tot)
      } else {
        rep(max(1.0, sum(vapply(sem$runs, function(rs) max(1.0, rs$m - 30.0), numeric(1L)))), V)
      }
      B_rob_vn <- sweep(B_rob_all, 2L, 1.0 / sqrt(df_vec), "*")
      C_rob_sk <- crossprod(B_rob_vn %*% W_vp)
      idio_v <- pmax(0.0, (sem$sig0_rob^2) - colSums(B_rob_vn^2))
      diag(C_rob_sk) <- diag(C_rob_sk) + as.numeric(crossprod(W_vp^2, idio_v))
      sig0_rob_p <- sqrt(pmax(diag(C_rob_sk), 1e-10))
      R0_p <- C_rob_sk / outer(sig0_rob_p, sig0_rob_p)
      R_poet_p <- poet_regularize_cor(R0_p, df_u = mean(df_vec))$R
      ratio_sd <- sem$sig0_sd / pmax(sem$sig0_rob, 1e-10)
      sig0_sd_p <- sig0_rob_p * sqrt(pmax(1.0, as.numeric(crossprod(sweep(W_vp, 2L, pmax(colSums(W_vp), 1e-12), "/"), ratio_sd^2))))
    } else {
      K_p <- if (!is.null(sem$L_poet)) ncol(sem$L_poet) else 0L
      L_sc_sd <- if (K_p > 0L) sweep(sem$L_poet, 1L, sem$sig0_sd, "*") else matrix(0.0, V, 0L)
      L_sc_rob <- if (K_p > 0L) sweep(sem$L_poet, 1L, sem$sig0_rob, "*") else matrix(0.0, V, 0L)
      idio_sd <- pmax(0.0, (sem$sig0_sd^2) - rowSums(L_sc_sd^2))
      idio_rob <- pmax(0.0, (sem$sig0_rob^2) - rowSums(L_sc_rob^2))
      C_sd_p <- tcrossprod(crossprod(W_vp, L_sc_sd)) + diag(as.numeric(crossprod(W_vp^2, idio_sd)), P_par)
      C_rob_p <- tcrossprod(crossprod(W_vp, L_sc_rob)) + diag(as.numeric(crossprod(W_vp^2, idio_rob)), P_par)
      sig0_sd_p <- sqrt(pmax(diag(C_sd_p), 1e-10))
      sig0_rob_p <- sqrt(pmax(diag(C_rob_p), 1e-10))
      R_poet_p <- .poet_project_cor_psd(C_sd_p / outer(sig0_sd_p, sig0_sd_p))
    }

    K_p <- if (!is.null(sem$L_poet)) ncol(sem$L_poet) else 0L
    sig0_stat_v <- sqrt(pmax(sem$Gamma_stat_diag[1L, ], 1e-10))
    ratio_cond <- sig0_stat_v / pmax(sem$sig0_rob, 1e-10)
    sig0_cond_p <- sig0_rob_p * sqrt(pmax(0.15, as.numeric(crossprod(sweep(W_vp, 2L, pmax(colSums(W_vp), 1e-12), "/"), ratio_cond^2))))
    L_sc <- if (K_p > 0L) sweep(sem$L_poet, 1L, sig0_stat_v, "*") else matrix(0.0, V, 0L)
    WL <- crossprod(W_vp, L_sc)
    Gamma_p <- array(0.0, dim = c(L1, P_par, P_par))
    Gamma_p[1L, , ] <- R_poet_p * outer(sig0_cond_p, sig0_cond_p)
    for (idx_l in seq_len(L1)) {
      if (idx_l >= 2L && K_p > 0L) {
        Gamma_p[idx_l, , ] <- WL %*% matrix(sem$Gamma_stat_fac[idx_l, , ], K_p, K_p) %*% t(WL)
      }
      diag_gl <- as.numeric(crossprod(W_vp^2, sem$Gamma_stat_diag[idx_l, ] - if (K_p > 0L) rowSums((L_sc %*% matrix(sem$Gamma_stat_fac[idx_l, , ], K_p, K_p)) * L_sc) else 0.0))
      if (idx_l >= 2L) diag(Gamma_p[idx_l, , ]) <- diag(Gamma_p[idx_l, , ]) + diag_gl
    }
    B_dyn_p <- array(0.0, dim = c(M_dyn, P_par, P_par))
    for (j in seq_len(M_dyn)) {
      Bj_f_part <- if (K_p > 0L) WL %*% matrix(sem$B_dyn_fac[j, , ], K_p, K_p) %*% t(WL) else matrix(0.0, P_par, P_par)
      diag_bj <- as.numeric(crossprod(W_vp^2, sem$B_dyn_diag[j, ] - if (K_p > 0L) rowSums((L_sc %*% matrix(sem$B_dyn_fac[j, , ], K_p, K_p)) * L_sc) else 0.0))
      diag(Bj_f_part) <- diag(Bj_f_part) + diag_bj
      B_dyn_p[j, , ] <- 0.5 * (Bj_f_part + t(Bj_f_part))
    }
  }
  dimnames(R_poet_p) <- list(parcel_ids, parcel_ids)

  # Collapse run U_strata and V_obs_spec / V_obs_strata per parcel
  runs_p <- lapply(sem$runs, function(rs) {
    U_p <- vector("list", P_par)
    V_p <- vector("list", P_par)
    V_spec_p <- vector("list", P_par)
    ok_p <- vector("list", P_par)
    has_any_dense_V <- FALSE
    # Memoize reconstructed stratum V_obs only for strata involved in multi-stratum parcels
    v_stratum_cache <- new.env(parent = emptyenv())
    get_su_V <- function(su, li) {
      ck <- paste0(su, ":", li)
      if (exists(ck, envir = v_stratum_cache, inherits = FALSE)) {
        return(get(ck, envir = v_stratum_cache, inherits = FALSE))
      }
      Vm <- .sem_get_V_obs(rs, su, li)
      assign(ck, Vm, envir = v_stratum_cache)
      Vm
    }
    for (g in seq_len(P_par)) {
      vg <- vox_idx_list[[g]]
      wg <- w_vox_list[[g]]
      s_vg <- rs$s_idx[vg]
      u_sg <- unique(s_vg)
      U_gl <- vector("list", n_lags)
      ok_gl <- vector("list", n_lags)
      if (length(u_sg) == 1L) {
        su1 <- u_sg[1L]
        for (li in seq_len(n_lags)) {
          U_gl[[li]] <- rs$U_strata[[su1]][[li]]
          ok_gl[[li]] <- rs$ok_strata[[su1]][[li]]
        }
        if (!is.null(rs$V_obs_spec) && length(rs$V_obs_spec) >= su1 && !is.null(rs$V_obs_spec[[su1]])) {
          V_spec_p[[g]] <- rs$V_obs_spec[[su1]]
        } else if (!is.null(rs$V_obs_strata) && length(rs$V_obs_strata) >= su1 && !is.null(rs$V_obs_strata[[su1]])) {
          V_p[[g]] <- rs$V_obs_strata[[su1]]
          has_any_dense_V <- TRUE
        }
      } else {
        V_gl <- vector("list", n_lags)
        for (li in seq_len(n_lags)) {
          U_acc <- matrix(0.0, rs$m, rs$m_target)
          V_acc <- matrix(0.0, rs$m, rs$m_target)
          ok_acc <- rep(TRUE, rs$m_target)
          for (su in u_sg) {
            w_su <- sum(wg[s_vg == su])
            U_acc <- U_acc + w_su * rs$U_strata[[su]][[li]]
            V_su <- get_su_V(su, li)
            if (!is.null(V_su)) V_acc <- V_acc + w_su * V_su
            ok_acc <- ok_acc & rs$ok_strata[[su]][[li]]
          }
          U_gl[[li]] <- U_acc
          V_gl[[li]] <- V_acc
          ok_gl[[li]] <- ok_acc
        }
        V_p[[g]] <- V_gl
        has_any_dense_V <- TRUE
      }
      U_p[[g]] <- U_gl; ok_p[[g]] <- ok_gl
    }
    rm(list = ls(envir = v_stratum_cache), envir = v_stratum_cache)
    rsc_p <- if (!is.null(rs$run_scale) && length(rs$run_scale) == V) {
      W_nrm <- sweep(W_vp, 2L, pmax(colSums(W_vp), 1e-12), "/")
      sqrt(pmax(1e-8, as.numeric(crossprod(W_nrm, rs$run_scale^2))))
    } else rep(1.0, P_par)
    list(
      m = rs$m, rows = rs$rows, m_target = rs$m_target, s_idx = seq_len(P_par),
      U_strata = U_p,
      V_obs_strata = if (has_any_dense_V) V_p else NULL,
      V_obs_spec = V_spec_p,
      ok_strata = ok_p,
      e_task = rs$e_task, E_cov_env = rs$E_cov_env, lag_pairs = rs$lag_pairs,
      run_scale = rsc_p
    )
  })

  list(
    version = 3L,
    mode = "exact",
    unit_ids = parcel_ids,
    lags = sem$lags,
    run_ids = sem$run_ids,
    K_reg = sem$K_reg,
    M_dyn = sem$M_dyn,
    L_max = L_max,
    j_rwls = sem$j_rwls,
    vc_col_idx = sem$vc_col_idx,
    gamma_obs = sem$gamma_obs,
    w_res_global = sem$w_res_global,
    w_ltz_global = sem$w_ltz_global,
    R_poet = R_poet_p,
    poet_K = sem$poet_K,
    sig0_sd = sig0_sd_p,
    sig0_rob = sig0_rob_p,
    Gamma_stat_gated = Gamma_p,
    B_dyn_gated = B_dyn_p,
    runs = runs_p
  )
}

#' Aggregate a Voxel-Level MEDuSA Trial Panel to Parcels / ROIs
#'
#' Collapses a voxel-level \code{\link{decon_epoch_regression}} output (or stacked
#' trial-by-voxel \code{data.table}) into a parcel-level panel while propagating
#' shared cross-voxel and cross-parcel measurement-error vectors
#' (\code{shared_noise_vec}), cross-trial correlations (\code{trial_cor_vec}),
#' cross-lag embeddings (\code{lag_noise_vec}), exact parcel \code{se_demixed},
#' Empirical-Bayes \code{tau2_bio} / \code{precision_weight}, and any attached
#' \code{shared_error_model} for downstream \code{\link{decon_connectivity_repair}}
#' or \code{\link{mixed_by}} analyses.
#'
#' @param x A voxel-level \code{\link{decon_epoch_regression}} result list, a
#'   trial-level \code{data.frame}/\code{data.table} (including CSV/Parquet panels
#'   read via \code{data.table::fread} or \code{medusa_read_table}), a character
#'   file path (or vector of paths), or a list of per-subject results.
#' @param parcel_groups Either a named character/factor vector mapping voxel IDs
#'   to parcel labels, an unnamed vector matching \code{voxel_ids} order, or a
#'   \code{data.frame} containing voxel and parcel mapping columns.
#' @param parcel_weights Weighting rule within each parcel: \code{"auto"}
#'   (inverse squared \code{se_demixed} with 10\% median floor), \code{"equal"},
#'   or \code{"supplied"}.
#' @param weights Optional named numeric vector of voxel weights when
#'   \code{parcel_weights = "supplied"}.
#' @param voxel_col Name of the voxel column in the input panel (default \code{"voxel"}).
#' @param parcel_col Name of the output parcel column (default \code{"parcel"}).
#' @param id_col,run_col,trial_col,lag_col Subject, run, trial, and lag column names.
#'
#' @return If \code{x} is a \code{decon_epoch_regression} result list, an updated
#'   parcel-level result list with \code{panel}, \code{parcel_weights},
#'   \code{unit_error_cor}, and \code{shared_error_model}. If \code{x} is a
#'   \code{data.frame}/\code{data.table}, a parcel-aggregated \code{data.table}.
#' @details
#'   When parcel assignments are fixed prior to Stage 3, passing
#'   \code{parcel_groups} directly to \code{\link{decon_epoch_regression}}
#'   (\code{aggregate_by_parcel = TRUE}) is fastest because Stage-3 de-mixing and
#'   exact \eqn{P \times P} POET covariance regression run once on the parcel
#'   series. Use \code{aggregate_decon_panel()} when you have already fit a
#'   voxelwise panel (\code{aggregate_by_parcel = FALSE}, including whole-brain
#'   \code{lowrank_voxel} panels or saved RDS/Parquet/CSV tables) and want to
#'   collapse voxels into one or more parcellations post-hoc without re-running
#'   deconvolution: intra-parcel voxel error correlations are propagated via the
#'   vector norms \eqn{\|\sum_{v \in g} w_v \mathbf{s}_{v,i}\|_2} of
#'   \code{shared_noise_vec} (or the attached \code{shared_error_model}) so
#'   parcel \code{se_demixed} and inter-parcel error covariances remain
#'   calibrated for \code{\link{decon_connectivity_repair}} and
#'   \code{\link{mixed_by}}.
#' @seealso \code{\link{decon_epoch_regression}}, \code{\link{decon_connectivity_repair}},
#'   \code{\link{mixed_by}}
#' @export
aggregate_decon_panel <- function(
  x,
  parcel_groups,
  parcel_weights = c("auto", "equal", "supplied"),
  weights = NULL,
  voxel_col = "voxel",
  parcel_col = "parcel",
  id_col = "id",
  run_col = "run",
  trial_col = "trial",
  lag_col = "evt_time"
) {
  parcel_weights <- match.arg(parcel_weights)

  # Handle file paths (single path or vector of per-subject paths)
  if (is.character(x)) {
    if (length(x) == 1L) {
      x <- medusa_read_table(x)
    } else if (length(x) > 1L) {
      return(lapply(x, aggregate_decon_panel,
        parcel_groups = parcel_groups, parcel_weights = parcel_weights, weights = weights,
        voxel_col = voxel_col, parcel_col = parcel_col, id_col = id_col,
        run_col = run_col, trial_col = trial_col, lag_col = lag_col
      ))
    }
  }

  # Handle list of per-subject results/panels recursively
  if (is.list(x) && !is.data.frame(x) && is.null(x$panel)) {
    return(lapply(x, aggregate_decon_panel,
      parcel_groups = parcel_groups, parcel_weights = parcel_weights, weights = weights,
      voxel_col = voxel_col, parcel_col = parcel_col, id_col = id_col,
      run_col = run_col, trial_col = trial_col, lag_col = lag_col
    ))
  }

  is_fit_obj <- is.list(x) && !is.data.frame(x) && !is.null(x$panel)
  p_in <- if (is_fit_obj) x$panel else x
  if (!is.data.frame(p_in)) {
    stop("`x` must be a `decon_epoch_regression(..., return_panel = TRUE)` result, a panel data.frame, or a file path.")
  }
  sem_in <- if (is_fit_obj && !is.null(x$shared_error_model)) {
    x$shared_error_model
  } else {
    attr(p_in, "shared_error_model")
  }
  if (!is.null(sem_in) && is.null(sem_in$R_poet)) {
    sem_in$R_poet <- if (is_fit_obj) x$unit_error_cor else attr(p_in, "unit_error_cor")
  }
  dt <- restore_panel_vec_cols(shallow_panel_dt(p_in))
  if (!(voxel_col %in% names(dt))) {
    stop("Column '", voxel_col, "' not found in panel.")
  }

  vox_u <- if (!is.null(sem_in)) as.character(sem_in$unit_ids) else unique(as.character(dt[[voxel_col]]))

  # Resolve voxel -> parcel map
  supplied_w_map <- NULL
  if (is.data.frame(parcel_groups)) {
    v_c <- intersect(c(voxel_col, "voxel", "unit"), names(parcel_groups))[1L]
    p_c <- intersect(c(parcel_col, "parcel", "region", "group"), names(parcel_groups))[1L]
    if (is.na(v_c) || is.na(p_c)) {
      stop("`parcel_groups` data.frame must contain voxel and parcel/region columns.")
    }
    pg_map <- stats::setNames(as.character(parcel_groups[[p_c]]), as.character(parcel_groups[[v_c]]))
    if ("weight" %in% names(parcel_groups)) {
      supplied_w_map <- stats::setNames(as.numeric(parcel_groups[["weight"]]), as.character(parcel_groups[[v_c]]))
    }
  } else {
    pg_chr <- as.character(parcel_groups)
    if (!is.null(names(parcel_groups)) && any(nzchar(names(parcel_groups)))) {
      pg_map <- stats::setNames(pg_chr, names(parcel_groups))
    } else if (length(pg_chr) == length(vox_u)) {
      pg_map <- stats::setNames(pg_chr, vox_u)
    } else {
      stop("Unnamed `parcel_groups` must have length equal to number of voxels (", length(vox_u), ").")
    }
  }
  if (!is.null(weights)) {
    if (!is.null(names(weights))) {
      supplied_w_map <- stats::setNames(as.numeric(weights), names(weights))
    } else if (length(weights) == length(vox_u)) {
      supplied_w_map <- stats::setNames(as.numeric(weights), vox_u)
    }
  }

  dt[, .parcel_tmp := unname(pg_map[as.character(get(voxel_col))])]
  dt <- dt[!is.na(.parcel_tmp) & nzchar(.parcel_tmp)]
  if (!nrow(dt)) stop("No panel rows matched `parcel_groups`.")
  parcel_ids <- unique(dt$.parcel_tmp)
  P_par <- length(parcel_ids)

  has_id <- id_col %in% names(dt)
  if (!has_id) dt[, (id_col) := ".single_subj"]

  # Compute normalized within-parcel voxel weights per subject
  if (identical(parcel_weights, "equal") || !("se_demixed" %in% names(dt))) {
    w_dt <- unique(dt[, c(id_col, voxel_col, ".parcel_tmp"), with = FALSE])
    w_dt[, .w_raw := 1.0]
  } else if (identical(parcel_weights, "supplied")) {
    if (is.null(supplied_w_map)) stop("`parcel_weights = 'supplied'` requires `weights` or a `weight` column in `parcel_groups`.")
    w_dt <- unique(dt[, c(id_col, voxel_col, ".parcel_tmp"), with = FALSE])
    w_dt[, .w_raw := pmax(0.0, unname(supplied_w_map[as.character(get(voxel_col))]))]
    w_dt[!is.finite(.w_raw) | .w_raw <= 0, .w_raw := 1.0]
  } else {
    w_dt <- dt[, list(
      .s2_bar = mean(se_demixed^2, na.rm = TRUE)
    ), by = c(id_col, voxel_col, ".parcel_tmp")]
    w_dt[!is.finite(.s2_bar) | .s2_bar <= 0, .s2_bar := 1.0]
    w_dt[, .w_raw := {
      med_s2 <- stats::median(.s2_bar, na.rm = TRUE)
      1.0 / pmax(.s2_bar, 0.10 * max(med_s2, 1e-8))
    }, by = c(id_col, ".parcel_tmp")]
  }
  w_dt[, .w_norm := .w_raw / sum(.w_raw), by = c(id_col, ".parcel_tmp")]
  dt <- merge(dt, w_dt[, c(id_col, voxel_col, ".w_norm"), with = FALSE], by = c(id_col, voxel_col), sort = FALSE)

  # Aggregate numeric & list-vector columns per (id, run, trial, lag, parcel)
  grp_keys <- c(id_col, run_col, trial_col, lag_col, ".parcel_tmp")
  sig_cols <- intersect(
    c("decon_raw", "decon_demixed", "decon_eb", "decon_demixed_whitened", "decon_eb_whitened"),
    names(dt)
  )
  has_svec <- "shared_noise_vec" %in% names(dt)
  has_lvec <- "lag_noise_vec" %in% names(dt)
  has_tcor <- "trial_cor_vec" %in% names(dt)
  has_tres <- "trial_res_vec" %in% names(dt)
  has_se <- "se_demixed" %in% names(dt)
  has_se_w <- "se_whitened" %in% names(dt)
  has_se_raw <- "se_raw" %in% names(dt)
  has_ac1 <- "error_ac1" %in% names(dt)

  carry_cols <- setdiff(
    names(dt),
    c(grp_keys, voxel_col, parcel_col, ".w_norm", sig_cols,
      "se_raw", "se_demixed", "se_whitened", "reliability_trial",
      "precision_weight", "precision_weight_cohort", "precision_weight_op",
      "precision_weight_raw", "error_ac1", "tau2_bio", "shared_noise_loading",
      "shared_noise_vec", "lag_noise_vec", "trial_cor_vec", "trial_res_vec")
  )

  agg_vec_weighted <- function(vlist, w) {
    lens <- vapply(vlist, length, integer(1L))
    d <- max(c(0L, lens))
    if (d == 0L) return(numeric(0L))
    acc <- numeric(d)
    for (i in seq_along(vlist)) {
      vi <- as.numeric(vlist[[i]])
      if (length(vi) == d && all(is.finite(vi))) acc <- acc + w[i] * vi
    }
    acc
  }

  out_dt <- dt[, {
    wv <- .w_norm / sum(.w_norm)
    res <- list()
    for (sc in sig_cols) {
      vals <- as.numeric(get(sc))
      ok <- is.finite(vals)
      res[[sc]] <- if (any(ok)) sum(wv[ok] * vals[ok]) / sum(wv[ok]) else NA_real_
    }
    u_bar <- if (has_svec) agg_vec_weighted(shared_noise_vec, wv) else numeric(0L)
    if (has_se) {
      s2_v <- as.numeric(se_demixed)^2
      u2_v <- if (has_svec && length(u_bar) > 0L) {
        vapply(shared_noise_vec, function(uv) sum(as.numeric(uv)^2), numeric(1L))
      } else numeric(length(s2_v))
      idio_v <- pmax(0.0, ifelse(is.finite(s2_v), s2_v, 0.0) - u2_v)
      s2_par <- sum(u_bar^2) + sum((wv^2) * idio_v)
      res[["se_demixed"]] <- sqrt(max(s2_par, 1e-12))
      if (has_se_w) {
        sw2_v <- as.numeric(se_whitened)^2
        ok_sw <- is.finite(sw2_v) & is.finite(s2_v) & (s2_v > 0)
        ratio_w <- if (any(ok_sw)) sum(wv[ok_sw] * (sw2_v[ok_sw] / s2_v[ok_sw])) / sum(wv[ok_sw]) else 1.0
        res[["se_whitened"]] <- sqrt(max(s2_par * max(0.05, ratio_w), 1e-12))
      }
    } else if (has_se_w) {
      sw_v <- as.numeric(se_whitened)^2
      res[["se_whitened"]] <- sqrt(max(sum((wv^2) * ifelse(is.finite(sw_v), sw_v, 0.0)), 1e-12))
    }
    if (has_se_raw) {
      sr_v <- as.numeric(se_raw)^2
      res[["se_raw"]] <- sqrt(max(sum((wv^2) * ifelse(is.finite(sr_v), sr_v, 0.0)), 1e-12))
    }
    if (has_ac1) {
      ac_v <- as.numeric(error_ac1)
      ok_a <- is.finite(ac_v)
      res[["error_ac1"]] <- if (any(ok_a)) sum(wv[ok_a] * ac_v[ok_a]) / sum(wv[ok_a]) else 0.0
    }
    if (has_svec) res[["shared_noise_vec"]] <- list(u_bar)
    if (has_tcor) res[["trial_cor_vec"]] <- list(agg_vec_weighted(trial_cor_vec, wv))
    if (has_tres) res[["trial_res_vec"]] <- list(agg_vec_weighted(trial_res_vec, wv))
    if (has_lvec) {
      l_bar <- agg_vec_weighted(lag_noise_vec, wv)
      if (length(l_bar) > 0L && has_se && sum(l_bar^2) > 1e-16) {
        l_bar <- l_bar * (res[["se_demixed"]] / sqrt(sum(l_bar^2)))
      }
      res[["lag_noise_vec"]] <- list(l_bar)
    }
    for (cc in carry_cols) {
      res[[cc]] <- get(cc)[1L]
    }
    res
  }, by = grp_keys]

  data.table::setnames(out_dt, ".parcel_tmp", parcel_col)
  if (parcel_col != "voxel" && !("voxel" %in% names(out_dt))) {
    out_dt[, voxel := get(parcel_col)]
  }
  data.table::setorderv(out_dt, c(id_col, lag_col, parcel_col, run_col, trial_col))

  # If shared_error_model is attached (single-subject fit or panel), collapse it and refresh exact parcel SEs/vectors!
  sem_par <- NULL
  R_poet_par <- NULL
  p_weights_out <- NULL
  has_operators <- length(sem_in$runs) > 0L &&
    all(vapply(sem_in$runs, function(run) !is.null(run$U_strata), logical(1L)))
  if (has_operators && length(unique(out_dt[[id_col]])) == 1L) {
    vox_idx_l <- stats::setNames(vector("list", P_par), parcel_ids)
    w_vox_l <- stats::setNames(vector("list", P_par), parcel_ids)
    for (g in seq_len(P_par)) {
      sub_w <- w_dt[.parcel_tmp == parcel_ids[g]]
      m_v <- match(as.character(sub_w[[voxel_col]]), sem_in$unit_ids)
      ok_m <- !is.na(m_v)
      vox_idx_l[[g]] <- m_v[ok_m]
      wv_g <- sub_w$.w_norm[ok_m]
      w_vox_l[[g]] <- wv_g / sum(wv_g)
    }
    p_weights_out <- w_vox_l
    sem_par <- .collapse_sem_to_parcels(sem_in, parcel_ids, vox_idx_l, w_vox_l)
    R_poet_par <- sem_par$R_poet
    sh_load_par <- compute_shared_loading_from_cor(R_poet_par, parcel_ids)
    out_dt[, shared_noise_loading := unname(sh_load_par[as.character(get(parcel_col))])]

    # Refresh parcel se_demixed, trial_cor_vec, and shared_noise_vec from exact collapsed sem_par!
    n_lags_p <- length(sem_par$lags)
    K_tcor <- 4L
    D_emb_p <- min(24L, max(2L, P_par * n_lags_p))
    key_p <- paste(as.character(out_dt[[run_col]]), as.character(out_dt[[parcel_col]]),
                   sprintf("%.6f", as.numeric(out_dt[[lag_col]])), sep = "\r")
    row_lk <- split(seq_len(nrow(out_dt)), key_p)
    se_p_col <- as.numeric(out_dt$se_demixed)
    tcor_p_col <- if ("trial_cor_vec" %in% names(out_dt)) out_dt$trial_cor_vec else replicate(nrow(out_dt), numeric(K_tcor), simplify = FALSE)
    svec_p_col <- replicate(nrow(out_dt), numeric(D_emb_p), simplify = FALSE)

    for (ri in seq_along(sem_par$runs)) {
      rs_p <- sem_par$runs[[ri]]
      r_lbl <- as.character(sem_par$run_ids[ri])
      m_t <- rs_p$m_target
      U_cs <- lapply(seq_len(P_par), function(g) {
        lapply(seq_len(n_lags_p), function(li) {
          ok_t <- rs_p$ok_strata[[g]][[li]]
          Uo <- matrix(0.0, rs_p$m, m_t)
          if (!is.null(ok_t) && sum(ok_t) > 1L) {
            mok <- sum(ok_t); Qt <- diag(mok) - matrix(1.0 / mok, mok, mok)
            Uo[, ok_t] <- (rs_p$U_strata[[g]][[li]][, ok_t, drop = FALSE] %*% Qt) / sqrt(1.0 - 1.0 / mok)
          } else if (!is.null(ok_t) && sum(ok_t) == 1L) Uo[, ok_t] <- rs_p$U_strata[[g]][[li]][, ok_t, drop = FALSE]
          Uo
        })
      })
      V_cs <- lapply(seq_len(P_par), function(g) vector("list", n_lags_p))
      s2_p_arr <- array(NA_real_, dim = c(m_t, P_par, n_lags_p))
      for (g in seq_len(P_par)) {
        for (li in seq_len(n_lags_p)) {
          ok_t <- rs_p$ok_strata[[g]][[li]]
          Vu_full <- .sem_get_V_obs(rs_p, g, li)
          Vo <- matrix(0.0, rs_p$m, m_t)
          if (!is.null(Vu_full) && !is.null(ok_t) && sum(ok_t) > 1L) {
            mok <- sum(ok_t); Qt <- diag(mok) - matrix(1.0 / mok, mok, mok)
            Vo[, ok_t] <- (Vu_full[, ok_t, drop = FALSE] %*% Qt) / sqrt(1.0 - 1.0 / mok)
          } else if (!is.null(Vu_full) && !is.null(ok_t) && sum(ok_t) == 1L) {
            Vo[, ok_t] <- Vu_full[, ok_t, drop = FALSE]
          }
          V_cs[[g]][[li]] <- Vo
          if (is.null(ok_t) || !any(ok_t)) next
          Uc <- U_cs[[g]][[li]][, ok_t, drop = FALSE]; Vc <- Vo[, ok_t, drop = FALSE]
          vb <- pmax(1e-10, medusa_eval_sem_bilinear(Uc, Uc, Vc, Vc, rs_p, sem_par, g, g, stat_floor = TRUE))
          vd <- pmax(0.15 * vb, medusa_eval_sem_bilinear(Uc, Uc, Vc, Vc, rs_p, sem_par, g, g, stat_floor = FALSE))
          s2f <- rep(NA_real_, m_t); s2f[ok_t] <- vd
          s2_p_arr[, g, li] <- s2f
          tc_m <- matrix(0.0, K_tcor, m_t)
          if (m_t >= 2L) {
            Uu <- rs_p$U_strata[[g]][[li]]; Vu <- Vu_full
            vub <- pmax(1e-12, medusa_eval_sem_bilinear(Uu, Uu, Vu, Vu, rs_p, sem_par, g, g, stat_floor = TRUE))
            vud <- pmax(0.15 * vub, medusa_eval_sem_bilinear(Uu, Uu, Vu, Vu, rs_p, sem_par, g, g, stat_floor = FALSE))
            for (kd in seq_len(min(K_tcor, m_t - 1L))) {
              ia <- seq_len(m_t - kd); ib <- ia + kd; okab <- ok_t[ia] & ok_t[ib]
              if (any(okab)) {
                ck <- medusa_eval_sem_bilinear(Uu[, ia[okab], drop = FALSE], Uu[, ib[okab], drop = FALSE],
                                               Vu[, ia[okab], drop = FALSE], Vu[, ib[okab], drop = FALSE], rs_p, sem_par, g, g)
                tc_m[kd, ia[okab]] <- pmin(0.95, pmax(-0.95, ck / sqrt(pmax(1e-20, vud[ia[okab]] * vud[ib[okab]]))))
              }
            }
          }
          Vu_full <- NULL
          lk <- paste(r_lbl, parcel_ids[g], sprintf("%.6f", sem_par$lags[li]), sep = "\r")
          hr <- row_lk[[lk]]
          if (!is.null(hr) && length(hr) == m_t) {
            otr <- match(out_dt[[trial_col]][hr], seq_len(m_t))
            se_p_col[hr] <- sqrt(s2f[otr])
            tcor_p_col[hr] <- lapply(otr, function(ti) as.numeric(tc_m[, ti]))
          }
        }
      }
      if (P_par >= 2L) {
        q_tot <- P_par * n_lags_p
        G_s <- lapply(seq_len(sem_par$L_max + 1L), function(il) matrix(sem_par$Gamma_stat_gated[il, , ], P_par, P_par))
        B_d <- lapply(seq_len(sem_par$M_dyn), function(j) matrix(sem_par$B_dyn_gated[j, , ], P_par, P_par))
        f_dr <- cbind(rs_p$e_task, rs_p$E_cov_env)
        gm_vec_p <- rep(sem_par$gamma_obs, sem_par$M_dyn)
        if (!is.null(sem_par$j_rwls) && length(sem_par$j_rwls) == 1L) gm_vec_p[sem_par$j_rwls] <- 1.0
        rsc_p_vec <- if (!is.null(rs_p$run_scale)) as.numeric(rs_p$run_scale) else numeric(0L)
        map_p_idx1 <- seq_len(P_par)
        emb_p <- array(0.0, dim = c(D_emb_p, q_tot, m_t))
        Ut <- matrix(0.0, rs_p$m, q_tot); Vt <- matrix(0.0, rs_p$m, q_tot)
        for (ti in seq_len(m_t)) {
          for (la in seq_len(n_lags_p)) {
            for (g in seq_len(P_par)) {
              ck <- (la - 1L) * P_par + g
              Ut[, ck] <- U_cs[[g]][[la]][, ti]; Vt[, ck] <- V_cs[[g]][[la]][, ti]
            }
          }
          s2_ti_p <- matrix(s2_p_arr[ti, , ], nrow = P_par, ncol = n_lags_p)
          s2_ti_p[!is.finite(s2_ti_p)] <- 0.0
          Ci <- poet_build_trial_Ci_cpp(
            Ut, Vt, map_p_idx1, G_s, B_d, rs_p$lag_pairs, f_dr, gm_vec_p,
            rsc_p_vec, s2_ti_p, n_lags_p, P_par, sem_par$L_max
          )
          emb_p[, , ti] <- .extract_psd_factors(Ci, D_emb_p, nC = P_par, n_lags = n_lags_p)
        }
        for (g in seq_len(P_par)) {
          for (la in seq_len(n_lags_p)) {
            ra <- (la - 1L) * P_par + g
            lk <- paste(r_lbl, parcel_ids[g], sprintf("%.6f", sem_par$lags[la]), sep = "\r")
            hr <- row_lk[[lk]]
            if (!is.null(hr) && length(hr) == m_t) {
              otr <- match(out_dt[[trial_col]][hr], seq_len(m_t))
              svec_p_col[hr] <- lapply(otr, function(ti) as.numeric(emb_p[, ra, ti]))
            }
          }
        }
      }
      U_cs <- NULL
      V_cs <- NULL
    }
    if (has_se_w && "se_demixed" %in% names(out_dt)) {
      old_se_d <- pmax(as.numeric(out_dt$se_demixed), 1e-12)
      old_se_w <- as.numeric(out_dt$se_whitened)
      data.table::set(out_dt, j = "se_whitened", value = old_se_w * (se_p_col / old_se_d))
    }
    data.table::set(out_dt, j = "se_demixed", value = se_p_col)
    data.table::set(out_dt, j = "trial_cor_vec", value = tcor_p_col)
    data.table::set(out_dt, j = "shared_noise_vec", value = svec_p_col)
  } else if ("shared_noise_vec" %in% names(out_dt)) {
    # Populate approximate scalar shared_noise_loading on bare stacked data.table
    out_dt[, shared_noise_loading := {
      u2 <- vapply(shared_noise_vec, function(uv) sum(as.numeric(uv)^2), numeric(1L))
      s2 <- pmax(se_demixed^2, 1e-12)
      sqrt(pmin(0.99, pmax(0.0, mean(u2 / s2, na.rm = TRUE))))
    }, by = c(id_col, parcel_col)]
  }

  # Refresh parcel-level tau2_bio, reliability_trial, decon_eb, precision_weight, precision_weight_cohort, and precision_weight_op
  if (all(c("decon_demixed", "se_demixed") %in% names(out_dt))) {
    out_dt[, c("tau2_bio", "reliability_trial", "decon_eb", "precision_weight", "precision_weight_cohort", "precision_weight_op") := {
      y_c <- decon_demixed - stats::ave(decon_demixed, get(run_col), FUN = function(z) mean(z, na.rm = TRUE))
      s2 <- se_demixed^2
      ok <- is.finite(y_c) & is.finite(s2) & (s2 > 0)
      if (any(ok)) {
        t2 <- max(0.0, mean(y_c[ok]^2) - mean(s2[ok]))
        fl <- 0.10 * stats::median(s2[ok])
        rel <- t2 / pmax(t2 + s2, 1e-12)
        mu_r <- stats::ave(decon_demixed, get(run_col), FUN = function(z) mean(z, na.rm = TRUE))
        eb_v <- mu_r + rel * y_c
        pw_c <- 1.0 / pmax(t2 + fl + s2, 1e-12)
        pw <- pw_c / mean(pw_c[ok])
        pw_op_raw <- 1.0 / pmax(fl + s2, 1e-12)
        pw_op <- pw_op_raw / mean(pw_op_raw[ok])
        list(rep(t2, .N), rel, eb_v, pw, pw_c, pw_op)
      } else {
        list(rep(0.0, .N), rep(0.0, .N), decon_demixed, rep(1.0, .N), rep(1.0, .N), rep(1.0, .N))
      }
    }, by = c(id_col, parcel_col, lag_col)]
  }

  if (!has_id) out_dt[, (id_col) := NULL]

  attr(out_dt, "tau2_mode_used") <- "marginal"
  attr(out_dt, "tau2_covariates") <- character(0L)
  for (at_nm in c("tr", "demix_target_trials")) {
    if (!is.null(attr(p_in, at_nm))) attr(out_dt, at_nm) <- attr(p_in, at_nm)
  }
  if (!is.null(sem_par)) sem_par$R_poet <- NULL
  if (!is_fit_obj) {
    attr(out_dt, "unit_error_cor") <- R_poet_par
    attr(out_dt, "shared_error_model") <- sem_par
  }
  out_dt <- data.table::setalloccol(out_dt)

  if (is_fit_obj) {
    res_obj <- x
    res_obj$panel <- out_dt
    res_obj$parcel_weights <- p_weights_out
    res_obj$unit_error_cor <- R_poet_par
    res_obj$shared_error_model <- sem_par
    if (!is.null(res_obj$settings)) res_obj$settings$aggregate_by_parcel <- TRUE
    return(res_obj)
  }
  out_dt
}
