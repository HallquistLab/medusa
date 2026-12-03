test_that("v3 perf/safeguards: Stage A singular-value parity, Stage D Gamma_mlag vectorization, Stage E PSD repair, and sub-stage timers", {
  set.seed(20261201L)

  # 1. The normalized design basis matches SVD projector Q Q' on full-rank and collinear matrices
  m <- 180L; p <- 40L
  X_full <- matrix(stats::rnorm(m * p), m, p)
  X_collin <- cbind(X_full[, 1:25], X_full[, 1:10] %*% matrix(stats::rnorm(100L), 10L, 10L), 0.0)
  for (Xm in list(X_full, X_collin)) {
    cb <- .hrf_design_space(Xm, basis = TRUE)
    nrm <- sqrt(colSums(Xm^2)); nrm[nrm == 0] <- 1.0
    sv <- hrf_safe_svd(sweep(Xm, 2L, nrm, "/"), nv = 0L)
    rk_ref <- sum(sv$d > 1e-8 * sv$d[1L])
    Q_ref <- sv$u[, seq_len(rk_ref), drop = FALSE]
    expect_equal(cb$rk, rk_ref)
    expect_lt(max(abs(tcrossprod(cb$Q) - tcrossprod(Q_ref))), 1e-13)
    expect_lt(max(abs(crossprod(cb$Q) - diag(rk_ref))), 1e-13)
  }

  X <- rbind(diag(10) * (1.5e-8 * sqrt(10)), matrix(0, 70, 10))
  X[1, ] <- 1
  expect_equal(.hrf_design_space(X, basis = TRUE)$rk, 9L)
  design <- hrf_build_noise_mean_design(80, NULL, 1, 0, 1, X, rep(TRUE, 80))
  expect_equal(design$df_nominal, 71L)

  # 2. .poet_top_left_basis matches SVD truncated left singular subspace for p <= m and p > m
  for (dims in list(c(160L, 45L), c(45L, 90L))) {
    A <- matrix(stats::rnorm(dims[1L] * dims[2L]), dims[1L], dims[2L])
    # Inject decaying singular spectrum across sv_tol = 0.12
    sv0 <- svd(A)
    k0 <- min(dims)
    d_inj <- c(seq(5.0, 1.0, length.out = 10L), seq(0.4, 0.01, length.out = k0 - 10L))
    A_s <- sv0$u %*% (d_inj * t(sv0$v))
    A_s <- sweep(A_s, 2L, sqrt(colSums(A_s^2)), "/")
    tb <- .poet_top_left_basis(A_s, sv_tol = 0.12, rk_max = 12L)
    sv_ref <- hrf_safe_svd(A_s, nv = 0L)
    n_want_ref <- sum(sv_ref$d > 0.12 * sv_ref$d[1L])
    rk_ref <- min(12L, n_want_ref)
    U_ref <- sv_ref$u[, seq_len(rk_ref), drop = FALSE]
    expect_equal(tb$n_want, n_want_ref)
    expect_equal(tb$rk, rk_ref)
    expect_lt(max(abs(tcrossprod(tb$U) - tcrossprod(U_ref))), 1e-12)
  }

  # 3. Stage E PSD repair on np > 512 with genuine mild negative eigenvalue (-0.015..-0.04) and large negative (-0.25)
  np_hi <- 540L
  L_f <- matrix(stats::rnorm(np_hi * 6L, sd = 0.25), np_hi, 6L)
  R_base <- stats::cov2cor(tcrossprod(L_f) + 0.05 * diag(np_hi))
  eg_b <- eigen(R_base, symmetric = TRUE)
  Q_top <- eg_b$vectors[, 1:6, drop = FALSE]
  u_deloc <- rep(c(1.0, -1.0), length.out = np_hi)
  u_deloc <- u_deloc - Q_top %*% crossprod(Q_top, u_deloc)
  u_deloc <- as.numeric(u_deloc / sqrt(sum(u_deloc^2)))
  lam_u <- as.numeric(crossprod(u_deloc, R_base %*% u_deloc))
  C_mild <- R_base - (lam_u + 0.015) * tcrossprod(u_deloc)
  diag(C_mild) <- 1.0
  min_ev_mild <- min(eigen(C_mild, symmetric = TRUE, only.values = TRUE)$values)
  expect_lt(min_ev_mild, -0.005)
  expect_gt(min_ev_mild, -0.049)
  F_mild <- poet_extract_psd_factors_cpp(C_mild, 8L, 180L, 3L)
  expect_equal(dim(F_mild), c(8L, np_hi))
  expect_true(all(is.finite(F_mild)))
  expect_gt(sum(F_mild^2), 1.0)
  # Strongly indefinite (-0.25): falls back safely to poet_safe_eig_sym
  C_bad <- R_base - (lam_u + 0.25) * tcrossprod(u_deloc)
  diag(C_bad) <- 1.0
  expect_lt(min(eigen(C_bad, symmetric = TRUE, only.values = TRUE)$values), -0.10)
  F_bad <- poet_extract_psd_factors_cpp(C_bad, 8L, 180L, 3L)
  expect_equal(dim(F_bad), c(8L, np_hi))
  expect_true(all(is.finite(F_bad)))

  # 4. Sub-stage POET timers emit expected markers under medusa.profile_memory = TRUE
  tr <- 1.0; n_t <- 140L; n_tr <- 18L; n_v <- 12L
  v_ids <- sprintf("vx%02d", seq_len(n_v))
  p_grp <- stats::setNames(rep(sprintf("P%02d", 1:4), each = 3L), v_ids)
  lib <- hrf_library(tr, peak_delays = 6.0, dispersions = 1.0, undershoot_ratios = 6)
  b_t <- e_t <- list()
  for (r in 1:2) {
    rn <- paste0("run", r)
    tev <- cumsum(c(6.0, stats::runif(n_tr - 1L, 4.5, 6.2)))
    sh <- as.numeric(stats::arima.sim(list(ar = c(0.55, 0.20)), n = n_t, sd = 0.4))
    ym <- matrix(100 + stats::rnorm(n_t * n_v, sd = 0.25), n_t, n_v, dimnames = list(NULL, v_ids)) + sh
    b_t[[rn]] <- ym
    e_t[[rn]] <- data.frame(onset = tev, duration = 0.0, condition = "fb")
  }
  fh_t <- estimate_crossrun_hrf(b_t, e_t, tr, lib, pooling = "voxel", noise_model = "ar1")
  dc_t <- deconvolve_crossrun_hrf(b_t, fh_t, lambda = 0.6, scaling = "noise_sd", penalty = "sobolev")
  msgs <- character(0L)
  rg_t <- withr::with_options(list(medusa.profile_memory = TRUE), withCallingHandlers(
    decon_epoch_regression(
      dc_t, covariates = NULL, events = e_t, target_condition = "fb",
      lags = c(0, 1), restore_scale = TRUE, aggregate_by_parcel = TRUE,
      parcel_groups = p_grp, return_panel = TRUE
    ),
    message = function(m_cond) {
      msgs <<- c(msgs, conditionMessage(m_cond))
      invokeRestart("muffleMessage")
    }
  ))
  expect_true(any(grepl("POET Stage A done", msgs, fixed = TRUE)))
  expect_true(any(grepl("POET Stage B cor/POET done", msgs, fixed = TRUE)))
  expect_true(any(grepl("POET Stage C diag designs done", msgs, fixed = TRUE)))
  expect_true(any(grepl("POET Stage C mlag/gamma done", msgs, fixed = TRUE)))
  expect_true(any(grepl("POET Stage D diag fit done", msgs, fixed = TRUE)))
  expect_true(any(grepl("POET Stage D done", msgs, fixed = TRUE)))
  expect_true(any(grepl("large_repairs=", msgs, fixed = TRUE)))
  # Verify vectorized Gamma_mlag symmetry & finiteness
  expect_true(all(is.finite(rg_t$shared_error_model$Gamma_stat_gated)))
  for (l in seq_len(dim(rg_t$shared_error_model$Gamma_stat_gated)[1L])) {
    Gl <- rg_t$shared_error_model$Gamma_stat_gated[l, , ]
    expect_lt(max(abs(Gl - t(Gl))), 1e-14)
  }
})

test_that("Stage E preserves the shared covariance on a mildly indefinite large block", {
  n <- 540L
  C <- diag(n)
  C[1:3, 1:3] <- -0.515
  diag(C) <- 1
  C <- 0.998 * C + 0.002
  factors <- poet_extract_psd_factors_cpp(C, 8L, 180L, 3L)
  # Reference result from the original 1e-3 inverse / spectral repair.
  # The larger-ridge shortcut changes this covariance to -0.29723.
  expect_lt(abs(sum(factors[, 1L] * factors[, 2L]) - (-0.28199767)), 1e-5)
})

test_that("Stage E counters distinguish successful inversions and spectral repairs", {
  n <- 513L
  counts <- function(C) {
    identity_csr <- list(row_ptr = 0:1, col_idx = 0L, val = 1)
    block <- poet_stage_e_component_svec_cpp(
      list(list(matrix(1))), list(list(TRUE)), list(list(W_obs_csr = identity_csr)),
      rep(1L, n), list(C), list(), list(matrix(integer(), 0, 2)),
      matrix(numeric(), 1, 0), numeric(), numeric(), array(1, c(1, n, 1)),
      NULL, 8L, 1L, 1L, 1L
    )
    attr(block, "repair_counts")
  }
  C <- diag(n)
  expect_identical(counts(C), c(1L, 0L, 1L, 0L))
  C[1:3, 1:3] <- -0.515
  diag(C) <- 1
  expect_identical(counts(C), rep(1L, 4))
})

test_that("Stage C/D canonical symmetry, cross-band B-cache, Stage E compressed svec/Ci, and sparse readout kernels are exact", {
  set.seed(20261202L)

  # 1. Sparse readout CSR multiplication matches dense matrix multiplication to machine precision
  S_rd <- build_epoch_readout_matrix(c(-5.0, 4.25, 19.7, 52.0, 140.0), lag = 1.0, n_time = 120L, tr = 1.0, offset = 0.0, readout_kernel = "triangle")
  X_op <- matrix(stats::rnorm(120L * 40L), 120L, 40L)
  csr_rd <- .build_sparse_readout_csr(S_rd)
  B_sp <- .sparse_readout_mult(csr_rd, X_op)[csr_rd$ok_rows, , drop = FALSE]
  B_dn <- S_rd[csr_rd$ok_rows, , drop = FALSE] %*% X_op
  expect_lt(max(abs(B_sp - B_dn)), 1e-13)

  # 2. Batch pair-design engine matches single-pair factored reference under swapped (sb, sa) and multi-band tiling
  m <- 140L; L_max <- 6L; M_dyn <- 3L
  d_mat <- abs(outer(seq_len(m), seq_len(m), "-"))
  lp <- lapply(seq_len(L_max), function(d) which(d_mat == d, arr.ind = TRUE))
  adj1 <- seq_len(m - 1L)
  f_dyn <- matrix(stats::rnorm(m * M_dyn), m, M_dyn)
  w_csr <- .build_whitening_csr(seq_len(m), c(0.42, 0.09), unit_marginal = TRUE)

  for (rq in c(12L, 48L)) {
    facs <- lapply(seq_len(28L), function(s) {
      Q <- qr.Q(qr(matrix(stats::rnorm(m * rq), m, rq)))
      VHQ <- poet_csr_transpose_mult_cpp(w_csr$row_ptr, w_csr$col_idx, w_csr$val, m, m, Q)
      list(m = m, Q = Q, W_row_ptr = w_csr$row_ptr, W_col_idx = w_csr$col_idx, W_val = w_csr$val, VH_Q = VHQ, has_woodbury = FALSE)
    })
    sa_req <- c(1L, 18L, 27L, 5L, 28L, 14L, 14L)
    sb_req <- c(18L, 1L, 3L, 26L, 2L, 27L, 14L)
    X_batch <- poet_build_pair_designs_batch_cpp(facs, adj1, lp, f_dyn, f_dyn, L_max, sa_req, sb_req, TRUE)
    expect_identical(X_batch[[1L]], X_batch[[2L]])
    for (k in seq_along(sa_req)) {
      X_ref <- poet_build_pair_X_factored_cpp(facs[[sa_req[k]]], facs[[sb_req[k]]], adj1, lp, f_dyn, f_dyn, L_max, TRUE)
      expect_lt(max(abs(X_batch[[k]] - X_ref)), 1e-12)
    }
  }

  # 3. Stage E row-space-compressed svec and poet_build_trial_Ci_cpp match direct reference
  nC <- 12L; n_sC <- 10L; n_lags <- 6L; m_e <- 120L; m_t <- 2L; L_e <- 4L
  B_low <- matrix(stats::rnorm(m_e * 20L, sd = 0.05), m_e, 20L)
  U_lr <- replicate(n_sC, replicate(n_lags, B_low %*% matrix(stats::rnorm(20L * m_t), 20L, m_t), simplify = FALSE), simplify = FALSE)
  ok_sub <- replicate(n_sC, replicate(n_lags, rep(TRUE, m_t), simplify = FALSE), simplify = FALSE)
  w_e <- .build_whitening_csr(seq_len(m_e), c(0.35, 0.05), unit_marginal = TRUE)
  vsp_sub <- replicate(n_sC, list(has_rwls = FALSE, W_obs_csr = w_e), simplify = FALSE)
  map_s <- c(seq_len(n_sC), 2L, 7L)
  G_sub <- lapply(seq_len(L_e + 1L), function(l) (0.5^(l - 1L)) * stats::cov2cor(tcrossprod(matrix(stats::rnorm(nC * 4L), nC, 4L)) + 0.4 * diag(nC)))
  B_sub <- lapply(1:2, function(j) 0.1 * tcrossprod(matrix(stats::rnorm(nC * 3L), nC, 3L)))
  lp_e <- lapply(seq_len(L_e), function(d) which(abs(outer(seq_len(m_e), seq_len(m_e), "-")) == d, arr.ind = TRUE))
  fd_e <- matrix(stats::rnorm(m_e * 2L), m_e, 2L)
  gm_e <- c(0.7, 1.0)
  rsc_e <- seq(0.9, 1.1, length.out = nC)
  s2_arr <- array(1.4, dim = c(m_t, nC, n_lags))

  sv_lr <- poet_stage_e_component_svec_cpp(
    U_lr, ok_sub, vsp_sub, map_s, G_sub, B_sub, lp_e, fd_e, gm_e, rsc_e, s2_arr, NULL, 8L, m_t, n_lags, L_e
  )
  expect_true(all(is.finite(sv_lr)))

  # Build trial 1 Ci directly via poet_build_trial_Ci_cpp and compare top-8 factor Gram matrix!
  U_t1 <- V_t1 <- matrix(0.0, m_e, n_sC * n_lags)
  for (la in seq_len(n_lags)) {
    for (isi in seq_len(n_sC)) {
      ck <- (la - 1L) * n_sC + isi
      uc <- (U_lr[[isi]][[la]][, 1L] - rowMeans(U_lr[[isi]][[la]])) / sqrt(0.5)
      U_t1[, ck] <- uc
      V_t1[, ck] <- as.numeric(poet_csr_transpose_mult_cpp(w_e$row_ptr, w_e$col_idx, w_e$val, m_e, m_e, matrix(uc, ncol = 1L)))
    }
  }
  Ci_t1 <- poet_build_trial_Ci_cpp(U_t1, V_t1, map_s, G_sub, B_sub, lp_e, fd_e, gm_e, rsc_e, matrix(1.4, nC, n_lags), n_lags, n_sC, L_e)
  expect_lt(max(abs(Ci_t1 - t(Ci_t1))), 1e-14)
  F_ci <- poet_extract_psd_factors_cpp(Ci_t1, 8L, nC, n_lags)
  F_sv <- matrix(sv_lr[, 1L, , ], nrow = 8L)
  expect_lt(max(abs(crossprod(F_sv) - crossprod(F_ci))), 1e-11)

  # 4. Multi-lag q_m > 512 PSD repair with large positive spikes + many [0, 1e-4) zero-bulk modes + negative tail
  np_m <- 540L
  U_sp <- qr.Q(qr(matrix(stats::rnorm(np_m * 24L), np_m, 24L)))
  lam_sp <- c(seq(60, 4, length.out = 10L), seq(1.5, 0.5, length.out = 8L), seq(-0.025, -0.002, length.out = 6L))
  C_ml <- U_sp %*% (lam_sp * t(U_sp))
  K_l <- exp(-0.5 * abs(outer(1:6, 1:6, "-")))
  for (g in 1:90) {
    idx_g <- (0:5) * 90L + g
    C_ml[idx_g, idx_g] <- C_ml[idx_g, idx_g] + 0.35 * K_l
  }
  diag(C_ml) <- pmax(diag(C_ml), 1.0)
  F_ml <- poet_extract_psd_factors_cpp(C_ml, 10L, 90L, 6L)
  expect_equal(dim(F_ml), c(10L, np_m))
  expect_true(all(is.finite(F_ml)))
  expect_gt(sum(F_ml^2), 10.0)

  # 5. Smooth 1-TR multi-lag PSD blocks (r_{l,l+1} > 0.98) do not trigger spurious large spectral repairs after 0.98 clipping
  nC_sm <- 70L; nl_sm <- 9L; np_sm <- nC_sm * nl_sm
  K_sm <- exp(-0.012 * (outer(seq_len(nl_sm), seq_len(nl_sm), "-")^2)) # r_{1,2} = 0.988 > 0.98, r_{1,3} = 0.953
  L_sm <- matrix(stats::rnorm(nC_sm * 4L, sd = 0.4), nC_sm, 4L)
  G_sm <- stats::cov2cor(tcrossprod(L_sm) + 0.4 * diag(nC_sm))
  U_sm <- list(replicate(nl_sm, matrix(0, 12L, 1L), simplify = FALSE))
  for (la in seq_len(nl_sm)) U_sm[[1L]][[la]][seq_len(nl_sm), 1L] <- chol(K_sm)[, la]
  ok_sm <- list(replicate(nl_sm, TRUE, simplify = FALSE))
  id_csr12 <- list(row_ptr = 0:12, col_idx = 0:11, val = rep(1.0, 12L))
  sv_sm <- poet_stage_e_component_svec_cpp(
    U_sm, ok_sm, list(list(W_obs_csr = id_csr12)), rep(1L, nC_sm),
    list(G_sm), list(), list(matrix(integer(), 0, 2)),
    matrix(numeric(), 12L, 0L), numeric(), numeric(),
    array(1.0, dim = c(1L, nC_sm, nl_sm)), NULL, 6L, 1L, nl_sm, 1L
  )
  expect_identical(attr(sv_sm, "repair_counts"), c(1L, 0L, 1L, 0L))
})

test_that("Stage E MRRR-first repair is opt-in and agrees on a negative-tail fixture", {
  set.seed(405L)
  n <- 540L
  L <- matrix(rnorm(n * 12L), n)
  C <- 1.02 * stats::cov2cor(tcrossprod(L)) - 0.02 * diag(n)
  identity_csr <- list(row_ptr = 0:1, col_idx = 0L, val = 1)
  fit <- function() poet_stage_e_component_svec_cpp(
    list(list(matrix(1)), list(matrix(1))), list(list(TRUE), list(TRUE)),
    rep(list(list(W_obs_csr = identity_csr)), 2L),
    rep_len(1:2, n), list(C), list(), list(matrix(integer(), 0L, 2L)),
    matrix(numeric(), 1L, 0L), numeric(), numeric(), array(1, c(1L, n, 1L)),
    NULL, 8L, 1L, 1L, 1L
  )
  default <- withr::with_options(list(medusa.poet_mrrr_first = NULL), fit())
  legacy <- withr::with_options(list(medusa.poet_mrrr_first = FALSE), fit())
  mrrr <- withr::with_options(list(medusa.poet_mrrr_first = TRUE), fit())
  expect_identical(default, legacy)
  expect_identical(attr(mrrr, "repair_counts"), rep(1L, 4L))
  ref <- crossprod(matrix(legacy, nrow = 8L))
  out <- crossprod(matrix(mrrr, nrow = 8L))
  expect_lt(max(abs(ref - out)), 1e-10)
})
