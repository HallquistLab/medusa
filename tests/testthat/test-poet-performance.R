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
