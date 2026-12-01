test_that("trial operators pool only exactly equal matrices across roles and blocks", {
  pool <- new.env(parent = emptyenv())
  A <- diag(3)
  B <- A
  B[1, 1] <- 1 + .Machine$double.eps
  rec <- .epoch_trial_record(pool, 1:3, A, B, A, B)
  expect_identical(rec$M_post, rec$M_raw_op)
  expect_identical(rec$M_conn, rec$Phi_zca)
  expect_false(identical(rec$M_post, rec$M_conn))
  expect_identical(.epoch_trial_record(pool, 1:3, A, B, A, B), rec)
  expect_length(as.list(pool), 2L)
})

test_that("epoch output round-trips as a plain list and full and lean tables dispatch correctly", {
  set.seed(20261202L)
  tr <- 1.0; n_t <- 150L; n_tr <- 20L; n_v <- 16L
  v_ids <- sprintf("vx%02d", seq_len(n_v))
  p_grp <- stats::setNames(rep(sprintf("P%02d", 1:4), each = 4L), v_ids)
  lib <- hrf_library(tr, peak_delays = c(5.0, 6.0), dispersions = 1.0, undershoot_ratios = 6)
  b_d <- e_d <- c_d <- list()
  for (r in 1:2) {
    rn <- paste0("run", r)
    tev <- cumsum(c(6.0, stats::runif(n_tr - 1L, 4.2, 6.2)))
    xv <- as.numeric(scale(stats::rnorm(n_tr)))
    des <- hrf_event_design_cpp(n_t, tr, 0.0, tev, rep(0.0, n_tr), seq_len(n_tr), n_tr, lib[, 1L, drop = FALSE])[[1L]] / max(lib[, 1L])
    ym <- matrix(100 + stats::rnorm(n_t * n_v, sd = 0.25), n_t, n_v, dimnames = list(NULL, v_ids))
    ym <- ym + stats::rnorm(n_t, sd = 0.25) + as.numeric(des %*% (0.6 + 0.25 * xv))
    b_d[[rn]] <- ym
    e_d[[rn]] <- data.frame(onset = tev, duration = 0.0, condition = "fb")
    c_d[[rn]] <- data.frame(x = xv)
  }
  fh_d <- estimate_crossrun_hrf(b_d, e_d, tr, lib, pooling = "voxel", noise_model = "ar1")
  dc_d <- deconvolve_crossrun_hrf(b_d, fh_d, lambda = 0.6, scaling = "noise_sd", penalty = "sobolev")

  rg_full <- decon_epoch_regression(
    dc_d, c_d, events = e_d, target_condition = "fb",
    lags = c(0, 1, 2), restore_scale = TRUE,
    aggregate_by_parcel = TRUE, parcel_groups = p_grp, return_panel = TRUE
  )
  fit <- unserialize(serialize(rg_full, NULL))
  expect_identical(class(fit), "list")
  for (nm in c("shared_error_model", "lag_error_cov", "run_trial_operators")) {
    expect_identical(fit[nm][[1L]], fit[[nm]])
    expect_null(attr(fit$panel, nm))
  }
  expect_identical(fit[[c("shared_error_model", "runs")]], fit$shared_error_model$runs)
  detached <- fit
  detached$panel <- NULL
  expect_identical(detached$shared_error_model, fit$shared_error_model)
  expect_null(fit$shared_error_model$R_poet)
  expect_true(is.matrix(fit$unit_error_cor))
  expect_null(attr(fit$coefficients, "lag_error_cov"))
  expect_identical(attr(epoch_regression_table(fit, "coefficients"), "lag_error_cov"), fit$lag_error_cov)

  ops <- fit$run_trial_operators
  first <- ops$blocks[[1L]][[1L]][[1L]]
  expect_identical(first$M_post, first$M_conn)
  expect_true(is.matrix(ops$matrices[[first$M_post]]))
  # Rebuild the earlier standalone matrix layout and exercise the legacy reader.
  legacy <- fit
  legacy$run_trial_operators <- lapply(ops$blocks, function(unit) lapply(unit, function(lag) {
    lapply(lag, function(record) {
      for (nm in intersect(names(record), c("M_post", "M_conn", "M_raw_op", "Phi_zca"))) {
        key <- record[[nm]]
        if (!is.null(key)) record[[nm]] <- ops$matrices[[key]]
      }
      record
    })
  }))
  legacy$shared_error_model$R_poet <- legacy$unit_error_cor
  legacy$panel <- epoch_regression_table(legacy)
  legacy$coefficients <- epoch_regression_table(legacy, "coefficients")
  expect_lt(length(serialize(fit, NULL)), 0.8 * length(serialize(legacy, NULL)))
  connect <- function(x) {
    decon_connectivity_repair(x, "P01", "P02", seed_lag = 0, target_lag = 1,
                              test_ppi = TRUE)$group[, .(estimate, std.error)]
  }
  expect_equal(connect(fit), connect(legacy), tolerance = 1e-13)
  expect_equal(connect(epoch_regression_table(fit)), connect(fit), tolerance = 1e-13)
  stacked <- connect(data.table::rbindlist(list(fit$panel)))
  expect_equal(connect(fit$panel), stacked, tolerance = 1e-13)
  for (flags in list(c(TRUE, FALSE), c(FALSE, TRUE), c(FALSE, FALSE))) {
    lean <- decon_epoch_regression(dc_d, c_d, events = e_d, target_condition = "fb",
      lags = 0:2, restore_scale = TRUE, aggregate_by_parcel = TRUE,
      parcel_groups = p_grp, return_panel = TRUE, keep_sem_operators = flags[1L],
      keep_trial_operators = flags[2L])
    expect_identical(is.null(lean$run_trial_operators), !flags[2L])
    expect_identical(is.null(lean$shared_error_model$runs[[1L]]$U_strata), !flags[1L])
    expect_equal(lean$panel$trial_res_vec, fit$panel$trial_res_vec, tolerance = 1e-14)
    est <- connect(lean)
    expect_true(all(is.finite(est$estimate)))
    expect_equal(connect(epoch_regression_table(lean)), est, tolerance = 1e-13)
    expect_equal(connect(data.table::rbindlist(list(lean$panel))), stacked, tolerance = 1e-13)
    if (!flags[1L]) {
      groups <- c(P01 = "A", P02 = "A", P03 = "B", P04 = "B")
      agg <- aggregate_decon_panel(lean, groups)
      expect_true(all(is.finite(agg$panel$se_demixed)))
    }
  }
})
