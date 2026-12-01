test_that("P1 Step 1: amplitude_model = 'auto' rescues mixed multiphase parcels and hrf_modulators supports 'auto' and formulas", {
  set.seed(20261123L)
  tr <- 1.0
  n_time <- 200L
  n_trials <- 24L
  lib <- hrf_library(tr = tr, peak_delays = c(4.5, 6.5, 8.0), dispersions = 1.0, undershoot_ratios = 6)
  h_fast <- lib[, 1L, drop = FALSE]
  h_slow <- lib[, 3L, drop = FALSE]

  bold <- list()
  events <- list()
  for (r in 1:2) {
    rn <- paste0("run", r)
    load_c <- scale(rep(1:4, length.out = n_trials), center = TRUE, scale = FALSE)[, 1L]
    load_c <- sample(load_c)
    del_dur <- runif(n_trials, 2.5, 5.5)
    rt_prb <- 0.55 + 0.15 * (load_c + 2.5) + rnorm(n_trials, 0, 0.12)
    ons_enc <- cumsum(c(6.0, del_dur[-n_trials] + rt_prb[-n_trials] + 3.2))
    ons_del <- ons_enc + 0.8
    ons_prb <- ons_del + del_dur

    G_enc <- hrf_event_design_cpp(n_time, tr, 0, ons_enc, rep(0, n_trials), seq_len(n_trials), n_trials, h_slow)[[1L]]
    G_del <- hrf_event_design_cpp(n_time, tr, 0, ons_del, del_dur, seq_len(n_trials), n_trials, h_slow)[[1L]]
    G_prb <- hrf_event_design_cpp(n_time, tr, 0, ons_prb, rep(0, n_trials), seq_len(n_trials), n_trials, h_slow)[[1L]]
    G_vis <- hrf_event_design_cpp(n_time, tr, 0, ons_enc, rep(0.8, n_trials), seq_len(n_trials), n_trials, h_fast)[[1L]]

    # Parcel P_dlpfc has slow HRF (8.0s), modest condition means, strong trial-varying delay load,
    # and probe has RT duration in events$duration while firing as a brief impulse!
    sig_dlpfc <- as.numeric(
      G_enc %*% rep(0.35, n_trials) +
      G_del %*% (0.35 + 0.45 * load_c + rnorm(n_trials, 0, 0.15)) +
      G_prb %*% rep(0.45, n_trials)
    )
    sig_vis <- as.numeric(G_vis %*% (0.90 + 0.15 * load_c))

    ym <- matrix(0.0, n_time, 8L, dimnames = list(NULL, paste0("v", 1:8)))
    for (v in 1:4) ym[, v] <- 100 + sig_dlpfc + rnorm(n_time, 0, 0.22)
    for (v in 5:8) ym[, v] <- 100 + sig_vis + rnorm(n_time, 0, 0.22)
    bold[[rn]] <- ym

    ev_r <- rbind(
      data.frame(onset = ons_enc, duration = 0.8, condition = "encode", trial = seq_len(n_trials), load_c = load_c),
      data.frame(onset = ons_del, duration = del_dur, condition = "delay", trial = seq_len(n_trials), load_c = load_c),
      data.frame(onset = ons_prb, duration = rt_prb, condition = "probe", trial = seq_len(n_trials), load_c = load_c)
    )
    events[[rn]] <- ev_r[order(ev_r$onset), ]
    rownames(events[[rn]]) <- NULL
  }

  v_grp <- setNames(c(rep("P_dlpfc", 4L), rep("P_vis", 4L)), paste0("v", 1:8))
  ev_nomod <- lapply(events, function(df) df[, c("onset", "duration", "condition", "trial")])

  fit_cond <- estimate_crossrun_hrf(
    bold, ev_nomod, tr = tr, kernel_grid = lib, spatial_groups = v_grp,
    pooling = "parcel", min_parcel_voxels = 3L, amplitude_model = "condition", noise_pcs = 0L
  )
  fit_auto <- estimate_crossrun_hrf(
    bold, ev_nomod, tr = tr, kernel_grid = lib, spatial_groups = v_grp,
    pooling = "parcel", min_parcel_voxels = 3L, amplitude_model = "auto", noise_pcs = 0L
  )
  fit_mod_auto <- estimate_crossrun_hrf(
    bold, events, tr = tr, kernel_grid = lib, spatial_groups = v_grp,
    pooling = "parcel", min_parcel_voxels = 3L, amplitude_model = "condition",
    hrf_modulators = "auto", noise_pcs = 0L
  )
  fit_mod_fml <- estimate_crossrun_hrf(
    bold, events, tr = tr, kernel_grid = lib, spatial_groups = v_grp,
    pooling = "parcel", min_parcel_voxels = 3L, amplitude_model = "condition",
    hrf_modulators = ~ load_c, noise_pcs = 0L
  )

  peak_sec <- function(fit_obj, v_idx) {
    mean(vapply(seq_along(bold), function(r) {
      which.max(rowMeans(fit_obj$selected_kernels[[r]][, v_idx, drop = FALSE])) * tr
    }, numeric(1L)))
  }

  # Auto-trial rescues slow HRF (8.0s) in covariate-agnostic multiphase P_dlpfc and preserves fast P_vis (4.5s)
  expect_gte(peak_sec(fit_auto, 1:4), peak_sec(fit_cond, 1:4))
  expect_gte(peak_sec(fit_auto, 1:4), 6.5)
  expect_lte(peak_sec(fit_auto, 5:8), 5.5)

  # Formula and "auto" hrf_modulators agree and improve condition-model R2 on P_dlpfc
  expect_equal(fit_mod_auto$selected_kernels[[1L]], fit_mod_fml$selected_kernels[[1L]], tolerance = 1e-10)
  expect_gt(
    mean(fit_mod_auto$selections[[1L]]$selected_adjusted_partial_r2[1:4]),
    mean(fit_cond$selections[[1L]]$selected_adjusted_partial_r2[1:4])
  )
})

test_that("P1 Step 3: forward multiphase estimation recovers unbiased sustained delay slopes, protects RT nulls, and supports direct crossrun_hrf input", {
  set.seed(20261124L)
  tr <- 1.0
  n_time <- 220L
  n_trials <- 26L
  lib <- hrf_library(tr = tr, peak_delays = 6.0, dispersions = 1.0, undershoot_ratios = 6)
  hrf_k <- lib[, 1L, drop = FALSE]
  true_delay_slope <- 0.25

  bold <- list()
  events <- list()
  covs <- list()
  del_durs <- list()
  prb_rts <- list()

  for (r in 1:2) {
    rn <- paste0("run", r)
    load_raw <- sample(rep(c(2, 4, 6), length.out = n_trials))
    load_c <- load_raw - mean(load_raw)
    enc_d <- rep(0.8, n_trials)
    del_d <- runif(n_trials, 2.2, 5.8)
    rt_p <- pmin(2.3, pmax(0.45, 0.55 + 0.16 * load_raw + rnorm(n_trials, 0, 0.15)))
    ons_enc <- numeric(n_trials)
    ons_del <- numeric(n_trials)
    ons_prb <- numeric(n_trials)
    cur <- 6.0
    for (i in seq_len(n_trials)) {
      ons_enc[i] <- cur
      ons_del[i] <- cur + enc_d[i]
      ons_prb[i] <- ons_del[i] + del_d[i]
      cur <- ons_prb[i] + rt_p[i] + 2.4
    }

    G_enc_box <- hrf_event_design_cpp(n_time, tr, 0, ons_enc, enc_d, seq_len(n_trials), n_trials, hrf_k)[[1L]]
    G_enc_imp <- hrf_event_design_cpp(n_time, tr, 0, ons_enc, rep(0, n_trials), seq_len(n_trials), n_trials, hrf_k)[[1L]]
    G_del_box <- hrf_event_design_cpp(n_time, tr, 0, ons_del, del_d, seq_len(n_trials), n_trials, hrf_k)[[1L]]
    G_prb_imp <- hrf_event_design_cpp(n_time, tr, 0, ons_prb, rep(0, n_trials), seq_len(n_trials), n_trials, hrf_k)[[1L]]
    G_prb_box <- hrf_event_design_cpp(n_time, tr, 0, ons_prb, rt_p, seq_len(n_trials), n_trials, hrf_k)[[1L]]

    # W_delay: sustained delay slope = 0.25, while probe fires as a fixed impulse despite rt_p in events$duration!
    sig_delay <- as.numeric(
      G_enc_imp %*% rep(0.45, n_trials) +
      G_del_box %*% (0.60 + true_delay_slope * load_c + rnorm(n_trials, 0, 0.08)) +
      G_prb_imp %*% rep(0.45, n_trials)
    )
    # W_motor: pure RT boxcar on probe with ZERO true load slope (load correlates strongly with rt_p)
    sig_motor <- as.numeric(G_prb_box %*% (1.80 + rnorm(n_trials, 0, 0.10)))
    # W_encode: encoding load slope = 0.25
    sig_enc <- as.numeric(G_enc_box %*% (0.80 + 0.25 * load_c + rnorm(n_trials, 0, 0.08)) + G_prb_imp %*% rep(0.40, n_trials))

    ym <- matrix(0.0, n_time, 9L, dimnames = list(NULL, paste0("v", 1:9)))
    for (v in 1:3) ym[, v] <- 100 + sig_delay + as.numeric(stats::filter(rnorm(n_time, 0, 0.10), 0.30, method = "recursive"))
    for (v in 4:6) ym[, v] <- 100 + sig_motor + as.numeric(stats::filter(rnorm(n_time, 0, 0.10), 0.30, method = "recursive"))
    for (v in 7:9) ym[, v] <- 100 + sig_enc + as.numeric(stats::filter(rnorm(n_time, 0, 0.10), 0.30, method = "recursive"))

    bold[[rn]] <- ym
    ev_r <- rbind(
      data.frame(onset = ons_enc, duration = enc_d, condition = "encode", trial = seq_len(n_trials)),
      data.frame(onset = ons_del, duration = del_d, condition = "delay", trial = seq_len(n_trials)),
      data.frame(onset = ons_prb, duration = rt_p, condition = "probe", trial = seq_len(n_trials))
    )
    events[[rn]] <- ev_r[order(ev_r$onset), ]
    rownames(events[[rn]]) <- NULL
    covs[[rn]] <- data.frame(load_c = load_c)
    del_durs[[rn]] <- del_d
    prb_rts[[rn]] <- rt_p
  }

  v_grp <- setNames(c(rep("W_delay", 3L), rep("W_motor", 3L), rep("W_encode", 3L)), paste0("v", 1:9))
  hf <- estimate_crossrun_hrf(bold, events, tr = tr, kernel_grid = lib, spatial_groups = v_grp, pooling = "parcel", min_parcel_voxels = 2L, noise_pcs = 0L)
  dc <- deconvolve_crossrun_hrf(bold, hf, scaling = "noise_sd", penalty = "sobolev")

  # Default estimation = "auto" selects "forward" at lags = 0 for duration source_model
  ep_del <- decon_epoch_regression(
    dc, covariates = covs, events = events, target_condition = "delay", lags = 0,
    source_model = "duration", trial_durations = del_durs, restore_scale = TRUE,
    aggregate_by_parcel = TRUE, parcel_groups = v_grp, whiten_panel = TRUE, return_panel = TRUE
  )
  expect_equal(ep_del$settings$estimation_used, "forward")
  cf_w_del <- ep_del$coefficients[ep_del$coefficients$voxel == "W_delay", ]
  expect_equal(cf_w_del$beta_corrected, true_delay_slope, tolerance = 0.05)
  expect_equal(cf_w_del$beta_gls, true_delay_slope, tolerance = 0.05)
  expect_true(is.finite(cf_w_del$identifiability_ratio) && cf_w_del$identifiability_ratio > 0.22)

  # Direct crossrun_hrf + bold shortcut matches standard Step 1 -> 2 -> 3 forward regression
  ep_del_direct <- decon_epoch_regression(
    hf, bold = bold, covariates = covs, events = events, target_condition = "delay", lags = 0,
    source_model = "duration", trial_durations = del_durs, restore_scale = TRUE,
    aggregate_by_parcel = TRUE, parcel_groups = v_grp, return_panel = TRUE
  )
  expect_equal(ep_del_direct$settings$estimation_used, "forward")
  expect_lt(max(abs(ep_del_direct$coefficients$beta_gls - ep_del$coefficients$beta_gls)), 0.01)

  # Probe RT motor null stays near zero under duration model
  ep_prb <- decon_epoch_regression(
    dc, covariates = covs, events = events, target_condition = "probe", lags = 0,
    source_model = "duration", trial_durations = prb_rts, restore_scale = TRUE,
    aggregate_by_parcel = TRUE, parcel_groups = v_grp
  )
  cf_w_mot <- ep_prb$coefficients[ep_prb$coefficients$voxel == "W_motor", ]
  expect_lt(abs(cf_w_mot$beta_corrected), 0.08)

  # Downstream connectivity compatibility on forward panel
  ep_conn <- decon_epoch_regression(
    dc, covariates = covs, events = events, target_condition = "delay", lags = 0,
    source_model = "duration", trial_durations = del_durs, restore_scale = TRUE,
    aggregate_by_parcel = TRUE, parcel_groups = v_grp, return_panel = TRUE
  )
  pan_c <- ep_conn$panel
  pan_c$id <- "sub01"
  conn_fit <- decon_connectivity_repair(
    panel_dt = pan_c, seed_region = "W_encode", target_region = "W_delay",
    seed_lag = 0, target_lag = 0, region_col = "parcel",
    method = "mmoms", shared_error = "auto"
  )
  expect_true(nrow(conn_fit$subjects) >= 1L)
  expect_true(all(is.finite(conn_fit$subjects$estimate)))
})

test_that("P1 Step 3: identifiability_ratio flags closely spaced fixed-ISI cue-feedback collinearity", {
  set.seed(20261125L)
  tr <- 1.0
  n_time <- 180L
  n_trials <- 22L
  lib <- hrf_library(tr = tr, peak_delays = 6.0, dispersions = 1.0, undershoot_ratios = 6)
  hrf_k <- lib[, 1L, drop = FALSE]

  make_sim <- function(fixed_isi = TRUE) {
    bold <- events <- covs <- list()
    for (r in 1:2) {
      rn <- paste0("run", r)
      x <- as.numeric(scale(rnorm(n_trials)))
      ons_cue <- seq(6.0, by = 7.2, length.out = n_trials)
      isi <- if (fixed_isi) rep(1.2, n_trials) else runif(n_trials, 1.0, 5.2)
      ons_fb <- ons_cue + isi
      G_fb <- hrf_event_design_cpp(n_time, tr, 0, ons_fb, rep(0, n_trials), seq_len(n_trials), n_trials, hrf_k)[[1L]]
      ym <- replicate(3L, 100 + as.numeric(G_fb %*% (0.6 + 0.3 * x)) + rnorm(n_time, 0, 0.15))
      colnames(ym) <- paste0("v", 1:3)
      bold[[rn]] <- ym
      events[[rn]] <- rbind(
        data.frame(onset = ons_cue, duration = 0, condition = "cue", trial = seq_len(n_trials)),
        data.frame(onset = ons_fb, duration = 0, condition = "feedback", trial = seq_len(n_trials))
      )
      events[[rn]] <- events[[rn]][order(events[[rn]]$onset), ]
      covs[[rn]] <- data.frame(ev_x = x)
    }
    hf <- estimate_crossrun_hrf(bold, events, tr = tr, kernel_grid = lib, noise_pcs = 0L)
    dc <- deconvolve_crossrun_hrf(bold, hf, scaling = "noise_sd", penalty = "sobolev")
    decon_epoch_regression(dc, covariates = covs, events = events, target_condition = "feedback", lags = 0, estimation = "forward")
  }

  ep_tight <- make_sim(fixed_isi = TRUE)
  ep_jitter <- make_sim(fixed_isi = FALSE)

  expect_lt(ep_tight$summary$mean_identifiability_ratio, 0.20)
  expect_gt(ep_jitter$summary$mean_identifiability_ratio, ep_tight$summary$mean_identifiability_ratio + 0.15)
})
