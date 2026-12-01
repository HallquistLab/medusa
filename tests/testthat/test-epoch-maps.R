test_that("coefficient maps match dense graph EB across spatial block boundaries", {
  root <- withr::local_tempdir()
  set.seed(45)
  dims <- c(5L, 4L, 2L)
  n <- 112L
  mask <- array(1L, dims)
  mask[1L] <- 0L
  mask_file <- file.path(root, "mask.nii")
  RNifti::writeNifti(mask, mask_file)
  files <- setNames(file.path(root, paste0("r", 1:2, ".nii")), c("a", "b"))
  ev <- lapply(files, function(f) {
    img <- array(rnorm(prod(dims) * n), c(dims, n))
    img[2L, 1L, 1L, ] <- 1
    if (f == files[1L]) img[3L, 1L, 1L, ] <- 1
    RNifti::writeNifti(img, f)
    data.frame(onset = seq(4, 92, by = 4), duration = runif(23, 0.5, 1.5),
               condition = rep(c("target", "other"), length.out = 23),
               x = rnorm(23), z = rnorm(23))
  })
  input <- read_nifti_ts(files, mask = mask_file, tr = 1)
  h <- hrf_library(1, peak_delays = c(5, 6), dispersions = 1, undershoot_ratios = 6)
  fit <- estimate_crossrun_hrf(input, ev, kernel_grid = h, pooling = "graph",
                               noise_rho = 0.3, noise_pcs = 0L)
  dec <- deconvolve_crossrun_hrf(input, fit, lambda = 0.5, rwls = FALSE)
  opts <- list(deconvolution = dec, covariates = c("x", "z"), target_condition = "target",
               tau2_shrinkage = "graph_eb", lags = c(0, 2), trial_durations = "duration",
               restore_scale = TRUE, demix_ridge = "auto", return_panel = FALSE)
  for (weight in c("gls", "precision", "none")) {
    opts$weighting <- weight
    opts$demix_within_trial <- identical(weight, "none")
    dense <- do.call(decon_epoch_regression, c(opts, list(shared_error_method = "none",
                                                          return_epochs = TRUE)))
    dir <- file.path(root, weight)
    result <- do.call(decon_epoch_regression, c(opts, list(map_dir = dir, block_size = 3L)))
    maps <- utils::read.csv(file.path(dir, "manifest.csv"))
    expect_equal(result$maps, maps)
    expect_equal(nrow(maps), 4L)
    for (i in seq_len(nrow(maps))) {
      tab <- subset(dense$coefficients, term == maps$term[i] & lag == maps$lag[i])
      get_map <- function(path) as.numeric(RNifti::readNifti(file.path(dir, path)))
      idx <- input$voxel_map$linear_index[match(tab$voxel, input$voxel_map$voxel)]
      beta <- get_map(maps$beta[i])
      se <- get_map(maps$se[i])
      count <- get_map(maps$coverage[i])
      expect_equal(beta[idx], tab$beta_corrected, tolerance = 1e-10)
      expect_equal(se[idx], tab$se_corrected, tolerance = 1e-10)
      lag_idx <- match(maps$lag[i], opts$lags)
      usable <- is.finite(dense$epochs$demixed[[lag_idx]]) & is.finite(dense$epochs$raw[[lag_idx]])
      expected <- ifelse(is.finite(tab$beta_corrected), colSums(usable), 0)
      expect_equal(count[idx], unname(expected))
      expect_equal(count[2L], 0)
      expect_gt(count[3L], 0)
      expect_lt(count[3L], max(count))
      expect_gt(sum(is.finite(beta)), 30L)
      expect_true(is.na(beta[1L]) && is.na(se[1L]) && count[1L] == 0)
    }
    expect_error(do.call(decon_epoch_regression, c(opts, list(map_dir = dir))), "already exists")
  }
  # Fixed demixing can partition a whole operator stratum. An oversized block
  # uses the same maps, including default precision weighting.
  fixed <- list(deconvolution = dec, covariates = "x", lags = 0,
                demix_ridge = 0.05, other_event_model = "condition", restore_scale = TRUE)
  full <- do.call(decon_epoch_regression, c(fixed, list(shared_error_method = "none")))
  for (size in c(1L, 100L)) {
    m <- do.call(decon_epoch_regression, c(fixed, list(
      map_dir = file.path(root, paste0("block", size)), block_size = size)))
    expect_identical(m$maps$weighting, "precision")
    img <- as.numeric(RNifti::readNifti(file.path(m$map_dir, m$maps$beta)))
    expect_equal(img[input$voxel_map$linear_index], full$coefficients$beta_corrected,
                 tolerance = 1e-10)
  }
  trailing <- paste0(file.path(root, "trailing_slash"), "/")
  m_trail <- do.call(decon_epoch_regression, c(fixed, list(map_dir = trailing, block_size = 5L)))
  expect_true(dir.exists(file.path(root, "trailing_slash")))
  expect_equal(nrow(m_trail$maps), 1L)
  dur_dense <- decon_epoch_regression(dec, covariates = "x", target_condition = "target",
                                      lags = 0, source_model = "duration", trial_durations = "duration",
                                      estimation = "deconvolved", restore_scale = TRUE,
                                      shared_error_method = "none")
  dur_map <- decon_epoch_regression(dec, covariates = "x", target_condition = "target",
                                    lags = 0, source_model = "duration", trial_durations = "duration",
                                    restore_scale = TRUE, map_dir = file.path(root, "dur_auto"), block_size = 4L)
  dur_img <- as.numeric(RNifti::readNifti(file.path(dur_map$map_dir, dur_map$maps$beta)))
  expect_equal(dur_img[input$voxel_map$linear_index], dur_dense$coefficients$beta_corrected, tolerance = 1e-10)
  expect_error(decon_epoch_regression(dec, "x", lags = 0, estimation = "forward",
                                      map_dir = file.path(root, "fwd_err")), "not supported with map_dir")
  missing <- file.path(root, "failed")
  expect_error(decon_epoch_regression(dec, "missing_covariate", map_dir = missing),
               "not found")
  expect_false(dir.exists(missing))
  n_written <- 0L
  writer <- write_nifti_ts
  local_mocked_bindings(write_nifti_ts = function(...) {
    if (n_written == 1L) stop("injected map write failure")
    n_written <<- n_written + 1L
    writer(...)
  })
  expect_error(do.call(decon_epoch_regression, c(fixed, list(map_dir = missing))),
               "injected map write failure")
  expect_identical(n_written, 1L)
  expect_false(dir.exists(missing))
  expect_false(any(startsWith(list.files(root, all.files = TRUE), ".medusa-maps-")))
})

test_that("blocked EB retains distant neighbors and global heterogeneity", {
  set.seed(709)
  v <- 31L
  n <- 15L
  # A permutation of a lattice makes spatial neighbors distant in column order.
  g <- build_spatial_graph(matrix(sample.int(v), ncol = 1L), spatial_fwhm = 4)
  U <- matrix(rnorm(n * v), n)
  U <- sweep(U, 2L, sqrt(colSums(U^2)), "/")
  U[, 7L] <- 0
  args <- list(row_ptr = g$row_ptr, col_idx = g$col_idx, dist = g$dist,
               sigma_spatial = g$sigma, theta_raw = c(NA_real_, rnorm(v - 1L, sd = 4)),
               d_eff = rep(14, v), task_gate = runif(v), U_resid = U,
               d_resid = 14, group_ids = rep(1:2, length.out = v), cross_parcel_weight = 0.35)
  dense <- do.call(graph_eb_tau2_csr_cpp, args)
  expect_gt(dense$omega2_glob, 0)
  store <- epoch_scratch_matrix(withr::local_tempdir(), n, v, 3L)
  store[,] <- U
  args$U_resid <- matrix(numeric(), 0L, 0L)
  args$residual_rows <- n
  args$read_residuals <- function(cols) store[, cols, drop = FALSE]
  for (size in c(1L, 3L, 100L)) {
    args$block_size <- size
    expect_equal(do.call(graph_eb_tau2_csr_cpp, args), dense, tolerance = 1e-12)
  }
})

test_that("epoch_scratch_matrix supports vector writes, arbitrary column order, and bounds checks", {
  store <- epoch_scratch_matrix(withr::local_tempdir(), 6L, 5L, 2L)
  ref <- matrix(seq_len(30), 6L, 5L)
  store[,] <- ref
  expect_equal(store[, c(5L, 1L, 5L, 3L)], ref[, c(5L, 1L, 5L, 3L)])
  store[, 2L] <- -seq_len(6L)
  ref[, 2L] <- -seq_len(6L)
  store[c(2L, 5L), c(4L, 1L)] <- matrix(c(101, 102, 201, 202), 2L, 2L)
  ref[c(2L, 5L), c(4L, 1L)] <- matrix(c(101, 102, 201, 202), 2L, 2L)
  expect_equal(store[, ], ref)
  expect_error(store[, 6L], "out of bounds")
  expect_error(store[0L, 1L], "out of bounds")
  expect_error(store[, c(2L, 2L)] <- matrix(0, 6L, 2L), "Duplicate column")
})
