# Run against each installed package in a fresh R process. Optional arguments
# set parcel count (180), lag count (3) and run count (2). MEDUSA_PROFILE_MEM=1
# emits Stage E repair/attempt counts per run, including the subset above 512.
library(medusa)
args <- as.integer(commandArgs(trailingOnly = TRUE))
dims <- c(180L, 3L, 2L)
stopifnot(length(args) <= length(dims), all(is.finite(args) & args > 0L))
dims[seq_along(args)] <- args
set.seed(20261203)
n <- 200L
ids <- sprintf("v%03d", seq_len(dims[1L]))
kernels <- hrf_library(1, peak_delays = 6, dispersions = 1, undershoot_ratios = 6)
bold <- events <- covariates <- list()
for (r in paste0("run", seq_len(dims[3L]))) {
  times <- seq(6, 170, by = 5)
  events[[r]] <- data.frame(onset = times, duration = 0, condition = "fb")
  covariates[[r]] <- data.frame(x = rnorm(length(times)))
  shared <- as.numeric(arima.sim(list(ar = c(.60, .15)), n = n))
  bold[[r]] <- 100 + matrix(rnorm(n * length(ids)), n, dimnames = list(NULL, ids)) + shared
}
hrf <- estimate_crossrun_hrf(bold, events, 1, kernels, pooling = "voxel", noise_model = "ar1")
decon <- deconvolve_crossrun_hrf(bold, hrf, lambda = .6, scaling = "noise_sd", penalty = "sobolev")
timing <- system.time(fit <- decon_epoch_regression(
  decon, covariates, events = events, target_condition = "fb", lags = seq_len(dims[2L]) - 1L,
  restore_scale = TRUE, aggregate_by_parcel = TRUE, parcel_groups = setNames(ids, ids), return_panel = TRUE
))
file <- tempfile(fileext = ".rds")
saveRDS(fit, file)
print(c(elapsed_seconds = unname(timing["elapsed"]), compressed_MiB = file.size(file) / 2^20))
unlink(file)
