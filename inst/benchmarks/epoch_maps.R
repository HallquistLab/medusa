# Run from the source checkout. "prepare" creates one shared synthetic input;
# time "dense" and "maps" in fresh processes using epoch_maps_rss.py.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L)
mode <- match.arg(args[1L], c("prepare", "load", "dense", "maps", "compare"))
root <- args[2L]
pkgload::load_all(quiet = TRUE)
input <- file.path(root, "decon.rds")
if (mode == "prepare") {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  set.seed(3491)
  dims <- c(50L, 50L, 40L)
  n <- 100L
  mask <- file.path(root, "mask.nii")
  RNifti::writeNifti(array(1L, dims), mask)
  runs <- file.path(root, c("r1.nii", "r2.nii"))
  events <- setNames(vector("list", 2L), c("run1", "run2"))
  for (r in 1:2) {
    events[[r]] <- data.frame(onset = seq(5, 82, 7), condition = "task", x = rnorm(12))
    RNifti::writeNifti(array(rnorm(prod(dims) * n), c(dims, n)), runs[r], datatype = "float")
  }
  x <- read_nifti_ts(setNames(runs, names(events)), mask = mask, tr = 1)
  h <- hrf_library(1, peak_delays = 6, dispersions = 1, undershoot_ratios = 6)
  fit <- estimate_crossrun_hrf(x, events, kernel_grid = h, noise_model = "ols",
                              evidence = "legacy", noise_pcs = 0L)
  d <- deconvolve_crossrun_hrf(x, fit, lambda = 0.5, rwls = FALSE, noise_pcs = 0L)
  saveRDS(d, input, compress = FALSE)
} else if (mode == "load") {
  d <- readRDS(input)
  stopifnot(length(d$hrf_fit$voxel_ids) == 100000L)
} else if (mode == "compare") {
  tab <- readRDS(file.path(root, "dense.rds"))
  manifest <- read.csv(file.path(root, "maps", "manifest.csv"))
  for (i in seq_len(nrow(manifest))) {
    rows <- tab[tab$lag == manifest$lag[i], ]
    load_map <- function(path) as.numeric(RNifti::readNifti(file.path(root, "maps", path)))
    beta <- load_map(manifest$beta[i])
    se <- load_map(manifest$se[i])
    coverage <- load_map(manifest$coverage[i])
    stopifnot(identical(is.na(beta), is.na(rows$beta_gls)), identical(is.na(se), is.na(rows$se_gls)),
              all(coverage == 24L), max(abs(beta - rows$beta_gls)) < 1e-8,
              max(abs(se - rows$se_gls)) < 1e-8)
    cat(sprintf("lag %g max |beta delta| %.3g, max |SE delta| %.3g\n",
                manifest$lag[i], max(abs(beta - rows$beta_gls)), max(abs(se - rows$se_gls))))
  }
} else {
  d <- readRDS(input)
  opts <- list(deconvolution = d, covariates = "x", lags = c(0, 2), weighting = "gls",
               tau2_shrinkage = "graph_eb", return_panel = FALSE, shared_error_method = "none")
  if (mode == "maps") opts$map_dir <- file.path(root, "maps")
  fit <- do.call(decon_epoch_regression, opts)
  if (mode == "dense") saveRDS(fit$coefficients, file.path(root, "dense.rds"), compress = FALSE)
}
