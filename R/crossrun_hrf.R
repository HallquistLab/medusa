#' Build a small, constrained library of causal HRFs
#'
#' @param tr Acquisition interval in seconds.
#' @param peak_delays Positive response-delay parameters in seconds.
#' @param dispersions Positive response-dispersion parameters.
#' @param undershoot_ratios Positive response-to-undershoot ratios (\code{> 1};
#'   \code{Inf} gives a pure single-gamma HRF with zero post-stimulus undershoot).
#' @param duration Kernel duration in seconds (at least two acquisition intervals).
#' @param preset Optional preset grid configuration: \code{"custom"} (default, uses
#'   supplied \code{peak_delays}, \code{dispersions}, \code{undershoot_ratios}),
#'   \code{"standard"} (delays 5, 6, 7s; dispersions 0.8, 1, 1.2),
#'   \code{"extended"} (delays 4--8s; dispersions 0.8, 1, 1.25),
#'   \code{"canonical_27"} (fixed-undershoot 0.5s canonical grid: delays 4--8s by
#'   0.5s; dispersions 0.9, 1.0, 1.1; 27 candidates), \code{"dense"} (delays
#'   4--8.5s by 0.5s; dispersions 0.8, 1, 1.2, 1.4), \code{"manifold"} or
#'   \code{"medusa"} (pruned 3D physiological manifold spanning
#'   fast/narrow/minimal-undershoot subcortical through slow cortical shapes;
#'   ~44 candidates), or \code{"enet"} (maximin cosine epsilon-net covering the
#'   expanded 3D parameter cube with \code{n_enet} candidates).
#' @param normalize Normalization convention across candidate columns: \code{"auto"}
#'   (uses \code{"positive_lobe"} whenever undershoot varies across candidates,
#'   includes \code{Inf}, differs from the canonical fixed ratio 6, or uses
#'   \code{"manifold"}, \code{"medusa"}, or \code{"enet"} so varying undershoot
#'   ratios do not inflate deconvolved neural amplitudes; uses \code{"signed_sum"}
#'   for legacy fixed-ratio-6 grids), \code{"signed_sum"} (\code{sum(h) == 1}),
#'   \code{"positive_lobe"} (\code{sum(pmax(h, 0)) == 1}), or \code{"peak"}
#'   (\code{max(h) == 1}).
#' @param n_enet Number of candidates retained when \code{preset = "enet"} (default 45).
#' @return A normalized kernel matrix, with time rows, candidate columns, and
#'   \code{parameters}, \code{tr}, and \code{normalize} attributes. The canonical
#'   candidate \code{(6, 1, 6)} is first if present.
#' @details Candidates use the SPM difference-of-gammas parameterization with
#'   undershoot delay 16 seconds and undershoot dispersion 1. Setting
#'   \code{undershoot_ratios = Inf} omits the negative gamma lobe (single-gamma HRF).
#' @export
hrf_library <- function(tr, peak_delays = c(5, 6, 7), dispersions = c(0.8, 1, 1.2),
    undershoot_ratios = 6, duration = 32,
    preset = c("custom", "standard", "extended", "canonical_27", "dense", "manifold", "enet", "medusa"),
    normalize = c("auto", "signed_sum", "positive_lobe", "peak"),
    n_enet = 45L) {
  checkmate::assert_number(tr, lower = 0.01, finite = TRUE)
  checkmate::assert_number(duration, lower = 2 * tr, finite = TRUE)
  preset <- match.arg(preset)
  normalize <- match.arg(normalize)

  disp_min <- if (tr <= 1.2) 0.60 else min(0.80, max(0.60, round(0.45 * tr, 2L)))

  if (preset %in% c("medusa", "manifold", "enet")) {
    peak_delays <- seq(2.5, 8.0, by = 0.5)
    dispersions <- sort(unique(c(disp_min, 0.8, 1.0, 1.2, 1.4)))
    undershoot_ratios <- c(3, 6, 12, Inf)
  } else if (preset == "standard") {
    peak_delays <- c(5, 6, 7)
    dispersions <- c(0.8, 1, 1.2)
    undershoot_ratios <- 6
  } else if (preset == "extended") {
    peak_delays <- c(4, 5, 6, 7, 8)
    dispersions <- c(0.8, 1, 1.25)
    undershoot_ratios <- 6
  } else if (preset == "canonical_27") {
    peak_delays <- seq(4.0, 8.0, by = 0.5)
    dispersions <- c(0.9, 1.0, 1.1)
    undershoot_ratios <- 6
  } else if (preset == "dense") {
    peak_delays <- seq(4, 8.5, by = 0.5)
    dispersions <- c(0.8, 1, 1.2, 1.4)
    undershoot_ratios <- 6
  }

  for (x in list(peak_delays, dispersions)) {
    checkmate::assert_numeric(x, lower = .Machine$double.eps, min.len = 1L,
      any.missing = FALSE, finite = TRUE, unique = TRUE)
  }
  checkmate::assert_numeric(undershoot_ratios, lower = .Machine$double.eps,
    min.len = 1L, any.missing = FALSE, unique = TRUE)
  if (any(is.nan(undershoot_ratios))) {
    stop("undershoot_ratios must not contain NaN")
  }
  if (any(undershoot_ratios <= 1)) {
    stop("undershoot_ratios must be strictly greater than 1 (use Inf for zero undershoot)")
  }

  norm_mode <- if (normalize == "auto") {
    if (preset %in% c("medusa", "manifold", "enet") ||
        length(undershoot_ratios) > 1L ||
        any(is.infinite(undershoot_ratios)) ||
        !isTRUE(all.equal(as.numeric(undershoot_ratios), 6.0))) {
      "positive_lobe"
    } else {
      "signed_sum"
    }
  } else {
    normalize
  }

  pars <- expand.grid(peak_delay = peak_delays, dispersion = dispersions,
    undershoot_ratio = undershoot_ratios, KEEP.OUT.ATTRS = FALSE)
  if (preset %in% c("medusa", "manifold")) {
    keep_phys <- with(pars,
      !(peak_delay <= 2.5 & (dispersion > 0.85 | undershoot_ratio < 10)) &
      !(peak_delay <= 3.5 & (dispersion > 1.00 | undershoot_ratio < 6)) &
      !(peak_delay >= 6.5 & dispersion < 0.80) &
      !(peak_delay >= 7.5 & is.infinite(undershoot_ratio))
    )
    pars <- pars[keep_phys, , drop = FALSE]
  }
  canonical <- with(pars, peak_delay == 6 & dispersion == 1 & undershoot_ratio == 6)
  pars <- pars[order(!canonical, seq_len(nrow(pars))), , drop = FALSE]
  rownames(pars) <- NULL

  u_tr <- seq(0, floor(duration / tr)) * 16
  dt_hrf <- tr / 16
  raw_kernels <- vapply(seq_len(nrow(pars)), function(i) {
    h <- as.numeric(spm_hrf(tr, c(pars$peak_delay[i], 16, pars$dispersion[i], 1,
      pars$undershoot_ratio[i], 0, duration))$hrf)
    g1_tr <- stats::dgamma(u_tr, shape = pars$peak_delay[i] / pars$dispersion[i],
      rate = dt_hrf / pars$dispersion[i])
    idx_peak <- which.max(g1_tr)
    if (!all(is.finite(h)) || !length(idx_peak) || h[idx_peak] <= 0) {
      stop("Candidate HRF has non-positive net response on the TR grid; increase undershoot_ratios or duration")
    }
    normalize_decon_kernel(h, mode = norm_mode)
  }, numeric(floor(duration / tr) + 1L))

  if (preset %in% c("medusa", "manifold", "enet")) {
    n_target <- if (preset %in% c("medusa", "manifold")) {
      min(44L, ncol(raw_kernels))
    } else {
      checkmate::assert_integerish(n_enet, lower = 2L, len = 1L, any.missing = FALSE)
      min(as.integer(n_enet), ncol(raw_kernels))
    }
    keep_idx <- hrf_select_maximin_subset(raw_kernels, n_target, seed_index = 1L)
    raw_kernels <- raw_kernels[, keep_idx, drop = FALSE]
    pars <- pars[keep_idx, , drop = FALSE]
    rownames(pars) <- NULL
  }

  colnames(raw_kernels) <- paste0("hrf_", seq_len(ncol(raw_kernels)))
  attr(raw_kernels, "parameters") <- pars
  attr(raw_kernels, "tr") <- tr
  attr(raw_kernels, "normalize") <- norm_mode
  raw_kernels
}

# Deterministic greedy farthest-point subset selection in L2-normalized waveform
# angle (maximin cosine epsilon-net). Never touches .Random.seed.
hrf_select_maximin_subset <- function(kernels, n_keep, seed_index = 1L) {
  k_tot <- ncol(kernels)
  n_keep <- min(max(1L, as.integer(n_keep)), k_tot)
  if (n_keep >= k_tot) return(seq_len(k_tot))
  seed_index <- min(max(1L, as.integer(seed_index)), k_tot)
  norms <- sqrt(colSums(kernels^2))
  norms[norms <= 1e-12] <- 1.0
  u_mat <- sweep(kernels, 2L, norms, "/")
  cos_mat <- crossprod(u_mat)
  selected <- integer(n_keep)
  selected[1L] <- seed_index
  max_cos <- cos_mat[, seed_index]
  max_cos[seed_index] <- Inf
  for (step in seq.int(2L, n_keep)) {
    nxt <- which.min(max_cos)
    selected[step] <- nxt
    max_cos <- pmax(max_cos, cos_mat[, nxt])
    max_cos[nxt] <- Inf
  }
  selected
}

# Deterministic AR-stratum quantization for Step-1 candidate scoring when K is
# large and many parcels/voxels carry distinct AR parameters. Keeps exact strata
# whenever n_kernels <= 15 or unique strata per design <= max_strata, and never
# modifies fit$noise used in Step-2 deconvolution.
hrf_partition_ar_strata <- function(des_id, rho, psi1, psi2, psi3, psi4,
    n_kernels, max_strata = 6L) {
  n_vox <- length(des_id)
  ar_mat <- cbind(rho, psi1, psi2, psi3, psi4)
  raw_keys <- paste(des_id, rho, psi1, psi2, psi3, psi4, sep = ":")
  if (n_kernels <= 15L || length(unique(raw_keys)) <= max_strata) {
    return(list(keys = raw_keys, ar_mat = ar_mat))
  }
  keys_out <- raw_keys
  ar_out <- ar_mat
  for (d_val in unique(des_id)) {
    idx_d <- which(des_id == d_val)
    ok_d <- idx_d[rowSums(!is.finite(ar_mat[idx_d, , drop = FALSE])) == 0L]
    if (!length(ok_d)) next
    sub_keys <- raw_keys[ok_d]
    if (length(unique(sub_keys)) <= max_strata) next
    feat <- cbind(2.0 * rho[ok_d], psi1[ok_d], psi2[ok_d], psi3[ok_d], psi4[ok_d])
    ord <- order(rho[ok_d], psi1[ok_d], seq_along(ok_d))
    seed_pos <- unique(round(seq(1, length(ok_d), length.out = max_strata)))
    ctrs <- feat[ord[seed_pos], , drop = FALSE]
    cl <- rep(1L, length(ok_d))
    for (iter in seq_len(12L)) {
      d2 <- matrix(0.0, nrow = length(ok_d), ncol = nrow(ctrs))
      for (ci in seq_len(nrow(ctrs))) {
        diff_c <- sweep(feat, 2L, ctrs[ci, ], "-")
        d2[, ci] <- rowSums(diff_c * diff_c)
      }
      new_cl <- max.col(-d2, ties.method = "first")
      if (iter > 1L && identical(new_cl, cl)) break
      cl <- new_cl
      for (ci in seq_len(nrow(ctrs))) {
        m_ci <- which(cl == ci)
        if (length(m_ci)) ctrs[ci, ] <- colMeans(feat[m_ci, , drop = FALSE])
      }
    }
    for (ci in sort(unique(cl))) {
      m_vox <- ok_d[cl == ci]
      rep_ar <- colMeans(ar_mat[m_vox, , drop = FALSE])
      rep_ar[1L] <- round(rep_ar[1L], 4L)
      rep_ar[-1L] <- round(rep_ar[-1L], 4L)
      ar_out[m_vox, ] <- rep(rep_ar, each = length(m_vox))
      keys_out[m_vox] <- paste(c(d_val, rep_ar), collapse = ":")
    }
  }
  list(keys = keys_out, ar_mat = ar_out)
}

hrf_unpack_bold_input <- function(bold) {
  if (inherits(bold, "medusa_nifti_ts")) {
    orient <- if (!is.null(bold$orientation)) bold$orientation else "time_by_voxel"
    bold_list <- bold$bold
    if (identical(orient, "voxel_by_time") && is.list(bold_list)) {
      bold_list <- lapply(bold_list, t)
    }
    vm <- bold$voxel_map
    p_ids <- bold$parcel_ids
    if (is.list(bold_list) && length(bold_list) > 0L && is.matrix(bold_list[[1L]])) {
      cnames <- colnames(bold_list[[1L]])
      if (!is.null(cnames) && !is.null(vm) && "voxel" %in% names(vm) &&
          !identical(as.character(vm$voxel), cnames) && all(cnames %in% as.character(vm$voxel))) {
        vm <- vm[match(cnames, as.character(vm$voxel)), , drop = FALSE]
      }
      if (!is.null(cnames) && !is.null(p_ids) && !is.null(names(p_ids)) &&
          !identical(names(p_ids), cnames) && all(cnames %in% names(p_ids))) {
        p_ids <- p_ids[cnames]
      }
    }
    tr_val <- if (!is.null(bold$tr) && is.finite(bold$tr) && bold$tr > 0) as.numeric(bold$tr) else NULL
    return(list(
      bold = bold_list,
      voxel_map = vm,
      parcel_ids = p_ids,
      tr = tr_val,
      geometry = bold$geometry,
      events = bold$events,
      nuisance = bold$nuisance,
      valid_rows = bold$valid_rows
    ))
  }
  if (is.matrix(bold) && !is.null(attr(bold, "geometry", exact = TRUE))) {
    orient <- attr(bold, "orientation", exact = TRUE)
    mat <- if (identical(orient, "voxel_by_time")) t(bold) else bold
    for (at in c("voxel_map", "parcel_ids", "tr", "geometry", "orientation")) {
      attr(mat, at) <- NULL
    }
    vm <- attr(bold, "voxel_map", exact = TRUE)
    p_ids <- attr(bold, "parcel_ids", exact = TRUE)
    tr_attr <- attr(bold, "tr", exact = TRUE)
    tr_val <- if (!is.null(tr_attr) && is.finite(tr_attr) && tr_attr > 0) as.numeric(tr_attr) else NULL
    return(list(
      bold = list(run1 = mat),
      voxel_map = vm,
      parcel_ids = p_ids,
      tr = tr_val,
      geometry = attr(bold, "geometry", exact = TRUE),
      events = NULL,
      nuisance = NULL,
      valid_rows = NULL
    ))
  }
  tr_val <- NULL
  vm_list <- NULL
  p_ids_list <- NULL
  geom_list <- NULL
  if (is.list(bold) && length(bold) > 0L && is.matrix(bold[[1L]])) {
    run_trs <- lapply(bold, attr, which = "tr", exact = TRUE)
    has_all_tr <- all(vapply(run_trs, function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0, logical(1L)))
    if (has_all_tr) {
      tr_vec <- unlist(run_trs, use.names = FALSE)
      if (max(abs(tr_vec - tr_vec[1L])) <= 1e-6) tr_val <- as.numeric(tr_vec[1L])
    }
    vm_1 <- attr(bold[[1L]], "voxel_map", exact = TRUE)
    geom_1 <- attr(bold[[1L]], "geometry", exact = TRUE)
    p_ids_1 <- attr(bold[[1L]], "parcel_ids", exact = TRUE)
    if (!is.null(vm_1) || !is.null(geom_1)) {
      bold <- lapply(bold, function(m) {
        if (!is.matrix(m)) return(m)
        orient_m <- attr(m, "orientation", exact = TRUE)
        out_m <- if (identical(orient_m, "voxel_by_time")) t(m) else m
        for (at in c("voxel_map", "parcel_ids", "tr", "geometry", "orientation")) {
          attr(out_m, at) <- NULL
        }
        out_m
      })
      vm_list <- vm_1
      geom_list <- geom_1
      p_ids_list <- p_ids_1
    }
  }
  list(
    bold = bold,
    voxel_map = vm_list,
    parcel_ids = p_ids_list,
    tr = tr_val,
    geometry = geom_list,
    events = NULL,
    nuisance = NULL,
    valid_rows = NULL
  )
}

hrf_resolve_events_input <- function(events, bold, run_col = "run", allow_empty_runs = TRUE) {
  checkmate::assert_string(run_col, min.chars = 1L)
  if (is.data.frame(events)) {
    if ("id" %in% names(events)) {
      u_ids <- unique(as.character(events$id[!is.na(events$id) & nzchar(as.character(events$id))]))
      if (length(u_ids) > 1L) {
        stop(
          "events contains multiple participant IDs in column 'id' (",
          paste(utils::head(u_ids, 4L), collapse = ", "),
          if (length(u_ids) > 4L) ", ..." else "",
          "); filter events to a single participant before fitting.",
          call. = FALSE
        )
      }
    }
    return(split_multirun_events(events, names(bold), run_col = run_col, allow_empty_runs = allow_empty_runs))
  }
  hrf_run_list(events, bold, "events", function(y) NULL)
}

hrf_resolve_nuisance_input <- function(nuisance, bold) {
  coerce_nuis_mat <- function(z_r, r_name) {
    if (is.data.frame(z_r)) {
      bad_cols <- names(z_r)[!vapply(z_r, function(col) is.numeric(col) || is.logical(col), logical(1L))]
      if (length(bad_cols)) {
        stop("Non-numeric column(s) in nuisance[['", r_name, "']]: ",
             paste(bad_cols, collapse = ", "), call. = FALSE)
      }
      z_r <- as.matrix(z_r)
      storage.mode(z_r) <- "double"
    }
    z_r
  }
  if (!is.null(nuisance) && length(bold) == 1L && (is.matrix(nuisance) || is.data.frame(nuisance))) {
    nuisance <- stats::setNames(list(nuisance), names(bold))
  }
  out <- hrf_run_list(nuisance, bold, "nuisance", function(y) matrix(numeric(), nrow(y), 0))
  for (r in seq_along(out)) {
    out[[r]] <- coerce_nuis_mat(out[[r]], names(bold)[r])
  }
  out
}

hrf_resolve_valid_rows_input <- function(valid_rows, bold) {
  if (!is.null(valid_rows) && length(bold) == 1L && is.logical(valid_rows) && !is.list(valid_rows)) {
    valid_rows <- stats::setNames(list(valid_rows), names(bold))
  }
  hrf_run_list(valid_rows, bold, "valid_rows", function(y) rep(TRUE, nrow(y)))
}

hrf_validate_bold <- function(bold) {
  checkmate::assert_list(bold, min.len = 1L, names = "unique")
  if (any(!nzchar(names(bold)))) stop("BOLD runs must have nonempty unique names")
  for (y in bold) {
    checkmate::assert_matrix(y, mode = "numeric", min.rows = 3L, min.cols = 1L)
    if (is.null(colnames(y)) || anyNA(colnames(y)) || any(!nzchar(colnames(y))) ||
        anyDuplicated(colnames(y))) stop("BOLD matrices require unique voxel column names")
    if (!identical(colnames(y), colnames(bold[[1L]])))
      stop("All BOLD runs must have identical voxel IDs in the same order")
  }
  invisible(TRUE)
}

hrf_run_list <- function(x, bold, argument, default) {
  if (is.null(x)) return(lapply(bold, default))
  if (!is.list(x) || !identical(names(x), names(bold)))
    stop(argument, " must be a list with the same run names and order as bold")
  x
}

hrf_run_numeric <- function(x, bold, argument) {
  checkmate::assert_numeric(x, any.missing = FALSE, finite = TRUE)
  if (length(x) == 1L) return(stats::setNames(rep(x, length(bold)), names(bold)))
  if (length(x) != length(bold) || !identical(names(x), names(bold)))
    stop(argument, " must be scalar or named in BOLD run order")
  x
}

# Build the per-run event-convolved design matrices across all candidate HRFs.
# In "condition" mode, events of the same condition share one regressor per
# candidate HRF. In "trial" mode, each event gets its own free amplitude column
# so zero-mean parametric signals (e.g., reward prediction errors) can still
# inform HRF shape selection. However, when multiple conditions are closely
# coupled within trials (median cross-condition onset separation <= 8 s) or
# event count exceeds residual degrees of freedom, simultaneous free columns
# across coupled conditions act like a local Taylor/derivative basis that can
# absorb HRF timing differences into trial amplitudes. In that case, we screen
# candidate designs that grant free trial columns to one focal condition at a
# time (pooling the remaining conditions) and select the focal condition with
# the strongest mean maximum partial R^2 across usable voxels.
hrf_build_run_design <- function(y, ev, tr, offset, kernels, z, mask,
    amplitude_model, rho_ref, batch_size, fallback_kernel, spatial_groups = NULL) {
  labels <- as.character(ev$condition)
  durations <- if (is.null(ev$duration)) rep(0, nrow(ev)) else ev$duration
  u_cond <- unique(labels)
  n_cond <- length(u_cond)
  if (amplitude_model == "condition") {
    design_columns <- match(labels, u_cond)
    return(hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
      design_columns, max(design_columns), kernels))
  }
  if (n_cond <= 1L || sum(mask) < 3L) {
    design_columns <- seq_len(nrow(ev))
    return(hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
      design_columns, max(design_columns), kernels))
  }
  # Check if multiple conditions are closely coupled within trials (forming a
  # local derivative basis when given simultaneous free trial parameters).
  cross_dists <- vapply(seq_len(nrow(ev)), function(e) {
    other <- ev$onset[labels != labels[e]]
    if (length(other)) min(abs(ev$onset[e] - other)) else Inf
  }, numeric(1))
  coupled <- stats::median(cross_dists) <= 8.0 || nrow(ev) > sum(mask) / 5.0
  if (!coupled) {
    design_columns <- seq_len(nrow(ev))
    return(hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
      design_columns, max(design_columns), kernels))
  }
  # Screen focal-condition trial-free designs using the reference AR(1) rho.
  # Allow spatial parcels (or strongly selective ungrouped voxels) to retain
  # their own focal condition rather than forcing a single whole-brain winner
  # that would collapse zero-mean trial-varying conditions (e.g., RPEs) in
  # focal regions when another condition dominates cortical voxel counts.
  cond_cols <- match(labels, u_cond)
  screen_all <- ncol(kernels) <= 12L
  screen_idx <- if (screen_all) seq_len(ncol(kernels)) else
    hrf_select_maximin_subset(kernels, 12L, seed_index = fallback_kernel)
  kernels_screen <- if (screen_all) kernels else kernels[, screen_idx, drop = FALSE]
  fb_screen <- if (screen_all) as.integer(fallback_kernel) else 1L
  cols_list <- vector("list", n_cond)
  des_list <- vector("list", n_cond)
  voxel_val_mat <- matrix(NA_real_, nrow = n_cond, ncol = ncol(y))
  comp_ic <- logical(n_cond)
  best_ic <- NA_integer_
  best_val <- -Inf
  for (ic in seq_len(n_cond)) {
    idx_e <- which(cond_cols == ic)
    cols_ic <- cond_cols
    cols_ic[idx_e] <- n_cond + seq_along(idx_e)
    cols_ic <- match(cols_ic, unique(cols_ic))
    cols_list[[ic]] <- cols_ic
    des_ic <- hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
      cols_ic, max(cols_ic), kernels_screen)
    if (screen_all) des_list[[ic]] <- des_ic
    part_ic <- hrf_score_run_cpp(y, des_ic, z, which(mask), as.integer(batch_size),
      rho = rho_ref, evidence = FALSE, fallback_index = fb_screen)
    if (isTRUE(part_ic$comparable)) {
      comp_ic[ic] <- TRUE
      max_scores <- apply(part_ic$scores, 2L, function(col) {
        if (any(is.finite(col))) max(col, na.rm = TRUE) else NA_real_
      })
      voxel_val <- max_scores
      voxel_val_mat[ic, ] <- voxel_val
      val <- if (any(is.finite(voxel_val))) mean(voxel_val, na.rm = TRUE) else -Inf
      if (is.finite(val) && val > best_val) {
        best_val <- val
        best_ic <- ic
      }
    }
  }
  if (!is.na(best_ic)) {
    vox_ic <- rep(best_ic, ncol(y))
    if (sum(comp_ic) > 1L && ncol(y) > 1L) {
      valid_ic <- which(comp_ic)
      if (!is.null(spatial_groups) && length(spatial_groups) == ncol(y)) {
        for (g in unique(spatial_groups)) {
          g_idx <- which(spatial_groups == g)
          if (!length(g_idx)) next
          g_vals <- rowMeans(voxel_val_mat[valid_ic, g_idx, drop = FALSE], na.rm = TRUE)
          if (any(is.finite(g_vals))) {
            ic_g <- valid_ic[which.max(ifelse(is.finite(g_vals), g_vals, -Inf))]
            base_g <- voxel_val_mat[best_ic, g_idx]
            base_g_mean <- if (any(is.finite(base_g))) mean(base_g, na.rm = TRUE) else -Inf
            best_g_mean <- g_vals[match(ic_g, valid_ic)]
            thr_floor <- if (length(g_idx) >= 3L) 0.025 else 0.05
            thr_gain <- if (length(g_idx) >= 3L) 0.025 else 0.05
            if (ic_g != best_ic && is.finite(best_g_mean) && best_g_mean > thr_floor &&
                (!is.finite(base_g_mean) || best_g_mean > base_g_mean + thr_gain)) {
              vox_ic[g_idx] <- ic_g
            }
          }
        }
      } else {
        for (v in seq_len(ncol(y))) {
          v_vals <- voxel_val_mat[valid_ic, v]
          if (any(is.finite(v_vals))) {
            ic_v <- valid_ic[which.max(ifelse(is.finite(v_vals), v_vals, -Inf))]
            base_v <- voxel_val_mat[best_ic, v]
            best_v <- voxel_val_mat[ic_v, v]
            if (ic_v != best_ic && is.finite(best_v) && best_v > 0.05 &&
                (!is.finite(base_v) || best_v > base_v + 0.03)) {
              vox_ic[v] <- ic_v
            }
          }
        }
      }
    }
    if (!screen_all) {
      for (ic in unique(c(best_ic, vox_ic))) {
        cols_ic <- cols_list[[ic]]
        des_list[[ic]] <- hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
          cols_ic, max(cols_ic), kernels)
      }
    }
    best_des <- des_list[[best_ic]]
    if (any(vox_ic != best_ic)) {
      attr(best_des, "voxel_design_id") <- vox_ic
      attr(best_des, "candidate_designs") <- des_list
    }
    return(best_des)
  }
  design_columns <- seq_len(nrow(ev))
  hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
    design_columns, max(design_columns), kernels)
}

# Partition a single run's usable observations into temporal sub-blocks
# separated by a short causal guard gap and score candidate HRFs on each
# sub-block using the full causal event design and full-run AR(1) noise
# estimates. Boundary carryover events whose HRF tail enters a sub-block are
# retained as a pooled carryover column so active BOLD tails are never omitted.
hrf_single_run_subblocks <- function(run_name, y, ev, tr, offset, kernels,
    candidate_ids, z, mask, noise_r, amplitude_model, batch_size,
    fallback_kernel, evidence, noise_model, spatial_groups = NULL,
    mod_r = NULL, fracridge = 0.25, n_blocks_override = NULL) {
  usable_rows <- which(mask)
  n_obs <- length(usable_rows)
  n_kernels <- ncol(kernels)
  n_vox <- ncol(y)
  empty_out <- list(results = list(), scores = list(), names = character(0))
  if (n_obs < 24L) return(empty_out)

  eff_amp <- if (amplitude_model == "auto") "condition" else amplitude_model
  has_mod <- !is.null(mod_r) && is.matrix(mod_r) && ncol(mod_r) > 0L

  labels <- as.character(ev$condition)
  durations <- if (is.null(ev$duration)) rep(0, nrow(ev)) else ev$duration
  u_cond <- unique(labels)
  cond_cols <- match(labels, u_cond)
  des_cond_full <- if (has_mod && eff_amp == "condition") {
    hrf_build_modulated_design(nrow(y), ev, mod_r, tr, offset, kernels, mask,
                               u_cond = u_cond, n_mask_ref = n_obs, keep_all_cols = TRUE)
  } else {
    hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
      cond_cols, max(cond_cols), kernels)
  }
  des_trial_full <- if (eff_amp %in% c("trial", "trial_ridge")) {
    hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
      seq_len(nrow(ev)), nrow(ev), kernels)
  } else NULL

  rho_ref <- if (any(is.finite(noise_r$rho))) stats::median(noise_r$rho, na.rm = TRUE) else 0
  block_candidates <- if (!is.null(n_blocks_override) && length(n_blocks_override) == 1L &&
                          is.finite(n_blocks_override) && n_blocks_override >= 2L) {
    as.integer(n_blocks_override)
  } else if (eff_amp == "condition") {
    if (n_obs >= 150L) c(3L, 2L) else 2L
  } else {
    if (n_obs >= 240L && nrow(ev) >= 18L) c(3L, 2L) else 2L
  }

  append_carryover <- function(des_obj, carry_idx) {
    if (is.null(des_obj) || !length(carry_idx)) return(des_obj)
    add_col <- function(d_list) {
      Map(function(x, full_x) {
        cbind(x, rowSums(full_x[, carry_idx, drop = FALSE]))
      }, d_list, des_trial_full)
    }
    vox_id <- attr(des_obj, "voxel_design_id")
    cand_d <- attr(des_obj, "candidate_designs")
    out_d <- add_col(des_obj)
    if (!is.null(vox_id) && !is.null(cand_d)) {
      attr(out_d, "voxel_design_id") <- vox_id
      attr(out_d, "candidate_designs") <- lapply(cand_d, function(dl) if (is.null(dl)) NULL else add_col(dl))
    }
    out_d
  }

  des_trial_all <- if (!is.null(des_trial_full)) {
    des_trial_full
  } else {
    hrf_event_design_cpp(nrow(y), tr, offset, ev$onset, durations,
      seq_len(nrow(ev)), nrow(ev), kernels)
  }

  best_out <- empty_out
  for (n_blocks in block_candidates) {
    block_id <- ceiling(seq_along(usable_rows) * n_blocks / n_obs)
    # Enforce a >= 16 s hemodynamic + AR guard buffer (half_gap >= 8 s on each side
    # of every interior sub-block boundary) whenever sub-block length retains >= 28
    # usable frames, preventing 0-16 s HRF tails and AR(p) innovations from leaking
    # across adjacent sub-blocks.
    target_half_gap <- max(1L, as.integer(ceiling(8.0 / max(tr, 0.25))))
    raw_block_lens <- tabulate(block_id, nbins = n_blocks)
    trim_sides <- if (n_blocks >= 3L) 2L else 1L
    max_allow_gap <- as.integer(floor((min(raw_block_lens) - 28L) / trim_sides))
    half_gap <- if (max_allow_gap >= 1L) {
      min(target_half_gap, max_allow_gap)
    } else if (n_obs >= 72L * n_blocks / 2L) {
      min(max(1L, as.integer(floor(2.0 / max(tr, 0.25)))), as.integer(floor(n_obs / (10L * n_blocks))))
    } else {
      0L
    }
    sub_results <- sub_scores <- vector("list", n_blocks)
    sub_names <- paste0(run_name, "_block", seq_len(n_blocks))
    names(sub_results) <- names(sub_scores) <- sub_names
    n_comparable_blocks <- 0L

    rows_by_b <- vector("list", n_blocks)
    z_by_b <- vector("list", n_blocks)
    cond_des_by_b <- vector("list", n_blocks)
    cond_cols_by_b <- vector("list", n_blocks)

    for (b in seq_len(n_blocks)) {
      idx_b <- which(block_id == b)
      lo_trim <- if (b > 1L) half_gap else 0L
      hi_trim <- if (b < n_blocks) half_gap else 0L
      if ((lo_trim + hi_trim) > 0L && length(idx_b) > (lo_trim + hi_trim + 16L)) {
        idx_b <- idx_b[(1L + lo_trim):(length(idx_b) - hi_trim)]
      }
      rows_b <- usable_rows[idx_b]
      rows_by_b[[b]] <- rows_b
      mask_b <- rep(FALSE, nrow(y))
      mask_b[rows_b] <- TRUE

      # Isolate events occurring before block b's start (e.g. inside the 16 s guard gap)
      # into an unmodeled nuisance carryover regressor so guard-zone HRF tails do not
      # couple into block b's interior task regressors.
      t_start_b <- offset + (rows_b[1L] - 1L) * tr - 1e-6
      pre_ev_idx <- which(ev$onset < t_start_b)
      z_b <- z
      if (length(pre_ev_idx) > 0L) {
        carry_tail <- rowSums(des_trial_all[[fallback_kernel]][, pre_ev_idx, drop = FALSE])
        if (sum(carry_tail[rows_b]^2) > 1e-8) {
          z_b <- cbind(z_b, carry_tail = carry_tail)
        }
      }
      z_by_b[[b]] <- z_b

      design_b <- NULL
      des_cond_b <- NULL
      if (eff_amp == "condition") {
        ev_in_b <- ev$onset >= t_start_b
        des_cand_b <- if (any(pre_ev_idx) && any(ev_in_b)) {
          ev_sub_c <- ev[ev_in_b, , drop = FALSE]
          if (has_mod) {
            mod_sub_c <- mod_r[ev_in_b, , drop = FALSE]
            # Preserve exact global condition + modulator column schema across sub-blocks
            hrf_build_modulated_design(nrow(y), ev_sub_c, mod_sub_c, tr, offset, kernels, mask_b,
                                       u_cond = u_cond, n_mask_ref = n_obs, keep_all_cols = TRUE)
          } else {
            c_sub <- match(as.character(ev_sub_c$condition), u_cond)
            hrf_event_design_cpp(nrow(y), tr, offset, ev_sub_c$onset,
              durations[ev_in_b], c_sub, length(u_cond), kernels)
          }
        } else {
          des_cond_full
        }
        col_ok <- vapply(seq_len(ncol(des_cand_b[[1L]])), function(c_idx) {
          norms_b <- vapply(des_cand_b, function(x) sqrt(sum(x[rows_b, c_idx]^2)), numeric(1))
          norms_all <- vapply(des_cond_full, function(x) sqrt(sum(x[, c_idx]^2)), numeric(1))
          min(norms_b) > 1e-3 * max(norms_all, 1e-8)
        }, logical(1))
        cond_cols_by_b[[b]] <- which(col_ok)
        if (any(col_ok)) {
          design_b <- if (all(col_ok)) des_cand_b else
            lapply(des_cand_b, function(x) x[, col_ok, drop = FALSE])
        }
        cond_des_by_b[[b]] <- des_cand_b
      } else if (eff_amp == "trial") {
        ev_ratios <- vapply(seq_len(nrow(ev)), function(e_idx) {
          norms_b <- vapply(des_trial_full, function(x) sqrt(sum(x[rows_b, e_idx]^2)), numeric(1))
          norms_all <- vapply(des_trial_full, function(x) sqrt(sum(x[, e_idx]^2)), numeric(1))
          c(min(norms_b) / max(norms_all, 1e-8), max(norms_b) / max(norms_all, 1e-8))
        }, numeric(2))
        ev_ok <- ev_ratios[1L, ] >= 0.12
        ev_carry <- (!ev_ok) & (ev_ratios[2L, ] > 1e-3)
        if (any(ev_ok)) {
          design_b <- hrf_build_run_design(y, ev[ev_ok, , drop = FALSE], tr, offset,
            kernels, z_b, mask_b, "trial", rho_ref, batch_size, fallback_kernel,
            spatial_groups = spatial_groups)
          if (any(ev_carry)) {
            design_b <- append_carryover(design_b, which(ev_carry))
          }
        }
      } else {
        ev_ratios <- vapply(seq_len(nrow(ev)), function(e_idx) {
          norms_b <- vapply(des_trial_full, function(x) sqrt(sum(x[rows_b, e_idx]^2)), numeric(1))
          norms_all <- vapply(des_trial_full, function(x) sqrt(sum(x[, e_idx]^2)), numeric(1))
          c(min(norms_b) / max(norms_all, 1e-8), max(norms_b) / max(norms_all, 1e-8))
        }, numeric(2))
        ev_ok <- ev_ratios[1L, ] >= 0.08
        ev_carry <- (!ev_ok) & (ev_ratios[2L, ] > 1e-3)
        if (sum(ev_ok) >= 2L) {
          ev_sub <- ev[ev_ok, , drop = FALSE]
          mod_sub <- if (has_mod) mod_r[ev_ok, , drop = FALSE] else NULL
          des_cond_b <- hrf_build_modulated_design(nrow(y), ev_sub, mod_sub, tr, offset, kernels, mask_b,
                                                   u_cond = u_cond)
          if (any(ev_carry)) {
            des_cond_b <- append_carryover(des_cond_b, which(ev_carry))
          }
          design_b <- lapply(des_trial_full, function(xt) xt[, ev_ok, drop = FALSE])
        }
      }

      res_b <- list(
        scores = matrix(NA_real_, n_kernels, n_vox),
        signal_status = rep("insufficient_observations", n_vox)
      )
      if (evidence == "calibrated") {
        for (field in c("task_p", "fallback_p", "incompatible_p")) {
          res_b[[field]] <- matrix(NA_real_, n_kernels, n_vox)
        }
      }

      block_comp <- FALSE
      if (!is.null(design_b) && length(rows_b) >= 6L) {
        psi1_r <- if ("psi1" %in% names(noise_r)) noise_r$psi1 else rep(0, nrow(noise_r))
        psi2_r <- if ("psi2" %in% names(noise_r)) noise_r$psi2 else rep(0, nrow(noise_r))
        psi3_r <- if ("psi3" %in% names(noise_r)) noise_r$psi3 else rep(0, nrow(noise_r))
        psi4_r <- if ("psi4" %in% names(noise_r)) noise_r$psi4 else rep(0, nrow(noise_r))
        des_id_b <- attr(design_b, "voxel_design_id")
        cand_des_b <- attr(design_b, "candidate_designs")
        if (is.null(des_id_b) || is.null(cand_des_b)) {
          des_id_b <- rep(1L, n_vox)
          cand_des_b <- list(design_b)
        }
        ar_part_b <- hrf_partition_ar_strata(
          des_id_b, noise_r$rho, psi1_r, psi2_r, psi3_r, psi4_r, n_kernels
        )
        ar_keys_b <- ar_part_b$keys
        for (ak in unique(ar_keys_b)) {
          indices <- which(ar_keys_b == ak)
          idx1 <- indices[1L]
          ar_vec <- as.numeric(ar_part_b$ar_mat[idx1, ])
          des_use_b <- cand_des_b[[des_id_b[idx1]]]
          part <- if (eff_amp == "trial_ridge") {
            hrf_score_run_fracridge(y[, indices, drop = FALSE], des_cond_b, des_use_b, z_b, rows_b,
              ar_vec = ar_vec, fracridge = fracridge, evidence = evidence == "calibrated",
              fallback_index = as.integer(fallback_kernel))
          } else {
            hrf_score_run_ar(y[, indices, drop = FALSE], des_use_b, z_b, rows_b,
              as.integer(batch_size), ar_vec = ar_vec, evidence = evidence == "calibrated",
              fallback_index = as.integer(fallback_kernel))
          }
          res_b$scores[, indices] <- part$scores
          res_b$signal_status[indices] <- part$signal_status
          if (evidence == "calibrated") {
            for (field in c("task_p", "fallback_p", "incompatible_p")) {
              res_b[[field]][, indices] <- part[[field]]
            }
          }
          if (isTRUE(part$comparable)) block_comp <- TRUE
        }
        if (noise_model == "ar1" && evidence == "calibrated") {
          unknown_noise <- grepl("^insufficient_noise", noise_r$method) &
            !res_b$signal_status %in% c("nonfinite", "constant", "nuisance_only")
          res_b$signal_status[unknown_noise] <- "noise_unidentified"
          for (field in c("scores", "task_p", "fallback_p", "incompatible_p")) {
            res_b[[field]][, unknown_noise] <- NA_real_
          }
        }
      }
      if (block_comp) n_comparable_blocks <- n_comparable_blocks + 1L
      sub_results[[b]] <- res_b
      sub_scores[[b]] <- res_b$scores
    }

    # True leave-one-subblock-out (LOBO) cross-validated scoring for condition designs:
    # Predict each held-out sub-block b strictly from amplitudes & encompassing departures
    # estimated on the guard-separated training sub-blocks s != b, while retaining block b's
    # within-block incompatible_p to detect non-stationary cross-block shape disagreement.
    lobo_guarded <- FALSE
    if (eff_amp == "condition" && n_comparable_blocks == n_blocks && n_blocks >= 2L) {
      n_col_c <- ncol(des_cond_full[[1L]])
      common_c <- Reduce(intersect, cond_cols_by_b)
      if (length(common_c) == n_col_c && n_col_c >= 1L) {
        psi1_r <- if ("psi1" %in% names(noise_r)) noise_r$psi1 else rep(0, nrow(noise_r))
        psi2_r <- if ("psi2" %in% names(noise_r)) noise_r$psi2 else rep(0, nrow(noise_r))
        psi3_r <- if ("psi3" %in% names(noise_r)) noise_r$psi3 else rep(0, nrow(noise_r))
        psi4_r <- if ("psi4" %in% names(noise_r)) noise_r$psi4 else rep(0, nrow(noise_r))
        ar_part_lobo <- hrf_partition_ar_strata(
          rep(1L, n_vox), noise_r$rho, psi1_r, psi2_r, psi3_r, psi4_r, n_kernels
        )
        k0_idx <- as.integer(fallback_kernel)
        for (ak in unique(ar_part_lobo$keys)) {
          indices <- which(ar_part_lobo$keys == ak)
          ar_vec <- as.numeric(ar_part_lobo$ar_mat[indices[1L], ])
          ok_local <- rep(TRUE, length(indices))
          for (b in seq_len(n_blocks)) {
            ok_local <- ok_local & (sub_results[[b]]$signal_status[indices] == "ok")
          }
          if (!any(ok_local)) next
          v_use <- indices[ok_local]
          n_v_use <- length(v_use)

          wy_b <- vector("list", n_blocks)
          tss_b <- vector("list", n_blocks)
          df_b <- numeric(n_blocks)
          rk0_b <- integer(n_blocks)
          res0_b <- vector("list", n_blocks)
          wx_bk <- vector("list", n_blocks)
          wu_bk <- vector("list", n_blocks)
          xtx_bk <- vector("list", n_blocks)
          xty_bk <- vector("list", n_blocks)
          utu_bk <- vector("list", n_blocks)
          utr0_bk <- vector("list", n_blocks)
          lobo_valid <- TRUE

          for (b in seq_len(n_blocks)) {
            rb <- rows_by_b[[b]]
            mb <- length(rb)
            zb <- z_by_b[[b]][rb, , drop = FALSE]
            wz <- hrf_apply_whitening(zb, rb, ar_vec, unit_marginal = FALSE)
            nrm_z <- sqrt(colSums(wz^2)); nrm_z[nrm_z == 0] <- 1.0
            sv_z <- hrf_safe_svd(sweep(wz, 2L, nrm_z, "/"), nv = 0L)
            rk_z <- if (length(sv_z$d) && sv_z$d[1L] > 0) sum(sv_z$d > 1e-8 * sv_z$d[1L]) else 0L
            qz <- if (rk_z > 0L) sv_z$u[, seq_len(rk_z), drop = FALSE] else matrix(0.0, mb, 0L)
            dfb <- mb - rk_z
            if (dfb < n_col_c + 8L) {
              lobo_valid <- FALSE
              break
            }
            df_b[b] <- dfb
            wy <- hrf_apply_whitening(y[rb, v_use, drop = FALSE], rb, ar_vec, unit_marginal = FALSE)
            if (rk_z > 0L) wy <- wy - qz %*% crossprod(qz, wy)
            wy_b[[b]] <- wy
            tss_b[[b]] <- pmax(colSums(wy * wy), 1e-24)

            wx_k <- vector("list", n_kernels)
            xtx_k <- vector("list", n_kernels)
            xty_k <- vector("list", n_kernels)
            for (kk in seq_len(n_kernels)) {
              xk <- hrf_apply_whitening(cond_des_by_b[[b]][[kk]][rb, common_c, drop = FALSE], rb, ar_vec, unit_marginal = FALSE)
              if (rk_z > 0L) xk <- xk - qz %*% crossprod(qz, xk)
              wx_k[[kk]] <- xk
              xtx_k[[kk]] <- crossprod(xk)
              xty_k[[kk]] <- crossprod(xk, wy)
            }
            wx_bk[[b]] <- wx_k
            xtx_bk[[b]] <- xtx_k
            xty_bk[[b]] <- xty_k

            x0 <- wx_k[[k0_idx]]
            qr0 <- qr(x0, tol = 1e-8)
            rk0 <- qr0$rank
            rk0_b[b] <- rk0
            q0 <- if (rk0 > 0L) qr.Q(qr0)[, seq_len(rk0), drop = FALSE] else matrix(0.0, mb, 0L)
            r0 <- if (rk0 > 0L) (wy - q0 %*% crossprod(q0, wy)) else wy
            res0_b[[b]] <- r0

            wu_k <- vector("list", n_kernels)
            for (kk in seq_len(n_kernels)) {
              if (kk == k0_idx) next
              uk <- if (rk0 > 0L) (wx_k[[kk]] - q0 %*% crossprod(q0, wx_k[[kk]])) else wx_k[[kk]]
              wu_k[[kk]] <- uk
            }
            wu_bk[[b]] <- wu_k
          }

          if (lobo_valid) {
            if (half_gap >= 6L) lobo_guarded <- TRUE
            sg_use <- if (!is.null(spatial_groups) && length(spatial_groups) == n_vox) {
              as.character(spatial_groups[v_use])
            } else NULL
            u_sg_use <- if (!is.null(sg_use)) unique(sg_use) else character(0L)

            for (b in seq_len(n_blocks)) {
              tr_b <- setdiff(seq_len(n_blocks), b)
              wy_hold <- wy_b[[b]]
              tss_hold <- tss_b[[b]]
              r0_hold <- res0_b[[b]]
              rss0_hold <- pmax(colSums(r0_hold * r0_hold), 1e-24)
              df_task <- max(2.0, df_b[b] - 1.0)
              df_shape <- max(2.0, df_b[b] - rk0_b[b] - 1.0)

              XtX_0_tr <- Reduce(`+`, lapply(tr_b, function(sb) xtx_bk[[sb]][[k0_idx]]))
              XtY_0_tr <- Reduce(`+`, lapply(tr_b, function(sb) xty_bk[[sb]][[k0_idx]]))
              reg_0 <- 1e-6 * max(mean(diag(XtX_0_tr)), 1e-12)
              B0_tr <- tryCatch(
                solve(XtX_0_tr + reg_0 * diag(n_col_c), XtY_0_tr),
                error = function(e) matrix(0.0, n_col_c, n_v_use)
              )

              sc_mat <- matrix(NA_real_, n_kernels, n_v_use)
              tp_mat <- if (evidence == "calibrated") matrix(1.0, n_kernels, n_v_use) else NULL
              fp_mat <- if (evidence == "calibrated") matrix(1.0, n_kernels, n_v_use) else NULL
              F_pred_list <- vector("list", n_kernels)

              for (kk in seq_len(n_kernels)) {
                XtX_tr <- Reduce(`+`, lapply(tr_b, function(sb) xtx_bk[[sb]][[kk]]))
                XtY_tr <- Reduce(`+`, lapply(tr_b, function(sb) xty_bk[[sb]][[kk]]))
                reg_x <- 1e-6 * max(mean(diag(XtX_tr)), 1e-12)
                B_tr <- tryCatch(
                  solve(XtX_tr + reg_x * diag(n_col_c), XtY_tr),
                  error = function(e) matrix(0.0, n_col_c, n_v_use)
                )
                if (length(u_sg_use) > 0L) {
                  for (gp in u_sg_use) {
                    gp_loc <- which(sg_use == gp)
                    if (length(gp_loc) >= 2L) {
                      ref_b0 <- B0_tr[, gp_loc[1L]]
                      dots_b0 <- colSums(B0_tr[, gp_loc, drop = FALSE] * ref_b0)
                      sgn_v <- ifelse(dots_b0 >= 0, 1.0, -1.0)
                      B_pool <- rowMeans(sweep(B_tr[, gp_loc, drop = FALSE], 2L, sgn_v, "*"))
                      B_tr[, gp_loc] <- 0.45 * B_tr[, gp_loc, drop = FALSE] + 0.55 * outer(B_pool, sgn_v)
                    }
                  }
                }
                F_pred <- wx_bk[[b]][[kk]] %*% B_tr
                F_pred_list[[kk]] <- F_pred
                nrm_f <- sqrt(pmax(colSums(F_pred * F_pred), 1e-24))
                r_task <- pmin(0.999999, pmax(-0.999999, colSums(F_pred * wy_hold) / (nrm_f * sqrt(tss_hold))))
                sc_mat[kk, ] <- ifelse(r_task >= 0.0, 1.0, -1.0) * (r_task * r_task)

                if (evidence == "calibrated") {
                  t_task <- r_task * sqrt(df_task / pmax(1.0 - r_task * r_task, 1e-12))
                  tp_mat[kk, ] <- stats::pt(t_task, df = df_task, lower.tail = FALSE)

                  if (kk != k0_idx) {
                    # Exact encompassing departure direction under candidate kk:
                    # E[(I - P_{X0,b}) y_b | k* = kk] = U_{b,kk} B_{kk}, estimated with full
                    # task SNR from held-in blocks tr_b and strictly independent of r0_hold.
                    D_pred <- wu_bk[[b]][[kk]] %*% B_tr
                    nrm_d <- sqrt(colSums(D_pred * D_pred))
                    has_d <- is.finite(nrm_d) & (nrm_d > 1e-12)
                    if (any(has_d)) {
                      r_sh <- pmin(0.999999, pmax(-0.999999,
                        colSums(D_pred[, has_d, drop = FALSE] * r0_hold[, has_d, drop = FALSE]) /
                        (nrm_d[has_d] * sqrt(rss0_hold[has_d]))))
                      t_sh <- r_sh * sqrt(df_shape / pmax(1.0 - r_sh * r_sh, 1e-12))
                      fp_mat[kk, has_d] <- stats::pt(t_sh, df = df_shape, lower.tail = FALSE)
                    }
                  }
                }
              }

              if (evidence == "calibrated" && n_kernels >= 2L) {
                ip_oos <- matrix(1.0, n_kernels, n_v_use)
                m_hold <- nrow(wy_hold)
                max_ac_lag <- min(5L, max(0L, m_hold - 3L))
                for (kk in seq_len(n_kernels)) {
                  xk_hold <- wx_bk[[b]][[kk]]
                  qrk <- qr(xk_hold, tol = 1e-8)
                  rkk <- qrk$rank
                  qk <- if (rkk > 0L) qr.Q(qrk)[, seq_len(rkk), drop = FALSE] else matrix(0.0, m_hold, 0L)
                  rk_hold <- if (rkk > 0L) (wy_hold - qk %*% crossprod(qk, wy_hold)) else wy_hold
                  rssk <- pmax(colSums(rk_hold * rk_hold), 1e-24)
                  r_unit <- sweep(rk_hold, 2L, sqrt(rssk), "/")
                  if (length(u_sg_use) > 0L) {
                    for (gp in u_sg_use) {
                      gp_loc <- which(sg_use == gp)
                      if (length(gp_loc) >= 2L) {
                        ref_b0 <- B0_tr[, gp_loc[1L]]
                        dots_b0 <- colSums(B0_tr[, gp_loc, drop = FALSE] * ref_b0)
                        sgn_v <- ifelse(dots_b0 >= 0, 1.0, -1.0)
                        r_pool <- rowMeans(sweep(r_unit[, gp_loc, drop = FALSE], 2L, sgn_v, "*"))
                        r_bl <- 0.50 * r_unit[, gp_loc, drop = FALSE] + 0.50 * outer(r_pool, sgn_v)
                        nrm_rbl <- sqrt(pmax(colSums(r_bl * r_bl), 1e-24))
                        r_unit[, gp_loc] <- sweep(r_bl, 2L, nrm_rbl, "/")
                      }
                    }
                  }
                  df_inc <- max(2.0, df_b[b] - rkk - 1.0)
                  min_p_kk <- rep(1.0, n_v_use)
                  for (jj in seq_len(n_kernels)) {
                    if (jj == kk) next
                    fj_orth <- if (rkk > 0L) (F_pred_list[[jj]] - qk %*% crossprod(qk, F_pred_list[[jj]])) else F_pred_list[[jj]]
                    nf_j <- sqrt(colSums(fj_orth * fj_orth))
                    ok_j <- is.finite(nf_j) & (nf_j > 1e-12)
                    if (any(ok_j)) {
                      u_unit <- sweep(fj_orth[, ok_j, drop = FALSE], 2L, nf_j[ok_j], "/")
                      ru_ok <- r_unit[, ok_j, drop = FALSE]
                      rj <- pmin(0.999999, pmax(-0.999999, colSums(u_unit * ru_ok)))
                      tau_bart <- rep(1.0, ncol(u_unit))
                      if (max_ac_lag >= 1L) {
                        for (lg in seq_len(max_ac_lag)) {
                          idx1 <- 1L:(m_hold - lg)
                          idx2 <- (1L + lg):m_hold
                          ac_u <- colSums(u_unit[idx1, , drop = FALSE] * u_unit[idx2, , drop = FALSE])
                          ac_r <- colSums(ru_ok[idx1, , drop = FALSE] * ru_ok[idx2, , drop = FALSE])
                          tau_bart <- tau_bart + 2.0 * (1.0 - lg / m_hold) * pmax(0.0, ac_u * ac_r)
                        }
                      }
                      df_eff_j <- pmax(2.0, df_inc / pmax(1.0, tau_bart))
                      tj <- rj * sqrt(df_eff_j / pmax(1.0 - rj * rj, 1e-12))
                      pj <- stats::pt(tj, df = df_eff_j, lower.tail = FALSE)
                      min_p_kk[ok_j] <- pmin(min_p_kk[ok_j], pj)
                    }
                  }
                  ip_oos[kk, ] <- min_p_kk
                }
                raw_inc <- sub_results[[b]]$incompatible_p[, v_use, drop = FALSE]
                sub_results[[b]]$incompatible_p[, v_use] <- pmax(raw_inc, ip_oos)
              }

              sub_results[[b]]$scores[, v_use] <- sc_mat
              sub_scores[[b]][, v_use] <- sc_mat
              if (evidence == "calibrated") {
                sub_results[[b]]$task_p[, v_use] <- tp_mat
                sub_results[[b]]$fallback_p[, v_use] <- fp_mat
              }
            }
          }
        }
      }
    }

    best_out <- list(results = sub_results, scores = sub_scores, names = sub_names, guarded = lobo_guarded)
    if (n_comparable_blocks >= 2L) break
  }
  best_out
}

# Compute a parcel-masked Gaussian spatial affinity matrix W_ij = exp(-d_ij^2 / (2 * sigma^2))
# from 3D voxel coordinates. When spatial_fwhm is NULL, sigma defaults to 1.5x
# the median nearest-neighbor distance. Cross-parcel weights are strictly zeroed
# so anatomical boundaries are respected.
hrf_compute_spatial_weights <- function(spatial_coords, spatial_groups, spatial_fwhm) {
  if (is.null(spatial_coords)) return(NULL)
  v <- nrow(spatial_coords)
  dmat <- as.matrix(stats::dist(spatial_coords))
  if (is.null(spatial_fwhm)) {
    pos_d <- apply(dmat, 1L, function(row) {
      p <- row[row > 0]
      if (length(p)) min(p) else NA_real_
    })
    sigma <- if (any(is.finite(pos_d))) stats::median(pos_d, na.rm = TRUE) * 1.5 else 1.0
    sigma <- max(sigma, 1e-6)
  } else {
    sigma <- max(spatial_fwhm / sqrt(8 * log(2)), 1e-6)
  }
  w <- exp(-(dmat^2) / (2 * sigma^2))
  if (!is.null(spatial_groups)) {
    same_group <- outer(spatial_groups, spatial_groups, "==")
    w[!same_group] <- 0
  }
  w
}

#' Estimate HRF shapes from other runs, with optional spatial regularization
#'
#' @param bold Either a \code{"medusa_nifti_ts"} object from
#'   \code{\link{read_nifti_ts}} or \code{\link{read_fmriprep_subject}}
#'   (automatically supplying \code{$bold}, \code{$tr}, \code{$parcel_ids},
#'   spatial \code{$geometry}/\code{$voxel_map}, and any attached \code{$events},
#'   \code{$nuisance}, and \code{$valid_rows}) or a named list of time-by-voxel
#'   numeric matrices for one participant (with identical unique voxel column IDs
#'   across runs).
#' @param events Either a combined multi-run \code{data.frame} containing \code{onset},
#'   \code{condition}, optional \code{duration}, and a run column (\code{run_col},
#'   omitted only for single-run inputs), or a run-named list of per-run
#'   \code{data.frame}s in \code{bold} order (e.g., from
#'   \code{\link{read_bids_events}}). Optional when \code{bold} is a
#'   \code{"medusa_nifti_ts"} object with \code{$events} populated by
#'   \code{\link{read_fmriprep_subject}}.
#' @param tr Common acquisition interval in seconds. Optional when \code{bold} is
#'   a \code{"medusa_nifti_ts"} object (or carries \code{tr} attributes) with a
#'   positive finite repetition time.
#' @param kernel_grid Matrix or list of equal-length candidate causal HRFs, sampled
#'   at \code{tr} starting at lag zero. Defaults to
#'   \code{hrf_library(tr, preset = "medusa")} when \code{NULL}. Honors
#'   \code{attr(kernel_grid, "normalize")} (\code{"signed_sum"},
#'   \code{"positive_lobe"}, or \code{"peak"}), automatically switching to
#'   \code{"positive_lobe"} when unattributed candidates span heterogeneous
#'   undershoot ratios (and defaulting to \code{"signed_sum"} otherwise).
#' @param nuisance Optional matching list of time-by-regressor matrices (or
#'   numeric \code{data.frame}s; a single matrix/\code{data.frame} is also accepted
#'   for single-run inputs), or a \code{"medusa_confounds"} object from
#'   \code{\link{read_fmriprep_confounds}} (which also supplies \code{valid_rows}
#'   unless overridden). An intercept and linear trend are always included
#'   separately for each run.
#' @param valid_rows Optional matching list of logical observation masks (or a
#'   single logical vector for single-run inputs, or a \code{"medusa_confounds"}
#'   object); FALSE and NA omit rows from training fits without deleting their
#'   acquisition times.
#' @param time_offset First acquisition time, scalar or named numeric run vector.
#' @param spatial_groups Optional voxel parcel labels in voxel column order
#'   (named by voxel IDs or unnamed of length equal to voxel count). Defaults to
#'   \code{bold$parcel_ids} when \code{bold} is a \code{"medusa_nifti_ts"} object
#'   read with an \code{atlas}. Labels must be nonmissing and nonempty. Parcels
#'   must be defined independently of target-run responses; no implicit whole-brain
#'   parcel is constructed.
#' @param pooling HRF spatial pooling strategy: \code{"voxel"} (default, even for
#'   atlas-free NIfTI inputs; selects HRFs per voxel with optional parcel anchor
#'   regularization), \code{"parcel"} (shares one HRF per supplied parcel), or
#'   \code{"graph"} (sparse bilateral spatial-graph pooling across local in-mask
#'   geodesic or coordinate neighborhoods, respecting noise borders and optional
#'   soft/hard parcel priors without \eqn{O(V^2)} dense matrices).
#' @param spatial_strength Nonnegative fixed penalty on voxel candidate distance
#'   from the training-derived parcel HRF; requires spatial_groups. Zero disables
#'   the soft penalty. Only used with voxel pooling; not automatically tuned.
#' @param fallback_kernel Index of the prespecified fallback candidate, default 1.
#' @param min_r2 Minimum mean adjusted partial R-squared for a supported selection,
#'   default 0.01. This is a configurable heuristic, not a significance threshold.
#' @param min_training_runs Minimum usable other runs per voxel, default 1.
#' @param min_parcel_voxels Minimum eligible training voxels per parcel, default 5.
#' @param batch_size Maximum voxel columns per native scoring block.
#' @param return_scores Retain candidate-by-voxel training score matrices per fold.
#' @param amplitude_model Training amplitude parameterization: \code{"condition"}
#'   (fast default; shared amplitude per condition, plus any \code{hrf_modulators}),
#'   \code{"trial"} (unregularized free amplitude per event), \code{"trial_ridge"}
#'   (SVD fractional-ridge trial deviations with matched effective degrees of freedom
#'   \code{fracridge} across candidates, robust to rapid ITIs and zero-mean modulation),
#'   or \code{"auto"} (scores with \code{"condition"} first and automatically rescues
#'   both zero-mean and mixed mean-plus-modulated trial-varying parcels/voxels via
#'   \code{"trial_ridge"} when calibrated training-run task evidence supports it).
#' @param hrf_modulators Optional trial-level parametric modulator(s) included in
#'   Step-1 HRF scoring: \code{"auto"} to automatically include numeric within-condition
#'   modulator columns present in \code{events}, a one-sided formula (e.g.,
#'   \code{~ load_c + rpe}), a character vector of column names in \code{events},
#'   or a per-run list of numeric vectors/matrices/data.frames aligned with
#'   \code{events}. Default \code{NULL}.
#' @param fracridge Target fractional effective degrees of freedom (in \code{[0.05, 0.85]})
#'   for within-condition trial deviations when \code{amplitude_model} is
#'   \code{"trial_ridge"} or \code{"auto"} (default \code{0.25}).
#' @param noise_pcs Cross-validated GLMdenoise-style background noise-pool temporal PCs:
#'   \code{"auto"} (default; selects \eqn{0 \dots \code{max_noise_pcs}} PCs on modern
#'   AR/calibrated fits via AR-prewhitened Gavish-Donoho gating and disjoint spatial
#'   bi-cross-validation), \code{0L}/\code{FALSE}/\code{"none"} (disabled), or a
#'   fixed positive integer count.
#' @param max_noise_pcs Maximum candidate noise-pool PCs evaluated when
#'   \code{noise_pcs = "auto"} (default \code{10L}).
#' @param noise_pool Optional explicit background noise-pool specification (logical
#'   mask of length \code{ncol(bold[[1]])}, integer column indices, or character
#'   voxel IDs, e.g., WM/CSF/background sensors). When \code{NULL}, identified
#'   automatically from task-unrelated background cortex.
#' @param noise_model Default ar1 uses pooled, grid-REML covariance estimates;
#'   ols disables whitening. Pooling uses supplied spatial_groups or the run.
#' @param noise_rho Optional fixed AR(1) coefficient, scalar or named in run
#'   order. Bypasses noise estimation. Requires noise_model = "ar1".
#' @param noise_grid Ordered AR(1) grid within [-0.95, 0.95], default -0.8 to 0.9
#'   in steps of 0.1. Boundary estimates are explicitly labeled.
#' @param evidence Default calibrated uses conditional GLS F tests with library
#'   corrections, prespecified-shape comparison, and training-run compatibility.
#'   Legacy retains the adjusted-R-squared heuristic. Conditional tests are exact
#'   for known Gaussian AR covariance and a correct mean model; estimated noise,
#'   non-Gaussian errors, and model misspecification require empirical validation.
#' @param evidence_alpha Per-voxel evidence threshold, default 0.05. Corrects the
#'   candidate search and compatibility comparisons across training runs, not
#'   multiple testing across the brain. Not a posterior probability.
#' @param canonical_strength Fixed shape-distance penalty toward fallback_kernel
#'   in calibrated mode, default 0.01. Zero removes this additional shrinkage.
#' @param spatial_coords Optional numeric matrix of 3D voxel coordinates (N x 3)
#'   used for local Gaussian-weighted anchor or graph pooling. Automatically
#'   populated from \code{bold$voxel_map[, c("x", "y", "z")]} when \code{bold} is
#'   a \code{"medusa_nifti_ts"} object and \code{spatial_fwhm} is specified or
#'   \code{pooling = "graph"}.
#' @param spatial_fwhm Optional numeric spatial Gaussian FWHM (in coordinate
#'   units) for local anchor or graph pooling. When \code{NULL} under
#'   \code{pooling = "graph"}, defaults to \code{2.5 * median(spacing)} on
#'   volumetric lattices or \code{2.5} times the median nearest-neighbor distance.
#' @param selection_mode Candidate selection rule: `"hard"` (default) selects a
#'   single discrete winning HRF column index per voxel/parcel; `"soft_average"`
#'   constructs a continuous Empirical-Bayes / Boltzmann evidence-weighted
#'   composite HRF kernel across compatible neighborhood candidates blended with
#'   the prespecified fallback kernel.
#' @param noise_groups Optional voxel labels defining noise covariance pooling
#'   neighborhoods, in voxel column order. Defaults to \code{spatial_groups} when
#'   omitted (except under \code{pooling = "graph"} with \code{parcel_boundary}
#'   set to \code{"soft"} or \code{"ignore"}, where noise covariance is pooled
#'   bilaterally over the sparse graph).
#' @param run_col Column name in \code{events} identifying runs when \code{events}
#'   is supplied as a combined multi-run \code{data.frame}. Default \code{"run"}.
#' @param spatial_graph Optional prebuilt \code{"medusa_spatial_graph"} (from
#'   \code{\link{build_spatial_graph}}), sparse adjacency matrix, or edge
#'   \code{data.frame} (e.g., cortical surface mesh) used when
#'   \code{pooling = "graph"}.
#' @param parcel_boundary Boundary handling when \code{spatial_groups} is present
#'   with \code{pooling = "graph"}: \code{"soft"} (default; applies prior factor
#'   \code{parcel_cross_weight} across borders, modulated upward when cross-run
#'   HRF concordance agrees and suppressed to zero when active profiles disagree),
#'   \code{"hard"} (strictly blocks cross-parcel edges), or \code{"ignore"}.
#' @param parcel_cross_weight Baseline cross-parcel prior factor in \code{[0, 1]}
#'   when \code{pooling = "graph"} and \code{parcel_boundary = "soft"} (default
#'   \code{0.35}).
#' @param max_neighbors Maximum non-self spatial neighbors per voxel in
#'   \code{pooling = "graph"} (default \code{32L}).
#' @param max_hrf_strata Maximum quantized composite HRF waveform prototypes per
#'   run in \code{pooling = "graph"} with \code{selection_mode = "soft_average"}
#'   so Step-2 inverse operator caching remains compact at whole-brain scale
#'   (default \code{48L}). Continuous weights are preserved in \code{kernel_weights}.
#' @param max_noise_strata Maximum bilateral REML noise strata per run when
#'   \code{pooling = "graph"} (default \code{10L}).
#' @param highpass Optional discrete cosine transform (DCT) highpass cutoff
#'   period in seconds for run-level scanner drift removal. Defaults to
#'   \code{128} in modern AR/calibrated mode (\code{Inf} / disabled in legacy
#'   OLS/legacy mode).
#' @return An object of class crossrun_hrf with normalized kernels, per-target-run
#'   selections and training manifests, parcel anchors, run status/design summaries,
#'   optional candidate scores, voxel/run IDs, and frozen settings (including
#'   \code{settings$kernel_normalize}). When \code{selection_mode = "soft_average"},
#'   also includes per-target-run candidate weight matrices (\code{kernel_weights})
#'   and normalized composite HRF kernel matrices (\code{selected_kernels}).
#' @details When multiple runs are supplied, each target run is excluded from
#'   its own HRF selection, including parcel anchors and fallback decisions.
#'   When only a single run is supplied (`length(bold) == 1L`), usable
#'   observations are partitioned into contiguous temporal sub-blocks (3 blocks
#'   for longer runs, 2 halves for shorter runs) that are scored against the
#'   full causal event design using full-run AR(1) covariance estimates and
#'   pooled across sub-blocks with cross-block compatibility testing, while
#'   returning a single-run `crossrun_hrf` object for full-run deconvolution.
#'   Training fits have run-specific
#'   condition or event amplitudes and nuisance coefficients, with one shared
#'   candidate HRF across conditions. They do not fit unrestricted trial
#'   timecourses or use RPE.
#'   Native SVD projections are shared across voxel blocks. Scores are adjusted
#'   partial R-squared after removing nuisance, averaged equally across usable
#'   training runs. Parcel scores average these voxel scores equally, retaining
#'   voxel-specific amplitudes rather than averaging BOLD first. In voxel mode,
#'   selection maximizes score minus spatial_strength times normalized squared
#'   distance to the reliable parcel anchor. Weak/insufficient voxel fits fall
#'   back to a reliable parcel anchor, then the prespecified fallback kernel.
#'   This is a discrete shape penalty, not Bayesian posterior inference, a local
#'   adjacency prior, or spatial smoothing of neural activity. Library, thresholds,
#'   parcels, and penalty must be fixed externally or tuned within training data.
#'   Calibrated mode additionally penalizes distance from the prespecified shape.
#'   The legacy gate accepted null free-event fits in colored-noise simulations.
#'   Calibrated mode tests task support, departures from the prespecified shape
#'   using pairwise encompassing models, and compatibility with every usable
#'   training run. Fisher combination uses independent runs; Bonferroni corrections
#'   account for candidate comparisons. Unsupported or inconsistent shapes fall
#'   back. Parcel anchors are admitted either when at least min_parcel_voxels
#'   voxels are individually supported or when the parcel-level Cauchy-combined
#'   p-value (hrf_cauchy_p(), valid under arbitrary spatial correlation within a
#'   parcel) passes the candidate-corrected evidence threshold.
#'   Run compatibility cannot be assessed with a single training run. There is
#'   no access to target-run vascular shape or guarantee of transfer to that run.
#'   AR covariance is estimated per run using a fixed event-amplitude mean model
#'   and, when residual degrees of freedom allow, its first two temporal
#'   derivatives. Noise likelihood profiles are pooled, not the BOLD signals.
#'   All whitening uses the original acquisition clock, including gaps. No
#'   automatic nested tuning or physiological amplitude calibration is included.
#'   Nonfinite/constant/nuisance-only voxel runs are omitted; observation masks are
#'   common across voxels. Candidate task ranks must match within a run and leave
#'   residual degrees of freedom, otherwise that run cannot inform HRF selection.
#' @export
estimate_crossrun_hrf <- function(bold, events = NULL, tr = NULL, kernel_grid = NULL, nuisance = NULL,
    valid_rows = NULL, time_offset = 0, spatial_groups = NULL,
    pooling = c("voxel", "parcel", "graph"), spatial_strength = 0, fallback_kernel = 1L,
    min_r2 = 0.01, min_training_runs = 1L, min_parcel_voxels = 5L,
    batch_size = 2048L, return_scores = FALSE,
    amplitude_model = c("condition", "trial", "trial_ridge", "auto"),
    noise_model = c("ar1", "ols"), noise_rho = NULL,
    noise_grid = seq(-0.8, 0.9, by = 0.1), evidence = c("calibrated", "legacy"),
    evidence_alpha = 0.05, canonical_strength = 0.01,
    spatial_coords = NULL, spatial_fwhm = NULL,
    selection_mode = c("hard", "soft_average"),
    noise_groups = NULL, run_col = "run",
    spatial_graph = NULL, parcel_boundary = c("soft", "hard", "ignore"),
    parcel_cross_weight = 0.35, max_neighbors = 32L,
    max_hrf_strata = 48L, max_noise_strata = 10L,
    highpass = NULL,
    hrf_modulators = NULL, fracridge = 0.25,
    noise_pcs = "auto", max_noise_pcs = 10L, noise_pool = NULL) {
  nuisance_missing <- missing(nuisance)
  valid_rows_missing <- missing(valid_rows)
  bold_unpacked <- hrf_unpack_bold_input(bold)
  bold <- bold_unpacked$bold
  hrf_validate_bold(bold)
  if (inherits(nuisance, "medusa_confounds")) {
    if (valid_rows_missing) valid_rows <- nuisance$valid_rows
    nuisance <- nuisance$nuisance
  }
  if (inherits(valid_rows, "medusa_confounds")) {
    valid_rows <- valid_rows$valid_rows
  }
  if (is.null(events)) events <- bold_unpacked$events
  if (is.null(events)) {
    stop(
      "Supply 'events' (or pass a 'medusa_nifti_ts' object with '$events' populated by read_fmriprep_subject()).",
      call. = FALSE
    )
  }
  if (nuisance_missing && is.null(nuisance) && !is.null(bold_unpacked$nuisance)) {
    nuisance <- bold_unpacked$nuisance
  }
  if (valid_rows_missing && is.null(valid_rows) && !is.null(bold_unpacked$valid_rows)) {
    valid_rows <- bold_unpacked$valid_rows
  }
  pooling <- match.arg(pooling)
  parcel_boundary <- match.arg(parcel_boundary)
  amplitude_model <- match.arg(amplitude_model)
  noise_model <- match.arg(noise_model)
  evidence <- match.arg(evidence)
  selection_mode <- match.arg(selection_mode)
  modern_hrf <- identical(noise_model, "ar1") && identical(evidence, "calibrated")
  highpass_explicit <- !is.null(highpass) && !isFALSE(highpass)
  highpass_sec <- if (is.null(highpass)) {
    if (modern_hrf) 128.0 else Inf
  } else if (isFALSE(highpass)) {
    Inf
  } else {
    checkmate::assert_number(highpass, lower = 0, na.ok = FALSE)
    if (!is.finite(highpass) || highpass <= 0) Inf else as.numeric(highpass)
  }
  checkmate::assert_number(evidence_alpha, lower = .Machine$double.eps, upper = 0.5, finite = TRUE)
  checkmate::assert_number(canonical_strength, lower = 0, finite = TRUE)
  checkmate::assert_number(fracridge, lower = 0.05, upper = 0.95, finite = TRUE)
  checkmate::assert_number(parcel_cross_weight, lower = 0, upper = 1, finite = TRUE)
  checkmate::assert_integerish(max_neighbors, lower = 1L, len = 1L, any.missing = FALSE)
  checkmate::assert_integerish(max_hrf_strata, lower = 2L, len = 1L, any.missing = FALSE)
  checkmate::assert_integerish(max_noise_strata, lower = 1L, len = 1L, any.missing = FALSE)
  checkmate::assert_numeric(noise_grid, lower = -0.95, upper = 0.95, min.len = 2L,
    any.missing = FALSE, finite = TRUE, unique = TRUE, sorted = TRUE)
  if (noise_model == "ols" && !is.null(noise_rho)) stop("noise_rho requires noise_model = 'ar1'")
  if (!is.null(noise_rho)) {
    noise_rho <- hrf_run_numeric(noise_rho, bold, "noise_rho")
    checkmate::assert_numeric(noise_rho, lower = -0.95, upper = 0.95)
  }
  if (is.null(tr)) tr <- bold_unpacked$tr
  if (is.null(tr) || (length(tr) == 1L && is.na(tr))) {
    stop("Supply a positive finite 'tr' (could not infer repetition time from 'bold').", call. = FALSE)
  }
  checkmate::assert_number(tr, lower = 0.01, finite = TRUE)
  if (is.null(kernel_grid)) {
    kernel_grid <- hrf_library(tr, preset = "medusa")
  }
  if (!is.null(attr(kernel_grid, "tr", exact = TRUE)) &&
      !isTRUE(all.equal(attr(kernel_grid, "tr", exact = TRUE), tr)))
    stop("kernel_grid sampling TR does not match tr")
  parameters <- attr(kernel_grid, "parameters", exact = TRUE)
  explicit_norm <- if (!is.null(attr(kernel_grid, "normalize", exact = TRUE))) {
    match.arg(attr(kernel_grid, "normalize", exact = TRUE), c("signed_sum", "positive_lobe", "peak"))
  } else {
    NULL
  }
  kernels_list <- build_decon_kernel_grid(c(0, 1), kernel_grid, normalize = explicit_norm)
  kernel_normalize <- attr(kernels_list, "normalize", exact = TRUE)
  if (kernel_normalize == "signed_sum" &&
      any(vapply(kernels_list, function(h) sum(abs(h)) > 100, logical(1))))
    stop("Candidate signed sums are too close to zero for stable unit-sum normalization")
  kernels <- do.call(cbind, kernels_list)
  attr(kernels, "normalize") <- kernel_normalize
  candidate_ids <- if (is.matrix(kernel_grid)) colnames(kernel_grid) else names(kernel_grid)
  if (is.null(candidate_ids)) candidate_ids <- paste0("hrf_", seq_len(ncol(kernels)))
  if (anyNA(candidate_ids) || any(!nzchar(candidate_ids)) || anyDuplicated(candidate_ids))
    stop("Candidate names must be unique and nonempty")
  colnames(kernels) <- candidate_ids
  is_single_run <- length(bold) == 1L
  checkmate::assert_integerish(fallback_kernel, lower = 1, upper = ncol(kernels), len = 1L)
  checkmate::assert_number(spatial_strength, lower = 0, finite = TRUE)
  checkmate::assert_number(min_r2, lower = 0, upper = 1, finite = TRUE)
  checkmate::assert_integerish(min_training_runs, lower = 1,
    upper = if (is_single_run) 3L else length(bold) - 1L, len = 1L)
  checkmate::assert_integerish(min_parcel_voxels, lower = 1, len = 1L)
  checkmate::assert_integerish(batch_size, lower = 1, len = 1L)
  checkmate::assert_flag(return_scores)
  voxel_ids <- colnames(bold[[1L]])
  if (is.null(spatial_groups) && !is.null(bold_unpacked$parcel_ids)) {
    p_ids <- bold_unpacked$parcel_ids
    if (length(p_ids) == length(voxel_ids) && !anyNA(p_ids) && all(nzchar(as.character(p_ids)))) {
      spatial_groups <- stats::setNames(as.character(p_ids), voxel_ids)
    }
  }
  if (!is.null(spatial_fwhm))
    checkmate::assert_number(spatial_fwhm, lower = .Machine$double.eps, finite = TRUE)
  if (is.null(spatial_coords) && (!is.null(spatial_fwhm) || pooling == "graph") &&
      !is.null(bold_unpacked$voxel_map) &&
      all(c("x", "y", "z") %in% names(bold_unpacked$voxel_map)) &&
      nrow(bold_unpacked$voxel_map) == length(voxel_ids)) {
    sc_auto <- as.matrix(bold_unpacked$voxel_map[, c("x", "y", "z"), drop = FALSE])
    if (all(is.finite(sc_auto))) {
      rownames(sc_auto) <- voxel_ids
      spatial_coords <- sc_auto
    }
  }
  if (!is.null(spatial_coords)) {
    if (is.data.frame(spatial_coords)) spatial_coords <- as.matrix(spatial_coords)
    if (is.atomic(spatial_coords) && is.null(dim(spatial_coords)))
      spatial_coords <- matrix(spatial_coords, ncol = 1L, dimnames = list(names(spatial_coords), NULL))
    checkmate::assert_matrix(spatial_coords, mode = "numeric", nrows = length(voxel_ids),
      min.cols = 1L, any.missing = FALSE)
    if (any(!is.finite(spatial_coords))) stop("spatial_coords must be finite")
    if (!is.null(rownames(spatial_coords)) && !identical(rownames(spatial_coords), voxel_ids))
      stop("spatial_coords rownames must match voxel column order")
    if (is.null(spatial_groups) && pooling != "graph")
      spatial_groups <- stats::setNames(rep("volume", length(voxel_ids)), voxel_ids)
  }
  if (!is.null(spatial_groups)) {
    if (!is.atomic(spatial_groups) || length(spatial_groups) != length(voxel_ids) ||
        (!is.null(names(spatial_groups)) && !identical(names(spatial_groups), voxel_ids)) ||
        anyNA(spatial_groups) || any(!nzchar(as.character(spatial_groups))))
      stop("spatial_groups must be named nonmissing labels in voxel column order")
    spatial_groups <- as.character(spatial_groups)
  } else if (pooling == "parcel" || (pooling == "voxel" && spatial_strength > 0)) {
    stop("Parcel pooling/spatial regularization requires explicit spatial_groups")
  }
  if (pooling != "voxel" && spatial_strength != 0)
    stop("spatial_strength applies only to voxel pooling")
  if (!is.null(noise_groups)) {
    if (!is.atomic(noise_groups) || length(noise_groups) != length(voxel_ids) ||
        (!is.null(names(noise_groups)) && !identical(names(noise_groups), voxel_ids)) ||
        anyNA(noise_groups) || any(!nzchar(as.character(noise_groups))))
      stop("noise_groups must be nonmissing labels in voxel column order")
    noise_groups <- stats::setNames(as.character(noise_groups), voxel_ids)
  }
  spatial_graph_obj <- NULL
  if (pooling == "graph" || !is.null(spatial_graph)) {
    if (!is.null(spatial_graph)) {
      spatial_graph_obj <- build_spatial_graph(
        spatial_graph,
        spatial_fwhm = spatial_fwhm,
        max_neighbors = max_neighbors,
        spatial_groups = spatial_groups,
        parcel_boundary = parcel_boundary,
        n_voxels = length(voxel_ids),
        voxel_ids = voxel_ids
      )
    } else if (!is.null(bold_unpacked$voxel_map) && nrow(bold_unpacked$voxel_map) == length(voxel_ids)) {
      spatial_graph_obj <- build_spatial_graph(
        list(voxel_map = bold_unpacked$voxel_map, geometry = bold_unpacked$geometry),
        spatial_fwhm = spatial_fwhm,
        max_neighbors = max_neighbors,
        spatial_groups = spatial_groups,
        parcel_boundary = parcel_boundary,
        voxel_ids = voxel_ids
      )
    } else if (!is.null(spatial_coords)) {
      spatial_graph_obj <- build_spatial_graph(
        spatial_coords,
        spatial_fwhm = spatial_fwhm,
        max_neighbors = max_neighbors,
        spatial_groups = spatial_groups,
        parcel_boundary = parcel_boundary,
        voxel_ids = voxel_ids
      )
    } else {
      stop(
        "pooling = 'graph' requires spatial geometry (a 'medusa_nifti_ts' object, 'spatial_coords', or 'spatial_graph').",
        call. = FALSE
      )
    }
  }
  voxel_csr_graph <- NULL
  if (pooling != "graph" && !is.null(spatial_coords) && length(voxel_ids) > 2500L) {
    med_nn_v <- estimate_median_nn_dist_cpp(spatial_coords)
    fwhm_v <- if (is.null(spatial_fwhm)) 1.5 * med_nn_v * sqrt(8.0 * log(2.0)) else spatial_fwhm
    voxel_csr_graph <- build_spatial_graph(
      spatial_coords,
      spatial_fwhm = fwhm_v,
      max_neighbors = max_neighbors,
      spatial_groups = spatial_groups,
      parcel_boundary = "hard",
      voxel_ids = voxel_ids
    )
  }
  spatial_weights <- if (pooling != "graph" && is.null(voxel_csr_graph)) {
    hrf_compute_spatial_weights(spatial_coords, spatial_groups, spatial_fwhm)
  } else NULL
  offsets <- hrf_run_numeric(time_offset, bold, "time_offset")
  events <- hrf_resolve_events_input(events, bold, run_col = run_col, allow_empty_runs = TRUE)
  mod_list <- hrf_resolve_modulators_input(hrf_modulators, events, bold)
  nuisance <- hrf_resolve_nuisance_input(nuisance, bold)
  valid_rows <- hrf_resolve_valid_rows_input(valid_rows, bold)
  per_run <- run_results <- noise <- design_manifest <- event_manifest <- vector("list", length(bold))
  names(per_run) <- names(run_results) <- names(noise) <- names(design_manifest) <- names(event_manifest) <- names(bold)
  per_run_tr <- run_results_tr <- if (amplitude_model == "auto") {
    stats::setNames(vector("list", length(bold)), names(bold))
  } else NULL
  has_auto_tr <- FALSE
  if (!is.null(spatial_groups)) names(spatial_groups) <- voxel_ids
  eff_noise_groups <- if (!is.null(noise_groups)) {
    noise_groups
  } else if (pooling == "graph" && parcel_boundary != "hard") {
    NULL
  } else {
    spatial_groups
  }
  noise_graph_use <- if (pooling == "graph") spatial_graph_obj else voxel_csr_graph
  noise_graph_groups <- if (pooling == "graph" && parcel_boundary == "soft") spatial_groups else eff_noise_groups
  noise_cross_w <- if (pooling == "graph") {
    if (is.null(spatial_groups) || parcel_boundary == "ignore") 1.0 else
      if (parcel_boundary == "soft") parcel_cross_weight else 0.0
  } else 0.0
  noise_max_k <- if (pooling == "graph") as.integer(max_noise_strata) else 3L
  if (!any(vapply(events, function(e) is.data.frame(e) && nrow(e) >= 1L, logical(1L))))
    stop("At least one run must contain >= 1 event")
  score_stratum_fracridge <- function(y_sub, des_cond_s, des_trial_s, z_s, rows_s, ar_s,
                                      pairwise_ev = TRUE) {
    n_c <- ncol(y_sub)
    fr_batch <- max(as.integer(batch_size), 8192L)
    if (n_c <= fr_batch) {
      return(hrf_score_run_fracridge(y_sub, des_cond_s, des_trial_s, z_s, rows_s,
        ar_vec = ar_s, fracridge = fracridge, evidence = evidence == "calibrated",
        fallback_index = as.integer(fallback_kernel), pairwise_evidence = pairwise_ev))
    }
    acc <- list(
      scores = matrix(NA_real_, ncol(kernels), n_c),
      signal_status = character(n_c),
      task_rank = rep(NA_integer_, ncol(kernels)),
      nuisance_rank = NA_integer_,
      n_observations = length(rows_s),
      comparable = FALSE
    )
    if (evidence == "calibrated") {
      for (fld in c("task_p", "fallback_p", "incompatible_p")) {
        acc[[fld]] <- matrix(NA_real_, ncol(kernels), n_c)
      }
    }
    for (b_idx in split(seq_len(n_c), ceiling(seq_len(n_c) / fr_batch))) {
      pb <- hrf_score_run_fracridge(y_sub[, b_idx, drop = FALSE], des_cond_s, des_trial_s,
        z_s, rows_s, ar_vec = ar_s, fracridge = fracridge, evidence = evidence == "calibrated",
        fallback_index = as.integer(fallback_kernel), pairwise_evidence = pairwise_ev)
      acc$scores[, b_idx] <- pb$scores
      acc$signal_status[b_idx] <- pb$signal_status
      acc$task_rank <- pb$task_rank
      acc$nuisance_rank <- pb$nuisance_rank
      if (isTRUE(pb$comparable)) acc$comparable <- TRUE
      if (evidence == "calibrated") {
        for (fld in c("task_p", "fallback_p", "incompatible_p")) {
          acc[[fld]][, b_idx] <- pb[[fld]]
        }
      }
    }
    acc
  }
  base_amp_mode <- if (amplitude_model == "auto") "condition" else amplitude_model
  do_step1_noise_pcs <- if (is.null(noise_pcs) || isFALSE(noise_pcs) || identical(noise_pcs, "none") ||
                            (is.numeric(noise_pcs) && length(noise_pcs) == 1L && !is.na(noise_pcs) && as.integer(noise_pcs) == 0L)) {
    FALSE
  } else if (identical(noise_pcs, "auto") || isTRUE(noise_pcs)) {
    modern_hrf || !is.null(noise_pool)
  } else {
    TRUE
  }
  use_dct_step1 <- is.finite(highpass_sec) && highpass_explicit
  step1_pcs_by_run <- vector("list", length(bold))
  for (r in seq_along(bold)) {
    y <- bold[[r]]; ev <- events[[r]]
    checkmate::assert_data_frame(ev, min.rows = 0L)
    checkmate::assert_subset(c("onset", "condition"), names(ev))
    checkmate::assert_numeric(ev$onset, any.missing = FALSE, finite = TRUE)
    labels <- as.character(ev$condition)
    if (nrow(ev) > 0L && (anyNA(labels) || any(!nzchar(labels))))
      stop("Event conditions must be nonmissing and nonempty")
    durations <- if (is.null(ev$duration)) rep(0, nrow(ev)) else ev$duration
    checkmate::assert_numeric(durations, lower = 0, any.missing = FALSE, finite = TRUE)
    checkmate::assert_matrix(nuisance[[r]], mode = "numeric", nrows = nrow(y))
    mask <- valid_rows[[r]]
    checkmate::assert_logical(mask, len = nrow(y))
    mask <- !is.na(mask) & mask
    dct_r <- if (use_dct_step1) {
      hrf_build_dct_drift_cols(nrow(y), tr, sum(mask), highpass_sec = highpass_sec)
    } else matrix(numeric(), nrow(y), 0L)
    z <- cbind(intercept = 1, trend = seq(-1, 1, length.out = nrow(y)), nuisance[[r]], dct_r)
    if (any(!is.finite(z[mask, , drop = FALSE]))) stop("Nuisance values must be finite on usable rows")
    z_score <- z
    noise[[r]] <- hrf_estimate_noise(y, ev, tr, offsets[r], kernels, fallback_kernel,
      z, mask, eff_noise_groups, noise_grid, batch_size,
      if (noise_model == "ols") 0 else if (!is.null(noise_rho)) noise_rho[r] else NULL,
      spatial_coords = spatial_coords, spatial_fwhm = spatial_fwhm,
      spatial_graph = noise_graph_use, graph_groups = noise_graph_groups,
      graph_cross_weight = noise_cross_w, max_noise_strata = noise_max_k,
      return_v_quad = (pooling == "graph" && evidence == "calibrated"),
      return_group_cor = (!is.null(eff_noise_groups) && evidence == "calibrated"))
    rho_ref <- if (any(is.finite(noise[[r]]$rho))) stats::median(noise[[r]]$rho, na.rm = TRUE) else 0
    if (nrow(ev) == 0L) {
      result <- list(scores = matrix(NA_real_, ncol(kernels), ncol(y)),
        signal_status = rep("no_events", ncol(y)))
      if (evidence == "calibrated") for (field in c("task_p", "fallback_p", "incompatible_p"))
        result[[field]] <- matrix(NA_real_, ncol(kernels), ncol(y))
      z_obs <- z_score[mask, , drop = FALSE]
      sv_z <- if (nrow(z_obs) > 0L && ncol(z_obs) > 0L) hrf_safe_svd(z_obs, nu = 0, nv = 0)$d else numeric(0L)
      rk_z <- if (length(sv_z) && sv_z[1L] > 0) sum(sv_z > 1e-8 * sv_z[1L]) else 0L
      run_results[[r]] <- result
      per_run[[r]] <- result$scores
      if (amplitude_model == "auto") {
        run_results_tr[[r]] <- result
        per_run_tr[[r]] <- result$scores
      }
      design_manifest[[r]] <- data.frame(run = names(bold)[r], candidate = candidate_ids,
        noise_rho = rho_ref, task_rank = rep(0L, ncol(kernels)), nuisance_rank = as.integer(rk_z),
        n_observations = sum(mask), comparable = FALSE)
      event_manifest[[r]] <- data.frame(run = names(bold)[r], voxel = voxel_ids,
        status = result$signal_status)
      next
    }
    mod_r <- if (!is.null(mod_list)) mod_list[[r]] else NULL
    has_mod_r <- !is.null(mod_r) && is.matrix(mod_r) && ncol(mod_r) > 0L
    des_cond_mod_r <- if (has_mod_r || base_amp_mode == "trial_ridge" || amplitude_model == "auto") {
      hrf_build_modulated_design(nrow(y), ev, mod_r, tr, offsets[r], kernels, mask)
    } else NULL
    des_trial_r <- if (base_amp_mode == "trial_ridge" ||
                       (amplitude_model == "auto" && nrow(ev) >= length(unique(labels)) + 4L && sum(mask) >= 24L)) {
      hrf_event_design_cpp(nrow(y), tr, offsets[r], ev$onset, durations,
        seq_len(nrow(ev)), nrow(ev), kernels)
    } else NULL
    design <- if (base_amp_mode == "trial_ridge") {
      des_trial_r
    } else if (base_amp_mode == "condition" && has_mod_r) {
      des_cond_mod_r
    } else {
      hrf_build_run_design(y, ev, tr, offsets[r], kernels, z_score, mask,
        base_amp_mode, rho_ref, batch_size, fallback_kernel, spatial_groups = spatial_groups)
    }
    result <- list(scores = matrix(NA_real_, ncol(kernels), ncol(y)),
      signal_status = rep("insufficient_observations", ncol(y)))
    if (evidence == "calibrated") for (field in c("task_p", "fallback_p", "incompatible_p"))
      result[[field]] <- matrix(NA_real_, ncol(kernels), ncol(y))
    manifest <- list()
    psi1_r <- if ("psi1" %in% names(noise[[r]])) noise[[r]]$psi1 else rep(0, nrow(noise[[r]]))
    psi2_r <- if ("psi2" %in% names(noise[[r]])) noise[[r]]$psi2 else rep(0, nrow(noise[[r]]))
    psi3_r <- if ("psi3" %in% names(noise[[r]])) noise[[r]]$psi3 else rep(0, nrow(noise[[r]]))
    psi4_r <- if ("psi4" %in% names(noise[[r]])) noise[[r]]$psi4 else rep(0, nrow(noise[[r]]))
    des_id_r <- attr(design, "voxel_design_id")
    cand_des_r <- attr(design, "candidate_designs")
    if (is.null(des_id_r) || is.null(cand_des_r)) {
      des_id_r <- rep(1L, ncol(y))
      cand_des_r <- list(design)
    }
    ar_part_r <- hrf_partition_ar_strata(
      des_id_r, noise[[r]]$rho, psi1_r, psi2_r, psi3_r, psi4_r, ncol(kernels)
    )
    ar_keys_r <- ar_part_r$keys
    for (ak in unique(ar_keys_r)) {
      indices <- which(ar_keys_r == ak)
      idx1 <- indices[1L]
      ar_vec <- as.numeric(ar_part_r$ar_mat[idx1, ])
      rho <- ar_vec[1L]
      des_use <- cand_des_r[[des_id_r[idx1]]]
      part <- if (sum(mask) >= 3L) {
        if (base_amp_mode == "trial_ridge") {
          score_stratum_fracridge(y[, indices, drop = FALSE], des_cond_mod_r, des_use,
            z_score, which(mask), ar_vec)
        } else {
          hrf_score_run_ar(y[, indices, drop = FALSE], des_use, z_score, which(mask),
            as.integer(batch_size), ar_vec = ar_vec, evidence = evidence == "calibrated",
            fallback_index = as.integer(fallback_kernel))
        }
      } else list(scores = matrix(NA_real_, ncol(kernels), length(indices)),
        signal_status = rep("insufficient_observations", length(indices)),
        task_rank = rep(NA_integer_, ncol(kernels)), nuisance_rank = NA_integer_,
        n_observations = sum(mask), comparable = FALSE)
      result$scores[, indices] <- part$scores
      result$signal_status[indices] <- part$signal_status
      if (evidence == "calibrated" && sum(mask) >= 3L)
        for (field in c("task_p", "fallback_p", "incompatible_p")) result[[field]][, indices] <- part[[field]]
      manifest[[length(manifest) + 1L]] <- data.frame(run = names(bold)[r], candidate = candidate_ids,
        noise_rho = rho, task_rank = part$task_rank, nuisance_rank = part$nuisance_rank,
        n_observations = part$n_observations, comparable = part$comparable)
    }
    if (noise_model == "ar1" && evidence == "calibrated" && sum(mask) >= 3L) {
      unknown_noise <- grepl("^insufficient_noise", noise[[r]]$method) &
        !result$signal_status %in% c("nonfinite", "constant", "nuisance_only")
      result$signal_status[unknown_noise] <- "noise_unidentified"
      for (field in c("scores", "task_p", "fallback_p", "incompatible_p"))
        result[[field]][, unknown_noise] <- NA_real_
    }
    run_results[[r]] <- result
    per_run[[r]] <- result$scores
    design_manifest[[r]] <- do.call(rbind, manifest)
    event_manifest[[r]] <- data.frame(run = names(bold)[r], voxel = voxel_ids,
      status = result$signal_status)

    will_try_pcs_r <- do_step1_noise_pcs && sum(mask) >= 24L && (ncol(y) >= 24L || !is.null(noise_pool))
    if (amplitude_model == "auto" && !is.null(des_trial_r)) {
      res_tr_r <- list(scores = matrix(NA_real_, ncol(kernels), ncol(y)),
        signal_status = rep("insufficient_observations", ncol(y)))
      if (evidence == "calibrated") for (field in c("task_p", "fallback_p", "incompatible_p"))
        res_tr_r[[field]] <- matrix(NA_real_, ncol(kernels), ncol(y))
      ar_part_tr <- hrf_partition_ar_strata(
        rep(1L, ncol(y)), noise[[r]]$rho, psi1_r, psi2_r, psi3_r, psi4_r, ncol(kernels)
      )
      for (ak in unique(ar_part_tr$keys)) {
        indices <- which(ar_part_tr$keys == ak)
        ar_vec <- as.numeric(ar_part_tr$ar_mat[indices[1L], ])
        part_tr <- score_stratum_fracridge(y[, indices, drop = FALSE], des_cond_mod_r,
          des_trial_r, z_score, which(mask), ar_vec,
          pairwise_ev = (evidence == "calibrated" && !will_try_pcs_r))
        res_tr_r$scores[, indices] <- part_tr$scores
        res_tr_r$signal_status[indices] <- part_tr$signal_status
        if (evidence == "calibrated") {
          for (field in c("task_p", "fallback_p", "incompatible_p")) {
            res_tr_r[[field]][, indices] <- part_tr[[field]]
          }
        }
      }
      if (noise_model == "ar1" && evidence == "calibrated") {
        unknown_noise <- grepl("^insufficient_noise", noise[[r]]$method) &
          !res_tr_r$signal_status %in% c("nonfinite", "constant", "nuisance_only")
        res_tr_r$signal_status[unknown_noise] <- "noise_unidentified"
        for (field in c("scores", "task_p", "fallback_p", "incompatible_p"))
          res_tr_r[[field]][, unknown_noise] <- NA_real_
      }
      run_results_tr[[r]] <- res_tr_r
      per_run_tr[[r]] <- res_tr_r$scores
      has_auto_tr <- TRUE
    } else if (amplitude_model == "auto") {
      run_results_tr[[r]] <- result
      per_run_tr[[r]] <- result$scores
    }

    # Strict single-run GLMdenoise pass for Step-1 HRF scoring:
    # Uses ONLY run `r` (`bold[r]`, `events[r]`, `nuisance[r]`, `valid_rows[r]`) so
    # zero cross-run or target-run information ever crosses run boundaries, while
    # removing pervasive physiological / global vascular waves before HRF selection.
    if (will_try_pcs_r) {
      eff_t_1r <- hrf_effective_candidates(kernels)$task
      fb_s_1r <- result$scores[fallback_kernel, ]
      r2_base_1r <- if (any(is.finite(fb_s_1r))) {
        min(0.06, max(0.0, as.numeric(stats::quantile(fb_s_1r, probs = 0.35, na.rm = TRUE))))
      } else 0.0
      r2_1r <- apply(result$scores, 2L, function(col_s) {
        if (any(is.finite(col_s))) max(0.0, max(col_s, na.rm = TRUE) - r2_base_1r) else 0.0
      })
      tp_1r <- if (evidence == "calibrated" && !is.null(result$task_p)) {
        pmin(1.0, apply(result$task_p, 2L, function(col_p) {
          if (any(is.finite(col_p))) min(col_p, na.rm = TRUE) else 1.0
        }) * eff_t_1r)
      } else {
        ifelse(r2_1r >= min_r2, 0.01, 1.0)
      }
      r2_base_tr_1r <- 0.0
      r2_tr_1r <- rep(0.0, ncol(y))
      tp_tr_1r <- rep(1.0, ncol(y))
      if (amplitude_model == "auto" && !is.null(des_trial_r)) {
        fb_tr_1r <- res_tr_r$scores[fallback_kernel, ]
        if (any(is.finite(fb_tr_1r))) {
          r2_base_tr_1r <- min(0.12, max(0.0, as.numeric(stats::quantile(fb_tr_1r, probs = 0.35, na.rm = TRUE))))
        }
        r2_tr_1r <- apply(res_tr_r$scores, 2L, function(col_s) {
          if (any(is.finite(col_s))) max(0.0, max(col_s, na.rm = TRUE) - r2_base_tr_1r) else 0.0
        })
        if (evidence == "calibrated" && !is.null(res_tr_r$task_p)) {
          tp_tr_1r <- pmin(1.0, apply(res_tr_r$task_p, 2L, function(col_p) {
            if (any(is.finite(col_p))) min(col_p, na.rm = TRUE) else 1.0
          }) * eff_t_1r)
        } else {
          tp_tr_1r <- ifelse(r2_tr_1r >= min_r2, 0.01, 1.0)
        }
        tr_exc <- (r2_tr_1r >= max(0.035, 1.5 * min_r2))
        r2_1r[tr_exc] <- pmax(r2_1r[tr_exc], r2_tr_1r[tr_exc])
        if (any(tr_exc)) {
          tp_1r[tr_exc] <- pmin(tp_1r[tr_exc], tp_tr_1r[tr_exc])
        }
      }
      r2_adj_1r <- r2_1r
      tp_adj_1r <- ifelse(r2_adj_1r < 0.015, pmax(tp_1r, 0.35), tp_1r)
      if (!is.null(spatial_groups)) {
        grp_cor_1r <- noise[[r]]$group_spatial_cor
        pool_grp_1r <- function(sc_m, tp_m, vg, rho_s, base_r2) {
          ok_v <- vg[colSums(is.finite(sc_m[, vg, drop = FALSE])) > 0L]
          if (length(ok_v) < 2L) return(list(r2 = 0.0, tp = 1.0))
          pl_s <- rowMeans(sc_m[, ok_v, drop = FALSE], na.rm = TRUE)
          r2_g <- if (any(is.finite(pl_s))) max(0.0, max(pl_s, na.rm = TRUE) - base_r2) else 0.0
          if (evidence != "calibrated" || is.null(tp_m)) {
            return(list(r2 = r2_g, tp = if (r2_g >= min_r2) 0.01 else 1.0))
          }
          p_sub <- pmin(pmax(tp_m[, ok_v, drop = FALSE], 1e-15), 1 - 1e-15)
          z_sub <- matrix(stats::qnorm(as.vector(p_sub), lower.tail = FALSE), nrow = nrow(p_sub), ncol = ncol(p_sub))
          z_sub[!is.finite(tp_m[, ok_v, drop = FALSE])] <- 0.0
          m_eff <- pmax(rowSums(is.finite(tp_m[, ok_v, drop = FALSE])), 1.0)
          denom <- sqrt(m_eff * (1.0 + pmax(m_eff - 1.0, 0.0) * max(0.0, min(0.95, rho_s))))
          p_g <- min(1.0, min(stats::pnorm(rowSums(z_sub) / denom, lower.tail = FALSE), na.rm = TRUE) * eff_t_1r)
          list(r2 = r2_g, tp = p_g)
        }
        for (gg in unique(spatial_groups)) {
          vg <- which(spatial_groups == gg)
          if (length(vg) < 2L) next
          rs_1r <- if (!is.null(grp_cor_1r) && gg %in% names(grp_cor_1r) && is.finite(grp_cor_1r[[gg]])) grp_cor_1r[[gg]] else 0.25
          pg_c <- pool_grp_1r(result$scores, result$task_p, vg, rs_1r, r2_base_1r)
          r2_g <- pg_c$r2; tp_g <- pg_c$tp
          if (amplitude_model == "auto" && !is.null(des_trial_r)) {
            pg_t <- pool_grp_1r(res_tr_r$scores, res_tr_r$task_p, vg, rs_1r, r2_base_tr_1r)
            if (pg_t$r2 >= max(0.035, 1.5 * min_r2)) {
              r2_g <- max(r2_g, pg_t$r2)
              tp_g <- min(tp_g, pg_t$tp)
            }
          }
          if (r2_g >= min_r2 && tp_g <= evidence_alpha) {
            r2_adj_1r[vg] <- pmax(r2_adj_1r[vg], r2_g)
            tp_adj_1r[vg] <- pmin(tp_adj_1r[vg], tp_g)
          }
        }
      }
      sel_1r <- data.frame(
        best_adjusted_partial_r2 = r2_adj_1r,
        selected_adjusted_partial_r2 = r2_adj_1r,
        selected_task_p = tp_adj_1r,
        status = ifelse(tp_adj_1r <= evidence_alpha & r2_adj_1r >= min_r2, "supported", "fallback_prespecified"),
        stringsAsFactors = FALSE
      )
      pcs_1r <- hrf_extract_cv_noise_pcs(
        bold = bold[r],
        events = events[r],
        tr = tr,
        offsets = offsets[r],
        kernels = kernels,
        fallback_kernel = fallback_kernel,
        nuisance = nuisance[r],
        valid_rows = valid_rows[r],
        selections = list(sel_1r),
        noise = noise[r],
        spatial_groups = spatial_groups,
        spatial_graph = spatial_graph_obj,
        spatial_coords = spatial_coords,
        spatial_fwhm = spatial_fwhm,
        parcel_cross_weight = parcel_cross_weight,
        voxel_map = bold_unpacked$voxel_map,
        geometry = bold_unpacked$geometry,
        highpass_sec = highpass_sec,
        noise_pcs = noise_pcs,
        max_noise_pcs = max_noise_pcs,
        noise_pool = noise_pool
      )
      if (pcs_1r$k_selected >= 1L && !is.null(pcs_1r$noise_pcs[[1L]])) {
        k_sel_1r <- as.integer(pcs_1r$k_selected)
        pc_r_mat <- pcs_1r$noise_pcs[[1L]]
        step1_pcs_by_run[[r]] <- pc_r_mat
        z_p2 <- cbind(z, pc_r_mat)

        # Spatially cross-fit noise PCs on `pool_voxels` (2 disjoint spatial halves)
        # so NO background voxel is ever scored against an in-sample PC containing its own noise!
        pool_1r_idx <- match(pcs_1r$pool_voxels, voxel_ids)
        pool_1r_idx <- pool_1r_idx[!is.na(pool_1r_idx)]
        pc_fold_id <- rep(1L, ncol(y))
        z_p2_list <- list(z_p2)
        if (length(pool_1r_idx) >= 12L) {
          if (!is.null(spatial_groups) && length(unique(spatial_groups[pool_1r_idx])) >= 2L) {
            ug_p <- unique(spatial_groups[pool_1r_idx])
            ga <- ug_p[seq(1L, length(ug_p), by = 2L)]
            pool_a <- pool_1r_idx[spatial_groups[pool_1r_idx] %in% ga]
            pool_b <- setdiff(pool_1r_idx, pool_a)
          } else {
            pool_a <- pool_1r_idx[seq(1L, length(pool_1r_idx), by = 2L)]
            pool_b <- setdiff(pool_1r_idx, pool_a)
          }
          if (length(pool_a) >= 6L && length(pool_b) >= 6L) {
            pcs_b <- hrf_extract_cv_noise_pcs(
              bold = bold[r], events = events[r], tr = tr, offsets = offsets[r],
              kernels = kernels, fallback_kernel = fallback_kernel,
              nuisance = nuisance[r], valid_rows = valid_rows[r],
              selections = list(sel_1r), noise = noise[r],
              spatial_groups = spatial_groups, highpass_sec = highpass_sec,
              noise_pcs = k_sel_1r, noise_pool = pool_b
            )$noise_pcs[[1L]]
            pcs_a <- hrf_extract_cv_noise_pcs(
              bold = bold[r], events = events[r], tr = tr, offsets = offsets[r],
              kernels = kernels, fallback_kernel = fallback_kernel,
              nuisance = nuisance[r], valid_rows = valid_rows[r],
              selections = list(sel_1r), noise = noise[r],
              spatial_groups = spatial_groups, highpass_sec = highpass_sec,
              noise_pcs = k_sel_1r, noise_pool = pool_a
            )$noise_pcs[[1L]]
            if (!is.null(pcs_b) && !is.null(pcs_a)) {
              z_p2_list[[2L]] <- cbind(z, pcs_b)
              z_p2_list[[3L]] <- cbind(z, pcs_a)
              pc_fold_id[pool_a] <- 2L
              pc_fold_id[pool_b] <- 3L
            }
          }
        }

        z_score <- z_p2
        noise[[r]] <- hrf_estimate_noise(y, ev, tr, offsets[r], kernels, fallback_kernel,
          z_p2, mask, eff_noise_groups, noise_grid, batch_size,
          if (noise_model == "ols") 0 else if (!is.null(noise_rho)) noise_rho[r] else NULL,
          spatial_coords = spatial_coords, spatial_fwhm = spatial_fwhm,
          spatial_graph = noise_graph_use, graph_groups = noise_graph_groups,
          graph_cross_weight = noise_cross_w, max_noise_strata = noise_max_k,
          return_v_quad = (pooling == "graph" && evidence == "calibrated"),
          return_group_cor = (!is.null(eff_noise_groups) && evidence == "calibrated"))
        rho_ref <- if (any(is.finite(noise[[r]]$rho))) stats::median(noise[[r]]$rho, na.rm = TRUE) else 0
        if (!(base_amp_mode == "trial_ridge") && !(base_amp_mode == "condition" && has_mod_r)) {
          design <- hrf_build_run_design(y, ev, tr, offsets[r], kernels, z_score, mask,
            base_amp_mode, rho_ref, batch_size, fallback_kernel, spatial_groups = spatial_groups)
        }
        result2 <- list(scores = matrix(NA_real_, ncol(kernels), ncol(y)),
          signal_status = rep("insufficient_observations", ncol(y)))
        if (evidence == "calibrated") for (field in c("task_p", "fallback_p", "incompatible_p"))
          result2[[field]] <- matrix(NA_real_, ncol(kernels), ncol(y))
        manifest2 <- list()
        psi1_r <- if ("psi1" %in% names(noise[[r]])) noise[[r]]$psi1 else rep(0, nrow(noise[[r]]))
        psi2_r <- if ("psi2" %in% names(noise[[r]])) noise[[r]]$psi2 else rep(0, nrow(noise[[r]]))
        psi3_r <- if ("psi3" %in% names(noise[[r]])) noise[[r]]$psi3 else rep(0, nrow(noise[[r]]))
        psi4_r <- if ("psi4" %in% names(noise[[r]])) noise[[r]]$psi4 else rep(0, nrow(noise[[r]]))
        des_id_r <- attr(design, "voxel_design_id")
        cand_des_r <- attr(design, "candidate_designs")
        if (is.null(des_id_r) || is.null(cand_des_r)) {
          des_id_r <- rep(1L, ncol(y))
          cand_des_r <- list(design)
        }
        ar_part_r <- hrf_partition_ar_strata(
          des_id_r, noise[[r]]$rho, psi1_r, psi2_r, psi3_r, psi4_r, ncol(kernels)
        )
        keys_r2 <- paste0(ar_part_r$keys, "|pcf:", pc_fold_id)
        for (ak in unique(keys_r2)) {
          indices <- which(keys_r2 == ak)
          idx1 <- indices[1L]
          ar_vec <- as.numeric(ar_part_r$ar_mat[idx1, ])
          des_use <- cand_des_r[[des_id_r[idx1]]]
          z_use_k <- z_p2_list[[pc_fold_id[idx1]]]
          part <- if (base_amp_mode == "trial_ridge") {
            score_stratum_fracridge(y[, indices, drop = FALSE], des_cond_mod_r, des_use,
              z_use_k, which(mask), ar_vec)
          } else {
            hrf_score_run_ar(y[, indices, drop = FALSE], des_use, z_use_k, which(mask),
              as.integer(batch_size), ar_vec = ar_vec, evidence = evidence == "calibrated",
              fallback_index = as.integer(fallback_kernel))
          }
          result2$scores[, indices] <- part$scores
          result2$signal_status[indices] <- part$signal_status
          if (evidence == "calibrated")
            for (field in c("task_p", "fallback_p", "incompatible_p")) result2[[field]][, indices] <- part[[field]]
          if (pc_fold_id[idx1] == 1L || !length(manifest2)) {
            manifest2[[length(manifest2) + 1L]] <- data.frame(run = names(bold)[r], candidate = candidate_ids,
              noise_rho = ar_vec[1L], task_rank = part$task_rank, nuisance_rank = part$nuisance_rank,
              n_observations = part$n_observations, comparable = part$comparable)
          }
        }
        if (noise_model == "ar1" && evidence == "calibrated") {
          unknown_noise <- grepl("^insufficient_noise", noise[[r]]$method) &
            !result2$signal_status %in% c("nonfinite", "constant", "nuisance_only")
          result2$signal_status[unknown_noise] <- "noise_unidentified"
          for (field in c("scores", "task_p", "fallback_p", "incompatible_p"))
            result2[[field]][, unknown_noise] <- NA_real_
        }
        run_results[[r]] <- result2
        per_run[[r]] <- result2$scores
        design_manifest[[r]] <- do.call(rbind, manifest2)
        event_manifest[[r]] <- data.frame(run = names(bold)[r], voxel = voxel_ids,
          status = result2$signal_status)
        if (amplitude_model == "auto" && !is.null(des_trial_r)) {
          # Determine within-run columns where condition lacks decisive support or where
          # trial_ridge substantially outperforms condition-mean scoring so pairwise LR
          # eigendecompositions run on all candidate trial-modulated strata
          c_r2_2 <- apply(result2$scores, 2L, function(cs) if (any(is.finite(cs))) max(cs, na.rm = TRUE) else 0.0)
          t_r2_raw_1r <- apply(res_tr_r$scores, 2L, function(cs) if (any(is.finite(cs))) max(cs, na.rm = TRUE) else 0.0)
          c_tp_2 <- if (evidence == "calibrated" && !is.null(result2$task_p)) {
            pmin(1.0, apply(result2$task_p, 2L, function(cp) if (any(is.finite(cp))) min(cp, na.rm = TRUE) else 1.0) * eff_t_1r)
          } else ifelse(c_r2_2 >= min_r2, 0.01, 1.0)
          tr_dom_2 <- (t_r2_raw_1r >= max(0.05, c_r2_2 + 0.03)) & (t_r2_raw_1r >= 1.15 * pmax(0.0, c_r2_2))
          cond_decisive_2 <- (c_r2_2 >= max(0.04, 3.0 * min_r2)) & (c_tp_2 <= min(1e-3, 0.05 * evidence_alpha)) & !tr_dom_2
          if (!is.null(spatial_groups)) {
            for (gg in unique(spatial_groups)) {
              vg <- which(spatial_groups == gg)
              if (length(vg) >= 2L && !all(cond_decisive_2[vg])) cond_decisive_2[vg] <- FALSE
            }
          }
          res_tr_r2 <- list(scores = matrix(NA_real_, ncol(kernels), ncol(y)),
            signal_status = rep("insufficient_observations", ncol(y)))
          if (evidence == "calibrated") for (field in c("task_p", "fallback_p", "incompatible_p"))
            res_tr_r2[[field]] <- matrix(NA_real_, ncol(kernels), ncol(y))
          ar_part_tr2 <- hrf_partition_ar_strata(
            rep(1L, ncol(y)), noise[[r]]$rho, psi1_r, psi2_r, psi3_r, psi4_r, ncol(kernels)
          )
          keys_tr2 <- paste0(ar_part_tr2$keys, "|pcf:", pc_fold_id)
          for (ak in unique(keys_tr2)) {
            indices <- which(keys_tr2 == ak)
            idx1 <- indices[1L]
            ar_vec <- as.numeric(ar_part_tr2$ar_mat[indices[1L], ])
            z_use_k <- z_p2_list[[pc_fold_id[idx1]]]
            pw_use_2 <- (evidence == "calibrated") && any(!cond_decisive_2[indices])
            part_tr <- score_stratum_fracridge(y[, indices, drop = FALSE], des_cond_mod_r,
              des_trial_r, z_use_k, which(mask), ar_vec, pairwise_ev = pw_use_2)
            res_tr_r2$scores[, indices] <- part_tr$scores
            res_tr_r2$signal_status[indices] <- part_tr$signal_status
            if (evidence == "calibrated")
              for (field in c("task_p", "fallback_p", "incompatible_p")) res_tr_r2[[field]][, indices] <- part_tr[[field]]
          }
          if (noise_model == "ar1" && evidence == "calibrated") {
            unknown_noise <- grepl("^insufficient_noise", noise[[r]]$method) &
              !res_tr_r2$signal_status %in% c("nonfinite", "constant", "nuisance_only")
            res_tr_r2$signal_status[unknown_noise] <- "noise_unidentified"
            for (field in c("scores", "task_p", "fallback_p", "incompatible_p"))
              res_tr_r2[[field]][, unknown_noise] <- NA_real_
          }
          run_results_tr[[r]] <- res_tr_r2
          per_run_tr[[r]] <- res_tr_r2$scores
        } else if (amplitude_model == "auto") {
          run_results_tr[[r]] <- result2
          per_run_tr[[r]] <- result2$scores
        }
      } else if (amplitude_model == "auto" && !is.null(des_trial_r) && evidence == "calibrated") {
        # K* = 0 noise PCs selected: populate pairwise LR evidence ONLY on columns that have
        # candidate trial_ridge signal and are either not decisively condition-supported or
        # show substantial trial_ridge gain over condition-mean scoring in run r
        c_r2_1 <- apply(result$scores, 2L, function(cs) if (any(is.finite(cs))) max(cs, na.rm = TRUE) else 0.0)
        t_r2_raw_1 <- apply(res_tr_r$scores, 2L, function(cs) if (any(is.finite(cs))) max(cs, na.rm = TRUE) else 0.0)
        c_tp_1 <- if (!is.null(result$task_p)) {
          pmin(1.0, apply(result$task_p, 2L, function(cp) if (any(is.finite(cp))) min(cp, na.rm = TRUE) else 1.0) * eff_t_1r)
        } else ifelse(c_r2_1 >= min_r2, 0.01, 1.0)
        tr_dom_1 <- (t_r2_raw_1 >= max(0.05, c_r2_1 + 0.03)) & (t_r2_raw_1 >= 1.15 * pmax(0.0, c_r2_1))
        cond_decisive_1 <- (c_r2_1 >= max(0.04, 3.0 * min_r2)) & (c_tp_1 <= min(1e-3, 0.05 * evidence_alpha)) & !tr_dom_1
        need_pw <- !cond_decisive_1 & (t_r2_raw_1 >= 0.5 * min_r2) & (tp_tr_1r <= min(0.25, 3.0 * evidence_alpha))
        if (!is.null(spatial_groups)) {
          for (gg in unique(spatial_groups)) {
            vg <- which(spatial_groups == gg)
            if (length(vg) >= 2L) {
              pl_c_g <- rowMeans(result$scores[, vg, drop = FALSE], na.rm = TRUE)
              pl_tr_g <- rowMeans(res_tr_r$scores[, vg, drop = FALSE], na.rm = TRUE)
              mx_c_g <- if (any(is.finite(pl_c_g))) max(pl_c_g, na.rm = TRUE) else 0.0
              mx_tr_g <- if (any(is.finite(pl_tr_g))) max(pl_tr_g, na.rm = TRUE) else -Inf
              tr_dom_g <- is.finite(mx_tr_g) && (mx_tr_g >= max(0.05, mx_c_g + 0.03)) && (mx_tr_g >= 1.15 * max(0.0, mx_c_g))
              if (tr_dom_g || (!all(cond_decisive_1[vg]) && (any(need_pw[vg]) || (is.finite(mx_tr_g) && mx_tr_g >= 0.5 * min_r2)))) {
                need_pw[vg] <- TRUE
              }
            }
          }
        }
        if (any(need_pw)) {
          for (ak in unique(ar_part_tr$keys[need_pw])) {
            indices <- which(ar_part_tr$keys == ak & need_pw)
            ar_vec <- as.numeric(ar_part_tr$ar_mat[indices[1L], ])
            part_tr <- score_stratum_fracridge(y[, indices, drop = FALSE], des_cond_mod_r,
              des_trial_r, z_score, which(mask), ar_vec, pairwise_ev = TRUE)
            for (field in c("fallback_p", "incompatible_p")) {
              res_tr_r[[field]][, indices] <- part_tr[[field]]
            }
          }
          if (noise_model == "ar1") {
            unknown_noise <- grepl("^insufficient_noise", noise[[r]]$method) &
              !res_tr_r$signal_status %in% c("nonfinite", "constant", "nuisance_only")
            for (field in c("fallback_p", "incompatible_p")) res_tr_r[[field]][, unknown_noise] <- NA_real_
          }
        }
        run_results_tr[[r]] <- res_tr_r
      }
    }
  }
  subblock_fit <- NULL
  subblock_fit_tr <- NULL
  if (is_single_run) {
    mask_1 <- !is.na(valid_rows[[1L]]) & valid_rows[[1L]]
    z_1 <- cbind(intercept = 1, trend = seq(-1, 1, length.out = nrow(bold[[1L]])), nuisance[[1L]])
    if (!is.null(step1_pcs_by_run[[1L]])) z_1 <- cbind(z_1, step1_pcs_by_run[[1L]])
    dct_1 <- hrf_build_dct_drift_cols(nrow(bold[[1L]]), tr, sum(mask_1), highpass_sec = highpass_sec)
    if (ncol(dct_1) > 0L) z_1 <- cbind(z_1, dct_1)
    mod_1 <- if (!is.null(mod_list)) mod_list[[1L]] else NULL
    subblock_fit <- hrf_single_run_subblocks(names(bold)[1L], bold[[1L]], events[[1L]],
      tr, offsets[1L], kernels, candidate_ids, z_1, mask_1, noise[[1L]],
      amplitude_model, batch_size, fallback_kernel, evidence, noise_model,
      spatial_groups = spatial_groups, mod_r = mod_1, fracridge = fracridge)
    has_auto_tr <- FALSE
    if (amplitude_model == "auto" && length(subblock_fit$scores) >= 2L &&
        nrow(events[[1L]]) >= length(unique(as.character(events[[1L]]$condition))) + 4L) {
      subblock_fit_tr <- hrf_single_run_subblocks(names(bold)[1L], bold[[1L]], events[[1L]],
        tr, offsets[1L], kernels, candidate_ids, z_1, mask_1, noise[[1L]],
        "trial_ridge", batch_size, fallback_kernel, evidence, noise_model,
        spatial_groups = spatial_groups, mod_r = mod_1, fracridge = fracridge)
      if (length(subblock_fit_tr$scores) >= 2L) {
        has_auto_tr <- TRUE
      }
    }
    if (return_scores && evidence == "calibrated") {
      attr(run_results[[1L]], "subblocks") <- subblock_fit$results
    }
  }
  # Relative squared shape distance is bounded by two; candidate indices have
  # no metric meaning. Penalizing an index difference would be arbitrary.
  distance <- outer(seq_len(ncol(kernels)), seq_len(ncol(kernels)), Vectorize(function(i, j) {
    sum((kernels[, i] - kernels[, j])^2) / sum(kernels[, i]^2 + kernels[, j]^2)
  }))
  k_norms <- sqrt(colSums(kernels^2))
  k_norms[k_norms <= 0] <- 1
  h_norm <- sweep(kernels, 2L, k_norms, "/")
  kernel_cos <- crossprod(h_norm)
  selections <- anchors <- candidate_scores <- vector("list", length(bold))
  kernel_weights <- selected_kernels <- hrf_strata <- vector("list", length(bold))
  training_runs <- vector("list", length(bold))
  names(selections) <- names(anchors) <- names(candidate_scores) <- names(training_runs) <- names(bold)
  names(kernel_weights) <- names(selected_kernels) <- names(hrf_strata) <- names(bold)
  graph_group_int <- if (pooling == "graph" && !is.null(spatial_groups) && parcel_boundary != "ignore") {
    hrf_encode_group_ids(spatial_groups, length(voxel_ids))
  } else {
    integer(0L)
  }
  graph_bnd_mode <- if (pooling != "graph" || is.null(spatial_groups) || parcel_boundary == "ignore") {
    0L
  } else if (parcel_boundary == "soft") {
    1L
  } else {
    2L
  }
  for (target in seq_along(bold)) {
    if (is_single_run) {
      fold_results <- subblock_fit$results
      fold_scores <- subblock_fit$scores
      train <- seq_along(fold_scores)
      training_runs[[target]] <- subblock_fit$names
    } else {
      fold_results <- run_results
      fold_scores <- per_run
      train <- setdiff(seq_along(bold), target)
      training_runs[[target]] <- names(bold)[train]
    }
    # Training-only parcel spatial noise correlation (strict target exclusion)
    rho_grp_tr <- NULL
    if (!is.null(spatial_groups) && evidence == "calibrated") {
      if (is_single_run) {
        rho_grp_tr <- attr(noise[[1L]], "group_spatial_cor", exact = TRUE)
      } else {
        u_sg <- unique(spatial_groups)
        acc_gc <- stats::setNames(rep(0.0, length(u_sg)), u_sg)
        cnt_gc <- stats::setNames(integer(length(u_sg)), u_sg)
        for (s_tr in train) {
          gc_s <- if (!is.null(noise[[s_tr]])) attr(noise[[s_tr]], "group_spatial_cor", exact = TRUE) else NULL
          if (!is.null(gc_s)) {
            hit_g <- intersect(u_sg, names(gc_s))
            ok_g <- hit_g[is.finite(gc_s[hit_g])]
            if (length(ok_g)) {
              acc_gc[ok_g] <- acc_gc[ok_g] + gc_s[ok_g]
              cnt_gc[ok_g] <- cnt_gc[ok_g] + 1L
            }
          }
        }
        rho_grp_tr <- ifelse(cnt_gc > 0L, acc_gc / pmax(cnt_gc, 1L), NA_real_)
      }
    }
    # Sum only training matrices, not total-minus-target: even extreme target
    # values cannot enter a fold through cancellation or missingness decisions.
    total <- matrix(0, ncol(kernels), length(voxel_ids))
    counts <- integer(length(voxel_ids))
    for (r in train) {
      usable <- is.finite(fold_scores[[r]][1L, ])
      total[, usable] <- total[, usable, drop = FALSE] + fold_scores[[r]][, usable, drop = FALSE]
      counts <- counts + usable
    }
    scores <- sweep(total, 2L, pmax(counts, 1L), "/")
    scores[, counts < min_training_runs] <- NA_real_
    dimnames(scores) <- list(candidate_ids, voxel_ids)
    gate <- if (evidence == "calibrated") hrf_fold_evidence(fold_results, train, counts,
      scores, fallback_kernel, evidence_alpha, min_r2, kernels = kernels,
      subblock_mode = (is_single_run && !isTRUE(subblock_fit$guarded))) else NULL
    # Target-excluded `amplitude_model == "auto"` rescue:
    # For parcels/voxels lacking condition-mean task support on `train` runs (e.g., pure
    # zero-mean RPE with beta_0 = 0), adopt calibrated `trial_ridge` training evidence when
    # `trial_ridge` passes candidate-corrected task support on `train` runs.
    if (amplitude_model == "auto" && has_auto_tr) {
      fold_res_tr <- if (is_single_run) subblock_fit_tr$results else run_results_tr
      fold_sc_tr <- if (is_single_run) subblock_fit_tr$scores else per_run_tr
      train_tr <- if (is_single_run) seq_along(fold_sc_tr) else train
      min_tr_runs <- if (is_single_run) min(min_training_runs, length(fold_sc_tr)) else min_training_runs
      tot_tr <- matrix(0, ncol(kernels), length(voxel_ids))
      cnt_tr <- integer(length(voxel_ids))
      for (r in train_tr) {
        us_tr <- is.finite(fold_sc_tr[[r]][1L, ])
        tot_tr[, us_tr] <- tot_tr[, us_tr, drop = FALSE] + fold_sc_tr[[r]][, us_tr, drop = FALSE]
        cnt_tr <- cnt_tr + us_tr
      }
      scores_tr <- sweep(tot_tr, 2L, pmax(cnt_tr, 1L), "/")
      scores_tr[, cnt_tr < min_tr_runs] <- NA_real_
      dimnames(scores_tr) <- list(candidate_ids, voxel_ids)
      gate_tr <- if (evidence == "calibrated") hrf_fold_evidence(fold_res_tr, train_tr, cnt_tr,
        scores_tr, fallback_kernel, evidence_alpha, min_r2, kernels = kernels,
        subblock_mode = (is_single_run && !isTRUE(subblock_fit_tr$guarded))) else NULL
      adopt_tr <- rep(FALSE, length(voxel_ids))
      if (!is.null(spatial_groups) && pooling == "parcel") {
        for (gg in unique(spatial_groups)) {
          vg <- which(spatial_groups == gg)
          el_c <- vg[counts[vg] >= min_training_runs]
          el_t <- vg[cnt_tr[vg] >= min_tr_runs]
          if (length(el_t) < min_parcel_voxels) next
          pl_c <- if (length(el_c)) rowMeans(scores[, el_c, drop = FALSE]) else rep(-Inf, ncol(kernels))
          pl_t <- rowMeans(scores_tr[, el_t, drop = FALSE])
          if (!any(is.finite(pl_t))) next
          mx_c_p <- if (any(is.finite(pl_c))) max(pl_c, na.rm = TRUE) else -Inf
          mx_t_p <- max(pl_t, na.rm = TRUE)
          r2_need_tr <- if (is.null(gate_tr)) max(min_r2, mx_c_p + 0.02) else max(min_r2, max(0.0, mx_c_p) + 0.015)
          if (!is.finite(mx_t_p) || mx_t_p < r2_need_tr) next
          rs_g <- if (!is.null(rho_grp_tr) && gg %in% names(rho_grp_tr)) rho_grp_tr[[gg]] else NULL
          pev_c <- hrf_parcel_pooled_evidence(gate, scores, el_c, fallback_kernel,
            evidence_alpha, min_r2, min_parcel_voxels, h_norm, kernel_cos,
            distance[, fallback_kernel], canonical_strength, rho_spatial = rs_g)
          cond_has_task <- if (is.null(gate)) (mx_c_p >= min_r2) else
            ((mx_c_p >= min_r2) &&
              (any(pev_c$admissible[-fallback_kernel]) ||
                (!is.null(pev_c$p_task_pool) && min(pev_c$p_task_pool, na.rm = TRUE) <= evidence_alpha)))
          tr_dom_p <- is.finite(mx_t_p) && (mx_t_p >= max(0.04, max(0.0, mx_c_p) + 0.020)) &&
            (mx_t_p >= 1.12 * max(0.0, mx_c_p))
          if (cond_has_task && !tr_dom_p) next
          pev_t <- hrf_parcel_pooled_evidence(gate_tr, scores_tr, el_t, fallback_kernel,
            evidence_alpha, min_r2, min_parcel_voxels, h_norm, kernel_cos,
            distance[, fallback_kernel], canonical_strength, rho_spatial = rs_g)
          tr_has_task <- if (is.null(gate_tr)) TRUE else
            (!is.null(pev_t$p_task_pool) && min(pev_t$p_task_pool, na.rm = TRUE) <= evidence_alpha)
          if (tr_has_task) adopt_tr[vg] <- TRUE
        }
      } else {
        for (vv in which(cnt_tr >= min_tr_runs)) {
          sc_c <- scores[, vv]; sc_t <- scores_tr[, vv]
          mx_c <- if (any(is.finite(sc_c))) max(sc_c, na.rm = TRUE) else 0.0
          mx_t <- if (any(is.finite(sc_t))) max(sc_t, na.rm = TRUE) else -Inf
          cond_sup <- if (is.null(gate)) (mx_c >= min_r2) else any(gate$task_supported[, vv])
          tr_sup <- if (is.null(gate_tr)) (mx_t >= max(min_r2, mx_c + 0.025)) else
            (any(gate_tr$task_supported[, vv]) && mx_t >= max(min_r2, mx_c + 0.015))
          tr_dom_v <- is.finite(mx_t) && (mx_t >= max(0.06, max(0.0, mx_c) + 0.045)) &&
            (mx_t >= 1.25 * max(0.0, mx_c))
          if ((!cond_sup || tr_dom_v) && tr_sup) adopt_tr[vv] <- TRUE
        }
        if (!is.null(spatial_groups)) {
          for (gg in unique(spatial_groups)) {
            vg <- which(spatial_groups == gg)
            el_c <- vg[counts[vg] >= min_training_runs]
            el_t <- vg[cnt_tr[vg] >= min_tr_runs]
            if (length(el_t) < min_parcel_voxels || all(adopt_tr[vg])) next
            pl_c <- if (length(el_c)) rowMeans(scores[, el_c, drop = FALSE]) else rep(-Inf, ncol(kernels))
            pl_t <- rowMeans(scores_tr[, el_t, drop = FALSE])
            if (!any(is.finite(pl_t))) next
            mx_c_p <- if (any(is.finite(pl_c))) max(pl_c, na.rm = TRUE) else -Inf
            mx_t_p <- max(pl_t, na.rm = TRUE)
            r2_need_tr <- if (is.null(gate_tr)) max(min_r2, mx_c_p + 0.02) else max(min_r2, max(0.0, mx_c_p) + 0.015)
            if (!is.finite(mx_t_p) || mx_t_p < r2_need_tr) next
            rs_g <- if (!is.null(rho_grp_tr) && gg %in% names(rho_grp_tr)) rho_grp_tr[[gg]] else NULL
            pev_c <- hrf_parcel_pooled_evidence(gate, scores, el_c, fallback_kernel,
              evidence_alpha, min_r2, min_parcel_voxels, h_norm, kernel_cos,
              distance[, fallback_kernel], canonical_strength, rho_spatial = rs_g)
            cond_has_task <- if (is.null(gate)) (mx_c_p >= min_r2) else
              ((mx_c_p >= min_r2) &&
                (any(pev_c$admissible[-fallback_kernel]) ||
                  (!is.null(pev_c$p_task_pool) && min(pev_c$p_task_pool, na.rm = TRUE) <= evidence_alpha)))
            tr_dom_p <- is.finite(mx_t_p) && (mx_t_p >= max(0.04, max(0.0, mx_c_p) + 0.020)) &&
              (mx_t_p >= 1.12 * max(0.0, mx_c_p))
            if (cond_has_task && !tr_dom_p) next
            pev_t <- hrf_parcel_pooled_evidence(gate_tr, scores_tr, el_t, fallback_kernel,
              evidence_alpha, min_r2, min_parcel_voxels, h_norm, kernel_cos,
              distance[, fallback_kernel], canonical_strength, rho_spatial = rs_g)
            tr_has_task <- if (is.null(gate_tr)) TRUE else
              (!is.null(pev_t$p_task_pool) && min(pev_t$p_task_pool, na.rm = TRUE) <= evidence_alpha)
            if (tr_has_task) adopt_tr[vg] <- TRUE
          }
        }
      }
      if (any(adopt_tr)) {
        ad_idx <- which(adopt_tr)
        scores[, ad_idx] <- scores_tr[, ad_idx, drop = FALSE]
        counts[ad_idx] <- cnt_tr[ad_idx]
        if (!is.null(gate) && !is.null(gate_tr)) {
          for (gf in c("task_p", "shape_p", "task_p_raw", "shape_p_raw",
                       "compatible", "task_supported", "depart", "supported")) {
            gate[[gf]][, ad_idx] <- gate_tr[[gf]][, ad_idx, drop = FALSE]
          }
        }
        fold_scores <- lapply(seq_along(fold_scores), function(rr) {
          m_rr <- fold_scores[[rr]]
          if (!is.null(m_rr)) {
            if (rr <= length(fold_sc_tr) && !is.null(fold_sc_tr[[rr]])) {
              m_rr[, ad_idx] <- fold_sc_tr[[rr]][, ad_idx, drop = FALSE]
            } else {
              m_rr[, ad_idx] <- NA_real_
            }
          }
          m_rr
        })
      }
    }
    anchor <- rep(NA_integer_, length(voxel_ids))
    parcel_n <- integer(length(voxel_ids))
    parcel_rows <- list()
    w_fold <- matrix(0, ncol(kernels), length(voxel_ids), dimnames = list(candidate_ids, voxel_ids))
    w_fold[fallback_kernel, ] <- 1.0
    w_parcel_map <- list()
    if (!is.null(spatial_groups) && (pooling != "graph" || length(unique(spatial_groups)) <= 2048L)) {
      for (g in unique(spatial_groups)) {
        voxels <- which(spatial_groups == g)
        eligible <- voxels[counts[voxels] >= min_training_runs]
        pooled <- if (length(eligible)) rowMeans(scores[, eligible, drop = FALSE]) else rep(NA_real_, ncol(kernels))
        rho_sp_g <- if (!is.null(rho_grp_tr) && g %in% names(rho_grp_tr)) rho_grp_tr[[g]] else NULL
        p_ev <- hrf_parcel_pooled_evidence(gate, scores, eligible, fallback_kernel,
          evidence_alpha, min_r2, min_parcel_voxels, h_norm, kernel_cos,
          distance[, fallback_kernel], canonical_strength, rho_spatial = rho_sp_g)
        admissible <- p_ev$admissible
        c_eff_p <- if (!is.null(p_ev$c_eff) && is.finite(p_ev$c_eff)) p_ev$c_eff else canonical_strength
        pooled_objective <- pooled
        if (!is.null(gate)) pooled_objective <- pooled_objective - c_eff_p * distance[, fallback_kernel]
        pooled_objective[!admissible] <- -Inf
        best <- if (any(is.finite(pooled_objective))) which.max(pooled_objective) else NA_integer_
        reliable <- length(eligible) >= min_parcel_voxels && !is.na(best) && pooled[best] >= min_r2
        if (reliable) anchor[voxels] <- best
        w_p <- rep(0, ncol(kernels))
        w_p[if (reliable) best else fallback_kernel] <- 1.0
        if (selection_mode == "soft_average" && length(eligible) >= min_parcel_voxels &&
            any(is.finite(pooled)) && max(pooled, na.rm = TRUE) >= min_r2) {
          omega_p <- if (is.null(gate)) {
            1.0
          } else if (reliable && best != fallback_kernel) {
            if (!is.null(p_ev$z_task_max) && is.finite(p_ev$z_task_max) && p_ev$z_task_max > 3.2) {
              1.0
            } else {
              max(0.85, p_ev$omega)
            }
          } else {
            p_ev$omega
          }
          w_p <- hrf_soft_boltzmann_weights(
            scores_vec = pooled,
            kernel_cos = kernel_cos,
            dist_fb = distance[, fallback_kernel],
            fallback_kernel = fallback_kernel,
            comp_ok = p_ev$comp_ok,
            omega = omega_p,
            canonical_strength = canonical_strength,
            z_task_max = p_ev$z_task_max
          )
        }
        w_parcel_map[[g]] <- w_p
        if (pooling == "parcel") {
          w_fold[, voxels] <- w_p
        }
        if (pooling != "graph") parcel_n[voxels] <- length(eligible)
        parcel_rows[[length(parcel_rows) + 1L]] <- data.frame(target_run = names(bold)[target],
          parcel = g, n_voxels = length(eligible), kernel_index = if (reliable) best else fallback_kernel,
          adjusted_partial_r2 = if (!is.na(best)) pooled[best] else NA_real_,
          status = if (reliable) "supported" else "fallback_prespecified")
      }
    }
    anchors[[target]] <- if (length(parcel_rows)) do.call(rbind, parcel_rows) else data.frame()
    chosen <- rep(as.integer(fallback_kernel), length(voxel_ids))
    reason <- rep("fallback_prespecified", length(voxel_ids))
    best <- rep(NA_integer_, length(voxel_ids)); margin <- rep(NA_real_, length(voxel_ids))
    selected_score <- best_score <- rep(NA_real_, length(voxel_ids))
    supported <- integer(0L)
    if (pooling != "graph") {
      supported <- which(!is.na(anchor))
      if (!is.null(gate) && length(supported)) supported <- supported[
        gate$compatible[cbind(anchor[supported], supported)]]
      chosen[supported] <- anchor[supported]
      reason[supported] <- if (pooling == "parcel") "pooled_parcel" else "fallback_parcel"
    }
    eligible <- which(counts >= min_training_runs)
    if (length(eligible)) {
      best[eligible] <- max.col(t(scores[, eligible, drop = FALSE]), ties.method = "first")
      best_score[eligible] <- scores[cbind(best[eligible], eligible)]
      if (ncol(kernels) > 1L) {
        second <- rep(-Inf, length(eligible))
        for (k in seq_len(ncol(kernels)))
          second <- pmax(second, ifelse(best[eligible] == k, -Inf, scores[k, eligible]))
        margin[eligible] <- best_score[eligible] - second
      }
      if (pooling == "graph") {
        # Compute training-only noise summary (rho, log(noise_sd), and v_quad) with strict target exclusion
        if (is_single_run) {
          rho_tr <- as.numeric(noise[[1L]]$rho)
          lsd_tr <- log(pmax(as.numeric(noise[[1L]]$noise_sd), 1e-12))
          vq_tr <- attr(noise[[1L]], "v_quad", exact = TRUE)
          if (is.null(vq_tr)) vq_tr <- rep(0.50, length(voxel_ids))
        } else {
          rho_acc <- rep(0.0, length(voxel_ids))
          lsd_acc <- rep(0.0, length(voxel_ids))
          vq_acc <- rep(0.0, length(voxel_ids))
          cnt_nr <- integer(length(voxel_ids))
          cnt_vq <- integer(length(voxel_ids))
          for (s_tr in train) {
            nr_s <- noise[[s_tr]]
            if (!is.null(nr_s)) {
              ok_n <- is.finite(nr_s$rho) & is.finite(nr_s$noise_sd)
              rho_acc[ok_n] <- rho_acc[ok_n] + nr_s$rho[ok_n]
              lsd_acc[ok_n] <- lsd_acc[ok_n] + log(pmax(nr_s$noise_sd[ok_n], 1e-12))
              cnt_nr[ok_n] <- cnt_nr[ok_n] + 1L
              vq_s <- attr(nr_s, "v_quad", exact = TRUE)
              if (!is.null(vq_s) && length(vq_s) == length(voxel_ids)) {
                ok_v <- is.finite(vq_s)
                vq_acc[ok_v] <- vq_acc[ok_v] + vq_s[ok_v]
                cnt_vq[ok_v] <- cnt_vq[ok_v] + 1L
              }
            }
          }
          rho_tr <- ifelse(cnt_nr > 0L, rho_acc / pmax(cnt_nr, 1L), NA_real_)
          lsd_tr <- ifelse(cnt_nr > 0L, lsd_acc / pmax(cnt_nr, 1L), NA_real_)
          vq_tr <- ifelse(cnt_vq > 0L, vq_acc / pmax(cnt_vq, 1L), 0.50)
        }
        empty_k_v <- matrix(0.0, 0L, 0L)
        empty_l_v <- matrix(FALSE, 0L, 0L)
        gp_res <- csr_hrf_graph_pool_cpp(
          scores = scores,
          train_scores_list = unname(fold_scores[train]),
          has_gate = !is.null(gate),
          task_p_raw = if (!is.null(gate)) gate$task_p_raw else empty_k_v,
          shape_p_raw = if (!is.null(gate)) gate$shape_p_raw else empty_k_v,
          compatible = if (!is.null(gate)) gate$compatible else empty_l_v,
          task_supported = if (!is.null(gate)) gate$task_supported else empty_l_v,
          supported = if (!is.null(gate)) gate$supported else empty_l_v,
          eff_task = if (!is.null(gate)) as.numeric(gate$eff_task) else ncol(kernels),
          eff_shape = if (!is.null(gate)) as.numeric(gate$eff_shape) else max(1.0, ncol(kernels) - 1.0),
          counts = as.integer(counts),
          min_training_runs = as.integer(min_training_runs),
          row_ptr = spatial_graph_obj$row_ptr,
          col_idx = spatial_graph_obj$col_idx,
          dist = spatial_graph_obj$dist,
          group_ids = graph_group_int,
          boundary_mode = as.integer(graph_bnd_mode),
          cross_weight = as.numeric(parcel_cross_weight),
          sigma_sp = as.numeric(spatial_graph_obj$sigma),
          rho_train = as.numeric(rho_tr),
          lsd_train = as.numeric(lsd_tr),
          v_quad_fold = as.numeric(vq_tr),
          kernel_cos = kernel_cos,
          dist_fb = as.numeric(distance[, fallback_kernel]),
          fallback_kernel = as.integer(fallback_kernel),
          evidence_alpha = as.numeric(evidence_alpha),
          min_r2 = as.numeric(min_r2),
          canonical_strength = as.numeric(canonical_strength),
          soft_average = (selection_mode == "soft_average")
        )
        w_fold <- gp_res$w_fold
        dimnames(w_fold) <- list(candidate_ids, voxel_ids)
        chosen <- as.integer(gp_res$chosen)
        reason <- as.character(gp_res$status)
        parcel_n <- as.integer(round(gp_res$eff_n))
      } else if (pooling == "voxel") {
        objective <- scores[, eligible, drop = FALSE]
        eff_anchor <- anchor[eligible]
        neigh_scores <- objective
        concordance <- rep(1.0, length(eligible))
        # Empirical-Bayes concordance-weighted spatial pooling:
        # Rather than blindly forcing every voxel toward the parcel anchor (which
        # would bias focal sub-regions or edge voxels that genuinely differ from
        # their neighbors), we measure the correlation (concordance c_v) between
        # voxel v's candidate score profile and its leave-one-voxel-out
        # neighborhood profile (optionally weighted by 3D Gaussian distance via
        # spatial_coords / spatial_fwhm). Shrinkage weight scales with c_v^2 so
        # discordant focal voxels retain their own supported HRF while noisy but
        # concordant voxels borrow strength from the parcel neighborhood.
        use_eb_spatial <- spatial_strength > 0 &&
          (!is.null(gate) || !is.null(spatial_weights) || !is.null(voxel_csr_graph)) &&
          !is.null(spatial_groups)
        if (use_eb_spatial) {
          elig_rev <- integer(length(voxel_ids))
          elig_rev[eligible] <- seq_along(eligible)
          for (idx_e in seq_along(eligible)) {
            v <- eligible[idx_e]
            same_p <- which(spatial_groups[eligible] == spatial_groups[v])
            others_e <- setdiff(same_p, idx_e)
            if ((!is.null(spatial_weights) || !is.null(voxel_csr_graph)) && length(others_e) >= 1L) {
              if (!is.null(spatial_weights)) {
                o_use <- others_e
                w_vec <- spatial_weights[v, eligible[o_use]]
              } else {
                p_s <- voxel_csr_graph$row_ptr[v]
                p_e <- voxel_csr_graph$row_ptr[v + 1L] - 1L
                nb_v <- voxel_csr_graph$col_idx[p_s:p_e]
                ds_v <- voxel_csr_graph$dist[p_s:p_e]
                keep_nb <- (nb_v != v) & (elig_rev[nb_v] > 0L)
                o_use <- elig_rev[nb_v[keep_nb]]
                w_vec <- exp(-(ds_v[keep_nb]^2) / (2.0 * voxel_csr_graph$sigma^2))
              }
              if (length(o_use) >= 1L && sum(w_vec) > 1e-12) {
                w_norm <- w_vec / sum(w_vec)
                nv <- as.numeric(objective[, o_use, drop = FALSE] %*% w_norm)
                neigh_scores[, idx_e] <- nv
                # Local coordinate-weighted anchor within parcel
                if (length(same_p) >= min_parcel_voxels) {
                  loc_obj <- nv
                  if (!is.null(gate)) {
                    loc_sup <- as.numeric(gate$supported[, eligible[o_use], drop = FALSE] %*% w_norm) >= 0.35
                    loc_obj <- loc_obj - canonical_strength * distance[, fallback_kernel]
                    loc_obj[!loc_sup] <- -Inf
                  }
                  if (any(is.finite(loc_obj)) && max(nv, na.rm = TRUE) >= min_r2)
                    eff_anchor[idx_e] <- which.max(loc_obj)
                }
              }
            } else if (length(others_e) >= 1L) {
              nv <- rowMeans(objective[, others_e, drop = FALSE])
              neigh_scores[, idx_e] <- nv
            }
            sv <- objective[, idx_e]
            nv <- neigh_scores[, idx_e]
            if (ncol(kernels) > 2L) {
              concordance[idx_e] <- if (stats::sd(sv) > 1e-8 && stats::sd(nv) > 1e-8)
                max(0.0, stats::cor(sv, nv)) else 0.0
            } else if (ncol(kernels) == 2L) {
              concordance[idx_e] <- if ((sv[2L] - sv[1L]) * (nv[2L] - nv[1L]) >= 0) 1.0 else 0.0
            }
          }
          eb_base <- min(0.85, spatial_strength / (spatial_strength + 0.02))
          w_eb <- if (spatial_strength >= 1.0) rep(eb_base, length(eligible)) else eb_base * (concordance^2)
          objective <- sweep(objective, 2L, 1.0 - w_eb, "*") + sweep(neigh_scores, 2L, w_eb, "*")
        }
        penalized <- which(!is.na(eff_anchor))
        admissible_voxel <- if (is.null(gate)) NULL else gate$supported[, eligible, drop = FALSE]
        if (!is.null(gate)) {
          min_p_t_el <- apply(gate$task_p_raw[, eligible, drop = FALSE], 2L, function(col_p) {
            if (any(is.finite(col_p))) min(col_p, na.rm = TRUE) else 1.0
          })
          z_t_el <- stats::qnorm(1.0 - pmin(pmax(min_p_t_el, 1e-15), 0.99))
          c_eff_el <- vapply(z_t_el, function(zv) hrf_adaptive_canonical_strength(canonical_strength, zv), numeric(1L))
          objective <- objective - outer(distance[, fallback_kernel], c_eff_el)
          if (spatial_strength > 0 && length(penalized)) {
            has_own_depart <- if (ncol(kernels) > 1L)
              colSums(gate$supported[-fallback_kernel, eligible[penalized], drop = FALSE]) > 0L
            else rep(FALSE, length(penalized))
            borrow <- penalized[!has_own_depart | concordance[penalized] > 0.25 | spatial_strength >= 1.0]
            if (length(borrow)) {
              anchor_idx <- cbind(eff_anchor[borrow], borrow)
              admissible_voxel[anchor_idx] <- admissible_voxel[anchor_idx] |
                gate$task_supported[cbind(eff_anchor[borrow], eligible[borrow])]
            }
          }
          objective[!admissible_voxel] <- -Inf
        }
        if (spatial_strength > 0 && length(penalized)) {
          if (!is.null(gate) && spatial_strength < 1.0) {
            for (idx_p in penalized) {
              has_dep <- ncol(kernels) > 1L && any(gate$supported[-fallback_kernel, eligible[idx_p]])
              pen_w <- if (has_dep) concordance[idx_p]^2 else 1.0
              objective[, idx_p] <- objective[, idx_p] -
                spatial_strength * pen_w * distance[, eff_anchor[idx_p]]
            }
          } else {
            objective[, penalized] <- objective[, penalized, drop = FALSE] -
              spatial_strength * distance[, eff_anchor[penalized], drop = FALSE]
          }
        }
        candidates <- max.col(t(objective), ties.method = "first")
        keep <- scores[cbind(candidates, eligible)] >= min_r2
        if (!is.null(gate)) {
          keep <- keep & admissible_voxel[cbind(candidates, seq_along(eligible))]
          if (spatial_strength == 0 && length(penalized)) {
            no_depart <- colSums(gate$supported[-fallback_kernel, eligible[penalized], drop = FALSE]) == 0L
            anchor_task <- gate$task_supported[cbind(eff_anchor[penalized], eligible[penalized])]
            anchor_obj <- scores[cbind(eff_anchor[penalized], eligible[penalized])] -
              canonical_strength * distance[eff_anchor[penalized], fallback_kernel]
            fallback_obj <- scores[fallback_kernel, eligible[penalized]]
            keep[penalized[no_depart & anchor_task & anchor_obj > fallback_obj]] <- FALSE
          }
        }
        chosen[eligible[keep]] <- candidates[keep]
        reason[eligible[keep]] <- ifelse(spatial_strength > 0 & !is.na(eff_anchor[keep]),
          "voxel_spatial", "voxel")
        anchor[eligible] <- eff_anchor
        if (selection_mode == "soft_average") {
          if (!is.null(spatial_groups)) {
            for (g in names(w_parcel_map)) {
              g_sup <- intersect(which(spatial_groups == g), supported)
              if (length(g_sup)) w_fold[, g_sup] <- w_parcel_map[[g]]
            }
          }
          for (idx_e in seq_along(eligible)) {
            v <- eligible[idx_e]
            sv <- scores[, v]
            if (!any(is.finite(sv)) || max(sv, na.rm = TRUE) < min_r2) {
              if (!is.null(spatial_groups) && (v %in% supported) &&
                  !is.null(w_parcel_map[[spatial_groups[v]]])) {
                w_fold[, v] <- w_parcel_map[[spatial_groups[v]]]
                chosen[v] <- which.max(w_fold[, v])
                reason[v] <- "fallback_parcel"
              } else {
                w_fold[, v] <- 0
                w_fold[fallback_kernel, v] <- 1.0
                chosen[v] <- as.integer(fallback_kernel)
                reason[v] <- "fallback_prespecified"
              }
              next
            }
            compat_v <- if (is.null(gate)) rep(TRUE, ncol(kernels)) else gate$compatible[, v]
            if (!any(compat_v)) {
              w_fold[, v] <- 0
              w_fold[fallback_kernel, v] <- 1.0
              chosen[v] <- as.integer(fallback_kernel)
              reason[v] <- "fallback_prespecified"
              next
            }
            z_tv <- if (!is.null(gate) && any(is.finite(gate$task_p_raw[, v]))) {
              stats::qnorm(1.0 - min(max(min(gate$task_p_raw[, v], na.rm = TRUE), 1e-15), 0.99))
            } else NULL
            c_tv <- if (!is.null(z_tv) && is.finite(z_tv)) hrf_adaptive_canonical_strength(canonical_strength, z_tv) else canonical_strength
            omega_v <- if (is.null(gate)) {
              1.0
            } else if (keep[idx_e] && candidates[idx_e] != fallback_kernel) {
              1.0
            } else {
              obj_v <- sv - c_tv * distance[, fallback_kernel]
              obj_v[!compat_v] <- -Inf
              k_v <- which.max(obj_v)
              if (length(k_v) == 1L && is.finite(obj_v[k_v]) && k_v != fallback_kernel &&
                  sv[k_v] >= sv[fallback_kernel] && isTRUE(gate$task_supported[k_v, v])) {
                p_sh_v <- gate$shape_p_raw[k_v, v]
                p_tk_v <- gate$task_p_raw[k_v, v]
                if (is.finite(p_sh_v) && is.finite(p_tk_v) && p_tk_v <= 0.05 && p_sh_v <= 0.05) {
                  max(0.0, min(1.0, (-log10(max(p_sh_v, 1e-12)) - 1.3) / 1.2))
                } else 0.0
              } else 0.0
            }
            w_v_own <- hrf_soft_boltzmann_weights(
              scores_vec = sv,
              kernel_cos = kernel_cos,
              dist_fb = distance[, fallback_kernel],
              fallback_kernel = fallback_kernel,
              comp_ok = compat_v,
              omega = omega_v,
              canonical_strength = canonical_strength,
              z_task_max = z_tv
            )
            if (!is.null(spatial_groups)) {
              w_p <- w_parcel_map[[spatial_groups[v]]]
              alpha_sp <- if (spatial_strength > 0) {
                min(0.85, spatial_strength / (spatial_strength + 0.02)) *
                  (if (spatial_strength >= 1.0) 1.0 else concordance[idx_e]^2)
              } else if (!keep[idx_e] && sum(w_p[-fallback_kernel]) > 0) {
                0.65
              } else {
                0.0
              }
              w_blend <- (1.0 - alpha_sp) * w_v_own + alpha_sp * w_p
              w_blend <- round(w_blend / 0.02) * 0.02
              if (sum(w_blend) <= 0) {
                w_blend <- rep(0, ncol(kernels))
                w_blend[fallback_kernel] <- 1.0
              } else {
                w_blend <- w_blend / sum(w_blend)
              }
              w_fold[, v] <- w_blend
            } else {
              w_fold[, v] <- w_v_own
            }
            chosen[v] <- which.max(w_fold[, v])
            if (reason[v] == "fallback_prespecified" && sum(w_fold[-fallback_kernel, v]) > 0.05) {
              reason[v] <- if (!is.null(spatial_groups) && spatial_strength > 0) "voxel_soft_spatial" else "voxel_soft"
            } else if (reason[v] == "fallback_parcel" && sum(w_fold[-fallback_kernel, v]) <= 0.05 &&
                       chosen[v] == fallback_kernel && !is.na(anchor[v]) && anchor[v] != fallback_kernel) {
              reason[v] <- "fallback_prespecified"
            }
          }
        }
      }
      if (pooling == "parcel" && selection_mode == "soft_average") {
        if (!is.null(gate) && length(eligible)) {
          incompat_v <- eligible[colSums(gate$compatible[, eligible, drop = FALSE]) == 0L]
          if (length(incompat_v)) {
            w_fold[, incompat_v] <- 0
            w_fold[fallback_kernel, incompat_v] <- 1.0
            reason[incompat_v] <- "fallback_prespecified"
          }
        }
        chosen[eligible] <- max.col(t(w_fold[, eligible, drop = FALSE]), ties.method = "first")
        soft_dep <- eligible[colSums(w_fold[-fallback_kernel, eligible, drop = FALSE]) > 0.05 &
          reason[eligible] == "fallback_prespecified"]
        if (length(soft_dep)) reason[soft_dep] <- "pooled_parcel"
      }
      if (selection_mode == "soft_average") {
        chosen <- max.col(t(w_fold), ties.method = "first")
      }
      selected_score[eligible] <- scores[cbind(chosen[eligible], eligible)]
    }
    if (selection_mode == "hard") {
      w_fold[] <- 0
      w_fold[cbind(chosen, seq_along(voxel_ids))] <- 1.0
    }
    k_mat <- kernels %*% w_fold
    k_divs <- if (kernel_normalize == "positive_lobe") {
      colSums(pmax(k_mat, 0))
    } else if (kernel_normalize == "peak") {
      apply(k_mat, 2L, function(col) {
        pk <- max(col)
        if (pk <= .Machine$double.eps) max(abs(col)) else pk
      })
    } else {
      colSums(k_mat)
    }
    bad_sum <- !is.finite(k_divs) | abs(k_divs) < 1e-6
    if (any(bad_sum)) {
      k_mat[, bad_sum] <- kernels[, fallback_kernel]
      k_divs[bad_sum] <- 1.0
    }
    k_mat <- sweep(k_mat, 2L, k_divs, "/")
    if (pooling == "graph" && selection_mode == "soft_average") {
      q_proto <- hrf_quantize_prototypes(
        k_mat = k_mat,
        fallback_vec = kernels[, fallback_kernel],
        kernel_normalize = kernel_normalize,
        max_strata = as.integer(max_hrf_strata)
      )
      k_mat <- q_proto$kernels
      hrf_strata[[target]] <- q_proto$stratum_id
    } else if (selection_mode == "hard") {
      hrf_strata[[target]] <- as.integer(chosen)
    }
    colnames(k_mat) <- voxel_ids
    kernel_weights[[target]] <- w_fold
    selected_kernels[[target]] <- k_mat
    selections[[target]] <- data.frame(target_run = names(bold)[target], voxel = voxel_ids,
      parcel = if (is.null(spatial_groups)) NA_character_ else spatial_groups,
      kernel_index = chosen, kernel = candidate_ids[chosen], status = reason,
      n_training_runs = counts, n_parcel_voxels = parcel_n, parcel_kernel_index = anchor,
      best_kernel_index = best, best_adjusted_partial_r2 = best_score,
      selected_adjusted_partial_r2 = selected_score, score_margin = margin,
      voxel_evidence = ifelse(counts < min_training_runs, "insufficient_training",
        ifelse(best_score < min_r2, "low_task_support", "supported")))
    if (!is.null(gate)) {
      sel <- selections[[target]]
      idx <- cbind(sel$kernel_index, seq_along(voxel_ids))
      sel$selected_task_p <- gate$task_p[idx]
      sel$selected_shape_p <- gate$shape_p[idx]
      sel$n_compatible_shapes <- colSums(gate$compatible)
      sel$n_supported_shapes <- colSums(gate$supported)
      sel$stability <- ifelse(counts < 2L, "not_assessable", ifelse(
        sel$n_compatible_shapes == 0L, "no_common_library_shape", "compatible_training_runs"))
      own_support <- gate$supported[idx]
      sel$voxel_evidence <- ifelse(counts < min_training_runs, "insufficient_training",
        ifelse(sel$n_compatible_shapes == 0L, "inconsistent_or_misspecified",
          ifelse(!own_support, "unidentified",
            ifelse(sel$kernel_index == fallback_kernel, "prespecified_shape", "supported_departure"))))
      selections[[target]] <- sel
    }
    if (return_scores) candidate_scores[[target]] <- scores
  }
  # Strip temporary Pass-1 v_quad and group_spatial_cor attributes so fit$noise stays clean
  for (r in seq_along(noise)) {
    if (!is.null(noise[[r]])) {
      attr(noise[[r]], "v_quad") <- NULL
      attr(noise[[r]], "group_spatial_cor") <- NULL
    }
  }
  # Optional GLMdenoise-style cross-validated noise-pool temporal PC extraction:
  # Executed after all cross-run HRF selections are frozen so zero target-run information
  # ever enters HRF selection, while both the post-selection Step-1 noise refit and
  # Step-2 deconvolution benefit from narrowband physio / global vascular PC removal.
  do_noise_pcs <- if (is.null(noise_pcs) || isFALSE(noise_pcs) || identical(noise_pcs, "none")) {
    FALSE
  } else if (identical(noise_pcs, "auto") || isTRUE(noise_pcs)) {
    modern_hrf || !is.null(noise_pool)
  } else {
    TRUE
  }
  noise_pcs_info <- if (do_noise_pcs) {
    hrf_extract_cv_noise_pcs(
      bold = bold,
      events = events,
      tr = tr,
      offsets = offsets,
      kernels = kernels,
      fallback_kernel = fallback_kernel,
      nuisance = nuisance,
      valid_rows = valid_rows,
      selections = selections,
      noise = noise,
      spatial_groups = spatial_groups,
      spatial_graph = spatial_graph_obj,
      spatial_coords = spatial_coords,
      spatial_fwhm = spatial_fwhm,
      parcel_cross_weight = parcel_cross_weight,
      voxel_map = bold_unpacked$voxel_map,
      geometry = bold_unpacked$geometry,
      highpass_sec = highpass_sec,
      noise_pcs = noise_pcs,
      max_noise_pcs = max_noise_pcs,
      noise_pool = noise_pool
    )
  } else {
    list(noise_pcs = NULL, k_selected = 0L, pool_voxels = character(0L), cv_mse = NULL)
  }
  # Post-selection target-excluded noise refit:
  # All HRF selections, weights, parcel anchors, and evidence scores are now
  # strictly frozen from training runs (j != r). Refitting each run's noise model
  # using its frozen cross-run selected_kernels[[r]] (and any extracted noise PCs)
  # removes non-canonical HRF task leakage and global physiological fluctuations from
  # the REML covariance and GLS scale without allowing target-run leakage into HRF selection.
  for (r in seq_along(bold)) {
    mask_r <- !is.na(valid_rows[[r]]) & valid_rows[[r]]
    if (sum(mask_r) < 12L) next
    sel_k_r <- selected_kernels[[r]]
    if (is.null(sel_k_r)) next
    diff_fb <- max(abs(sweep(sel_k_r, 1L, kernels[, fallback_kernel], "-")))
    pcs_r <- if (!is.null(noise_pcs_info$noise_pcs)) noise_pcs_info$noise_pcs[[r]] else NULL
    has_pcs_r <- !is.null(pcs_r) && is.matrix(pcs_r) && ncol(pcs_r) > 0L
    if ((!is.finite(diff_fb) || diff_fb <= 1e-6) && !has_pcs_r) next
    nuis_refit_r <- hrf_combine_run_nuisance(nuisance[[r]], pcs_r, nrow(bold[[r]]))
    dct_refit_r <- if (use_dct_step1) {
      hrf_build_dct_drift_cols(nrow(bold[[r]]), tr, sum(mask_r), highpass_sec = highpass_sec)
    } else matrix(numeric(), nrow(bold[[r]]), 0L)
    z_r <- cbind(intercept = 1, trend = seq(-1, 1, length.out = nrow(bold[[r]])), nuis_refit_r, dct_refit_r)
    fixed_r <- if (noise_model == "ols") 0 else if (!is.null(noise_rho)) noise_rho[r] else NULL
    noise[[r]] <- hrf_estimate_noise(bold[[r]], events[[r]], tr, offsets[r],
      kernels, fallback_kernel, z_r, mask_r, eff_noise_groups, noise_grid, batch_size,
      fixed_r, selected_kernels = sel_k_r,
      spatial_coords = spatial_coords, spatial_fwhm = spatial_fwhm,
      spatial_graph = noise_graph_use, graph_groups = noise_graph_groups,
      graph_cross_weight = noise_cross_w, max_noise_strata = noise_max_k,
      kernel_strata = hrf_strata[[r]], return_v_quad = FALSE)
  }
  structure(list(kernels = kernels, parameters = parameters, selections = selections,
    kernel_weights = kernel_weights, selected_kernels = selected_kernels,
    hrf_strata = if (any(!vapply(hrf_strata, is.null, logical(1L)))) hrf_strata else NULL,
    parcels = anchors, training_runs = training_runs,
    signal_status = do.call(rbind, event_manifest), designs = do.call(rbind, design_manifest),
    scores = if (return_scores) candidate_scores else NULL,
    noise = noise, run_evidence = if (return_scores && evidence == "calibrated") run_results else NULL,
    run_ids = names(bold),
    voxel_ids = voxel_ids, n_time = vapply(bold, nrow, integer(1)),
    specification = list(events = events, nuisance = nuisance, valid_rows = valid_rows,
      spatial_groups = spatial_groups, noise_groups = eff_noise_groups,
      spatial_coords = spatial_coords, spatial_graph = spatial_graph_obj,
      hrf_modulators = mod_list,
      noise_pcs = noise_pcs_info$noise_pcs,
      noise_pool_voxels = noise_pcs_info$pool_voxels),
    settings = list(tr = tr, time_offset = offsets, pooling = pooling, amplitude_model = amplitude_model,
      fracridge = fracridge,
      noise_pcs = noise_pcs, noise_pcs_used = as.integer(noise_pcs_info$k_selected),
      max_noise_pcs = as.integer(max_noise_pcs),
      spatial_strength = spatial_strength,
      spatial_fwhm = if (!is.null(spatial_graph_obj)) spatial_graph_obj$spatial_fwhm else spatial_fwhm,
      parcel_boundary = if (pooling == "graph") parcel_boundary else NULL,
      parcel_cross_weight = if (pooling == "graph") parcel_cross_weight else NULL,
      max_neighbors = if (pooling == "graph") as.integer(max_neighbors) else NULL,
      max_hrf_strata = if (pooling == "graph") as.integer(max_hrf_strata) else NULL,
      max_noise_strata = if (pooling == "graph") as.integer(max_noise_strata) else NULL,
      fallback_kernel = as.integer(fallback_kernel),
      min_r2 = min_r2, min_training_runs = min_training_runs, min_parcel_voxels = min_parcel_voxels,
      batch_size = as.integer(batch_size), score = "mean_adjusted_partial_r2",
      rank_tolerance = 1e-8, evidence = evidence, evidence_alpha = evidence_alpha,
      canonical_strength = canonical_strength, selection_mode = selection_mode,
      kernel_normalize = kernel_normalize,
      noise_grid = noise_grid,
      noise_pooling = if (!is.null(noise_groups)) "supplied_noise_groups" else
        if (pooling == "graph" && parcel_boundary != "hard") "sparse_bilateral_graph" else
        if (is.null(spatial_groups)) "run" else "supplied_parcel",
      nuisance = "run_specific_intercept_linear_trend_and_supplied", noise_model = noise_model,
      highpass = highpass_sec,
      selection = if (is_single_run) "within_run_subblock_pooled" else "leave_target_run_out",
      parcel_fallback = !is.null(spatial_groups) && pooling != "graph",
      spatial_regularization = if (pooling == "graph") "sparse_bilateral_graph" else
        if (pooling == "parcel") "shared_parcel_hrf" else
        if (spatial_strength > 0) "discrete_parcel_shape_penalty" else "none"),
    voxel_map = bold_unpacked$voxel_map,
    geometry = bold_unpacked$geometry),
    class = "crossrun_hrf")
}

#' @export
print.crossrun_hrf <- function(x, ...) {
  n_runs <- length(x$run_ids)
  n_vox <- length(x$voxel_ids)
  n_cand <- ncol(x$kernels)
  cat(sprintf(
    "<crossrun_hrf> %d run%s | %d voxel%s | %d candidate%s | TR: %.4g s | noise: %s | mode: %s\n",
    n_runs, if (n_runs == 1L) "" else "s",
    n_vox, if (n_vox == 1L) "" else "s",
    n_cand, if (n_cand == 1L) "" else "s",
    x$settings$tr,
    x$settings$noise_model,
    x$settings$selection_mode
  ))
  if (identical(x$settings$pooling, "graph") && !is.null(x$specification$spatial_graph)) {
    sg <- x$specification$spatial_graph
    grp_txt <- if (!is.null(x$specification$spatial_groups)) {
      sprintf(" | %d parcel(s) (%s)", length(unique(x$specification$spatial_groups)), x$settings$parcel_boundary)
    } else {
      " | parcel-free"
    }
    cat(sprintf("  Graph pooling: %s (FWHM = %.3g)%s\n", sg$metric, sg$spatial_fwhm, grp_txt))
  } else if (!is.null(x$specification$spatial_groups)) {
    cat(sprintf("  Spatial groups: %d parcel(s) | pooling: %s\n",
                length(unique(x$specification$spatial_groups)), x$settings$pooling))
  }
  invisible(x)
}

#' Deconvolve runs using frozen HRFs learned from other runs
#'
#' @param bold Either a \code{"medusa_nifti_ts"} object from
#'   \code{\link{read_nifti_ts}} or named time-by-voxel run matrices with
#'   IDs/order/dimensions matching the HRF fit. These should be the same
#'   preprocessed BOLD used for estimation.
#' @param hrf_fit Object returned by estimate_crossrun_hrf().
#' @param lambda Nonnegative regularization strength (either a scalar or a
#'   per-voxel numeric vector of length \code{ncol(bold[[1]])}). If \code{NULL}
#'   (the default for modern \code{ar1}/\code{calibrated} fits), selected
#'   automatically from \code{lambda_grid} by gain-calibrated, task-weighted
#'   adaptive prewhitened generalized cross-validation using \code{gcv_rule}
#'   and \code{lambda_mode}.
#' @param scaling Input scaling: zscore (default), noise_sd, demean, none, or psc.
#' @param penalty Quadratic penalty: diff2, diff1, ridge, matern1, or sobolev.
#' @param backend Fixed linear inverse backend: cpp, r, or scalar wiener.
#' @param batch_size Maximum voxel columns per scaling/multiplication block.
#' @param tail_padding Number of appended zero BOLD observations, default zero.
#'   Use nrow(hrf_fit$kernels) to reproduce the current voxelwise wrapper assumption.
#' @param ridge_floor Numerical diagonal ridge for cpp/r.
#' @param operator_cache_mb Maximum inverse-operator cache size in MiB, default
#'   128. Zero disables reuse across runs. A single operator may exceed the cache
#'   budget while it is being applied, but is not retained in the cache.
#' @param nuisance_mode Nuisance handling for intercept, linear trend, DCT
#'   highpass drift (\code{highpass}), and supplied \code{nuisance} columns:
#'   \code{"preproject"} (default on modern AR/calibrated fits with \code{cpp} or
#'   \code{r} backends; observation-weighted orthogonal residualization before
#'   applying the continuous inverse operator), \code{"joint"} (simultaneous
#'   unpenalized nuisance normal equations), or \code{"ignore"} (default on
#'   legacy OLS or \code{wiener} fits).
#' @param highpass Optional DCT highpass cutoff period in seconds inherited from
#'   \code{hrf_fit$settings$highpass} when \code{NULL} (\code{128} s in modern
#'   mode; \code{Inf} / disabled when \code{Inf} or \code{<= 0}).
#' @param observation_mask Use fit's valid_rows in the inverse (fit), or all
#'   observations (all). Defaults to fit for AR/calibrated, all for OLS/legacy.
#' @param lambda_grid Candidate regularization values evaluated when
#'   \code{lambda = NULL}.
#' @param gcv_rule Selection rule (\code{"min"} or \code{"1se"}) used when
#'   \code{lambda = NULL}.
#' @param lambda_mode Spatial regularization tuning mode when \code{lambda = NULL}:
#'   \code{"auto"} (default; stratifies \code{lambda} across out-of-sample
#'   task-informativeness tiers when the map exhibits SNR heterogeneity across
#'   active and background cortex, and falls back to \code{"global"} on
#'   homogeneous maps), \code{"global"} (single scalar \code{lambda} for all
#'   voxels), or \code{"stratified"} (monotone SNR-tier \code{lambda} up to
#'   \code{max_lambda_strata} strata).
#' @param max_lambda_strata Maximum number of SNR regularization strata when
#'   \code{lambda = NULL} and \code{lambda_mode} is \code{"auto"} or
#'   \code{"stratified"} (default \code{4L}).
#' @param rwls Robust weighted least-squares frame weighting mode for transient
#'   temporal artifacts (e.g., sub-censoring-threshold motion glitches or RF spikes):
#'   \code{"auto"} (default; enables \code{"woodbury"} on modern AR/calibrated fits and
#'   falls back to \code{"none"} on legacy OLS or \code{backend = "wiener"}),
#'   \code{"none"} (or \code{FALSE}; unweighted GLS),
#'   \code{"woodbury"} (or \code{TRUE}; additive-transient Sparse Bayesian Learning
#'   Woodbury covariance \eqn{\Sigma_{\mathrm{AR}} + \mathrm{diag}(\delta^2)}), or
#'   \code{"innovation"} (Diedrichsen-style innovation-space downweighting).
#' @param noise_pcs Cross-validated GLMdenoise-style background noise-pool temporal PCs:
#'   \code{"auto"} (default; inherits \code{hrf_fit$specification$noise_pcs} when
#'   already estimated in Step 1, or extracts \eqn{0 \dots \code{max_noise_pcs}} PCs
#'   on modern fits), \code{0L}/\code{FALSE}/\code{"none"} (disabled), or a fixed
#'   positive integer count.
#' @param max_noise_pcs Maximum candidate noise-pool PCs evaluated when
#'   \code{noise_pcs = "auto"} (default \code{10L}).
#' @param noise_pool Optional explicit background noise-pool specification (logical
#'   mask, integer column indices, or character voxel IDs). Overrides Step-1
#'   noise pool when supplied.
#' @return An S3 list of class \code{"crossrun_decon"} with \code{activity}
#'   matrices, per-run \code{scaling}/status tables (including per-voxel
#'   \code{lambda}), the \code{hrf_fit}, frozen inverse \code{settings}
#'   (including scalar reference \code{settings$lambda}, the named per-voxel
#'   penalty vector \code{settings$lambda_by_voxel} ready for 1-line 3D NIfTI
#'   export via \code{\link{write_nifti_ts}}, and SNR tier summary table
#'   \code{settings$lambda_strata} when stratified), standardized
#'   \code{noise_innovations}, cached uncensored \code{bold_obs} (for
#'   \eqn{\le 16{,}384} voxels) or compact \eqn{m_r \times 64}
#'   \code{whitened_sketch} factors (above \eqn{16{,}384} voxels, enabling
#'   bold-free Stage-3 \code{"poet_covreg"} shared-error estimation without
#'   retaining full 4D BOLD arrays), per-run observation \code{frame_weights},
#'   and optional NIfTI \code{voxel_map} and \code{geometry} metadata (enabling
#'   direct \code{\link{write_nifti_ts}} export without an external reference
#'   file). Activity matrices retain voxel IDs and carry \code{tr},
#'   \code{time_offset}, and \code{observation_mask} attributes for subsequent
#'   event alignment.
#' @details One inverse operator is constructed per selected HRF/noise/lambda
#'   stratum and run length, cached for consecutive runs with identical
#'   masks/nuisance designs, and applied using block matrix products for cpp/r.
#'   Scalar Wiener uses direct block FFT fits.
#'   HRFs are frozen; no voxelwise factorization or R fitting loop is required.
#'   AR/calibrated fits use a masked GLS inverse with the frozen run-specific
#'   noise covariance. A gap of d acquisitions uses rho^d and the corresponding
#'   accumulated innovation variance. Censored rows contribute no observations;
#'   latent activity is still estimated on the complete original grid. Its
#'   observation_mask attribute identifies modeled versus observed samples.
#'   Nonfinite/constant signals on usable observations remain NA. Nonfinite
#'   censored observations do not invalidate a run. Joint nuisance fitting avoids
#'   projecting only the BOLD and inadvertently changing the task model.
#'   Wiener requires OLS, nuisance_mode = "ignore", observation_mask = "all".
#'   Scaling is applied once before optional padding, and its centers/divisors are
#'   returned. Different run z-scores do not preserve absolute between-run units.
#' @export
deconvolve_crossrun_hrf <- function(bold, hrf_fit, lambda = NULL, scaling = "zscore",
    penalty = c("diff2", "diff1", "ridge", "matern1", "sobolev"), backend = c("cpp", "r", "wiener"),
    batch_size = 2048L, tail_padding = 0L, ridge_floor = 1e-8, operator_cache_mb = 128,
    nuisance_mode = NULL, observation_mask = NULL,
    lambda_grid = 10^seq(-2, 1.0, length.out = 16), gcv_rule = c("min", "1se"),
    lambda_mode = c("auto", "global", "stratified"), max_lambda_strata = 4L,
    rwls = "auto", highpass = NULL,
    noise_pcs = "auto", max_noise_pcs = 10L, noise_pool = NULL) {
  bold_unpacked <- hrf_unpack_bold_input(bold)
  bold <- bold_unpacked$bold
  hrf_validate_bold(bold)
  if (!inherits(hrf_fit, "crossrun_hrf")) stop("hrf_fit must be a crossrun_hrf object")
  if (!identical(names(bold), hrf_fit$run_ids) || !identical(colnames(bold[[1L]]), hrf_fit$voxel_ids) ||
      !identical(vapply(bold, nrow, integer(1)), hrf_fit$n_time))
    stop("BOLD run/voxel IDs and dimensions must match the HRF fit")
  voxel_map <- if (!is.null(bold_unpacked$voxel_map)) bold_unpacked$voxel_map else hrf_fit$voxel_map
  if (!is.null(voxel_map) && "voxel" %in% names(voxel_map) &&
      !identical(as.character(voxel_map$voxel), hrf_fit$voxel_ids) &&
      all(hrf_fit$voxel_ids %in% as.character(voxel_map$voxel))) {
    voxel_map <- voxel_map[match(hrf_fit$voxel_ids, as.character(voxel_map$voxel)), , drop = FALSE]
  }
  geometry <- if (!is.null(bold_unpacked$geometry)) bold_unpacked$geometry else hrf_fit$geometry
  modern <- identical(hrf_fit$settings$noise_model, "ar1") || identical(hrf_fit$settings$evidence, "calibrated")
  if (missing(lambda) && !modern) stop("Specify lambda explicitly (or pass lambda = NULL for GCV tuning)")
  n_vox_total <- ncol(bold[[1L]])
  if (!is.null(lambda)) {
    checkmate::assert_numeric(lambda, lower = 0, finite = TRUE, any.missing = FALSE, min.len = 1L)
    if (!(length(lambda) %in% c(1L, n_vox_total))) {
      stop("lambda must be NULL, a single nonnegative number, or a vector of length ncol(bold[[1]])")
    }
  }
  gcv_rule <- match.arg(gcv_rule)
  lambda_mode <- match.arg(lambda_mode)
  checkmate::assert_integerish(max_lambda_strata, lower = 1L, upper = 16L, len = 1L, any.missing = FALSE)
  max_lambda_strata <- as.integer(max_lambda_strata)
  scaling <- match.arg(scaling, c("zscore", "demean", "none", "psc", "noise_sd"))
  penalty <- match.arg(penalty); backend <- match.arg(backend)
  checkmate::assert_integerish(batch_size, lower = 1, len = 1L)
  checkmate::assert_integerish(tail_padding, lower = 0, len = 1L)
  checkmate::assert_number(ridge_floor, lower = 0, finite = TRUE)
  checkmate::assert_number(operator_cache_mb, lower = 0, finite = TRUE)
  nuisance_mode_auto <- is.null(nuisance_mode)
  highpass_auto <- is.null(highpass)
  highpass_sec <- if (highpass_auto) {
    if (!is.null(hrf_fit$settings$highpass)) as.numeric(hrf_fit$settings$highpass) else if (modern) 128.0 else Inf
  } else if (isFALSE(highpass)) {
    Inf
  } else {
    checkmate::assert_number(highpass, lower = 0, na.ok = FALSE)
    if (!is.finite(highpass) || highpass <= 0) Inf else as.numeric(highpass)
  }
  if (is.null(observation_mask)) observation_mask <- if (modern) "fit" else "all"
  observation_mask <- match.arg(observation_mask, c("fit", "all"))

  # Resolve GLMdenoise-style cross-validated noise-pool PCs (inheriting Step-1 PCs when
  # available under default settings, or recomputing when `noise_pcs` / `noise_pool` is overridden).
  noise_pcs_list <- NULL
  k_pcs_used <- 0L
  pcs_disabled <- is.null(noise_pcs) || isFALSE(noise_pcs) || identical(noise_pcs, "none") ||
    (is.numeric(noise_pcs) && length(noise_pcs) == 1L && !is.na(noise_pcs) && as.integer(noise_pcs) == 0L)
  pcs_is_auto <- identical(noise_pcs, "auto") || isTRUE(noise_pcs)
  if (!pcs_disabled && !(backend == "wiener" && pcs_is_auto)) {
    if (pcs_is_auto && is.null(noise_pool) && !is.null(hrf_fit$specification$noise_pcs)) {
      noise_pcs_list <- hrf_fit$specification$noise_pcs
      if (length(noise_pcs_list) >= 1L && is.matrix(noise_pcs_list[[1L]])) {
        k_pcs_used <- as.integer(ncol(noise_pcs_list[[1L]]))
      }
    } else if (pcs_is_auto && is.null(noise_pool) && !is.null(hrf_fit$settings$noise_pcs) &&
               (identical(hrf_fit$settings$noise_pcs, "auto") || isTRUE(hrf_fit$settings$noise_pcs)) &&
               !is.null(hrf_fit$settings$noise_pcs_used) && hrf_fit$settings$noise_pcs_used == 0L) {
      # Step 1 already evaluated `noise_pcs = "auto"` and selected K* = 0
      noise_pcs_list <- NULL
      k_pcs_used <- 0L
    } else if (!pcs_is_auto || modern || !is.null(noise_pool)) {
      pcs_decon <- hrf_extract_cv_noise_pcs(
        bold = bold,
        events = hrf_fit$specification$events,
        tr = hrf_fit$settings$tr,
        offsets = hrf_fit$settings$time_offset,
        kernels = hrf_fit$kernels,
        fallback_kernel = if (!is.null(hrf_fit$settings$fallback_kernel)) hrf_fit$settings$fallback_kernel else 1L,
        nuisance = hrf_fit$specification$nuisance,
        valid_rows = if (observation_mask == "fit") hrf_fit$specification$valid_rows else NULL,
        selections = hrf_fit$selections,
        noise = hrf_fit$noise,
        spatial_groups = hrf_fit$specification$spatial_groups,
        spatial_graph = hrf_fit$specification$spatial_graph,
        spatial_coords = hrf_fit$specification$spatial_coords,
        spatial_fwhm = hrf_fit$settings$spatial_fwhm,
        parcel_cross_weight = if (!is.null(hrf_fit$settings$parcel_cross_weight)) hrf_fit$settings$parcel_cross_weight else 0.35,
        voxel_map = voxel_map,
        geometry = geometry,
        highpass_sec = highpass_sec,
        noise_pcs = noise_pcs,
        max_noise_pcs = max_noise_pcs,
        noise_pool = noise_pool
      )
      noise_pcs_list <- pcs_decon$noise_pcs
      k_pcs_used <- as.integer(pcs_decon$k_selected)
    }
  }
  has_noise_pcs <- !is.null(noise_pcs_list) &&
    any(vapply(noise_pcs_list, function(m) is.matrix(m) && ncol(m) > 0L, logical(1L)))
  eff_nuisance <- stats::setNames(vector("list", length(bold)), names(bold))
  for (r_en in seq_along(bold)) {
    raw_nr <- if (!is.null(hrf_fit$specification$nuisance) && length(hrf_fit$specification$nuisance) >= r_en) {
      hrf_fit$specification$nuisance[[r_en]]
    } else NULL
    pcs_nr <- if (!is.null(noise_pcs_list) && length(noise_pcs_list) >= r_en) noise_pcs_list[[r_en]] else NULL
    eff_nuisance[[r_en]] <- hrf_combine_run_nuisance(raw_nr, pcs_nr, nrow(bold[[r_en]]))
  }

  has_user_nuisance <- !is.null(hrf_fit$specification$nuisance) &&
    any(vapply(hrf_fit$specification$nuisance, function(m) is.matrix(m) && ncol(m) > 0L, logical(1L)))
  if (nuisance_mode_auto) {
    use_preproj <- modern && backend != "wiener" &&
      (!(scaling %in% c("demean", "none")) || has_user_nuisance || has_noise_pcs)
    nuisance_mode <- if (use_preproj) "preproject" else "ignore"
  }
  nuisance_mode <- match.arg(nuisance_mode, c("preproject", "joint", "ignore"))
  drift_preproject_active <- if (identical(nuisance_mode, "preproject")) {
    if (!nuisance_mode_auto || !highpass_auto || has_user_nuisance) {
      TRUE
    } else {
      hrf_detect_lowfreq_drift(bold, hrf_fit, observation_mask = observation_mask, highpass_sec = highpass_sec)
    }
  } else {
    TRUE
  }
  if (is.logical(rwls)) {
    checkmate::assert_flag(rwls)
    rwls_mode <- if (isTRUE(rwls)) "woodbury" else "none"
  } else if (is.character(rwls) && length(rwls) == 1L && !is.na(rwls)) {
    rwls_mode <- match.arg(rwls, c("auto", "none", "woodbury", "innovation"))
  } else {
    stop("rwls must be a logical flag or one of 'auto', 'none', 'woodbury', 'innovation'")
  }
  if (backend == "wiener" && (identical(hrf_fit$settings$noise_model, "ar1") ||
      nuisance_mode != "ignore" || observation_mask != "all"))
    stop("Wiener does not implement masked, nuisance-adjusted AR GLS; use cpp/r, or an OLS fit with nuisance_mode = 'ignore', observation_mask = 'all'")
  if (backend == "wiener" && rwls_mode %in% c("woodbury", "innovation")) {
    stop("Wiener backend does not implement rWLS frame weighting; use backend = 'cpp' or 'r'")
  }
  if (rwls_mode == "auto" && (!modern || backend == "wiener")) {
    rwls_mode <- "none"
  }
  rwls_space <- if (rwls_mode == "innovation") "innovation" else "woodbury"

  # Per-run noise SD, standardized innovations, and optional global rWLS frame weights
  # pre-pass (computed once before GCV lambda tuning so tuning also benefits from
  # precomputed GLS noise_sd and artifact downweighting without redundant QR passes).
  run_prep <- vector("list", length(bold))
  frame_weights <- precomputed_nsd <- vector("list", length(bold))
  names(frame_weights) <- names(precomputed_nsd) <- names(bold)
  for (r in seq_along(bold)) {
    y <- bold[[r]]; n <- nrow(y); n_vox <- ncol(y)
    mask <- if (observation_mask == "fit") hrf_fit$specification$valid_rows[[r]] else rep(TRUE, n)
    rows <- which(!is.na(mask) & mask)
    strat <- hrf_stratum_kernels(hrf_fit, r)
    rho <- strat$rho
    status <- if (length(rows) >= 3L) decon_signal_status(y[rows, , drop = FALSE]) else
      rep("insufficient_observations", n_vox)
    if (identical(hrf_fit$settings$noise_model, "ar1") && !is.null(hrf_fit$noise)) {
      unknown <- grepl("^insufficient_noise", hrf_fit$noise[[r]]$method)
      status[status == "ok" & unknown] <- "noise_unidentified"
    }
    ok_cols <- which(status == "ok")
    store_innov <- length(rows) >= 3L && n_vox <= 16384L
    z_innov_r <- if (store_innov) {
      matrix(0.0, length(rows), n_vox, dimnames = list(NULL, colnames(y)))
    } else NULL
    coh_nsd_r <- rep(NA_real_, n_vox)

    need_rwls <- (rwls_mode != "none") && length(rows) >= 16L && length(ok_cols) >= 1L
    rwls_cols <- integer(0L)
    rwls_map <- rep(NA_integer_, n_vox)
    z_raw_r <- r_obs_r <- NULL
    if (need_rwls) {
      if (length(ok_cols) <= 4096L) {
        rwls_cols <- ok_cols
      } else {
        sel_r <- hrf_fit$selections[[r]]
        r2_r <- if (!is.null(sel_r$selected_adjusted_partial_r2)) {
          as.numeric(sel_r$selected_adjusted_partial_r2[ok_cols])
        } else if (!is.null(sel_r$best_adjusted_partial_r2)) {
          as.numeric(sel_r$best_adjusted_partial_r2[ok_cols])
        } else {
          rep(NA_real_, length(ok_cols))
        }
        if (any(is.finite(r2_r)) && stats::sd(r2_r[is.finite(r2_r)]) > 1e-12) {
          r2_r[!is.finite(r2_r)] <- -Inf
          ord_r2 <- order(r2_r, decreasing = TRUE)
          rwls_cols <- sort(ok_cols[ord_r2[seq_len(4096L)]])
        } else {
          rwls_cols <- ok_cols[unique(round(seq(1, length(ok_cols), length.out = 4096L)))]
        }
      }
      rwls_map[rwls_cols] <- seq_along(rwls_cols)
      z_raw_r <- matrix(NA_real_, length(rows), length(rwls_cols))
      r_obs_r <- matrix(NA_real_, length(rows), length(rwls_cols))
    }

    strata <- strat$keys
    task_env_accum <- rep(0.0, length(rows))
    n_task_strata <- 0L
    diff1_cols <- function(mat) {
      if (ncol(mat) == 0L || nrow(mat) < 2L) return(mat)
      rbind(mat[2:nrow(mat), , drop = FALSE], 0.0) -
        rbind(0.0, mat[1:(nrow(mat) - 1L), , drop = FALSE])
    }
    for (key in unique(strata[status == "ok"])) {
      columns <- which(strata == key & status == "ok")
      ar <- rho[columns[1L]]
      ar_op <- if (!is.null(strat$get_ar)) strat$get_ar(columns[1L]) else ar
      k_vec <- as.numeric(strat$get_kernel(columns[1L]))
      x_gls_stratum <- NULL
      x_trial_innov <- NULL
      x_trial_raw <- NULL
      if (!is.null(hrf_fit$specification$events[[r]]) && length(rows) >= 20L) {
        mask_decon_bool <- seq_len(n) %in% rows
        nuis_r <- eff_nuisance[[r]]
        z_r_base <- cbind(intercept = 1, trend = seq(-1, 1, length.out = n), nuis_r)
        off_r <- if (length(hrf_fit$settings$time_offset) >= r) hrf_fit$settings$time_offset[r] else 0.0
        md_str <- hrf_build_noise_mean_design(n, hrf_fit$specification$events[[r]],
          hrf_fit$settings$tr, off_r, k_vec, z_r_base, mask_decon_bool)
        if (md_str$df_nominal >= 16L) {
          x_gls_stratum <- md_str$design[rows, , drop = FALSE]
        }
        if (!is.null(md_str$trial_design) && ncol(md_str$trial_design) > 0L) {
          td_full <- md_str$trial_design
          td_d1 <- diff1_cols(td_full)
          td_d2 <- diff1_cols(td_d1)
          task_env_accum <- task_env_accum +
            rowSums(td_full[rows, , drop = FALSE]^2) +
            0.5 * rowSums(td_d1[rows, , drop = FALSE]^2) +
            0.25 * rowSums(td_d2[rows, , drop = FALSE]^2)
          n_task_strata <- n_task_strata + 1L
          if (!isTRUE(md_str$used_trial_design)) {
            x_trial_innov <- cbind(td_full, td_d1)[rows, , drop = FALSE]
          }
          x_trial_raw <- if (isTRUE(md_str$used_trial_design)) {
            cbind(td_d1, td_d2)[rows, , drop = FALSE]
          } else {
            x_trial_innov
          }
        }
      }
      for (indices in split(columns, ceiling(seq_along(columns) / batch_size))) {
        y_blk <- y[rows, indices, drop = FALSE]
        idx_rw <- if (need_rwls) which(!is.na(rwls_map[indices])) else integer(0L)
        do_raw_blk <- length(idx_rw) > 0L
        gls_res <- hrf_estimate_gls_noise_sd(
          y_blk, x_gls_stratum, rows, ar_op,
          return_innovations = store_innov && !do_raw_blk,
          return_raw_innovations = do_raw_blk,
          trial_rows = if (do_raw_blk) x_trial_raw else x_trial_innov
        )
        coh_nsd <- if (is.list(gls_res)) gls_res$sd else gls_res
        coh_nsd_r[indices] <- coh_nsd
        if (store_innov && !do_raw_blk && is.list(gls_res) && !is.null(gls_res$z_unit)) {
          z_innov_r[, indices] <- gls_res$z_unit
        }
        if (do_raw_blk && is.list(gls_res) && !is.null(gls_res$z_raw)) {
          dst <- rwls_map[indices[idx_rw]]
          z_raw_r[, dst] <- gls_res$z_raw[, idx_rw, drop = FALSE]
          r_obs_r[, dst] <- gls_res$r_obs[, idx_rw, drop = FALSE]
        }
      }
    }

    w_r <- rep(1.0, length(rows))
    if (need_rwls && !is.null(z_raw_r) && ncol(z_raw_r) >= 1L) {
      med_or0 <- function(vec) {
        if (is.null(vec)) return(0.0)
        val <- stats::median(vec[rwls_cols], na.rm = TRUE)
        if (is.finite(val)) as.numeric(val) else 0.0
      }
      rho_med <- med_or0(rho)
      p1_med <- med_or0(strat$psi1)
      p2_med <- med_or0(strat$psi2)
      p3_med <- med_or0(strat$psi3)
      p4_med <- med_or0(strat$psi4)
      ar_rep_r <- if (abs(p3_med) > 1e-10 || abs(p4_med) > 1e-10) {
        c(rho_med, p1_med, p2_med, p3_med, p4_med)
      } else if (abs(p1_med) > 1e-10 || abs(p2_med) > 1e-10) {
        c(rho_med, p1_med, p2_med)
      } else {
        rho_med
      }
      w_r <- hrf_estimate_rwls_weights(
        z_raw = z_raw_r,
        r_obs = r_obs_r,
        rows = rows,
        ar_vec = ar_rep_r,
        mode = rwls_mode,
        task_env = if (n_task_strata > 0L) (task_env_accum / n_task_strata) else NULL
      )
    }

    # Refresh `coh_nsd_r` and `z_innov_r` in the exact rWLS-whitened GLS space
    # (and without `x_trial_raw` derivative projection when `used_trial_design == TRUE`)
    # so downstream parcel/cross-parcel error covariances (`M-MOMS` shared_error) match
    # the exact post-rWLS residual geometry without unweighted spike-projection smearing.
    if (need_rwls) {
      w_active_r <- any(abs(w_r - 1.0) > 1e-6)
      w_obs_arg <- if (w_active_r) w_r else NULL
      for (key in unique(strata[status == "ok"])) {
        columns <- which(strata == key & status == "ok")
        if (!w_active_r && !any(!is.na(rwls_map[columns]))) next
        ar <- rho[columns[1L]]
        ar_op <- if (!is.null(strat$get_ar)) strat$get_ar(columns[1L]) else ar
        k_vec <- as.numeric(strat$get_kernel(columns[1L]))
        x_gls_stratum <- NULL
        x_trial_innov <- NULL
        if (!is.null(hrf_fit$specification$events[[r]]) && length(rows) >= 20L) {
          mask_decon_bool <- seq_len(n) %in% rows
          nuis_r <- eff_nuisance[[r]]
          z_r_base <- cbind(intercept = 1, trend = seq(-1, 1, length.out = n), nuis_r)
          off_r <- if (length(hrf_fit$settings$time_offset) >= r) hrf_fit$settings$time_offset[r] else 0.0
          md_str <- hrf_build_noise_mean_design(n, hrf_fit$specification$events[[r]],
            hrf_fit$settings$tr, off_r, k_vec, z_r_base, mask_decon_bool)
          if (md_str$df_nominal >= 16L) {
            x_gls_stratum <- md_str$design[rows, , drop = FALSE]
          }
          if (!isTRUE(md_str$used_trial_design) && !is.null(md_str$trial_design) && ncol(md_str$trial_design) > 0L) {
            td_full <- md_str$trial_design
            td_d1 <- diff1_cols(td_full)
            x_trial_innov <- cbind(td_full, td_d1)[rows, , drop = FALSE]
          }
        }
        for (indices in split(columns, ceiling(seq_along(columns) / batch_size))) {
          y_blk <- y[rows, indices, drop = FALSE]
          gls_clean <- hrf_estimate_gls_noise_sd(
            y_blk, x_gls_stratum, rows, ar_op,
            return_innovations = store_innov,
            return_raw_innovations = FALSE,
            trial_rows = x_trial_innov,
            obs_weights = w_obs_arg
          )
          if (!w_active_r) {
            coh_nsd_r[indices] <- if (is.list(gls_clean)) gls_clean$sd else gls_clean
          }
          if (store_innov && is.list(gls_clean) && !is.null(gls_clean$z_unit)) {
            z_innov_r[, indices] <- gls_clean$z_unit
          }
        }
      }
      if (store_innov && w_active_r && !is.null(z_innov_r)) {
        attr(z_innov_r, "rwls_whitened") <- TRUE
      }
    }

    bold_obs_r <- if (store_innov) y[rows, , drop = FALSE] else NULL
    sketch_r <- NULL
    if (!store_innov && length(rows) >= 16L && length(ok_cols) >= 1L) {
      m_sk <- length(rows)
      K_sk <- min(m_sk, 64L)
      fw_sk <- if (length(w_r) == m_sk && any(w_r < 0.03)) ifelse(as.numeric(w_r) < 0.03, as.numeric(w_r), 1.0) else NULL
      has_fw_sk <- !is.null(fw_sk) && any(fw_sk < 1.0 - 1e-6)
      e_rw_sk <- NULL
      if (has_fw_sk && rwls_space != "innovation") {
        w_cl_sk <- pmin(pmax(fw_sk, 1e-4), 1.0)
        act_sk <- which(w_cl_sk < 1.0 - 1e-6)
        if (length(act_sk) > 0L) {
          e_rw_sk <- matrix(0.0, m_sk, length(act_sk))
          e_rw_sk[cbind(act_sk, seq_along(act_sk))] <- sqrt(pmax(1.0 / w_cl_sk[act_sk] - 1.0, 0.0))
        }
      }
      sup_sk <- if (length(w_r) == m_sk) which(as.numeric(w_r) < 0.85) else integer(0L)
      w_sup2_sk <- if (length(sup_sk)) pmin(1.0, pmax(0.0, as.numeric(w_r[sup_sk])^2)) else numeric(0L)

      nuis_sk <- eff_nuisance[[r]]
      z_sk_base <- cbind(intercept = 1, trend = seq(-1, 1, length.out = n), nuis_sk)
      mask_sk_bool <- seq_len(n) %in% rows
      off_sk <- if (length(hrf_fit$settings$time_offset) >= r) hrf_fit$settings$time_offset[r] else 0.0

      str_keys_ok <- unique(strata[status == "ok"])
      str_M_cache <- stats::setNames(vector("list", length(str_keys_ok)), str_keys_ok)
      Gram_raw <- matrix(0.0, m_sk, m_sk)
      s2_raw_v <- rep(NA_real_, n_vox)
      s2_rob_v <- rep(NA_real_, n_vox)
      s_blk_v <- numeric(n_vox)
      df_vox_v <- rep(NA_real_, n_vox)

      eval_stratum_E_blk <- function(y_sub, sp_m) {
        wb_y <- hrf_apply_whitening(y_sub, rows = rows, ar_vec = sp_m$ar_op, unit_marginal = TRUE)
        if (!is.null(sp_m$whiten_fn)) wb_y <- sp_m$whiten_fn(wb_y)
        E_b <- sp_m$M_s %*% wb_y
        E_rb <- E_b
        if (length(sp_m$ok_lev_idx) >= 16L) {
          ok_l <- sp_m$ok_lev_idx
          inv_s <- sp_m$inv_sd
          for (jj in seq_len(ncol(E_b))) {
            zl <- E_b[ok_l, jj] * inv_s
            s0 <- stats::mad(zl, center = 0.0)
            if (is.finite(s0) && s0 > .Machine$double.eps) {
              E_rb[ok_l, jj] <- (sign(zl) * pmin(abs(zl), 4.0 * s0) / sqrt(0.99944)) / inv_s
              E_b[ok_l, jj] <- (sign(zl) * pmin(abs(zl), 12.0 * s0)) / inv_s
            }
          }
        }
        list(E = E_b, E_rob = E_rb)
      }

      for (key in str_keys_ok) {
        columns <- which(strata == key & status == "ok")
        ar_op <- if (!is.null(strat$get_ar)) strat$get_ar(columns[1L]) else rho[columns[1L]]
        k_vec <- as.numeric(strat$get_kernel(columns[1L]))
        x_gls_sk <- z_sk_base[rows, , drop = FALSE]
        x_tr_sk <- NULL
        if (!is.null(hrf_fit$specification$events[[r]]) && m_sk >= 20L) {
          md_sk <- hrf_build_noise_mean_design(n, hrf_fit$specification$events[[r]],
            hrf_fit$settings$tr, off_sk, k_vec, z_sk_base, mask_sk_bool)
          x_gls_sk <- md_sk$design[rows, , drop = FALSE]
          if (!isTRUE(md_sk$used_trial_design) && !is.null(md_sk$trial_design) && ncol(md_sk$trial_design) > 0L) {
            td_f <- md_sk$trial_design
            x_tr_sk <- cbind(td_f, diff1_cols(td_f))[rows, , drop = FALSE]
          }
        }
        wb_d <- hrf_apply_whitening(
          list(wx = x_gls_sk, wt = x_tr_sk, we = e_rw_sk),
          rows = rows, ar_vec = ar_op, unit_marginal = TRUE
        )
        whiten_fn <- NULL
        if (has_fw_sk) {
          if (rwls_space == "innovation") {
            sw_s <- sqrt(pmax(fw_sk, 1e-8))
            whiten_fn <- function(mat_in) if (is.null(mat_in)) NULL else sweep(mat_in, 1L, sw_s, "*")
          } else if (!is.null(wb_d$we) && ncol(wb_d$we) > 0L) {
            sv_we <- hrf_safe_svd(wb_d$we, nv = 0L)
            pos_we <- if (length(sv_we$d)) sv_we$d > 1e-8 else logical(0L)
            if (any(pos_we)) {
              u_we <- sv_we$u[, pos_we, drop = FALSE]
              fac_we <- 1.0 / sqrt(1.0 + sv_we$d[pos_we]^2) - 1.0
              whiten_fn <- function(mat_in) {
                if (is.null(mat_in)) return(NULL)
                mat_in + u_we %*% sweep(crossprod(u_we, mat_in), 1L, fac_we, "*")
              }
            }
          }
          if (!is.null(whiten_fn)) {
            wb_d$wx <- whiten_fn(wb_d$wx)
            if (!is.null(wb_d$wt)) wb_d$wt <- whiten_fn(wb_d$wt)
          }
        }
        nrm_d <- sqrt(colSums(wb_d$wx^2)); nrm_d[nrm_d == 0] <- 1.0
        sv_d <- hrf_safe_svd(sweep(wb_d$wx, 2L, nrm_d, "/"), nv = 0L)
        rk_d <- if (length(sv_d$d) && sv_d$d[1L] > 0) sum(sv_d$d > 1e-8 * sv_d$d[1L]) else 0L
        df_d <- m_sk - rk_d
        Q_d <- if (rk_d > 0L) sv_d$u[, seq_len(rk_d), drop = FALSE] else matrix(0.0, m_sk, 0L)
        if (!is.null(wb_d$wt) && df_d > 24L) {
          wt_d <- if (rk_d > 0L) wb_d$wt - Q_d %*% crossprod(Q_d, wb_d$wt) else wb_d$wt
          nt_d <- sqrt(colSums(wt_d^2)); pos_td <- nt_d > 1e-8
          if (any(pos_td)) {
            sv_td <- hrf_safe_svd(sweep(wt_d[, pos_td, drop = FALSE], 2L, nt_d[pos_td], "/"), nv = 0L)
            rk_td <- min(max(0L, df_d - 24L), if (length(sv_td$d) && sv_td$d[1L] > 0) sum(sv_td$d > 0.06 * sv_td$d[1L]) else 0L)
            if (rk_td > 0L) Q_d <- cbind(Q_d, sv_td$u[, seq_len(rk_td), drop = FALSE])
          }
        }
        M_d <- diag(m_sk) - tcrossprod(Q_d)
        lev_d <- pmin(0.95, pmax(0.0, 1.0 - diag(M_d)))
        ok_lev_idx <- which((1.0 - lev_d) > 0.10)
        sp_m <- list(
          ar_op = ar_op,
          M_s = M_d,
          df_s = max(1.0, sum(diag(M_d))),
          ok_lev_idx = ok_lev_idx,
          inv_sd = if (length(ok_lev_idx)) (1.0 / sqrt(1.0 - lev_d[ok_lev_idx])) else numeric(0L),
          whiten_fn = whiten_fn
        )
        str_M_cache[[key]] <- sp_m

        for (indices in split(columns, ceiling(seq_along(columns) / batch_size))) {
          eb <- eval_stratum_E_blk(y[rows, indices, drop = FALSE], sp_m)
          s2_raw_b <- colSums(eb$E^2)
          s2_rob_b <- colSums(eb$E_rob^2)
          s2_raw_v[indices] <- s2_raw_b / sp_m$df_s
          s2_rob_v[indices] <- s2_rob_b / sp_m$df_s
          df_vox_v[indices] <- sp_m$df_s
          if (length(sup_sk) > 0L) {
            ex_b <- matrix(pmax(0.0, eb$E[sup_sk, , drop = FALSE]^2 - eb$E_rob[sup_sk, , drop = FALSE]^2),
                           nrow = length(sup_sk), ncol = length(indices))
            s_blk_v[indices] <- colSums((1.0 - w_sup2_sk) * ex_b)
          }
          inv_nrm_b <- 1.0 / sqrt(pmax(s2_rob_b, 1e-16))
          Gram_raw <- Gram_raw + tcrossprod(sweep(eb$E_rob, 2L, inv_nrm_b, "*"))
        }
      }

      eg_sk <- eigen(0.5 * (Gram_raw + t(Gram_raw)), symmetric = TRUE)
      U_sk <- eg_sk$vectors[, seq_len(K_sk), drop = FALSE]
      B_sk <- matrix(0.0, K_sk, n_vox, dimnames = list(NULL, colnames(y)))
      B_rob_sk <- matrix(0.0, K_sk, n_vox, dimnames = list(NULL, colnames(y)))
      for (key in str_keys_ok) {
        columns <- which(strata == key & status == "ok")
        sp_m <- str_M_cache[[key]]
        for (indices in split(columns, ceiling(seq_along(columns) / batch_size))) {
          eb <- eval_stratum_E_blk(y[rows, indices, drop = FALSE], sp_m)
          B_sk[, indices] <- crossprod(U_sk, eb$E)
          B_rob_sk[, indices] <- crossprod(U_sk, eb$E_rob)
        }
      }
      sketch_r <- list(
        rows = rows,
        U_sk = U_sk,
        B_sk = B_sk,
        B_rob_sk = B_rob_sk,
        s2_raw = s2_raw_v,
        s2_rob = s2_rob_v,
        s_blocked = s_blk_v,
        df_vox = df_vox_v
      )
    }

    frame_weights[[r]] <- w_r
    precomputed_nsd[[r]] <- coh_nsd_r
    run_prep[[r]] <- list(
      rows = rows,
      strat = strat,
      rho = rho,
      status = status,
      coh_nsd = coh_nsd_r,
      z_innov = z_innov_r,
      bold_obs = bold_obs_r,
      sketch = sketch_r,
      w_r = w_r
    )
  }

  # Automatic gain-calibrated, task-weighted prewhitened GCV tuning when lambda = NULL:
  lambda_tuning <- NULL
  lambda_strata <- NULL
  if (is.null(lambda)) {
    checkmate::assert_numeric(lambda_grid, lower = 0, any.missing = FALSE, min.len = 1L, finite = TRUE)
    lambda_grid <- sort(unique(as.numeric(lambda_grid)))
    tuned <- hrf_tune_decon_lambda(
      bold = bold,
      hrf_fit = hrf_fit,
      lambda_grid = lambda_grid,
      scaling = scaling,
      penalty = penalty,
      ridge_floor = ridge_floor,
      observation_mask = observation_mask,
      nuisance_mode = nuisance_mode,
      tail_padding = tail_padding,
      backend = backend,
      gcv_rule = gcv_rule,
      frame_weights = frame_weights,
      precomputed_nsd = precomputed_nsd,
      lambda_mode = lambda_mode,
      max_lambda_strata = max_lambda_strata,
      voxel_map = voxel_map,
      geometry = geometry,
      drift_active = drift_preproject_active,
      noise_pcs_list = noise_pcs_list
    )
    lambda_scalar <- as.numeric(tuned$lambda)[1L]
    lambda_tuning <- tuned$tuning
    lambda_by_voxel <- if (!is.null(tuned$lambda_by_voxel) && length(tuned$lambda_by_voxel) == n_vox_total) {
      as.numeric(tuned$lambda_by_voxel)
    } else {
      rep(lambda_scalar, n_vox_total)
    }
    lambda_strata <- tuned$lambda_strata
    lambda_mode_req <- lambda_mode
    lambda_mode_used <- if (!is.null(tuned$lambda_mode_used)) tuned$lambda_mode_used else "global"
  } else if (length(lambda) == 1L) {
    lambda_scalar <- as.numeric(lambda)[1L]
    lambda_by_voxel <- rep(lambda_scalar, n_vox_total)
    lambda_mode_req <- "fixed"
    lambda_mode_used <- "fixed"
  } else {
    lambda_by_voxel <- as.numeric(lambda)
    lambda_scalar <- stats::median(lambda_by_voxel)
    lambda_mode_req <- "voxel_vector"
    lambda_mode_used <- if (length(unique(lambda_by_voxel)) > 1L) "voxel_vector" else "fixed"
  }

  lambda_by_voxel <- unname(as.numeric(lambda_by_voxel))
  lambda_by_voxel_named <- stats::setNames(lambda_by_voxel, hrf_fit$voxel_ids)

  settings <- list(lambda = lambda_scalar, lambda_by_voxel = lambda_by_voxel_named,
    lambda_tuning = lambda_tuning,
    lambda_mode = lambda_mode_req, lambda_mode_used = lambda_mode_used,
    lambda_strata = lambda_strata, max_lambda_strata = max_lambda_strata,
    scaling = scaling, penalty = penalty,
    backend = backend, tail_padding = as.integer(tail_padding), ridge_floor = ridge_floor,
    batch_size = as.integer(batch_size), operator_cache_mb = operator_cache_mb,
    hrf_selection = "frozen_crossrun", nuisance_mode = nuisance_mode, highpass = highpass_sec,
    drift_preproject_active = drift_preproject_active,
    noise_pcs = noise_pcs, noise_pcs_used = as.integer(k_pcs_used),
    observation_mask = observation_mask, noise_model = hrf_fit$settings$noise_model,
    rwls = rwls_mode, rwls_space = rwls_space)
  activity <- scaling_tables <- noise_innovations <- bold_obs <- whitened_sketch <- vector("list", length(bold))
  names(activity) <- names(scaling_tables) <- names(noise_innovations) <- names(bold_obs) <- names(whitened_sketch) <- names(bold)
  operators <- new.env(parent = emptyenv())
  cached_design <- NULL
  cache_keys <- character(); cache_bytes <- 0
  has_multi_lam <- length(unique(lambda_by_voxel)) > 1L
  for (r in seq_along(bold)) {
    y <- bold[[r]]; n <- nrow(y)
    prep_r <- run_prep[[r]]
    rows <- prep_r$rows
    strat <- prep_r$strat
    rho <- prep_r$rho
    status <- prep_r$status
    coh_nsd_r <- prep_r$coh_nsd
    z_innov_r <- prep_r$z_innov
    w_r <- prep_r$w_r
    w_active <- length(w_r) == length(rows) && any(abs(w_r - 1.0) > 1e-8)
    w_op <- if (w_active) w_r else NULL

    z <- hrf_build_decon_nuisance_matrix(
      n_obs = n, tr = hrf_fit$settings$tr, rows = rows,
      nuisance_r = eff_nuisance[[r]],
      nuisance_mode = nuisance_mode, highpass_sec = highpass_sec,
      drift_active = drift_preproject_active
    )
    design <- list(n = n, rows = rows, nuisance = z, obs_weights = w_op)
    if (!identical(design, cached_design)) {
      rm(list = ls(operators), envir = operators)
      cache_keys <- character(); cache_bytes <- 0
      cached_design <- design
    }
    out <- matrix(NA_real_, n, ncol(y), dimnames = dimnames(y))
    centers <- divisors <- noise_sds <- rep(NA_real_, ncol(y))
    # Group voxels into strata that share the exact same (kernel / weight vector, rho, lambda) tuple.
    # Because the regularized GLS inverse operator M = (H' W' Q_Z W H + lambda P)^-1 H' W' Q_Z W
    # depends only on (n, kernel, valid_rows, rho, nuisance, lambda, penalty, obs_weights),
    # all voxels in a stratum share a single n x m_obs inverse operator matrix,
    # turning voxelwise deconvolution into fast BLAS matrix multiplication (M %*% Y_block)
    # and caching operators across runs when observation masks, nuisance, and weights match.
    strata <- if (has_multi_lam) {
      paste(strat$keys, sprintf("%.12g", lambda_by_voxel), sep = "|lam:")
    } else {
      strat$keys
    }
    for (key in unique(strata[status == "ok"])) {
      columns <- which(strata == key & status == "ok")
      ar <- rho[columns[1L]]
      ar_op <- if (!is.null(strat$get_ar)) strat$get_ar(columns[1L]) else ar
      ar_psi1 <- if (!is.null(strat$psi1)) strat$psi1[columns[1L]] else 0.0
      ar_psi2 <- if (!is.null(strat$psi2)) strat$psi2[columns[1L]] else 0.0
      ar_psi3 <- if (!is.null(strat$psi3)) strat$psi3[columns[1L]] else 0.0
      ar_psi4 <- if (!is.null(strat$psi4)) strat$psi4[columns[1L]] else 0.0
      k_vec <- as.numeric(strat$get_kernel(columns[1L]))
      lam_k <- lambda_by_voxel[columns[1L]]
      if (backend != "wiener") {
        if (exists(key, envir = operators, inherits = FALSE)) operator <- get(key, envir = operators) else {
          operator <- hrf_inverse_operator(n, k_vec, rows, ar_op, z, settings, obs_weights = w_op, lambda = lam_k)
          bytes <- as.numeric(utils::object.size(operator))
          if (bytes <= operator_cache_mb * 1024^2) {
            while (length(cache_keys) && cache_bytes + bytes > operator_cache_mb * 1024^2) {
              cache_bytes <- cache_bytes - as.numeric(utils::object.size(get(cache_keys[1L], envir = operators)))
              rm(list = cache_keys[1L], envir = operators); cache_keys <- cache_keys[-1L]
            }
            assign(key, operator, envir = operators)
            cache_keys <- c(cache_keys, key); cache_bytes <- cache_bytes + bytes
          }
        }
      }
      for (indices in split(columns, ceiling(seq_along(columns) / batch_size))) {
        y_blk <- y[rows, indices, drop = FALSE]
        coh_nsd <- coh_nsd_r[indices]
        scaled <- scale_decon_input(
          y_blk,
          scaling = scaling,
          noise_rho = ar,
          noise_psi1 = ar_psi1,
          noise_psi2 = ar_psi2,
          noise_psi3 = ar_psi3,
          noise_psi4 = ar_psi4,
          noise_sd_override = if (identical(scaling, "noise_sd")) coh_nsd else NULL,
          rows = rows,
          obs_weights = w_op
        )
        out[, indices] <- if (backend == "wiener") {
          fit_input <- rbind(scaled$y, matrix(0, tail_padding, length(indices)))
          deconvolve_reglin(fit_input, k_vec, lambda = lam_k,
            scaling = "none", backend = "wiener",
            kernel_normalize = if (!is.null(hrf_fit$settings$kernel_normalize)) hrf_fit$settings$kernel_normalize else "signed_sum")[seq_len(n), , drop = FALSE]
        } else operator %*% scaled$y
        centers[indices] <- scaled$center; divisors[indices] <- scaled$scale
        noise_sds[indices] <- if (identical(scaling, "noise_sd")) scaled$scale else coh_nsd
      }
    }
    attr(out, "tr") <- hrf_fit$settings$tr
    attr(out, "time_offset") <- hrf_fit$settings$time_offset[r]
    attr(out, "observation_mask") <- seq_len(n) %in% rows
    if (!is.null(voxel_map)) attr(out, "voxel_map") <- voxel_map
    if (!is.null(geometry)) attr(out, "geometry") <- geometry
    activity[[r]] <- out
    noise_innovations[[r]] <- z_innov_r
    bold_obs[[r]] <- prep_r$bold_obs
    whitened_sketch[[r]] <- prep_r$sketch
    scaling_tables[[r]] <- data.frame(run = names(bold)[r], voxel = colnames(y),
      status = status, center = centers, scale = divisors, noise_sd = noise_sds,
      scaling = scaling, noise_rho = rho, lambda = lambda_by_voxel, n_observations = length(rows))
  }
  if (all(vapply(noise_innovations, is.null, logical(1L)))) noise_innovations <- NULL
  if (all(vapply(bold_obs, is.null, logical(1L)))) bold_obs <- NULL
  if (all(vapply(whitened_sketch, is.null, logical(1L)))) whitened_sketch <- NULL
  structure(
    list(
      activity = activity,
      scaling = scaling_tables,
      hrf_fit = hrf_fit,
      settings = settings,
      noise_innovations = noise_innovations,
      bold_obs = bold_obs,
      whitened_sketch = whitened_sketch,
      frame_weights = frame_weights,
      noise_pcs = noise_pcs_list,
      voxel_map = voxel_map,
      geometry = geometry
    ),
    class = "crossrun_decon"
  )
}

#' @export
print.crossrun_decon <- function(x, ...) {
  n_runs <- length(x$activity)
  n_vox <- if (n_runs > 0L) ncol(x$activity[[1L]]) else 0L
  lam_str <- if (!is.null(x$settings$lambda_strata) && is.data.frame(x$settings$lambda_strata) &&
                 nrow(x$settings$lambda_strata) > 1L &&
                 length(unique(x$settings$lambda_strata$lambda)) > 1L) {
    ls_v <- x$settings$lambda_strata$lambda
    sprintf("%.4g..%.4g (%d SNR strata, ref %.4g)", min(ls_v), max(ls_v), nrow(x$settings$lambda_strata), x$settings$lambda)
  } else {
    sprintf("%.4g", x$settings$lambda)
  }
  cat(sprintf(
    "<crossrun_decon> %d run%s | %d voxel%s | scaling: %s | penalty: %s | lambda: %s | rwls: %s\n",
    n_runs, if (n_runs == 1L) "" else "s",
    n_vox, if (n_vox == 1L) "" else "s",
    x$settings$scaling,
    x$settings$penalty,
    lam_str,
    x$settings$rwls
  ))
  if (!is.null(x$geometry)) {
    tr_v <- x$hrf_fit$settings$tr
    tr_s <- if (!is.null(tr_v) && is.numeric(tr_v) && length(tr_v) == 1L && is.finite(tr_v)) {
      sprintf("%.4g s", tr_v)
    } else {
      "unspecified"
    }
    cat(sprintf("  NIfTI geometry attached: %s (TR = %s)\n",
                paste(x$geometry$dim, collapse = "x"), tr_s))
  }
  invisible(x)
}
