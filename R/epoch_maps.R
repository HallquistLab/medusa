# Column-major double precision scratch storage. Demixing addresses columns by
# operator stratum; regression reads them back in contiguous spatial blocks.
epoch_scratch_matrix <- function(directory, nr, nc, block_size) {
  path <- tempfile(tmpdir = directory)
  con <- file(path, "wb")
  on.exit(close(con))
  slab <- rep(NA_real_, as.double(nr) * min(nc, block_size))
  for (first in seq.int(1L, nc, by = block_size)) {
    count <- min(block_size, nc - first + 1L)
    writeBin(if (count * as.double(nr) == length(slab)) slab else
      rep(NA_real_, count * as.double(nr)), con)
  }
  structure(list(path = path, nr = nr, nc = nc, block_size = block_size),
            class = "epoch_scratch_matrix")
}

# Internal callers pass strictly increasing, unique voxel indices; general S3
# indexing also supports unsorted/duplicate column reads and 1D vector writes.
epoch_scratch_transfer <- function(x, rows, cols, value = NULL) {
  reading <- is.null(value)
  if (is.logical(cols)) cols <- which(cols) else cols <- as.integer(cols)
  if (is.logical(rows)) rows <- which(rows) else rows <- as.integer(rows)
  if (anyNA(rows) || any(rows < 1L | rows > x$nr)) stop("Epoch scratch row index out of bounds")
  if (anyNA(cols) || any(cols < 1L | cols > x$nc)) stop("Epoch scratch column index out of bounds")
  if (reading) out <- matrix(NA_real_, length(rows), length(cols))
  if (!length(rows) || !length(cols)) return(if (reading) out else x)
  remap <- NULL
  if (is.unsorted(cols, strictly = TRUE)) {
    if (!reading && anyDuplicated(cols)) {
      stop("Duplicate column indices are not supported when writing to epoch_scratch_matrix")
    }
    if (reading) {
      u_cols <- sort(unique(cols))
      remap <- match(cols, u_cols)
      cols <- u_cols
      out <- matrix(NA_real_, length(rows), length(cols))
    } else {
      ord <- order(cols)
      cols <- cols[ord]
      if (length(value) > 1L) {
        if (is.null(dim(value))) dim(value) <- c(length(rows), length(ord))
        value <- value[, ord, drop = FALSE]
      }
    }
  } else if (!reading && length(value) > 1L && is.null(dim(value))) {
    if (length(value) != as.double(length(rows)) * length(cols)) {
      stop("Replacement length does not match target slice dimensions")
    }
    dim(value) <- c(length(rows), length(cols))
  }
  con <- file(x$path, if (reading) "rb" else "r+b")
  on.exit(close(con))
  full <- length(rows) == x$nr && identical(rows, seq_len(x$nr))
  # Batch adjacent columns together, including on strided stratum writes.
  breaks <- which(diff(cols) != 1L)
  starts <- c(1L, breaks + 1L)
  ends <- c(breaks, length(cols))
  for (run in seq_along(starts)) {
    for (first in seq.int(starts[run], ends[run], by = x$block_size)) {
      at <- first:min(ends[run], first + as.double(x$block_size) - 1)
      offset <- (as.double(cols[first]) - 1) * x$nr * 8
      if (reading || !full) {
        seek(con, offset, origin = "start", rw = "read")
        n <- as.double(x$nr) * length(at)
        buf <- readBin(con, "double", n = n)
        if (length(buf) != n) stop("Incomplete epoch scratch file: ", x$path)
        dim(buf) <- c(x$nr, length(at))
      }
      if (reading) {
        out[, at] <- buf[rows, , drop = FALSE]
      } else {
        part <- if (length(value) == 1L) value else value[, at, drop = FALSE]
        if (full && length(part) > 1L) {
          buf <- part
        } else if (full) {
          buf <- rep(part, as.double(x$nr) * length(at))
        } else {
          buf[rows, ] <- part
        }
        seek(con, offset, origin = "start", rw = "write")
        writeBin(as.double(buf), con)
      }
    }
  }
  if (reading) (if (is.null(remap)) out else out[, remap, drop = FALSE]) else x
}

#' @export
`[.epoch_scratch_matrix` <- function(x, i, j, ..., drop = TRUE) {
  rows <- if (missing(i)) seq_len(x$nr) else i
  cols <- if (missing(j)) seq_len(x$nc) else j
  out <- epoch_scratch_transfer(x, rows, cols)
  if (drop) base::drop(out) else out
}

#' @export
`[<-.epoch_scratch_matrix` <- function(x, i, j, ..., value) {
  rows <- if (missing(i)) seq_len(x$nr) else i
  cols <- if (missing(j)) seq_len(x$nc) else j
  epoch_scratch_transfer(x, rows, cols, value)
}

# Ridge tuning ranks the entire stratum on the same complete trial rows.
# Intersect trial support first, then assemble one scalar per voxel for ranking.
epoch_demix_snr_tiers <- function(epochs, rows, cols, noise_sd, block_size) {
  n <- length(cols)
  blocks <- split(seq_len(n), (seq_len(n) - 1L) %/% block_size)
  ok <- rep(TRUE, length(rows))
  for (at in blocks) {
    values <- epochs[rows, cols[at], drop = FALSE]
    ok <- ok & rowSums(!is.finite(values)) == 0L
  }
  if (sum(ok) < 5L) return(NULL)
  score <- numeric(n)
  for (at in blocks) {
    y <- if (length(blocks) == 1L) values[ok, , drop = FALSE] else
      epochs[rows[ok], cols[at], drop = FALSE]
    y <- sweep(y, 2L, colMeans(y), "-")
    delta <- y[-1L, , drop = FALSE] - y[-nrow(y), , drop = FALSE]
    power <- colSums(y * y) + 1.5 * colSums(delta * delta)
    score[at] <- log1p(pmax(0, power / pmax(noise_sd[at]^2, 1e-16)))
  }
  pmin(4L, pmax(1L, as.integer(ceiling(4 * rank(score, ties.method = "first") / n))))
}

epoch_center_runs <- function(values, starts, ends) {
  for (r in seq_along(starts)) {
    rows <- starts[r]:ends[r]
    run <- values[rows, , drop = FALSE]
    values[rows, ] <- sweep(run, 2L, colMeans(run, na.rm = TRUE), "-")
  }
  values
}

epoch_load_map_block <- function(first, block_size, n_units, raw, demixed, se, starts, ends) {
  cols <- first:min(n_units, first + as.double(block_size) - 1)
  y <- demixed[, cols, drop = FALSE]
  list(first = first, last = tail(cols, 1L), original = y,
       raw = epoch_center_runs(raw[, cols, drop = FALSE], starts, ends),
       demixed = epoch_center_runs(y, starts, ends), se = se[, cols, drop = FALSE])
}

epoch_write_maps <- function(directory, lag_index, lag, terms, units, beta, se, counts,
                             weighting, reference) {
  rows <- vector("list", length(terms))
  for (k in seq_along(terms)) {
    stem <- sprintf("lag-%03d_term-%03d", lag_index, k)
    files <- paste0(stem, "_", c("beta", "se", "coverage"), ".nii.gz")
    covered <- is.finite(beta[k, ]) & is.finite(se[k, ])
    values <- list(ifelse(covered, beta[k, ], NA_real_), ifelse(covered, se[k, ], NA_real_),
                   ifelse(covered, counts, 0))
    for (j in seq_along(files)) {
      write_nifti_ts(stats::setNames(as.double(values[[j]]), units),
                     file.path(directory, files[j]), reference = reference,
                     fill = if (j == 3L) 0 else NA_real_, datatype = "double")
    }
    rows[[k]] <- data.frame(term = terms[k], lag = lag, weighting = weighting,
                            beta = files[1L], se = files[2L], coverage = files[3L])
  }
  do.call(rbind, rows)
}
