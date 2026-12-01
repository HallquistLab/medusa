# Store each distinct trial matrix once across roles, units, runs and lags.
# Check equality on hash hits so a collision cannot substitute another matrix.
.epoch_matrix_key <- function(pool, value) {
  if (is.null(value)) return(NULL)
  key <- rlang::hash(value)
  while (exists(key, pool, inherits = FALSE)) {
    if (identical(pool[[key]], value, num.eq = FALSE, single.NA = FALSE)) return(key)
    key <- paste0(key, "_")
  }
  pool[[key]] <- value
  key
}

.epoch_trial_record <- function(pool, ok, post, conn, raw, phi) {
  if (is.null(pool)) {
    return(list(ok_r_local = ok, band = .encode_trial_res_band(conn, max_lag = 8L, tr_nums = ok)))
  }
  roles <- list(M_post = post, M_conn = conn, M_raw_op = raw, Phi_zca = phi)
  c(list(ok_r_local = ok), lapply(roles, function(m) .epoch_matrix_key(pool, m)))
}

# Older fits keep the matrices directly inside each block.
.epoch_trial_runs <- function(ops, unit, lag_key, lag_index, singleton = FALSE) {
  pooled <- inherits(ops, "medusa_trial_operators")
  blocks <- if (pooled) ops$blocks else ops
  by_unit <- blocks[[unit]]
  if (is.null(by_unit) && singleton && length(blocks) == 1L) by_unit <- blocks[[1L]]
  runs <- by_unit[[lag_key]]
  if (is.null(runs) && !is.na(lag_index) && length(by_unit) >= lag_index) runs <- by_unit[[lag_index]]
  if (!pooled || is.null(runs)) return(runs)
  lapply(runs, function(record) {
    if (is.null(record)) return(NULL)
    for (role in setdiff(names(record), "ok_r_local")) {
      key <- record[[role]]
      if (!is.null(key)) record[[role]] <- ops$matrices[[key]]
    }
    record
  })
}

#' Extract an epoch table with its retained operator metadata
#'
#' The fitted list owns the fitted model, lag matrices and trial operators.
#' Use its ordinary panel and coefficient fields for tabular work. Use this
#' extractor to pass or save a standalone table for operator-based inference.
#' Stacking or exporting rows to CSV uses the embedded panel vectors.
#' @param fit A result from \code{\link{decon_epoch_regression}}.
#' @param table The table to extract.
#' @return The requested table with its available operator attributes.
#' @export
epoch_regression_table <- function(fit, table = c("panel", "coefficients")) {
  table <- match.arg(table)
  tab <- fit[[table]]
  if (!is.data.frame(tab)) stop("The fit does not contain a ", table, " table.")
  fields <- c("lag_error_cov", "lag_error_cor", "lag_resolution")
  if (table == "panel") fields <- c(fields, "unit_error_cor", "shared_error_model", "run_trial_operators")
  for (nm in fields) {
    if (!is.null(fit[[nm]])) attr(tab, nm) <- fit[[nm]]
  }
  if (data.table::is.data.table(tab)) tab <- data.table::setalloccol(tab)
  tab
}
