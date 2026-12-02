#' Does this run carry an odds ratio but no BETA? (step_if gate)
#'
#' @param run A run state-bag exposing `$df`.
#' @return `TRUE` when `OR_in` is present and `BETA_in` is absent.
#' @keywords internal
#' @noRd
has_or_only <- function(run) {
  cols <- tbl_colnames(run$df)
  ("OR_in" %in% cols) && !("BETA_in" %in% cols)
}

#' Stage 4d: convert odds ratio to BETA on the log scale -- flag, do not drop
#'
#' For binary-trait sources reporting an odds ratio (e.g. MVP PheWAS), set
#' `BETA_in = log(OR_in)` so downstream effect-size handling is uniform across
#' binary and continuous sources. Non-positive / `NA` odds ratios (the bipolar
#' "OR column actually holds log-OR" encoding) are **flagged** and left
#' with `BETA_in = NA` -- never dropped. The package labels; a separate gate
#' filters, using the emitted category and attribute columns.
#'
#' Two independent facts, not one: `or_missing` (no value at all) and
#' `or_nonpositive` (a value that cannot be a ratio). They are recorded
#' separately because an attribute carries a fact and never a decision -- the
#' precedence that collapses them into one reported category lives in
#' `assemble_output()`'s `case_when`. `or_nonpositive` is deliberately `NA`
#' where `OR_in` is `NA`: the comparison is undefined there, and `NA` is the
#' honest value. The disjunction still resolves, since `TRUE | NA` is `TRUE`.
#'
#' Gated by the orchestrator with `step_if("or_to_beta", has_or_only)`.
#'
#' @param run A run state-bag exposing `$df` with `OR_in`.
#' @return `run` with `$df` gaining `BETA_in` + `or_missing` + `or_nonpositive`.
#'   No rows removed.
#' @keywords internal
#' @noRd
or_to_beta <- function(run) {
  df <- run$df
  require_cols(df, "OR_in", "or_to_beta")

  df <- dplyr::mutate(
    df,
    or_missing     = is.na(OR_in),
    or_nonpositive = OR_in <= 0,
    BETA_in = log(dplyr::if_else(!is.na(OR_in) & OR_in > 0, OR_in, NA_real_))
  )

  run$df <- df
  run
}
