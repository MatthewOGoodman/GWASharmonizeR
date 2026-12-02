#' Stage 4a: derive the non-effect allele -- flag, do not drop
#'
#' `NEA_in` is whichever member of the source's ordered pair (`A_in`, `B_in`) is
#' not the effect allele. This runs for EVERY source: a source that points
#' `col_EA` at one member of its own pair and one that carries a separate
#' effect-allele column describe the same shape, so both reach here with the
#' pair plus `EA_in` and both leave with `NEA_in`.
#'
#' Rows whose `EA_in` matches neither member get `NEA_in = NA` and are
#' **flagged** `input_allele_mismatch = TRUE` rather than dropped here -- the
#' package labels and never removes, so the emitted file plus its category and
#' attribute columns is the allowed-variant definition under any downstream
#' filter.
#'
#' The selection is SYMMETRIC in the pair -- it takes whichever is not `EA_in` --
#' which is why transposing `col_A` and `col_B` yields an identical `NEA_in`,
#' and why MVP's transposed `ref`/`alt` declaration is inert rather than a live
#' defect.
#'
#' @param run A run state-bag exposing `$df` with `EA_in`, `A_in`, `B_in`.
#' @return `run` with `$df` gaining `NEA_in` + `input_allele_mismatch`, and
#'   losing `A_in / B_in`. No rows removed.
#' @keywords internal
#' @noRd
derive_nea <- function(run) {
  df <- run$df
  require_cols(df, c("EA_in", "A_in", "B_in"), "derive_nea")

  df <- dplyr::mutate(
    df,
    NEA_in = dplyr::case_when(
      EA_in == A_in ~ B_in,
      EA_in == B_in ~ A_in,
      TRUE ~ NA_character_
    ),
    input_allele_mismatch = !(EA_in == A_in | EA_in == B_in)
  )
  run$df <- df
  run
}
