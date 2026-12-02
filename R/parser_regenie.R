#' Parser: REGENIE step-2 output (`.regenie`, `.regenie.gz`)
#'
#' REGENIE step-2 output is natively single-space delimited with a one-line header, optionally
#' preceded by `##`-prefixed provenance lines, which `pars$n_skip` skips.
#'
#' The delimiter is taken from `pars$sep` rather than hardcoded, because a source may have been
#' re-delimited after REGENIE wrote it. Honouring `pars$sep` keeps this parser correct whether
#' the file is native single-space or has been converted to tab.
#'
#' @param src_path Path to one REGENIE (optionally gzipped) file.
#' @param pars A `GWASharmonizeR` item-pars object.
#' @return A lazy arrow handle (source-native column names).
#' @keywords internal
#' @noRd
parse_regenie <- function(src_path, pars) {
  open_delim_lazy(src_path, pars)
}
