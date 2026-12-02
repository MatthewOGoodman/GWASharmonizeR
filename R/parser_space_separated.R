#' Parser: single-space-delimited sumstats
#'
#' For a source declaring `sep = "space"`. It assumes a single space between fields.
#' Variable-width whitespace is not handled: pre-normalise such a source, or extend this parser
#' to collapse runs of whitespace.
#'
#' @param src_path Path to one space-delimited (optionally gzipped) file.
#' @param pars A `GWASharmonizeR` item-pars object.
#' @return A lazy arrow handle (source-native column names).
#' @keywords internal
#' @noRd
parse_space_separated <- function(src_path, pars) {
  open_delim_lazy(src_path, pars, delim = " ")
}
