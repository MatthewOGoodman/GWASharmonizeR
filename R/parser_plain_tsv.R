#' Parser: plain tab/comma-delimited sumstats (`.txt.gz`, `.gz`, `.tbl.gz`)
#'
#' For a tab- or comma-delimited source. The delimiter is taken from `pars$sep` through
#' `sep_to_delim()`, so a `.txt.gz` declared as `sep = "comma"` reads correctly too. A
#' space-delimited source is routed to `parse_space_separated()` by `get_parser()` before
#' reaching this parser.
#'
#' @param src_path Path to one delimited (optionally gzipped) file.
#' @param pars A `GWASharmonizeR` item-pars object.
#' @return A lazy arrow handle (source-native column names).
#' @keywords internal
#' @noRd
parse_plain_tsv <- function(src_path, pars) {
  open_delim_lazy(src_path, pars)
}
