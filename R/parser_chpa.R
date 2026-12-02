#' Parser: dbGaP `.chpa` per-chromosome analysis files
#'
#' Reserved for the Sofer 2023 dbGaP FTP path (per-chromosome `.chpa` files
#' inside `release/dbGaP/pha<NNN>.v1.p1/`). These carry a `#`-prefixed metadata
#' preamble (line count declared via `pars$n_skip`) ahead of a
#' delimited body whose separator is recorded in `pars$sep`.
#'
#' This parser is unverified against real `.chpa` files. It delegates to the shared delimited
#' opener; add `.chpa`-specific handling here once a fixture is available.
#'
#' @param src_path Path to one `.chpa` file.
#' @param pars A `GWASharmonizeR` item-pars object.
#' @return A lazy arrow handle (source-native column names).
#' @keywords internal
#' @noRd
parse_chpa <- function(src_path, pars) {
  open_delim_lazy(src_path, pars)
}
