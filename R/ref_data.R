
#' Resolve all I/O paths for one harmonization run
#'
#' Pure path-resolution: no file is opened. Globs are expanded via [Sys.glob()].
#' The caller is responsible for supplying glob patterns / file lists that
#' match the chosen backbone (per ARCHITECTURE.md decision #14, nothing about
#' TOPMed F9b is hard-coded -- a different backbone simply provides different
#' globs).
#'
#' @param pars A `GWASharmonizeR_item_pars`.
#' @param out_dir Destination directory for the harmonized output. The
#'   `.tsv.gz` lands at exactly `<out_dir>/<output_basename>.tsv.gz`
#'   (the package imposes no subdirectory of its own).
#' @param output_basename Caller-supplied output basename (no extension). The
#'   project's phenotype/stratum naming convention lives in the caller, not here.
#'   When `NULL` (standalone/ad-hoc use), a generic stem is derived from the
#'   input filename.
#' @param src Optional explicit input file path. If `NULL`, resolved as
#'   `file.path(pars$src_dir, pars$file_glob)` after glob expansion -- when the
#'   glob matches multiple files the resolution is ambiguous and an error is
#'   raised (per-stratum items normally resolve to exactly one file).
#' @param af_panel_path Optional per-ancestry AF reference path for Stage 7
#'   Tier-1 palindrome handling (deferred to a later chunk; `NULL` is fine for
#'   v1).
#' @param sidecar_dir Directory for the `.qc.jsonl` / `.pars.json` /
#'   `.metrics.json` sidecars. Defaults to `out_dir`, which keeps standalone use
#'   self-contained. A pipeline that files evidence separately from artifacts
#'   passes its own directory -- the package imposes no layout here either.
#' @return A named list: `src`, `out_dir`, `out_path`, `sidecar_dir`,
#'   `af_panel_path`.
#' @keywords internal
#' @noRd
make_paths <- function(pars, out_dir,
                       src = NULL, af_panel_path = NULL, output_basename = NULL,
                       sidecar_dir = NULL) {
  checkmate::assert_string(out_dir)
  if (!is.null(sidecar_dir)) checkmate::assert_string(sidecar_dir)

  src <- src %||% .resolve_src(pars)
  checkmate::assert_file_exists(src, access = "r")

  basename_out <- output_basename %||%
    tools::file_path_sans_ext(tools::file_path_sans_ext(basename(src)))
  out_path <- file.path(out_dir, paste0(basename_out, ".tsv.gz"))

  list(
    src           = src,
    out_dir       = out_dir,
    out_path      = out_path,
    sidecar_dir   = sidecar_dir %||% out_dir,
    af_panel_path = af_panel_path
  )
}

.resolve_src <- function(pars) {
  pattern <- file.path(pars$src_dir, pars$file_glob)
  hits <- Sys.glob(pattern)
  if (length(hits) == 0L) {
    stop(sprintf("[%s] no source file matched: %s", pars$gwas_ss_item, pattern),
         call. = FALSE)
  }
  if (length(hits) > 1L) {
    stop(sprintf("[%s] source glob matches multiple files (%d): %s",
                 pars$gwas_ss_item, length(hits),
                 paste(hits, collapse = ", ")),
         call. = FALSE)
  }
  hits
}
