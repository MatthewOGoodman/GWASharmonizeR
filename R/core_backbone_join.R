
#' Resolve build-specific backbone column names
#'
#' The `b37` arm is dormant and deliberately retained. It is unreachable whenever
#' sources are lifted to the canonical build before they arrive here, which is
#' the shipped configuration: every source then resolves to the `b38` prefix and
#' the branch never fires. It is kept because it is one of four parts of a single
#' revivable route -- the backbone build's optional annotation stage populates
#' the non-canonical columns, this branch names them, and `wgsa` in
#' `validate_liftover_method()`'s vocabulary declares it. Reviving any one of
#' them alone yields a backbone annotated where it cannot be read, or read where
#' it is not annotated.
#'
#' Keys come from the resolved build `pars$build_used` (Stage 0b's `build_found`
#' override of `build_stated`), falling back to `pars$build_stated`.
#'
#' @param pars A `GWASharmonizeR_item_pars`.
#' @return A named list: `chr_col`, `pos_col`, `bb_ref_col`, `bb_alt_col` (backbone
#'   column names for the resolved build). The allele pair carries the `bb_` prefix
#'   because `route$ref_col` names an INPUT column, not a backbone one.
#' @keywords internal
#' @noRd
backbone_join_keys <- function(pars) {
  build <- pars$build_used %||% pars$build_stated
  prefix <- switch(build,
    GRCh37 = "b37",
    GRCh38 = "b38",
    stop(sprintf("backbone_join_keys: unsupported build='%s'", build),
         call. = FALSE)
  )
  list(
    chr_col    = paste0(prefix, "_chromosome"),
    pos_col    = paste0(prefix, "_position"),
    bb_ref_col = paste0(prefix, "_reference"),
    bb_alt_col = paste0(prefix, "_alternate")
  )
}
