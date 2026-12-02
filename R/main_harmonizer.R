
subset_chr <- function(run) {
  want <- sub("^chr", "", as.character(run$pars$chr_subset), ignore.case = TRUE)
  run$df <- dplyr::filter(run$df, CHR %in% !!c(want, paste0("chr", want)))
  run
}

has_chr_subset <- function(run) {
  v <- run$pars$chr_subset
  !is.null(v) && length(v) == 1L && !is.na(v) && nzchar(as.character(v))
}

#' The PRE-BCFTOOLS half: everything that can be decided from the source file alone
#'
#' Parsing and file-level inference, and nothing that consults a variant list.
#' Ends at `orientation_qc`, which is the natural seam rather than an invented
#' one: it is the stage that RESOLVES the build, which column is the reference
#' allele, and the reporting strand -- the three facts that decide which
#' alignment route a source takes. Everything before it is parsing; everything
#' after it needs an aligned coordinate.
#'
#' @param run A run state-bag.
#' @return The mutated run. Its row count is taken by the stream that writes it
#'   (`write_bcftools_inputs()`'s `n_input`).
#' @keywords internal
#' @noRd
pipeline_prepare <- function(run) {
  run <- step("load_raw_sumstats")(load_raw_sumstats)(run)
  run <- step("normalize_columns")(normalize_columns)(run)
  run <- step_if("subset_chr", has_chr_subset)(subset_chr)(run)
  run <- step("derive_nea", requires = c("EA_in", "A_in", "B_in"))(derive_nea)(run)
  run <- step("derive_pval", requires = "P")(derive_pval)(run)
  run <- step_if("or_to_beta", has_or_only)(or_to_beta)(run)
  run <- step_metric("orientation_qc")(orientation_qc)(run)
  run <- step_if("complement_alleles", needs_complement)(complement_alleles)(run)

  run
}
