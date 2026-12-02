
#' Prepare one source file for bcftools, and write the spine.
#'
#' @param pars The item's parameters, from [alignment_qc_item()].
#' @param work_dir The unit's work directory; the interchange and the spine are written here.
#' @param fasta The reference FASTAs, as [open_reference()] takes them: a character vector
#'   named by build (`GRCh38 = "<path>"`, and `GRCh37` as well for a GRCh37 source), each
#'   naming a BGZF-compressed FASTA with its `.fai` and `.gzi` beside it. `NULL` skips the
#'   sequence checks, which are what resolve the build and the reference allele, so a source
#'   whose build is not stated cannot be placed without one. A caller holding a DIRECTORY of
#'   FASTAs rather than their paths resolves it at the call site -- which file in a directory
#'   is the right one is the caller's convention, not this package's.
#' @param item_id The stem the interchange and the spine are named by.
#' @param chr_subset A chromosome restriction for a scoped test run, as normalise_chr_subset()
#'   gives it; `"ALL"` for none.
#' @param checkpoint A progress hook: a function of `(stage, n = NA)` that this stage calls at
#'   named milestones. `stage` is a single string, `n` is the row count at that point or NA
#'   where there is none, and the return value is ignored. The default does nothing. It is for a
#'   progress line or a resource trace: a genome-wide source takes tens of minutes and otherwise
#'   prints nothing.
#'
#'   The milestone names are informational. Log `stage` rather than branching on it, since a name
#'   may be added or renamed without notice; expect a call at each of this stage's boundaries, and
#'   accept any string. The stage does not guard the hook: an error thrown inside it aborts the
#'   run, and it must not modify anything the stage is reading.
#' @return A list: `tsv`, `colmap`, `plan` (the interchange), `spine` (its path), `route`, `n`,
#'   `pars`, `run`, `build_used`, `colA`.
#' @seealso [alignment_qc_item()] for the `pars`, [post_bcftools()] for the stage that reads
#'   bcftools' output back.
#' @export
pre_bcftools <- function(pars, work_dir, fasta, item_id, chr_subset = "ALL",
                         checkpoint = function(stage, n = NA) invisible(NULL)) {
  pars$use_manifest_build_stated_to_override_build_found <- FALSE
  pars$output_format <- "ldsc"
  if (!identical(chr_subset, "ALL")) pars$chr_subset <- chr_subset

  paths <- make_paths(pars, out_dir = work_dir, output_basename = item_id)
  run <- make_run(pars, paths, metrics = list())
  run$backbone  <- NULL
  run$reference <- open_reference(fasta)

  run <- pipeline_prepare(run)
  run <- .frq_on_effect_allele(run)
  if (is.null(run$pars$col_se)) {
    run <- derive_se(run)
    checkpoint("se_derived")
  }
  run <- compute_neff(run)
  checkpoint("prepared")

  ci <- write_bcftools_inputs(run, work_dir)
  run$metrics$n_input <- ci$n_input
  run$metrics$ref_col <- ci$route$ref_col %||% NA_character_
  if (!is.null(ci$se_pvalue_zero)) run$metrics$se_pvalue_zero <- ci$se_pvalue_zero
  if (!is.null(ci$se_pvalue_floored)) run$metrics$se_pvalue_floored <- ci$se_pvalue_floored
  checkpoint("interchange_written", ci$n_input)

  list(tsv = ci$tsv, colmap = ci$colmap, plan = ci$plan, spine = ci$spine,
       route = ci$route, n = ci$n_input, pars = pars, run = run,
       build_used = run$metrics$build_used, colA = run$metrics$colA_inference_used)
}

#' The source's frequency, as the effect allele's.
#'
#' `af_allele` names the column whose allele the published frequency describes, and defaults to
#' the effect-allele column, in which case nothing changes. Where it names one of the physical
#' pair instead, the frequency is the effect allele's where that column holds the effect allele,
#' its complement where the other column does, and NA where the effect allele is neither (the
#' row `derive_nea` flags `input_allele_mismatch`). Applied once, before the interchange, so
#' `FRQ_sent` and everything downstream of it is relative to the effect allele.
#'
#' @param run A run state-bag after `pipeline_prepare()`, lazy or in memory.
#' @return `run`, with `FRQ_in` rewritten where needed and `metrics$af_basis` recording which
#'   column the published frequency described.
#' @keywords internal
#' @noRd
.frq_on_effect_allele <- function(run) {
  p <- run$pars
  if (is.null(p$col_af)) return(run)
  if (is.null(p$af_allele) || isTRUE(p$af_is_ea)) {
    run$metrics$af_basis <- "effect_allele"
    return(run)
  }
  run$df <- if (identical(p$af_allele, p$col_a)) {
    dplyr::mutate(run$df, FRQ_in = dplyr::case_when(EA_in == A_in ~ FRQ_in,
                                                    EA_in == B_in ~ 1 - FRQ_in,
                                                    TRUE ~ NA_real_))
  } else if (identical(p$af_allele, p$col_b)) {
    dplyr::mutate(run$df, FRQ_in = dplyr::case_when(EA_in == B_in ~ FRQ_in,
                                                    EA_in == A_in ~ 1 - FRQ_in,
                                                    TRUE ~ NA_real_))
  } else {
    stop(sprintf("af_allele '%s' names neither col_A ('%s') nor col_B ('%s') nor col_EA ('%s')",
                 p$af_allele, p$col_a %||% "", p$col_b %||% "", p$col_ea %||% ""), call. = FALSE)
  }
  run$metrics$af_basis <- paste0("complemented_from_", p$af_allele)
  run
}

#' The columns [post_bcftools()] rejoins, and nothing else.
#'
#' These are exactly the quantities that do NOT cross the interchange: nothing transforms
#' them, and VCF would round-trip every one through single precision. Carrying them here
#' instead is what keeps `SE` and `P` at the width the source published.
#'
#' It SELECTS; it resolves nothing. Every sample-size column is whatever compute_neff
#' produced, per variant or filled from the cohort figures, and this function's only job
#' is to carry that across the process boundary bcftools imposes.
#' @keywords internal
.SPINE_COLS <- c("source_row", "SE", "P", "N", "N_CASE", "N_CTRL", "N_EFF", "INFO",
                 "BETA_sigfig",
                 "or_missing", "or_nonpositive",
                 "neff_from_cohort", "af_published", "EA_in", "NEA_in", "MAC",
                 "input_allele_mismatch",
                 "CHR_in", "POS_in", "strand_inference", "strand_forward_pct",
                 "file_ref_available",
                 "A1_sent", "A2_sent", "BETA_sent", "FRQ_sent", "prepare_swap")

.SPINE_REQUIRED <- c("source_row", "CHR_in", "POS_in", "EA_in", "NEA_in")

#' Refuse a spine whose required columns carry no data.
#'
#' @param n Rows written to the spine.
#' @param nonna Named non-missing counts of `.SPINE_REQUIRED`, summed over the blocks.
#' @return `invisible(NULL)`; stops when a required column is wholly NA.
#' @details An empty spine is not this function's error. `write_bcftools_inputs()` already
#'   refuses a source with no rows, so reporting emptiness here would name the wrong fault.
#' @keywords internal
.assert_spine_counts <- function(n, nonna) {
  stopifnot(setequal(names(nonna), .SPINE_REQUIRED))
  if (!n) return(invisible(NULL))
  empty <- .SPINE_REQUIRED[nonna[.SPINE_REQUIRED] == 0]
  if (length(empty)) {
    stop(sprintf(paste0(
      "pre_bcftools: the spine carries no data in %s -- %d row(s), every value NA.\n",
      "  `project_spine()` takes each `_in` column from the prepared frame under its own\n",
      "  spelling and falls back to a typed NA when neither name is present. A wholly NA\n",
      "  column means that fallback fired, so the source\'s value never crossed the\n",
      "  bcftools boundary and nothing downstream can recover it."),
      paste(sQuote(empty), collapse = ", "), n), call. = FALSE)
  }
  invisible(NULL)
}

.ensure_cols <- function(q, nms, na) {
  miss <- setdiff(nms, names(q))
  if (!length(miss)) return(q)
  dplyr::mutate(q, !!!stats::setNames(rep(list(na), length(miss)), miss))
}

.take_in_col <- function(q, want, fallback, na) {
  if (want %in% names(q)) return(q)
  if (fallback %in% names(q)) {
    return(do.call(dplyr::rename, c(list(q), stats::setNames(list(fallback), want))))
  }
  dplyr::mutate(q, !!!stats::setNames(list(na), want))
}

project_spine <- function(q, pars, metrics, ride) {
  q <- .ensure_cols(q, c("SE", "P", "N", "N_CASE", "N_CTRL", "N_EFF", "INFO", "MAC"),
                    NA_real_)
  q <- .ensure_cols(q, c("EA_in", "NEA_in"), NA_character_)
  q <- .ensure_cols(q, "neff_from_cohort", NA)
  q <- .ensure_cols(q, "input_allele_mismatch", NA)
  q <- .ensure_cols(q, c("or_missing", "or_nonpositive"), NA)

  q <- .take_in_col(q, "CHR_in", "CHR", NA_character_)
  q <- .take_in_col(q, "POS_in", "POS", NA_real_)

  if (!"BETA_sigfig" %in% tbl_colnames(q)) q <- dplyr::mutate(q, BETA_sigfig = NA_integer_)
  q <- dplyr::mutate(q,
    af_published       = !!(!is.null(pars$col_af)),
    strand_inference   = !!(metrics$strand_inference %||% NA_character_),
    strand_forward_pct = !!(metrics$forward_pct %||% NA_real_),
    file_ref_available = !!(!is.na(metrics$ref_col %||% NA_character_)))

  dplyr::select(q, dplyr::all_of(c(.SPINE_COLS, ride)))
}

#' The registry's `drop_cols` declaration as a character vector (`+`-joined; empty when unset).
#' @keywords internal
.split_drop_cols <- function(x) {
  if (is.null(x) || all(is.na(x))) return(character(0))
  v <- trimws(strsplit(as.character(x)[1L], "+", fixed = TRUE)[[1L]])
  v[nzchar(v)]
}

#' Source columns the registry does not map, and which therefore ride along.
#'
#' @details The registry's `drop_cols` leaves out the unmapped columns it names, each of
#'   which must be in the source header.
#'
#'   A name already carried under a canonical spelling is excluded: it is the same
#'   quantity, and emitting it twice invites a reader to treat the raw copy as independent.
#'   A ride-along whose name collides with one the pipeline computes was already dropped by
#'   `normalize_columns()`, per SPEC s9.4 -- the computed column owns the canonical name
#'   because that is the answer a consumer reads.
#' @keywords internal
.ride_along_names <- function(df, pars) {
  src <- Sys.glob(file.path(pars$src_dir, pars$file_glob))[1L]
  if (is.na(src) || !nzchar(src) || !file.exists(src)) return(character(0))

  sep  <- if (!is.null(pars$sep) && nzchar(as.character(pars$sep)[1L])) as.character(pars$sep)[1L] else "\t"
  sep  <- switch(sep, tab = "\t", space = " ", comma = ",", sep)
  skip <- suppressWarnings(as.integer(pars$n_skip)[1L]); if (!length(skip) || is.na(skip)) skip <- 0L

  con <- if (grepl("[.]gz$", src)) gzfile(src, "rt") else file(src, "rt")
  on.exit(close(con), add = TRUE)
  hdr <- readLines(con, n = skip + 1L, warn = FALSE)
  if (!length(hdr)) return(character(0))
  raw <- trimws(strsplit(hdr[length(hdr)], sep, fixed = TRUE)[[1L]])

  mapped <- unlist(pars[grep("^col_", names(pars))], use.names = FALSE)
  mapped <- as.character(mapped[!is.na(mapped) & nzchar(mapped)])
  cand   <- setdiff(raw[nzchar(raw)], mapped)

  drop <- .split_drop_cols(pars$drop_cols)
  if (length(drop)) {
    absent <- setdiff(drop, raw)
    if (length(absent)) {
      stop(sprintf(paste0("[%s] drop_cols names column(s) the source header lacks: %s. ",
                          "Header: %s"),
                   pars$gwas_ss_item %||% basename(src), paste(absent, collapse = ", "),
                   paste(raw, collapse = ", ")), call. = FALSE)
    }
    cand <- setdiff(cand, drop)
  }
  intersect(cand, setdiff(names(df), names(.SPINE_CANONICAL)))
}

.SPINE_CANONICAL <- stats::setNames(
  as.list(rep(TRUE, 17L)),
  c("source_row", "SE", "P", "N", "N_CASE", "N_CTRL", "N_EFF", "INFO",
    "neff_from_cohort", "af_published", "EA_in", "NEA_in", "CHR_in", "POS_in",
    "MAC", "strand_inference", "strand_forward_pct"))

