
#' The file-level strand disposition: what a whole-file operation can settle.
#'
#' @param strand_inference `run$metrics$strand_inference` -- forward / reverse /
#'   mixed / unknown, as `.classify_cells()` computed it.
#' @param cells `run$metrics$cells` -- the four-cell contingency counts.
#' @return A list: `disposition`, `forward_pct`, `reverse_pct`, `n_informative`,
#'   `n_unmatched`.
#' @details The reverse side is deliberately stricter than the file-level call.
#'   `strand_inference` reports `reverse` at or below `1 - threshold` (0.01 by default), but a
#'   complement is correct only at exactly 100%, so a file measuring 99.5% reverse is refused
#'   rather than complemented, because the residue it would corrupt is real. The forward side keeps the threshold, since a forward file needs
#'   no operation at all and there is nothing to get wrong.
#' @keywords internal
#' @noRd
.strand_disposition <- function(strand_inference, cells) {
  total <- cells$total %||% 0L
  out <- list(disposition = "unknown", forward_pct = NA_real_,
              reverse_pct = NA_real_, n_informative = as.integer(total),
              n_unmatched = as.integer(cells$unmatched %||% 0L))
  if (!isTRUE(total > 0L)) return(out)

  n_fwd <- (cells$I %||% 0L) + (cells$II %||% 0L)
  n_rev <- (cells$III %||% 0L) + (cells$IV %||% 0L)
  out$forward_pct <- n_fwd / total
  out$reverse_pct <- n_rev / total

  out$disposition <-
    if (identical(strand_inference, "forward")) {
      "forward"
    } else if (identical(strand_inference, "reverse") && n_fwd == 0L) {
      "complement"
    } else {
      "refuse"
    }
  out
}

#' The warning a refusal carries.
#'
#' @details It names BOTH fractions and the threshold because the first question on
#'   seeing this is whether the file is genuinely mixed or the threshold is wrong for
#'   this source, and neither fraction alone answers it. The unmatched count is
#'   included because a large one means the pair is failing to match the genome at all
#'   -- a wrong build or a bad file, not a strand question.
#' @keywords internal
#' @noRd
.strand_refusal_message <- function(item, d, threshold) {
  sprintf(paste0(
    "[%s] MIXED STRAND: no whole-file operation settles this file's strand, so it runs as measured.\n",
    "  informative markers : %d (non-palindromic single-base pairs matching the genome)\n",
    "  forward             : %.4f\n",
    "  reverse             : %.4f\n",
    "  unmatched           : %d (testable, matched no orientation)\n",
    "  threshold           : %.4f (palindrome_strand_pct_threshold)\n",
    "  A complement is correct only at EXACTLY 100%% reverse; below that it would ",
    "correct one subset and corrupt the other, and a mixed file has no per-indel ",
    "strand resolution path at all. Its palindromes stay unresolved and its reverse-strand ",
    "rows fail the reference check, so the gate removes both. Frequency-based palindrome ",
    "resolution for a mixed-strand file is NOT IMPLEMENTED.\n",
    "  If this source is genuinely uniform, the threshold is wrong for it -- set ",
    "palindrome_strand_pct_threshold. If it is genuinely mixed, it is a chip-derived ",
    "source and the resolution is its own strand mask, upstream of this pipeline."),
    item, d$n_informative, d$forward_pct, d$reverse_pct, d$n_unmatched, threshold)
}

#' Whether every allele on a row is reconcilable with the genome where the row says it is.
#'
#' The GENERAL reference check: do the alleles match the reference sequence exactly
#' where the record places them, each read at its OWN width. Deliberately not written
#' to look for any specific pathology -- a named detector for an unexpected fault is a
#' mechanism nobody maintains -- so it earns its place by catching a malformed record
#' generically.
#'
#' Its power is not uniform, which is a stated limitation of the check. A failure is a sound
#' rejection for every class, so the necessary half holds universally. Sufficiency does not: a
#' pass is sufficient only
#' for a deletion outside a tandem repeat -- it goes blind in homopolymers, where
#' indels concentrate -- and is never sufficient for an insertion or an SNV, whose
#' single-base REF matches the genome wherever it lands. A mis-anchored insertion is
#' structurally invisible to it, 0/10.
#'
#' @param sample_in A collected sample carrying `CHR`, `POS`, `EA_in`, `NEA_in`.
#' @param reference An [open_reference()] handle.
#' @param build The resolved build to read.
#' @return A list: `n_tested`, `n_pass`, `pass_pct`. A row passes when EITHER allele
#'   reads back as the genome at its own width -- which is the pattern test of
#'   SPEC § 2.1, before it is asked WHICH allele is the reference.
#' @keywords internal
#' @noRd
.ref_check_alleles <- function(sample_in, reference, build) {
  out <- list(n_tested = 0L, n_pass = 0L, pass_pct = NA_real_)
  if (is.null(reference) || !build %in% reference_builds(reference)) return(out)
  if (!nrow(sample_in)) return(out)

  chr <- as.character(sample_in$CHR)
  pos <- sample_in$POS
  ea  <- toupper(as.character(sample_in$EA_in))
  nea <- toupper(as.character(sample_in$NEA_in))

  ok <- !is.na(ea) & !is.na(nea) & grepl("^[ACGT]+$", ea) & grepl("^[ACGT]+$", nea)
  if (!any(ok)) return(out)

  g_ea  <- ref_bases(reference, build, chr[ok], pos[ok], width = nchar(ea[ok]))
  g_nea <- ref_bases(reference, build, chr[ok], pos[ok], width = nchar(nea[ok]))

  hit <- (!is.na(g_ea) & g_ea == ea[ok]) | (!is.na(g_nea) & g_nea == nea[ok])
  out$n_tested <- as.integer(sum(ok))
  out$n_pass   <- as.integer(sum(hit, na.rm = TRUE))
  out$pass_pct <- out$n_pass / out$n_tested
  out
}

.CA_MIN_CHECK_N   <- 30L
.CA_MIN_PASS_PCT  <- 0.95

#' `step_if` predicate: does this run need the complement?
#'
#' Reads the disposition `orientation_qc()` already resolved rather than recomputing
#' it, so the stage cannot disagree with the guard that let it run.
#' @keywords internal
#' @noRd
needs_complement <- function(run) {
  identical(run$metrics$strand_disposition %||% "unknown", "complement")
}

#' Stage 8: complement the allele spellings of a wholly reverse-strand file
#'
#' @param run A run state-bag whose `$df` carries `EA_in` / `NEA_in` (and, where the
#'   source declared them, the physical pair `A_in` / `B_in`), and whose
#'   `$metrics$strand_disposition` is `"complement"`.
#' @return `run` with every allele column reverse-complemented at unchanged `POS`,
#'   and `$metrics$complement_applied` / `$metrics$complement_ref_check` recorded.
#' @details All four allele columns move together. Leaving `A_in` and `B_in` behind would be
#'   the silent half of this stage: `order_alleles_for_bcftools()` reads the
#'   physical pair through `route$ref_col` to order what bcftools receives, so a
#'   complemented `EA_in` beside an uncomplemented `A_in` would send the plugin a pair
#'   that matches neither strand.
#'
#'   It is lazy, via `rc_expr()` rather than `rc()`. An R function inside an arrow `mutate()` is
#'   not pushed down: arrow sees an unsupported call and pulls the table into R, and this stage
#'   sits in the middle of the preparation stage's lazy span.
#'
#'   The gate applies after the operation rather than before it. `rc()` inverts a spelling
#'   complement exactly, so a pass means that is what the source did; a failure means something
#'   else happened, most likely that the source also re-anchored, and the file is refused rather
#'   than repaired. Repairing it would require knowing which of the other things it was.
#' @keywords internal
#' @noRd
complement_alleles <- function(run) {
  pars <- run$pars
  item <- pars$gwas_ss_item %||% "<unknown>"

  require_cols(run$df, c("EA_in", "NEA_in"), "complement_alleles")

  present <- tbl_colnames(run$df)
  run$df <- dplyr::mutate(run$df,
                          EA_in  = !!rc_expr(EA_in),
                          NEA_in = !!rc_expr(NEA_in))
  if ("A_in" %in% present) run$df <- dplyr::mutate(run$df, A_in = !!rc_expr(A_in))
  if ("B_in" %in% present) run$df <- dplyr::mutate(run$df, B_in = !!rc_expr(B_in))

  build <- pars$build_used %||% pars$build_stated
  chk   <- .ref_check_alleles(.qc_sample(run$df, pars), run$reference, build)

  if (chk$n_tested >= .CA_MIN_CHECK_N && chk$pass_pct < .CA_MIN_PASS_PCT) {
    stop(sprintf(paste0(
      "[%s] REFUSED: the reverse-strand complement did not recover the genome.\n",
      "  alleles matching the reference after complementing: %d of %d (%.4f)\n",
      "  expected at least %.4f.\n",
      "  `rc()` inverts a spelling complement exactly, so this file did something ",
      "else -- most likely it also re-anchored its positions. It is refused rather ",
      "than repaired, because repairing needs to know WHICH something else.\n",
      "  ⚠️ This check is decisive for deletions and near-blind for insertions and ",
      "SNVs, whose single-base REF matches the genome wherever it lands ",
      "(test_scripts/probes_ref_check_sufficiency/). A pass is weaker evidence than ",
      "a failure."),
      item, chk$n_pass, chk$n_tested, chk$pass_pct, .CA_MIN_PASS_PCT),
      call. = FALSE)
  }

  if (chk$n_tested < .CA_MIN_CHECK_N) {
    warning(sprintf(paste0(
      "[%s] complement_alleles: only %d rows were testable against the reference ",
      "(need %d), so the complement is APPLIED AND UNVERIFIED."),
      item, chk$n_tested, .CA_MIN_CHECK_N), call. = FALSE)
  }

  run$metrics <- utils::modifyList(run$metrics %||% list(), list(
    complement_applied         = TRUE,
    complement_ref_check       = chk,
    strand_inference_measured  = run$metrics$strand_inference,
    forward_pct_measured       = run$metrics$forward_pct,
    strand_inference           = "forward",
    forward_pct                = 1
  ))
  run
}
