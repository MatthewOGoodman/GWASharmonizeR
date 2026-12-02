
#' Derive the orientation ledger for one stratum.
#'
#' @param ea_in,nea_in The source's own allele pair, as declared.
#' @param src_ref_alt `INFO/SRC_REF_ALT` from `+liftover --write-src`: the
#'   allele pair as it entered the lift, i.e. AFTER `+munge`. `NULL` where no
#'   lift ran.
#' @param lift_swap,lift_flip_strand `INFO/SWAP` / `INFO/FLIP`, as logicals. `NULL`
#'   where no lift ran.
#' @param freq_swap The palindrome and ambiguous-indel resolution, TRUE where
#'   it concluded the effect sits on the other allele. `NULL` where none ran.
#' @param prepare_swap The exchange applied before bcftools ran, TRUE where the effect was
#'   negated onto the alternate allele before bcftools saw it. `NULL` where the
#'   preparation performed none.
#' @param munge_reference `"fai"` or `"genome"` -- which reference `+munge` was
#'   given. It decides whether an unrecorded exchange was possible, so a
#'   `NULL` (unknown) resolves to NA rather than to FALSE.
#' @param n Row count, needed only when every term is `NULL`.
#' @return A data frame of `prepare_swap`, `munge_swap`, `lift_swap`,
#'   `freq_swap`, `lift_flip_strand` and `orientation_flipped`.
#' @details A `NULL` term and an `NA` element mean different things. `NULL` means the stage did
#'   not run and contributed no exchange, which is a FALSE contribution. `NA` means the stage ran
#'   and its answer is unknown, which must propagate into the parity rather than count as zero.
#'   `xor()` already propagates NA, so only the `NULL` case needs handling.
#' @export
orientation_ledger <- function(ea_in, nea_in, src_ref_alt = NULL,
                               lift_swap = NULL, lift_flip_strand = NULL,
                               freq_swap = NULL, prepare_swap = NULL,
                               munge_reference = NULL,
                               n = length(ea_in)) {
  false_n <- rep(FALSE, n)

  munge_swap <- if (!is.null(src_ref_alt)) {
    .munge_swap_from_src(src_ref_alt, ea_in, nea_in)
  } else if (identical(munge_reference, "fai")) {
    false_n
  } else {
    rep(NA, n)
  }

  lift_swap <- if (is.null(lift_swap)) false_n else as.logical(lift_swap)
  lift_flip_strand <- if (is.null(lift_flip_strand)) false_n else as.logical(lift_flip_strand)
  freq_swap <- if (is.null(freq_swap)) false_n else as.logical(freq_swap)
  prepare_swap <- if (is.null(prepare_swap)) false_n else as.logical(prepare_swap)

  flipped <- xor(xor(xor(prepare_swap, munge_swap), lift_swap), freq_swap)

  data.frame(prepare_swap        = prepare_swap,
             munge_swap          = munge_swap,
             lift_swap           = lift_swap,
             freq_swap           = freq_swap,
             lift_flip_strand    = lift_flip_strand,
             orientation_flipped = flipped,
             stringsAsFactors    = FALSE)
}

.munge_swap_from_src <- function(src_ref_alt, ea_in, nea_in) {
  parts <- strsplit(as.character(src_ref_alt), ",", fixed = TRUE)
  pre_ref <- vapply(parts, function(p) if (length(p) >= 1L) p[[1L]] else NA_character_, character(1))
  pre_alt <- vapply(parts, function(p) if (length(p) >= 2L) p[[2L]] else NA_character_, character(1))

  ea  <- toupper(as.character(ea_in))
  nea <- toupper(as.character(nea_in))
  pre_ref <- toupper(pre_ref)
  pre_alt <- toupper(pre_alt)

  ifelse(pre_ref == nea & pre_alt == ea, FALSE,
         ifelse(pre_ref == ea & pre_alt == nea, TRUE, NA))
}

#' Apply the ledger: invert BETA and FRQ where the parity is odd.
#'
#' @param beta,frq The values as the source reported them.
#' @param orientation_flipped From `orientation_ledger()`.
#' @return A list of the corrected `beta` and `frq`.
#' @details `NA` parity leaves both values untouched rather than guessing. An unknown
#'   orientation is not a coin toss: a wrongly inverted effect is worse than an absent one,
#'   because it survives every downstream check.
#' @keywords internal
apply_orientation <- function(beta, frq = NULL, orientation_flipped) {
  f <- orientation_flipped %in% TRUE
  beta_out <- beta
  beta_out[f] <- -beta[f]
  frq_out <- frq
  if (!is.null(frq)) frq_out[f] <- 1 - frq[f]
  list(beta = beta_out, frq = frq_out)
}

.PARITY_TOL <- 1e-6

#' Check the emitted effect against the parity prediction.
#'
#' @param beta_source,beta_final Source and emitted effect estimates.
#' @param orientation_flipped From `orientation_ledger()`.
#' @param tol The tolerance; see `.PARITY_TOL`. It is absolute for an effect of magnitude up to
#'   1 and relative above, `tol * max(|predicted|, 1)`.
#' @param rel_tol An extra, purely relative allowance (`rel_tol * |predicted|`), for an effect
#'   returned as rounded text; it never raises the absolute floor `tol` sets for small effects.
#' @return A list of `n_checked`, `n_agree`, `n_excluded_zero`, `n_excluded_unknown`,
#'   `n_below_floor`, `max_abs_diff`, `which_disagree` (the indices of the disagreeing rows, so a
#'   caller can ask which variants they are) and `agree`, an input-aligned per-row verdict. A
#'   count alone cannot distinguish machine-precision artefacts from one effect pointing the
#'   wrong way.
#' @details A zero effect is excluded. Negating zero leaves no trace, so such a row agrees with
#'   both predictions and would score as a match whether or not the ledger is right; counting
#'   such rows inflates agreement with no sign that it has done so.
#' @keywords internal
parity_check <- function(beta_source, beta_final, orientation_flipped,
                         tol = .PARITY_TOL, rel_tol = 0) {
  keep <- !is.na(beta_source) & !is.na(beta_final) &
          !is.na(orientation_flipped) & beta_source != 0
  pred <- ifelse(orientation_flipped %in% TRUE, -beta_source, beta_source)
  d    <- abs(beta_final - pred)
  lim  <- pmax(tol * pmax(abs(pred), 1), rel_tol * abs(pred))
  ok   <- keep & (d <= lim)

  below <- keep & (abs(beta_source) < tol / 2)

  list(n_checked          = sum(keep),
       n_agree            = sum(ok),
       n_excluded_zero    = sum(!is.na(beta_source) & beta_source == 0),
       n_excluded_unknown = sum(!is.na(beta_source) & !is.na(beta_final) &
                                  is.na(orientation_flipped)),
       n_below_floor      = sum(below),
       max_abs_diff       = if (any(keep)) max(d[keep]) else NA_real_,
       which_disagree     = which(keep & !ok),
       agree              = ifelse(keep, d <= lim, NA))
}
