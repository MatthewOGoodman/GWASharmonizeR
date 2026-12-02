
.INDEL_AF_COLUMNS <- c(AFR = "AF_afr", AMR = "AF_amr", EAS = "AF_eas", EUR = "AF_nfe",
                       SAS = "AF_sas", CMB = "AF", META = "AF")

#' The catalogue column carrying the allele frequency for an ancestry.
#'
#' @param ancestry One pipeline ancestry code (`AFR`, `AMR`, `EAS`, `EUR`, `SAS`, `CMB`, `META`).
#' @return The gnomAD column name, e.g. `"AF_nfe"` for `EUR`.
#' @keywords internal
#' @noRd
indel_af_column <- function(ancestry) {
  a <- toupper(as.character(ancestry))
  if (length(a) != 1L || is.na(a) || !a %in% names(.INDEL_AF_COLUMNS)) {
    stop(sprintf("indel_af_column: ancestry '%s' names no catalogue group; one of %s",
                 if (length(a)) a else "<none>",
                 paste(names(.INDEL_AF_COLUMNS), collapse = ", ")), call. = FALSE)
  }
  unname(.INDEL_AF_COLUMNS[[a]])
}

#' The catalogue column carrying the allele number for an ancestry.
#'
#' @inheritParams indel_af_column
#' @return The gnomAD column name, e.g. `"AN_nfe"` for `EUR`.
#' @keywords internal
#' @noRd
indel_an_column <- function(ancestry) sub("^AF", "AN", indel_af_column(ancestry))

#' The catalogue's frequency under each ordering, for a set of indel keys on one chromosome.
#'
#' @param keys A data frame of `POS`, `EA`, `NEA` -- the variant as currently named (`NEA` the
#'   reference, `EA` the alternate), one chromosome. Duplicates and NA keys are dropped.
#' @param af The catalogue for that chromosome: an arrow Dataset or Table, or a data frame,
#'   carrying `POS`, `REF`, `ALT` and the columns `af_col` and `an_col`, keyed `(POS, REF, ALT)`
#'   in the same normalisation as the keys, filtered by the caller to the records it accepts
#'   (PASS). The gnomAD asset's `gnomad.chr<N>/` directory is one such.
#' @param af_col The frequency column to read, from `indel_af_column()`.
#' @param an_col The allele-number column to read, from `indel_an_column()`.
#' @return A data frame of `POS`, `EA`, `NEA`, `af_named`, `af_reverse`, `an_named`,
#'   `an_reverse`, `nrec_named`, `nrec_reverse`: the catalogue's frequency and allele number of
#'   the ALT under the named ordering `(REF = NEA, ALT = EA)` and under the reverse ordering
#'   `(REF = EA, ALT = NEA)`, and the number of distinct (frequency, allele number) pairs among
#'   that ordering's records: 0 where it has none (frequency NA), 1 where it has one, 2 or more
#'   where differing records SHARE the key -- then the frequency and allele number are NA, and
#'   the count is what keeps a shared reading from looking absent. Identical duplicate records
#'   are one record. One row per distinct key that matched either ordering.
#' @details The keys are the build side. `af %>% inner_join(keys)` holds the keys resident and
#'   streams the catalogue through them, so a chromosome of gnomAD costs the scan and never the
#'   memory -- the arrangement `reference_reader()` uses for its held chromosome.
#'   `POS` is compared as an integer, the catalogue's own type.
#' @keywords internal
#' @noRd
indel_af_lookup <- function(keys, af, af_col, an_col) {
  require_cols(keys, c("POS", "EA", "NEA"), "indel_af_lookup(keys)")
  require_cols(af, c("POS", "REF", "ALT", af_col, an_col), "indel_af_lookup(af)")

  empty <- data.frame(POS = integer(0), EA = character(0), NEA = character(0),
                      af_named = numeric(0), af_reverse = numeric(0),
                      an_named = numeric(0), an_reverse = numeric(0),
                      nrec_named = integer(0), nrec_reverse = integer(0),
                      stringsAsFactors = FALSE)
  k <- data.frame(POS = as.integer(keys$POS), EA = as.character(keys$EA),
                  NEA = as.character(keys$NEA), stringsAsFactors = FALSE)
  k <- unique(k[!is.na(k$POS) & !is.na(k$EA) & !is.na(k$NEA), , drop = FALSE])
  if (!nrow(k)) return(empty)

  probe <- rbind(
    data.frame(POS = k$POS, REF = k$NEA, ALT = k$EA,  .reading = "named",
               stringsAsFactors = FALSE),
    data.frame(POS = k$POS, REF = k$EA,  ALT = k$NEA, .reading = "reverse",
               stringsAsFactors = FALSE))
  probe <- unique(probe)

  if (is.data.frame(af)) af <- arrow::arrow_table(af)
  cat <- do.call(dplyr::rename, c(list(af), stats::setNames(list(af_col, an_col), c(".af", ".an"))))
  cat <- dplyr::select(cat, POS, REF, ALT, .af, .an)
  hits <- cat |>
    dplyr::inner_join(arrow::arrow_table(probe), by = c("POS", "REF", "ALT")) |>
    dplyr::collect()
  hits <- as.data.frame(hits, stringsAsFactors = FALSE)
  if (!nrow(hits)) return(empty)
  hits <- unique(hits[, c("POS", "REF", "ALT", ".reading", ".af", ".an")])
  key  <- paste(hits$POS, hits$REF, hits$ALT, hits$.reading, sep = "\t")
  hits$nrec <- as.integer(stats::ave(seq_along(key), key, FUN = length))
  hits$.af[hits$nrec > 1L] <- NA
  hits$.an[hits$nrec > 1L] <- NA
  hits <- hits[!duplicated(key), , drop = FALSE]

  named <- hits[hits$.reading == "named", , drop = FALSE]
  rev   <- hits[hits$.reading == "reverse", , drop = FALSE]
  named <- data.frame(POS = named$POS, EA = named$ALT, NEA = named$REF,
                      af_named = as.numeric(named$.af), an_named = as.numeric(named$.an),
                      nrec_named = named$nrec, stringsAsFactors = FALSE)
  rev   <- data.frame(POS = rev$POS, EA = rev$REF, NEA = rev$ALT,
                      af_reverse = as.numeric(rev$.af), an_reverse = as.numeric(rev$.an),
                      nrec_reverse = rev$nrec, stringsAsFactors = FALSE)
  out <- merge(named, rev, by = c("POS", "EA", "NEA"), all = TRUE)
  out$nrec_named[is.na(out$nrec_named)] <- 0L
  out$nrec_reverse[is.na(out$nrec_reverse)] <- 0L
  out[, c("POS", "EA", "NEA", "af_named", "af_reverse", "an_named", "an_reverse",
          "nrec_named", "nrec_reverse")]
}

.NEGATION_DEFAULTS <- list(
  M1 = list(gap = 0.10),
  M2 = list(ratio = 10, below = 0.01, min_count = 10),
  M3 = list(alpha = 1e-6, below = 0.01))

.check_reading_args <- function(f, af, an, who) {
  if (!is.numeric(f) || !is.numeric(af) || !is.numeric(an) ||
      length(af) != length(f) || length(an) != length(f)) {
    stop(sprintf("%s: f, af and an must be numeric vectors of one length", who), call. = FALSE)
  }
}

#' M1: negate a reading whose predicted frequency differs from the catalogue's by more than `gap`.
#'
#' @param f The reading's predicted frequency of its event (from the source).
#' @param af,an The catalogue's frequency and allele number for that event.
#' @param gap The largest absolute difference that does not negate.
#' @return Logical: TRUE negated, FALSE consistent, NA where `f` or `af` is NA.
#' @keywords internal
#' @noRd
negate_af_difference <- function(f, af, an, gap = 0.10) {
  .check_reading_args(f, af, an, "negate_af_difference")
  stopifnot(is.numeric(gap), length(gap) == 1L, is.finite(gap), gap > 0)
  abs(f - af) > gap
}

#' M2: negate a reading whose frequency differs from the catalogue's by more than `ratio`-fold
#' where one of the two is rare and the catalogue is deep enough to see the difference.
#'
#' @inheritParams negate_af_difference
#' @param ratio The fold difference above which the reading is negated.
#' @param below The test applies where the smaller of `f` and `af` is below this.
#' @param min_count The larger frequency must predict at least this many alleles among `an`.
#' @return Logical as for `negate_af_difference()`. Both frequencies zero is FALSE.
#' @keywords internal
#' @noRd
negate_af_ratio <- function(f, af, an, ratio = 10, below = 0.01, min_count = 10) {
  .check_reading_args(f, af, an, "negate_af_ratio")
  stopifnot(is.numeric(ratio), length(ratio) == 1L, ratio > 1,
            is.numeric(below), length(below) == 1L, below > 0,
            is.numeric(min_count), length(min_count) == 1L, min_count >= 0)
  lo <- pmin(f, af)
  hi <- pmax(f, af)
  out <- lo < below & hi > ratio * lo & an * hi >= min_count
  out[!is.na(hi) & hi == 0] <- FALSE
  out
}

#' M3: negate a reading whose predicted frequency the catalogue's allele count rejects under a
#' binomial model.
#'
#' @inheritParams negate_af_difference
#' @param alpha The two-sided p-value below which the reading is negated.
#' @param below The test applies where the larger of `f` and `af` is below this; `Inf` for all.
#' @param ac The catalogue's allele count; derived as `round(af * an)` when NULL.
#' @return Logical as for `negate_af_difference()`.
#' @keywords internal
#' @noRd
negate_binomial <- function(f, af, an, alpha = 1e-6, below = 0.01, ac = NULL) {
  .check_reading_args(f, af, an, "negate_binomial")
  stopifnot(is.numeric(alpha), length(alpha) == 1L, alpha > 0, alpha < 1,
            is.numeric(below), length(below) == 1L, below > 0)
  if (any(f < 0 | f > 1, na.rm = TRUE)) {
    stop("negate_binomial: f must lie in [0, 1]", call. = FALSE)
  }
  n <- round(an)
  k <- if (is.null(ac)) round(af * an) else round(ac)
  p <- pmin(1, 2 * pmin(stats::pbinom(k, n, f),
                        stats::pbinom(k - 1, n, f, lower.tail = FALSE)))
  pmax(f, af) < below & p < alpha
}

M1 <- negate_af_difference
M2 <- negate_af_ratio
M3 <- negate_binomial

#' Run negation methods in sequence over a set of readings.
#'
#' @inheritParams negate_af_difference
#' @param methods Method names, applied in this order: any of `"M1"`, `"M2"`, `"M3"`. The
#'   default leaves out M3, which on the ambiguous-indel dumps negated the true reading far more
#'   often than the wrong one and removed no errors that M2 had not.
#' @param params A list keyed by method name, each a list of that method's arguments; a method
#'   absent from it takes `.NEGATION_DEFAULTS`, and a named argument overrides only itself.
#' @return Character, one per reading: the first method that negated it, NA where none did.
#' @keywords internal
#' @noRd
negate_reading <- function(f, af, an, methods = c("M1", "M2"), params = list()) {
  .check_reading_args(f, af, an, "negate_reading")
  fns <- list(M1 = M1, M2 = M2, M3 = M3)
  bad <- setdiff(c(methods, names(params)), names(fns))
  if (length(bad)) {
    stop(sprintf("negate_reading: unknown method(s) %s; one of %s",
                 paste(bad, collapse = ", "), paste(names(fns), collapse = ", ")), call. = FALSE)
  }
  by <- rep(NA_character_, length(f))
  for (m in methods) {
    live <- is.na(by)
    if (!any(live)) break
    args <- utils::modifyList(.NEGATION_DEFAULTS[[m]], params[[m]] %||% list())
    hit <- do.call(fns[[m]], c(list(f = f[live], af = af[live], an = an[live]), args))
    by[live][hit %in% TRUE] <- m
  }
  by
}

#' Decide each ambiguous indel's ordering and exchange the pair where the reverse event won.
#'
#' @param q A data frame or arrow query carrying, per row: `input_indel_ambiguous` (bcftools'
#'   IFFY verdict; NA where the row has no bcftools counterpart), `file_ref_available` (tier 0,
#'   a file-level constant), `strand_inference` (the file's measured strand), `frq_alt` (the
#'   source's frequency of the CURRENT alternate `EA`, NA where the source published none),
#'   `af_named` / `af_reverse` and `an_named` / `an_reverse` (from `indel_af_lookup()`, NA where
#'   the catalogue has no record or was not consulted), and the pair `EA` / `NEA`. Optionally
#'   `nrec_named` / `nrec_reverse`, the record counts `indel_af_lookup()` returns; absent, a
#'   reading with a frequency counts as one record and one without as none, so a caller that
#'   has no counts sees no shared readings.
#' @param methods The negation methods, applied in this order: `"M1"`, `"M2"`, or both. M3 needs
#'   a binomial tail, which an arrow query cannot compute, and is refused here.
#' @param params Method arguments keyed by method name, as for `negate_reading()`.
#' @return `q` gaining `af_available` (the catalogue decided: TRUE / FALSE; NA where there is
#'   no bcftools row), `freq_swap` (the reverse event won, so the pair was exchanged),
#'   `af_dist_named` / `af_dist_reverse` (|predicted - catalogue| for each listed reading, NA
#'   where the test did not run) and `af_negated_named` / `af_negated_reverse` (the first
#'   method that negated the reading, NA where none did or the test did not run), `af_shared`
#'   (an eligible row with a SHARED reading, left unresolved for it; NA where there is no
#'   bcftools row); `EA` and `NEA` exchanged where `freq_swap`. No rows removed.
#' @details The decision, in order:
#'   * not eligible (not ambiguous, or tier 0 resolves it, or the strand is not forward):
#'     nothing changes, `af_available` FALSE;
#'   * either reading SHARED (differing catalogue records carry its key): unresolved. The
#'     catalogue holds that event, so it cannot be read as absent, and it gives no value to
#'     test, so it cannot be a candidate or be negated;
#'   * a frequency is published: exactly one candidate (listed and not negated) -> that reading;
#'     both or neither -> unresolved;
#'   * no frequency: exactly one ordering registered above zero -> that ordering; both or none
#'     -> unresolved.
#'   An exchange here is a term of the orientation ledger (`freq_swap`), so the caller composes
#'   it into `orientation_flipped` and delivers BETA and FRQ under the total; the parity check
#'   against bcftools' own values must NOT include it, since bcftools applied no such exchange.
#' @keywords internal
#' @noRd
indel_resolve <- function(q, methods = c("M1", "M2"), params = list()) {
  require_cols(q, c("input_indel_ambiguous", "file_ref_available", "strand_inference",
                    "frq_alt", "af_named", "af_reverse", "an_named", "an_reverse",
                    "EA", "NEA"), "indel_resolve")
  if ("M3" %in% c(methods, names(params))) {
    stop("indel_resolve: M3 needs a binomial tail, which an arrow query cannot compute; ",
         "use negate_reading() on collected rows", call. = FALSE)
  }
  bad <- setdiff(c(methods, names(params)), c("M1", "M2"))
  if (length(bad)) {
    stop(sprintf("indel_resolve: unknown method(s) %s; one of M1, M2",
                 paste(bad, collapse = ", ")), call. = FALSE)
  }
  args <- lapply(stats::setNames(nm = c("M1", "M2")), function(m)
    utils::modifyList(.NEGATION_DEFAULTS[[m]], params[[m]] %||% list()))
  do.call(negate_af_difference, c(list(numeric(0), numeric(0), numeric(0)), args$M1))
  do.call(negate_af_ratio,      c(list(numeric(0), numeric(0), numeric(0)), args$M2))
  gap <- args$M1$gap
  ratio <- args$M2$ratio; below <- args$M2$below; min_count <- args$M2$min_count

  has_nrec <- c("nrec_named", "nrec_reverse") %in% names(q)
  if (sum(has_nrec) == 1L) {
    stop("indel_resolve: give both nrec_named and nrec_reverse, or neither", call. = FALSE)
  }
  q <- if (all(has_nrec)) {
    dplyr::mutate(q, .nr_n = dplyr::coalesce(nrec_named, 0), .nr_r = dplyr::coalesce(nrec_reverse, 0))
  } else {
    dplyr::mutate(q, .nr_n = dplyr::if_else(is.na(af_named), 0, 1),
                     .nr_r = dplyr::if_else(is.na(af_reverse), 0, 1))
  }

  q <- dplyr::mutate(q,
    .shared   = .nr_n > 1 | .nr_r > 1,
    .eligible = dplyr::coalesce(input_indel_ambiguous, FALSE) &
                !dplyr::coalesce(file_ref_available, FALSE) &
                dplyr::coalesce(strand_inference == "forward", FALSE),
    .has_frq  = !is.na(frq_alt),
    .test     = .eligible & .has_frq,
    .list_n   = !is.na(af_named)   & dplyr::coalesce(an_named > 0, FALSE),
    .list_r   = !is.na(af_reverse) & dplyr::coalesce(an_reverse > 0, FALSE),
    .f_n      = frq_alt,
    .f_r      = 1 - frq_alt)

  q <- dplyr::mutate(q,
    .m1_n = abs(.f_n - af_named)   > !!gap,
    .m1_r = abs(.f_r - af_reverse) > !!gap,
    .lo_n = dplyr::if_else(.f_n < af_named,   .f_n, af_named),
    .hi_n = dplyr::if_else(.f_n < af_named,   af_named, .f_n),
    .lo_r = dplyr::if_else(.f_r < af_reverse, .f_r, af_reverse),
    .hi_r = dplyr::if_else(.f_r < af_reverse, af_reverse, .f_r))
  q <- dplyr::mutate(q,
    .m2_n = .lo_n < !!below & .hi_n > !!ratio * .lo_n & an_named   * .hi_n >= !!min_count,
    .m2_r = .lo_r < !!below & .hi_r > !!ratio * .lo_r & an_reverse * .hi_r >= !!min_count)

  q <- dplyr::mutate(q, af_negated_named = NA_character_, af_negated_reverse = NA_character_)
  for (m in rev(methods)) {
    q <- switch(m,
      M1 = dplyr::mutate(q,
        af_negated_named   = dplyr::if_else(dplyr::coalesce(.m1_n, FALSE), "M1", af_negated_named),
        af_negated_reverse = dplyr::if_else(dplyr::coalesce(.m1_r, FALSE), "M1", af_negated_reverse)),
      M2 = dplyr::mutate(q,
        af_negated_named   = dplyr::if_else(dplyr::coalesce(.m2_n, FALSE), "M2", af_negated_named),
        af_negated_reverse = dplyr::if_else(dplyr::coalesce(.m2_r, FALSE), "M2", af_negated_reverse)))
  }
  q <- dplyr::mutate(q,
    af_negated_named   = dplyr::if_else(.test & .list_n, af_negated_named,   NA_character_),
    af_negated_reverse = dplyr::if_else(.test & .list_r, af_negated_reverse, NA_character_),
    af_dist_named      = dplyr::if_else(.test & .list_n, abs(.f_n - af_named),   NA_real_),
    af_dist_reverse    = dplyr::if_else(.test & .list_r, abs(.f_r - af_reverse), NA_real_),
    .cand_n = .list_n & is.na(af_negated_named),
    .cand_r = .list_r & is.na(af_negated_reverse),
    .reg_n  = dplyr::coalesce(af_named   > 0, FALSE),
    .reg_r  = dplyr::coalesce(af_reverse > 0, FALSE))

  q <- dplyr::mutate(q,
    .decision = dplyr::case_when(
      !.eligible                     ~ "none",
      .shared                        ~ "unresolved",
      .has_frq & .cand_n & !.cand_r  ~ "named",
      .has_frq & .cand_r & !.cand_n  ~ "reverse",
      .has_frq                       ~ "unresolved",
      .reg_n & !.reg_r               ~ "named",
      .reg_r & !.reg_n               ~ "reverse",
      TRUE                           ~ "unresolved"))

  q <- dplyr::mutate(q,
    af_available = dplyr::case_when(
      is.na(input_indel_ambiguous) ~ NA,
      .eligible                    ~ .decision != "unresolved",
      TRUE                         ~ FALSE),
    freq_swap = dplyr::case_when(
      is.na(input_indel_ambiguous) ~ NA,
      TRUE                         ~ .decision == "reverse"),
    af_shared = dplyr::case_when(
      is.na(input_indel_ambiguous) ~ NA,
      TRUE                         ~ .eligible & .shared))

  q <- dplyr::mutate(q,
    .ea  = dplyr::if_else(dplyr::coalesce(freq_swap, FALSE), NEA, EA),
    .nea = dplyr::if_else(dplyr::coalesce(freq_swap, FALSE), EA, NEA))
  q <- dplyr::mutate(q, EA = .ea, NEA = .nea)

  dplyr::select(q, -dplyr::any_of(c(".eligible", ".has_frq", ".test", ".list_n", ".list_r",
                                    ".f_n", ".f_r", ".m1_n", ".m1_r", ".lo_n", ".hi_n",
                                    ".lo_r", ".hi_r", ".m2_n", ".m2_r", ".cand_n", ".cand_r",
                                    ".reg_n", ".reg_r", ".decision", ".ea", ".nea",
                                    ".nr_n", ".nr_r", ".shared")))
}
