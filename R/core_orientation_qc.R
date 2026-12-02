
.QC_SAMPLE_N          <- 20000L
.QC_POS_LO            <- 10000000L
.QC_POS_HI            <- 35000000L
.QC_WINDOW_MIN_N      <- 10000L

.QC_COLA_REF_MIN  <- 0.99
.QC_COLA_DEAD_LO  <- 0.95
.QC_COLA_MNRMJR_LO <- 0.70
.QC_COLA_PAIR_MIN <- 0.90
.QC_COLA_MIN_N    <- 1000L
.QC_MIN_SAMPLE_N      <- 1000L
.QC_NULL_PAIR_RATE    <- 0.5
.QC_BUILD_ALPHA       <- 1e-6
.QC_BUILD_MIN_MARGIN  <- 0.20
.QC_MIN_FRQ_N         <- 100L

#' Stage 0b: pre-flight build / orientation QC
#'
#' Populates `run$metrics` with build / strand / EA-position / FRQ-convention
#' inferences drawn from a sample of the input, tested against the reference
#' sequence for each candidate build. Does NOT mutate `run$df`.
#'
#' Build resolution: the empirically-inferred `build_found` OVERRIDES the
#' manifest's `pars$build_stated` by default when the two disagree (confident
#' call only) -- the pipeline then matches on `build_found`. A loud `warning()`
#' is emitted and `metrics$build_mismatch_warning = TRUE`. Set
#' `pars$use_manifest_build_stated_to_override_build_found = TRUE` to keep the
#' manifest build instead. The resolved build is published on
#' `run$pars$build_used` (read downstream via
#' `pars$build_used %||% pars$build_stated`); `pars$build_stated` is left
#' untouched. `metrics` records `build_found` / `build_stated` / `build_used` /
#' `build_override_applied`.
#'
#' When no reference is configured the stage cannot verify anything. It then
#' warns and leaves `build_used` at the manifest claim -- absence of evidence is
#' reported, never treated as agreement.
#'
#' @param run A run state-bag with `$df` (lazy arrow handle carrying CHR / POS
#'   / EA_in / NEA_in, optionally FRQ_in) and optionally `$reference` (from
#'   [open_reference()]). Takes NO backbone: every inference here reads the
#'   reference sequence, which has a base at every position, rather than a
#'   variant list, where absence and wrong-build are indistinguishable.
#' @return `run` with `$metrics` set and `$pars$build_used` published.
#' @keywords internal
#' @noRd
orientation_qc <- function(run) {
  pars       <- run$pars
  threshold <- pars$palindrome_strand_pct_threshold %||% 0.99
  item      <- pars$gwas_ss_item %||% "<unknown>"

  require_cols(run$df, c("CHR", "POS", "EA_in", "NEA_in"), "orientation_qc")

  sample_in <- .qc_sample(run$df, pars)
  n_sample_input <- nrow(sample_in)

  if (n_sample_input == 0L) {
    warning(sprintf(
      "[%s] orientation QC: no input variants sampled; build NOT verified, keeping build_stated ('%s').",
      item, pars$build_stated), call. = FALSE)
    run$pars$build_used <- pars$build_stated
    run$metrics <- utils::modifyList(
      run$metrics %||% list(),
      .orientation_qc_empty("empty QC sample", pars$build_stated))
    return(run)
  }

  bi <- .infer_build_reference(sample_in, run$reference)
  build_found <- bi$build_found
  if (!is.null(bi$note)) {
    warning(sprintf("[%s] orientation QC: %s build NOT verified, keeping build_stated ('%s').",
                    item, bi$note, pars$build_stated), call. = FALSE)
  }

  build_stated <- pars$build_stated
  use_manifest <- isTRUE(pars$use_manifest_build_stated_to_override_build_found)

  build_mismatch_warning <- FALSE
  build_override_applied <- FALSE
  build_used <- build_stated
  if (build_found %in% c("GRCh37", "GRCh38") && build_found != build_stated) {
    build_mismatch_warning <- TRUE
    if (use_manifest) {
      warning(sprintf(
        paste0("[%s] build found ('%s') does not match build stated ('%s'); ",
               "use_manifest_build_stated_to_override_build_found = TRUE, so ",
               "keeping the manifest build_stated ('%s') for the backbone match."),
        item, build_found, build_stated, build_stated), call. = FALSE)
    } else {
      warning(sprintf(
        paste0("[%s] build found ('%s') does not match build stated ('%s'): ",
               "switching builds to '%s'. If you really want to interpret the ",
               "input build as build_stated ('%s'), set ",
               "use_manifest_build_stated_to_override_build_found = TRUE."),
        item, build_found, build_stated, build_found, build_stated), call. = FALSE)
      build_used <- build_found
      build_override_applied <- TRUE
    }
  }
  run$pars$build_used <- build_used

  cells <- .compute_cells_ref(sample_in, run$reference, build_used)
  cls   <- .classify_cells(cells, threshold)

  aud <- .qc_audit_counts(sample_in)

  af_diag <- .af_convention(sample_in)

  ci <- .infer_colA(sample_in, run$reference, build_used)
  if (ci$colA_inference %in% c("MNR", "MJR")) {
    warning(sprintf(
      paste0("[%s] colA_inference = %s: the reference base is one of the two ",
             "allele columns in %.1f%% of %d tested variants, but neither column ",
             "owns it -- the pair is coded (minor, major). No file-level ",
             "reference column exists, and none is invented. Alignment is ",
             "unaffected: it resolves orientation per variant."),
      item, ci$colA_inference, 100 * (ci$colA_a_pct + ci$colA_b_pct),
      ci$colA_n_tested), call. = FALSE)
  }

  ea <- .ea_stated(pars)
  eac <- .check_ea_convention(pars)
  if (isFALSE(eac$ea_agrees)) {
    warning(sprintf(
      paste0("[%s] col_A / col_B name the %s convention, whose effect allele is ",
             "'%s', but col_EA declares '%s'. REPORTED, NOT CORRECTED. If the ",
             "declaration is wrong every effect direction in this file is ",
             "inverted, silently -- verify it before harmonizing."),
      item, eac$ea_signature, eac$ea_expected, pars$col_ea), call. = FALSE)
  }
  if (!ea$ea_verified) {
    warning(sprintf(
      paste0("[%s] ea_verified = no: the source does not state which allele its ",
             "effect estimate refers to, so col_EA = '%s' is an ASSUMPTION. If ",
             "it is wrong every effect direction is inverted. Settle it by ",
             "direction concordance against a GWAS of known convention."),
      item, pars$col_ea %||% "<none>"), call. = FALSE)
  }

  disp <- .strand_disposition(cls$strand_inference, cells)
  if (identical(disp$disposition, "refuse")) {
    warning(.strand_refusal_message(item, disp, threshold), call. = FALSE)
  }

  run$metrics <- utils::modifyList(run$metrics %||% list(), list(
    colA_inference         = ci$colA_inference,
    colA_inference_used    = ci$colA_inference,
    colA_pct               = ci$colA_pct,
    colA_evidence          = list(a_pct = ci$colA_a_pct, b_pct = ci$colA_b_pct,
                                  n_tested = ci$colA_n_tested),
    ea_stated              = ea$ea_stated,
    ea_column              = ea$ea_column,
    ea_verified            = ea$ea_verified,
    ea_signature           = eac$ea_signature,
    ea_expected            = eac$ea_expected,
    ea_agrees              = eac$ea_agrees,
    build_found            = build_found,
    build_stated           = build_stated,
    build_used             = build_used,
    build_override_applied = build_override_applied,
    build_mismatch_warning = build_mismatch_warning,
    build_evidence         = bi$evidence,
    cells                  = cells,
    strand_inference       = cls$strand_inference,
    forward_pct            = cls$forward_pct,
    ea_side_inference      = cls$ea_side_inference,
    ea_on_alt_pct          = cls$ea_on_alt_pct,
    dominant_cell          = cls$dominant_cell,
    strand_disposition     = disp$disposition,
    af_inference           = af_diag$af_inference,
    af_allele              = pars$af_allele %||% NA_character_,
    af_diagnostics         = af_diag$diagnostics,
    n_sample = list(
      input                    = as.integer(n_sample_input),
      nonpalindromic           = as.integer(cells$total + cells$unmatched),
      palindromic              = as.integer(cells$palindromic),
      n_indels                 = as.integer(aud$n_indels),
      qc_chromosome            = aud$qc_chromosome
    )
  ))
  run
}

.rc_vec <- function(allele) {
  out <- rep(NA_character_, length(allele))
  out[allele == "A"] <- "T"
  out[allele == "T"] <- "A"
  out[allele == "C"] <- "G"
  out[allele == "G"] <- "C"
  out
}

.is_palindromic_pair <- function(a, b) {
  ((a == "A" & b == "T") | (a == "T" & b == "A") |
   (a == "C" & b == "G") | (a == "G" & b == "C"))
}

.qc_window <- function(pars) {
  chr <- pars$qc_sample_chr %||% NULL
  if (is.null(chr) || is.na(chr) || !nzchar(as.character(chr))) return(NULL)
  list(chr = as.character(chr),
       lo  = suppressWarnings(as.numeric(pars$qc_sample_pos_lo %||% NA_real_)),
       hi  = suppressWarnings(as.numeric(pars$qc_sample_pos_hi %||% NA_real_)))
}

.qc_sample <- function(df, pars) {
  keep <- c("CHR", "POS", "EA_in", "NEA_in", "FRQ_in", "A_in", "B_in", "P")
  n_max <- as.integer(pars$qc_sample_n %||% .QC_SAMPLE_N)
  w <- .qc_window(pars)

  if (is.null(w)) {
    lo <- as.numeric(pars$qc_sample_pos_lo %||% .QC_POS_LO)
    hi <- as.numeric(pars$qc_sample_pos_hi %||% .QC_POS_HI)
    first <- df |> dplyr::select(CHR) |> utils::head(1L) |> dplyr::collect()
    if (nrow(first) == 0L) return(first)
    chr1 <- c("1", "chr1")
    on_chr1 <- function() dplyr::filter(df, CHR %in% !!chr1)
    sub <- if (as.character(first$CHR) %in% chr1) on_chr1() else {
      probe <- on_chr1() |> dplyr::select(CHR) |> utils::head(1L) |> dplyr::collect()
      if (nrow(probe)) on_chr1() else dplyr::filter(df, CHR == !!as.character(first$CHR))
    }
    sub <- dplyr::select(sub, dplyr::any_of(keep))
    out <- sub |>
      dplyr::filter(POS >= !!lo, POS <= !!hi) |>
      utils::head(n_max) |>
      dplyr::collect()
    if (nrow(out) < .QC_WINDOW_MIN_N) out <- sub |> utils::head(n_max) |> dplyr::collect()
  } else {
    q <- dplyr::filter(df, CHR == !!w$chr)
    if (!is.na(w$lo)) q <- dplyr::filter(q, POS >= !!w$lo)
    if (!is.na(w$hi)) q <- dplyr::filter(q, POS <= !!w$hi)
    out <- q |>
      dplyr::select(dplyr::any_of(keep)) |>
      utils::head(n_max) |>
      dplyr::collect()
  }
  out
}

.qc_testable <- function(sample_in) {
  ea  <- toupper(as.character(sample_in$EA_in))
  nea <- toupper(as.character(sample_in$NEA_in))
  ok  <- !is.na(ea) & !is.na(nea) & nchar(ea) == 1L & nchar(nea) == 1L &
         ea %in% c("A", "C", "G", "T") & nea %in% c("A", "C", "G", "T") &
         !.is_palindromic_pair(ea, nea)
  list(idx = which(ok), ea = ea, nea = nea)
}

.infer_build_reference <- function(sample_in, reference) {
  builds <- reference_builds(reference)
  empty  <- list(build_found = "unknown", evidence = list(), note = NULL)

  if (!length(builds)) {
    return(modifyList(empty, list(note = "no reference sequence configured;")))
  }
  t <- .qc_testable(sample_in)
  if (!length(t$idx)) {
    return(modifyList(empty, list(note = "no testable variant sampled;")))
  }
  if (length(t$idx) < .QC_MIN_SAMPLE_N) {
    warning(sprintf(paste0("build inference: %d testable variants sampled, fewer than %d; ",
                           "the call is made and is guarded only by its binomial test."),
                    length(t$idx), .QC_MIN_SAMPLE_N), call. = FALSE)
  }

  chr <- as.character(sample_in$CHR)[t$idx]
  pos <- sample_in$POS[t$idx]
  ea  <- t$ea[t$idx]
  nea <- t$nea[t$idx]

  rc_ea  <- .rc_vec(ea)
  rc_nea <- .rc_vec(nea)

  evidence <- lapply(builds, function(b) {
    rb <- ref_bases(reference, b, chr, pos, width = 1L)
    ok <- !is.na(rb)
    n  <- sum(ok)
    k_fwd <- sum(rb[ok] == ea[ok]    | rb[ok] == nea[ok])
    k_rev <- sum(rb[ok] == rc_ea[ok] | rb[ok] == rc_nea[ok])
    k <- max(k_fwd, k_rev)
    p <- if (n > 0L) {
      stats::binom.test(k, n, p = .QC_NULL_PAIR_RATE, alternative = "greater")$p.value
    } else NA_real_
    list(build = b, n = as.integer(n),
         n_pair_match = as.integer(k),
         forward_rate = if (n > 0L) k_fwd / n else NA_real_,
         reverse_rate = if (n > 0L) k_rev / n else NA_real_,
         pair_rate    = if (n > 0L) k / n else NA_real_,
         p_value      = p)
  })
  names(evidence) <- builds

  rates <- vapply(evidence, function(e) e$pair_rate %||% NA_real_, numeric(1))
  if (all(is.na(rates))) {
    return(modifyList(empty, list(evidence = evidence,
      note = "no sampled position fell inside any configured reference contig;")))
  }

  win_i  <- which.max(replace(rates, is.na(rates), -Inf))
  winner <- evidence[[win_i]]
  runner <- if (length(rates) > 1L) max(rates[-win_i], na.rm = TRUE) else NA_real_

  significant <- !is.na(winner$p_value) && winner$p_value < .QC_BUILD_ALPHA
  separated   <- is.na(runner) || (winner$pair_rate - runner) >= .QC_BUILD_MIN_MARGIN

  if (significant && separated) {
    list(build_found = winner$build, evidence = evidence, note = NULL)
  } else {
    list(build_found = "ambiguous", evidence = evidence,
         note = sprintf(paste0("no candidate build separated (best '%s' rate %.3f, ",
                               "runner-up %s, p = %.3g);"),
                        winner$build, winner$pair_rate,
                        if (is.na(runner)) "none" else sprintf("%.3f", runner),
                        winner$p_value))
  }
}

.compute_cells_ref <- function(sample_in, reference, build) {
  zero <- list(I = 0L, II = 0L, III = 0L, IV = 0L,
               total = 0L, unmatched = 0L, palindromic = 0L,
               f_I = NA_real_, f_II = NA_real_, f_III = NA_real_, f_IV = NA_real_)
  if (nrow(sample_in) == 0L) return(zero)

  ea_all  <- toupper(as.character(sample_in$EA_in))
  nea_all <- toupper(as.character(sample_in$NEA_in))
  pal <- .is_palindromic_pair(ea_all, nea_all)
  zero$palindromic <- sum(pal, na.rm = TRUE)

  if (is.null(reference) || is.null(reference[[build]])) return(zero)

  t <- .qc_testable(sample_in)
  if (!length(t$idx)) return(zero)

  rb <- ref_bases(reference, build, as.character(sample_in$CHR)[t$idx],
                  sample_in$POS[t$idx], width = 1L)
  ea  <- t$ea[t$idx]
  nea <- t$nea[t$idx]
  rc_ea  <- .rc_vec(ea)
  rc_nea <- .rc_vec(nea)

  n_I   <- sum(rb == nea,    na.rm = TRUE)
  n_II  <- sum(rb == ea,     na.rm = TRUE)
  n_III <- sum(rb == rc_nea, na.rm = TRUE)
  n_IV  <- sum(rb == rc_ea,  na.rm = TRUE)
  n_total <- n_I + n_II + n_III + n_IV

  list(
    I = as.integer(n_I), II = as.integer(n_II),
    III = as.integer(n_III), IV = as.integer(n_IV),
    total       = as.integer(n_total),
    unmatched   = as.integer(length(t$idx) - n_total),
    palindromic = as.integer(zero$palindromic),
    f_I   = if (n_total > 0L) n_I   / n_total else NA_real_,
    f_II  = if (n_total > 0L) n_II  / n_total else NA_real_,
    f_III = if (n_total > 0L) n_III / n_total else NA_real_,
    f_IV  = if (n_total > 0L) n_IV  / n_total else NA_real_
  )
}

.infer_colA <- function(sample_in, reference, build) {
  out <- list(colA_inference = "other", colA_pct = NA_real_,
              colA_a_pct = NA_real_, colA_b_pct = NA_real_,
              colA_n_tested = 0L)

  if (is.null(reference) || !build %in% reference_builds(reference)) return(out)
  if (!all(c("A_in", "B_in", "CHR", "POS") %in% names(sample_in))) return(out)

  a <- toupper(as.character(sample_in[["A_in"]]))
  b <- toupper(as.character(sample_in[["B_in"]]))
  ok <- !is.na(a) & !is.na(b) & nchar(a) == 1L & nchar(b) == 1L &
        a %in% c("A", "C", "G", "T") & b %in% c("A", "C", "G", "T") & a != b
  idx <- which(ok)
  if (!length(idx)) return(out)

  refb <- ref_bases(reference, build, as.character(sample_in$CHR[idx]),
                    sample_in$POS[idx], width = 1L)
  usable <- !is.na(refb)
  if (!any(usable)) return(out)
  if (sum(usable) < .QC_COLA_MIN_N) {
    warning(sprintf(paste0("reference-column inference: %d testable variants, fewer than %d; ",
                           "the call is made, and a major-allele column can read as the reference."),
                    sum(usable), .QC_COLA_MIN_N), call. = FALSE)
  }

  pa <- mean(refb[usable] == a[idx][usable])
  pb <- mean(refb[usable] == b[idx][usable])
  out$colA_a_pct    <- pa
  out$colA_b_pct    <- pb
  out$colA_n_tested <- as.integer(sum(usable))

  dom      <- max(pa, pb)
  a_leads  <- pa >= pb
  out$colA_pct <- dom

  if ((pa + pb) < .QC_COLA_PAIR_MIN) {
    out$colA_inference <- "other"
    out$colA_pct       <- pa + pb
  } else if (dom >= .QC_COLA_REF_MIN) {
    out$colA_inference <- if (a_leads) "REF" else "ALT"
  } else if (dom >= .QC_COLA_DEAD_LO) {
    out$colA_inference <- "other"
  } else if (dom >= .QC_COLA_MNRMJR_LO) {
    out$colA_inference <- if (a_leads) "MJR" else "MNR"
  } else {
    out$colA_inference <- "other"
  }
  out
}

.ea_stated <- function(pars) {
  ea <- pars$col_ea
  which_col <-
    if (is.null(ea))                      "unknown"
    else if (identical(ea, pars$col_a))    "col_A"
    else if (identical(ea, pars$col_b))    "col_B"
    else                                  "col_EA"
  list(ea_stated = which_col,
       ea_column = ea %||% NA_character_,
       ea_verified = isTRUE(pars$ea_verified))
}

.EA_CONVENTION_SIGNATURES <- list(
  list(a = "allele0",       b = "allele1",      ea = "b", family = "REGENIE / BOLT-LMM"),
  list(a = "ref",           b = "alt",          ea = "b", family = "VCF-derived"),
  list(a = "a1",            b = "a2",           ea = "a", family = "PLINK / LDSC munge"),
  list(a = "allele1",       b = "allele2",      ea = "a", family = "METAL"),
  list(a = "effect_allele", b = "other_allele", ea = "a", family = "GWAS Catalog")
)

.check_ea_convention <- function(pars) {
  out <- list(ea_signature = NA_character_, ea_expected = NA_character_,
              ea_agrees = NA)
  a <- tolower(pars$col_a %||% "")
  b <- tolower(pars$col_b %||% "")
  ea <- pars$col_ea
  if (!nzchar(a) || !nzchar(b) || is.null(ea)) return(out)

  hit <- Filter(function(s) identical(s$a, a) && identical(s$b, b),
                .EA_CONVENTION_SIGNATURES)
  if (!length(hit)) return(out)
  sig <- hit[[1]]

  expected <- if (identical(sig$ea, "a")) pars$col_a else pars$col_b
  out$ea_signature <- sig$family
  out$ea_expected  <- expected
  out$ea_agrees <- identical(ea, expected) || !ea %in% c(pars$col_a, pars$col_b)
  out
}

.qc_audit_counts <- function(sample_in) {
  n_indels <- sum(nchar(sample_in$EA_in) > 1L | nchar(sample_in$NEA_in) > 1L,
                  na.rm = TRUE)
  qc_chr <- if (nrow(sample_in)) as.character(sample_in$CHR)[1] else NA_character_
  list(n_indels = n_indels, qc_chromosome = qc_chr)
}

.classify_cells <- function(cells, threshold) {
  if (cells$total == 0L) {
    return(list(
      strand_inference  = "unknown", forward_pct   = NA_real_,
      ea_side_inference = "unknown", ea_on_alt_pct = NA_real_,
      dominant_cell     = "mixed"
    ))
  }
  forward_pct   <- (cells$I + cells$II) / cells$total
  ea_on_alt_pct <- (cells$I + cells$III) / cells$total

  strand_inference <-
    if (forward_pct >= threshold)        "forward"
    else if (forward_pct <= (1 - threshold)) "reverse"
    else                                 "mixed"

  ea_side_inference <-
    if (ea_on_alt_pct >= threshold)        "ALT_side"
    else if (ea_on_alt_pct <= (1 - threshold)) "REF_side"
    else                                  "per_variant"

  fractions <- c(I = cells$f_I, II = cells$f_II,
                 III = cells$f_III, IV = cells$f_IV)
  dominant_cell <- if (max(fractions, na.rm = TRUE) >= threshold) {
    names(fractions)[which.max(fractions)]
  } else {
    "mixed"
  }

  list(strand_inference  = strand_inference,  forward_pct = forward_pct,
       ea_side_inference = ea_side_inference, ea_on_alt_pct = ea_on_alt_pct,
       dominant_cell     = dominant_cell)
}

.af_convention <- function(sample_in) {
  empty <- list(
    af_inference = "unknown",
    diagnostics  = list(n_with_frq = 0L, invalid_maf_pct = NA_real_,
                        max_frq = NA_real_, mean_frq = NA_real_,
                        median_frq = NA_real_)
  )
  if (!"FRQ_in" %in% colnames(sample_in)) return(empty)

  frq <- sample_in$FRQ_in
  n_with_frq <- sum(!is.na(frq))
  if (n_with_frq < .QC_MIN_FRQ_N) {
    empty$diagnostics$n_with_frq <- as.integer(n_with_frq)
    return(empty)
  }

  invalid_maf_pct <- mean(frq > 0.5, na.rm = TRUE)
  list(
    af_inference = if (invalid_maf_pct > 0) "allele_specific" else "consistent_with_MAF",
    diagnostics = list(
      n_with_frq      = as.integer(n_with_frq),
      invalid_maf_pct = as.numeric(invalid_maf_pct),
      max_frq         = as.numeric(max(frq, na.rm = TRUE)),
      mean_frq        = as.numeric(mean(frq, na.rm = TRUE)),
      median_frq      = as.numeric(stats::median(frq, na.rm = TRUE))
    )
  )
}

.orientation_qc_empty <- function(reason, build_stated = NA_character_) {
  list(
    colA_inference         = "other",
    colA_pct               = NA_real_,
    colA_evidence          = list(a_pct = NA_real_, b_pct = NA_real_,
                                  n_tested = 0L),
    ea_stated              = "unknown",
    ea_column              = NA_character_,
    ea_verified            = NA,
    ea_signature           = NA_character_,
    ea_expected            = NA_character_,
    ea_agrees              = NA,
    build_found            = "unknown",
    build_stated           = build_stated,
    build_used             = build_stated,
    build_override_applied = FALSE,
    build_mismatch_warning = FALSE,
    build_evidence         = list(),
    cells = list(I = 0L, II = 0L, III = 0L, IV = 0L,
                 total = 0L, unmatched = 0L, palindromic = 0L,
                 f_I = NA_real_, f_II = NA_real_,
                 f_III = NA_real_, f_IV = NA_real_),
    strand_inference  = "unknown", forward_pct   = NA_real_,
    ea_side_inference = "unknown", ea_on_alt_pct = NA_real_,
    dominant_cell     = "mixed",
    af_inference      = "unknown",
    af_allele         = NA_character_,
    af_diagnostics    = list(n_with_frq = 0L, invalid_maf_pct = NA_real_,
                             max_frq = NA_real_, mean_frq = NA_real_,
                             median_frq = NA_real_),
    n_sample = list(input = 0L, nonpalindromic = 0L,
                    palindromic = 0L, n_indels = 0L,
                    qc_chromosome = NA_character_, note = reason)
  )
}
