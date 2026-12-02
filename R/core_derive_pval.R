#' Stage 4c: recover the probability from the source's p-value column
#'
#' How the source stores its p-value is DECLARED in the registry and INFERABLE
#' from the column's own values. This stage does both, in this order: infer from
#' the raw column, compare against the declaration, warn on a disagreement, then
#' transform. The inference reads the column before the transform overwrites it,
#' which is why the two live in one stage.
#'
#' One source column (`col_PVAL`, canonical `P`) read under a SIGN-AWARE
#' transform. Naming the sign is what makes all four log forms declarable from a
#' single column, and what lets `.infer_pval()` check a declaration against the
#' column's own value range.
#'
#' \describe{
#'   \item{`none`}{`P` is already a probability -- no-op.}
#'   \item{`log10`}{`P = 10^P` -- the column stores `log10(p)`, so its values are
#'     negative.}
#'   \item{`ln`}{`P = exp(P)` -- the column stores `ln(p)`, likewise negative.}
#'   \item{`-log10`}{`P = 10^(-P)` -- the column stores `-log10(p)` (FinnGen
#'     `mlogp`, REGENIE `LOG10P`), so its values are positive and exceed 1 for
#'     any p below 0.1.}
#'   \item{`-ln`}{`P = exp(-P)` -- the column stores `-ln(p)`.}
#' }
#'
#' Rounding of `P` to a source-stated number of significant figures is a
#' writer-side concern (`pars$pval_sigfigs`, applied in Stage 8 assemble), NOT
#' baked in here -- this keeps the derived value at full precision through the
#' pipeline.
#'
#' **The range assertion and the inference catch DIFFERENT failures, which is
#' why both run.** Two classes of mis-declaration are invisible to any range
#' test:
#'
#' \itemize{
#'   \item A negative log declared on a column of raw probabilities. `10^(-p)`
#'     maps `(0,1]` onto `[0.1, 1]` and `exp(-p)` onto `[0.368, 1]`: in range,
#'     plausible, and wrong at every variant.
#'   \item The wrong base. `10^x` and `exp(x)` of the same stored log are both
#'     probabilities; only one of them is the right one.
#' }
#'
#' `.infer_pval()` catches the first by a range test against the declaration and
#' the second by a Kolmogorov-Smirnov comparison of the two back-transforms. The
#' range assertion covers the complementary half: a mis-declaration that does leave `[0,1]`
#' stops here rather than propagating, including on a run whose QC sample was too small to infer
#' anything.
#'
#' The inference warns; the transform applied is always the declared one.
#' `pval_transform_used` records what an override would have selected and is
#' read by nothing.
#'
#' @param run A run state-bag exposing `$pars$pval_transform` and `$df`.
#' @return `run` with `$df` carrying `P` as a probability, and `$metrics`
#'   carrying the five `pval_*` findings.
#' @keywords internal
#' @noRd
derive_pval <- function(run) {
  pars <- run$pars
  df  <- run$df
  transform <- pars$pval_transform %||% "none"
  item <- pars$gwas_ss_item %||% "<unknown>"

  require_cols(df, "P", sprintf("derive_pval(%s)", transform))

  run$metrics <- utils::modifyList(run$metrics %||% list(),
                                   .pval_declaration_check(df, pars, item))

  df <- switch(transform,
    `none`    = df,
    `log10`   = dplyr::mutate(df, P = 10^P),
    `ln`      = dplyr::mutate(df, P = exp(P)),
    `-log10`  = dplyr::mutate(df, P = 10^(-P)),
    `-ln`     = dplyr::mutate(df, P = exp(-P)),
    stop(sprintf(
      "derive_pval: unknown pval_transform='%s' (expected %s)",
      transform, paste(.PVAL_TX_VOCAB, collapse = "|")
    ), call. = FALSE)
  )

  rng <- df |>
    dplyr::summarise(lo = min(P, na.rm = TRUE), hi = max(P, na.rm = TRUE)) |>
    dplyr::collect()

  if (nrow(rng) && is.finite(rng$lo[1]) && is.finite(rng$hi[1]) &&
      (rng$lo[1] < 0 || rng$hi[1] > 1)) {
    stop(sprintf(paste0(
      "[%s] derive_pval: pval_transform='%s' yields P in [%.4g, %.4g], outside ",
      "[0,1]. The declared transform does not match the column -- fix ",
      "pval_transform in the registry rather than clamping the result."),
      item, transform, rng$lo[1], rng$hi[1]), call. = FALSE)
  }

  run$df <- df
  run
}

.pval_declaration_check <- function(df, pars, item) {
  stated <- pars$pval_transform %||% "none"

  pv <- if ("CHR" %in% names(df)) {
    s <- .qc_sample(df, pars)
    .infer_pval(if ("P" %in% names(s)) s[["P"]] else numeric(0))
  } else {
    .infer_pval(numeric(0))
  }

  used     <- stated
  override <- FALSE

  if (pv$pval_inference %in% .PVAL_TX_VOCAB &&
      !identical(pv$pval_inference, stated)) {
    warning(sprintf(
      paste0("[%s] p-value column is consistent with pval_transform='%s', not ",
             "the declared '%s' (K-S D: log10 %s, ln %s over %d values). ",
             "Fix pval_transform in the registry."),
      item, pv$pval_inference, stated,
      format(pv$pval_D_log10, digits = 3), format(pv$pval_D_ln, digits = 3),
      pv$pval_n_tested), call. = FALSE)
    used     <- pv$pval_inference
    override <- TRUE

  } else if (identical(pv$pval_inference, "ambiguous")) {
    stated_sign <- .pval_sign_of(stated)
    if (!is.na(pv$pval_sign) && !identical(pv$pval_sign, stated_sign)) {
      flipped <- .pval_with_sign(stated, pv$pval_sign)
      warning(sprintf(
        paste0("[%s] the p-value column's RANGE contradicts the declared ",
               "pval_transform='%s': its values are %s. The SIGN should be ",
               "'%s'. The base (log10 vs ln) is not determinable here (%s), ",
               "so the declared base stands. Verify it."),
        item, stated,
        switch(pv$pval_sign, plain = "negative, so a plain log",
               negative = "positive and exceed 1, so a negative log",
               "in [0,1], so a probability"),
        flipped,
        if (isTRUE(pv$pval_filtered))
          sprintf(paste0("the column is significance-FILTERED -- the largest ",
                         "back-transformed p-value is %.3g, where an unfiltered ",
                         "genome-wide column reaches ~1.0 -- so it has no uniform ",
                         "bulk for the distribution test to read"),
                  pv$pval_max_backtransformed)
        else
          sprintf("K-S D: log10 %s, ln %s over %d values are too close to separate",
                  format(pv$pval_D_log10, digits = 3),
                  format(pv$pval_D_ln, digits = 3), pv$pval_n_tested)),
        call. = FALSE)
      used     <- flipped
      override <- TRUE
    }
  }

  list(
    pval_inference        = pv$pval_inference,
    pval_transform_stated = stated,
    pval_transform_used   = used,
    pval_override_applied = override,
    pval_evidence         = list(D_log10 = pv$pval_D_log10, D_ln = pv$pval_D_ln,
                                 n_tested = pv$pval_n_tested)
  )
}

.QC_MIN_PVAL_N        <- 100L

.QC_PVAL_FILTERED_MAX <- 0.5

.QC_PVAL_D_RATIO      <- 1.5

.pval_sign_of <- function(tx) {
  if (identical(tx, "none")) "none"
  else if (startsWith(tx, "-")) "negative"
  else "plain"
}

.pval_with_sign <- function(tx, sign) {
  if (identical(sign, "none")) return("none")
  base <- sub("^-", "", if (identical(tx, "none")) "log10" else tx)
  if (identical(sign, "negative")) paste0("-", base) else base
}

.infer_pval <- function(p_raw) {
  out <- list(pval_inference = "unknown", pval_sign = NA_character_,
              pval_filtered = NA, pval_max_backtransformed = NA_real_,
              pval_D_log10 = NA_real_, pval_D_ln = NA_real_, pval_n_tested = 0L)

  p <- suppressWarnings(as.numeric(p_raw))
  p <- p[is.finite(p)]
  out$pval_n_tested <- length(p)
  if (length(p) < .QC_MIN_PVAL_N) return(out)

  if (all(p >= 0 & p <= 1)) {
    out$pval_sign      <- "none"
    out$pval_inference <- "none"
    return(out)
  }

  negative <- any(p < 0)
  out$pval_sign <- if (negative) "plain" else "negative"

  back10 <- if (negative) 10^p  else 10^(-p)
  backe  <- if (negative) exp(p) else exp(-p)

  d <- function(x) {
    x <- x[is.finite(x) & x >= 0 & x <= 1]
    if (length(x) < .QC_MIN_PVAL_N) return(NA_real_)
    suppressWarnings(stats::ks.test(x, "punif")$statistic[[1]])
  }
  out$pval_D_log10 <- d(back10)
  out$pval_D_ln    <- d(backe)

  p_max <- suppressWarnings(max(c(back10, backe), na.rm = TRUE))
  out$pval_max_backtransformed <- if (is.finite(p_max)) p_max else NA_real_
  if (is.finite(p_max) && p_max < .QC_PVAL_FILTERED_MAX) {
    out$pval_filtered  <- TRUE
    out$pval_inference <- "ambiguous"
    return(out)
  }
  out$pval_filtered <- FALSE

  ds <- c(log10 = out$pval_D_log10, ln = out$pval_D_ln)
  if (all(is.na(ds))) { out$pval_inference <- "ambiguous"; return(out) }

  win  <- names(ds)[which.min(replace(ds, is.na(ds), Inf))]
  wD   <- ds[[win]]
  lD   <- ds[[setdiff(names(ds), win)]]
  decided <- !is.na(wD) && (is.na(lD) || lD >= .QC_PVAL_D_RATIO * wD)

  out$pval_inference <- if (!decided) "ambiguous" else if (negative) win else paste0("-", win)
  out
}
