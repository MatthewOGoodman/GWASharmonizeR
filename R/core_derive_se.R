
.Z_TWO_SIDED_95 <- stats::qnorm(0.975)

.P_FLOOR <- 2^-1074

#' SE from an effect and a two-sided p-value: |BETA| / qnorm(P/2, lower.tail = FALSE).
#'
#' A p-value of 0 is an underflow and is floored to the smallest positive double, and a
#' p-value below the normal range takes its z on the log scale (see the header).
#' @param beta,p Double vectors of one length.
#' @return `list(se, n_floored)`: the SE, and the rows whose p-value was floored.
#' @keywords internal
#' @noRd
se_from_pvalue <- function(beta, p) {
  floored <- !is.na(p) & p == 0
  p[floored] <- .P_FLOOR
  abs_z <- stats::qnorm(p / 2, lower.tail = FALSE)
  tiny  <- !is.na(p) & p > 0 & p < .Machine$double.xmin
  if (any(tiny)) {
    abs_z[tiny] <- stats::qnorm(log(p[tiny]) - log(2), lower.tail = FALSE, log.p = TRUE)
  }
  list(se = abs(beta) / abs_z, n_floored = sum(floored))
}

#' Stage 6: supply SE from a published interval, or from BETA and P
#'
#' Runs only under `step_if("derive_se", \(r) is.null(r$pars$col_se))`; a source
#' that publishes a standard error skips the stage entirely.
#'
#' @param run A run state-bag whose `$df` is a data frame or a lazy arrow query. The
#'   interval route needs `CI_in` and stays lazy; the p-value route needs `P` and the
#'   effect -- `BETA` after orientation, or `BETA_in` on a prepared frame that has not
#'   been oriented yet, since a sign flip does not affect `abs()` -- and materialises.
#'   Both read the unrounded `P`, since `assemble_output` rounds `P` afterwards.
#' @return `run` with `$df` gaining `SE`, and `run$metrics` gaining
#'   `se_source` plus the route's own counts.
#' @keywords internal
#' @noRd
derive_se <- function(run) {
  df <- run$df

  use_ci <- !is.null(run$pars$col_ci)

  if (use_ci) {
    require_cols(df, "CI_in", "derive_se")

    on_or_scale <- !is.null(run$pars$col_or)

    df <- dplyr::mutate(df,
      .ci_ok = !is.na(CI_in) & grepl("^[-+0-9.eE]+,[-+0-9.eE]+$", CI_in),
      .ci_lo = as.numeric(dplyr::if_else(.ci_ok, sub(",.*$",   "", CI_in), NA_character_)),
      .ci_hi = as.numeric(dplyr::if_else(.ci_ok, sub("^[^,]*,", "", CI_in), NA_character_)))

    df <- if (on_or_scale) {
      dplyr::mutate(df, .ci_width = log(dplyr::if_else(.ci_hi > 0, .ci_hi, NA_real_)) -
                                    log(dplyr::if_else(.ci_lo > 0, .ci_lo, NA_real_)))
    } else {
      dplyr::mutate(df, .ci_width = .ci_hi - .ci_lo)
    }

    df <- dplyr::mutate(df,
      SE = dplyr::if_else(.ci_width > 0, .ci_width / !!(2 * .Z_TWO_SIDED_95), NA_real_))

    run$metrics$se_source        <- if (on_or_scale) "interval_or" else "interval_beta"
    df <- dplyr::select(df, -dplyr::any_of(c(".ci_ok", ".ci_lo", ".ci_hi", ".ci_width")))
  } else {
    beta_col <- if (!("BETA" %in% names(df)) && "BETA_in" %in% names(df)) "BETA_in" else "BETA"
    require_cols(df, c(beta_col, "P"), "derive_se")

    if (!inherits(df, "data.frame")) {
      run$pending_se_pvalue <- list(beta_col = beta_col)
      run$metrics$se_source <- "pvalue"
      run$df <- df
      return(run)
    }

    s <- se_from_pvalue(df[[beta_col]], df[["P"]])
    df[["SE"]] <- s$se

    run$metrics$se_source         <- "pvalue"
    run$metrics$se_pvalue_zero    <- sum(df[["SE"]] == 0, na.rm = TRUE)
    run$metrics$se_pvalue_floored <- s$n_floored
  }

  run$df <- df
  run
}
