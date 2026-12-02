
#' Stage 5c: compute the canonical `N_EFF` column
#'
#' @param run A run state-bag whose `$df` is the materialised (post-`collect()`)
#'   tibble, carrying canonical `N` / `N_CASE` / `N_CTRL` columns where the source
#'   supplied them (all character at this point; cast here). Cohort fallbacks come
#'   from `run$pars$cohort_n_cases` / `cohort_n_controls` / `cohort_n_total`.
#' @return `run` with `$df` gaining `N_EFF` and `neff_from_cohort`, and `$metrics$neff_source`
#'   / `$metrics$neff_fill_value` recorded.
#' @keywords internal
#' @noRd
compute_neff <- function(run) {
  df   <- run$df
  pars <- run$pars

  has_cc <- all(c("N_CASE", "N_CTRL") %in% names(df))
  has_n  <- "N" %in% names(df)

  if (has_cc) {
    df  <- dplyr::mutate(df, .neff = 4 / (1 / as.numeric(N_CASE) + 1 / as.numeric(N_CTRL)))
    src <- "N_CASE/N_CTRL"
  } else if (has_n && !is.null(pars$cohort_n_cases) && !is.null(pars$cohort_n_controls)) {
    v   <- pars$cohort_n_cases / (pars$cohort_n_cases + pars$cohort_n_controls)
    df  <- dplyr::mutate(df, .neff = 4 * as.numeric(N) * !!(v * (1 - v)))
    src <- "N x case fraction"
  } else if (has_n) {
    df  <- dplyr::mutate(df, .neff = as.numeric(N))
    src <- "N"
  } else {
    df  <- dplyr::mutate(df, .neff = NA_real_)
    src <- "none"
  }

  fill_val <- NA_real_
  if (!is.null(pars$cohort_n_cases) && !is.null(pars$cohort_n_controls)) {
    fill_val <- 4 / (1 / pars$cohort_n_cases + 1 / pars$cohort_n_controls)
  } else if (!is.null(pars$cohort_n_total)) {
    fill_val <- as.numeric(pars$cohort_n_total)
  }
  has_fill <- is.finite(fill_val)

  df <- dplyr::mutate(df, .need = !is.finite(.neff))
  df <- if (has_fill) {
    dplyr::mutate(df,
      neff_from_cohort = .need,
      N_EFF            = dplyr::if_else(.need, !!fill_val, .neff))
  } else {
    dplyr::mutate(df, neff_from_cohort = FALSE, N_EFF = .neff)
  }

  run$df <- dplyr::select(df, -".neff", -".need")
  run$metrics$neff_source     <- src
  run$metrics$neff_fill_value <- if (has_fill) fill_val else NA_real_
  run
}
