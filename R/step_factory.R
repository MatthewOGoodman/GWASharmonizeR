
#' Construct a per-stage audit record
#'
#' One record per call to a wrapped stage. Serialised to `<basename>.qc.jsonl`
#' by the writer (Stage 9, a later chunk).
#'
#' @param step Character: stage name (e.g. `"derive_nea"`).
#' @param kind Character: `"ok"` / `"skipped"` / `"error"`.
#' @param n_in,n_out Numeric row counts before / after the stage. `NA_real_`
#'   when the stage either had no input df or skipped without examining
#'   `run$df`.
#' @param detail A named list of arbitrary scalars (elapsed time, drop reasons,
#'   exception message, ...).
#' @return A named list with class `"GWASharmonizeR_qc_record"`.
#' @keywords internal
#' @noRd
QCRecord <- function(step, kind, n_in = NA_real_, n_out = NA_real_, detail = list()) {
  structure(
    list(step = step, kind = kind, n_in = n_in, n_out = n_out, detail = detail),
    class = "GWASharmonizeR_qc_record"
  )
}

#' Construct a `Run` state-bag
#'
#' The "suitcase" passed between stages. Mutable field is `$df` (replaced at
#' each stage); `$qc` is append-only; `$backbone` is set by the orchestrator.
#'
#' @param pars A `GWASharmonizeR_item_pars`.
#' @param paths The list returned by `make_paths()`.
#' @param metrics Initial file-level scalars (Stage 0b output; empty list pre-0b).
#' @return A `GWASharmonizeR_run`.
#' @keywords internal
#' @noRd
make_run <- function(pars, paths, metrics = list()) {
  structure(
    list(
      pars             = pars,
      paths              = paths,
      metrics            = metrics,
      df                 = NULL,
      backbone           = NULL,
      qc                 = list(),
      stage_reached      = NA_character_
    ),
    class = "GWASharmonizeR_run"
  )
}

.peak_rss_mb <- function(status_file = "/proc/self/status") {
  f <- status_file
  if (!file.exists(f)) return(NA_real_)
  ln <- grep("^VmHWM:", readLines(f, warn = FALSE), value = TRUE)
  if (!length(ln)) return(NA_real_)
  kb <- suppressWarnings(as.numeric(gsub("[^0-9]", "", ln[1])))
  if (!is.finite(kb)) NA_real_ else kb / 1024
}

.mem_now <- function() {
  pool <- tryCatch(arrow::default_memory_pool(), error = function(e) NULL)
  list(arrow_peak = if (is.null(pool)) NA_real_ else pool$max_memory / 1024^2,
       arrow_held = if (is.null(pool)) NA_real_ else pool$bytes_allocated / 1024^2,
       r_used     = sum(gc(verbose = FALSE)[, 2]),
       rss_peak   = .peak_rss_mb())
}

.materialise_ordered <- function(q) {
  if (is.data.frame(q)) return(q)
  as.data.frame(.table_ordered(q), stringsAsFactors = FALSE)
}

.table_ordered <- function(q) {
  if (is.data.frame(q)) return(arrow::as_arrow_table(q))
  if (inherits(q, c("Table", "RecordBatch"))) return(arrow::as_arrow_table(q))
  arrow::Scanner$create(q, use_threads = FALSE)$ToRecordBatchReader()$read_table()
}

#' Stage wrapper factory
#'
#' Returns a function which, given a stage function `stage_fn`, returns a function of one `run`
#' that checks the `requires` columns exist on `run$df`, records `n_in`, runs `stage_fn(run)`
#' inside a `tryCatch` that appends an error QCRecord and re-throws, records `n_out` and the
#' elapsed seconds, then appends an `"ok"` QCRecord and returns the new `run`.
#'
#' @param name The stage name, recorded on the QCRecord.
#' @param requires Required input column names, or NULL to check none.
#' @param preserves_cardinality TRUE where the stage must not change the row count, which is then
#'   asserted.
#' @return A function of a stage function, returning a function of one `run`.
#' @keywords internal
#' @noRd
step <- function(name, requires = NULL, preserves_cardinality = FALSE) {
  function(stage_fn) {
    function(run) {
      t0   <- Sys.time()
      m0   <- .mem_now()
      n_in <- if (!is.null(run$df) && !inherits(run$df, "data.frame") &&
                  length(run$qc) && !is.null(run$qc[[length(run$qc)]]$n_out) &&
                  !is.na(run$qc[[length(run$qc)]]$n_out)) {
        as.numeric(run$qc[[length(run$qc)]]$n_out)
      } else .rows_if_eager(run$df)
      if (!is.null(requires) && !is.null(run$df)) {
        require_cols(run$df, requires, name)
      }
      run <- tryCatch(
        stage_fn(run),
        error = function(e) {
          run$qc <- c(run$qc, list(QCRecord(
            step = name, kind = "error", n_in = n_in, n_out = n_in,
            detail = list(exc = conditionMessage(e))
          )))
          stop(e)
        }
      )
      n_out   <- if (isTRUE(preserves_cardinality)) n_in else .rows_if_eager(run$df)
      elapsed <- round(as.numeric(Sys.time() - t0, units = "secs"), 3)
      m1      <- .mem_now()
      .d <- list(elapsed_s       = elapsed,
                 arrow_hwm_mb    = round(m1$arrow_peak, 1),
                 arrow_raised_mb = round(max(0, m1$arrow_peak - m0$arrow_peak), 1),
                 arrow_held_mb   = round(m1$arrow_held, 1),
                 r_used_mb       = round(m1$r_used, 1),
                 rss_hwm_mb      = round(m1$rss_peak, 1),
                 rss_raised_mb   = round(max(0, m1$rss_peak - m0$rss_peak), 1))
      run$qc <- c(run$qc, list(QCRecord(
        step = name, kind = "ok", n_in = n_in, n_out = n_out, detail = .d)))

      message(sprintf("[qc] %-22s n_in=%-10s n_out=%-10s %6.1fs  arrow_hwm=%8.1fMB(+%.1f)  arrow_held=%8.1fMB  r_used=%8.1fMB  rss_hwm=%8.1fMB(+%.1f)",
                      name,
                      if (is.null(n_in)) "NA" else format(n_in, big.mark = ","),
                      if (is.null(n_out)) "NA" else format(n_out, big.mark = ","),
                      .d$elapsed_s, .d$arrow_hwm_mb, .d$arrow_raised_mb,
                      .d$arrow_held_mb, .d$r_used_mb,
                      .d$rss_hwm_mb, .d$rss_raised_mb))
      run$stage_reached <- name
      run
    }
  }
}

#' Conditional stage wrapper -- run `stage_fn` only when `condition(run)` is TRUE
#'
#' When the condition is FALSE the stage is recorded as `"skipped"` and `run`
#' is returned unchanged. When TRUE, behaviour is identical to [step()].
#'
#' @param name Stage name.
#' @param condition A predicate `function(run) -> logical`.
#' @param requires Optional column-presence preflight (only enforced when the
#'   stage actually runs).
#' @return A function-of-function-of-run.
#' @keywords internal
#' @noRd
step_if <- function(name, condition, requires = NULL) {
  function(stage_fn) {
    function(run) {
      if (!isTRUE(condition(run))) {
        n <- .rows_if_eager(run$df)
        run$qc <- c(run$qc, list(QCRecord(
          step = name, kind = "skipped", n_in = n, n_out = n,
          detail = list(reason = "condition not met")
        )))
        return(run)
      }
      step(name, requires)(stage_fn)(run)
    }
  }
}

#' Metric stage wrapper -- side-effect-only stages that populate `run$metrics`
#'
#' Sister to [step()] / `step_if()` for stages that update `run$metrics`
#' without mutating `run$df`. The wrapper records only elapsed time + ok/error
#' status; `n_in` / `n_out` are `NA_real_` because (a) the stage does not
#' transform the df and (b) triggering `nrow_lazy()` on a large lazy handle
#' just to log it would be wasteful.
#'
#' Used by Stage 0b `orientation_qc`. Could be reused by future side-effect
#' stages (e.g. a Stage 5.5 audit).
#'
#' @param name Stage name (recorded on the QCRecord).
#' @return A function-of-function-of-run.
#' @keywords internal
#' @noRd
step_metric <- function(name) {
  function(stage_fn) {
    function(run) {
      t0 <- Sys.time()
      run <- tryCatch(
        stage_fn(run),
        error = function(e) {
          run$qc <- c(run$qc, list(QCRecord(
            step = name, kind = "error", n_in = NA_real_, n_out = NA_real_,
            detail = list(exc = conditionMessage(e))
          )))
          stop(e)
        }
      )
      elapsed <- round(as.numeric(Sys.time() - t0, units = "secs"), 3)
      run$qc <- c(run$qc, list(QCRecord(
        step = name, kind = "ok", n_in = NA_real_, n_out = NA_real_,
        detail = list(elapsed_s = elapsed)
      )))
      run$stage_reached <- name
      run
    }
  }
}
