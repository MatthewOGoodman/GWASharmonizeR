#' Null-coalescing operator (internal)
#'
#' Returns `y` when `x` is `NULL`, otherwise `x`. Defined internally rather than
#' imported from rlang/base: base `%||%` is only available in R >= 4.4 while the
#' package targets R >= 4.3.
#'
#' @param x,y Values; `x` is returned unless it is `NULL`.
#' @keywords internal
#' @noRd
`%||%` <- function(x, y) if (is.null(x)) y else x

#' Coerce a manifest NA / empty cell to NULL
#'
#' Manifest cells are read as character; absent fields arrive as `NA` or the
#' empty string. The pars layer treats "absent" as `NULL`, so every optional
#' manifest field is funnelled through this helper.
#'
#' @param x A length-0/1 value from a manifest row.
#' @return `NULL` when `x` is `NULL`/`NA`/`"NA"`/`""`, otherwise `x` unchanged.
#' @keywords internal
#' @noRd
na_to_null <- function(x) {
  if (is.null(x)) return(NULL)
  if (length(x) == 1L && (is.na(x) || identical(x, "NA") || identical(x, ""))) {
    return(NULL)
  }
  x
}

#' Reverse a string, in base R, under arrow's own name for it.
#'
#' @param x Character vector.
#' @return `x` with each element's characters reversed; NA stays NA.
#' @details The name is deliberate. `arrow_utf8_reverse` is an arrow dplyr binding and exists
#'   only inside an arrow query, so an expression using it runs lazily and fails eagerly with
#'   "could not find function". An R function of the same name means one expression serves both:
#'   inside a query arrow resolves its own binding, and on a data frame R resolves this one.
#'
#'   It is NA-safe, and has to be, because `if_else` evaluates both branches, so this sees the
#'   values the validity guard is about to discard. `strsplit(NA)` yields NA, and
#'   `paste(rev(NA))` is the string "NA", which would read as a two-base allele.
#' @keywords internal
#' @noRd
arrow_utf8_reverse <- function(x) {
  out <- rep(NA_character_, length(x))
  ok  <- !is.na(x)
  if (any(ok)) {
    out[ok] <- vapply(strsplit(x[ok], "", fixed = TRUE),
                      function(ch) paste(rev(ch), collapse = ""), character(1L))
  }
  out
}

#' Reverse-complement, as an arrow expression.
#'
#' @param col A bare column name, e.g. `rc_expr(EA_in)`.
#' @return An expression to splice into a verb: `mutate(x = !!rc_expr(EA_in))`.
#' @details An R function inside an arrow `mutate()` is not pushed down: arrow sees an
#'   unsupported call, falls back, and pulls the table into R. So a lazy stage cannot call
#'   `rc()`; it needs the expression, and this is the single definition of it.
#'
#'   The lowercase intermediates are load-bearing. Complementing is a simultaneous four-way
#'   substitution and `gsub` is sequential, so mapping A to T and then T to A undoes the first.
#'   Going via lowercase cannot collide, because the input is validated `^[ACGT]+$` and contains
#'   no lowercase for a later step to match. `toupper()` at the end restores the case.
#'
#'   `arrow_utf8_reverse()` reverses the string. `rev()` is vector reversal, a different
#'   operation, and it falls back to R, so it is wrong twice over.
#'
#'   The validity guard is the same one `rc()` applies: anything that is not a
#'   run of ACGT -- `N`, `-`, `I`/`D`, a symbolic `<DEL>`, the empty string --
#'   returns NA rather than acquiring a fabricated complement.
#' @keywords internal
#' @noRd
rc_expr <- function(col) {
  col <- rlang::enexpr(col)
  rlang::expr(
    dplyr::if_else(
      grepl("^[ACGT]+$", !!col),
      arrow_utf8_reverse(
        toupper(gsub("G", "c", gsub("C", "g", gsub("T", "a", gsub("A", "t", !!col)))))),
      NA_character_))
}

#' Column names for a data.frame or an arrow lazy query
#'
#' @param x A data.frame, arrow `Dataset`, `Table`, or `arrow_dplyr_query`.
#' @return Character vector of column names.
#' @keywords internal
#' @noRd
tbl_colnames <- function(x) {
  if (inherits(x, "data.frame")) return(colnames(x))
  out <- tryCatch(names(x), error = function(e) NULL)
  if (is.null(out) || length(out) == 0L) out <- as.character(dplyr::tbl_vars(x))
  out
}

#' Require that columns are present, or stop with a clear message
#'
#' @param df A data.frame or arrow lazy query.
#' @param cols Character vector of required column names.
#' @param who Caller label for the error message.
#' @keywords internal
#' @noRd
require_cols <- function(df, cols, who) {
  miss <- setdiff(cols, tbl_colnames(df))
  if (length(miss) > 0L) {
    stop(sprintf("%s: missing required column(s): %s", who, paste(miss, collapse = ", ")))
  }
  invisible(TRUE)
}

#' Row count for a materialised data.frame or an arrow lazy query
#'
#' Returns [nrow()] directly for data frames; for an arrow lazy query it issues
#' a `summarise(n())` and collects the single scalar (a full count is the only
#' way to obtain an exact row count from a lazy query).
#'
#' @param x A data.frame or arrow lazy query (or `NULL`).
#' @return A numeric scalar row count (`NA` when `x` is `NULL`).
#' @keywords internal
#' @noRd
nrow_lazy <- function(x) {
  if (is.null(x)) return(NA_real_)
  if (inherits(x, "data.frame")) return(nrow(x))
  n <- x |>
    dplyr::summarise(n = dplyr::n()) |>
    dplyr::collect() |>
    dplyr::pull("n")
  as.numeric(n)
}

#' A frame's row count where it costs nothing; NA for a lazy query
#'
#' @param df A data.frame, an arrow lazy query, or `NULL`.
#' @return `nrow(df)` for a data frame, `NA_real_` otherwise.
#' @details A count of a lazy query is a full read of the source, so no stage wrapper takes
#'   one: a lazy query is streamed block by block afterwards (write_bcftools_inputs()), and the
#'   row count is taken there, once.
#' @keywords internal
#' @noRd
.rows_if_eager <- function(df) if (inherits(df, "data.frame")) nrow(df) else NA_real_

#' Re-cut a schema's R metadata to the columns the schema holds.
#'
#' A Scanner copies its source schema's metadata through a projection UNCHANGED, so a
#' projected reader's schema still names, in its `r$columns` list, every column the source
#' frame had -- the ones the projection dropped included. A parquet written from that
#' schema then carries R metadata for columns it does not hold, and a later Acero read that
#' reintroduces one of those names (a join, a mutate) dies inside arrow's own subsetting of
#' the list with `x$Equals(): attempt to apply non-function`. Measured on arrow 23.0.1.1. Acero
#' re-cuts the list on its own path; the Scanner path does not, so this does it before the schema
#' is written.
#'
#' Nothing is invented and nothing real is lost: an entry for a column the schema holds is
#' kept as written, and only the entries naming absent columns go.
#' @keywords internal
#' @noRd
recut_r_metadata <- function(sch) {
  md <- sch$metadata
  if (is.null(md$r) || is.null(md$r$columns)) return(sch)
  md$r$columns <- md$r$columns[intersect(names(md$r$columns), names(sch))]
  sch$WithMetadata(md)
}

#' Reverse-complement an allele vector
#'
#' Complements each base (A<->T, C<->G) and reverses the result, so an allele of
#' any length round-trips: `rc("AC")` is `"GT"`, not the plain complement `"TG"`.
#' Anything that is not a non-empty run of unambiguous `ACGT` -- lowercase, `N`,
#' `-`, `I`/`D`, a symbolic `<DEL>`, the empty string -- returns `NA`, keeping a
#' malformed allele out of the reverse-strand match cases rather than
#' fabricating a complement for it.
#'
#' THE EAGER FORM, for a materialised character vector. `rc_expr()` is the lazy
#' twin, and the two are pinned to each other by a test -- see there for why the
#' grammar exists twice.
#'
#' Base R rather than a four-branch [dplyr::case_when()]: allele length is
#' unbounded, so the values cannot be enumerated. Single-base alleles skip the
#' reversal entirely, a one-character string being its own reverse, which keeps
#' the SNV-dominant path a single vectorised [chartr()].
#'
#' @param allele Character vector of alleles.
#' @return Character vector of reverse-complemented alleles (`NA` for non-ACGT).
#' @keywords internal
#' @noRd
rc <- function(allele) {
  out   <- rep(NA_character_, length(allele))
  valid <- !is.na(allele) & grepl("^[ACGT]+$", allele)
  if (!any(valid)) return(out)

  comp  <- chartr("ACGT", "TGCA", allele[valid])
  multi <- nchar(comp) > 1L
  if (any(multi)) {
    comp[multi] <- vapply(
      strsplit(comp[multi], "", fixed = TRUE),
      function(ch) paste(rev(ch), collapse = ""),
      character(1L)
    )
  }
  out[valid] <- comp
  out
}
