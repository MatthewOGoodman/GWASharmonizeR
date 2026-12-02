#' Map a manifest `sep` token to a delimiter character
#'
#' @param sep One of `"tab"`, `"space"`, `"comma"` (the manifest vocabulary).
#'   `NULL` defaults to tab.
#' @return The single-character delimiter.
#' @keywords internal
#' @noRd
sep_to_delim <- function(sep) {
  switch(sep %||% "tab",
    tab   = "\t",
    space = " ",
    comma = ",",
    stop(sprintf("sep_to_delim: unknown sep='%s' (expected tab|space|comma)", sep))
  )
}

.SCHEMA_SAMPLE_N <- 1000L

#' Infer an arrow schema from a delimited file's header + a small sample
#'
#' Reads only `n_preamble + 1 + .SCHEMA_SAMPLE_N` lines via an incremental
#' connection (`gzfile()` transparently handles plain or gzipped input) -- NOT
#' the whole file -- then lets arrow infer column names + types from that
#' sample. Used to supply an explicit schema to [arrow::open_delim_dataset()]
#' so its schema-inference step (which does not honour `skip`) never sees the
#' preamble, while the bulk read stays lazy/streaming.
#'
#' TODO(upstream): arrow's Dataset CSV schema inference ignores `skip` /
#' `CsvReadOptions$skip_rows` (verified arrow 24.0.0), which forces this
#' sniff-schema dance. Candidate arrow issue/PR -- either honour `skip` during
#' Dataset schema inspection, or document this explicit-schema pattern as
#' canonical. Tracked in STATUS.md s7 Inbox `arrow-skip-schema-inference-upstream`.
#'
#' @param src_path Path to one delimited (optionally gzipped) file.
#' @param delim Field delimiter.
#' @param n_preamble Number of preamble lines before the header.
#' @return `list(names = <character>, schema = <arrow Schema>)`.
#' @keywords internal
#' @noRd
sniff_schema <- function(src_path, delim, n_preamble) {
  con <- gzfile(src_path, "r")
  on.exit(close(con), add = TRUE)
  block <- readLines(con, n = n_preamble + 1L + .SCHEMA_SAMPLE_N)
  if (length(block) <= n_preamble) {
    stop(sprintf("sniff_schema: file has <= %d lines (preamble count): %s",
                 n_preamble, src_path))
  }
  sample_lines <- block[(n_preamble + 1L):length(block)]
  tmp <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(sample_lines, tmp)
  sample_tbl <- arrow::read_delim_arrow(
    tmp, delim = delim, na = c("", "NA", "NaN"),
    col_names = TRUE, as_data_frame = FALSE
  )
  list(names = names(sample_tbl), schema = sample_tbl$schema)
}

#' Lazily open a delimited sumstats file as an arrow dataset
#'
#' Single shared opener behind every format parser. Returns a LAZY arrow
#' `Dataset` handle -- no bulk rows are read until a downstream `collect()`.
#' Gzip is detected from the `.gz` extension and decompressed transparently.
#' Numeric coercion is deferred to `normalize_columns()`; here we only declare
#' the NA tokens and any preamble skip.
#'
#' When `pars$n_skip > 0`, arrow's Dataset schema inference cannot skip
#' the preamble, so `sniff_schema()` reads a small sample to build an explicit
#' schema and the dataset is opened with that schema (skipping preamble +
#' header). The bulk read remains lazy/streaming in both cases.
#'
#' @param src_path Path to one delimited (optionally gzipped) file.
#' @param pars A `GWASharmonizeR` item-pars object (or a plain list exposing `$sep`
#'   and `$n_skip`).
#' @param delim Optional delimiter override; defaults to `sep_to_delim(pars$sep)`.
#' @param na Tokens read as missing. Defaults to the source-file set; a caller reading a
#'   file written by another program declares that program's marker, e.g. bcftools' `.`.
#' @param col_names Optional column names. Supplying them skips `sniff_schema()`, which is
#'   what a caller whose header needs transforming before use does — the names it passes
#'   are the transformed ones.
#' @return An arrow `Dataset` lazy handle.
#' @keywords internal
#' @noRd
open_delim_lazy <- function(src_path, pars, delim = NULL,
                            na = c("", "NA", "NaN"), col_names = NULL) {
  if (is.null(delim)) delim <- sep_to_delim(pars$sep)
  n_skip <- as.integer(pars$n_skip %||% 0L)

  nms <- if (!is.null(col_names)) col_names else sniff_schema(src_path, delim, n_skip)$names
  sch <- entry_schema(nms, pars)
  ds <- arrow::open_delim_dataset(
    sources         = src_path,
    delim           = delim,
    na              = na,
    skip            = n_skip + 1L,
    col_names       = nms,
    schema          = sch,
    skip_empty_rows = TRUE
  )
  attr(ds, ".delim_read") <- list(path = src_path, delim = delim, na = na,
                                  skip = n_skip + 1L, col_names = nms, schema = sch)
  ds
}

#' The schema a source file is parsed under: typed where the registry declares a type
#'
#' @param nms The file's column names, in file order.
#' @param pars The item pars; its `col_*` fields are the registry's column map.
#' @return An arrow `Schema` over `nms`.
#' @details Types come from the registry at entry, never from inference. A column the registry maps to a
#'   statistic or a count (`col_BETA`, `col_SE`, `col_P`, `col_N`, ...) or to the position is
#'   parsed as a double; every other column, the alleles and ids and whatever rides along, is
#'   a string. The parser is told the type, so there is no sample to infer from and nothing a
#'   later value can contradict -- a position written `1.6e+07` is a double, and a `CHR:POS`
#'   id is text. The position is a double rather than an integer for the same reason;
#'   `normalize_columns()` takes it to integer afterwards.
#'
#'   The interval column (`col_CI`) is NOT typed: it holds two numbers in one cell, which
#'   `derive_se()` splits. Nor is anything the registry does not name.
#' @keywords internal
#' @noRd
entry_schema <- function(nms, pars) {
  map <- build_col_map(pars)
  numeric_canon <- c("POS", "FRQ_in", "BETA_in", "SE", "P", "INFO",
                     "N", "N_CASE", "N_CTRL", "MAC")
  numeric_src <- unname(map[names(map) %in% numeric_canon])
  do.call(arrow::schema, stats::setNames(
    lapply(nms, function(h) if (h %in% numeric_src) arrow::float64() else arrow::utf8()), nms))
}

#' Read a delimited file in bounded blocks, each parsed by arrow under the dataset's recipe
#'
#' @param recipe The `.delim_read` attribute `open_delim_lazy()` attached to its dataset.
#' @param chunk_rows Lines per block.
#' @param f A function of one arrow `Table`, called once per non-empty block in file order.
#' @details This is what bounds the preparation stage's memory. Arrow's dataset scanner, handed an R
#'   consumer, decodes the whole file ahead of it -- nothing in its options stops that, and it
#'   is what put a 37M-row source resident at 5.7 GB. Here R reads the next block of lines
#'   itself and hands arrow a buffer that holds only that block, so the parser cannot run
#'   ahead: there is nothing ahead to read. Arrow still does the parsing, in C++, under the
#'   same typed schema the dataset uses, so no R string is created for any column and the
#'   values are the dataset's values. Measured on a 2M-row, 23-column source: 3.3 s to read
#'   the lines, 3.5 s to parse them, against 18 s for readr to parse the same blocks into R
#'   character columns.
#'
#'   `gzfile()` opens a plain file as readily as a compressed one. A block whose parse
#'   reports a problem stops the read: the dataset would have stopped on the same line.
#' @keywords internal
#' @noRd
.delim_chunks <- function(recipe, chunk_rows, f) {
  con <- gzfile(recipe$path, open = "rt")
  on.exit(close(con), add = TRUE)
  if (recipe$skip > 0L) readLines(con, n = recipe$skip, warn = FALSE)
  repeat {
    lines <- readLines(con, n = chunk_rows, warn = FALSE)
    if (!length(lines)) break
    buf <- arrow::buffer(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")))
    tbl <- arrow::read_delim_arrow(buf, delim = recipe$delim, col_names = recipe$col_names,
                                   schema = recipe$schema, skip = 0L, na = recipe$na,
                                   as_data_frame = FALSE)
    if (tbl$num_rows) f(tbl)
  }
  invisible(NULL)
}

.parser_registry <- function() {
  list(
    ".txt.gz"     = parse_plain_tsv,
    ".gz"         = parse_plain_tsv,
    ".tbl.gz"     = parse_plain_tsv,
    ".tsv.gz"     = parse_plain_tsv,
    ".regenie.gz" = parse_regenie,
    ".regenie"    = parse_regenie,
    ".chpa"       = parse_chpa
  )
}

#' Resolve the parser function for an item-pars object
#'
#' A pars object with `sep == "space"` routes to `parse_space_separated()`; otherwise `file_ext`
#' selects a format-specific parser. The registry is built when called rather than at package
#' load, so it does not depend on the collation order of the files in `R/`.
#'
#' @param pars An item-pars object, or a list carrying `sep` and `file_ext`.
#' @return A parser function with the signature `function(src_path, pars)`.
#' @keywords internal
#' @noRd
get_parser <- function(pars) {
  if (identical(pars$sep, "space")) return(parse_space_separated)

  registry <- .parser_registry()
  parser <- registry[[pars$file_ext %||% ""]]
  if (is.null(parser)) {
    stop(sprintf(
      "get_parser: no parser registered for file_ext='%s' (registered: %s)",
      pars$file_ext %||% "<NULL>", paste(names(registry), collapse = ", ")
    ))
  }
  parser
}

#' Stage 2: read raw sumstats via the dispatched parser
#'
#' @param run A `GWASharmonizeR` run state-bag exposing `$pars` and
#'   `$paths$src`.
#' @return `run` with `$df` set to the lazy input handle.
#' @keywords internal
#' @noRd
load_raw_sumstats <- function(run) {
  src <- run$paths$src
  if (is.null(src)) stop("load_raw_sumstats: run$paths$src is NULL")
  parser <- get_parser(run$pars)
  run$df <- parser(src, run$pars)
  run
}
