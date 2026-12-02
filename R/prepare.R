
#' Read one RESOLVED finding, or stop.
#'
#' @details Membership is tested by name rather than by subsetting, because the
#'   container is not guaranteed: a plain list returns NULL for an absent name, but a
#'   one-row data-frame subset raises "subscript out of bounds" (measured, R 4.4.0).
#'   Testing names first is correct for both.
#'
#'   It stops rather than defaulting, because a default would pick a route: `"other"` sends a
#'   source down the inferred branch, where `+munge` reads the genome and decides the reference
#'   for itself. That is a different pipeline, chosen because a value was missing.
#' @keywords internal
#' @noRd
.resolved_metric <- function(run, name, item) {
  v <- if (name %in% names(run$metrics)) run$metrics[[name]] else NULL
  if (is.null(v) || length(v) != 1L || is.na(v) || !nzchar(as.character(v))) {
    stop(sprintf(paste0(
      "[%s] alignment_pipeline_route: metrics$%s is absent, so the route cannot be ",
      "resolved.\n",
      "  It is published by orientation_qc, which must run before this. A default here ",
      "would pick a branch of the pipeline rather than report that nothing chose one."),
      item, name), call. = FALSE)
  }
  as.character(v)
}

#' Which alignment route a source takes
#'
#' Two facts, established by `orientation_qc` from one variant sample against both reference
#' genomes, decide the route:
#'
#' * Whether a column holds the reference allele. Nothing declares this, so `colA_inference`
#'   measures what the source's first allele column is against the genome. `REF` or `ALT` mean one
#'   column holds the reference for the whole file, so the pair maps straight through. `MNR` or
#'   `MJR` mean the pair is minor and major, which says nothing about the genome, so which allele
#'   is the reference varies by variant and only the sequence settles it. `other` is the dead band
#'   between the two, and refuses rather than guessing.
#' * Which build. GRCh37 lifts; GRCh38 does not.
#'
#' @param run A run state-bag, after `pipeline_prepare()`.
#' @return A list: `route`, `needs_lift`, `build`, `ref_col`.
#' @details The build must be confirmed, and this is the gate that confirms it. A wrong reference
#'   writes well-formed variants that are true of no genome, on too few rows to move any coverage
#'   statistic. `orientation_qc` reports a specific build only when a binomial test clears the
#'   roughly one-in-four chance rate and the winner separates from the runner-up, so
#'   `build_found %in% c("GRCh37","GRCh38")` is the confirmation predicate.
#' @keywords internal
#' @noRd
alignment_pipeline_route <- function(run) {
  item <- run$pars$gwas_ss_item %||% "<item>"
  build <- .resolved_metric(run, "build_used", item)
  colA  <- .resolved_metric(run, "colA_inference_used", item)

  if (!build %in% c("GRCh37", "GRCh38")) {
    stop(sprintf(paste0(
      "[%s] alignment_pipeline_route: build is '%s', not a confirmed GRCh37/GRCh38.\n",
      "  A lift or a reference check under the wrong build writes variants that are ",
      "true of no genome, and does it on too few rows to disturb any coverage count.\n",
      "  Fix the source's reference sample (see qc_sample_chr) rather than proceeding."),
      item, build), call. = FALSE)
  }

  needs_lift <- identical(build, "GRCh37")

  ref_col <- switch(colA, REF = "A_in", ALT = "B_in", NA_character_)

  list(
    route      = if (needs_lift) "lift" else "native",
    needs_lift = needs_lift,
    build      = build,
    ref_col    = ref_col
  )
}

#' Order the allele pair the way bcftools must receive it.
#'
#' `+munge` reads A1 as the ALTERNATE allele and records the effect relative to
#' it. Getting that pairing wrong is silent: the emitted variant is well-formed
#' and its effect points the wrong way.
#'
#' The two route families need opposite treatment:
#'
#' * **A column holds the reference** (`ref_col` is `A_in` or `B_in`). Order the
#'   pair by that column and, where the source's effect sits on the reference
#'   allele, negate it here so the effect is alternate-relative before bcftools
#'   sees it. Under `--fai` that pre-negation is the only exchange there is: the
#'   plugin gets an index and no sequence, and its swap block is guarded on
#'   having one. Under `-f` it is a pre-ordering the genome then confirms, or
#'   corrects for the variants where the file-level measurement did not hold,
#'   which is information the `--fai` path cannot produce.
#' * **No column holds it** (`ref_col` is NA). R cannot pre-negate: which allele
#'   is the reference is precisely what it does not know. The effect allele goes
#'   to A1 untouched and `+munge -f` decides, negating the effect and
#'   complementing the frequency when it swaps -- an exchange recoverable
#'   afterwards from `INFO/SRC_REF_ALT`, on a lifting path.
#'
#' @section Why the columns are named `<SLOT>_sent`:
#'
#' `A1` and `A2` are `+munge`'s own controlled tokens, not ours, and not a claim about the
#' alleles. They are the colmap's right-hand column, so we do not get
#' to choose them: handing the plugin a colmap with a bogus token in A1's place
#' fails with `Could not find alternate allele column in input file`, which is
#' both how we know the vocabulary is controlled and how we know what A1 means.
#' `A1_sent` therefore reads "the value we put in munge's A1 slot", and the
#' binding is stated a few lines below in `.BCFTOOLS_COLMAP_REQUIRED`.
#'
#' `_sent` carries the direction, which is the property a reader most needs and
#' the one most easily got backwards: these travel R -> bcftools. Everything
#' coming the other way is named for what it is (`ES`, `AF`, `REF`, `ALT`,
#' `src_ref_alt`) or read through `read_bcftools_output()`.
#'
#' @param df The prepared frame.
#' @param route The result of `alignment_pipeline_route()`.
#' @return `df` gaining `A1_sent`, `A2_sent`, `BETA_sent`, `FRQ_sent`, and
#'   `prepare_swap` -- the record of whether this function negated anything,
#'   which is a term the orientation ledger must not double-count.
#' @keywords internal
#' @noRd
order_alleles_for_bcftools <- function(df, route) {
  has_frq <- "FRQ_in" %in% tbl_colnames(df)

  if (is.na(route$ref_col)) {
    df <- dplyr::mutate(df, A1_sent = EA_in, A2_sent = NEA_in,
                        BETA_sent = BETA_in, prepare_swap = FALSE)
    df <- if (has_frq) dplyr::mutate(df, FRQ_sent = FRQ_in)
          else         dplyr::mutate(df, FRQ_sent = NA_real_)
    return(df)
  }

  df <- if (identical(route$ref_col, "A_in")) {
    dplyr::mutate(df, prepare_swap = dplyr::coalesce(EA_in == A_in, FALSE),
                  A1_sent = B_in, A2_sent = A_in)
  } else {
    dplyr::mutate(df, prepare_swap = dplyr::coalesce(EA_in == B_in, FALSE),
                  A1_sent = A_in, A2_sent = B_in)
  }
  df <- dplyr::mutate(df, BETA_sent = dplyr::if_else(prepare_swap, -BETA_in, BETA_in))
  df <- if (has_frq) dplyr::mutate(df, FRQ_sent = dplyr::if_else(prepare_swap, 1 - FRQ_in, FRQ_in))
        else         dplyr::mutate(df, FRQ_sent = NA_real_)
  df
}

.BCFTOOLS_COLMAP_REQUIRED <- rbind(
  c("source_row",    "SNP"),
  c("CHR",           "CHR"),
  c("POS",           "BP"),
  c("A1_sent",   "A1"),
  c("A2_sent",   "A2"),
  c("BETA_sent", "BETA"),
  c("FRQ_sent",  "FRQ")
)

.ROW_LOCAL_QUERY_PARTS <- c(".data", "selected_columns", "filtered_rows", "group_by_vars",
                            "drop_empty_groups", "arrange_vars", "arrange_desc")

#' What the write loop reads: a file and the query to replay on each block, or a table.
#'
#' @param q `run$df`: a lazy query over a dataset `open_delim_lazy()` opened, a bare such
#'   dataset, an arrow table, or a data frame.
#' @return `list(kind = "file", recipe, query)` or `list(kind = "table", table)`.
#' @details A lazy query is a recipe, and a recipe can be run on any source of the same shape.
#'   `run$df` after `pipeline_prepare()` is the opened dataset plus every verb the
#'   stages added -- renames, casts, `case_when`, the p-value transform, the SE derivation.
#'   Nothing has been read. The loop replaces the dataset at the root of that recipe with
#'   one parsed block of the same file and runs the verbs on it; the values are the ones
#'   the dataset would have produced, because they are the same expressions over the same
#'   parse. That is why every row-local stage stays written once, as it is.
#'
#'   The recipe is read from the dataset the query was built on, so a dataset opened any
#'   other way is refused: a second parse of the file under a different schema would be a
#'   second declaration of its types. A query whose source is already in memory -- a table,
#'   a data frame -- has nothing to re-read, so it is materialised once and sliced.
#' @keywords internal
#' @noRd
.chunk_source <- function(q) {
  if (is.data.frame(q)) return(list(kind = "table", table = arrow::as_arrow_table(q)))
  if (inherits(q, c("Table", "RecordBatch"))) {
    return(list(kind = "table", table = arrow::as_arrow_table(q)))
  }
  node <- q
  while (inherits(node, "arrow_dplyr_query")) {
    parts <- unclass(node)
    extra <- setdiff(names(parts), .ROW_LOCAL_QUERY_PARTS)
    if (length(extra) || length(parts$group_by_vars) || length(parts$arrange_vars)) {
      stop(sprintf(paste0(
        "write_bcftools_inputs: the prepared query is not row-local (it carries %s), so it ",
        "cannot be run one block at a time.\n  Every pre-bcftools stage must be a per-row ",
        "map; a cross-row step belongs in a separate pass over the written spine."),
        paste(c(extra, if (length(parts$group_by_vars)) "a grouping",
                if (length(parts$arrange_vars)) "a sort"), collapse = ", ")), call. = FALSE)
    }
    node <- parts$.data
  }
  if (inherits(node, "Dataset")) {
    recipe <- attr(node, ".delim_read")
    if (is.null(recipe)) {
      stop(paste0("write_bcftools_inputs: the dataset carries no read recipe, so its file ",
                  "cannot be re-read block by block.\n  Open the source with ",
                  "open_delim_lazy(), which records how it parsed the file."), call. = FALSE)
    }
    return(list(kind = "file", recipe = recipe, query = q))
  }
  list(kind = "table", table = .table_ordered(q))
}

.one_chunk_per_column <- function(tbl) {
  cols <- lapply(names(tbl), function(k) {
    ch <- tbl[[k]]$chunks
    if (length(ch) == 1L) ch[[1]] else arrow::concat_arrays(!!!ch)
  })
  arrow::Table$create(!!!stats::setNames(cols, names(tbl)), schema = tbl$schema)
}

.reroot_query <- function(q, tbl) {
  if (!inherits(q, "arrow_dplyr_query")) return(tbl)
  parts <- unclass(q)
  parts$.data <- .reroot_query(parts$.data, tbl)
  class(parts) <- class(q)
  parts
}

#' Write the files bcftools consumes, and the spine the rejoin reads back.
#'
#' @param run A run state-bag AFTER `pipeline_prepare()`.
#' @param work_dir Where the bcftools scratch lives.
#' @param chunk_rows Source lines per block.
#' @return A list of paths, plus the route and the source row count. `spine` is a
#'   Parquet holding every source row with its ordinal, which the rejoin opens.
#'   `se_pvalue_zero` and `se_pvalue_floored` are present only when the p-value SE route ran
#'   here (see below).
#' @details The pass is bounded by one block, and no column becomes an R string. The source
#'   is read in blocks of `chunk_rows` lines (`.delim_chunks()`), each block parsed by arrow
#'   under the schema the dataset was opened with; the prepared query is replayed on the
#'   block (`.chunk_source()`); the allele pair is ordered; the block is written to the spine
#'   parquet as one row group and to the interchange TSV through arrow's CSV writer on a
#'   stream held open across blocks. The table never becomes a data frame, so memory is one
#'   block's worth whatever the file's size.
#'
#'   The barrier is a file rather than a frame: bcftools reads a path, so the interchange is
#'   materialised to disk. Nothing follows from that about the source being held in memory.
#'
#'   The spine is always written, which is what lets the rejoin be lazy: no caller has to hold
#'   the source across the bcftools subprocess.
#'
#'   The ordinal is the source's line number, because the blocks arrive in file order by
#'   construction -- one sequential read -- and the verbs are run on each block through the
#'   order-preserving reader (`.table_ordered()`). A chunk-local filter (a chromosome
#'   subset) numbers the rows it keeps, as the dataset path did.
#'
#'   The p-value SE route runs here when the source takes it. `qnorm` has no arrow kernel,
#'   so `derive_se()` cannot push that route down; on a lazy frame it defers to this loop,
#'   which pulls the effect and p-value columns of each block to R as two double vectors,
#'   computes the SE, and appends it. Two numeric vectors per block cross into R and
#'   nothing else; measured at 0.3 s over 2M rows.
#'
#'   Numbers are written shortest-round-trip by arrow's writer, so every double in the
#'   interchange parses back to exactly the double in the spine.
#' @keywords internal
#' @noRd
write_bcftools_inputs <- function(run, work_dir, chunk_rows = 100000L) {
  route <- alignment_pipeline_route(run)
  src   <- .chunk_source(run$df)

  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- run$pars$gwas_ss_item %||% "item"
  map  <- .BCFTOOLS_COLMAP_REQUIRED

  tsv   <- file.path(work_dir, paste0(stem, ".munge_in.tsv"))
  spine <- file.path(work_dir, paste0(stem, ".spine.parquet"))

  tsv_tmp   <- file.path(work_dir, paste0(stem, ".munge_in.partial.tsv"))
  spine_tmp <- file.path(work_dir, paste0(stem, ".spine.partial.parquet"))

  pending_se <- run$pending_se_pvalue
  csv_opts <- arrow::csv_write_options(include_header = FALSE, delimiter = "\t",
                                       null_string = "NA", quoting_style = "None")
  out_tsv <- arrow::FileOutputStream$create(tsv_tmp)
  pqw <- NULL; sch <- NULL; n_input <- 0L; se_zero <- 0L; se_floored <- 0L
  ride  <- .ride_along_names(run$df, run$pars)
  meta  <- run$metrics; meta$ref_col <- route$ref_col %||% NA_character_
  nonna <- stats::setNames(numeric(length(.SPINE_REQUIRED)), .SPINE_REQUIRED)

  consume <- function(tbl) {
    if (!tbl$num_rows) return(invisible())

    tbl[["source_row"]] <- n_input + seq_len(tbl$num_rows)

    if (!is.null(pending_se)) {
      beta  <- as.vector(tbl[[pending_se$beta_col]])
      pv    <- as.vector(tbl[["P"]])
      s     <- se_from_pvalue(beta, pv)
      se    <- s$se
      se_zero    <<- se_zero + sum(se == 0, na.rm = TRUE)
      se_floored <<- se_floored + s$n_floored
      tbl[["SE"]] <- se
    }

    tbl <- .table_ordered(order_alleles_for_bcftools(tbl, route))
    sp  <- .table_ordered(project_spine(tbl, run$pars, meta, ride = ride))
    for (cn in .SPINE_REQUIRED) nonna[[cn]] <<- nonna[[cn]] + sp$num_rows - sp[[cn]]$null_count

    if (is.null(pqw)) {
      miss <- setdiff(map[, 1], names(tbl))
      if (length(miss)) {
        out_tsv$close(); unlink(tsv_tmp)
        stop(sprintf(paste0(
          "write_bcftools_inputs: the prepared frame is missing %s, which bcftools ",
          "requires.\n  Check the source's column declarations in the registry."),
          paste(miss, collapse = ", ")), call. = FALSE)
      }
      sch <<- recut_r_metadata(sp$schema)
      pqw <<- arrow::ParquetFileWriter$create(
        sch, arrow::FileOutputStream$create(spine_tmp),
        properties = arrow::ParquetWriterProperties$create(column_names = names(sch)))
      out_tsv$write(charToRaw(paste0(paste(map[, 1], collapse = "\t"), "\n")))
    }

    arrow::write_csv_arrow(.one_chunk_per_column(tbl[, map[, 1]]), out_tsv, write_options = csv_opts)
    pqw$WriteTable(sp, chunk_size = sp$num_rows)
    n_input <<- n_input + tbl$num_rows
    invisible()
  }

  if (identical(src$kind, "file")) {
    .delim_chunks(src$recipe, chunk_rows, function(block) {
      consume(.table_ordered(.reroot_query(src$query, block)))
    })
  } else {
    tbl <- src$table; off <- 0L
    while (off < tbl$num_rows) {
      consume(tbl$Slice(off, chunk_rows))
      off <- off + chunk_rows
    }
  }

  out_tsv$close()
  if (is.null(pqw)) {
    unlink(tsv_tmp)
    stop("write_bcftools_inputs: the prepared source has no rows.", call. = FALSE)
  }
  pqw$Close()
  .assert_spine_counts(n_input, nonna)

  file.rename(tsv_tmp,   tsv)
  file.rename(spine_tmp, spine)

  colmap <- file.path(work_dir, paste0(stem, ".cols.tsv"))
  utils::write.table(map, colmap, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)

  plan <- file.path(work_dir, paste0(stem, ".route.tsv"))
  utils::write.table(
    rbind(c("route",        route$route),
          c("munge_reference", if (is.na(route$ref_col)) "genome" else "fai"),
          c("needs_lift",   if (route$needs_lift) "yes" else "no"),
          c("build",        route$build),
          c("sample",       stem),
          c("n_input",      format(n_input, scientific = FALSE, trim = TRUE))),
    plan, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

  out <- list(tsv = tsv, colmap = colmap, plan = plan, route = route,
              spine = spine, n_input = n_input)
  if (!is.null(pending_se)) { out$se_pvalue_zero <- se_zero; out$se_pvalue_floored <- se_floored }
  out
}
