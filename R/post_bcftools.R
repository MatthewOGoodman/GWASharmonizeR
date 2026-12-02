
.post_stop <- function(fmt, ...) stop(sprintf(paste0("post_bcftools: ", fmt), ...), call. = FALSE)

.BCFTOOLS_TO_MAIN <- c(
  CHROM       = "CHR",
  POS         = "POS",
  ID          = "source_row",
  REF         = "NEA",
  ALT         = "EA",
  FILTER      = "munge_filter",
  SWAP        = "lift_swap",
  FLIP        = "lift_flip_strand",
  SRC_REF_ALT = "SRC_REF_ALT",
  ES          = "BETA_bcftools",
  AF          = "FRQ_bcftools")

.emitted_types <- function() {
  list(
    CHR = arrow::utf8(), POS = arrow::float64(), source_row = arrow::int32(),
    NEA = arrow::utf8(), EA = arrow::utf8(),
    munge_filter = arrow::utf8(), lift_swap = arrow::utf8(), lift_flip_strand = arrow::utf8(),
    SRC_REF_ALT = arrow::utf8(), BETA_bcftools = arrow::float64(),
    FRQ_bcftools = arrow::float64())
}

.POST_CHUNK_ROWS <- 250000L

#' Read the flat file's header and map it onto the emitted names.
#'
#' `bcftools query -HH` writes one header line in which the first name carries a leading `#`
#' and each FORMAT tag carries the sample name as a prefix. Both are stripped.
#'
#' The header is read by name because the alternative, `-u`, prints `.` for a tag the header
#' does not define rather than aborting, so a mistyped tag would yield a column of dots. With
#' `-HH` the mistyped tag appears in the header under its own name and the lookup fails.
#' @keywords internal
read_bcftools_flat_header <- function(path, sample) {
  con <- file(path, "r")
  on.exit(close(con), add = TRUE)
  hdr <- readLines(con, n = 1L, warn = FALSE)
  if (!length(hdr) || !nzchar(hdr)) .post_stop("%s is empty -- bcftools wrote no header", path)

  raw <- strsplit(sub("^#", "", hdr), "\t", fixed = TRUE)[[1]]
  pre <- paste0(sample, ":")
  raw <- ifelse(startsWith(raw, pre), substring(raw, nchar(pre) + 1L), raw)

  unknown <- setdiff(raw, names(.BCFTOOLS_TO_MAIN))
  if (length(unknown)) {
    .post_stop(paste0("the flat header carries %s, which has no main-pipeline name.\n",
                "  Either the format string gained a tag or one is misspelled -- a ",
                "misspelling reaches here because `-u` prints dots rather than failing.\n",
                "  header was: %s"),
         paste(sQuote(unknown), collapse = ", "), paste(raw, collapse = ", "))
  }
  unname(.BCFTOOLS_TO_MAIN[raw])
}

#' The variants `bcftools norm` reported as disagreeing with the reference genome.
#'
#' @param path The normalise log, or NULL.
#' @return NULL when there is no log. Otherwise a data frame of the reported variants, keyed on
#'   `CHR`, `POS` and `NEA` and carrying `genome_REF` and `genome_allele_mismatch`; zero rows
#'   when the log reported none.
#' @details Under `-c w`, `bcftools norm` warns and keeps a reference-mismatched row, so
#'   `mismatch_removed` in its own summary stays at zero and the only per-variant record is one
#'   line of stderr.
#'
#'   The resulting flag is three-valued. No log means the check left no record, so the flag is
#'   NA: unchecked and checked-clean are different claims. A log reporting no mismatch means the
#'   check ran and found none, which is FALSE for every row. A reported variant is TRUE.
#'
#'   The key is chromosome, position and reference allele, because the reported line carries no
#'   variant identifier. Where normalisation split a site into several rows the key matches all
#'   of them.
#' @keywords internal
.read_norm_mismatches <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  ln <- readLines(path, warn = FALSE)
  ln <- ln[startsWith(ln, "REF_MISMATCH\t")]
  if (!length(ln)) {
    return(data.frame(CHR = character(0), POS = numeric(0),
                      NEA = character(0), genome_REF = character(0),
                      stringsAsFactors = FALSE))
  }
  f <- do.call(rbind, strsplit(ln, "\t", fixed = TRUE))
  unique(data.frame(CHR = f[, 2], POS = suppressWarnings(as.numeric(f[, 3])),
                    NEA = f[, 4], genome_REF = f[, 5],
                    genome_allele_mismatch = TRUE, stringsAsFactors = FALSE))
}

#' The row ordinals in one of bcftools' removal lists.
#'
#' @param path The gate list or the rejection list, or NULL.
#' @param category The removal label to carry on each row.
#' @return A data frame of `source_row` and `category`; zero rows when the list is absent or
#'   empty.
#' @details An absent or empty list is not an error. A native-GRCh38 source runs no lift and so
#'   has no rejection list, and a source whose alleles all agree with the genome has an empty
#'   gate list. Both mean that step removed no rows.
#'
#'   The result is a frame rather than a vector because it is joined on `source_row`, carrying
#'   the removal label with the row as every other removal fact in this stage does.
#'
#'   The gate list has two columns, the ordinal and FILTER, and the rejection list one. Taking
#'   the first column of a parsed table covers both, so the caller need not say which it passed.
#' @keywords internal
.read_bcftools_removed <- function(path, category) {
  empty <- data.frame(source_row = integer(0), qc_removed = character(0),
                      stringsAsFactors = FALSE)
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(empty)
  if (file.size(path) == 0L) return(empty)
  d <- readr::read_tsv(path, col_names = FALSE, progress = FALSE,
                       col_types = readr::cols(.default = readr::col_character()))
  if (!nrow(d)) return(empty)
  data.frame(source_row = suppressWarnings(as.integer(d[[1L]])),
             qc_removed = category, stringsAsFactors = FALSE)
}

#' The frequency catalogue's answer for a chunk's ambiguous indels, joined on.
#'
#' @param q The chunk's lazy query, carrying `CHR`, `POS`, `EA`, `NEA`, `input_indel_ambiguous`
#'   and `file_ref_available`.
#' @param reader The item's `reference_reader()` over the gnomAD asset, or `NULL`.
#' @param tally NULL, or an environment whose `shared` element counts, per chromosome, the keys
#'   the catalogue answered with more than one record in either allele ordering.
#' @return `q` gaining `af_named`, `af_reverse`, `an_named`, `an_reverse`, `nrec_named` and
#'   `nrec_reverse` from the catalogue's PASS records -- NA throughout when the catalogue is
#'   not consulted, which `indel_resolve()` reads as "not computed"; a record count above one
#'   marks a key differing records share.
#' @details Only the rows the ambiguous-indel ladder will ask about are looked up: the ambiguous
#'   indels no file column resolved. They are collected as one frame per chunk and asked of the
#'   reader once per chromosome, which answers both allele orderings in a single lookup. The
#'   reader holds one chromosome of the catalogue at a time, and the lookups do not mark its
#'   records as matched. A chromosome the catalogue should hold and does not stops the run, named
#'   by the reader.
#' @keywords internal
.indel_af_join <- function(q, reader, tally = NULL) {
  none <- function(q) q |> dplyr::mutate(af_named = NA_real_, af_reverse = NA_real_,
                                   an_named = NA_real_, an_reverse = NA_real_,
                                   nrec_named = NA_integer_, nrec_reverse = NA_integer_)
  if (is.null(reader)) return(none(q))
  keys <- q |>
    dplyr::filter(dplyr::coalesce(input_indel_ambiguous, FALSE), !dplyr::coalesce(file_ref_available, FALSE)) |>
    dplyr::select(CHR, POS, EA, NEA) |>
    dplyr::collect()
  keys <- unique(as.data.frame(keys, stringsAsFactors = FALSE))
  if (!nrow(keys)) return(none(q))

  hits <- do.call(rbind, lapply(unique(keys$CHR), function(ch) {
    k <- keys[keys$CHR == ch, , drop = FALSE]
    a <- reader$lookup(ch, data.frame(POS = k$POS, REF = k$NEA, ALT = k$EA, stringsAsFactors = FALSE),
                       reverse = TRUE, mark = FALSE)
    data.frame(CHR = k$CHR, POS = as.numeric(k$POS), EA = k$EA, NEA = k$NEA,
               af_named = as.numeric(a$af), af_reverse = as.numeric(a$af_rev),
               an_named = as.numeric(a$an), an_reverse = as.numeric(a$an_rev),
               nrec_named = as.integer(a$nrec), nrec_reverse = as.integer(a$nrec_rev),
               stringsAsFactors = FALSE)
  }))
  if (!is.null(tally)) {
    for (ch in unique(hits$CHR)) {
      h <- hits$CHR == ch
      tally$shared[[ch]] <- (if (ch %in% names(tally$shared)) tally$shared[[ch]] else 0) +
        sum(hits$nrec_named[h] > 1L | hits$nrec_reverse[h] > 1L)
    }
  }
  hits <- hits[hits$nrec_named > 0L | hits$nrec_reverse > 0L, , drop = FALSE]
  if (!nrow(hits)) return(none(q))
  q |> dplyr::left_join(arrow::arrow_table(hits), by = c("CHR", "POS", "EA", "NEA"))
}

#' Assemble one source file's delivered table from bcftools' output
#'
#' Rejoins the per-chromosome records bcftools wrote onto the spine [pre_bcftools()] wrote,
#' resolves allele orientation, records a verdict for each QC step, and writes the delivered
#' table. Every source row is accounted for: a row bcftools removed, or one a verdict rejects,
#' appears in the parquet and in `out_dropped` rather than being silently absent.
#'
#' @details
#' Each QC step writes a verdict column rather than removing rows. A verdict is NA where the step
#' passed the row and a label where it did not. `placement_drop` carries the rows bcftools removed
#' and always binds, since such a row has no GRCh38 position for the table to hold. `gate_drop`
#' carries the gate's verdict and is emitted whether or not a gate was supplied, so the delivered
#' schema does not depend on how the function was called. `filter_cols` names the columns that
#' bind, and the delivered table is the rows where every binding verdict is NA.
#'
#' `checkpoint` is called at this stage's boundaries, once per chromosome, and every
#' `checkpoint_every` chunks between. The milestone names are informational: log them rather than
#' branching on them, since a name may be added or renamed without notice. An error thrown inside
#' the hook aborts the run.
#'
#' @param flat_paths The flat tables `bcftools query` wrote, one per chromosome, named by contig
#'   and in the order to write them.
#' @param sample The sample name the FORMAT columns are prefixed with.
#' @param spine_path The spine [pre_bcftools()] wrote.
#' @param out_tsv,out_parquet The files to write; at least one. The parquet holds every source row
#'   with every verdict column, the TSV the delivered rows.
#' @param out_dropped NULL, or a `.tsv.gz` to receive every source row the delivered table does
#'   not hold, with its identity and one column per verdict. Its row count must equal the rows
#'   read minus the rows delivered, or the run stops.
#' @param gated_path,rejected_path,norm_log The removal lists and the normalise log bcftools
#'   wrote. Absent is ordinary: either that step removed no rows, or no record of the check was
#'   kept.
#' @param gate NULL, or a function of one chunk's data frame returning `list(pass, labels,
#'   tally)`. `pass` is one logical column per selection, in the gate's order; `labels` optionally
#'   maps a selection to the problem a failing row has; `tally$rows` carries `parameter` and
#'   `n_fail` per selection. A `keep` element is not read, because keeping a row is the
#'   conjunction over `pass`.
#' @param filter_cols The verdict columns that bind. Defaults to `"gate_drop"` when a gate is
#'   given and to none when it is not. `character(0)` delivers every placeable row with its
#'   verdicts recorded, which inspects a verdict rather than applying it. A name that no step
#'   writes is refused before anything is read.
#' @param reader A [reference_reader()] over the frequency catalogue, opened on the ancestry's
#'   columns, or NULL.
#' @param hooks Caller-supplied QC steps, run in list order after the gate. Each is
#'   `list(new_cols, rules)`: `new_cols` is a named list of functions of `(d, keep_so_far)`
#'   returning a vector or a data frame, and `rules` is a named list keyed by the hook's verdict
#'   columns, mapping each label that column can write to its rule text. `keep_so_far` is supplied
#'   by this function and a hook must not reconstruct it, since it changes with `filter_cols`.
#' @param chunk_rows bcftools records per chunk, the unit the memory bound is measured against.
#' @param chrx_factor Multiplies BETA and SE of every GRCh38 chrX row outside the pseudoautosomal
#'   regions, which puts non-PAR chrX effects on the male 0/2 coding scale. Applied before the
#'   gate and the hooks; Z and P are unchanged. 1, the default, changes nothing. Which factor a
#'   stratum takes is the caller's rule.
#' @param checkpoint_every Chunks between periodic `checkpoint` calls. It paces `checkpoint` and
#'   changes nothing this function computes or writes.
#' @param checkpoint A function of `(stage, n = NA)` called at named milestones, for a progress
#'   line or a resource trace; its return value is ignored. `n` is the row count at that point, or
#'   NA where there is none. The default does nothing.
#' @return A list of the paths written and the counts a caller records as provenance.
#' @seealso [pre_bcftools()] for the stage that writes what bcftools reads,
#'   [alignment_qc_contract()] for the delivered column contract.
#' @export
post_bcftools <- function(flat_paths, sample, spine_path, out_tsv = NULL, out_parquet = NULL,
                          out_dropped = NULL,
                          gated_path = NULL, rejected_path = NULL, norm_log = NULL,
                          gate = NULL,
                          filter_cols = if (is.null(gate)) character(0) else "gate_drop",
                          reader = NULL, hooks = list(),
                          chunk_rows = .POST_CHUNK_ROWS, checkpoint_every = 20L,
                          checkpoint = function(stage, n = NA) invisible(NULL), chrx_factor = 1) {
  if (!is.numeric(chrx_factor) || length(chrx_factor) != 1L || !is.finite(chrx_factor) || chrx_factor <= 0) {
    .post_stop("chrx_factor must be one positive number; got %s", paste(format(chrx_factor), collapse = ", "))
  }
  if (!is.null(gate) && !is.function(gate)) .post_stop("gate must be a function of one chunk, or NULL")
  if (!is.character(filter_cols)) .post_stop("filter_cols must be a character vector of column names")
  .post_check_hooks(hooks)
  if (is.null(out_tsv) && is.null(out_parquet)) .post_stop("at least one of --out-tsv and --out-parquet is required")

  af_tally <- new.env(parent = emptyenv()); af_tally$shared <- c()
  if (!is.character(flat_paths) || !length(flat_paths) || is.null(names(flat_paths))) {
    .post_stop("flat_paths must be a character vector of bcftools tables named by contig, in contig order")
  }
  hdrs <- lapply(flat_paths, read_bcftools_flat_header, sample = sample)
  nm <- hdrs[[1L]]
  if (!all(vapply(hdrs, identical, logical(1), nm))) {
    .post_stop("the per-chromosome bcftools tables carry different headers: %s",
               paste(unique(vapply(hdrs, paste, "", collapse = ","), collapse = " | ")))
  }

  ty <- .emitted_types()
  miss <- setdiff(nm, names(ty))
  if (length(miss)) .post_stop("no declared type for %s", paste(miss, collapse = ", "))
  sch <- do.call(arrow::schema, stats::setNames(ty[nm], nm))

  co <- arrow::CsvConvertOptions$create(null_values = c("", "NA", "."),
                                 strings_can_be_null = TRUE, col_types = sch)
  open_flat <- function(path) {
    arrow::open_delim_dataset(path, delim = "\t", schema = sch, skip = 1L,
                              convert_options = co, quoted_na = FALSE) |>
      dplyr::arrange(POS, NEA, EA, source_row) |>
      dplyr::compute()
  }
  empty_flat <- arrow::Table$create(schema = sch)

  n_spine <- arrow::ParquetFileReader$create(spine_path)$num_rows
  checkpoint("open_inputs", n_spine)

  removed <- rbind(.read_bcftools_removed(rejected_path, "liftover_unplaced"),
                   .read_bcftools_removed(gated_path,    "input_genome_mismatch"))

  removed     <- removed[!duplicated(removed$source_row), , drop = FALSE]
  removed_tbl <- if (nrow(removed)) arrow::arrow_table(removed) else NULL

  mm     <- .read_norm_mismatches(norm_log)
  mm_tbl <- if (!is.null(mm) && nrow(mm)) arrow::arrow_table(mm) else NULL

  chunk_query <- function(sp_chunk, ds_chunk) {

    q <- sp_chunk |> dplyr::left_join(ds_chunk, by = "source_row") |>
      dplyr::mutate(FRQ_bcftools = ifelse(af_published, FRQ_bcftools, NA_real_)) |>
      dplyr::select(-af_published)
    q <- allele_attributes(q)

    q <- q |> dplyr::mutate(
      EA_bcftools  = EA,
      NEA_bcftools = NEA,
      input_indel_ambiguous = dplyr::if_else(is.na(EA), NA, dplyr::coalesce(munge_filter == "IFFY", FALSE)),
      .len_sent = nchar(A1_sent) - nchar(A2_sent),
      .moved = dplyr::if_else(.len_sent != 0L, nchar(EA) - nchar(NEA) == -.len_sent, A1_sent == NEA),
      frq_alt = dplyr::if_else(dplyr::coalesce(.moved, FALSE), 1 - FRQ_sent, FRQ_sent)) |>
      dplyr::select(-.len_sent, -.moved)
    q <- .indel_af_join(q, reader, af_tally)
    q <- indel_resolve(q) |> dplyr::select(-frq_alt)
    q <- q |> dplyr::mutate(SNP = !!mint_variant_name_expr(CHR, POS, NEA, EA))

    q <- if (!is.null(removed_tbl)) {
      q |> dplyr::left_join(removed_tbl, by = "source_row")
    } else {
      q |> dplyr::mutate(qc_removed = NA_character_)
    }

    q <- q |>
      dplyr::mutate(qc_category = dplyr::case_when(
        !is.na(EA)          ~ NA_character_,
        !is.na(qc_removed)  ~ qc_removed,
        TRUE                ~ "removed_unattributed")) |>
      dplyr::select(-qc_removed)

    q <- if (is.null(mm)) {
      q |> dplyr::mutate(genome_allele_mismatch = NA, genome_REF = NA_character_)
    } else if (is.null(mm_tbl)) {
      q |> dplyr::mutate(genome_allele_mismatch = FALSE, genome_REF = NA_character_)
    } else {
      q |>
        dplyr::left_join(mm_tbl, by = c("CHR", "POS", "NEA")) |>
        dplyr::mutate(genome_allele_mismatch = genome_allele_mismatch %in% TRUE)
    }

    q <- q |> dplyr::mutate(genome_allele_mismatch = ifelse(is.na(EA), NA, genome_allele_mismatch))

    ordered <- c(intersect(.ALIGNMENT_QC_COLS, names(q)),
                 setdiff(names(q), .ALIGNMENT_QC_COLS))
    q |> dplyr::select(dplyr::all_of(ordered))
  }

  if (!is.null(out_tsv)) dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
  if (!is.null(out_parquet)) {
    dir.create(dirname(out_parquet), recursive = TRUE, showWarnings = FALSE)
  }
  counts <- .post_write_chunks(spine_path, flat_paths, open_flat, empty_flat, chunk_query,
                               out_tsv, out_parquet, gate = gate, filter_cols = filter_cols,
                               hooks = hooks, out_dropped = out_dropped, chunk_rows = chunk_rows, checkpoint = checkpoint,
                               checkpoint_every = checkpoint_every, chrx_factor = chrx_factor,
                               before_chunk = function(chr, pos) if (!is.null(reader)) reader$advance(chr, pos),
                               after_contig = function() if (!is.null(reader)) reader$release())

  list(tsv = out_tsv, parquet = out_parquet, dropped = out_dropped, n_dropped = counts$n_dropped,
       columns = c(nm, "SE", "P", "N", "N_CASE", "N_CTRL", "N_EFF",
                   "neff_from_cohort", "INFO", "SNP"),
       n = counts$n_parquet, n_parquet = counts$n_parquet, n_tsv = counts$n_tsv,
       gate_fail = counts$gate_fail, n_mnv_revcomp_pairs = counts$n_mnv_revcomp_pairs,
       drop_report = counts$drop_report, drop_tally = drop_tally(counts$drop_report),
       n_chrx_rescaled = counts$n_chrx_rescaled, n_duplicate_key = counts$n_duplicate_key,
       n_spine_rowgroups_read = counts$n_spine_rowgroups_read,
       n_spine_rowgroups_carried = counts$n_spine_rowgroups_carried,
       reader_stats = if (is.null(reader)) NULL else reader$stats(),
       n_af_shared = if (is.null(reader)) NA_integer_ else counts$n_af_shared,
       af_shared_keys = if (is.null(reader)) NULL else af_tally$shared)
}

.PAR_GRCH38 <- rbind(c(10001, 2781479), c(155701383, 156030895))

#' Put a chunk's non-PAR chrX effects on the 0/2 male coding scale.
#'
#' BETA and SE of every row on chrX outside GRCh38's PAR1 and PAR2 are multiplied by `factor`,
#' so Z and P are unchanged. The delivery is on GRCh38, so the PAR bounds are GRCh38's. A row
#' with no position (a removed source row) is never touched.
#' @param d One chunk. @param factor The stratum's factor (`post_bcftools()`'s `chrx_factor`).
#' @return `list(d, n)`: the chunk, and the number of rows rescaled.
#' @keywords internal
#' @noRd
.chrx_rescale <- function(d, factor) {
  i <- chrx_nonpar(d$CHR, d$POS)
  if (any(i)) {
    d$BETA[i] <- d$BETA[i] * factor
    d$SE[i]   <- d$SE[i] * factor
    if (!is.null(d$BETA_sigfig)) {
      j <- i & !is.na(d$BETA_sigfig) & !is.na(d$BETA)
      if (any(j)) d$BETA[j] <- signif(d$BETA[j], d$BETA_sigfig[j])
    }
  }
  list(d = d, n = sum(i))
}

#' Trim a sent allele pair as `bcftools norm` does: drop the shared last base while both alleles
#' are longer than one base, then the shared first base likewise. NA stays NA. Each pass works
#' only on the rows still eligible, so one long shared affix costs that row, not the chunk.
#' @return list(a1, a2), the trimmed pair.
#' @keywords internal
#' @noRd
.trim_sent_pair <- function(a1, a2) {
  i <- which(!is.na(a1) & !is.na(a2))
  while (length(i)) {
    i <- i[nchar(a1[i]) > 1L & nchar(a2[i]) > 1L &
           substring(a1[i], nchar(a1[i])) == substring(a2[i], nchar(a2[i]))]
    if (!length(i)) break
    a1[i] <- substr(a1[i], 1L, nchar(a1[i]) - 1L)
    a2[i] <- substr(a2[i], 1L, nchar(a2[i]) - 1L)
  }
  i <- which(!is.na(a1) & !is.na(a2))
  while (length(i)) {
    i <- i[nchar(a1[i]) > 1L & nchar(a2[i]) > 1L & substr(a1[i], 1L, 1L) == substr(a2[i], 1L, 1L)]
    if (!length(i)) break
    a1[i] <- substring(a1[i], 2L)
    a2[i] <- substring(a2[i], 2L)
  }
  list(a1 = a1, a2 = a2)
}

#' The parity check's RELATIVE tolerance for an effect bcftools printed as text with 6 significant
#' digits (relative error up to 5e-6). Applied on top of parity_check()'s own absolute floor,
#' which it leaves unchanged, so a sign error is still caught down to |beta| = 5e-7.
#' @keywords internal
#' @noRd
.ES_TEXT_REL_TOL <- 1e-5

#' Which rows are on GRCh38 chrX outside both pseudo-autosomal regions.
#' @param chr Contig names (`X`, `chrX`, any case). @param pos GRCh38 positions.
#' @return A logical vector, FALSE where the position is missing.
#' @keywords internal
chrx_nonpar <- function(chr, pos) {
  chr <- toupper(sub("^chr", "", as.character(chr), ignore.case = TRUE))
  pos <- as.numeric(pos)
  par <- (pos >= .PAR_GRCH38[1, 1] & pos <= .PAR_GRCH38[1, 2]) |
         (pos >= .PAR_GRCH38[2, 1] & pos <= .PAR_GRCH38[2, 2])
  chr %in% "X" & !is.na(pos) & !(par %in% TRUE)
}

#' A multi-base pair whose alleles are each other's reverse complement (GA/TC).
#' @return One logical per row; FALSE where either allele is missing.
#' @keywords internal
#' @noRd
.is_mnv_revcomp <- function(a1, a2) {
  rc <- function(x) vapply(strsplit(chartr("ACGT", "TGCA", x), ""), function(b) paste(rev(b), collapse = ""), "")
  out <- rep(FALSE, length(a1))
  ok  <- !is.na(a1) & !is.na(a2)
  out[ok] <- nchar(a1[ok]) > 1L & nchar(a1[ok]) == nchar(a2[ok]) & a1[ok] == rc(a2[ok])
  out
}

#' The orientation parity check: the sign the returned effect should carry, against the
#' sign it does carry.
#'
#' @param d One batch, carrying the pair, effect and frequency sent to bcftools and the
#'   pair, effect and frequency that came back.
#' @return `d` gaining `orientation_flipped`, `unoriented_reason`, `parity_failed`, and the delivered `BETA` and
#'   `FRQ`: the sent doubles oriented to the canonical pair by the exchange bcftools' pair
#'   reports. bcftools' own single-precision values stay beside them as `BETA_bcftools` and
#'   `FRQ_bcftools`.
#' @details `bcftools +munge` moves the effect allele onto the reference and negates the effect
#'   wherever the genome says the source's effect allele is the reference base, and writes no tag
#'   recording that it did so. A wrong sign there carries a plausible magnitude and a plausible
#'   p-value, so no downstream check can detect it.
#'
#'   The prediction and the test come from different quantities, which is what allows the check
#'   to fail. The alleles predict: comparing the pair sent against the pair returned says whether
#'   the effect allele moved, and so what sign the returned effect should carry. The numbers test
#'   that prediction, `BETA_bcftools` against `BETA_sent`. Building both sides from the alleles
#'   would restate one comparison as two and always agree.
#'
#'   The prediction, composed with any later exchange of our own, is the delivered value. The
#'   sent effect is the source's double; the returned one has passed through a single-precision
#'   field. So `BETA` is the sent effect under the sign bcftools' exchange predicts, negated
#'   again where the ambiguous-indel ladder exchanged the pair afterwards (`freq_swap`), and
#'   `FRQ` is the sent frequency complemented under the same total. bcftools' values are retained
#'   only as the witnesses the parity was tested against, which tests bcftools' exchange alone,
#'   since bcftools knows nothing of ours.
#'
#'   The sent pair exists whether or not a lift ran, so a native-build source is asked the same
#'   question as a lifted one. A tag-derived check does not reach that far: `+munge` writes
#'   nothing when it exchanges a pair, and `SRC_REF_ALT` is written only by
#'   `+liftover --write-src`.
#'
#'   The test is `parity_check()` and its per-row verdict `agree`, one rule for both alignment
#'   implementations. It excludes a zero effect, since negating zero leaves no trace and such a
#'   row agrees with both predictions, and an unresolved exchange. Its tolerance absorbs
#'   bcftools' six-significant-digit text (`.ES_TEXT_REL_TOL`, relative) on top of its own
#'   absolute floor.
#' @keywords internal
.orientation_parity <- function(d) {
  need <- c("A1_sent", "BETA_sent", "FRQ_sent", "prepare_swap")
  miss <- need[vapply(need, function(k) is.null(d[[k]]), logical(1))]
  if (length(miss)) {
    .post_stop(paste0(
      "the spine carries no %s, so the parity has nothing independent to test.\n",
      "  The pair and effect handed to bcftools are the only witness to what bcftools ",
      "did with them;\n  lacking those, a check could only restate the alleles it ",
      "already holds and would agree always."),
      paste(sQuote(miss), collapse = ", "))
  }
  if (is.null(d$strand_inference)) {
    .post_stop("the spine carries no 'strand_inference', so no palindrome can be oriented or refused")
  }

  w_ea  <- if (!is.null(d$EA_bcftools))  d$EA_bcftools  else d$EA
  w_nea <- if (!is.null(d$NEA_bcftools)) d$NEA_bcftools else d$NEA
  a2_raw <- if (is.null(d$A2_sent)) rep(NA_character_, nrow(d)) else d$A2_sent
  tp     <- .trim_sent_pair(d$A1_sent, a2_raw)
  a1     <- tp$a1
  cmp    <- function(x) chartr("ACGT", "TGCA", x)
  single <- nchar(a1) == 1L & nchar(w_ea) == 1L & nchar(w_nea) == 1L
  on_alt <- (a1 == w_ea)  | (single %in% TRUE & cmp(a1) == w_ea)
  on_ref <- (a1 == w_nea) | (single %in% TRUE & cmp(a1) == w_nea)

  palindrome    <- !is.na(w_ea) & on_alt & on_ref
  fwd           <- d$strand_inference %in% "forward"
  lifted_minus  <- if (is.null(d$lift_flip_strand)) rep(FALSE, nrow(d)) else
                     d$lift_flip_strand %in% c("1", "TRUE", "true")
  a1_dest       <- ifelse(lifted_minus & single %in% TRUE, cmp(a1), a1)
  a2 <- tp$a2
  d_sent <- nchar(a1) - nchar(a2)
  d_ret  <- nchar(w_ea) - nchar(w_nea)
  len_alt <- d_sent != 0L & d_ret == d_sent
  len_ref <- d_sent != 0L & d_ret == -d_sent
  bcftools_flip <- ifelse(palindrome %in% TRUE, a1_dest == w_nea,
                   ifelse(on_ref %in% TRUE, TRUE, ifelse(on_alt %in% TRUE, FALSE,
                   ifelse(len_ref %in% TRUE, TRUE, ifelse(len_alt %in% TRUE, FALSE, NA)))))
  split <- if (is.null(d$multiallelic_split)) rep(FALSE, nrow(d)) else d$multiallelic_split %in% TRUE
  mnv_pal <- .is_mnv_revcomp(a1, a2)
  indel_unres <- if (is.null(d$input_indel_ambiguous)) rep(FALSE, nrow(d)) else
    (d$input_indel_ambiguous %in% TRUE) & !(d$file_ref_available %in% TRUE) & !(d$af_available %in% TRUE)

  unmatched <- !is.na(w_ea) & is.na(bcftools_flip)
  untested  <- is.na(w_ea) | (palindrome & !fwd) %in% TRUE | split | mnv_pal | unmatched
  bcftools_flip[untested] <- NA
  d$parity_failed <- !parity_check(as.double(d$BETA_sent),
                                   as.double(d$BETA_bcftools),
                                   bcftools_flip, rel_tol = .ES_TEXT_REL_TOL)$agree
  reasons <- cbind(
    not_placed                    = is.na(w_ea),
    palindrome_strand_not_forward = (palindrome & !fwd) %in% TRUE,
    split_record                  = split,
    mnv_reverse_complement        = mnv_pal,
    alleles_unmatched             = unmatched,
    indel_ambiguous_unresolved    = indel_unres)
  if (nrow(reasons) != nrow(d)) .post_stop("unoriented reasons: %d rows for %d", nrow(reasons), nrow(d))
  reason <- rep(NA_character_, nrow(d))
  for (k in colnames(reasons)) {
    r <- reasons[, k]
    reason[r] <- ifelse(is.na(reason[r]), k, paste(reason[r], k, sep = ";"))
  }
  d$unoriented_reason <- reason

  fs    <- if (is.null(d$freq_swap)) rep(FALSE, nrow(d)) else d$freq_swap %in% TRUE
  total <- xor(bcftools_flip, fs)
  total[!is.na(d$unoriented_reason)] <- NA
  d$BETA <- as.double(ifelse(total %in% TRUE, -d$BETA_sent, d$BETA_sent))
  if (!is.null(d$BETA_sigfig) && any(!is.na(d$BETA_sigfig))) {
    d$BETA_sigfig[!is.na(d$BETA_sigfig)] <- max(d$BETA_sigfig, na.rm = TRUE)
    i <- !is.na(d$BETA_sigfig) & !is.na(d$BETA)
    if (any(i)) d$BETA[i] <- signif(d$BETA[i], d$BETA_sigfig[i])
  }
  d$FRQ  <- as.double(ifelse(total %in% TRUE, 1 - d$FRQ_sent, d$FRQ_sent))

  d$orientation_flipped <- xor(d$prepare_swap, total)

  d[, c(intersect(.ALIGNMENT_QC_COLS, names(d)), setdiff(names(d), .ALIGNMENT_QC_COLS)),
    drop = FALSE]
}

#' The package's category for every row bcftools placed, and the two palindrome attributes it
#' reads.
#'
#' @param d One chunk, after `.orientation_parity()`.
#' @return `d` gaining `is_palindromic` and `strand_available`, with `qc_category` set on every
#'   placed row by `qc_category_of()` -- the one rule both alignment
#'   implementations report by. A row bcftools removed keeps its removal label.
#' @details `is_palindromic` is the package's test on the delivered pair: one base each,
#'   complementary. `strand_available` is TRUE where the file's strand is `forward`, the one
#'   strand under which `.orientation_parity()` resolves a palindrome; a reverse or
#'   undetermined strand leaves the palindrome unresolved, and its category says so. Both are
#'   NA where the row was not placed. Attributes this stage does not compute (backbone
#'   membership, liftover placement, the backbone allele match) read as not checked, so a
#'   placed row reaches the structural categories: `snp_nonpalindrome`, `indel`, a resolved or
#'   unresolved palindrome, and the three ambiguous-indel outcomes.
#' @keywords internal
.qc_view <- function(d) {
  placed <- !is.na(d$EA)
  pal <- nchar(d$EA) == 1L & nchar(d$NEA) == 1L & chartr("ACGT", "TGCA", d$NEA) == d$EA
  d$is_palindromic   <- ifelse(placed, pal %in% TRUE, NA)
  d$strand_available <- ifelse(placed, d$strand_inference %in% "forward", NA)
  cols <- intersect(c(.QC_FLAGS, "file_ref_available"), names(d))
  cat <- qc_category_of(cbind(d[, cols, drop = FALSE], ES = d$BETA_bcftools %||% rep(NA_real_, nrow(d))))
  d$qc_category[placed] <- cat[placed]
  d$RESOLVED_BY_AF       <- resolved_by_af(d$qc_category)
  d[, c(intersect(.ALIGNMENT_QC_COLS, names(d)), setdiff(names(d), .ALIGNMENT_QC_COLS)), drop = FALSE]
}

.post_check_hooks <- function(hooks) {
  if (!is.list(hooks)) .post_stop("hooks must be a list of hooks")
  for (i in seq_along(hooks)) {
    h  <- hooks[[i]]
    at <- names(hooks)[i] %||% ""
    at <- if (nzchar(at)) sprintf("hook '%s'", at) else sprintf("hook %d", i)
    if (!is.list(h)) .post_stop("%s is not a list", at)
    if (!length(h$new_cols) || !is.list(h$new_cols) || is.null(names(h$new_cols)) ||
        !all(nzchar(names(h$new_cols)))) {
      .post_stop("%s must carry new_cols, a non-empty named list of functions", at)
    }
    if (!all(vapply(h$new_cols, is.function, logical(1)))) {
      .post_stop("%s has a new_cols entry that is not a function; a slot holds a function of (d, keep_so_far), and an expression would carry no environment", at)
    }
    if (!is.null(h$rules)) {
      if (!is.list(h$rules) || is.null(names(h$rules)) || !all(nzchar(names(h$rules)))) {
        .post_stop("%s must declare rules as a list keyed by its verdict column(s)", at)
      }
      for (cn in names(h$rules)) {
        r <- h$rules[[cn]]
        if (!is.character(r) || (length(r) && (is.null(names(r)) || !all(nzchar(names(r)))))) {
          .post_stop("%s declares rules for '%s' that are not a named character vector of label -> rule", at, cn)
        }
      }
    }
  }
  invisible(TRUE)
}

.post_hook_verdict_cols <- function(hooks) {
  unlist(lapply(hooks, function(h) names(h$rules)), use.names = FALSE) %||% character(0)
}

.post_hook_at <- function(hooks, i) {
  nm <- names(hooks)[i] %||% ""
  if (nzchar(nm)) sprintf("hook '%s'", nm) else sprintf("hook %d", i)
}

.post_keep <- function(d, binds) {
  Reduce(`&`, lapply(binds, function(cn) is.na(d[[cn]])), init = rep(TRUE, nrow(d)))
}

.post_add <- function(acc, v) {
  for (nm in unique(v)) acc[nm] <- (if (nm %in% names(acc)) acc[[nm]] else 0L) + sum(v == nm)
  acc
}

.post_run_hook <- function(d, hook, keep_so_far, at) {
  for (slot in names(hook$new_cols)) {
    v <- hook$new_cols[[slot]](d, keep_so_far)
    if (is.data.frame(v) || is.list(v)) {
      if (is.null(names(v)) || !all(nzchar(names(v)))) {
        .post_stop("%s slot '%s' returned an unnamed frame; a frame's own column names are what name its columns", at, slot)
      }
      for (cn in names(v)) {
        if (length(v[[cn]]) != nrow(d)) {
          .post_stop("%s slot '%s' returned %d value(s) for column '%s' on a chunk of %d row(s)",
                     at, slot, length(v[[cn]]), cn, nrow(d))
        }
        d[[cn]] <- v[[cn]]
      }
    } else {
      if (length(v) != nrow(d)) {
        .post_stop("%s slot '%s' returned %d value(s) on a chunk of %d row(s)", at, slot, length(v), nrow(d))
      }
      d[[slot]] <- v
    }
  }
  d
}

.TABLE_OMIT <- c("BETA_sent", "BETA_bcftools", "FRQ_sent", "FRQ_bcftools", "POS_in",
                 "SRC_REF_ALT", "A1_sent", "A2_sent", "EA_bcftools", "NEA_bcftools")

.DROPPED_ID_COLS <- c("source_row", "SNP", "CHR", "POS", "CHR_in", "POS_in", "EA_in", "NEA_in")

#' Write both outputs in one pass, one chromosome and one chunk at a time.
#'
#' Nothing here holds more than one chromosome's bcftools table and one chunk's join. Joining the
#' whole spine in one plan would hold it whole, since Acero queues a hash join's probe side.
#'
#' The chromosome tables are walked in the order given, each sorted by position, allele pair and
#' ordinal and sliced into `chunk_rows` records. A slice takes exactly its spine rows, read from
#' the row groups holding its ordinals; the source rows bcftools never returned are written last,
#' in ordinal order. Each chunk is read into one frame, labelled, gated and handed to both
#' writers.
#'
#' `write_csv_arrow()` is not used for the TSV: the pinned arrow's writer takes no compression
#' argument, quotes string fields, and controls its delimiter through a write-options object
#' rather than an argument. A gzip connection opened once and written per batch gives streaming
#' compression without those, and it avoids readr's choice of compression from the file
#' extension, since the connection decides and a `.gz` name cannot then disagree with the stream.
#' @keywords internal
.post_write_chunks <- function(spine_path, flat_paths, open_flat, empty_flat, chunk_query,
                               out_tsv, out_parquet, gate = NULL, filter_cols = character(0),
                               hooks = list(),
                               out_dropped = NULL, chunk_rows = .POST_CHUNK_ROWS,
                               checkpoint = function(stage, n = NA) invisible(NULL),
                               checkpoint_every = 20L, chrx_factor = 1,
                               before_chunk = function(chr, pos) invisible(NULL),
                               after_contig = function() invisible(NULL)) {
  pf      <- arrow::ParquetFileReader$create(spine_path)
  n_spine <- pf$num_rows
  if (n_spine < 1L) .post_stop("the spine %s holds no rows -- Domain A wrote nothing to rejoin", spine_path)
  sr_col <- match("source_row", pf$GetSchema()$names) - 1L
  if (is.na(sr_col)) .post_stop("the spine %s carries no source_row", spine_path)
  rg_lo <- integer(pf$num_row_groups); expect_lo <- 1L
  for (i in seq_len(pf$num_row_groups)) {
    v <- as.vector(pf$ReadRowGroup(i - 1L, column_indices = sr_col)$source_row)
    if (length(v) && !identical(as.integer(v), seq.int(expect_lo, length.out = length(v)))) {
      .post_stop("the spine's ordinals are not 1..%d in order: row group %d does not start at %d and count up",
                 n_spine, i, expect_lo)
    }
    rg_lo[i] <- expect_lo; expect_lo <- expect_lo + length(v)
  }
  if (expect_lo - 1L != n_spine) .post_stop("the spine's ordinals end at %d, not %d", expect_lo - 1L, n_spine)
  seen <- raw(n_spine)

  carried <- NULL; carried_grp <- NA_integer_; n_rg_read <- 0L; n_rg_carried <- 0L
  take_spine <- function(srs) {
    grp <- sort(unique(findInterval(srs, rg_lo)))
    reuse <- !is.na(carried_grp) && carried_grp %in% grp
    fresh <- setdiff(grp, if (reuse) carried_grp else integer(0))
    parts <- list()
    if (reuse) { parts <- list(carried); n_rg_carried <<- n_rg_carried + 1L }
    if (length(fresh)) {
      last <- max(fresh)
      for (g in fresh) {
        t <- pf$ReadRowGroup(g - 1L)
        parts <- c(parts, list(t))
        if (g == last && last == max(grp)) { carried <<- t; carried_grp <<- g }
      }
      n_rg_read <<- n_rg_read + length(fresh)
    }
    whole <- if (length(parts) == 1L) parts[[1]] else do.call(arrow::concat_tables, unname(parts))
    sp <- whole |>
      dplyr::semi_join(arrow::arrow_table(source_row = srs), by = "source_row") |>
      dplyr::compute()
    if (sp$num_rows != length(srs)) {
      .post_stop("the spine holds %d of the %d source row(s) a chunk names", sp$num_rows, length(srs))
    }
    sp
  }

  verdict_cols <- c("placement_drop", "gate_drop", .post_hook_verdict_cols(hooks))
  if (anyDuplicated(verdict_cols)) {
    .post_stop("two steps declare the same verdict column: %s",
               paste(unique(verdict_cols[duplicated(verdict_cols)]), collapse = ", "))
  }
  unknown <- setdiff(filter_cols, verdict_cols)
  if (length(unknown)) {
    .post_stop("filter_cols names %s, which no step writes; the steps declare %s",
               paste(unknown, collapse = ", "), paste(verdict_cols, collapse = ", "))
  }
  if (is.null(gate) && "gate_drop" %in% filter_cols) {
    .post_stop(paste0(
      "filter_cols asks gate_drop to remove rows, but no `gate` was supplied, so it would ",
      "remove none.\n",
      "  gate_drop is emitted either way -- it is part of the declared column contract -- but ",
      "with no gate it is NA on every row. Binding it is therefore a filter that cannot act, ",
      "and neither the delivered table nor the tally would say so: every row is delivered and ",
      "every count closes, exactly as if you had asked for no filter at all.\n",
      "  Either pass a `gate`, or leave filter_cols at its default, which is empty when there ",
      "is no gate."))
  }
  binds <- unique(c("placement_drop", intersect(verdict_cols, filter_cols)))
  drop_n <- stats::setNames(replicate(length(verdict_cols), integer(0), simplify = FALSE), verdict_cols)
  vocab <- list(placement_drop = .BCFTOOLS_REMOVAL_LABELS)
  for (h in hooks) for (cn in names(h$rules)) vocab[[cn]] <- names(h$rules[[cn]])
  gate_order <- NULL; gate_params <- NULL

  con <- if (is.null(out_tsv)) NULL else gzfile(out_tsv, "wb")
  dcon <- if (is.null(out_dropped)) NULL else gzfile(out_dropped, "wb")
  n_dropped <- 0L
  pq <- NULL; sch <- NULL; tsv_names <- NULL; dropped_names <- NULL
  n_all <- 0L; n_kept <- 0L; n_unattributed <- 0L; n_chunk <- 0L
  n_af_shared <- 0L
  n_mnv_rc <- 0L
  n_chrx <- 0L
  gate_fail <- integer(0)

  n_dup <- 0L

  process <- function(sp_chunk, ds_chunk, residual, expected, split_srs = integer(0),
                      multi_pos = numeric(0)) {
    rbr <- arrow::as_record_batch_reader(chunk_query(sp_chunk, ds_chunk))
    if (is.null(sch)) {
      proto <- as.data.frame(arrow::Table$create(schema = rbr$schema))
      proto$multiallelic_split <- logical(0)
      proto$is_multiallelic <- logical(0)
      proto <- .qc_view(.orientation_parity(proto))
      proto$duplicate_key <- logical(0)
      proto$placement_drop <- character(0)
      proto$gate_drop <- character(0)
      for (i in seq_along(hooks)) {
        proto <- .post_run_hook(proto, hooks[[i]], logical(0), .post_hook_at(hooks, i))
      }
      miss <- setdiff(verdict_cols, names(proto))
      if (length(miss)) {
        .post_stop("%s declared as a verdict column but no step wrote it on the zero-row prototype; a hook's `rules` names the columns it writes, so the two disagree",
                   paste(miss, collapse = ", "))
      }
      tsv_names <<- setdiff(names(proto), .TABLE_OMIT)
      sch <<- arrow::as_arrow_table(proto)$schema
      pq <<- if (is.null(out_parquet)) NULL else
        arrow::ParquetFileWriter$create(
          sch, arrow::FileOutputStream$create(out_parquet),
          properties = arrow::ParquetWriterProperties$create(column_names = names(sch)))
      dropped_names <<- c(.DROPPED_ID_COLS, verdict_cols)
      if (!is.null(con)) writeLines(paste(tsv_names, collapse = "\t"), con)
      if (!is.null(dcon)) writeLines(paste(dropped_names, collapse = "\t"), dcon)
    }
    d <- as.data.frame(rbr$read_table())
    if (nrow(d) != expected) {
      .post_stop("a chunk of %d %s came back as %d row(s)", expected,
                 if (residual) "residual source row(s)" else "bcftools record(s)", nrow(d))
    }
    if (!nrow(d)) return(invisible(NULL))
    o <- if (residual) order(d$source_row, method = "radix") else
      order(d$POS, d$NEA_bcftools, d$EA_bcftools, d$source_row, method = "radix", na.last = TRUE)
    d <- d[o, , drop = FALSE]
    rownames(d) <- NULL
    d$multiallelic_split <- if (residual) rep(NA, nrow(d)) else d$source_row %in% split_srs
    d$is_multiallelic <- if (residual) rep(NA, nrow(d)) else d$POS %in% multi_pos
    d <- .qc_view(.orientation_parity(d))
    if (chrx_factor != 1 && !residual) {
      r <- .chrx_rescale(d, chrx_factor); d <- r$d; n_chrx <<- n_chrx + r$n
    }
    d$duplicate_key <- if (residual) rep(NA, nrow(d)) else rep(FALSE, nrow(d))
    if (!is.null(gate) && !residual && nrow(d)) {
      g0 <- gate(d)
      if (is.null(g0$pass)) .post_stop("the gate returned no `pass` matrix, so no row can be labelled with the selection it failed")
      k  <- which(rowSums(!g0$pass) == 0 & !is.na(d$SNP))
      sn <- d$SNP[k]
      if (anyDuplicated(sn)) {
        kk <- k[sn %in% sn[duplicated(sn)]]
        p  <- suppressWarnings(as.numeric(d$P[kk]))
        o  <- kk[order(d$SNP[kk], -p, d$source_row[kk], method = "radix", na.last = TRUE)]
        d$duplicate_key[o[duplicated(d$SNP[o])]] <- TRUE
        n_dup <<- n_dup + sum(d$duplicate_key, na.rm = TRUE)
      }
    }
    d$placement_drop <- if (residual) d$qc_category else rep(NA_character_, nrow(d))
    if (any(is.na(d$placement_drop) == residual)) {
      .post_stop("in a %s chunk of %d row(s), placement_drop is set on %d of them",
                 if (residual) "residual" else "placed", nrow(d), sum(!is.na(d$placement_drop)))
    }

    d$gate_drop <- rep(NA_character_, nrow(d))
    if (!is.null(gate)) {
      g <- gate(d)
      if (is.null(g$pass)) .post_stop("the gate returned no `pass` matrix, so no row can be labelled with the selection it failed")
      fl <- !g$pass
      hit <- if (ncol(fl)) rowSums(fl) > 0 else rep(FALSE, nrow(d))
      lab <- if (!is.null(g$labels)) unname(g$labels[colnames(g$pass)]) else colnames(g$pass)
      if (any(hit)) d$gate_drop[hit] <- lab[max.col(fl[hit, , drop = FALSE], ties.method = "first")]
      if (is.null(gate_order)) {
        gate_order <<- lab; gate_params <<- colnames(g$pass); vocab$gate_drop <<- lab
      }
      for (t in g$tally$rows) {
        nm <- t$parameter
        gate_fail[nm] <<- (if (nm %in% names(gate_fail)) gate_fail[[nm]] else 0L) + t$n_fail
      }
    }
    if (!residual) n_mnv_rc <<- n_mnv_rc + length(unique(d$source_row[do.call(.is_mnv_revcomp, unname(.trim_sent_pair(d$A1_sent, d$A2_sent)))]))

    for (i in seq_along(hooks)) {
      d <- .post_run_hook(d, hooks[[i]], .post_keep(d, intersect(binds, names(d))), .post_hook_at(hooks, i))
    }

    kept <- .post_keep(d, binds)
    lost <- !kept

    if (any(lost)) {
      nl <- sum(lost)
      m  <- vapply(binds, function(cn) !is.na(d[[cn]][lost]), logical(nl))
      dim(m) <- c(nl, length(binds))
      first <- binds[max.col(m, ties.method = "first")]
      for (cn in binds) {
        sel <- which(lost)[first == cn]
        if (length(sel)) drop_n[[cn]] <<- .post_add(drop_n[[cn]], d[[cn]][sel])
      }
    }
    for (cn in setdiff(verdict_cols, binds)) {
      v <- d[[cn]][!is.na(d[[cn]])]
      if (length(v)) drop_n[[cn]] <<- .post_add(drop_n[[cn]], v)
    }

    if (!is.null(dcon) && any(lost)) {
      col <- function(nm) if (is.null(d[[nm]])) rep(NA, nrow(d)) else d[[nm]]
      out <- data.frame(lapply(stats::setNames(dropped_names, dropped_names), col),
                        stringsAsFactors = FALSE, check.names = FALSE)[lost, , drop = FALSE]
      utils::write.table(out, dcon, sep = "\t", quote = FALSE, row.names = FALSE,
                         col.names = FALSE, na = "NA")
      n_dropped <<- n_dropped + nrow(out)
    }

    if (!is.null(pq)) pq$WriteTable(arrow::Table$create(d, schema = sch), chunk_size = nrow(d))
    n_all <<- n_all + nrow(d)
    n_unattributed <<- n_unattributed + sum(d$qc_category %in% "removed_unattributed")
    if (!is.null(d$af_shared)) n_af_shared <<- n_af_shared + sum(d$af_shared %in% TRUE)
    if (!is.null(con) && any(kept)) {
      utils::write.table(d[kept, tsv_names, drop = FALSE], con, sep = "\t", quote = FALSE,
                         row.names = FALSE, col.names = FALSE, na = "NA")
    }
    n_kept <<- n_kept + sum(kept)
    n_chunk <<- n_chunk + 1L
    if (n_chunk == 1L) checkpoint("first_chunk", n_all)
    else if (n_chunk %% checkpoint_every == 0L) checkpoint("write_progress", n_all)
    invisible(NULL)
  }

  for (ctg in names(flat_paths)) {
    tbl <- open_flat(flat_paths[[ctg]])
    n <- tbl$num_rows; off <- 0L
    if (n && length(ch <- unique(as.vector(tbl$CHR))) > 1L) {
      .post_stop("bcftools' table for %s holds %d chromosomes (%s)", ctg, length(ch), paste(utils::head(ch, 3), collapse = ", "))
    }
    split_srs <- tbl |> dplyr::count(source_row) |> dplyr::filter(n > 1L) |>
      dplyr::pull(source_row, as_vector = TRUE)
    multi_pos <- tbl |> dplyr::distinct(POS, NEA, EA) |> dplyr::count(POS) |>
      dplyr::filter(n > 1L) |> dplyr::pull(POS, as_vector = TRUE)
    pos_v <- if (n) as.vector(tbl$POS) else numeric(0)
    while (off < n) {
      len <- min(chunk_rows, n - off)
      while (off + len < n && identical(pos_v[off + len + 1L], pos_v[off + len])) len <- len + 1L
      dch <- tbl$Slice(off, len)
      srs <- sort(unique(as.vector(dch$source_row)))
      if (anyNA(srs) || any(srs < 1L | srs > n_spine)) {
        .post_stop("bcftools returned a record whose ordinal is not a spine row (chromosome %s)", ctg)
      }
      seen[srs] <- as.raw(1L)
      before_chunk(ctg, as.numeric(as.vector(dch$POS[1])))
      process(take_spine(srs), dch, residual = FALSE, expected = len, split_srs = split_srs,
              multi_pos = multi_pos)
      off <- off + len
    }
    rm(tbl)
    after_contig()
    checkpoint(paste0("chromosome_", ctg), n_all)
  }

  residual <- which(seen == as.raw(0L))
  n_residual <- length(residual)
  for (b in split(residual, ceiling(seq_along(residual) / chunk_rows))) {
    process(take_spine(b), empty_flat, residual = TRUE, expected = length(b))
  }

  if (!is.null(con)) close(con)
  if (!is.null(dcon)) {
    close(dcon)
    if (n_dropped != n_all - n_kept) {
      .post_stop("the dropped-rows file holds %d row(s), and %d were read and %d delivered", n_dropped, n_all, n_kept)
    }
  }
  if (!is.null(pq)) pq$Close()
  checkpoint("write_done", n_all)

  if (n_unattributed > 0L) {
    .post_stop(paste0(
      "%d of %d row(s) are in no removal set and came back with no bcftools counterpart.\n",
      "  A source row that is neither aligned nor attributed was dropped by a stage that ",
      "did not report it.\n",
      "  Check that --gated and --rejected name the lists bcftools actually wrote."),
      n_unattributed, n_all)
  }

  rules_of <- function(cn) {
    if (identical(cn, "placement_drop")) return(.BCFTOOLS_REMOVAL_RULES)
    if (identical(cn, "gate_drop")) {
      return(stats::setNames(gate_params %||% character(0), gate_order %||% character(0)))
    }
    for (h in hooks) if (cn %in% names(h$rules)) return(h$rules[[cn]])
    character(0)
  }
  drop_report <- list(
    n_in = n_all, n_delivered = n_kept, binds = binds,
    cols = stats::setNames(lapply(verdict_cols, function(cn) {
      lv    <- vocab[[cn]] %||% character(0)
      extra <- setdiff(names(drop_n[[cn]]), lv)
      if (length(extra)) {
        .post_stop(paste0(
          "'%s' labelled %d row(s) %s, which it did not declare.\n",
          "  The tally is projected onto the declared labels, so an undeclared one would be ",
          "dropped from the counts and the tally would not close."),
          cn, sum(drop_n[[cn]][extra]), paste(sQuote(extra), collapse = ", "))
      }
      list(binds  = cn %in% binds,
           counts = stats::setNames(vapply(lv, function(k) if (k %in% names(drop_n[[cn]])) drop_n[[cn]][[k]] else 0L, integer(1)), lv),
           rules  = rules_of(cn))
    }), verdict_cols))

  if (n_all > 0L && n_kept == 0L) {
    .fired <- function(x) if (length(x <- x[x > 0L])) paste0(names(x), " ", format(x, big.mark = ","), collapse = "; ") else "none"
    .post_stop(paste0(
      "the table would hold none of %d row(s).\n",
      "  A whole-file removal is a defect in the run, not a fact about the source.\n",
      "  Rows each verdict column accounts for:\n%s"),
      n_all,
      paste(vapply(verdict_cols, function(cn) sprintf("    %s%s: %s", cn,
                     if (cn %in% binds) "" else " (does not bind)",
                     .fired(drop_report$cols[[cn]]$counts)), ""), collapse = "\n"))
  }
  drop_tally(drop_report)
  list(n_parquet = n_all, n_tsv = n_kept, gate_fail = gate_fail, n_af_shared = n_af_shared,
       n_mnv_revcomp_pairs = n_mnv_rc, drop_report = drop_report,
       n_spine_rowgroups_read = n_rg_read, n_spine_rowgroups_carried = n_rg_carried,
       n_chrx_rescaled = n_chrx, n_duplicate_key = n_dup,
       n_dropped = if (is.null(out_dropped)) NA_integer_ else n_dropped)
}

#' One unit's removals, every step in the order it ran.
#'
#' The steps are not listed here. The function walks the report's verdict columns in the order
#' they were written and reads each one's declared labels and rules, so a caller's new QC step
#' appears without a change to this function.
#'
#' @param rep `post_bcftools()`'s `drop_report`.
#' @return A data frame, one row per (verdict column, label): `stage` (the verdict column --
#'   `placement_drop` for rows bcftools removed, which have no GRCh38 position and so cannot be
#'   delivered whatever any filter decides; `gate_drop` for the caller's gate; a hook's own column
#'   for a hook), `step` (the label a removed row carries), `rule` (what that label tests),
#'   `n_failed` (rows attributed to this label: for a binding column the rows it is the leftmost
#'   binding column to label, so each removed row is counted once; for a column that does not
#'   bind, every row it labels), `n_removed` (`n_failed` where the column binds, 0 where it does
#'   not) and `n_remaining` (rows left after the step). The last `n_remaining` is the delivered
#'   table; a tally that does not close on it stops the run.
#' @keywords internal
drop_tally <- function(rep) {
  t <- do.call(rbind, lapply(names(rep$cols), function(cn) {
    c0 <- rep$cols[[cn]]
    if (!length(c0$counts)) return(NULL)
    data.frame(stage = cn, step = names(c0$counts),
               rule = unname(c0$rules[names(c0$counts)]) %||% NA_character_,
               n_failed  = as.integer(unname(c0$counts)),
               n_removed = if (isTRUE(c0$binds)) as.integer(unname(c0$counts)) else 0L,
               stringsAsFactors = FALSE)
  }))
  if (is.null(t)) {
    t <- data.frame(stage = character(0), step = character(0), rule = character(0),
                    n_failed = integer(0), n_removed = integer(0), stringsAsFactors = FALSE)
  }
  t$n_remaining <- as.integer(rep$n_in - cumsum(t$n_removed))
  last <- if (nrow(t)) utils::tail(t$n_remaining, 1L) else as.integer(rep$n_in)
  if (last != rep$n_delivered) {
    .post_stop("the drop tally does not close: %d rows less %d removed is %d, but the table holds %d",
               rep$n_in, sum(t$n_removed), last, rep$n_delivered)
  }
  t
}

.BCFTOOLS_REMOVAL_LABELS <- c("input_genome_mismatch", "liftover_unplaced", "removed_unattributed")

.BCFTOOLS_REMOVAL_RULES <- c(
  input_genome_mismatch = "source REF disagrees with the reference genome (bcftools, before the lift)",
  liftover_unplaced     = "no GRCh38 position (bcftools +liftover rejected)",
  removed_unattributed  = "returned by no bcftools stage and named by no removal list")

