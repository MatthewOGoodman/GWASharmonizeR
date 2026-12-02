
#' A reader over the gnomAD asset that holds one chromosome at a time.
#'
#' @param asset_dir The asset directory holding `gnomad.chr<N>/` and its windows list.
#' @param af_col The ancestry's frequency column, e.g. `"AF_nfe"` (`indel_af_column()`).
#' @param an_col The ancestry's allele-number column, e.g. `"AN_nfe"` (`indel_an_column()`).
#' @return A list of functions:
#'   * `lookup(chr, keys, reverse = FALSE)` returns `keys` with `af`, `an` and `nrec` added, in
#'     the keys' row order. `nrec` is the number of distinct (frequency, allele number) pairs
#'     among the asset's PASS records of that variant: 0 where it holds none, 1 where it holds
#'     one (identical duplicates count as one), or 2 and above where differing records share the
#'     key -- then `af` and `an` are NA, and `nrec` is what distinguishes a shared key from an
#'     absent one. With `reverse = TRUE` the same three are added for the reversed ordering
#'     (`REF` and `ALT` exchanged) as `af_rev`, `an_rev`, `nrec_rev`, from the same scan. With
#'     `mark = FALSE` the matched records are not counted toward `not_in_in`, so a lookup made
#'     for some purpose other than the match pass does not change that tally.
#'   * `advance(chr, pos)` tells the reader the walk on `chr` has reached `pos`: every held window
#'     ending before `pos` is released. A call on any other chromosome than the held one does
#'     nothing.
#'   * `release()` drops the held chromosome.
#'   * `stats()` reports loads, strays, side reads, window reads (windows read and discarded),
#'     windows loaded into the hold, the most windows held at once, lookups behind the walk, the PASS records of every chromosome
#'     loaded (`pass_rows`, named by chromosome), per chromosome the looked-up keys that were
#'     shared in either ordering asked (`shared`, a key counted once per lookup that asked it), and
#'     per chromosome the PASS records no lookup matched (`not_in_in`). A stray's matches are
#'     not marked: `not_in_in` is exact for a caller that visits each chromosome once.
#'   `keys` is a data frame of `POS`, `REF`, `ALT`, one chromosome.
#' @export
#' @importFrom data.table := .N
reference_reader <- function(asset_dir, af_col, an_col) {
  if (!dir.exists(asset_dir)) stop(sprintf("reference_reader: no asset at %s", asset_dir), call. = FALSE)
  held_chr <- NULL
  held_w   <- list()
  win      <- NULL
  passed   <- logical(0)
  released <- character(0)
  n_load <- 0L; n_stray <- 0L; n_side <- 0L; n_window <- 0L
  n_wload <- 0L; peak_held <- 0L; n_behind <- 0L
  marked_held <- FALSE
  pass_rows <- c()
  shared    <- c()
  n_absent    <- 0L
  hits      <- raw(0)
  not_in_in <- c()

  chr_label <- function(chr) {
    ch <- toupper(sub("^chr", "", as.character(chr), ignore.case = TRUE))
    if (grepl("^[0-9]+$", ch) && !ch %in% as.character(1:22)) {
      stop(sprintf("reference_reader: chromosome '%s' is not a GRCh38 contig name; X, Y and MT are named by letter", chr),
           call. = FALSE)
    }
    ch
  }
  chr_dir   <- function(ch) file.path(asset_dir, paste0("gnomad.chr", ch))
  windows   <- function(ch) {
    f <- file.path(asset_dir, sprintf("gnomad.chr%s.windows.tsv", ch))
    if (!file.exists(f)) {
      stop(sprintf("reference_reader: the asset %s holds no chromosome %s (no %s)",
                   asset_dir, ch, basename(f)), call. = FALSE)
    }
    utils::read.delim(f, colClasses = c(start = "numeric", end = "numeric",
                                        file = "character", rows = "numeric"))
  }
  project <- function(ds) {
    ds |>
      dplyr::filter(as.character(.data$FILTER) == "PASS") |>
      dplyr::select(POS = "POS", REF = "REF", ALT = "ALT",
                    af = dplyr::all_of(af_col), an = dplyr::all_of(an_col)) |>
      dplyr::mutate(af = as.numeric(.data$af), POS = as.numeric(.data$POS))
  }
  load <- function(ch) {
    w <- windows(ch)
    if (!is.null(held_chr)) not_in_in[[held_chr]] <<- unmatched(held_chr)
    held_w <<- list()
    w$pass <- vapply(w$file, function(f) {
      n <- project(arrow::open_dataset(file.path(chr_dir(ch), f))) |>
        dplyr::summarise(n = dplyr::n()) |> dplyr::collect()
      as.numeric(n$n)
    }, numeric(1), USE.NAMES = FALSE)
    w$offset <- c(0, cumsum(w$pass))[seq_len(nrow(w))]
    win      <<- w
    passed   <<- logical(nrow(w))
    hits     <<- raw(sum(w$pass))
    held_chr <<- ch
    marked_held <<- FALSE
    n_load   <<- n_load + 1L
    pass_rows[[ch]] <<- sum(w$pass)
    invisible(NULL)
  }
  read_window <- function(i) {
    tbl <- project(arrow::open_dataset(file.path(chr_dir(held_chr), win$file[i]))) |> dplyr::compute()
    if (tbl$num_rows != win$pass[i]) {
      stop(sprintf("reference_reader: window %s of chromosome %s holds %d PASS records, counted %d",
                   win$file[i], held_chr, tbl$num_rows, win$pass[i]), call. = FALSE)
    }
    tbl$.rid <- win$offset[i] + seq_len(tbl$num_rows)
    tbl
  }
  load_window <- function(i) {
    held_w[[as.character(i)]] <<- read_window(i)
    n_wload   <<- n_wload + 1L
    peak_held <<- max(peak_held, length(held_w))
  }
  covering <- function(w, p) which(vapply(seq_len(nrow(w)), function(i)
    any(p >= w$start[i] & p <= w$end[i], na.rm = TRUE), logical(1)))
  advance <- function(chr, pos) {
    ch <- tryCatch(chr_label(chr), error = function(e) NA_character_)
    if (is.na(ch) || !identical(ch, held_chr) || !is.finite(pos)) return(invisible(NULL))
    gone <- which(!passed & win$end < pos)
    passed[gone] <<- TRUE
    held_w[as.character(gone)] <<- NULL
    invisible(NULL)
  }
  join_slice <- function(keys, slice_q, ch, reverse = FALSE) {
    pos <- as.numeric(keys$POS); ref <- as.character(keys$REF); alt <- as.character(keys$ALT)
    ks <- paste(pos, ref, alt, sep = "\t")
    first <- !duplicated(ks)
    map <- match(ks, ks[first])
    nu <- sum(first)
    up <- pos[first]; ur <- ref[first]; ua <- alt[first]
    kt <- if (reverse) {
      arrow::arrow_table(POS = c(up, up), REF = c(ur, ua), ALT = c(ua, ur),
                         .k = rep(seq_len(nu), 2L), .rd = rep(0:1, each = nu))
    } else {
      arrow::arrow_table(POS = up, REF = ur, ALT = ua, .k = seq_len(nu), .rd = rep(0L, nu))
    }
    m <- dplyr::inner_join(slice_q, kt, by = c("POS", "REF", "ALT")) |>
      dplyr::select(dplyr::any_of(c(".k", ".rd", "af", "an", ".rid"))) |> dplyr::collect()
    m <- data.table::as.data.table(m)
    d <- unique(m[, c(".k", ".rd", "af", "an")])
    d[, nrec := .N, by = c(".k", ".rd")]
    d <- d[!duplicated(d[, c(".k", ".rd")])]
    d[nrec > 1L, `:=`(af = NA_real_, an = NA_integer_)]
    answer <- function(rd) {
      a <- d[d$.rd == rd]
      af <- rep(NA_real_, nu); an <- rep(NA_integer_, nu); nr <- integer(nu)
      af[a$.k] <- signif(as.numeric(a$af), 6L); an[a$.k] <- as.integer(a$an); nr[a$.k] <- a$nrec
      list(af = af[map], an = an[map], nrec = nr[map], n_shared = sum(a$nrec > 1L))
    }
    out <- keys
    a0 <- answer(0L)
    out$af <- a0$af; out$an <- a0$an; out$nrec <- a0$nrec
    if (reverse) {
      a1 <- answer(1L)
      out$af_rev <- a1$af; out$an_rev <- a1$an; out$nrec_rev <- a1$nrec
    }
    n_sh <- if (reverse) sum(a0$nrec > 1L | a1$nrec > 1L) else a0$n_shared
    shared[[ch]] <<- (if (ch %in% names(shared)) shared[[ch]] else 0) + n_sh
    attr(out, "rid") <- if (".rid" %in% names(m)) m$.rid[m$.rd == 0L] else integer(0)
    out
  }

  none <- function(keys, reverse) {
    n <- nrow(keys)
    keys$af <- rep(NA_real_, n); keys$an <- rep(NA_integer_, n); keys$nrec <- integer(n)
    if (reverse) { keys$af_rev <- keys$af; keys$an_rev <- keys$an; keys$nrec_rev <- keys$nrec }
    keys
  }

  lookup <- function(chr, keys, reverse = FALSE, mark = TRUE) {
    ch <- chr_label(chr)
    if (!nrow(keys)) return(none(keys, reverse))
    lo <- min(as.numeric(keys$POS), na.rm = TRUE); hi <- max(as.numeric(keys$POS), na.rm = TRUE)
    if (!is.finite(lo)) return(none(keys, reverse))
    if (identical(ch, held_chr)) {
      p    <- as.numeric(keys$POS)
      need <- covering(win, p)
      if (!length(need)) return(none(keys, reverse))
      boundary <- max(need)
      if (any(passed[need])) n_behind <<- n_behind + 1L
      out <- none(keys, reverse); rid <- integer(0)
      for (i in need) {
        sel <- which(p >= win$start[i] & p <= win$end[i])
        tbl <- held_w[[as.character(i)]]
        if (is.null(tbl)) {
          if (i == boundary && !passed[i]) {
            load_window(i); tbl <- held_w[[as.character(i)]]
          } else {
            n_window <<- n_window + 1L; tbl <- read_window(i)
          }
        }
        part <- join_slice(keys[sel, , drop = FALSE], tbl, ch, reverse)
        for (cn in setdiff(names(part), names(keys))) out[[cn]][sel] <- part[[cn]]
        rid <- c(rid, attr(part, "rid"))
      }
      if (mark) {
        rid <- rid[!is.na(rid)]
        hits[rid] <<- as.raw(1L); marked_held <<- TRUE
      }
      return(out)
    }
    from_windows <- function() {
      w <- windows(ch)
      p <- as.numeric(keys$POS)
      take <- w$file[vapply(seq_len(nrow(w)), function(i)
        any(p >= w$start[i] & p <= w$end[i], na.rm = TRUE), logical(1))]
      n_window <<- n_window + length(take)
      if (!length(take)) return(none(keys, reverse))
      out <- join_slice(keys, project(arrow::open_dataset(file.path(chr_dir(ch), take))) |>
                          dplyr::filter(.data$POS >= lo, .data$POS <= hi), ch, reverse)
      attr(out, "rid") <- NULL
      out
    }
    if (ch %in% released) {
      n_stray <<- n_stray + 1L
      return(from_windows())
    }
    if (!dir.exists(chr_dir(ch))) {
      if (ch %in% c(as.character(1:22), "X")) {
        stop(sprintf("reference_reader: the asset %s holds no chromosome %s, which the input carries",
                     asset_dir, ch), call. = FALSE)
      }
      n_absent <<- n_absent + nrow(keys)
      return(none(keys, reverse))
    }
    if (!mark && marked_held) {
      n_side <<- n_side + 1L
      return(from_windows())
    }
    if (!is.null(held_chr)) released <<- union(released, held_chr)
    load(ch)
    lookup(ch, keys, reverse, mark)
  }

  unmatched <- function(ch) as.numeric(pass_rows[[ch]] - sum(hits != as.raw(0L)))

  release <- function() {
    if (!is.null(held_chr)) not_in_in[[held_chr]] <<- unmatched(held_chr)
    if (!is.null(held_chr)) released <<- union(released, held_chr)
    held_w <<- list(); win <<- NULL; passed <<- logical(0)
    held_chr <<- NULL; marked_held <<- FALSE
    invisible(NULL)
  }
  stats <- function() list(held = held_chr, loads = n_load, strays = n_stray, side_reads = n_side,
                           window_reads = n_window, windows_loaded = n_wload,
                           peak_windows_held = peak_held, behind_walk = n_behind,
                           released = released, absent_keys = n_absent,
                           pass_rows = unlist(pass_rows), shared = unlist(shared),
                           not_in_in = unlist(c(not_in_in, if (!is.null(held_chr))
                             stats::setNames(list(unmatched(held_chr)), held_chr))))
  list(lookup = lookup, advance = advance, release = release, stats = stats)
}
