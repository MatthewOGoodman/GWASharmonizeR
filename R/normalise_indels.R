
#' Are both alleles a plain run of unambiguous ACGT?
#'
#' Runs BEFORE any canonicality test, because the canonicality predicate is pure
#' string comparison and would happily call `-`, `I`/`D` or a symbolic `<DEL>`
#' canonical. Symbolic alleles are measured at 0.52-0.69% of source indel
#' alleles -- three times the non-canonical rate -- so this is the dominant
#' branch by volume, not an edge case.
#'
#' @param ref,alt Parallel character vectors.
#' @return Logical vector; `NA` inputs are `FALSE` (not valid).
#' @keywords internal
#' @noRd
is_valid_allele <- function(ref, alt) {
  !is.na(ref) & !is.na(alt) &
    grepl("^[ACGT]+$", ref) & grepl("^[ACGT]+$", alt)
}

#' Is this allele pair already in canonical form? Reference-free, vectorised.
#'
#' A pair is non-canonical when either trimming arm would fire:
#' \itemize{
#'   \item the alleles share a trailing base (right-trimmable, and the entry
#'         condition for left-alignment); or
#'   \item both are multi-base and share a leading base (left-trimmable).
#' }
#' Neither test reads the reference, so this cheaply partitions the work before
#' any I/O. Callers must gate on `is_valid_allele()` first.
#'
#' @param ref,alt Parallel character vectors of validated alleles.
#' @return Logical vector, `TRUE` where the pair needs no change.
#' @keywords internal
#' @noRd
is_canonical <- function(ref, alt) {
  nr <- nchar(ref); na_ <- nchar(alt)
  right_trimmable <- substr(ref, nr, nr) == substr(alt, na_, na_)
  left_trimmable  <- nr > 1L & na_ > 1L & substr(ref, 1L, 1L) == substr(alt, 1L, 1L)
  !(right_trimmable | left_trimmable)
}

#' Build a window fetcher over an opened reference
#'
#' Adapts `ref_bases()` to the `(chr, start, width)` contract
#' [normalise_indels()] expects. Kept separate so the normaliser itself needs no
#' reference object and its unit suite stays hermetic.
#'
#' @param reference A `GWASharmonizeR_reference` from [open_reference()].
#' @param build Build key to read (`"GRCh37"` / `"GRCh38"`).
#' @return A function of `(chr, start, width)` returning upper-case sequence.
#' @export
ref_window_fetcher <- function(reference, build) {
  force(reference); force(build)
  function(chr, start, width) ref_bases(reference, build, chr, start, width)
}

.normalise_one <- function(pos, ref, alt, win, win_start, max_shift) {
  shifted <- 0L
  repeat {
    nr <- nchar(ref); na_ <- nchar(alt)
    if (substr(ref, nr, nr) != substr(alt, na_, na_)) break

    if (nr == 1L || na_ == 1L) {
      if (pos <= 1L)            return(list(status = "shift_incomplete"))
      if (shifted >= max_shift) return(list(status = "shift_incomplete"))
      if (pos - 1L < win_start) return(list(status = "need_more"))
      b <- substr(win, pos - win_start, pos - win_start)
      if (b == "N" || b == "")  return(list(status = "ambiguous_reference"))
      ref <- paste0(b, ref); alt <- paste0(b, alt)
      pos <- pos - 1L; shifted <- shifted + 1L
      nr <- nr + 1L; na_ <- na_ + 1L
    }
    ref <- substr(ref, 1L, nr - 1L)
    alt <- substr(alt, 1L, na_ - 1L)
  }
  while (nchar(ref) > 1L && nchar(alt) > 1L &&
         substr(ref, 1L, 1L) == substr(alt, 1L, 1L)) {
    ref <- substr(ref, 2L, nchar(ref))
    alt <- substr(alt, 2L, nchar(alt))
    pos <- pos + 1L
  }
  list(status = "ok", pos = pos, ref = ref, alt = alt, shifted = shifted)
}

#' Normalise alleles to canonical left-aligned minimal representation
#'
#' Vectorised over variants, batched over reference reads. Never signals: every
#' outcome is a row-level status, because one unshiftable variant must not abort
#' a file.
#'
#' Statuses: `canonical` (already minimal, untouched), `normalised` (changed),
#' `shift_incomplete` (hit `max_shift` or a contig start), `ambiguous_reference`
#' (consumed base is `N`), `unparseable_allele` (not `[ACGT]+`),
#' `degenerate_ref_eq_alt` (`ref == alt`, which cannot trim to empty and would
#' otherwise left-extend forever -- reported separately from `unparseable_allele`
#' because such a pair IS well-formed, just not a variant).
#'
#' The left flank starts at `window` bases and doubles on rows that exhaust it,
#' never exceeding `max_shift`. It also shrinks to `pos - 1` near a contig start,
#' so a wide window cannot push the request off the contig and return `NA` where
#' a narrow one would have succeeded.
#'
#' @param chr,pos,ref,alt Parallel vectors describing each variant.
#' @param fetch_window A function of `(chr, start, width)` returning upper-case
#'   sequence, one element per input. Injectable so the unit suite needs no
#'   reference genome; [ref_window_fetcher()] builds the production closure.
#' @param window Integer: initial left-flank width.
#' @param max_shift Integer: furthest left-shift permitted before giving up.
#' @return A `data.frame` with `pos`, `ref`, `alt`, `norm_status`, `shifted`,
#'   parallel to the input.
#' @export
normalise_indels <- function(chr, pos, ref, alt, fetch_window,
                             window = 100L, max_shift = 1000L) {
  n <- length(pos)
  out <- data.frame(
    pos         = as.integer(pos),
    ref         = as.character(ref),
    alt         = as.character(alt),
    norm_status = rep(NA_character_, n),
    shifted     = rep(0L, n),
    stringsAsFactors = FALSE
  )
  if (n == 0L) return(out)
  chr <- as.character(chr)

  bad <- !is_valid_allele(out$ref, out$alt)
  out$norm_status[bad] <- "unparseable_allele"

  degen <- is.na(out$norm_status) & out$ref == out$alt
  out$norm_status[degen] <- "degenerate_ref_eq_alt"

  fresh <- is.na(out$norm_status)
  can   <- fresh & is_canonical(out$ref, out$alt)
  out$norm_status[can] <- "canonical"

  todo <- which(is.na(out$norm_status))
  if (!length(todo)) return(out)

  orig_pos <- out$pos
  orig_ref <- out$ref
  orig_alt <- out$alt

  flank <- as.integer(window)
  repeat {
    width <- pmin(flank, out$pos[todo] - 1L)
    start <- out$pos[todo] - width
    wins  <- fetch_window(chr[todo], start, width)

    still <- integer(0)
    for (j in seq_along(todo)) {
      i <- todo[j]
      w <- wins[j]
      if (is.na(w) || width[j] < 1L) { out$norm_status[i] <- "shift_incomplete"; next }
      r <- .normalise_one(out$pos[i], out$ref[i], out$alt[i],
                          win = w, win_start = start[j], max_shift = max_shift)
      if (identical(r$status, "need_more")) { still <- c(still, i); next }
      if (!identical(r$status, "ok")) { out$norm_status[i] <- r$status; next }
      out$pos[i]     <- r$pos
      out$ref[i]     <- r$ref
      out$alt[i]     <- r$alt
      out$shifted[i] <- r$shifted
      out$norm_status[i] <- "ok"
    }

    if (!length(still)) break
    if (flank >= max_shift) { out$norm_status[still] <- "shift_incomplete"; break }
    flank <- min(as.integer(flank * 2L), as.integer(max_shift))
    todo  <- still
  }

  done <- which(out$norm_status == "ok")
  unchanged <- out$pos[done] == orig_pos[done] &
               out$ref[done] == orig_ref[done] &
               out$alt[done] == orig_alt[done]
  out$norm_status[done] <- ifelse(unchanged, "canonical", "normalised")

  keep <- out$norm_status %in% c("unparseable_allele", "degenerate_ref_eq_alt",
                                 "shift_incomplete", "ambiguous_reference")
  out$pos[keep] <- orig_pos[keep]
  out$ref[keep] <- orig_ref[keep]
  out$alt[keep] <- orig_alt[keep]
  out$shifted[keep] <- 0L

  out
}
