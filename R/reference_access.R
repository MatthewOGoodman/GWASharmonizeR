
#' Open per-build reference sequences
#'
#' @param paths Named character vector or list keyed by build (`"GRCh37"` /
#'   `"GRCh38"`), each naming a BGZF-compressed FASTA with `.fai` and `.gzi`
#'   indexes beside it. A build the caller does not supply is simply unavailable
#'   for verification.
#' @return A `GWASharmonizeR_reference` object: per build, the `FaFile` handle
#'   and a named contig-length vector taken from the `.fai`.
#' @export
open_reference <- function(paths) {
  if (is.null(paths) || !length(paths)) return(NULL)
  if (!requireNamespace("Rsamtools", quietly = TRUE)) {
    stop("open_reference: package 'Rsamtools' is required to read reference FASTA. ",
         "Install it, or omit `reference_fasta` to skip build verification.",
         call. = FALSE)
  }
  paths <- as.list(paths)
  if (is.null(names(paths)) || any(!nzchar(names(paths)))) {
    stop("open_reference: `paths` must be named by build (e.g. GRCh38 = '<file>')",
         call. = FALSE)
  }

  out <- lapply(names(paths), function(build) {
    p <- as.character(paths[[build]])
    if (!file.exists(p)) {
      stop(sprintf("open_reference: [%s] reference not found: %s", build, p),
           call. = FALSE)
    }
    fai <- paste0(p, ".fai")
    if (!file.exists(fai)) {
      stop(sprintf(paste0("open_reference: [%s] no FASTA index at %s. htslib cannot ",
                          "index plain gzip; convert with Rsamtools::bgzip() then ",
                          "Rsamtools::indexFa()."), build, fai),
           call. = FALSE)
    }
    idx <- utils::read.delim(fai, header = FALSE, colClasses = "character",
                             stringsAsFactors = FALSE)
    lens <- stats::setNames(as.numeric(idx[[2]]), idx[[1]])
    list(fa = Rsamtools::FaFile(p), lengths = lens, path = p)
  })
  names(out) <- names(paths)
  structure(out, class = "GWASharmonizeR_reference")
}

.ref_contig <- function(chr, lengths) {
  chr <- as.character(chr)
  known <- names(lengths)
  out <- ifelse(chr %in% known, chr, NA_character_)
  if (anyNA(out)) {
    alt <- ifelse(startsWith(chr, "chr"), sub("^chr", "", chr), paste0("chr", chr))
    out[is.na(out)] <- ifelse(alt[is.na(out)] %in% known, alt[is.na(out)], NA_character_)
  }
  out
}

#' Reference bases at given positions, in ONE batched query
#'
#' Batching is not an optimisation here. A per-variant call measures ~3 hours
#' against 0.3 seconds for the batched form on chr22's indel set, and the scalar
#' version is correct on every unit test -- so the slow form is invisible until
#' it reaches production data.
#'
#' @param reference A `GWASharmonizeR_reference` from [open_reference()].
#' @param build Build key to read (`"GRCh37"` / `"GRCh38"`).
#' @param chr,pos Parallel chromosome and 1-based start vectors.
#' @param width Integer vector (recycled) of bases to read per position.
#' @return An upper-case character vector parallel to `pos`; `NA` where the
#'   contig is unknown or the range falls outside it.
#' @keywords internal
#' @noRd
ref_bases <- function(reference, build, chr, pos, width = 1L) {
  n <- length(pos)
  out <- rep(NA_character_, n)
  if (n == 0L) return(out)
  if (is.null(reference) || is.null(reference[[build]])) return(out)

  r      <- reference[[build]]
  width  <- rep_len(as.integer(width), n)
  pos    <- suppressWarnings(as.numeric(pos))
  contig <- .ref_contig(chr, r$lengths)

  lens  <- unname(r$lengths[contig])
  valid <- !is.na(contig) & !is.na(pos) & !is.na(width) &
           pos >= 1 & width >= 1 & (pos + width - 1) <= lens
  if (!any(valid)) return(out)

  gr <- GenomicRanges::GRanges(
    seqnames = contig[valid],
    ranges   = IRanges::IRanges(start = as.integer(pos[valid]),
                                width = width[valid])
  )
  seqs <- Rsamtools::scanFa(r$fa, gr)
  out[valid] <- toupper(as.character(seqs))
  out
}

#' Which builds this reference can verify
#' @keywords internal
#' @noRd
reference_builds <- function(reference) {
  if (is.null(reference)) character(0) else names(reference)
}
