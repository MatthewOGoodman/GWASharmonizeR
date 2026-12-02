
#' Mint a variant name.
#'
#' @param chrom,pos,ref,alt Vectors. `pos` may be character (as bcftools emits
#'   it) or numeric.
#' @return `chr<C>:<POS>_<REF>/<ALT>`, `NA` wherever any part is `NA`.
#' @details `format(..., scientific = FALSE, trim = TRUE)` is LOAD-BEARING and
#'   both arguments are. `as.character(1e8)` is `"1e+08"`, which mints a name
#'   that matches nothing and does it silently; and `format()` pads a numeric
#'   vector to a common width by default, so `trim = TRUE` is what stops
#'   `format(c(1, 100))` becoming `"  1"`. A character `pos` is passed through
#'   untouched, which is the bcftools case -- it writes plain integers, so
#'   there is nothing to reformat and no opportunity to reformat it wrongly.
#' @keywords internal
#' @noRd
mint_variant_name <- function(chrom, pos, ref, alt) {
  pos_chr <- if (is.character(pos)) pos else format(pos, scientific = FALSE, trim = TRUE)
  out <- paste0("chr", chrom, ":", pos_chr, "_", ref, "/", alt)
  out[is.na(chrom) | is.na(pos) | is.na(ref) | is.na(alt)] <- NA_character_
  out
}

#' The same grammar, as an arrow expression.
#'
#' @param chrom,pos,ref,alt Bare column names, spliced with `!!` into a verb:
#'   `mutate(df, variant = !!mint_variant_name_expr(CHROM, POS, REF, ALT))`.
#' @return An unevaluated expression; see `rc_expr()`, which is the same pattern.
#' @details An R function inside `mutate()` is not pushed down. Arrow evaluates it in R and
#'   pulls the whole table over to do so, so calling `mint_variant_name()` from a verb
#'   would materialise the frame -- which is the one thing the lazy read exists to prevent.
#'   Two spellings of one grammar is a real cost, and the guard against them diverging is
#'   `test-mint.R`, which runs both over the same fixture and asserts they agree.
#'
#'   The `if_else` is load-bearing rather than defensive. Arrow's `paste0`
#'   deliberately replicates base R and renders a null operand as the STRING `"NA"`, so the
#'   unguarded expression mints `chrNA:NA_NA/NA` for a variant with no coordinates -- a
#'   fabricated identity, and the SAME one on every such row, which METAL then reads as
#'   many occurrences of one marker. It reached 622,373 delivered rows in a sibling
#'   implementation, from exactly this conversion, because the guard sat on the line AFTER
#'   the paste and was not carried across with it.
#'
#'   NO `format()` HERE, and its absence is measured rather than an oversight. The two
#'   arguments that are load-bearing above guard against base R's rendering: `1e8` printing
#'   as `"1e+08"`, and a numeric VECTOR being padded to a common width. Arrow's kernels do
#'   neither -- `as.character`, `format` and `paste0` all return `"100000000"` for 1e8 and
#'   pad nothing -- so a `format()` call here would be a no-op that reads as a safeguard.
#'   The flat file is read all-utf8 in any case, so `pos` arrives as a string.
#' @keywords internal
#' @noRd
mint_variant_name_expr <- function(chrom, pos, ref, alt) {
  chrom <- rlang::enexpr(chrom); pos <- rlang::enexpr(pos)
  ref   <- rlang::enexpr(ref);   alt <- rlang::enexpr(alt)
  rlang::expr(
    dplyr::if_else(
      is.na(!!chrom) | is.na(!!pos) | is.na(!!ref) | is.na(!!alt),
      NA_character_,
      paste0("chr", !!chrom, ":", !!pos, "_", !!ref, "/", !!alt)))
}
