#' GWASharmonizeR: QC and Alignment of GWAS Summary Statistics to GRCh38 with bcftools
#'
#' `GWASharmonizeR` prepares heterogeneous GWAS summary statistics for bcftools, and turns
#' bcftools' output back into one table per source in a fixed column contract, every source
#' row accounted for. One row of an item manifest configures a source.
#'
#' @section Pipeline:
#'
#' \enumerate{
#'   \item `pre_bcftools()`: read the source in bounded blocks, normalise its columns,
#'     derive the non-effect allele, the p-value, the standard error and the effective sample
#'     size, and write the interchange bcftools reads and the spine of columns bcftools does not
#'     carry, in one streamed pass.
#'   \item bcftools `+munge`, the reference-mismatch gate, `+liftover` for a GRCh37 source,
#'     `norm` and `sort` (run by the caller).
#'   \item `post_bcftools()`: one chromosome of bcftools' records at a time, rejoined to
#'     the spine chunk by chunk; orientation from the allele exchange, palindromes by the file's
#'     strand, ambiguous indels by the reference ladder, the categories and attributes, the drop
#'     gate and, where the caller supplies them, its own QC hooks, chunk by chunk.
#' }
#'
#' @section Output:
#'
#' A table and a parquet per source in the alignment-QC column contract (`.ALIGNMENT_QC_COLS`),
#' every placed row with its `qc_category`, and every row bcftools removed with the stage that
#' removed it.
#'
#' @section The public API, and why each part of it is public:
#'
#' **The two stages, and what it takes to call them.** A caller describes one summary-statistics
#' file with [alignment_qc_item()], runs [pre_bcftools()], runs `bcftools` over what that wrote,
#' and runs [post_bcftools()] over what `bcftools` returned. Nothing else is needed to clean a
#' file.
#'
#' **The delivered table's column contract** ([alignment_qc_contract()]) and the arrow schema
#' over a column set ([alignment_qc_schema()]). A caller reading a delivered table parses it
#' under these rather than inferring types from the text. Two functions because the second does
#' the type-to-arrow mapping, which a caller given only the contract would have to repeat.
#'
#' **The windowed allele-frequency reader** ([reference_reader()]), for a caller whose own QC
#' step compares against a frequency reference -- which is what `hooks` in [post_bcftools()] is
#' for.
#'
#' **Variant-representation utilities** ([normalise_indels()]) with the constructors for the
#' arguments they take ([open_reference()], [ref_window_fetcher()]). Without the constructors
#' `normalise_indels()` is unusable from outside: it needs a `fetch_window`, which
#' `ref_window_fetcher()` builds from an `open_reference()`.
#'
#' **The orientation ledger** ([orientation_ledger()]), which takes allele vectors and the swap
#' flags `bcftools` reports.
#'
#' Each of these is exported for the same reason: a caller outside the package's own stages
#' needs it, and reaching in with `:::` is what these exports exist to avoid. All of them are
#' general-purpose -- none knows anything about any particular pipeline, and none carries a path.
#'
#' @section Author:
#'
#' Matthew O. Goodman.
#'
#' @keywords internal
"_PACKAGE"

NULL
