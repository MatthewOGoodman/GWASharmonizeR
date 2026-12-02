
.QC_FLAGS <- c(
  "non_autosome", "input_REF_eq_ALT", "is_valid_allele", "canonical_allele_invalid",
  "is_mnv", "is_indel",
  "input_allele_mismatch", "or_missing", "or_nonpositive",
  "genome_allele_mismatch", "input_indel_ambiguous",
  "multiallelic_split",
  "is_multiallelic",
  "is_palindromic",
  "strand_available", "af_available"
)

.ALIGNMENT_QC_COLS <- c(
  "SNP", "CHR", "POS", "EA", "NEA", "EA_in", "NEA_in", "BETA", "BETA_sigfig", "SE", "P",
  "N", "N_CASE", "N_CTRL", "N_EFF", "neff_from_cohort", "FRQ", "INFO", "MAC",
  "qc_category", "RESOLVED_BY_AF", .QC_FLAGS,
  "placement_drop", "gate_drop",
  "CHR_in", "POS_in",
  "source_row",
  "prepare_swap", "lift_swap", "freq_swap", "lift_flip_strand",
  "orientation_flipped",
  "unoriented_reason",
  "genome_REF"
)

.ALIGNMENT_QC_TYPES <- c(
  SNP = "string", CHR = "string", POS = "double", EA = "string", NEA = "string",
  EA_in = "string", NEA_in = "string", BETA = "double", BETA_sigfig = "int32", SE = "double", P = "double",
  N = "double", N_CASE = "double", N_CTRL = "double", N_EFF = "double",
  neff_from_cohort = "bool", FRQ = "double", INFO = "double", MAC = "double",
  qc_category = "string", RESOLVED_BY_AF = "int32",
  stats::setNames(rep("bool", length(.QC_FLAGS)), .QC_FLAGS),
  placement_drop = "string", gate_drop = "string",
  CHR_in = "string", POS_in = "int32",
  source_row = "int32", prepare_swap = "bool",
  lift_swap = "string", freq_swap = "bool", lift_flip_strand = "string",
  orientation_flipped = "bool", unoriented_reason = "string", genome_REF = "string")

#' The delivered table's column contract
#'
#' Every column [post_bcftools()] declares, and the type it is written at. A caller reading a
#' delivered table parses it under this rather than inferring types from the text, which is
#' what makes a genomic position arrive as a number rather than as whatever its first few
#' thousand rows happen to look like.
#'
#' A caller's own QC step may add columns of its own (see `hooks` in [post_bcftools()]); those
#' are the caller's to declare and are absent here, which is why [alignment_qc_schema()] types
#' an unlisted column as a string rather than refusing it.
#'
#' @return A named character vector: column name -> one of `"string"`, `"double"`,
#'   `"int32"`, `"bool"`.
#' @seealso [alignment_qc_schema()], which turns a column set into the arrow schema.
#' @export
alignment_qc_contract <- function() .ALIGNMENT_QC_TYPES

#' The arrow schema a delivered table's text is parsed under.
#'
#' @param nms The table's column names, in file order.
#' @return An arrow `Schema` over `nms`: the declared type of each column the contract names
#'   ([alignment_qc_contract()]), a string for any other.
#' @seealso [alignment_qc_contract()]
#' @export
alignment_qc_schema <- function(nms) {
  ty <- list(string = arrow::utf8(), double = arrow::float64(), int32 = arrow::int32(),
             bool = arrow::boolean())
  do.call(arrow::schema, stats::setNames(lapply(nms, function(h) {
    t <- .ALIGNMENT_QC_TYPES[h]
    if (is.na(t)) arrow::utf8() else ty[[t]]
  }), nms))
}

#' The attributes that are pure functions of the chromosome and the two allele pairs.
#'
#' @details One definition serves both implementations of the alignment stage, which is why
#'   this is a function rather than a block inside `assemble_output()`. The bcftools-only
#'   lane emits the same six columns under the same names, and the METAL drop gate
#'   (`shared_helpers/lib/drop_gate.R`) selects on five of them, so a second copy of these
#'   expressions would be free to drift from the one the gate was written against.
#'
#'   Every expression is a dplyr verb, so it pushes down on an arrow query and runs as-is on a
#'   data frame: a caller may apply it lazily per chunk, or this stage to a materialised frame.
#'   `non_autosome` splices the autosome set as a value, which arrow evaluates as a literal; a
#'   column symbol would not push down.
#'
#'   SNV / MNV / indel partition well-formed pairs exhaustively and exclusively: `is_indel` is
#'   length-CHANGING -- its true definition -- rather than the `nchar > 1` proxy, which swept
#'   MNVs in, read "<DEL>" as an indel and "-" as a SNV. These live here, not in derive_nea,
#'   because that stage is conditional on source shape and every source must carry these.
#'
#'   `is_valid_allele` tests what the SOURCE published (`EA_in`, `NEA_in`);
#'   `canonical_allele_invalid` tests what the pipeline MINTED (`EA`, `NEA`). They diverge on
#'   exactly the case that motivated the second: `+liftover` writes `REF = N` where GRCh38
#'   has an ambiguous base at the lifted position, so a source whose own alleles were fine
#'   emits a variant naming a site the genome does not define, and checking only the input
#'   pair reports such a row as valid. NA where there is no minted pair (SPEC s14 invariant
#'   4): a row the stages removed has no canonical alleles, so "invalid" would assert a check
#'   that never ran.
#'
#' @param df A data frame or arrow query carrying `CHR`, `EA_in`, `NEA_in`, `EA`, `NEA`.
#' @return `df` gaining `non_autosome`, `input_REF_eq_ALT`, `is_valid_allele`, `is_mnv`,
#'   `is_indel` and `canonical_allele_invalid`. No rows removed.
#' @keywords internal
#' @noRd
allele_attributes <- function(df) {
  df <- dplyr::mutate(df, non_autosome = !(CHR %in% !!as.character(1:22)))

  df <- dplyr::mutate(df,
    .ok              = grepl("^[ACGT]+$", EA_in) & grepl("^[ACGT]+$", NEA_in),
    input_REF_eq_ALT = EA_in == NEA_in)
  df <- dplyr::mutate(df,
    is_valid_allele  = .ok,
    is_mnv           = dplyr::if_else(.ok, nchar(EA_in) == nchar(NEA_in) & nchar(EA_in) > 1L, NA),
    is_indel         = dplyr::if_else(.ok, nchar(EA_in) != nchar(NEA_in), NA))
  df <- dplyr::mutate(df, canonical_allele_invalid = dplyr::if_else(
    is.na(EA) | is.na(NEA), NA,
    !(grepl("^[ACGT]+$", EA) & grepl("^[ACGT]+$", NEA))))

  dplyr::select(df, -dplyr::any_of(".ok"))
}

.RESOLVED_BY_AF_CATEGORIES <- c("snp_palindrome_resolved_af", "indel_ambiguous_resolved_af")

#' `RESOLVED_BY_AF`: 1 where a row's orientation was settled by allele frequency, else 0.
#'
#' An integer rather than a flag because a meta-analysis SUMS it across cohorts (METAL's
#' `CUSTOMVARIABLE`), so a meta row says how many of its inputs leaned on a frequency rather
#' than on the reference genome. A consumer that cannot accept such an orientation (MR) drops
#' the row where the count is above 0. Never NA: a row bcftools removed carries its removal
#' label as its category, and reads 0.
#' @param qc_category The category column.
#' @return An integer vector of 0 and 1.
#' @keywords internal
#' @noRd
resolved_by_af <- function(qc_category) as.integer(qc_category %in% .RESOLVED_BY_AF_CATEGORIES)

#' The one definition of `qc_category`, applied by [post_bcftools()]. An attribute
#' the caller's frame does not carry reads as NA -- not checked -- and an NA condition never
#' selects a branch, so a route that computes fewer attributes reaches a coarser category, never
#' a wrong one.
#' @param df A data frame carrying any of `.QC_FLAGS`, `file_ref_available` and `ES`.
#' @return A character vector, one label per row.
#' @keywords internal
#' @noRd
qc_category_of <- function(df) {
  for (k in setdiff(c(.QC_FLAGS, "file_ref_available"), names(df))) df[[k]] <- rep(NA, nrow(df))
  if (!"ES" %in% names(df)) df[["ES"]] <- rep(NA_real_, nrow(df))
  dplyr::case_when(
    !df[["is_valid_allele"]]                    ~ "input_allele_invalid",
    df[["input_REF_eq_ALT"]]                    ~ "input_REF_eq_ALT",
    df[["is_mnv"]]                              ~ "input_MNV",
    df[["input_allele_mismatch"]]               ~ "input_allele_mismatch",
    df[["multiallelic_split"]]                  ~ "genome_allele_mismatch",
    df[["genome_allele_mismatch"]]              ~ "genome_allele_mismatch",
    df[["input_indel_ambiguous"]] & df[["file_ref_available"]] ~ "indel_ambiguous_resolved_file",
    df[["input_indel_ambiguous"]] & df[["af_available"]]       ~ "indel_ambiguous_resolved_af",
    df[["input_indel_ambiguous"]]               ~ "indel_ambiguous_unresolved",
    df[["or_missing"]] | df[["or_nonpositive"]] ~ "or_invalid",
    df[["is_indel"]]                            ~ "indel",
    !df[["is_palindromic"]]                     ~ "snp_nonpalindrome",
    df[["is_palindromic"]] & df[["strand_available"]] ~
      "snp_palindrome_resolved_strand",
    df[["is_palindromic"]] & df[["af_available"]] ~
      "snp_palindrome_resolved_af",
    df[["is_palindromic"]]                      ~ "snp_palindrome_unresolved",
    TRUE                                        ~ "UNCATEGORISED"
  )
}
