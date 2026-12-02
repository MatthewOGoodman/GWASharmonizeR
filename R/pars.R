
.BUILD_VOCAB      <- c("GRCh37", "GRCh38")
.SEP_VOCAB        <- c("tab", "space", "comma")

.PVAL_TX_VOCAB    <- c("none", "log10", "ln", "-log10", "-ln")

.LIFTOVER_VOCAB <- c("chainfile", "wgsa", "wgsa_then_chainfile")

#' Validate a declared liftover method for the variant class it will serve
#'
#' A refusal names the value. An unknown value names itself and the accepted set
#' rather than falling back to a default, so the enum can be extended later
#' without a silent-default becoming the thing that ships.
#'
#' `wgsa` is accepted for SNVs and REFUSED for indels. This is not a
#' configuration preference: the WGSA extraction the backbone derives from
#' contains zero indels genome-wide -- its indel pass was fed a byte-identical
#' copy of the SNV input -- so an indel run declared `wgsa` would resolve
#' nothing while reporting success. Absence is never assent.
#'
#' This refusal is the guard on a route that is kept dormant rather than
#' deleted, so it earns its keep precisely when someone revives that route: the
#' failure it prevents is reviving it for the one variant class it structurally
#' cannot serve.
#'
#' The two classes are declared separately because their pipelines differ even
#' when the method does not -- only the indel branch renormalises.
#'
#' @param method Declared method, or `NULL` to take the default.
#' @param variant_class `"indel"` or `"snv"`; selects which refusals apply.
#' @param default Value used when `method` is `NULL`.
#' @return The validated method, invisibly usable as a scalar string.
#' @keywords internal
#' @noRd
validate_liftover_method <- function(method, variant_class = c("indel", "snv"),
                                     default = "chainfile") {
  variant_class <- match.arg(variant_class)
  method <- na_to_null(method) %||% default

  if (!is.character(method) || length(method) != 1L) {
    stop("validate_liftover_method: method must be a single string", call. = FALSE)
  }
  if (!method %in% .LIFTOVER_VOCAB) {
    stop(sprintf(
      "validate_liftover_method: unknown liftover method '%s'; accepted: %s",
      method, paste(.LIFTOVER_VOCAB, collapse = ", ")), call. = FALSE)
  }
  if (identical(method, "wgsa") && identical(variant_class, "indel")) {
    stop("validate_liftover_method: indel_liftover_method='wgsa' cannot work -- ",
         "the WGSA extraction contains no indels (its indel pass was fed a copy ",
         "of the SNV input), so every indel would go unresolved while the run ",
         "reported success. Use 'chainfile'.", call. = FALSE)
  }
  if (identical(method, "wgsa_then_chainfile")) {
    stop("validate_liftover_method: 'wgsa_then_chainfile' is declared in the ",
         "vocabulary but not implemented; it is deferred to v2. Use 'chainfile'.",
         call. = FALSE)
  }
  method
}

.infer_file_ext <- function(name, sep) {
  known <- names(.parser_registry())
  hit <- known[vapply(known, function(e) endsWith(tolower(name), e), logical(1))]
  if (length(hit)) return(hit[which.max(nchar(hit))])
  if (identical(sep, "space")) return(sub("^[^.]*", "", name))
  stop(sprintf(paste0("alignment_qc_item: nothing tells which parser reads '%s'. Pass `file_ext`",
                      " naming one of: %s"), name, paste(known, collapse = ", ")), call. = FALSE)
}

#' Describe one summary-statistics file for the alignment stages
#'
#' Builds the parameter object [pre_bcftools()] and [post_bcftools()] consume. It records three
#' things: where the file is, which of its columns hold what, and which conventions its author
#' followed. Nothing in it names a study, a cohort or a pipeline.
#'
#' @section Allele columns:
#' `col_A` and `col_B` are the file's two physical allele columns in file order, and carry no
#' claim about which is the reference. Naming one of them the reference would be wrong for most
#' published files, whose pair is (minor, major), or is transposed against the genome, or follows
#' a convention the paper states and the file does not. `col_EA` is the effect allele and is
#' required, since orientation is undefined without it; it may name either member of the pair or
#' a third column.
#'
#' Set `ea_verified = FALSE` when the file does not state which allele its effect refers to, so
#' that `col_EA` is a hypothesis. An assumed effect allele produces a well-formed result whose
#' effects may all point the opposite way, with no downstream count or category differing, so
#' this flag is the one whose wrong value is hardest to detect. It is carried into the QC report
#' and does not stop the run.
#'
#' @section Effect size and standard error:
#' One of `col_BETA` or `col_OR` is required. For the standard error the stage prefers a published
#' `col_SE`; failing that `col_CI`, a single column holding a comma-joined confidence interval on
#' the same scale as the effect; failing both, it derives one from the p-value. `col_PVAL` is
#' required whatever `pval_transform` says, since it is one column read under a sign-aware
#' transform.
#'
#' @param path The file. Its directory and name are used as a glob, so a name containing `*`, `?`
#'   or `[` is read as a pattern. That is how a caller names one file of a set, and why a literal
#'   name containing those characters fails with "no source file matched".
#' @param build The build the file states its coordinates in: `"GRCh37"` or `"GRCh38"`. It is a
#'   declaration rather than a measurement; the stage tests sampled alleles against the reference
#'   sequence and warns when the two disagree. `"GRCh37"` additionally requires `col_CHR` and
#'   `col_POS`.
#' @param col_A,col_B The two physical allele columns, in file order. Both required.
#' @param col_EA The effect allele column. Required.
#' @param col_PVAL The p-value column. Required.
#' @param col_BETA,col_OR The effect size, as a beta or an odds ratio. One is required.
#' @param col_SE,col_CI The standard error, or a comma-joined confidence interval.
#' @param col_CHR,col_POS,col_SNP_ID Coordinates and the file's own variant identifier.
#' @param col_AF,col_N,col_N_CASE,col_N_CTRL,col_INFO,col_MAC Allele frequency, sample size,
#'   case and control counts, imputation quality and minor-allele count, where the file has them.
#' @param id A label for this file in messages, warnings and the QC report. Defaults to the
#'   file's own name.
#' @param sep The field separator: `"tab"`, `"space"` or `"comma"`.
#' @param n_skip Lines to skip before the header.
#' @param file_ext Which parser reads the file. Inferred from `path` when omitted.
#' @param af_allele The allele whose frequency `col_AF` reports. Defaults to `col_EA`. It must
#'   name `col_A`, `col_B` or `col_EA`, since a frequency for a column the file does not carry
#'   cannot be resolved.
#' @param ea_verified `FALSE` when `col_EA` is a hypothesis rather than the file's statement. See
#'   the allele-columns section.
#' @param pval_transform How the p-value column is stored: `"none"`, `"log10"`, `"ln"`,
#'   `"-log10"` or `"-ln"`.
#' @param pval_sigfigs Significant figures the p-values were rounded to, where that is known.
#' @param palindrome_strand_pct_threshold How one-sided the file's palindromic variants must be
#'   before their strand is taken as measured.
#' @param n_cases,n_controls,n_total Cohort-level counts, used to fill the effective sample size
#'   where the file carries no per-variant N: the whole column for a file that has none, or its
#'   missing rows otherwise.
#' @param drop_cols Unmapped columns to leave out, `+`-joined. Every other unmapped column is
#'   carried through. Naming a column that a `col_*` argument maps is refused.
#' @return An object of class `GWASharmonizeR_item_pars`.
#' @seealso [pre_bcftools()], [post_bcftools()]
#' @export
alignment_qc_item <- function(path, build,
                              col_A, col_B, col_EA, col_PVAL,
                              col_BETA = NULL, col_OR = NULL,
                              col_SE = NULL, col_CI = NULL,
                              col_CHR = NULL, col_POS = NULL, col_SNP_ID = NULL,
                              col_AF = NULL, col_N = NULL,
                              col_N_CASE = NULL, col_N_CTRL = NULL,
                              col_INFO = NULL, col_MAC = NULL,
                              id = basename(path),
                              sep = "tab", n_skip = 0L, file_ext = NULL,
                              af_allele = NULL, ea_verified = TRUE,
                              pval_transform = "none", pval_sigfigs = NULL,
                              palindrome_strand_pct_threshold = 0.99,
                              n_cases = NULL, n_controls = NULL, n_total = NULL,
                              drop_cols = NULL) {
  checkmate::assert_string(path)
  checkmate::assert_string(id)
  checkmate::assert_flag(ea_verified)
  src_dir   <- dirname(path)
  file_glob <- basename(path)

  pars <- list(
    gwas_ss_item = id,

    src_dir   = src_dir,
    file_glob = file_glob,
    sep       = checkmate::assert_choice(sep, .SEP_VOCAB),
    file_ext  = file_ext %||% .infer_file_ext(file_glob, sep),
    n_skip    = as.integer(n_skip),

    build_stated = checkmate::assert_choice(build, .BUILD_VOCAB),

    col_a       = na_to_null(col_A),
    col_b       = na_to_null(col_B),
    col_ea      = na_to_null(col_EA),
    col_af      = na_to_null(col_AF),
    col_chr     = na_to_null(col_CHR),
    col_pos     = na_to_null(col_POS),
    col_snp_id  = na_to_null(col_SNP_ID),
    col_beta    = na_to_null(col_BETA),
    col_or      = na_to_null(col_OR),
    col_se      = na_to_null(col_SE),
    col_ci      = na_to_null(col_CI),
    col_pval    = na_to_null(col_PVAL),
    col_n       = na_to_null(col_N),
    col_n_case  = na_to_null(col_N_CASE),
    col_n_ctrl  = na_to_null(col_N_CTRL),
    col_info    = na_to_null(col_INFO),
    col_mac     = na_to_null(col_MAC),

    drop_cols   = na_to_null(drop_cols),
    af_allele   = na_to_null(af_allele),
    ea_verified = ea_verified,

    pval_transform = checkmate::assert_choice(pval_transform, .PVAL_TX_VOCAB),
    pval_sigfigs   = .as_optional_int(pval_sigfigs, lo = 1L, hi = 15L,
                                      .var.name = "pval_sigfigs"),

    palindrome_strand_pct_threshold = as.numeric(palindrome_strand_pct_threshold),

    cohort_n_cases    = .as_optional_num(n_cases),
    cohort_n_controls = .as_optional_num(n_controls),
    cohort_n_total    = .as_optional_num(n_total)
  )

  pars$af_allele <- pars$af_allele %||% pars$col_ea
  pars$af_is_ea  <- !is.null(pars$col_ea) && identical(pars$af_allele, pars$col_ea)

  validate_item_pars(pars)
  structure(pars, class = "GWASharmonizeR_item_pars")
}

#' Build a `ItemPars` from one items-manifest row
#'
#' A thin adapter over [alignment_qc_item()] for this project's
#' `gwas_ss_item_manifest.tsv`: a manifest cell is TEXT, so `"yes"`/`"no"` becomes a logical,
#' `NA` / `"NA"` / `""` becomes `NULL`, and a number arrives as a string. Coercing those is the
#' whole job; every rule beyond it is stated once, in `alignment_qc_item()`.
#'
#' Five project-identity columns are attached afterwards. They are carried verbatim, `NA`
#' included, and nothing in this package interprets them -- which is why the public constructor
#' does not take them. The sixth, `gwas_ss_item`, IS read: it is the label every message and
#' warning names its subject by, so it is `alignment_qc_item()`'s `id`.
#'
#' @param row A named list / one-row data.frame (single manifest row).
#' @return A `GWASharmonizeR_item_pars`.
#' @keywords internal
#' @noRd
make_item_pars <- function(row) {
  if (inherits(row, "data.frame")) {
    if (nrow(row) != 1L) {
      stop(sprintf("make_item_pars: expected 1 row, got %d", nrow(row)))
    }
    row <- as.list(row)
  }
  checkmate::assert_list(row, names = "unique")

  verified <- !identical(
    checkmate::assert_choice(tolower(as.character(row$ea_verified)), c("yes", "no")), "no")

  build <- checkmate::assert_choice(row$build_stated, .BUILD_VOCAB, .var.name = "build_stated")

  pars <- alignment_qc_item(
    path     = file.path(checkmate::assert_string(row$src_dir),
                         checkmate::assert_string(row$file_glob)),
    build    = build,
    col_A    = row[["col_A"]],   col_B      = row[["col_B"]],
    col_EA   = row[["col_EA"]],  col_PVAL   = row[["col_PVAL"]],
    col_BETA = row[["col_BETA"]], col_OR    = row[["col_OR"]],
    col_SE   = row[["col_SE"]],  col_CI     = row[["col_CI"]],
    col_CHR  = row[["col_CHR"]], col_POS    = row[["col_POS"]],
    col_SNP_ID = row[["col_SNP_ID"]],
    col_AF   = row[["col_AF"]],  col_N      = row[["col_N"]],
    col_N_CASE = row[["col_N_CASE"]], col_N_CTRL = row[["col_N_CTRL"]],
    col_INFO = row[["col_INFO"]], col_MAC   = row[["col_MAC"]],
    id       = checkmate::assert_string(row$gwas_ss_item),
    sep      = row$sep,
    n_skip   = row$n_skip %||% 0L,
    file_ext = checkmate::assert_string(row$file_ext),
    af_allele   = row[["af_allele"]],
    ea_verified = verified,
    pval_transform = row$pval_transform %||% "none",
    pval_sigfigs   = row$pval_sigfigs,
    palindrome_strand_pct_threshold = row$palindrome_strand_pct_threshold %||% 0.99,
    n_cases    = row[["n_cases"]],
    n_controls = row[["n_controls"]],
    n_total    = row[["n_total"]],
    drop_cols  = row[["drop_cols"]]
  )

  for (k in c("gwas_ss_set", "trait", "ancestry", "sex", "bmi_status")) {
    pars[k] <- list(row[[k]])
  }
  pars
}

#' Cross-field validation for a `ItemPars`
#'
#' Enforces rules that span multiple fields. Single-field rules are enforced by
#' the `checkmate::assert_*` calls in `make_item_pars()`.
#'
#' Rules:
#' \itemize{
#'   \item `col_A` and `col_B` are both required -- the ordered physical pair is
#'         how `derive_nea()` reaches the non-effect allele, for every source.
#'   \item `col_EA` is required (orientation is undefined without it).
#'   \item One of `col_BETA` / `col_OR` is required (effect-size source).
#'   \item `col_PVAL` is required whatever the `pval_transform`: one column,
#'         read under a sign-aware transform.
#'   \item `af_allele` must name `col_A`, `col_B` or `col_EA`; a frequency
#'         reported for a column the source does not carry is undefined.
#'   \item `build_stated == "GRCh37"` requires `col_CHR` AND `col_POS` (the
#'         backbone lookup is keyed on b37 chr / pos for GRCh37 sources).
#'   \item `col_SE` may be NULL -- `derive_se()` derives it from BETA + P
#'         post-collect (a later chunk).
#' }
#'
#' @param pars A plain named list with the `make_item_pars()` fields.
#' @return `TRUE` invisibly (always; errors otherwise).
#' @keywords internal
#' @noRd
validate_item_pars <- function(pars) {
  item <- pars$gwas_ss_item %||% "<unknown>"
  stp  <- function(msg) stop(sprintf("[%s] %s", item, msg), call. = FALSE)

  if (is.null(pars$col_a) || is.null(pars$col_b)) {
    stp("col_A and col_B are both required -- derive_nea() takes the non-effect allele from the pair")
  }
  if (is.null(pars$col_ea)) {
    stp("col_EA absent -- orientation undefined")
  }
  if (is.null(pars$col_beta) && is.null(pars$col_or)) {
    stp("col_BETA and col_OR both absent -- no effect-size column")
  }
  if (is.null(pars$col_pval)) {
    stp(sprintf("pval_transform='%s' requires col_PVAL", pars$pval_transform))
  }

  if (!is.null(pars$col_af)) {
    known <- c(pars$col_a, pars$col_b, pars$col_ea)
    if (!pars$af_allele %in% known) {
      stp(sprintf(
        "af_allele='%s' names none of col_A ('%s'), col_B ('%s') or col_EA ('%s')",
        pars$af_allele, pars$col_a, pars$col_b, pars$col_ea))
    }
  }

  if (pars$build_stated == "GRCh37" &&
      (is.null(pars$col_chr) || is.null(pars$col_pos))) {
    stp("build_stated='GRCh37' requires col_CHR and col_POS (backbone join keys)")
  }

  mapped <- unlist(pars[grep("^col_", names(pars))], use.names = FALSE)
  both   <- intersect(.split_drop_cols(pars$drop_cols), as.character(mapped))
  if (length(both)) {
    stp(sprintf("drop_cols names column(s) a col_* field maps: %s", paste(both, collapse = ", ")))
  }

  invisible(TRUE)
}

#' Load one items-manifest row by `gwas_ss_item` id
#'
#' Reads the manifest TSV with readr (a manifest is a small declarative table, not the
#' large sumstats that arrow streams), every column as character, filters to the
#' requested item, and returns the row as a named list -- the shape
#' `make_item_pars()` consumes, which casts each field explicitly.
#'
#' Empty / `"NA"` cells are read as R `NA` (which `na_to_null()` then collapses to
#' `NULL`).
#'
#' @param item_id Character scalar -- the `gwas_ss_item` value to look up.
#' @param manifest_path Path to the items-manifest TSV (typically
#'   `harmonize_gwas/gwas_ss_item_manifest.tsv`).
#' @return A named list (one row).
#' @keywords internal
#' @noRd
load_item_manifest_row <- function(item_id, manifest_path) {
  checkmate::assert_string(item_id)
  checkmate::assert_file_exists(manifest_path, access = "r")

  tbl <- readr::read_tsv(
    manifest_path, na = c("", "NA", "NaN"), show_col_types = FALSE,
    col_types = readr::cols(.default = readr::col_character())
  )
  hit <- tbl[tbl$gwas_ss_item == item_id, , drop = FALSE]
  if (nrow(hit) == 0L) {
    stop(sprintf("load_item_manifest_row: item_id='%s' not found in %s",
                 item_id, manifest_path), call. = FALSE)
  }
  if (nrow(hit) > 1L) {
    stop(sprintf("load_item_manifest_row: item_id='%s' matches %d rows in %s (manifest non-unique)",
                 item_id, nrow(hit), manifest_path), call. = FALSE)
  }
  as.list(hit)
}

.as_optional_int <- function(x, lo, hi, .var.name = "value") {
  x <- na_to_null(x)
  if (is.null(x)) return(NA_integer_)
  checkmate::assert_int(as.integer(x), lower = lo, upper = hi,
                        .var.name = .var.name)
}

.as_optional_num <- function(x) {
  x <- na_to_null(x)
  if (is.null(x)) return(NULL)
  as.numeric(x)
}
