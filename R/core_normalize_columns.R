#' Build the source -> canonical column rename map
#'
#' Translates the manifest column map (carried on the pars as `pars$col_*`)
#' into a named character vector `c(canonical = source)` suitable for
#' [dplyr::rename()]. Flip-prone columns receive the `_in` suffix here so the
#' canonical (unsuffixed) names are reserved for post-alignment output
#' (ARCHITECTURE.md decision #10): the allele pair, the effect allele, BETA, OR,
#' and frequency. P-value, SE, sample sizes, INFO, MAC, chr, pos and the source
#' SNP id keep their canonical names directly.
#'
#' `EA_in` is deliberately absent from this map. `col_EA` names either a third
#' column or one of the pair, and four of the six registered studies take the
#' latter route -- `dplyr::rename()` cannot send one source column to two
#' canonical names, so `normalize_columns()` materialises `EA_in` after the
#' rename, by copy when it aliases the pair and by rename when it does not.
#'
#' `NULL`/`NA` pars fields are dropped (the source does not provide them).
#'
#' @param pars A `GWASharmonizeR` item-pars object (or list of `col_*` fields).
#' @return Named character vector `c(canonical = source_colname)`.
#' @keywords internal
#' @noRd
build_col_map <- function(pars) {
  spec <- c(
    CHR     = pars$col_chr,
    POS     = pars$col_pos,
    SNP_ID  = pars$col_snp_id,
    FRQ_in  = pars$col_af,
    BETA_in = pars$col_beta,
    OR_in   = pars$col_or,
    SE      = pars$col_se,
    CI_in   = pars$col_ci,
    P       = pars$col_pval,
    N       = pars$col_n,
    N_CASE  = pars$col_n_case,
    N_CTRL  = pars$col_n_ctrl,
    INFO    = pars$col_info,
    MAC     = pars$col_mac,
    A_in    = pars$col_a,
    B_in    = pars$col_b
  )
  spec[!is.na(spec)]
}

#' Stage 3: normalize columns to the canonical vocabulary + apply `_in` suffix
#'
#' Renames source columns to canonical names per `build_col_map()`, materialises
#' `EA_in`, and defensively coerces statistic columns to numeric (allele and id
#' columns stay character).
#'
#' Every source arrives at the same allele shape: `A_in`, `B_in` (the ordered
#' physical pair) plus `EA_in` (the effect allele). `derive_nea()` then takes
#' `NEA_in` as whichever of the pair is not the effect allele, for all sources
#' alike -- there is no two-column / three-column split, because a source that
#' points `col_EA` at one member of its own pair is describing exactly the same
#' shape as one that carries a separate effect-allele column.
#'
#' `EA_in` is materialised here rather than in the rename map because
#' `dplyr::rename()` cannot send one source column to two canonical names, and
#' `col_EA` aliases `col_A` or `col_B` for four of the six registered studies.
#'
#' @param run A run state-bag exposing `$pars` and `$df` (lazy arrow handle or
#'   data.frame with source-native column names).
#' @return `run` with `$df` carrying canonical + `_in` columns.
#' @keywords internal
#' @noRd
normalize_columns <- function(run) {
  pars <- run$pars
  df  <- run$df

  map <- build_col_map(pars)
  if (length(map) == 0L) {
    stop("normalize_columns: empty column map -- no col_* fields set in pars")
  }

  ea_src   <- pars$col_ea
  ea_alias <- !is.null(ea_src) && ea_src %in% c(pars$col_a, pars$col_b)
  if (!is.null(ea_src) && !ea_alias) map <- c(map, EA_in = ea_src)

  present <- tbl_colnames(df)
  missing_src <- setdiff(unname(map), present)
  if (length(missing_src) > 0L) {
    stop(sprintf(
      "normalize_columns: pars maps to source column(s) absent from file header: %s. Header columns: %s",
      paste(missing_src, collapse = ", "),
      paste(present, collapse = ", ")
    ))
  }

  ride_along <- setdiff(present, unname(map))

  canonical <- union(names(map), .ALIGNMENT_QC_COLS)
  clash     <- intersect(ride_along, canonical)
  if (length(clash) > 0L) {
    df <- dplyr::select(df, -dplyr::all_of(clash))
    ride_along <- setdiff(ride_along, clash)
    warning(sprintf(paste0(
      "[%s] normalize_columns: the source file has column(s) %s that no col_* field maps, ",
      "and the pipeline produces a column with the same name.\n",
      "  Not delivered: the pipeline's own %s is. If the input column was meant to be used, ",
      "declare it in the registry."),
      pars$gwas_ss_item %||% "item",
      paste(clash, collapse = ", "),
      paste(clash, collapse = ", ")), call. = FALSE)
  }
  run$metrics$ride_along_cols <- ride_along

  ren <- rlang::set_names(rlang::syms(unname(map)), names(map))
  df  <- dplyr::rename(df, !!!ren)

  if (ea_alias) {
    ea_canon <- if (identical(ea_src, pars$col_a)) "A_in" else "B_in"
    df <- dplyr::mutate(df, EA_in = !!rlang::sym(ea_canon))
  }

  cols <- tbl_colnames(df)
  if (!all(c("EA_in", "A_in", "B_in") %in% cols)) {
    stop(sprintf(paste0(
      "normalize_columns: cannot route to (EA_in, NEA_in). Source must provide ",
      "col_A + col_B + col_EA; got %s. item=%s"),
      paste(intersect(c("A_in", "B_in", "EA_in"), cols), collapse = ", ") ,
      pars$gwas_ss_item %||% "<unknown>"))
  }

  allele_cols <- intersect(c("A_in", "B_in", "EA_in"), tbl_colnames(df))
  if (length(allele_cols)) {
    df <- dplyr::mutate(df, dplyr::across(dplyr::all_of(allele_cols), toupper))
  }

  if ("OR_in" %in% tbl_colnames(df) &&
      is.character(dplyr::collect(utils::head(dplyr::select(df, "OR_in"), 0L))$OR_in)) {
    df <- dplyr::mutate(df, BETA_sigfig = nchar(sub("^0+", "", gsub("[^0-9]", "",
                                                    sub("[eE].*$", "", OR_in)))))
    df <- dplyr::mutate(df, BETA_sigfig = dplyr::if_else(BETA_sigfig > 0L,
                                                         as.integer(BETA_sigfig), NA_integer_))
  }
  num_cols <- intersect(
    c("FRQ_in", "BETA_in", "OR_in", "SE", "P", "INFO",
      "N", "N_CASE", "N_CTRL", "MAC"),
    tbl_colnames(df)
  )
  if (length(num_cols) > 0L) {
    exprs <- rlang::set_names(
      lapply(num_cols, function(cn) rlang::expr(as.numeric(!!rlang::sym(cn)))),
      num_cols
    )
    df <- dplyr::mutate(df, !!!exprs)
  }

  if ("POS" %in% tbl_colnames(df)) {
    df <- dplyr::mutate(df, POS = as.integer(as.numeric(POS)))
  }

  if ("CHR" %in% tbl_colnames(df)) {
    df <- dplyr::mutate(df, CHR = as.character(CHR))
  }

  run$df <- df
  run
}
