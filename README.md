# GWASharmonizeR

> QC and align heterogeneous GWAS summary statistics to GRCh38 with bcftools,
> every source row accounted for — with build / orientation auto-detection,
> palindromes by the file's measured strand, derived fields, and an
> alignment-QC superset output for downstream meta-analysis and genetic-correlation
> analysis.

## Status

**Pre-alpha.** Written as the QC-align stage of a GWAS meta-analysis pipeline and in production
use there. Not yet on Bioconductor / CRAN. What the stage decides about each variant is in the
vignette and in `?post_bcftools`.

## What it does

[`alignment_qc_item()`](R/pars.R) describes one source file — where it is, which of its columns
hold what, and the conventions its author followed. Three steps then clean it:

1. **`pre_bcftools()`** reads the source in bounded blocks under a declared schema, normalises its
   columns, measures its build and strand against the reference, derives the non-effect allele,
   the p-value, the standard error and the effective sample size, and writes — in one streamed
   pass — the interchange bcftools reads and the spine of columns bcftools does not carry.
2. **bcftools** `+munge`, a reference-mismatch gate, `+liftover` for a GRCh37 source, `norm` and
   `sort`, run by the caller.
3. **`post_bcftools()`** walks bcftools' records one chromosome at a time, rejoins each chunk to its
   spine rows, orients the effect from the allele exchange, resolves palindromes by the file's
   strand and ambiguous indels by a reference ladder, and labels every row (`qc_category`).

**Which rows the delivered table holds is a stated rule, not an order of operations.** Each QC step
keeps a VERDICT COLUMN — one value per row, `NA` where the row passes — and the caller declares
which of those columns BIND (`filter_cols`). The delivered table is exactly the rows where every
binding verdict is `NA`, derived in one conjunction, so the table and the columns beside it cannot
disagree. Two verdict columns come from the package: `placement_drop`, bcftools' own reason for
removing a row, which always binds because such a row has no GRCh38 position at all; and
`gate_drop`, the verdict of a gate the caller supplies. A caller's own QC step adds its own column
through `hooks` and the package never learns what it is.

The output is a table and/or a parquet in the alignment-QC column contract
([`alignment_qc_contract()`](R/core_assemble.R)), plus every removed row carrying each step's
verdict, plus a tally that must close on the delivered row count or stop the run. Functions of the
retired backbone-join design are internal in `R/superseded.R`.

## Installation

```r
# From a local checkout
pkgload::load_all("harmonize_gwas/GWASharmonizeR")
# or
devtools::install("harmonize_gwas/GWASharmonizeR")

# Future (post-publication):
# install.packages("GWASharmonizeR")
```

`Rsamtools` is needed to read reference FASTA, which is how the build and the reference allele are
resolved. `bcftools` is a separate binary the caller runs between the two stages; this package does
not invoke it, so it is not an R dependency.

## Quick example

```r
library(GWASharmonizeR)

# 1. Describe the file. Only the allele pair, the effect allele, the p-value and one effect-size
#    column are required; name whatever else it carries.
item <- alignment_qc_item(
  path     = "my_gwas.tsv.gz",
  build    = "GRCh38",
  col_A    = "A1",    col_B   = "A2",   col_EA  = "A1",
  col_BETA = "BETA",  col_SE  = "SE",   col_PVAL = "P",
  col_CHR  = "CHR",   col_POS = "POS",  col_AF  = "FRQ",  col_N = "N"
)

# 2. Before bcftools: writes the interchange it reads and the spine it cannot carry.
fasta <- c(GRCh38 = "GRCh38.fa.bgz")           # .fai and .gzi beside it
a <- pre_bcftools(item, work_dir = "work", fasta = fasta, item_id = "my_gwas")

# 3. Run bcftools over a$tsv -- +munge, then norm and sort (and +liftover for a GRCh37 source),
#    writing one flat table per chromosome. See vignette("cleaning-summary-statistics").

# 4. After bcftools: rejoin, orient, label, and deliver.
r <- post_bcftools(
  flat_paths  = c(`22` = "work/chr22.flat.tsv"),   # named by chromosome
  sample      = "my_gwas",
  spine_path  = a$spine,
  out_tsv     = "my_gwas.clean.tsv.gz",
  out_parquet = "my_gwas.clean.parquet",
  out_dropped = "my_gwas.dropped.tsv.gz"
)
r$drop_tally      # one row per QC step: its rule, what it labelled, what it removed
```

With no `gate` supplied, nothing but `placement_drop` binds: the delivered table holds every row
bcftools could place, and every verdict column is there to be read. Supply a `gate` to remove what
your downstream cannot use, and name its column in `filter_cols` to make it bind.

## Engine

**arrow + dplyr.** Row-local stages are dplyr verbs on a lazy arrow query, replayed on each block of
the source; per-file measurements are single arrow aggregates; nothing holds a whole file.

## Generalizability

`GWASharmonizeR` names no project path, no cohort and no phenotype. To use it on your own summary
statistics: call `alignment_qc_item()` per file, supply a GRCh38 (and, for a GRCh37 source, a
GRCh37) reference FASTA and a liftover chain, and run `pre_bcftools()`, the bcftools stages and
`post_bcftools()`.

Your own QC step plugs in through `post_bcftools()`'s `hooks`: a function of the chunk and the rows
still passing, returning the columns it wants added. It decides nothing about the delivered table
until you name its verdict column in `filter_cols`. EasyQC2 is run that way in production, and
the package carries no trace of it.


## Citing

Goodman M. *GWASharmonizeR: harmonize GWAS summary statistics
to a configurable variant backbone.* (in preparation)

## License

MIT. See `LICENSE`.
