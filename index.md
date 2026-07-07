# miear

R bindings (via Rcpp/RcppArmadillo) for **MIEA** (Matrix Information
Enrichment Analysis), a model-free unsupervised gene set screening
method (Niida et al. 2010,
[doi:10.1093/bioinformatics/btq592](https://doi.org/10.1093/bioinformatics/btq592)).

Given an expression matrix and a collection of candidate gene sets,
[`miea()`](https://atusiniida.github.io/miear/reference/miea.md) scores
each gene set’s information richness via the entropy of the singular
value spectrum of its expression submatrix – without assuming any
specific pattern (coherent expression, a subgroup bicluster, a periodic
pattern, …). It assigns a p-value (fast, normal-approximation by
default; precise, permutation-based on request – see `adaptive` below),
and returns, for free, a per-sample activity profile and per-gene
loading derived from the leading singular vectors. Everything runs in
memory from R – no intermediate files, no external CLI binary.

This package is a companion to
[eemr](https://github.com/atusiniida/eemr) (EEM, a model-based
coherent-expression screening method); both share the same input/output
conventions and bundle the same sample dataset, so results are directly
comparable.

## Install

This repository is public, so no GitHub token is needed:

``` r

# install.packages("remotes")  # if not already installed
remotes::install_github("atusiniida/miear")
```

If you have a local clone instead:

``` r

devtools::install("path/to/miear")
```

## Usage

``` r

library(miear)

expr <- as.matrix(read.table("expr.tab", header = TRUE, row.names = 1,
                              sep = "\t", check.names = FALSE))
geneSets <- read_gmt("genesets.gmt")

res <- miea(expr, geneSets)
head(res$result[, c("id", "score", "zscore", "pvalue", "method", "nGenes")])

# gene set x sample activity profile (sigma_1 * v_1), and per-gene loading
# (u_1) for each gene set, both already computed as part of miea()
res$activity[1:5, 1:5]
res$loading[[res$result$id[1]]]

# GSEA-style HTML report: an activity profile heatmap + sortable summary
# table, and one page per gene set with a gene x sample expression heatmap
# (gene loadings shown as a row-side color bar) (needs DT, htmltools,
# htmlwidgets)
miea_report(res, expr, "miear_report", pvalueCutoff = 0.05)
```

See
[`inst/examples/run_test.R`](https://github.com/atusiniida/miear/blob/main/inst/examples/run_test.R)
for a full example using the bundled sample dataset
(`inst/extdata/test.tab`, `test.gmt`), or the [“Getting
started”](https://atusiniida.github.io/miear/articles/miear.html)
vignette for a walkthrough of the algorithm and output.

Full documentation site: <https://atusiniida.github.io/miear/>

## Algorithm

For each gene set,
[`miea()`](https://atusiniida.github.io/miear/reference/miea.md):

1.  Takes the SVD of the (row-standardized) expression submatrix and
    scores it by the entropy of its normalized singular values (`score`,
    lower is more information-rich).
2.  Screens `score` against the mean/sd of `screeningB` (default 100)
    null scores from random gene sets of the same size, giving a
    `zscore`, and a fast p-value from the normal approximation to that
    null (`method = "normal_approx"`). This is all that runs by default
    (`adaptive = FALSE`) – fast enough for thousands of gene sets, but a
    poor approximation once the true p-value is much smaller than
    roughly `1 / screeningB`.
3.  With `adaptive = TRUE`, gene sets whose `zscore` passes a cutoff
    additionally get adaptive permutation testing (starting at 1000
    permutations, growing up to 100000 for very significant hits) for a
    precise empirical p-value (`method = "permutation"`). This is the
    slow part of MIEA – a common workflow is to screen with the default
    fast mode first, then re-run just the top hits with
    `adaptive = TRUE`.

Set `verbose = TRUE` (the default) to print progress with elapsed time,
useful for tracking a long `adaptive = TRUE` run.

See [`?miea`](https://atusiniida.github.io/miear/reference/miea.md) for
the full parameter list, and the vignette for details.

## Functions

- `miea(expr, geneSets, ...)` – run the MIEA analysis
- `read_gmt(file)` – read a GMT gene set file into a named list
- `miea_report(result, expr, outdir, ...)` – write a GSEA-style HTML
  report of a
  [`miea()`](https://atusiniida.github.io/miear/reference/miea.md)
  result
