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
pattern, …). It assigns a p-value using adaptive permutation testing,
and returns, for free, a per-sample activity profile and per-gene
loading derived from the leading singular vectors. Everything runs in
memory from R – no intermediate files, no external CLI binary.

This package is a companion to
[eemr](https://github.com/atusiniida/eemr) (EEM, a model-based
coherent-expression screening method); both share the same input/output
conventions and bundle the same sample dataset, so results are directly
comparable.

## Install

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
```

See
[`inst/examples/run_test.R`](https://atusiniida.github.io/miear/inst/examples/run_test.R)
for a full example using the bundled sample dataset
(`inst/extdata/test.tab`, `test.gmt`), or the vignette
([`vignette("miear")`](https://atusiniida.github.io/miear/articles/miear.md))
for a walkthrough of the algorithm and output.

## Algorithm

For each gene set,
[`miea()`](https://atusiniida.github.io/miear/reference/miea.md):

1.  Takes the SVD of the (row-standardized) expression submatrix and
    scores it by the entropy of its normalized singular values (`score`,
    lower is more information-rich).
2.  Screens `score` against the mean/sd of `screeningB` null scores from
    random gene sets of the same size, giving a `zscore`.
3.  For gene sets whose `zscore` passes a cutoff, runs adaptive
    permutation testing (starting at 1000 permutations, growing up to
    100000 for very significant hits) to get a precise empirical
    p-value; otherwise falls back to a fast p-value from the normal
    approximation to the same null.

See [`?miea`](https://atusiniida.github.io/miear/reference/miea.md) for
the full parameter list, and the vignette for details.

## Functions

- `miea(expr, geneSets, ...)` – run the MIEA analysis
- `read_gmt(file)` – read a GMT gene set file into a named list
