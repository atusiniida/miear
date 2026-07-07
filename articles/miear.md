# Getting started with miear

## Background

**miear** is an R/Rcpp (RcppArmadillo) implementation of Matrix
Information Enrichment Analysis (MIEA), a *model-free* unsupervised gene
set screening method (Niida et al. 2010,
[doi:10.1093/bioinformatics/btq592](https://doi.org/10.1093/bioinformatics/btq592)).

Unlike methods that assume a specific pattern of interest (e.g. coherent
expression across all samples, or over-expression in a subgroup of
samples), MIEA scores a gene set’s expression submatrix by how much its
information can be compressed: it takes the singular value decomposition
(SVD) of the submatrix and computes the entropy of the normalized
singular value spectrum. A gene set whose expression is well explained
by a couple of dominant singular vectors (low entropy) is considered
information-rich – whatever the shape of the underlying pattern
(coherent expression, a subgroup bicluster, a periodic pattern, …). This
makes MIEA a useful complement to model-based methods (like
[eemr](https://github.com/atusiniida/eemr)’s EEM), which are more
powerful when their assumed model actually holds, but can miss patterns
that don’t fit it.

``` r

library(miear)
```

## Input data

[`miea()`](https://atusiniida.github.io/miear/reference/miea.md) takes
the same two kinds of input as
[`eemr::eem_search()`](https://atusiniida.github.io/eemr/reference/eem_search.html):

- `expr`: a numeric matrix of expression values, genes in rows (with
  rownames), samples in columns. Each row is standardized (mean 0, sd 1)
  internally before analysis.
- `geneSets`: a named list of character vectors of gene ids.
  [`read_gmt()`](https://atusiniida.github.io/miear/reference/read_gmt.md)
  reads these from a standard tab-delimited GMT file (id, description,
  gene1, gene2, … per line, as used by MSigDB/GSEA).

This package bundles the same small real dataset used by eemr (1000
genes x 118 breast cancer samples, and 100 candidate GMT gene sets), so
results can be directly compared between the two methods:

``` r

expr_file <- system.file("extdata", "test.tab", package = "miear")
gmt_file  <- system.file("extdata", "test.gmt", package = "miear")

expr <- as.matrix(read.table(expr_file, header = TRUE, row.names = 1,
                              sep = "\t", check.names = FALSE))
geneSets <- read_gmt(gmt_file)

dim(expr)
#> [1] 1000  118
length(geneSets)
#> [1] 100
```

## Running the analysis

``` r

res <- miea(expr, geneSets)
```

[`miea()`](https://atusiniida.github.io/miear/reference/miea.md) returns
a list with three elements. `result` is a data.frame with one row per
gene set that passed the size filter, sorted by increasing `pvalue`
(most information-rich first):

``` r

head(res$result[, c("id", "score", "zscore", "pvalue", "method", "nGenes")], 10)
#>                                    id    score     zscore       pvalue
#> 19                            SPINDLE 1.979794 -14.378166 3.547505e-47
#> 6            MICROTUBULE_CYTOSKELETON 2.629040  -8.928528 2.158581e-19
#> 4           EXTRACELLULAR_MATRIX_PART 2.379597  -6.368134 9.567080e-11
#> 17                  CYTOSKELETAL_PART 3.018378  -6.206768 2.704272e-10
#> 23                       CYTOSKELETON 3.296205  -5.557173 1.370894e-08
#> 16       NON_MEMBRANE_BOUND_ORGANELLE 3.443596  -5.081048 1.876793e-07
#> 2  PROTEINACEOUS_EXTRACELLULAR_MATRIX 3.198203  -3.637220 1.377984e-04
#> 1                      ORGANELLE_PART 3.775373  -3.540180 1.999273e-04
#> 14                    ORGANELLE_LUMEN 2.202594  -2.473012 6.698977e-03
#> 11                           MEMBRANE 4.418518  -2.472205 6.714131e-03
#>           method nGenes
#> 19 normal_approx     10
#> 6  normal_approx     18
#> 4  normal_approx     13
#> 17 normal_approx     26
#> 23 normal_approx     34
#> 16 normal_approx     40
#> 2  normal_approx     30
#> 1  normal_approx     57
#> 14 normal_approx     10
#> 11 normal_approx    149
```

- `score` is the entropy of the gene set’s singular value spectrum –
  lower means more information-rich (more of the submatrix’s structure
  is captured by a couple of singular vectors).
- `zscore` compares `score` to the mean/sd of scores from `screeningB`
  (default 100) random gene sets of the same size.
- `pvalue` and `method` depend on the `adaptive` argument (see below).
- `nPerm` is how many permutations were actually used (`0` for
  `normal_approx` rows).

Notably, on this dataset the top gene sets (`SPINDLE`,
`MICROTUBULE_CYTOSKELETON`, `CYTOSKELETAL_PART`, …) are the same
cell-cycle/mitotic gene sets found by eemr’s EEM search – reassuring,
since both methods should detect a strongly coherent expression module,
even though MIEA doesn’t assume coherence as its model.

### Fast vs. precise p-values: `adaptive`

By default (`adaptive = FALSE`), every gene set gets a fast p-value from
the normal distribution fit to its `screeningB`-sample null
(`method = "normal_approx"`); this is what was just run above, and
finishes in a couple of seconds even for thousands of gene sets. Its
p-values are a good way to rank and screen gene sets, but are a poor
approximation once the true p-value is much smaller than about
`1 / screeningB` (i.e. below ~0.01 with the default `screeningB = 100`)
– the normal-tail extrapolation isn’t reliable that far out.

For a precise, empirical p-value, set `adaptive = TRUE`. This adds Step
3 of the algorithm: candidate gene sets (those whose `zscore` passes
`screeningZ`) are tested against an actual permutation null, grown
adaptively from `permB0` up to `permB2` (1000 to 100000 by default)
until the p-value estimate stabilizes. This is the slow part of MIEA –
it’s why `adaptive = FALSE` is the default – so it’s usually best to
first screen with the fast default, then re-run just the top hits with
`adaptive = TRUE`:

``` r

top_id <- res$result$id[1]
res_precise <- miea(expr, geneSets[top_id], adaptive = TRUE, verbose = FALSE)
```

``` r

res_precise$result[, c("id", "score", "zscore", "pvalue", "method", "nPerm")]
#>        id    score    zscore     pvalue      method  nPerm
#> 1 SPINDLE 1.979794 -14.31905 9.9999e-06 permutation 100000
```

Set `verbose = TRUE` (the default) to print progress – which gene set is
being processed, and progress within a large permutation null (normally
where most of the runtime goes) – with elapsed time, useful for tracking
a long `adaptive = TRUE` run.

## Activity profile and gene loading

Since MIEA’s score comes directly from an SVD, the leading singular
vectors are returned for free alongside the score – no extra computation
needed, as opposed to eemr’s `module_activity()`, which has to average
expression after the fact.

`activity` is a gene-set x sample matrix, the *MIEA Activity Profile*
($`A = \sigma_1 v_1`$) for every gene set in `result` (row order matches
`result$id`):

``` r

dim(res$activity)
#> [1]  23 118
res$activity[1:3, 1:5]
#>                              b0359     s0018     s0107     s0183    b0318
#> SPINDLE                   4.599389 1.6070825 -1.500074  5.772255 1.260521
#> MICROTUBULE_CYTOSKELETON  5.151288 1.7799704 -1.937972  6.716125 1.143292
#> EXTRACELLULAR_MATRIX_PART 1.908415 0.1849135  2.039602 -1.299278 3.298961
```

`loading` is a named list (by gene set id) of named numeric vectors (by
gene id), the *MIEA Gene Loading* ($`L = u_1`$): how much each gene
contributes to the gene set’s activity profile. Genes with a larger
absolute loading contribute more:

``` r

top_id <- res$result$id[1]
head(sort(abs(res$loading[[top_id]]), decreasing = TRUE))
#>      TPX2      DLG7     CENPF      BUB1     CDC20     BIRC5 
#> 0.3302859 0.3243205 0.3215678 0.3210873 0.3179663 0.3178425
```

Both `activity` and `loading` have their sign fixed so that the activity
profile is positively correlated with the module’s raw mean expression
profile (see
[`?miea`](https://atusiniida.github.io/miear/reference/miea.md)), so the
sign is comparable across gene sets.

## HTML report

[`miea_report()`](https://atusiniida.github.io/miear/reference/miea_report.md)
writes a GSEA-style HTML report. `index.html` has a sortable/searchable
summary table plus a heatmap of the activity profile across all included
gene sets (rows and columns clustered). Each gene set id links to its
own page with a gene x sample expression heatmap for that gene set (rows
and columns clustered), with a row-side color bar showing each gene’s
loading (red = positive, blue = negative contribution to the activity
profile), followed by a table of the loading values themselves, sorted
by decreasing magnitude. It requires the original `expr` matrix (to draw
the per-gene-set heatmaps) plus the `DT`, `htmltools` and `htmlwidgets`
packages.

``` r

miea_report(res, expr, "miear_report", pvalueCutoff = 0.05,
            title = "MIEA report")
# open miear_report/index.html in a browser
```

Use `pvalueCutoff` and/or `top` to keep the report to a manageable
number of gene sets.
