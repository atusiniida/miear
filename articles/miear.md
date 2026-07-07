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
#> 19                            SPINDLE 1.979794 -14.183925 0.0000099999
#> 6            MICROTUBULE_CYTOSKELETON 2.629040  -8.316743 0.0000099999
#> 17                  CYTOSKELETAL_PART 3.018378  -6.635351 0.0000099999
#> 16       NON_MEMBRANE_BOUND_ORGANELLE 3.443596  -5.714468 0.0000599994
#> 23                       CYTOSKELETON 3.296205  -5.192841 0.0000899991
#> 4           EXTRACELLULAR_MATRIX_PART 2.379597  -5.617687 0.0001799982
#> 2  PROTEINACEOUS_EXTRACELLULAR_MATRIX 3.198203  -4.303020 0.0007599924
#> 1                      ORGANELLE_PART 3.775373  -3.540180 0.0008099919
#> 5                        CELL_SURFACE 2.287176  -2.379376 0.0086709853
#> 11                           MEMBRANE 4.418518  -2.647433 0.0111988801
#>           method nGenes
#> 19   permutation     10
#> 6    permutation     18
#> 17   permutation     26
#> 16   permutation     40
#> 23   permutation     34
#> 4    permutation     13
#> 2    permutation     30
#> 1    permutation     57
#> 5  normal_approx     11
#> 11   permutation    149
```

- `score` is the entropy of the gene set’s singular value spectrum –
  lower means more information-rich (more of the submatrix’s structure
  is captured by a couple of singular vectors).
- `zscore` compares `score` to the mean/sd of scores from random gene
  sets of the same size.
- `method` is `"permutation"` for gene sets whose `zscore` passed the
  fast screening cutoff (an empirical, permutation-based p-value was
  computed), or `"normal_approx"` otherwise (a fast p-value from the
  normal approximation to the same null; see
  [`?miea`](https://atusiniida.github.io/miear/reference/miea.md) for
  the full adaptive permutation procedure).
- `nPerm` is how many permutations were actually used (0 for
  `normal_approx` rows).

Notably, on this dataset the top gene sets (`SPINDLE`,
`MICROTUBULE_CYTOSKELETON`, `CYTOSKELETAL_PART`, …) are the same
cell-cycle/mitotic gene sets found by eemr’s EEM search – reassuring,
since both methods should detect a strongly coherent expression module,
even though MIEA doesn’t assume coherence as its model.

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
#>                             b0359    s0018     s0107    s0183     b0318
#> SPINDLE                  4.599389 1.607083 -1.500074 5.772255 1.2605212
#> MICROTUBULE_CYTOSKELETON 5.151288 1.779970 -1.937972 6.716125 1.1432915
#> CYTOSKELETAL_PART        5.818642 1.517366 -1.967881 6.418680 0.8246952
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
