# Matrix Information Enrichment Analysis (MIEA)

For each gene set in `geneSets`, scores information richness of its
expression profile using the entropy of the singular value spectrum of
its (row-standardized) expression submatrix: gene sets whose expression
is well explained by a few latent components (dominated by a couple of
large singular values, i.e. low entropy) are considered
information-rich, regardless of the shape of the pattern (coherent
expression, a subgroup bicluster, a periodic pattern, etc. – MIEA does
not assume a specific model, unlike e.g. EEM). See Niida et al. (2010)
[doi:10.1093/bioinformatics/btq592](https://doi.org/10.1093/bioinformatics/btq592)
.

## Usage

``` r
miea(
  expr,
  geneSets,
  minGeneSetSize = 10,
  maxGeneSetSize = 2000,
  screeningB = 100,
  screeningZ = -2.5,
  permB0 = 1000,
  permB1 = 10000,
  permB2 = 1e+05,
  pStop0 = 0.01,
  pStop1 = 0.001
)
```

## Arguments

- expr:

  a numeric matrix of expression values with genes in rows and samples
  in columns. Must have rownames (gene ids); each row is internally
  standardized (mean 0, sd 1) before analysis.

- geneSets:

  a named list of character vectors, e.g.
  `list(SET1 = c("gene1", "gene2"), SET2 = c("gene3", "gene4"))`. Names
  are used as gene set ids. See
  [`read_gmt`](https://atusiniida.github.io/miear/reference/read_gmt.md)
  to load these from a GMT file.

- minGeneSetSize, maxGeneSetSize:

  gene sets whose size, after intersecting with the genes present in
  `expr`, falls outside `[minGeneSetSize, maxGeneSetSize]` are dropped
  (defaults `10` and `2000`).

- screeningB:

  number of random gene sets used to build the fast-screening null
  distribution for each gene set size (default `100`).

- screeningZ:

  z-score cutoff below which a gene set is treated as a permutation
  candidate (default `-2.5`).

- permB0, permB1, permB2:

  permutation counts for the three adaptive stages (defaults `1000`,
  `10000`, `100000`).

- pStop0, pStop1:

  p-value thresholds that trigger growing the permutation null from
  `permB0` to `permB1`, and from `permB1` to `permB2` (defaults `0.01`
  and `0.001`).

## Value

a list with three elements:

- `result`:

  a data.frame with one row per gene set that passed the size filter,
  sorted by increasing `pvalue`: columns `id`, `score` (the entropy,
  lower = more information-rich), `zscore`, `pvalue`, `method`
  (`"permutation"` or `"normal_approx"`, see Details), `nGenes` and
  `nPerm` (permutations actually used, `0` for `normal_approx` rows).

- `activity`:

  a numeric matrix (gene sets x samples): the MIEA Activity Profile \\A
  = \sigma_1 v_1\\ for every gene set in `result`, row order matching
  `result$id`.

- `loading`:

  a named list (by gene set id) of named numeric vectors (by gene id):
  the MIEA Gene Loading \\L = u_1\\ for every gene set in `result`.

## Details

For each gene set the algorithm is:

1.  **Score**: SVD the module's expression submatrix and compute the
    entropy of its normalized singular values (`score`, lower is more
    information-rich).

2.  **Screening**: compare `score` to the mean/sd of `screeningB` null
    scores from random gene sets of the same size, giving a `zscore`.
    Gene sets with `zscore < screeningZ` become permutation candidates;
    the rest get a fast, approximate p-value from the normal
    distribution fit to that null.

3.  **Adaptive permutation**: candidates are tested against `permB0`
    random gene sets of the same size; if the resulting p-value is below
    `pStop0`, the null is grown to `permB1` (and, if still below
    `pStop1`, to `permB2`) for a more precise p-value.

Null gene sets of a given size are cached and reused across all gene
sets of that size within one call, so the (possibly expensive) large
permutation nulls are only ever computed once.

## Examples

``` r
expr_file <- system.file("extdata", "test.tab", package = "miear")
gmt_file  <- system.file("extdata", "test.gmt", package = "miear")
expr <- as.matrix(read.table(expr_file, header = TRUE, row.names = 1,
                              sep = "\t", check.names = FALSE))
geneSets <- read_gmt(gmt_file)
res <- miea(expr, geneSets)
head(res$result)
#>                              id    score     zscore       pvalue      method
#> 19                      SPINDLE 1.979794 -14.183925 0.0000099999 permutation
#> 6      MICROTUBULE_CYTOSKELETON 2.629040  -8.316743 0.0000099999 permutation
#> 17            CYTOSKELETAL_PART 3.018378  -6.635351 0.0000099999 permutation
#> 16 NON_MEMBRANE_BOUND_ORGANELLE 3.443596  -5.714468 0.0000599994 permutation
#> 23                 CYTOSKELETON 3.296205  -5.192841 0.0000899991 permutation
#> 4     EXTRACELLULAR_MATRIX_PART 2.379597  -5.617687 0.0001799982 permutation
#>    nGenes  nPerm
#> 19     10 100000
#> 6      18 100000
#> 17     26 100000
#> 16     40 100000
#> 23     34 100000
#> 4      13 100000
```
