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
  adaptive = FALSE,
  permB0 = 1000,
  permB1 = 10000,
  permB2 = 1e+05,
  pStop0 = 0.01,
  pStop1 = 0.001,
  verbose = TRUE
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
  candidate (default `-2.5`). Ignored if `adaptive = FALSE`.

- adaptive:

  if `TRUE`, candidates identified by `screeningZ` get a precise p-value
  from adaptive permutation (Step 3 below); this is the slow part of the
  algorithm, since significant gene sets can require up to `permB2`
  permutations each. Default `FALSE` skips permutation entirely and
  reports the fast, normal-approximation p-value (from the `screeningB`
  null used for screening) for every gene set – much faster, at the cost
  of precision for very small p-values (it is a poor approximation once
  the true p-value is much smaller than `1/screeningB`). Set to `TRUE`
  for precise, empirical p-values.

- permB0, permB1, permB2:

  permutation counts for the three adaptive stages (defaults `1000`,
  `10000`, `100000`). Unused if `adaptive = FALSE`.

- pStop0, pStop1:

  p-value thresholds that trigger growing the permutation null from
  `permB0` to `permB1`, and from `permB1` to `permB2` (defaults `0.01`
  and `0.001`). Unused if `adaptive = FALSE`.

- verbose:

  print progress (which gene set is being processed, and progress within
  a large permutation null growth, which is normally where most of the
  runtime goes) with elapsed time, to help track a long run (default
  `TRUE`).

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

3.  **Adaptive permutation** (skipped if `adaptive = FALSE`): candidates
    are tested against `permB0` random gene sets of the same size; if
    the resulting p-value is below `pStop0`, the null is grown to
    `permB1` (and, if still below `pStop1`, to `permB2`) for a more
    precise p-value. This is the slow part of the algorithm – set
    `adaptive = FALSE` to always use the fast `screeningB`-based
    normal-approximation p-value instead.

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
#> [0.0s] miea: analyzing 100 gene sets (1000 genes x 118 samples)
#> [0.0s] [1/100] NUCLEOPLASM: skipped (size 7 out of range)
#> [0.0s] [2/100] EXTRINSIC_TO_PLASMA_MEMBRANE: skipped (size 1 out of range)
#> [0.0s] [3/100] ORGANELLE_PART (n=57)...
#> [0.0s]   -> score=3.775 z=-3.54 method=normal_approx pvalue=0.0001999 nPerm=0
#> [0.0s] [4/100] CELL_PROJECTION_PART: skipped (size 2 out of range)
#> [0.0s] [5/100] CYTOPLASMIC_VESICLE_MEMBRANE: skipped (size 2 out of range)
#> [0.0s] [6/100] GOLGI_MEMBRANE: skipped (size 2 out of range)
#> [0.0s] [7/100] MITOCHONDRIAL_OUTER_MEMBRANE: skipped (size 1 out of range)
#> [0.0s] [8/100] ORGANELLAR_RIBOSOME: skipped (size 0 out of range)
#> [0.0s] [9/100] ORGANELLAR_SMALL_RIBOSOMAL_SUBUNIT: skipped (size 0 out of range)
#> [0.0s] [10/100] INTRINSIC_TO_ENDOPLASMIC_RETICULUM_MEMBRANE: skipped (size 2 out of range)
#> [0.0s] [11/100] BRUSH_BORDER: skipped (size 0 out of range)
#> [0.0s] [12/100] MITOCHONDRIAL_SMALL_RIBOSOMAL_SUBUNIT: skipped (size 0 out of range)
#> [0.0s] [13/100] PROTEINACEOUS_EXTRACELLULAR_MATRIX (n=30)...
#> [0.0s]   -> score=3.198 z=-3.64 method=normal_approx pvalue=0.0001378 nPerm=0
#> [0.0s] [14/100] INTRINSIC_TO_PLASMA_MEMBRANE (n=93)...
#> [0.1s]   -> score=4.203 z=-1.33 method=normal_approx pvalue=0.0917 nPerm=0
#> [0.1s] [15/100] ORGANELLE_INNER_MEMBRANE: skipped (size 0 out of range)
#> [0.1s] [16/100] OLIGOSACCHARYL_TRANSFERASE_COMPLEX: skipped (size 1 out of range)
#> [0.1s] [17/100] ADHERENS_JUNCTION: skipped (size 3 out of range)
#> [0.1s] [18/100] PEROXISOMAL_MEMBRANE: skipped (size 0 out of range)
#> [0.1s] [19/100] SARCOMERE: skipped (size 1 out of range)
#> [0.1s] [20/100] EXTERNAL_SIDE_OF_PLASMA_MEMBRANE: skipped (size 3 out of range)
#> [0.1s] [21/100] EUKARYOTIC_TRANSLATION_INITIATION_FACTOR_3_COMPLEX: skipped (size 0 out of range)
#> [0.1s] [22/100] VESICULAR_FRACTION: skipped (size 3 out of range)
#> [0.1s] [23/100] EXTRACELLULAR_MATRIX_PART (n=13)...
#> [0.1s]   -> score=2.38 z=-6.37 method=normal_approx pvalue=9.567e-11 nPerm=0
#> [0.1s] [24/100] CELL_SURFACE (n=11)...
#> [0.1s]   -> score=2.287 z=-2.1 method=normal_approx pvalue=0.01777 nPerm=0
#> [0.1s] [25/100] CELL_JUNCTION: skipped (size 9 out of range)
#> [0.1s] [26/100] MITOCHONDRIAL_PART: skipped (size 3 out of range)
#> [0.1s] [27/100] PROTEIN_SERINE_THREONINE_PHOSPHATASE_COMPLEX: skipped (size 0 out of range)
#> [0.1s] [28/100] AXON: skipped (size 2 out of range)
#> [0.1s] [29/100] RIBONUCLEOPROTEIN_COMPLEX: skipped (size 0 out of range)
#> [0.1s] [30/100] COATED_VESICLE: skipped (size 2 out of range)
#> [0.1s] [31/100] MICROTUBULE_ASSOCIATED_COMPLEX: skipped (size 4 out of range)
#> [0.1s] [32/100] CHROMATIN: skipped (size 0 out of range)
#> [0.1s] [33/100] SYNAPSE_PART: skipped (size 0 out of range)
#> [0.1s] [34/100] INTERMEDIATE_FILAMENT_CYTOSKELETON: skipped (size 6 out of range)
#> [0.1s] [35/100] MEMBRANE_BOUND_VESICLE: skipped (size 8 out of range)
#> [0.1s] [36/100] NUCLEAR_REPLICATION_FORK: skipped (size 0 out of range)
#> [0.1s] [37/100] MICROTUBULE_CYTOSKELETON (n=18)...
#> [0.1s]   -> score=2.629 z=-8.93 method=normal_approx pvalue=2.159e-19 nPerm=0
#> [0.1s] [38/100] EXTRACELLULAR_REGION (n=93)...
#> [0.1s]   -> score=4.216 z=-0.307 method=normal_approx pvalue=0.3793 nPerm=0
#> [0.1s] [39/100] SPINDLE_POLE: skipped (size 4 out of range)
#> [0.1s] [40/100] LATE_ENDOSOME: skipped (size 2 out of range)
#> [0.1s] [41/100] INTRINSIC_TO_MEMBRANE (n=115)...
#> [0.1s]   -> score=4.341 z=-1.26 method=normal_approx pvalue=0.1035 nPerm=0
#> [0.1s] [42/100] CYTOPLASMIC_PART (n=79)...
#> [0.2s]   -> score=4.093 z=-0.345 method=normal_approx pvalue=0.3649 nPerm=0
#> [0.2s] [43/100] VESICLE_COAT: skipped (size 1 out of range)
#> [0.2s] [44/100] CONTRACTILE_FIBER: skipped (size 4 out of range)
#> [0.2s] [45/100] MYOFIBRIL: skipped (size 4 out of range)
#> [0.2s] [46/100] MITOCHONDRIAL_MEMBRANE: skipped (size 1 out of range)
#> [0.2s] [47/100] INTEGRAL_TO_GOLGI_MEMBRANE: skipped (size 0 out of range)
#> [0.2s] [48/100] SMALL_NUCLEAR_RIBONUCLEOPROTEIN_COMPLEX: skipped (size 0 out of range)
#> [0.2s] [49/100] NUCLEAR_CHROMOSOME: skipped (size 2 out of range)
#> [0.2s] [50/100] MEMBRANE_PART (n=132)...
#> [0.3s]   -> score=4.392 z=-1.6 method=normal_approx pvalue=0.05459 nPerm=0
#> [0.3s] [51/100] GOLGI_APPARATUS: skipped (size 8 out of range)
#> [0.3s] [52/100] CHROMATIN_REMODELING_COMPLEX: skipped (size 0 out of range)
#> [0.3s] [53/100] TIGHT_JUNCTION: skipped (size 2 out of range)
#> [0.3s] [54/100] INTEGRAL_TO_ENDOPLASMIC_RETICULUM_MEMBRANE: skipped (size 2 out of range)
#> [0.3s] [55/100] BASEMENT_MEMBRANE: skipped (size 6 out of range)
#> [0.3s] [56/100] INTERCELLULAR_JUNCTION: skipped (size 6 out of range)
#> [0.3s] [57/100] LYTIC_VACUOLE: skipped (size 7 out of range)
#> [0.3s] [58/100] MICROTUBULE_ORGANIZING_CENTER_PART: skipped (size 3 out of range)
#> [0.3s] [59/100] MEMBRANE (n=149)...
#> [0.3s]   -> score=4.419 z=-2.47 method=normal_approx pvalue=0.006714 nPerm=0
#> [0.3s] [60/100] CORNIFIED_ENVELOPE: skipped (size 2 out of range)
#> [0.3s] [61/100] NUCLEAR_PART (n=15)...
#> [0.3s]   -> score=2.611 z=-0.948 method=normal_approx pvalue=0.1715 nPerm=0
#> [0.3s] [62/100] CYTOPLASM (n=133)...
#> [0.4s]   -> score=4.404 z=-0.853 method=normal_approx pvalue=0.1969 nPerm=0
#> [0.4s] [63/100] NADH_DEHYDROGENASE_COMPLEX: skipped (size 0 out of range)
#> [0.4s] [64/100] ORGANELLE_LUMEN (n=10)...
#> [0.4s]   -> score=2.203 z=-2.47 method=normal_approx pvalue=0.006699 nPerm=0
#> [0.4s] [65/100] UBIQUITIN_LIGASE_COMPLEX: skipped (size 0 out of range)
#> [0.4s] [66/100] BASAL_LAMINA: skipped (size 2 out of range)
#> [0.4s] [67/100] ENDOPLASMIC_RETICULUM_MEMBRANE: skipped (size 5 out of range)
#> [0.4s] [68/100] ENDOPLASMIC_RETICULUM (n=19)...
#> [0.4s]   -> score=2.875 z=1.49 method=normal_approx pvalue=0.9324 nPerm=0
#> [0.4s] [69/100] NUCLEAR_LUMEN: skipped (size 9 out of range)
#> [0.4s] [70/100] KINESIN_COMPLEX: skipped (size 1 out of range)
#> [0.4s] [71/100] NON_MEMBRANE_BOUND_ORGANELLE (n=40)...
#> [0.4s]   -> score=3.444 z=-5.08 method=normal_approx pvalue=1.877e-07 nPerm=0
#> [0.4s] [72/100] DNA_DIRECTED_RNA_POLYMERASE_COMPLEX: skipped (size 0 out of range)
#> [0.4s] [73/100] INSOLUBLE_FRACTION: skipped (size 1 out of range)
#> [0.4s] [74/100] VESICLE: skipped (size 8 out of range)
#> [0.4s] [75/100] CYTOSOLIC_PART: skipped (size 3 out of range)
#> [0.4s] [76/100] CYTOSKELETAL_PART (n=26)...
#> [0.4s]   -> score=3.018 z=-6.21 method=normal_approx pvalue=2.704e-10 nPerm=0
#> [0.4s] [77/100] GOLGI_APPARATUS_PART: skipped (size 3 out of range)
#> [0.4s] [78/100] PROTEASOME_COMPLEX: skipped (size 0 out of range)
#> [0.4s] [79/100] PORE_COMPLEX: skipped (size 1 out of range)
#> [0.4s] [80/100] NUCLEUS (n=67)...
#> [0.5s]   -> score=3.933 z=-2.07 method=normal_approx pvalue=0.01915 nPerm=0
#> [0.5s] [81/100] SPINDLE (n=10)...
#> [0.5s]   -> score=1.98 z=-14.4 method=normal_approx pvalue=3.548e-47 nPerm=0
#> [0.5s] [82/100] INTERCALATED_DISC: skipped (size 1 out of range)
#> [0.5s] [83/100] VACUOLE: skipped (size 7 out of range)
#> [0.5s] [84/100] CELL_FRACTION (n=37)...
#> [0.5s]   -> score=3.496 z=2.47 method=normal_approx pvalue=0.9932 nPerm=0
#> [0.5s] [85/100] CYTOSOL (n=14)...
#> [0.5s]   -> score=2.561 z=-0.268 method=normal_approx pvalue=0.3945 nPerm=0
#> [0.5s] [86/100] ORGANELLE_MEMBRANE (n=13)...
#> [0.5s]   -> score=2.481 z=-0.836 method=normal_approx pvalue=0.2016 nPerm=0
#> [0.5s] [87/100] CYTOSKELETON (n=34)...
#> [0.5s]   -> score=3.296 z=-5.56 method=normal_approx pvalue=1.371e-08 nPerm=0
#> [0.5s] [88/100] LAMELLIPODIUM: skipped (size 3 out of range)
#> [0.5s] [89/100] SYNAPTIC_VESICLE: skipped (size 0 out of range)
#> [0.5s] [90/100] NUCLEAR_MATRIX: skipped (size 1 out of range)
#> [0.5s] [91/100] NUCLEAR_ENVELOPE_ENDOPLASMIC_RETICULUM_NETWORK: skipped (size 6 out of range)
#> [0.5s] [92/100] ENDOCYTIC_VESICLE: skipped (size 2 out of range)
#> [0.5s] [93/100] IMMUNOLOGICAL_SYNAPSE: skipped (size 3 out of range)
#> [0.5s] [94/100] PEROXISOMAL_PART: skipped (size 1 out of range)
#> [0.5s] [95/100] CYTOPLASMIC_VESICLE: skipped (size 8 out of range)
#> [0.5s] [96/100] CHROMOSOME__PERICENTRIC_REGION: skipped (size 5 out of range)
#> [0.5s] [97/100] VOLTAGE_GATED_CALCIUM_CHANNEL_COMPLEX: skipped (size 0 out of range)
#> [0.5s] [98/100] ANCHORED_TO_MEMBRANE: skipped (size 2 out of range)
#> [0.5s] [99/100] MEDIATOR_COMPLEX: skipped (size 0 out of range)
#> [0.5s] [100/100] MITOCHONDRIAL_MATRIX: skipped (size 0 out of range)
#> [0.5s] miea: done, 23 / 100 gene sets analyzed
head(res$result)
#>                              id    score     zscore       pvalue        method
#> 19                      SPINDLE 1.979794 -14.378166 3.547505e-47 normal_approx
#> 6      MICROTUBULE_CYTOSKELETON 2.629040  -8.928528 2.158581e-19 normal_approx
#> 4     EXTRACELLULAR_MATRIX_PART 2.379597  -6.368134 9.567080e-11 normal_approx
#> 17            CYTOSKELETAL_PART 3.018378  -6.206768 2.704272e-10 normal_approx
#> 23                 CYTOSKELETON 3.296205  -5.557173 1.370894e-08 normal_approx
#> 16 NON_MEMBRANE_BOUND_ORGANELLE 3.443596  -5.081048 1.876793e-07 normal_approx
#>    nGenes nPerm
#> 19     10     0
#> 6      18     0
#> 4      13     0
#> 17     26     0
#> 23     34     0
#> 16     40     0
```
