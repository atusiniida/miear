#' Matrix Information Enrichment Analysis (MIEA)
#'
#' For each gene set in \code{geneSets}, scores information richness of its
#' expression profile using the entropy of the singular value spectrum of
#' its (row-standardized) expression submatrix: gene sets whose expression
#' is well explained by a few latent components (dominated by a couple of
#' large singular values, i.e. low entropy) are considered information-rich,
#' regardless of the shape of the pattern (coherent expression, a subgroup
#' bicluster, a periodic pattern, etc. -- MIEA does not assume a specific
#' model, unlike e.g. EEM). See Niida et al. (2010)
#' \doi{10.1093/bioinformatics/btq592}.
#'
#' For each gene set the algorithm is:
#' \enumerate{
#'   \item \strong{Score}: SVD the module's expression submatrix and compute
#'     the entropy of its normalized singular values (\code{score}, lower is
#'     more information-rich).
#'   \item \strong{Screening}: compare \code{score} to the mean/sd of
#'     \code{screeningB} null scores from random gene sets of the same size,
#'     giving a \code{zscore}. Gene sets with \code{zscore < screeningZ}
#'     become permutation candidates; the rest get a fast, approximate
#'     p-value from the normal distribution fit to that null.
#'   \item \strong{Adaptive permutation} (skipped if \code{adaptive = FALSE}):
#'     candidates are tested against \code{permB0} random gene sets of the
#'     same size; if the resulting p-value is below \code{pStop0}, the null
#'     is grown to \code{permB1} (and, if still below \code{pStop1}, to
#'     \code{permB2}) for a more precise p-value. This is the slow part of
#'     the algorithm -- set \code{adaptive = FALSE} to always use the fast
#'     \code{screeningB}-based normal-approximation p-value instead.
#' }
#' Null gene sets of a given size are cached and reused across all gene
#' sets of that size within one call, so the (possibly expensive) large
#' permutation nulls are only ever computed once.
#'
#' @param expr a numeric matrix of expression values with genes in rows and
#'   samples in columns. Must have rownames (gene ids); each row is
#'   internally standardized (mean 0, sd 1) before analysis.
#' @param geneSets a named list of character vectors, e.g.
#'   \code{list(SET1 = c("gene1", "gene2"), SET2 = c("gene3", "gene4"))}.
#'   Names are used as gene set ids. See \code{\link{read_gmt}} to load these
#'   from a GMT file.
#' @param minGeneSetSize,maxGeneSetSize gene sets whose size, after
#'   intersecting with the genes present in \code{expr}, falls outside
#'   \code{[minGeneSetSize, maxGeneSetSize]} are dropped (defaults \code{10}
#'   and \code{2000}).
#' @param screeningB number of random gene sets used to build the
#'   fast-screening null distribution for each gene set size (default
#'   \code{100}).
#' @param screeningZ z-score cutoff below which a gene set is treated as a
#'   permutation candidate (default \code{-2.5}). Ignored if
#'   \code{adaptive = FALSE}.
#' @param adaptive if \code{TRUE}, candidates identified by \code{screeningZ}
#'   get a precise p-value from adaptive permutation (Step 3 below); this is
#'   the slow part of the algorithm, since significant gene sets can require
#'   up to \code{permB2} permutations each. Default \code{FALSE} skips
#'   permutation entirely and reports the fast, normal-approximation p-value
#'   (from the \code{screeningB} null used for screening) for every gene set
#'   -- much faster, at the cost of precision for very small p-values (it is
#'   a poor approximation once the true p-value is much smaller than
#'   \code{1/screeningB}). Set to \code{TRUE} for precise, empirical p-values.
#' @param permB0,permB1,permB2 permutation counts for the three adaptive
#'   stages (defaults \code{1000}, \code{10000}, \code{100000}). Unused if
#'   \code{adaptive = FALSE}.
#' @param pStop0,pStop1 p-value thresholds that trigger growing the
#'   permutation null from \code{permB0} to \code{permB1}, and from
#'   \code{permB1} to \code{permB2} (defaults \code{0.01} and \code{0.001}).
#'   Unused if \code{adaptive = FALSE}.
#' @param verbose print progress (which gene set is being processed, and
#'   progress within a large permutation null growth, which is normally
#'   where most of the runtime goes) with elapsed time, to help track a long
#'   run (default \code{TRUE}).
#'
#' @return a list with three elements:
#'   \describe{
#'     \item{\code{result}}{a data.frame with one row per gene set that
#'       passed the size filter, sorted by increasing \code{pvalue}: columns
#'       \code{id}, \code{score} (the entropy, lower = more information-rich),
#'       \code{zscore}, \code{pvalue}, \code{method} (\code{"permutation"} or
#'       \code{"normal_approx"}, see Details), \code{nGenes} and \code{nPerm}
#'       (permutations actually used, \code{0} for \code{normal_approx}
#'       rows).}
#'     \item{\code{activity}}{a numeric matrix (gene sets x samples): the
#'       MIEA Activity Profile \eqn{A = \sigma_1 v_1} for every gene set in
#'       \code{result}, row order matching \code{result$id}.}
#'     \item{\code{loading}}{a named list (by gene set id) of named numeric
#'       vectors (by gene id): the MIEA Gene Loading \eqn{L = u_1} for every
#'       gene set in \code{result}.}
#'   }
#'
#' @examples
#' expr_file <- system.file("extdata", "test.tab", package = "miear")
#' gmt_file  <- system.file("extdata", "test.gmt", package = "miear")
#' expr <- as.matrix(read.table(expr_file, header = TRUE, row.names = 1,
#'                               sep = "\t", check.names = FALSE))
#' geneSets <- read_gmt(gmt_file)
#' res <- miea(expr, geneSets)
#' head(res$result)
#' @export
miea <- function(expr, geneSets,
                  minGeneSetSize = 10,
                  maxGeneSetSize = 2000,
                  screeningB = 100,
                  screeningZ = -2.5,
                  adaptive = FALSE,
                  permB0 = 1000,
                  permB1 = 10000,
                  permB2 = 100000,
                  pStop0 = 0.01,
                  pStop1 = 0.001,
                  verbose = TRUE) {
	if (!is.matrix(expr) || !is.numeric(expr)) {
		stop("expr must be a numeric matrix")
	}
	if (is.null(rownames(expr))) {
		stop("expr must have rownames (gene ids)")
	}
	if (!is.list(geneSets) || is.null(names(geneSets)) || any(names(geneSets) == "")) {
		stop("geneSets must be a named list of character vectors")
	}
	geneSets <- lapply(geneSets, as.character)

	storage.mode(expr) <- "double"

	out <- miea_cpp(expr, geneSets,
	                 as.integer(minGeneSetSize),
	                 as.integer(maxGeneSetSize),
	                 as.integer(screeningB),
	                 as.double(screeningZ),
	                 isTRUE(adaptive),
	                 as.integer(permB0),
	                 as.integer(permB1),
	                 as.integer(permB2),
	                 as.double(pStop0),
	                 as.double(pStop1),
	                 isTRUE(verbose))

	ord <- order(out$result$pvalue, out$result$score)
	out$result <- out$result[ord, , drop = FALSE]
	out$activity <- out$activity[ord, , drop = FALSE]
	out$loading <- out$loading[ord]
	out
}

#' Read a GMT gene set file
#'
#' Reads a tab-delimited GMT file (as used by MSigDB/GSEA: one gene set per
#' line, columns are id, description, gene1, gene2, ...) into a named list
#' suitable for \code{\link{miea}}.
#'
#' @param file path to a GMT file.
#' @return a named list of character vectors (gene set id -> gene ids).
#' @examples
#' gmt_file <- system.file("extdata", "test.gmt", package = "miear")
#' geneSets <- read_gmt(gmt_file)
#' length(geneSets)
#' geneSets[[1]]
#' @export
read_gmt <- function(file) {
	lines <- readLines(file)
	lines <- lines[nzchar(lines)]
	fields <- strsplit(lines, "\t")
	sets <- lapply(fields, function(x) x[-c(1, 2)])
	names(sets) <- vapply(fields, `[[`, character(1), 1)
	sets
}
