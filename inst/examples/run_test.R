#!/usr/bin/env Rscript
#
# Runs miea() on the sample dataset (the same one bundled with the eemr
# package: EEMcpp/accepted/eemCpp/data/{test.tab,test.gmt}) and prints the
# top gene sets by information richness (lowest score / p-value first).
#
# Usage:
#   Rscript run_test.R
#
library(miear)

expr_file <- system.file("extdata", "test.tab", package = "miear")
gmt_file  <- system.file("extdata", "test.gmt", package = "miear")

expr <- as.matrix(read.table(expr_file, header = TRUE, row.names = 1,
                              sep = "\t", check.names = FALSE))
geneSets <- read_gmt(gmt_file)

cat(sprintf("expr: %d genes x %d samples\n", nrow(expr), ncol(expr)))
cat(sprintf("geneSets: %d sets\n", length(geneSets)))

# adaptive = FALSE (the default) uses a fast, normal-approximation p-value;
# pass adaptive = TRUE for precise, permutation-based p-values (slower).
res <- miea(expr, geneSets)

cat("\nTop 10 gene sets:\n")
print(head(res$result[, c("id", "score", "zscore", "pvalue", "method", "nGenes")], 10))

cat(sprintf("\nactivity matrix: %d gene sets x %d samples\n",
            nrow(res$activity), ncol(res$activity)))
print(res$activity[1:5, 1:5])

cat("\ngene loading for the top gene set:\n")
print(head(sort(abs(res$loading[[1]]), decreasing = TRUE)))
