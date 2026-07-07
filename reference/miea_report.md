# GSEA-style HTML report of MIEA results

Writes a self-contained folder of HTML pages summarizing a
[`miea`](https://atusiniida.github.io/miear/reference/miea.md) result,
similar in spirit to a GSEA report: an `index.html` with a
sortable/searchable summary table of all gene sets, and one page per
gene set (linked from its id) showing its activity profile and top gene
loadings as plots.

## Usage

``` r
miea_report(
  result,
  outdir,
  title = "MIEA Report",
  pvalueCutoff = NULL,
  top = NULL
)
```

## Arguments

- result:

  the list returned by
  [`miea`](https://atusiniida.github.io/miear/reference/miea.md) (must
  have `$result`, `$activity` and `$loading`).

- outdir:

  directory to write the report to (created if it doesn't exist;
  existing `index.html`/`sets/` in it are overwritten).

- title:

  report title, shown at the top of `index.html`.

- pvalueCutoff:

  only include gene sets with `pvalue <=` this value (default `NULL`
  includes every gene set in `result`).

- top:

  include at most this many gene sets, the most significant first
  (applied after `pvalueCutoff`; default `NULL` means no limit).

## Value

the path to `index.html`, invisibly. Open it in a browser (e.g.
`utils::browseURL(...)`) to view the report.

## Examples

``` r
expr_file <- system.file("extdata", "test.tab", package = "miear")
gmt_file  <- system.file("extdata", "test.gmt", package = "miear")
expr <- as.matrix(read.table(expr_file, header = TRUE, row.names = 1,
                              sep = "\t", check.names = FALSE))
geneSets <- read_gmt(gmt_file)
res <- miea(expr, geneSets, verbose = FALSE)
# \donttest{
miea_report(res, tempfile("miea_report_"))
#> Report written to /var/folders/yt/5blglb452r97_bsmkx8v_xbh0000gn/T//RtmpcGCO1j/miea_report_8bd73a6d711e/index.html
# }
```
