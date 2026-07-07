sanitize_id <- function(x) {
	gsub("[^A-Za-z0-9_.-]", "_", x)
}

diverging_palette <- function(n) {
	grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(n)
}

# Maps values symmetrically around 0 to the diverging palette, for use as a
# heatmap RowSideColors bar (e.g. gene loadings).
values_to_colors <- function(values) {
	zlim <- max(abs(values), na.rm = TRUE)
	if (!is.finite(zlim) || zlim == 0) zlim <- 1
	breaks <- seq(-zlim, zlim, length.out = 257)
	cols <- diverging_palette(256)
	cols[findInterval(values, breaks, all.inside = TRUE)]
}

# Activity Profile heatmap (gene sets x samples) for the report index page.
plot_activity_heatmap_png <- function(file, activity) {
	nSets <- nrow(activity)
	height <- min(1600, 160 + nSets * 14)
	grDevices::png(file, width = 950, height = height, res = 120)
	on.exit(grDevices::dev.off())
	zlim <- max(abs(activity), na.rm = TRUE)
	breaks <- seq(-zlim, zlim, length.out = 257)
	labRow <- if (nSets <= 80) rownames(activity) else NA
	stats::heatmap(activity, scale = "none", col = diverging_palette(256),
	                breaks = breaks, labCol = NA, labRow = labRow,
	                margins = c(2, 16), cexRow = 0.7,
	                main = "Activity profile (rows clustered)")
}

# Gene x sample expression heatmap for one gene set, with a row-side color
# bar showing each gene's loading.
plot_geneset_heatmap_png <- function(file, id, X, loading) {
	nGenes <- nrow(X)
	height <- min(1600, 140 + nGenes * 11)
	grDevices::png(file, width = 950, height = height, res = 120)
	on.exit(grDevices::dev.off())
	zlim <- max(abs(X), na.rm = TRUE)
	breaks <- seq(-zlim, zlim, length.out = 257)
	labRow <- if (nGenes <= 80) rownames(X) else NA
	stats::heatmap(X, scale = "none", col = diverging_palette(256), breaks = breaks,
	                RowSideColors = values_to_colors(loading),
	                labCol = NA, labRow = labRow, margins = c(2, 8), cexRow = 0.7,
	                main = id)
}

# A plain (non-DT) table of gene -> loading, sorted by decreasing |loading|,
# for the bottom of each gene set page.
loading_table_html <- function(loading) {
	ord <- order(abs(loading), decreasing = TRUE)
	loading <- loading[ord]
	rows <- lapply(seq_along(loading), function(i) {
		col <- if (loading[i] >= 0) "#B2182B" else "#2166AC"
		htmltools::tags$tr(
			htmltools::tags$td(names(loading)[i]),
			htmltools::tags$td(style = paste0("color:", col, ";"),
			                    format(loading[i], digits = 4, nsmall = 4))
		)
	})
	htmltools::tags$table(class = "loading",
		htmltools::tags$tr(htmltools::tags$th("Gene"), htmltools::tags$th("Loading")),
		rows
	)
}

gene_set_page_html <- function(id, row, heatmap_img, loading) {
	htmltools::tagList(
		htmltools::tags$head(
			htmltools::tags$title(id),
			htmltools::tags$style(htmltools::HTML(HTML_REPORT_CSS))
		),
		htmltools::tags$div(class = "container",
			htmltools::tags$p(htmltools::tags$a(href = "../index.html", "\u2190 back to summary")),
			htmltools::tags$h1(id),
			htmltools::tags$table(class = "details",
				htmltools::tags$tr(htmltools::tags$th("Score (entropy)"), htmltools::tags$td(format(row$score, digits = 4))),
				htmltools::tags$tr(htmltools::tags$th("Z-score"), htmltools::tags$td(format(row$zscore, digits = 4))),
				htmltools::tags$tr(htmltools::tags$th("P-value"), htmltools::tags$td(format(row$pvalue, digits = 4, scientific = TRUE))),
				htmltools::tags$tr(htmltools::tags$th("Method"), htmltools::tags$td(row$method)),
				htmltools::tags$tr(htmltools::tags$th("nGenes"), htmltools::tags$td(row$nGenes)),
				htmltools::tags$tr(htmltools::tags$th("nPerm"), htmltools::tags$td(row$nPerm))
			),
			htmltools::tags$h2("Gene x sample heatmap"),
			htmltools::tags$p("Row-standardized expression of this gene set's genes across samples ",
			                  "(rows and columns clustered). The color bar on the left shows each ",
			                  "gene's loading (", htmltools::tags$code("L = u1"), "): ",
			                  htmltools::tags$span(style = "color:#B2182B;", "red"), " = positive, ",
			                  htmltools::tags$span(style = "color:#2166AC;", "blue"), " = negative contribution ",
			                  "to the gene set's activity profile (", htmltools::tags$code("A = sigma1 * v1"), ")."),
			htmltools::tags$img(src = heatmap_img, class = "plot"),
			htmltools::tags$h2("Gene loadings"),
			loading_table_html(loading)
		)
	)
}

HTML_REPORT_CSS <- "
body { font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 0; background: #fafafa; color: #222; }
.container { max-width: 1000px; margin: 0 auto; padding: 24px; }
h1 { font-size: 1.4em; word-break: break-all; }
h2 { font-size: 1.1em; margin-top: 28px; }
table.details { border-collapse: collapse; margin: 12px 0; }
table.details th { text-align: left; padding: 4px 12px 4px 0; color: #555; font-weight: 600; }
table.details td { padding: 4px 0; }
table.loading { border-collapse: collapse; margin: 12px 0; max-width: 400px; }
table.loading th, table.loading td { text-align: left; padding: 3px 16px 3px 0; }
table.loading th { color: #555; font-weight: 600; border-bottom: 1px solid #ddd; }
table.loading tr:nth-child(even) { background: #f0f0f0; }
img.plot { max-width: 100%; border: 1px solid #ddd; border-radius: 4px; background: white; }
a { color: #2166AC; text-decoration: none; }
a:hover { text-decoration: underline; }
"

#' GSEA-style HTML report of MIEA results
#'
#' Writes a folder of HTML pages summarizing a \code{\link{miea}} result,
#' similar in spirit to a GSEA report: an \code{index.html} with an activity
#' profile heatmap and a sortable/searchable summary table of all gene sets,
#' and one page per gene set (linked from its id) with a gene x sample
#' expression heatmap (its genes' loadings shown as a row-side color bar),
#' followed by a table of the loading values themselves.
#'
#' @param result the list returned by \code{\link{miea}} (must have
#'   \code{$result}, \code{$activity} and \code{$loading}).
#' @param expr the same numeric matrix (genes x samples, with gene rownames)
#'   that was passed to \code{\link{miea}} to produce \code{result}; used to
#'   draw each gene set's expression heatmap.
#' @param outdir directory to write the report to (created if it doesn't
#'   exist; existing \code{index.html}/\code{sets/} in it are overwritten).
#' @param title report title, shown at the top of \code{index.html}.
#' @param pvalueCutoff only include gene sets with \code{pvalue <=} this
#'   value (default \code{NULL} includes every gene set in \code{result}).
#' @param top include at most this many gene sets, the most significant
#'   first (applied after \code{pvalueCutoff}; default \code{NULL} means no
#'   limit).
#'
#' @return the path to \code{index.html}, invisibly. Open it in a browser
#'   (e.g. \code{utils::browseURL(...)}) to view the report.
#'
#' @examples
#' expr_file <- system.file("extdata", "test.tab", package = "miear")
#' gmt_file  <- system.file("extdata", "test.gmt", package = "miear")
#' expr <- as.matrix(read.table(expr_file, header = TRUE, row.names = 1,
#'                               sep = "\t", check.names = FALSE))
#' geneSets <- read_gmt(gmt_file)
#' res <- miea(expr, geneSets, verbose = FALSE)
#' \donttest{
#' miea_report(res, expr, tempfile("miea_report_"))
#' }
#' @export
miea_report <- function(result, expr, outdir, title = "MIEA Report",
                         pvalueCutoff = NULL, top = NULL) {
	if (!requireNamespace("DT", quietly = TRUE) ||
	    !requireNamespace("htmltools", quietly = TRUE) ||
	    !requireNamespace("htmlwidgets", quietly = TRUE)) {
		stop("miea_report() requires the 'DT', 'htmltools' and 'htmlwidgets' packages: ",
		     "install.packages(c(\"DT\", \"htmltools\", \"htmlwidgets\"))")
	}
	if (!all(c("result", "activity", "loading") %in% names(result))) {
		stop("result must be a list with 'result', 'activity' and 'loading', as returned by miea()")
	}
	if (!is.matrix(expr) || !is.numeric(expr)) {
		stop("expr must be a numeric matrix")
	}

	res <- result$result
	if (!is.null(pvalueCutoff)) {
		res <- res[res$pvalue <= pvalueCutoff, , drop = FALSE]
	}
	if (!is.null(top)) {
		res <- res[seq_len(min(top, nrow(res))), , drop = FALSE]
	}
	if (nrow(res) == 0) {
		stop("no gene sets left after filtering")
	}

	# standardize expr rows (mean 0, sd 1), matching what miea() does
	# internally, so the heatmaps are on the same scale as the loadings.
	exprStd <- t(scale(t(expr)))
	exprStd[is.nan(exprStd)] <- 0

	dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
	setsdir <- file.path(outdir, "sets")
	unlink(setsdir, recursive = TRUE)
	dir.create(setsdir, showWarnings = FALSE)

	safeIds <- make.unique(vapply(res$id, sanitize_id, character(1)))

	for (i in seq_len(nrow(res))) {
		id <- res$id[i]
		safeId <- safeIds[i]
		loading <- result$loading[[id]]
		commonGenes <- intersect(names(loading), rownames(exprStd))
		X <- exprStd[commonGenes, , drop = FALSE]
		loadingOrdered <- loading[commonGenes]

		heatmap_file <- paste0(safeId, "_heatmap.png")
		plot_geneset_heatmap_png(file.path(setsdir, heatmap_file), id, X, loadingOrdered)
		page <- gene_set_page_html(id, res[i, ], heatmap_file, loadingOrdered)
		htmltools::save_html(page, file.path(setsdir, paste0(safeId, ".html")))
	}

	activity_heatmap_file <- "activity_heatmap.png"
	plot_activity_heatmap_png(file.path(outdir, activity_heatmap_file),
	                           result$activity[res$id, , drop = FALSE])

	tableData <- data.frame(
		Rank = seq_len(nrow(res)),
		id = sprintf('<a href="sets/%s.html">%s</a>', safeIds, res$id),
		nGenes = res$nGenes,
		score = round(res$score, 4),
		zscore = round(res$zscore, 3),
		pvalue = res$pvalue,
		method = res$method,
		nPerm = res$nPerm,
		check.names = FALSE,
		stringsAsFactors = FALSE
	)
	names(tableData)[names(tableData) == "id"] <- "Gene set"
	names(tableData)[c(4, 5, 6, 7, 8)] <- c("Score", "Z-score", "P-value", "Method", "nPerm")

	dt <- DT::datatable(
		tableData,
		escape = FALSE,
		rownames = FALSE,
		filter = "top",
		options = list(pageLength = 25, order = list(list(5, "asc")))
	)
	dt <- DT::formatStyle(dt, "P-value",
		color = DT::styleInterval(0.05, c("#B2182B", "#222")),
		fontWeight = DT::styleInterval(0.05, c("bold", "normal")))
	dt <- DT::formatSignif(dt, "P-value", digits = 3)

	indexPage <- htmltools::tagList(
		htmltools::tags$head(
			htmltools::tags$title(title),
			htmltools::tags$style(htmltools::HTML(HTML_REPORT_CSS))
		),
		htmltools::tags$div(class = "container",
			htmltools::tags$h1(title),
			htmltools::tags$p(sprintf("%d gene sets, generated %s",
			                          nrow(res), format(Sys.time(), "%Y-%m-%d %H:%M"))),
			htmltools::tags$h2("Activity profile heatmap"),
			htmltools::tags$img(src = activity_heatmap_file, class = "plot"),
			htmltools::tags$h2("Gene sets"),
			dt
		)
	)

	index_file <- file.path(outdir, "index.html")
	htmltools::save_html(indexPage, index_file)

	message("Report written to ", index_file)
	invisible(index_file)
}
