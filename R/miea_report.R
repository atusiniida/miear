sanitize_id <- function(x) {
	gsub("[^A-Za-z0-9_.-]", "_", x)
}

plot_activity_png <- function(file, id, activity) {
	grDevices::png(file, width = 900, height = 260, res = 120)
	on.exit(grDevices::dev.off())
	graphics::par(mar = c(2, 4, 2, 1))
	cols <- ifelse(activity >= 0, "#B2182B", "#2166AC")
	graphics::barplot(activity, col = cols, border = NA, space = 0,
	                   names.arg = rep("", length(activity)),
	                   ylab = "Activity", main = id, cex.main = 0.9)
	graphics::abline(h = 0, col = "grey40")
}

plot_loading_png <- function(file, loading, topN = 20) {
	topN <- min(topN, length(loading))
	ord <- order(abs(loading), decreasing = TRUE)[seq_len(topN)]
	vals <- rev(loading[ord])
	grDevices::png(file, width = 520, height = 60 + topN * 18, res = 120)
	on.exit(grDevices::dev.off())
	graphics::par(mar = c(3, 9, 2, 1))
	graphics::barplot(vals, horiz = TRUE, las = 1,
	                   col = ifelse(vals >= 0, "#B2182B", "#2166AC"),
	                   main = "Top gene loadings", xlab = "Loading", cex.names = 0.8)
	graphics::abline(v = 0, col = "grey40")
}

gene_set_page_html <- function(id, row, activity_img, loading_img) {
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
			htmltools::tags$h2("Activity profile"),
			htmltools::tags$p("Each bar is one sample's activity (", htmltools::tags$code("A = sigma1 * v1"), ")."),
			htmltools::tags$img(src = activity_img, class = "plot"),
			htmltools::tags$h2("Gene loadings"),
			htmltools::tags$p("Genes with the largest contribution to the activity profile (", htmltools::tags$code("L = u1"), ")."),
			htmltools::tags$img(src = loading_img, class = "plot")
		)
	)
}

HTML_REPORT_CSS <- "
body { font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 0; background: #fafafa; color: #222; }
.container { max-width: 900px; margin: 0 auto; padding: 24px; }
h1 { font-size: 1.4em; word-break: break-all; }
h2 { font-size: 1.1em; margin-top: 28px; }
table.details { border-collapse: collapse; margin: 12px 0; }
table.details th { text-align: left; padding: 4px 12px 4px 0; color: #555; font-weight: 600; }
table.details td { padding: 4px 0; }
img.plot { max-width: 100%; border: 1px solid #ddd; border-radius: 4px; background: white; }
a { color: #2166AC; text-decoration: none; }
a:hover { text-decoration: underline; }
"

#' GSEA-style HTML report of MIEA results
#'
#' Writes a self-contained folder of HTML pages summarizing a
#' \code{\link{miea}} result, similar in spirit to a GSEA report: an
#' \code{index.html} with a sortable/searchable summary table of all gene
#' sets, and one page per gene set (linked from its id) showing its activity
#' profile and top gene loadings as plots.
#'
#' @param result the list returned by \code{\link{miea}} (must have
#'   \code{$result}, \code{$activity} and \code{$loading}).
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
#' miea_report(res, tempfile("miea_report_"))
#' }
#' @export
miea_report <- function(result, outdir, title = "MIEA Report",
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

	dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
	setsdir <- file.path(outdir, "sets")
	dir.create(setsdir, showWarnings = FALSE)

	safeIds <- make.unique(vapply(res$id, sanitize_id, character(1)))

	for (i in seq_len(nrow(res))) {
		id <- res$id[i]
		safeId <- safeIds[i]
		activity_file <- paste0(safeId, "_activity.png")
		loading_file <- paste0(safeId, "_loading.png")
		plot_activity_png(file.path(setsdir, activity_file), id, result$activity[id, ])
		plot_loading_png(file.path(setsdir, loading_file), result$loading[[id]])
		page <- gene_set_page_html(id, res[i, ], activity_file, loading_file)
		htmltools::save_html(page, file.path(setsdir, paste0(safeId, ".html")))
	}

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
		options = list(pageLength = 25, order = list(list(5, "asc"))),
		caption = htmltools::tags$caption(
			style = "caption-side: top; text-align: left;",
			htmltools::tags$h1(title),
			htmltools::tags$p(sprintf("%d gene sets, generated %s",
			                          nrow(res), format(Sys.time(), "%Y-%m-%d %H:%M")))
		)
	)
	dt <- DT::formatStyle(dt, "P-value",
		color = DT::styleInterval(0.05, c("#B2182B", "#222")),
		fontWeight = DT::styleInterval(0.05, c("bold", "normal")))
	dt <- DT::formatSignif(dt, "P-value", digits = 3)

	index_file <- file.path(outdir, "index.html")
	htmlwidgets::saveWidget(dt, index_file, selfcontained = TRUE, title = title)

	message("Report written to ", index_file)
	invisible(index_file)
}
