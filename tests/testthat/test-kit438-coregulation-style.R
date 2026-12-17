# KIT-438 restyle (owner, 2026-12-17): the co- and anti-regulation tab follows the app's own layout idiom (the differential analysis
# tab, mod_omic_da_panels.R): controls in a wellPanel of full-width inputs, the figure on the white rounded panel, plot text in the
# app's sans-serif on white with the theme_bw ink, the diverging scale unchanged. Structure only: no statistics, no strings.

test_that("KIT-438 style: the controls sit in a well and the figure on the white rounded panel", {
    if (!exists("mod_integration_coregulation_ui", mode = "function")) {
        expect_true(FALSE, label = "mod_integration_coregulation_ui exists")
        return(invisible())
    }
    html <- as.character(htmltools::renderTags(mod_integration_coregulation_ui("co"))$html)
    expect_match(html, '<div class="well">', fixed = TRUE)
    expect_true(exists("INTEGRATION_COREGULATION_PANEL_STYLE"), label = "the panel style constant exists")
    expect_match(html, "background-color: white; border-radius: 8px", fixed = TRUE)
    # The inputs fill their column, as the differential analysis tab's selects do (width = "100%"): six inputs here.
    expect_gte(lengths(regmatches(html, gregexpr('width:\\s*100%', html, perl = TRUE))), 6L)
})

test_that("KIT-438 style: the figure carries the app's font, white background and the same diverging scale", {
    if (!exists("integrationCoregulationFigure", mode = "function") || !exists("INTEGRATION_COREGULATION_FONT")) {
        expect_true(FALSE, label = "the figure theme exists")
        return(invisible())
    }
    cells <- integrationCoregulationCells()
    cells <- cells[cells$cell != INTEGRATION_COREGULATION_CENTRE, ]
    n <- nrow(cells)
    pairs <- data.frame(pair_id = sprintf("p%d", seq_len(n)), gene_key = sprintf("g%d", seq_len(n)), cell = cells$cell, tested = TRUE,
        kept = TRUE, rank = 1L, rna_id = sprintf("r%d", seq_len(n)), rna_name = NA_character_, protein_id = sprintf("q%d", seq_len(n)),
        protein_names = NA_character_, rna_log2fc = seq(-2, 2, length.out = n), protein_log2fc = seq(2, -2, length.out = n),
        rna_padj = 0.01, protein_padj = 0.01, rna_called = cells$rna != "none", protein_called = cells$protein != "none",
        stringsAsFactors = FALSE)
    result <- list(pairs = pairs, settings = list(colour_limit = 2))
    layout <- integrationCoregulationLayoutOf(result)
    figure <- plotly::plotly_build(integrationCoregulationFigure(layout, result, integrationGuiTexts()))$x
    expect_identical(figure$layout$font$family, INTEGRATION_COREGULATION_FONT)
    expect_identical(figure$layout$paper_bgcolor, "white")
    expect_identical(figure$layout$plot_bgcolor, "white")
    expect_identical(figure$layout$hoverlabel$bgcolor, "white")
    scale <- unlist(lapply(integrationCoregulationColourscale(), `[[`, 2L))
    expect_identical(scale, rev(RColorBrewer::brewer.pal(11L, "RdBu")))
})

test_that("KIT-438 style: the summary and the details are wells, the tables are Bootstrap 3 condensed tables", {
    source_lines <- readLines(testthat::test_path("..", "..", "R", "mod_integration_coregulation.R"), warn = FALSE)
    code <- paste(source_lines, collapse = "\n")
    expect_match(code, "shiny::wellPanel(integrationCoregulationSummaryUi(", fixed = TRUE)
    expect_match(code, 'shiny::wellPanel(role = "status"', fixed = TRUE)
    expect_false(grepl("table-sm", code, fixed = TRUE))
})

# ---- KIT-438 grid follow-up (VAL-1053): cells sized to the genes drawn, no outlines, no overlapping headers, a clear colour bar.
k438GridResult <- function(per_cell) {
    cells <- integrationCoregulationCells()
    cells <- cells[cells$cell != INTEGRATION_COREGULATION_CENTRE, ]
    n <- nrow(cells) * per_cell
    k <- rep(seq_len(nrow(cells)), each = per_cell)
    set <- withr::with_seed(1L, stats::runif(2L * n, -2, 2))
    pairs <- data.frame(pair_id = sprintf("p%04d", seq_len(n)), gene_key = sprintf("g%04d", seq_len(n)), cell = cells$cell[k], tested = TRUE,
        kept = TRUE, rank = rep(seq_len(per_cell), nrow(cells)), rna_id = sprintf("r%04d", seq_len(n)), rna_name = NA_character_,
        protein_id = sprintf("q%04d", seq_len(n)), protein_names = NA_character_, rna_log2fc = set[seq_len(n)],
        protein_log2fc = set[n + seq_len(n)], rna_padj = 0.01, protein_padj = 0.01, rna_called = cells$rna[k] != "none",
        protein_called = cells$protein[k] != "none", stringsAsFactors = FALSE)
    list(pairs = pairs, settings = list(colour_limit = 2))
}
k438GridFigure <- function(per_cell, centre_open = FALSE) {
    result <- k438GridResult(per_cell)
    layout <- integrationCoregulationLayoutOf(result, centre_open = centre_open)
    list(layout = layout, figure = plotly::plotly_build(integrationCoregulationFigure(layout, result, integrationGuiTexts()))$x$layout)
}

test_that("KIT-438 grid: the figure is as high as the genes drawn, with no cell outlines", {
    if (!exists("INTEGRATION_COREGULATION_ROW_PX")) {
        expect_true(FALSE, label = "the grid sizing constants exist")
        return(invisible())
    }
    few <- k438GridFigure(5L)
    many <- k438GridFigure(100L)
    expect_lt(few$figure$height, 500)
    expect_gt(many$figure$height, few$figure$height + 3 * 3 * INTEGRATION_COREGULATION_ROW_PX)
    # No cell outlines, no fixed large boxes: every sub-plot's own height follows its rows (a one-row grid row is one row high).
    for (axis in grep("^[xy]axis", names(few$figure), value = TRUE)) expect_false(isTRUE(few$figure[[axis]]$showline), info = axis)
    heights <- vapply(grep("^yaxis", names(few$figure), value = TRUE), function(axis) diff(few$figure[[axis]]$domain) * few$figure$height,
        numeric(1))
    expect_true(all(heights < 2 * INTEGRATION_COREGULATION_ROW_PX))
    # Five genes in a cell span its width (5 to a row); 100 genes wrap at 20 to a row, five rows.
    expect_identical(few$layout$per_row, 5L)
    expect_identical(many$layout$per_row, 20L)
    expect_identical(max(many$layout$cells$rows), 5L)
})

test_that("KIT-438 grid: a grid row that holds the collapsed centre cell is as high as its other cells' genes", {
    if (!exists("INTEGRATION_COREGULATION_ROW_PX")) {
        expect_true(FALSE, label = "the grid sizing constants exist")
        return(invisible())
    }
    # 100 genes in each of the eight outer cells, the centre cell collapsed (0 rows): grid row 2 is cells 4 (axes 4), 5 (centre) and 6.
    grid <- k438GridFigure(100L, centre_open = FALSE)
    expect_identical(grid$layout$cells$rows[grid$layout$cells$collapsed], 0L)
    plot_px <- grid$figure$height - 60
    for (axis in c("yaxis", "yaxis4", "yaxis7")) {
        rows_px <- diff(grid$figure[[axis]]$domain) * plot_px
        expect_gte(rows_px, 5 * INTEGRATION_COREGULATION_ROW_PX - 1, label = paste(axis, "height in pixels"))
    }
})

test_that("KIT-438 grid: a header never runs past its cell, and the colour bar's title clears its top label", {
    if (!exists("INTEGRATION_COREGULATION_HEADER_WRAP")) {
        expect_true(FALSE, label = "the header wrap constant exists")
        return(invisible())
    }
    grid <- k438GridFigure(5L)
    headers <- vapply(grid$figure$annotations, function(a) a$text, "")
    segments <- unlist(strsplit(headers, "<br>", fixed = TRUE))
    expect_true(all(nchar(segments) <= INTEGRATION_COREGULATION_HEADER_WRAP + 12L))
    # The collapsed centre note is wrapped into several lines.
    centre <- grep("neither layer", headers, value = TRUE)
    expect_gt(length(strsplit(centre[[1L]], "<br>", fixed = TRUE)[[1L]]), 2L)
    result <- k438GridResult(5L)
    built <- plotly::plotly_build(integrationCoregulationFigure(integrationCoregulationLayoutOf(result), result, integrationGuiTexts()))$x$data
    bar <- Filter(function(trace) isTRUE(trace$marker$showscale), built)[[1L]]$marker$colorbar
    expect_match(bar$title$text, "<br>", fixed = TRUE)
})
