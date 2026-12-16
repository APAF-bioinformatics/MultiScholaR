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
    expect_gte(lengths(regmatches(html, gregexpr('style="width: 100%;"', html, fixed = TRUE))), 6L)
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
    expect_identical(figure$layout$xaxis$linecolor, INTEGRATION_COREGULATION_INK)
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
