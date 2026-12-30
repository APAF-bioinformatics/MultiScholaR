# Long names stay readable: the heat map's title on screen, and the rows of the normalisation figures.

test_that("a long title is broken into lines that fit, without losing a character", {
    title <- paste("Top 50 differentially expressed genes: Sera_heat_inactivated_donor_serum_vs_RPMI_glucose_limited",
        "\nValues shown: corrected for display only", sep = "")
    lines <- omicsWrapText(title, 30, nchar)
    expect_true(all(nchar(lines) <= 30))
    expect_identical(gsub("[ \n]", "", paste(lines, collapse = "")), gsub("[ \n]", "", title))
    expect_identical(omicsWrapText("abcdefghij", 4, nchar), c("abcd", "efgh", "ij"))
    expect_identical(omicsWrapText("Top 3\nshort", 30, nchar), c("Top 3", "short"))
})

test_that("a title too long for the picture is drawn apart and wrapped, and the stored heat map keeps its own", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    title <- paste("Top 3 differentially expressed genes:", strrep("very_long_group_name_", 8L))
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4))),
        column_title = title)
    grDevices::pdf(NULL, width = 6, height = 6)
    withr::defer(grDevices::dev.off())
    drawn <- omicsDrawHeatmap(heatmap)
    expect_true(drawn@ht_list_param$merge_legends)
    expect_length(drawn@ht_list[[1L]]@column_title, 0L)
    expect_identical(heatmap@column_title, title)
})

test_that("a heat map title that fits is drawn as ComplexHeatmap draws it", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4))),
        column_title = "Top 3")
    grDevices::pdf(NULL, width = 6, height = 6)
    withr::defer(grDevices::dev.off())
    device <- grDevices::dev.cur()
    drawn <- omicsDrawHeatmap(heatmap, list(), keep_if_fits = TRUE)
    expect_identical(drawn@ht_list[[1L]]@column_title, "Top 3")
    expect_identical(grDevices::dev.cur(), device)
})

test_that("a figure title is wrapped only when it does not fit the file", {
    pairs <- data.frame(pearson_correlation = seq(0.9, 0.99, length.out = 30L))
    short <- trxPearsonPlot(pairs, "Sample correlation: tmm")
    expect_identical(omicsFitFigureTitle(short, 7, 6), short)
    long <- omicsFitFigureTitle(trxPearsonPlot(pairs, "Sample correlation: after TMM (no unwanted variation removed)"), 7, 6)
    expect_match(long$labels$title, "\n", fixed = TRUE)
    expect_identical(gsub("[ \n]", "", long$labels$title), gsub(" ", "", "Sample correlation: after TMM (no unwanted variation removed)"))
})

test_that("only the comparison lists wrap a long name; every other select box keeps its old style", {
    testthat::skip_if_not_installed("chromote")
    testthat::skip_if(is.null(chromote::find_chrome()), "no Chrome")
    # a box as selectize builds it: the control after its select; the app's own styles, without the libraries'
    box <- function(id) sprintf(paste0("<div><select id='%s'></select><div class='selectize-control single'>",
        "<div class='selectize-input'><div class='item'>a</div></div><div class='selectize-dropdown'>",
        "<div class='selectize-dropdown-content'><div class='option'>a</div></div></div></div></div>"), id)
    page <- htmltools::renderTags(app_ui(NULL))
    ids <- c("de-volcano_contrast", "de-heatmap_contrast", "de-table_contrast", "enrich-selected_contrast",
        "coregulation-comparison", "de-heatmap_scaling", "de-heatmap_distance_method", "design-builder-contrast_group1")
    styles <- regmatches(page$head, gregexpr("(?s)<style.*?</style>", page$head, perl = TRUE))[[1L]]
    styles <- c(styles, regmatches(page$html, gregexpr("(?s)<style.*?</style>", page$html, perl = TRUE))[[1L]])
    file <- withr::local_tempfile(fileext = ".html")
    writeLines(c("<html><head>", styles, "</head><body>", vapply(ids, box, character(1)), "</body></html>"), file)
    browser <- chromote::ChromoteSession$new()
    withr::defer(browser$close())
    browser$Page$navigate(paste0("file://", normalizePath(file)))
    Sys.sleep(2)
    found <- browser$Runtime$evaluate(paste0("Array.from(document.querySelectorAll('select')).map(function(s) { ",
        "var c = s.nextElementSibling; var i = getComputedStyle(c.querySelector('.item')); ",
        "var o = getComputedStyle(c.querySelector('.option')); ",
        "return [i.overflowWrap, o.overflowWrap, getComputedStyle(c.querySelector('.selectize-input')).paddingRight]",
        ".join(' '); }).join(';')"))$result$value
    expect_identical(strsplit(found, ";", fixed = TRUE)[[1L]],
        c(rep("anywhere anywhere 32px", 5L), rep("normal normal 0px", 3L)))
})

# The top rows of a picture hold the title: a cut title reaches the side edges.
figureFitEdges <- function(path, rows = 150L) {
    image <- png::readPNG(path)
    top <- image[seq_len(rows), c(1:6, seq(ncol(image) - 5L, ncol(image))), 1:3]
    min(top)
}

test_that("Save Heatmap writes a long title whole", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(40L), 10L, dimnames = list(letters[1:10], paste0("s", 1:4))),
        column_title = paste("Top 10 differentially abundant proteins:", strrep("very_long_group_name_", 10L)))
    folder <- withr::local_tempdir()
    suppressMessages(save_heatmap_products(heatmap, NULL, list(a = 1), folder, "long"))
    path <- file.path(folder, "Heatmap", "long_heatmap.png")
    expect_gt(figureFitEdges(path, 250L), 0.9)
})

test_that("the RNA figure step writes a long title whole", {
    set.seed(1L)
    design <- data.frame(Run = paste0("s", 1:6), group = rep(c("A", "B"), each = 3L))
    mat <- matrix(stats::rnorm(600L, 8), 100L, dimnames = list(paste0("g", 1:100), design$Run))
    folder <- withr::local_tempdir()
    testthat::local_mocked_bindings(
        trxPublicationResult = function(manager, request, compute) compute("source"),
        readWorkflowOmicsState = function(...) NULL,
        trxAssayInputs = function(...) list(design = design),
        trxStageMatrix = function(...) mat,
        trxFigureDesign = function(x) x$design,
        omicsStagedPublicationDir = function(...) folder,
        saveWorkflowStateValue = function(...) "saved",
        checkWorkflowFigureFiles = function(...) invisible(NULL))
    computeWorkflowTrxQcFiguresAction(list(.context = NULL), list(parameters = list(stage = "ruvs")), "whole")
    # a run without an unwanted factor: the long title "... after TMM (no unwanted variation removed)"
    for (name in c("pca", "correlation")) {
        expect_gt(figureFitEdges(file.path(folder, paste0("trx_ruvs_", name, ".png")), 75L), 0.9)
    }
})

test_that("a subtitle and a centred volcano title that would be cut are wrapped", {
    pairs <- data.frame(pearson_correlation = seq(0.9, 0.99, length.out = 30L))
    figure <- trxPearsonPlot(pairs, "Volcano Plot: tmm") +
        ggplot2::labs(subtitle = paste("Values shown:", strrep("corrected for display only ", 3L))) +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
    fitted <- omicsFitFigureTitle(figure, 7, 6)
    expect_match(fitted$labels$subtitle, "\n", fixed = TRUE)
    expect_identical(fitted$labels$title, "Volcano Plot: tmm")
    centred <- omicsFitFigureTitle(figure + ggplot2::labs(title = paste("Volcano Plot:", strrep("long_group_", 8L))), 7, 6)
    expect_match(centred$labels$title, "\n", fixed = TRUE)
})

test_that("several heat maps with long and short titles make one PDF page each", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    map <- function(title) ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"),
        paste0("s", 1:4))), column_title = title)
    path <- withr::local_tempfile(fileext = ".pdf")
    grDevices::pdf(path, width = 10, height = 8, compress = FALSE)
    for (title in c("short", strrep("very_long_group_name_", 10L), "short again")) {
        omicsDrawHeatmap(map(title), list(), keep_if_fits = TRUE)
    }
    grDevices::dev.off()
    expect_length(grep("/Type /Page[^s]", readLines(path, warn = FALSE), useBytes = TRUE), 3L)
})

test_that("drawing a large heat map anew, as a change of width does, takes under 2 seconds", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    set.seed(1L)
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(500L * 200L), 500L,
        dimnames = list(paste0("g", 1:500), paste0("s", 1:200))), column_title = "Top 500")
    grDevices::png(withr::local_tempfile(fileext = ".png"), width = 1000, height = 800)
    withr::defer(grDevices::dev.off())
    seconds <- system.time(omicsDrawHeatmap(heatmap))[["elapsed"]]
    message("RESIZE redraw of 500 by 200: ", round(seconds, 2), " s")
    expect_lt(seconds, 2)
})
