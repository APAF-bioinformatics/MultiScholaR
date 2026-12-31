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

test_that("the screen title is broken for the narrowest box, at any width of the picture", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    title <- paste("Top 50 differentially abundant proteins:", strrep("very_long_group_name_", 6L))
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4))),
        column_title = title)
    seen <- list()
    wrap <- omicsWrapText
    testthat::local_mocked_bindings(omicsWrapText = function(...) {
        seen[[length(seen) + 1L]] <<- wrap(...)
        seen[[length(seen)]]
    })
    for (pixels in c(478, 820, 1374)) {
        grDevices::pdf(NULL, width = pixels / 72, height = 600 / 72)
        omicsDrawHeatmap(heatmap)
        grDevices::dev.off()
    }
    expect_gt(length(seen[[1L]]), 1L)
    expect_identical(seen[[2L]], seen[[1L]])
    expect_identical(seen[[3L]], seen[[1L]])
})

# A browser at 150 % zoom on a 1366 laptop has a box of 405 pixels.
test_that("a box narrower than that of a 1024 window has its title broken for its own width", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(12L), 3L, dimnames = list(c("a", "b", "c"), paste0("s", 1:4))),
        column_title = paste("Top 50 differentially abundant proteins:", strrep("very_long_group_name_", 6L)))
    path <- withr::local_tempfile(fileext = ".png")
    grDevices::png(path, width = 405, height = 600, res = 72)
    omicsDrawHeatmap(heatmap)
    grDevices::dev.off()
    expect_gt(figureFitEdges(path, 60L), 0.9)
})

# The page's own heat map output in a browser: long titles, and the message in place of a map.
test_that("on the page a change of size shows the same heat map again, title whole, and keeps the message", {
    testthat::skip_if_not_installed("shinytest2")
    testthat::skip_if_not_installed("ComplexHeatmap")
    testthat::skip_if_not_installed("base64enc")
    testthat::skip_if(is.null(chromote::find_chrome()), "no Chrome")
    # the app's process takes the package from its source when the tests run on the source, else as installed
    source <- if (requireNamespace("pkgload", quietly = TRUE) && pkgload::is_dev_package("MultiScholaR"))
        pkgload::pkg_path()
    app <- function(source, rows) {
        force(source)
        force(rows)
        shiny::shinyApp(shiny::fluidPage(shiny::textInput("heatmap_contrast", "", "B-A"), shiny::textOutput("kernel"),
            shiny::plotOutput("heatmap_plot", width = "1374px", height = "600px")),
            function(input, output, session) {
                if (is.null(source)) loadNamespace("MultiScholaR") else pkgload::load_all(source, quiet = TRUE)
                package <- asNamespace("MultiScholaR")
                calls <- shiny::reactiveVal(0L)
                # one process for this app alone, so its package is changed and left so
                utils::assignInNamespace("diaDaRequireTested", function(...) NULL, "MultiScholaR")
                utils::assignInNamespace("generateProtDAHeatmap", function(...) {
                    calls(shiny::isolate(calls()) + 1L)
                    if (rows == 0L) return(NULL)
                    ComplexHeatmap::Heatmap(matrix(stats::rnorm(rows * 4L), rows,
                        dimnames = list(paste0("g", seq_len(rows)), paste0("s", 1:4))),
                        column_title = paste("Top 10 differentially abundant proteins:",
                            strrep("very_long_group_name_", 6L)))
                }, "MultiScholaR")
                output$kernel <- shiny::renderText(calls())
                get("registerOmicDaPluginHeatmapOutputs", package)(output, input,
                    shiny::reactiveValues(da_results_list = list(da_proteins_long = data.frame())), NULL, NULL)
            })
    }
    for (rows in c(10L, 0L)) {
        driver <- shinytest2::AppDriver$new(app(source, rows), width = 1920, height = 900, load_timeout = 300000,
            timeout = 120000)
        withr::defer(driver$stop())
        for (width in c(1374L, 820L, 478L)) {
            driver$run_js(sprintf("document.getElementById('heatmap_plot').style.width = '%dpx';", width))
            driver$wait_for_js(sprintf(paste0("(function() { var i = document.querySelector('#heatmap_plot img');",
                " return i !== null && i.complete && i.naturalWidth === %d; })()"), width), timeout = 120000)
            driver$wait_for_idle()
            path <- withr::local_tempfile(fileext = ".png")
            picture <- driver$get_js("document.querySelector('#heatmap_plot img').src")
            writeBin(base64enc::base64decode(sub("^[^,]*,", "", picture)), path)
            # something is drawn, and the title does not reach the sides
            expect_lt(min(png::readPNG(path)), 0.5)
            expect_gt(figureFitEdges(path, 60L), 0.9)
        }
        expect_identical(driver$get_value(output = "kernel"), "1")
    }
})

# A volcano and a heat map whose titles are too long for their files, for the lipid and metabolite exports.
figureFitExport <- function(export, volcano, heatmap, column) {
    long <- paste("Differentially abundant:", strrep("very_long_group_name_", 10L))
    mocks <- stats::setNames(list(
        function(...) ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) + ggplot2::geom_point() +
            ggplot2::labs(title = long),
        function(...) list(plot = ComplexHeatmap::Heatmap(matrix(stats::rnorm(40L), 10L,
            dimnames = list(letters[1:10], paste0("s", 1:4))), column_title = long))), c(volcano, heatmap))
    do.call(testthat::local_mocked_bindings, c(mocks, list(.package = "MultiScholaR", .env = environment())))
    results <- data.frame(id = c("a", "b"), logFC = c(1, -1), raw_pvalue = 0.01, fdr_qvalue = 0.02,
        significant = c("Up", "Down"), comparison = "groupB-groupA", numerator = "groupB", denominator = "groupA",
        assay = "LCMS_Pos")
    folder <- withr::local_tempdir(.local_envir = parent.frame())
    suppressMessages(export(stats::setNames(list(results), column), file.path(folder, "tables"), folder))
    list.files(folder, pattern = "groupB.*\\.png$|volcano.*\\.png$|heatmap.*\\.png$", recursive = TRUE, full.names = TRUE)
}

test_that("the lipid and metabolite exports write long volcano and heat map titles whole", {
    testthat::skip_if_not_installed("ComplexHeatmap")
    files <- c(figureFitExport(outputLipidDaResultsAllContrasts, "generateLipidDAVolcanoStatic",
        "generateLipidDAHeatmap", "da_lipids_long"), figureFitExport(outputMetabDaResultsAllContrasts,
        "generateMetabDAVolcanoStatic", "generateMetabDAHeatmap", "da_metabolites_long"))
    files <- grep("barplot", files, invert = TRUE, value = TRUE)
    expect_length(files, 4L)
    for (path in files) expect_gt(figureFitEdges(path, 150L), 0.8)
})

test_that("the RNA publication writes a long volcano title and bar chart title whole", {
    long <- paste0("group", strrep("very_long_name_", 6L), "-groupA")
    table <- data.frame(FDR = c(0.01, 0.5), logFC = c(1, -1))
    folder <- withr::local_tempdir()
    testthat::local_mocked_bindings(
        trxPublicationResult = function(manager, request, produce) produce("source"),
        resolveWorkflowStateValue = function(...) list(parameters = list(qvalue = 0.05),
            results = stats::setNames(list(list(comparison = long, assays = list("genes"), products = list(da_contrast = "x"))),
                long)),
        readWorkflowOmicsState = function(...) NULL,
        omicsStagedPublicationDir = function(...) folder,
        hydrateSavedWorkflowEntity = function(...) list(value = list(assays = list(list(results = list(top_table = 1))))),
        trxAnnotateDe = function(...) list(de_annotated = table, top_de = table),
        trxVolcano = function(...) list(plot = ggplot2::ggplot(table, ggplot2::aes(logFC, FDR)) + ggplot2::geom_point() +
            ggplot2::labs(title = paste("Volcano Plot:", long))),
        trxStateRuvs = function(...) NULL,
        trxProductValue = function(...) list(ruv_design = "none"),
        checkWorkflowFigureFiles = function(...) invisible(NULL))
    dir.create(file.path(folder, "Volcano_Plots"))
    computeWorkflowTrxDaPublicationAction(list(.context = list(snapshot = list(da_results = "x"))),
        list(parameters = list()), "whole")
    files <- file.path(folder, c("Volcano_Plots", "NumSigDeMolecules"),
        paste0(c("volcano_plot_", "summary_barplot_"), long, ".png"))
    for (path in files) expect_gt(figureFitEdges(path, 90L), 0.8)
})

test_that("a volcano whose title fits is written pixel for pixel as before", {
    testthat::skip_if_not_installed("callr")
    testthat::skip_if_not_installed("ggrepel")
    # each file in a process of its own: what was measured before stays in a process
    # the children take the package from its source when the tests run on the source, else as installed
    source <- if (requireNamespace("pkgload", quietly = TRUE) && pkgload::is_dev_package("MultiScholaR"))
        pkgload::pkg_path()
    write <- function(path, fit, source) {
        if (is.null(source)) loadNamespace("MultiScholaR") else pkgload::load_all(source, quiet = TRUE)
        set.seed(1L)
        points <- data.frame(x = stats::rnorm(300L), y = stats::runif(300L) * 5, label = paste0("gene", 1:300))
        figure <- ggplot2::ggplot(points, ggplot2::aes(x, y)) + ggplot2::geom_point() +
            ggrepel::geom_text_repel(data = points[1:15, ], ggplot2::aes(label = label), seed = 1) +
            ggplot2::labs(title = "groupB - groupA", x = "log2 fold change", y = "-log10 p") + ggplot2::theme_bw()
        if (fit) figure <- get("omicsFitFigureTitle", asNamespace("MultiScholaR"))(figure, 8, 7)
        ggplot2::ggsave(path, figure, width = 8, height = 7, dpi = 300)
        unname(tools::md5sum(path))
    }
    plain <- callr::r(write, list(withr::local_tempfile(fileext = ".png"), FALSE, source))
    expect_identical(callr::r(write, list(withr::local_tempfile(fileext = ".png"), TRUE, source)), plain)
})
