# KIT-344: plot and diagnostics display fixes (labels, captions, axis); no computed value changes.

test_that("M09: the filtering steps get readable names; unknown steps lose number and underscores", {
    expect_identical(qcStepDisplayLabels(c("1_Raw_Data", "2_Intensity_Filtered", "3_Duplicates_Resolved", "4_QC_Complete")),
        c("Imported", "After intensity filter", "After duplicates", "Final"))
    expect_identical(qcStepDisplayLabels(c("5_ITSD_Normalised", "other_step")), c("ITSD Normalised", "other step"))
})

test_that("T23: glimmaReadableLabels renames axis and table labels and leaves the values", {
    table <- data.frame(gene = c("a", "b"), logFC = c(1, -1), negLog10PValue = c(2, 3), AdjPValue = c(0.1, 0.2),
        status = c("upReg", "downReg"), DisplaySymbol = c("A", "B"), stringsAsFactors = FALSE)
    widget <- list(x = list(data = list(x = "logFC", y = "negLog10PValue", table = table,
        cols = c("gene", "DisplaySymbol", "AdjPValue", "logFC", "negLog10PValue"), annoCols = "DisplaySymbol")))
    out <- glimmaReadableLabels(widget)$x$data
    expect_identical(out$x, "log2 fold change")
    expect_identical(out$y, "-log10 p-value")
    expect_identical(names(out$table), c("gene", "log2 fold change", "-log10 p-value", "Adjusted p-value (BH)", "status", "Gene name"))
    expect_identical(out$table[["-log10 p-value"]], table$negLog10PValue)
    expect_identical(out$cols, c("gene", "Gene name", "Adjusted p-value (BH)", "log2 fold change", "-log10 p-value"))
    expect_identical(glimmaReadableLabels("a string"), "a string")
})

test_that("M15 and M16: the density tab is named for its box plots; the raw-scale RLE says so (omics with an ITSD tab only)", {
    html <- function(omic) as.character(omicNormQcTabset(shiny::NS("x"), omicGuiConfig(omic)$norm))
    metab <- html("metabolomics")
    expect_match(metab, "PC1/PC2 box plots", fixed = TRUE)
    expect_false(grepl(">Density<", metab, fixed = TRUE))
    expect_match(metab, "Post-Filtering (shown on the log2 scale)", fixed = TRUE)
    expect_false(grepl("shown on the log2 scale", html("proteomics"), fixed = TRUE))
})

test_that("M30: the RUV effect plot keeps a lone mark away from the axis edge", {
    d7 <- list(pairs = data.frame(label = "A vs B", product = 1.1, stringsAsFactors = FALSE))
    built <- ggplot2::ggplot_build(plotRuvDiagD7(d7, list(diag_axis_product = "x")))
    range <- built$layout$panel_params[[1L]]$x.range
    expect_gt(range[[2L]] - log2(1.1), 0.03)
    expect_lt(range[[1L]], -0.1)
})

test_that("T16, M13, M20: the app's styles (the head) hold the empty-plot notes and the wrapping rule", {
    page <- tryCatch(htmltools::renderTags(app_ui(NULL)), error = function(e) NULL)
    skip_if(is.null(page), "app_ui is not buildable here")
    css <- paste(c(page$head, page$html), collapse = "\n")
    expect_match(css, "img[alt^='Plot not generated yet']", fixed = TRUE)
    for (note in c("This plot appears after you run normalisation.", "This plot could not be drawn.",
        "No RUV in this run, so there is no RUV view.", "No assay in this row.", "This figure appears after you run the RUVIII export."))
        expect_match(css, note, fixed = TRUE, info = note)
    expect_match(css, "pre.shiny-text-output", fixed = TRUE)
})

test_that("M16: the pre-normalisation RLE is drawn on log2 values; the stored object is unchanged", {
    ids <- c("m1", "m2", "m3", "m4", "m5")
    raw <- data.frame(metabolite_id = ids, s1 = c(100, 200, 400, 800, 1600), s2 = c(120, 180, 500, 700, 1500),
        s3 = c(90, 260, 380, 900, 1700), s4 = c(150, 210, 420, 640, 1400))
    design <- data.frame(Run = paste0("s", 1:4), group = c("A", "A", "B", "B"))
    object <- methods::new("MetaboliteAssayData", metabolite_data = list(Assay1 = raw), design_matrix = design,
        sample_id = "Run", group_id = "group", metabolite_id_column = "metabolite_id", annotation_id_column = "metabolite_id")
    shown <- rleLog2DisplayObject(object, "metabolite_data", "metabolite_id_column")
    expect_equal(shown@metabolite_data$Assay1$s1, log2(raw$s1))
    expect_identical(object@metabolite_data$Assay1, raw)
    expected <- log2(as.matrix(raw[, paste0("s", 1:4)]))
    expected <- expected - apply(expected, 1L, stats::median)
    plot <- suppressMessages(plotRle(shown, grouping_variable = "group", yaxis_limit = c(-6, 6)))$Assay1
    expect_equal(sort(plot$data$middle), sort(apply(expected, 2L, stats::median)), ignore_attr = TRUE)
    # a non-positive value becomes missing, not -Inf
    raw$s2[1L] <- 0
    object@metabolite_data$Assay1 <- raw
    expect_true(is.na(rleLog2DisplayObject(object, "metabolite_data", "metabolite_id_column")@metabolite_data$Assay1$s2[1L]))
})

test_that("M1: a missing RUV-corrected plot after a Skip RUV run is 'not produced for this route', not a failure", {
    dir <- withr::local_tempdir()
    alt <- function(normalised, ruv_corrected_same, stage) {
        result <- NULL
        shiny::testServer(function(input, output, session) {
            normData <- shiny::reactiveValues(plot_refresh_trigger = 0L, assay_names = "A", normalization_complete = normalised,
                ruv_complete = normalised, post_norm_obj = list(1), ruv_corrected_obj = if (ruv_corrected_same) list(1) else list(2))
            output$image <- omicNormQcImageRenderer(normData, list(qc = dir), qcDirKey = "qc")(1L, "pca", stage)
        }, {
            result <<- output$image$alt
        })
        result
    }
    expect_match(alt(TRUE, TRUE, "ruv_corrected"), "^No RUV in this run, so there is no RUV view:")
    expect_match(alt(TRUE, FALSE, "ruv_corrected"), "^Plot could not be drawn:")
    expect_match(alt(TRUE, TRUE, "post_norm"), "^Plot could not be drawn:")
    expect_match(alt(FALSE, TRUE, "ruv_corrected"), "^Plot not generated yet:")
})

test_that("M1: the same note on the proteomics field names (normalized_protein_obj, ruv_normalized_obj)", {
    dir <- withr::local_tempdir()
    alt <- function(ruv_same) {
        result <- NULL
        shiny::testServer(function(input, output, session) {
            normData <- shiny::reactiveValues(plot_refresh_trigger = 0L, assay_names = "protein", normalization_complete = TRUE,
                ruv_complete = TRUE, normalized_protein_obj = list(1), ruv_normalized_obj = if (ruv_same) list(1) else list(2))
            output$image <- omicNormQcImageRenderer(normData, list(qc = dir), qcDirKey = "qc")(1L, "pca", "ruv_corrected")
        }, {
            result <<- output$image$alt
        })
        result
    }
    expect_match(alt(TRUE), "^No RUV in this run, so there is no RUV view:")
    expect_match(alt(FALSE), "^Plot could not be drawn:")
})
