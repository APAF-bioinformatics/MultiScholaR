library(testthat)

# P-10, the audit's four findings: Copy takes no correlation figure of an earlier run's export; a heat map that cannot
# be drawn leaves nothing to save; the third normalisation heading and the histogram's axis say what is drawn.
# Synthetic data only.

rnaAfterExport <- function(again_inputs) {
    skip_if_not_installed("edgeR")
    testthat::skip_if_not(workflowOwnerCapable())
    fixture <- module_ci_trx_project(module_ci_trx_corpus(), env = parent.frame())
    qc <- file.path(fixture$paths$gene_qc_dir, "trx_ruviii_correlation.png")
    again <- function(session, output, out) {
        out$exported <- file.exists(qc)
        do.call(session$setInputs, stats::setNames(again_inputs, paste0("norm-", names(again_inputs))))
        session$setInputs(`norm-run_normalization` = 2L)
        session$flushReact()
        session$setInputs(`de-run_da_analysis` = 2L)
        session$flushReact()
        session$setInputs(`summary-experiment_label` = "kit097", `summary-description` = "synthetic")
        session$setInputs(`summary-save_workflow_args` = 1L)
        session$flushReact()
        session$setInputs(`summary-copy_to_publication` = 1L)
        session$flushReact()
        out$heading <- output$`norm-ruv_stage_heading_correlation_1`
    }
    out <- module_ci_trx_tabs_journey(fixture, norm = list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10),
        ruviii = "group", summary = again)
    expect_identical(out$errors, character())
    expect_true(out$exported, info = "precondition: the export drew its correlation figure")
    copied <- list.files(file.path(fixture$paths$results_summary_dir, "QC_figures"))
    expect_true("trx_raw_correlation.png" %in% copied, info = "precondition: the copy ran")
    expect_false("trx_ruviii_correlation.png" %in% copied)
    out
}

test_that("P-10: after a new normalisation with RUV, Copy takes no correlation figure of the earlier export", {
    out <- rnaAfterExport(list(ruv_mode = "manual", ruv_k = 1L, ruv_percentage = 10))
    expect_identical(out$heading, "With RUV factors in the model\nValues shown: corrected for display only")
})

test_that("P-10: the same with no RUV, and the third heading says so", {
    out <- rnaAfterExport(list(ruv_mode = "automatic", ruv_design = "none"))
    expect_identical(out$heading, "No RUV applied")
})

test_that("P-10: a heat map that cannot be drawn says so and leaves nothing to save", {
    skip_if_not_installed("ComplexHeatmap")
    said <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) said <<- c(said, paste(as.character(ui), collapse = " ")),
        .package = "shiny")
    for (omic in c("transcriptomics", "lipidomics")) {
        da <- omicGuiConfig(omic)$da
        columns <- da$columns
        values <- matrix(c(1, 2, 3, 4, 5, 7, 2, 4, 5, 6, 8, 9), 2L, 6L, byrow = TRUE,
            dimnames = list(c("g1", "g2"), paste0("s", 1:6)))
        long <- data.frame(GeneID = c("g1", "g2"), GeneName = c("a", "b"), comparison = "B_vs_A", friendly_name = "B_vs_A",
            assay = "one")
        long[[columns$fold_change]] <- c(2, 1)
        long[[columns$significance]] <- 0.001
        results <- list(da_genes_long = long, read_source = function(ids) list(values = values[intersect(ids, rownames(values)), ,
            drop = FALSE], design = data.frame(Run = colnames(values), group = rep(c("A", "B"), each = 3L)), sample_id = "Run",
            group_id = "group"))
        # Lipidomics' tab, its own kernel stood in for: it fails as a correlation distance of one feature does.
        if (omic == "lipidomics") da$views$heatmap$kernel <- function(da_results_list, selected_contrast, top_n,
                distance_method, ...) {
            if (top_n < 2) stop("NA/NaN/Inf in foreign function call (arg 10)")
            list(plot = ComplexHeatmap::Heatmap(values), row_clusters = NULL, col_clusters = NULL)
        }
        paths <- list(publication_graphs_dir = withr::local_tempdir())
        server <- function(input, output, session) {
            tab <- shiny::reactiveValues(da_results_list = results, current_heatmap_plot = NULL, current_row_clusters = NULL,
                current_col_clusters = NULL, analysis_complete = TRUE)
            registerOmicDaHeatmapPlotOutput(output, input, tab, list(), da, list(long_table = "da_genes_long"))
            shiny::observeEvent(input$save_heatmap, saveOmicDaHeatmap(input, tab, paths, da))
            session$userData$tab <- tab
        }
        shiny::testServer(server, {
            session$setInputs(heatmap_contrast = "B_vs_A", heatmap_assay = "Combined", heatmap_top_n = 2,
                heatmap_clustering = "both", heatmap_scaling = "none", heatmap_cluster_method = "ward.D2",
                heatmap_distance_method = "pearson", heatmap_color_scheme = "RdBu", heatmap_show_labels = FALSE,
                da_q_val_thresh = 0.05, heatmap_tree_cut_method = "none", heatmap_n_clusters = 4, heatmap_cut_height = 10,
                heatmap_min_cluster_size = 5)
            session$flushReact()
            invisible(output$heatmap_plot)
            expect_false(is.null(shiny::isolate(session$userData$tab$current_heatmap_plot)), info = omic)
            session$setInputs(heatmap_top_n = 1)
            session$flushReact()
            shown <- tryCatch(output$heatmap_plot, error = conditionMessage)
            expect_match(shown, "The heat map could not be drawn", info = omic, fixed = TRUE)
            expect_null(shiny::isolate(session$userData$tab$current_heatmap_plot), info = omic)
            session$setInputs(save_heatmap = 1L)
            session$flushReact()
        })
        expect_length(list.files(paths$publication_graphs_dir, recursive = TRUE), 0L)
        expect_match(said[[length(said)]], "There is no heat map to save", info = omic, fixed = TRUE)
    }
})

test_that("P-10: the correlation histogram counts sample pairs", {
    pairs <- data.frame(Run.x = c("a", "b"), Run.y = c("c", "d"), pearson_correlation = c(0.9, 0.95))
    expect_identical(trxPearsonPlot(pairs, "t")$labels$y, "Sample pairs")
})

# Causes that are not settings, in each omic whose tab uses the shared render.
heatmapFailure <- function(omic, read_source, check) {
    da <- omicGuiConfig(omic)$da
    columns <- da$columns
    long <- data.frame(GeneID = c("g1", "g2"), GeneName = c("a", "b"), comparison = "B_vs_A", friendly_name = "B_vs_A",
        assay = "one")
    long[[columns$fold_change]] <- c(2, 1)
    long[[columns$significance]] <- 0.001
    results <- list(da_genes_long = long, read_source = read_source)
    paths <- list(publication_graphs_dir = withr::local_tempdir())
    said <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) said <<- c(said, paste(as.character(ui), collapse = " ")),
        .package = "shiny")
    server <- function(input, output, session) {
        tab <- shiny::reactiveValues(da_results_list = results, current_heatmap_plot = NULL, current_row_clusters = NULL,
            current_col_clusters = NULL, analysis_complete = TRUE)
        registerOmicDaHeatmapPlotOutput(output, input, tab, list(), da, list(long_table = "da_genes_long"))
        shiny::observeEvent(input$save_heatmap, saveOmicDaHeatmap(input, tab, paths, da))
    }
    shiny::testServer(server, {
        session$setInputs(heatmap_contrast = "B_vs_A", heatmap_assay = "Combined", heatmap_top_n = 2,
            heatmap_clustering = "both", heatmap_scaling = "none", heatmap_cluster_method = "ward.D2",
            heatmap_distance_method = "euclidean", heatmap_color_scheme = "RdBu", heatmap_show_labels = FALSE,
            da_q_val_thresh = 0.05, heatmap_tree_cut_method = "none", heatmap_n_clusters = 4, heatmap_cut_height = 10,
            heatmap_min_cluster_size = 5)
        session$flushReact()
        shown <- tryCatch(output$heatmap_plot, error = conditionMessage)
        session$setInputs(save_heatmap = 1L)
        session$flushReact()
        check(paste(shown, collapse = " "), said[[length(said)]])
    })
    expect_length(list.files(paths$publication_graphs_dir, recursive = TRUE), 0L)
}

heatmapFeatureWords <- c(transcriptomics = "genes", lipidomics = "lipids", metabolomics = "metabolites")

test_that("P-10: a table that cannot be read gives the neutral text, and Save says the drawing failed", {
    for (omic in names(heatmapFeatureWords)) {
        heatmapFailure(omic, function(ids) stop("cannot open the table"), function(shown, said) {
            expect_identical(shown, sprintf(paste("The heat map could not be drawn. The Technical log may give the reason.",
                "The Pearson and Spearman distances need at least two %s whose values differ; Euclidean and Manhattan",
                "do not."), heatmapFeatureWords[[omic]]), info = omic)
            expect_match(said, "There is no heat map to save: it could not be drawn.", info = omic, fixed = TRUE)
        })
    }
})

test_that("P-10: a missing package is named as before, and Save says the drawing failed", {
    testthat::local_mocked_bindings(optionalPackageAvailable = function(package) FALSE)
    for (omic in names(heatmapFeatureWords)) {
        values <- matrix(c(1, 2, 3, 4, 5, 7, 2, 4, 5, 6, 8, 9), 2L, 6L, byrow = TRUE,
            dimnames = list(c("g1", "g2"), paste0("s", 1:6)))
        # Transcriptomics reads its values before the drawing needs the package.
        source <- function(ids) list(values = values, design = data.frame(Run = colnames(values),
            group = rep(c("A", "B"), each = 3L)), sample_id = "Run", group_id = "group")
        heatmapFailure(omic, source, function(shown, said) {
            expect_match(shown, "is required for", info = omic, fixed = TRUE)
            expect_match(said, "There is no heat map to save: it could not be drawn.", info = omic, fixed = TRUE)
        })
    }
})
