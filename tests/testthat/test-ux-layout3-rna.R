library(testthat)

# P-10: transcriptomics has the heat map of the differential analysis page and the sample-correlation tab, from the
# shared parts. The values drawn are the logCPM of the publication table 'ruv_normalised_log_values.tsv'. The
# correlation tab only shows: RNA has no correlation filter. Synthetic data only.

rnaSessionHelpers <- function() {
    helpers <- new.env(parent = globalenv())
    for (e in parse(testthat::test_path("test-ux-fix-trx-session.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    helpers
}

rnaLong <- function(genes, fdr, fold) {
    data.frame(GeneID = genes, GeneName = paste0("n", genes), comparison = "B_vs_A", logFC = fold, FDR = fdr,
        stringsAsFactors = FALSE)
}

rnaFakeResults <- function(values, long) {
    design <- data.frame(Run = colnames(values), group = rep(c("A", "B"), length.out = ncol(values)))
    list(da_genes_long = long, read_source = function(ids) {
        list(values = values[intersect(ids, rownames(values)), , drop = FALSE], design = design, sample_id = "Run",
            group_id = "group")
    })
}

test_that("P-10: the RNA configuration has a heat map tab and a correlation tab, and no correlation filter", {
    config <- omicGuiConfig("transcriptomics")
    expect_named(config$da$tabs, c("volcano", "heatmap", "table"))
    expect_identical(config$norm$plot_tabs, c("ruv", "pca", "rle", "correlation", "log"))
    expect_false(omicDaSavesHeatmaps(config$da))
    da <- htmltools::renderTags(mod_omic_da_ui("de", config$da))$html
    for (text in c("de-heatmap_plot", "de-save_heatmap", "Top N Genes:", "Row (gene) scaling", "Show Gene Labels",
        "ruv_normalised_log_values.tsv")) expect_match(da, text, fixed = TRUE)
    norm <- htmltools::renderTags(omicNormQcTabset(shiny::NS("norm"), config$norm))$html
    for (text in c("norm-correlation_post_filter_assay1", "norm-correlation_post_norm_assay1",
        "norm-correlation_ruv_corrected_assay1", "No sample is removed by this figure.")) expect_match(norm, text, fixed = TRUE)
    expect_false(grepl("apply_correlation_filter|skip_correlation_filter|min_pearson", norm))
    # The other omics' heat map tab gains no sentence.
    expect_false(grepl("ruv_normalised_log_values", htmltools::renderTags(mod_lipid_da_ui("de"))$html, fixed = TRUE))
})

rnaTableTexts <- function() {
    config <- omicGuiConfig("transcriptomics")
    c(heatmap = config$da$views$heatmap$note, correlation = config$norm$correlation_help)
}

test_that("P-10: with RUV applied, the heat map and correlation texts name the table that run writes", {
    written <- trxDisplayLogCpmFiles(TRUE)[[1L]]
    for (text in rnaTableTexts()) expect_match(text, paste0("table '", written, "'"), fixed = TRUE)
})

test_that("P-10: without RUV, the heat map and correlation texts name the table that run writes", {
    written <- trxDisplayLogCpmFiles(FALSE)[[1L]]
    for (text in rnaTableTexts()) expect_match(text, paste0("or '", written, "' when no RUV was applied"), fixed = TRUE)
})

test_that("P-10: the correlation is that of every two samples of a group, pooled samples left out", {
    set.seed(1L)
    mat <- matrix(stats::rnorm(350L, 5), 50L, 7L, dimnames = list(paste0("g", 1:50), paste0("s", 1:7)))
    design <- data.frame(Run = colnames(mat), group = c("A", "A", "A", "B", "B", "Pool", "Pool"))
    pairs <- trxPearsonPairs(mat, design)
    expect_identical(nrow(pairs), 4L)
    expect_equal(pairs$pearson_correlation, mapply(function(x, y) stats::cor(mat[, x], mat[, y]), pairs$Run.x, pairs$Run.y,
        USE.NAMES = FALSE))
    # Sample types declared: they say which samples are pooled, no group name is read.
    design[[OMICS_SAMPLE_ROLE_COLUMN]] <- c("sample", "sample", "pooled", "sample", "sample", "sample", "sample")
    marked <- trxPearsonPairs(mat, design)
    expect_false("s3" %in% c(marked$Run.x, marked$Run.y))
    expect_true("Pool" %in% marked$group)
    expect_s3_class(trxPearsonPlot(pairs, "t"), "ggplot")
    none <- trxPearsonPairs(mat, data.frame(Run = colnames(mat), group = paste0("g", 1:7)))
    expect_identical(nrow(none), 0L)
    expect_match(trxPearsonPlot(none, "t")$layers[[1L]]$aes_params$label, "nothing to draw")
})

test_that("P-10: the heat map draws the given values of the passing genes with the largest fold changes", {
    skip_if_not_installed("ComplexHeatmap")
    set.seed(2L)
    values <- matrix(stats::rnorm(60L, 5), 10L, 6L, dimnames = list(paste0("g", 1:10), paste0("s", 1:6)))
    results <- rnaFakeResults(values, rnaLong(rownames(values), c(rep(0.01, 8), 0.5, NA), c(1:8, 100, 200)))
    drawn <- generateTrxDAHeatmap(results, "B_vs_A", top_n = 4, scale_data = "none", tree_cut_method = "k_clusters",
        n_clusters = 2)
    expect_identical(drawn$plot@matrix, values[paste0("g", 8:5), ])
    expect_identical(drawn$plot@name, "logCPM")
    expect_identical(sort(names(drawn$row_clusters)), sort(paste0("g", 5:8)))
    expect_match(drawn$plot@column_title, "Top 4 differentially expressed genes:", fixed = TRUE)
    scaled <- generateTrxDAHeatmap(results, "B_vs_A", top_n = 4)
    expect_equal(scaled$plot@matrix, t(scale(t(values[paste0("g", 8:5), ]))), ignore_attr = TRUE)
    expect_identical(scaled$plot@name, "Z-score (per gene)")
    expect_null(generateTrxDAHeatmap(results, "B_vs_A", da_q_val_thresh = 1e-6))
    expect_null(generateTrxDAHeatmap(results, "another"))
})

test_that("P-10: 20,000 genes and 100 samples are drawn and correlated within bounds", {
    skip_if_not_installed("ComplexHeatmap")
    set.seed(3L)
    values <- matrix(stats::rnorm(2e6, 5), 20000L, 100L, dimnames = list(sprintf("g%05d", 1:20000), paste0("s", 1:100)))
    design <- data.frame(Run = colnames(values), group = rep(c("A", "B"), 50L))
    results <- rnaFakeResults(values, rnaLong(rownames(values), rep(0.01, 20000L), stats::rnorm(20000L)))
    gc(reset = TRUE)
    time <- system.time({
        pairs <- trxPearsonPairs(values, design)
        drawn <- generateTrxDAHeatmap(results, "B_vs_A", top_n = 500, show_gene_names = TRUE)
        grDevices::png(file <- withr::local_tempfile(fileext = ".png"), 1600, 1200)
        ComplexHeatmap::draw(drawn$plot)
        grDevices::dev.off()
    })[["elapsed"]]
    peak <- sum(gc()[, 6L])
    message(sprintf("20,000 genes x 100 samples: %.1f s, peak R memory %.0f MB", time, peak))
    expect_identical(nrow(pairs), 2450L)
    expect_identical(dim(drawn$plot@matrix), c(500L, 100L))
    expect_lt(time, 60)
})

test_that("P-10: in the app's tabs the heat map draws the publication table's values and changes no result", {
    skip_if_not_installed("ComplexHeatmap")
    testthat::skip_if_not(workflowOwnerCapable())
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    tsv <- file.path(fixture$paths$gene_qc_dir, "ruv_normalised_log_values.tsv")
    digestOf <- function(results) digest::digest(as.data.frame(results$da_genes_long), algo = "sha256")
    drawnBy <- function(session) session$userData$da$current_heatmap_plot
    seen <- new.env()
    out <- module_ci_trx_tabs_journey(fixture, summary = function(session, output, out) {
        tab <- session$userData$da
        contrast <- unique(shiny::isolate(tab$da_results_list)$da_genes_long$comparison)[[1L]]
        seen$before <- digestOf(shiny::isolate(tab$da_results_list))
        seen$files_before <- tools::md5sum(list.files(fixture$paths$da_output_dir, full.names = TRUE))
        session$setInputs(`de-da_q_val_thresh` = 0.99, `de-heatmap_contrast` = contrast, `de-heatmap_assay` = "Combined",
            `de-heatmap_top_n` = 30, `de-heatmap_clustering` = "both", `de-heatmap_scaling` = "none",
            `de-heatmap_cluster_method` = "ward.D2", `de-heatmap_distance_method` = "euclidean",
            `de-heatmap_color_scheme` = "RdBu", `de-heatmap_show_labels` = TRUE, `de-heatmap_tree_cut_method` = "k_clusters",
            `de-heatmap_n_clusters` = 3, `de-heatmap_cut_height` = 10, `de-heatmap_min_cluster_size` = 5)
        session$flushReact()
        invisible(output$`de-heatmap_plot`)
        seen$matrix <- shiny::isolate(drawnBy(session))@matrix
        seen$title <- shiny::isolate(drawnBy(session))@column_title
        seen$clusters <- output$`de-cluster_summary`
        session$setInputs(`de-save_heatmap` = 1L)
        session$flushReact()
        seen$saved <- list.files(file.path(fixture$paths$publication_graphs_dir, "Heatmap"))
        seen$after <- digestOf(shiny::isolate(tab$da_results_list))
        seen$files_after <- tools::md5sum(list.files(fixture$paths$da_output_dir, full.names = TRUE))
        seen$contrast <- contrast
        seen$unmade <- workflowDaFilesUnmade(fixture$owner, fixture$paths, "transcriptomics")
        seen$candidates <- workflowDaCandidateFiles(fixture$paths, "transcriptomics")
        # A comparison without a gene that passes: the sentence, and nothing left to save.
        session$setInputs(`de-da_q_val_thresh` = 1e-12)
        session$flushReact()
        seen$none <- tryCatch(output$`de-heatmap_plot`, error = conditionMessage)
        seen$none_plot <- shiny::isolate(drawnBy(session))
        # Read before the new normalisation rewrites the table.
        seen$published <- utils::read.delim(tsv, check.names = FALSE)
        seen$all_values <- trxDaHeatmapValues(fixture$owner, NULL, seen$published$GeneID)$values
        # A new normalisation in the same session (a new session does not know the table it started from).
        session$setInputs(`norm-ruv_mode` = "manual", `norm-ruv_k` = 1, `norm-ruv_percentage` = 10,
            `norm-run_normalization` = 2L)
        session$flushReact()
        seen$status_after <- workflowDaResultStatus(fixture$owner)
        seen$unmade_after <- workflowDaFilesUnmade(fixture$owner, fixture$paths, "transcriptomics")
    })
    expect_identical(out$errors, character())
    published <- seen$published
    table <- as.matrix(published[, -1L])
    rownames(table) <- published$GeneID
    expect_identical(dim(seen$matrix)[[1L]], 30L)
    expect_match(seen$title, "Values shown: corrected for display only", fixed = TRUE)
    expect_equal(seen$matrix, table[rownames(seen$matrix), colnames(seen$matrix)], tolerance = 1e-12)
    expect_setequal(colnames(seen$matrix), colnames(table))
    # Every value the heat map can read is the table's, not only the drawn rows'.
    expect_equal(seen$all_values, table, tolerance = 1e-12)
    expect_match(seen$clusters, "Total Clusters: 3", fixed = TRUE)
    stem <- omicDaHeatmapSavePrefix("trx_", seen$contrast)
    expect_setequal(seen$saved, paste0(stem, c("_heatmap.png", "_heatmap.pdf", "_heatmap_methods.md", "_clusters.csv")))
    expect_identical(seen$after, seen$before)
    expect_identical(seen$files_after, seen$files_before)
    expect_true(all(seen$saved %in% basename(seen$candidates)))
    expect_false(any(seen$saved %in% basename(seen$unmade)))
    expect_match(seen$none, "No gene passes FDR (BH) < 1e-12", fixed = TRUE)
    expect_null(seen$none_plot)
    # The stage figures, and Copy to Publication's list.
    figures <- paste0("trx_", c("raw", "tmm", "ruvs"), "_correlation.png")
    expect_true(all(file.exists(file.path(fixture$paths$gene_qc_dir, figures))))
    specs <- transcriptomicsResultsSummaryFiles(fixture$paths)
    sources <- vapply(specs, function(spec) spec$source, "")
    expect_true(all(file.path(fixture$paths$gene_qc_dir, figures) %in% sources))
    expect_true(file.path(fixture$paths$publication_graphs_dir, "Heatmap") %in% sources)
    expect_null(workflowSummaryNotMadeText(fixture$paths, "transcriptomics"))
    # A new normalisation makes the analysis out of date: its saved heat map is no longer one of the current files.
    expect_false(identical(seen$status_after, "current"), info = seen$status_after)
    expect_true(all(seen$saved %in% basename(seen$unmade_after)), info = seen$status_after)
})

test_that("P-10: after a saved session is loaded the heat map's values are the exporting project's", {
    helpers <- rnaSessionHelpers()
    helpers$trxSessionSkip()
    root <- withr::local_tempdir()
    corpus <- file.path(root, "corpus")
    dir.create(corpus)
    design <- helpers$trxSessionCorpus(corpus)
    exported <- helpers$trxSessionNormalised(file.path(root, "a"), corpus, design, TRUE)
    helpers$trxSessionExport(exported)
    genes <- sprintf("GENE%04d", 1:600)
    expected <- trxDaHeatmapValues(exported$owner, NULL, genes)$values
    project <- helpers$trxSessionEmptyProject(file.path(root, "b"))
    file.copy(list.files(exported$source_dir, pattern = "^filtered_session.*(tar|json)$", full.names = TRUE),
        project$paths$source_dir)
    loaded <- shiny::isolate(loadTrxDaSession(project$session, project$workflow, project$tab, project$paths))
    expect_identical(loaded$status, "success")
    expect_identical(trxDaHeatmapValues(project$workflow$state_manager, NULL, genes)$values, expected)
})

test_that("P-10: the design's full list of groups reaches the heat map, so a group keeps its colour", {
    testthat::skip_if_not(workflowOwnerCapable())
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    # The app's design step records the list with the object; this fixture's object is built without it.
    stamped <- omicsStampFigureLevels(fixture$object)
    fixture$owner$saveState("trx_raw_data_s4_stamped", stamped, list(), "synthetic")
    args <- readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, fixture$owner)$slots$args
    expect_identical(unlist(args$figure_levels$group, use.names = FALSE), c("RPMI", "Sera"))
})

test_that("P-10: the heat map's design is a factor over the recorded groups when one is gone", {
    meta <- list(design_matrix = data.frame(Run = c("s1", "s2"), group = c("B", "B"), W_1 = c(1, 2)),
        slots = list(sample_id = "Run", group_id = "group", args = list(figure_levels = list(group = list("A", "B")))))
    testthat::local_mocked_bindings(readWorkflowOmicsMetadata = function(...) meta, trxStateRuvs = function(...) list(),
        trxSavedMatrix = function(...) matrix(1:2, 1L, dimnames = list("g1", c("s1", "s2"))),
        withWorkflowStateScope = function(manager, operation) operation())
    source <- trxDaHeatmapValues(NULL, list(), "g1")
    expect_identical(levels(source$design$group), c("A", "B"))
    expect_true(source$corrected)
})
