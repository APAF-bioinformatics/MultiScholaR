library(testthat)

# Independent audit probe, third part: what the heat map tab says when the cause is not a setting, whether the real
# error reaches the app's log, and the third normalisation heading over several runs. Synthetic data only.
for (e in parse(testthat::test_path("test-audit-rna-heatmap.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

aud3Values <- matrix(c(1, 2, 3, 4, 5, 7, 2, 4, 5, 6, 8, 9, 5, 3, 4, 1, 2, 1), 3L, 6L, byrow = TRUE,
    dimnames = list(c("g1", "g2", "g3"), paste0("s", 1:6)))

aud3Results <- function(omic, binding, case) {
    columns <- omicGuiConfig(omic)$da$columns
    id <- switch(omic, transcriptomics = "GeneID", lipidomics = "lipid_id", metabolomics = "metabolite_id")
    name <- switch(omic, transcriptomics = "GeneName", lipidomics = "lipid_name", metabolomics = "metabolite_name")
    long <- data.frame(comparison = "B_vs_A", friendly_name = "B_vs_A", assay = "one", stringsAsFactors = FALSE)[rep(1L, 3L), ]
    long[[id]] <- rownames(aud3Values)
    long[[name]] <- c("a", "b", "c")
    long[[columns$fold_change]] <- c(3, 2, 1)
    long[[columns$significance]] <- 0.001
    if (!"fdr_value_bh" %in% names(long) && omic != "transcriptomics") long$fdr_value_bh <- 0.001
    if (omic != "transcriptomics") long$fdr_qvalue <- 0.001
    if (case == "no friendly_name") long$friendly_name <- NULL
    design <- data.frame(Run = colnames(aud3Values), group = rep(c("A", "B"), each = 3L))
    read <- function(ids) {
        if (case == "saved table cannot be read") stop("IO Error: No space left on device")
        if (omic == "transcriptomics") return(list(values = aud3Values[intersect(ids, rownames(aud3Values)), , drop = FALSE],
            design = design, sample_id = "Run", group_id = "group"))
        table <- data.frame(id = rownames(aud3Values), name = c("a", "b", "c"), aud3Values, check.names = FALSE)
        table <- table[table$id %in% ids, ]
        if (omic == "lipidomics") {
            names(table)[1:2] <- c("lipid_id", "lipid_name")
            createLipidomicsAssayData(lipid_data = list(one = table), design_matrix = design, lipid_id_column = "lipid_id",
                annotation_id_column = "lipid_name", sample_id = "Run", group_id = "group")
        } else {
            names(table)[1:2] <- c("metabolite_id", "metabolite_name")
            createMetaboliteAssayData(metabolite_data = list(one = table), design_matrix = design,
                metabolite_id_column = "metabolite_id", annotation_id_column = "metabolite_name", sample_id = "Run", group_id = "group")
        }
    }
    stats::setNames(list(long, read, "storey"), c(binding, "read_source", "significance_method"))
}

test_that("AUDIT 10: the sentence and the log when the cause is not a setting", {
    skip_if_not_installed("ComplexHeatmap")
    setup_shiny_logger()
    for (omic in c("transcriptomics", "lipidomics", "metabolomics")) {
        da <- omicGuiConfig(omic)$da
        binding <- switch(omic, transcriptomics = "da_genes_long", lipidomics = "da_lipids_long", metabolomics = "da_metabolites_long")
        for (case in c("nothing wrong", "no friendly_name", "saved table cannot be read", "ComplexHeatmap not installed")) {
            for (distance in c("euclidean", "pearson")) local({
                results <- aud3Results(omic, binding, case)
                absent <- case == "ComplexHeatmap not installed"
                testthat::local_mocked_bindings(optionalPackageAvailable = function(package)
                    !(absent && package == "ComplexHeatmap") && requireNamespace(package, quietly = TRUE))
                shiny::isolate(log_messages(""))
                server <- function(input, output, session) {
                    tab <- shiny::reactiveValues(da_results_list = results, current_heatmap_plot = NULL, current_row_clusters = NULL,
                        current_col_clusters = NULL, analysis_complete = TRUE)
                    registerOmicDaHeatmapPlotOutput(output, input, tab, list(), da, list(long_table = binding))
                    session$userData$tab <- tab
                }
                shiny::testServer(server, {
                    session$setInputs(heatmap_contrast = "B_vs_A", heatmap_assay = "Combined", heatmap_top_n = 50,
                        heatmap_clustering = "both", heatmap_scaling = "row", heatmap_cluster_method = "ward.D2",
                        heatmap_distance_method = distance, heatmap_color_scheme = "RdBu", heatmap_show_labels = FALSE,
                        da_q_val_thresh = 0.05, heatmap_tree_cut_method = "none", heatmap_n_clusters = 4, heatmap_cut_height = 10,
                        heatmap_min_cluster_size = 5)
                    session$flushReact()
                    said <- audTry({
                        x <- output$heatmap_plot
                        if (is.null(x)) "empty picture" else "picture"
                    })
                    kept <- !is.null(shiny::isolate(session$userData$tab$current_heatmap_plot))
                    log <- grep("ERROR|WARN", strsplit(shiny::isolate(log_messages()), "\n")[[1L]], value = TRUE)
                    aud("10", omic, "|", case, "|", distance, "->", said, "| kept drawing:", kept, "| technical log:",
                        if (length(log)) paste(log, collapse = " // ") else "nothing")
                })
            })
        }
    }
    expect_true(TRUE)
})

test_that("AUDIT 11: the third heading over several runs", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    out <- module_ci_trx_tabs_journey(fixture, norm = list(ruv_mode = "automatic", ruv_design = "none"),
        summary = function(session, output, out) {
            headings <- function(label) aud("11", label, "->", paste(vapply(c("pca", "rle", "correlation"), function(kind)
                as.character(audTry(output[[paste0("norm-ruv_stage_heading_", kind, "_1")]])), character(1L)), collapse = " | "),
                "| step complete:", isTRUE(shiny::isolate(session$userData$norm$ruv_complete)))
            headings("first run, no RUV")
            session$setInputs(`norm-ruv_design` = "legacy", `norm-ruv_mode` = "manual", `norm-ruv_k` = 2L, `norm-ruv_percentage` = 10)
            session$setInputs(`norm-run_normalization` = 2L)
            session$flushReact()
            headings("second run, k = 2 with the grid")
            session$setInputs(`norm-ruv_design` = "none")
            session$flushReact()
            headings("the choice changed to none, not run")
            session$setInputs(`norm-run_normalization` = 3L)
            session$flushReact()
            headings("third run, no RUV")
            session$setInputs(`norm-ruv_design` = "groups_all_features", `norm-ruv_k_rule` = "user", `norm-ruv_k_user` = 1L)
            session$setInputs(`norm-run_normalization` = 4L)
            session$flushReact()
            headings("fourth run, groups design")
            session$setInputs(`norm-reset_normalization` = 1L)
            session$flushReact()
            headings("after Reset")
        })
    aud("11 errors:", if (length(out$errors)) paste(names(out$errors), out$errors, collapse = " | ") else "none")
    expect_true(TRUE)
})
