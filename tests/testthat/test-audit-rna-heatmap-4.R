library(testthat)

# Independent audit probe of the RNA heat map and sample correlation. It prints facts ("AUD ..."); synthetic data only.

# The journey helpers capture printed output, so the facts are written past them.
aud <- function(...) cat("AUD", paste(..., collapse = " "), "\n", file = stderr())
audTry <- function(expr) tryCatch(expr, error = function(e) paste0("<error> ", class(e)[[1L]], ": ", conditionMessage(e)))

audHelpers <- function(file) {
    helpers <- new.env(parent = globalenv())
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    helpers
}

audInputs <- function(contrast, ...) {
    base <- list(da_q_val_thresh = 0.05, heatmap_contrast = contrast, heatmap_assay = "Combined", heatmap_top_n = 50,
        heatmap_clustering = "both", heatmap_scaling = "none", heatmap_cluster_method = "ward.D2",
        heatmap_distance_method = "euclidean", heatmap_color_scheme = "RdBu", heatmap_show_labels = TRUE,
        heatmap_tree_cut_method = "none", heatmap_n_clusters = 3, heatmap_cut_height = 10, heatmap_min_cluster_size = 5)
    base <- utils::modifyList(base, list(...))
    stats::setNames(base, paste0("de-", names(base)))
}

audSet <- function(session, inputs) {
    do.call(session$setInputs, inputs)
    session$flushReact()
}

audDrawn <- function(session) shiny::isolate(session$userData$da$current_heatmap_plot)
audGroupBar <- function(plot) as.character(plot@top_annotation@anno_list[[1L]]@fun@var_env$value)

audMd5 <- function(path) if (file.exists(path)) unname(tools::md5sum(path)) else "absent"

# My own logCPM: TMM from edgeR, the RUV step by limma, nothing of the package.
audLogCpm <- function(counts, group) {
    y <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts, group = group), method = "TMM")
    edgeR::cpm(y, log = TRUE)
}


# The display table's name with and without RUV on the joined layout, the page's sentences, and the drawn values.
for (mode in c("none", "k2")) test_that(paste("AUDIT 12: the table the page names, without and with RUV:", mode), {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    norm <- if (mode == "none") list(ruv_mode = "automatic", ruv_design = "none") else
        list(ruv_mode = "automatic", ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 2)
    seen <- new.env()
    out <- module_ci_trx_tabs_journey(fixture, norm = norm, summary = function(session, output, out) {
        contrast <- unique(shiny::isolate(session$userData$da$da_results_list)$da_genes_long$comparison)[[1L]]
        audSet(session, audInputs(contrast))
        seen$drawn_ok <- audTry({
            invisible(output$`de-heatmap_plot`)
            "drawn"
        })
        seen$drawn <- audDrawn(session)
        seen$files <- list.files(fixture$paths$gene_qc_dir, pattern = "log_values")
    })
    aud("12", mode, "errors:", if (length(out$errors)) paste(names(out$errors), out$errors, collapse = " | ") else "none", "| heat map:", seen$drawn_ok)
    aud("12", mode, "tables in gene_qc:", paste(seen$files, collapse = ", "))
    config <- omicGuiConfig("transcriptomics")
    aud("12", mode, "heat map page says:", config$da$views$heatmap$note)
    help <- unlist(config)
    help <- help[grepl("Pearson correlation between every two samples", unlist(lapply(help, function(x) if (is.character(x)) x[[1L]] else "")), fixed = TRUE)]
    aud("12", mode, "correlation page says:", as.character(help)[[1L]])
    table <- utils::read.delim(file.path(fixture$paths$gene_qc_dir, seen$files[[1L]]), check.names = FALSE)
    values <- as.matrix(table[, -1L])
    rownames(values) <- as.character(table$GeneID)
    drawn <- seen$drawn@matrix
    aud("12", mode, "drawn genes:", nrow(drawn), "| largest gap to the table that is there:", format(max(abs(drawn - values[rownames(drawn), colnames(drawn)]))),
        "| title:", gsub("\n", " / ", seen$drawn@column_title, fixed = TRUE))
    named <- "ruv_normalised_log_values.tsv"
    aud("12", mode, "the table the page names is in the project:", named %in% seen$files)
    expect_true(nrow(drawn) > 0L)
})
