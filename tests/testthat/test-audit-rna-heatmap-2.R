library(testthat)

# Independent audit probe, second part: one and two genes with every distance, two comparisons of three groups.
for (e in parse(testthat::test_path("test-audit-rna-heatmap.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}

test_that("AUDIT 1d: one and two genes with every distance and scaling, and the drawing kept for Save", {
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    out <- module_ci_trx_tabs_journey(fixture, summary = function(session, output, out) {
        contrast <- unique(shiny::isolate(session$userData$da$da_results_list)$da_genes_long$comparison)[[1L]]
        run <- function(label, ...) {
            audSet(session, audInputs(contrast, ...))
            said <- audTry({
                x <- output$`de-heatmap_plot`
                if (is.null(x)) "empty picture" else "picture"
            })
            plot <- audDrawn(session)
            aud("1d", label, "->", said, "| kept drawing:", if (is.null(plot)) "none" else paste(nrow(plot@matrix), "genes"))
        }
        run("usual, 30 genes", heatmap_top_n = 30)
        for (n in 1:2) for (d in c("euclidean", "manhattan", "pearson", "spearman")) for (s in c("row", "none", "column", "both")) {
            run(paste("back to 30"), heatmap_top_n = 30)
            run(paste(n, "gene(s)", d, s), heatmap_top_n = n, heatmap_distance_method = d, heatmap_scaling = s)
        }
        # the one-gene drawing fails: what does Save Heatmap write?
        run("back to 30", heatmap_top_n = 30)
        run("1 gene pearson row", heatmap_top_n = 1, heatmap_distance_method = "pearson", heatmap_scaling = "row")
        session$setInputs(`de-save_heatmap` = 1L)
        session$flushReact()
        folder <- file.path(fixture$paths$publication_graphs_dir, "Heatmap")
        aud("1d saved after the failed drawing:", paste(list.files(folder), collapse = ","))
        methods <- list.files(folder, pattern = "methods.md$", full.names = TRUE)
        if (length(methods)) aud("1d its settings file:", paste(readLines(methods[[1L]]), collapse = " / "))
    })
    for (n in out$notes) aud("1d note", n$type, ":", substr(n$message, 1, 250))
    aud("1d errors:", if (length(out$errors)) paste(names(out$errors), out$errors, collapse = " | ") else "none")
    expect_identical(out$errors, character())
})

for (inside in c(FALSE, TRUE)) test_that(paste("AUDIT 1c: two comparisons, three groups, names missing, shuffled design, a pooled sample in K1:", inside), {
    root <- withr::local_tempdir()
    p <- audProject(root, inside = inside)
    withr::defer(closeDIAStateAdapter(p$owner))
    audNormalise(p, 2L)
    invisible(runTrxReferenceDaAnalysis(p$owner, getWorkflowStateReference(p$owner), list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), p$contrasts))
    long <- withWorkflowStateScope(p$owner, function() {
        manifest <- resolveWorkflowStateValue(p$owner$.context, p$owner$.context$snapshot$da_results)
        omicsDaTabResults(transcriptomicsDeclarationBinding,
            readWorkflowOmicsDaResults(transcriptomicsDeclarationBinding, p$owner, manifest))$da_genes_long
    })
    results <- list(da_genes_long = as.data.frame(long), read_source = function(ids) trxDaHeatmapValues(p$owner, NULL, ids))
    for (comparison in unique(results$da_genes_long$comparison)) {
        drawn <- generateTrxDAHeatmap(results, comparison, top_n = 400, scale_data = "none", show_gene_names = TRUE)
        rows <- results$da_genes_long[results$da_genes_long$comparison == comparison & results$da_genes_long$FDR < 0.05, ]
        labels <- unname(drawn$plot@row_names_param$labels)
        ids <- rownames(drawn$plot@matrix)
        expected <- utils::head(rows$GeneID[order(-abs(rows$logFC))], 400)
        aud("1c pooled in K1", inside, comparison, "genes passing:", nrow(rows), "drawn:", nrow(drawn$plot@matrix), "right genes and order:",
            identical(ids, as.character(expected)), "samples drawn:", ncol(drawn$plot@matrix),
            "groups:", paste(unique(audGroupBar(drawn$plot)), collapse = ","), "bar right:",
            identical(audGroupBar(drawn$plot), p$design$group[match(colnames(drawn$plot@matrix), p$design$Run)]),
            "labels of GENE00001/2 (no symbol):", paste(labels[ids %in% c("GENE00001", "GENE00002")], collapse = ","), "title:", drawn$plot@column_title)
        grDevices::png(file.path(root, "x.png"), 1200, 900)
        aud("1c draw:", audTry({
            ComplexHeatmap::draw(drawn$plot)
            "ok"
        }))
        grDevices::dev.off()
    }
    expect_true(length(unique(results$da_genes_long$comparison)) == 2L)
})
