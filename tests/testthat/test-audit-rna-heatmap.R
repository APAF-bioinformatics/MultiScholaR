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

for (mode in c("k0", "k2", "auto")) {
    test_that(paste("AUDIT 1: the drawn values, genes, order, labels and groups:", mode), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        fixture <- module_ci_trx_project(module_ci_trx_corpus())
        tsv <- file.path(fixture$paths$gene_qc_dir, "ruv_normalised_log_values.tsv")
        norm <- switch(mode, k0 = list(ruv_mode = "automatic", ruv_design = "none"),
            k2 = list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10), auto = list(ruv_mode = "automatic"))
        seen <- new.env()
        out <- module_ci_trx_tabs_journey(fixture, norm = norm, summary = function(session, output, out) {
            contrast <- unique(shiny::isolate(session$userData$da$da_results_list)$da_genes_long$comparison)[[1L]]
            seen$contrast <- contrast
            seen$long <- as.data.frame(shiny::isolate(session$userData$da$da_results_list)$da_genes_long)
            # before the heat map's inputs exist (as every earlier test session)
            seen$unset <- audTry({
                invisible(output$`de-heatmap_plot`)
                "drawn or empty"
            })
            # only what an earlier test session echoes: the comparison and the assay
            audSet(session, audInputs(contrast)[c("de-da_q_val_thresh", "de-heatmap_contrast", "de-heatmap_assay")])
            seen$some <- audTry({
                invisible(output$`de-heatmap_plot`)
                "drawn or empty"
            })
            audSet(session, audInputs(contrast))
            seen$first <- audTry({
                invisible(output$`de-heatmap_plot`)
                "drawn"
            })
            seen$none <- audDrawn(session)
            audSet(session, audInputs(contrast, heatmap_scaling = "row"))
            invisible(output$`de-heatmap_plot`)
            seen$row <- audDrawn(session)
            seen$published <- utils::read.delim(tsv, check.names = FALSE)
        })
        aud(mode, "errors:", if (length(out$errors)) paste(names(out$errors), out$errors, collapse = " | ") else "none")
        aud(mode, "render without heat map inputs:", seen$unset, "| with the comparison only:", seen$some, "| with all inputs:", seen$first)
        table <- as.matrix(seen$published[, -1L])
        rownames(table) <- as.character(seen$published$GeneID)
        long <- seen$long[seen$long$comparison == seen$contrast & !is.na(seen$long$FDR) & seen$long$FDR < 0.05, ]
        expected <- utils::head(long[order(-abs(long$logFC)), ], 50)
        drawn <- seen$none@matrix
        aud(mode, "genes passing:", nrow(long), "drawn:", nrow(drawn), "same genes and order:",
            identical(rownames(drawn), as.character(expected$GeneID)), "max difference to the table:",
            format(max(abs(drawn - table[rownames(drawn), colnames(drawn)]))), "all samples:",
            setequal(colnames(drawn), colnames(table)))
        names_expected <- ifelse(is.na(expected$GeneName) | !nzchar(expected$GeneName), as.character(expected$GeneID), expected$GeneName)
        labels <- as.character(seen$none@row_names_param$labels)
        aud(mode, "labels right:", identical(unname(labels), unname(as.character(names_expected))), "example:",
            paste(utils::head(labels, 3), collapse = ","))
        design <- as.data.frame(withWorkflowStateScope(fixture$owner, function() readTrxWorkflowState(fixture$owner, NULL))@design_matrix)
        aud(mode, "group bar right:", identical(audGroupBar(seen$none), as.character(design$group[match(colnames(drawn), design$Run)])),
            "factors W:", sum(startsWith(names(design), "W_")))
        z <- t(apply(drawn, 1L, function(v) (v - mean(v)) / stats::sd(v)))
        aud(mode, "row scaling right:", isTRUE(all.equal(unname(seen$row@matrix), unname(z), check.attributes = FALSE)), "clustering right:",
            identical(seen$row@row_dend_param$obj$merge, stats::hclust(stats::dist(z), "ward.D2")$merge),
            identical(seen$row@column_dend_param$obj$merge, stats::hclust(stats::dist(t(z)), "ward.D2")$merge))
        aud(mode, "title:", seen$row@column_title, "| legend:", seen$row@name, "/", seen$none@name)
        # k = 0: the values are my own TMM logCPM of the filtered counts.
        object <- withWorkflowStateScope(fixture$owner, function() readTrxWorkflowState(fixture$owner, NULL))
        inputs <- trxAssayInputs(object)
        own <- audLogCpm(inputs$counts, factor(inputs$design$group))
        w <- as.matrix(design[, startsWith(names(design), "W_"), drop = FALSE])
        if (ncol(w)) own <- limma::removeBatchEffect(own, covariates = w, design = stats::model.matrix(~ 0 + factor(inputs$design$group)))
        same <- intersect(rownames(own), rownames(table))
        aud(mode, "table genes:", nrow(table), "state genes:", nrow(own), "max difference to my own logCPM:",
            format(max(abs(own[same, colnames(table)] - table[same, ]))))
        expect_true(nrow(drawn) > 0L)
    })
}

test_that("AUDIT 1b: few genes, thresholds, Top N, other distances, saving after a failed drawing", {
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    seen <- new.env()
    out <- module_ci_trx_tabs_journey(fixture, summary = function(session, output, out) {
        long <- as.data.frame(shiny::isolate(session$userData$da$da_results_list)$da_genes_long)
        contrast <- unique(long$comparison)[[1L]]
        fdr <- sort(long$FDR[long$comparison == contrast])
        aud("1b smallest FDR:", paste(format(utils::head(fdr, 4)), collapse = " "), "genes:", length(fdr))
        run <- function(label, ...) {
            audSet(session, audInputs(contrast, ...))
            said <- audTry({
                x <- output$`de-heatmap_plot`
                if (is.null(x)) "empty picture" else "picture"
            })
            plot <- audDrawn(session)
            aud("1b", label, "->", said, "| kept drawing:", if (is.null(plot)) "none" else paste(nrow(plot@matrix), "genes"))
        }
        t0 <- fdr[[1L]] * 0.5
        t1 <- if (fdr[[2L]] > fdr[[1L]]) mean(fdr[1:2]) else NA
        t2 <- if (fdr[[3L]] > fdr[[2L]]) mean(fdr[2:3]) else NA
        run("usual")
        run("0 genes", da_q_val_thresh = t0)
        if (!is.na(t1)) for (d in c("euclidean", "manhattan", "pearson", "spearman")) for (s in c("row", "none", "column", "both")) {
            run(paste("1 gene", d, s), da_q_val_thresh = t1, heatmap_distance_method = d, heatmap_scaling = s)
        }
        if (!is.na(t2)) for (d in c("euclidean", "pearson", "spearman")) for (s in c("row", "none", "column", "both")) {
            run(paste("2 genes", d, s), da_q_val_thresh = t2, heatmap_distance_method = d, heatmap_scaling = s)
        }
        for (n in list(0, -5, 1, 2.5, NA_real_, 1e4)) run(paste("top_n", n), heatmap_top_n = n)
        for (d in c("euclidean", "manhattan", "pearson", "spearman")) run(paste("50 genes", d), heatmap_distance_method = d, heatmap_scaling = "row")
        for (m in c("k_clusters", "height_cutoff", "dynamic")) run(paste("cut", m), heatmap_tree_cut_method = m, heatmap_scaling = "row")
        for (k in c("row", "column", "none")) run(paste("cluster", k), heatmap_clustering = k, heatmap_scaling = "row")
        run("threshold empty", da_q_val_thresh = NA_real_)
    })
    aud("1b errors:", if (length(out$errors)) paste(names(out$errors), out$errors, collapse = " | ") else "none")
    expect_identical(out$errors, character())
})

# A three-group project of my own: K1 (4), K2 (4), K3 (4) and, when `roles`, two pooled and one QC sample; `lonely`: a group of one.
audProject <- function(root, genes = 1500L, per = 4L, pools = FALSE, lonely = FALSE, shuffle = TRUE, seed = 11L, inside = FALSE) {
    set.seed(seed)
    group <- rep(c("K1", "K2", "K3"), each = per)
    runs <- paste0(group, "_", rep(seq_len(per), 3L))
    role <- rep("sample", length(runs))
    if (lonely) {
        group <- c(group, "K4")
        runs <- c(runs, "K4_1")
        role <- c(role, "sample")
    }
    if (pools) {
        group <- c(group, "Mix", "Mix", "Ref", "Ref")
        runs <- c(runs, "m1", "m2", "r1", "r2")
        role <- c(role, "pooled", "pooled", "qc", "qc")
    }
    ids <- sprintf("GENE%05d", seq_len(genes))
    base <- stats::rgamma(genes, shape = 1.2, rate = 0.004)
    de <- genes %/% 15L
    up2 <- c(rep(1.3, de), rep(0, genes - de))
    up3 <- c(rep(0, de), rep(-1.5, de), rep(0, genes - 2L * de))
    batch <- stats::rnorm(length(runs), 0, 0.6)
    load <- stats::rnorm(genes, 0, 0.4)
    counts <- vapply(seq_along(runs), function(j) stats::rnbinom(genes, size = 9,
        mu = base * exp(load * batch[[j]] + up2 * (group[[j]] == "K2") + up3 * (group[[j]] == "K3"))), numeric(genes))
    dimnames(counts) <- list(ids, runs)
    symbol <- paste0("sym", seq_len(genes))
    symbol[[1L]] <- ""
    symbol[[2L]] <- NA
    dir.create(source <- file.path(root, "source", "import_sources"), recursive = TRUE)
    utils::write.table(data.frame(GeneID = ids, GeneName = symbol, counts, check.names = FALSE), file.path(source, "counts.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    design <- data.frame(Run = runs, group = group, stringsAsFactors = FALSE)
    if (pools) design$sample_role <- role
    if (inside) design$sample_role <- ifelse(runs == "K1_1", "pooled", "sample")
    if (shuffle) design <- design[sample(nrow(design)), ]
    paths <- list(source_dir = file.path(root, "source"), gene_qc_dir = file.path(root, "gene_qc"), da_output_dir = file.path(root, "da_genes"),
        publication_graphs_dir = file.path(root, "publication_graphs"), integration_dir = file.path(root, "integration"))
    for (p in paths[-1]) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    session <- omicsOwnerSession()
    contrasts <- trxContrastsTable(c("K2_vs_K1=groupK2-groupK1", "K3_vs_K1=groupK3-groupK1"))
    workflow <- list2env(list(state_update_trigger = NULL, config_list = list(), contrasts_tbl = contrasts,
        tab_status = list(quality_control = "pending", normalization = "pending")))
    workflow$state_manager <- createDIASessionOwner(workflow, paths, session, omic_type = "transcriptomics")
    shiny::withReactiveDomain(session, bindWorkflowOwnerTypeAtDesign(workflow, "TRANSCRIPTOMICS", "trx_counts"))
    table <- vroom::vroom(file.path(source, "counts.tsv"), show_col_types = FALSE)
    object <- createTranscriptomicsAssayData(list(counts = table), design, unique(design$group))
    owner <- workflow$state_manager
    recordTrxDesignProvenance(owner, object, source_dir = paths$source_dir)
    owner$saveState("trx_raw_data_s4", object, list(), "raw")
    runTrxReferenceExpressionFilter(owner, list())
    commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete")
    list(owner = owner, workflow = workflow, paths = paths, design = design, counts = counts, contrasts = contrasts)
}

audNormalise <- function(p, k) {
    if (k == 0L) runTrxReferenceRuvs(p$owner, NULL, list(), design_parameters = trxRuvDesignParameters("none")) else
        runTrxReferenceRuvs(p$owner, trxNormGridParameters(list(ruv_mode = "manual", ruv_k = k, ruv_percentage = 10)), list())
}

audStages <- function(p, stages = c("raw", "tmm", "ruvs")) {
    got <- list()
    testthat::local_mocked_bindings(trxPearsonPlot = function(pairs, title) {
        got[[title]] <<- pairs
        ggplot2::ggplot()
    }, .package = "MultiScholaR")
    for (stage in stages) {
        got$time[[stage]] <- system.time(runWorkflowOmicsPublicationInProcess(transcriptomicsDeclarationBinding, p$owner, "trx_qc_figures",
            list(stage = stage), p$paths))[["elapsed"]]
    }
    got
}

for (k in c(0L, 2L)) {
    test_that(paste("AUDIT 2: correlation pairs and values on three stages, sample types, a group of one: k", k), {
        root <- withr::local_tempdir()
        p <- audProject(root, pools = TRUE, lonely = TRUE)
        withr::defer(closeDIAStateAdapter(p$owner))
        audNormalise(p, k)
        got <- audStages(p)
        aud("2 k", k, "titles:", paste(setdiff(names(got), "time"), collapse = " | "))
        object <- withWorkflowStateScope(p$owner, function() readTrxWorkflowState(p$owner, NULL))
        inputs <- trxAssayInputs(object)
        aud("2 k", k, "samples in the state:", paste(sort(colnames(inputs$counts)), collapse = ","))
        own <- list(raw = edgeR::cpm(edgeR::DGEList(inputs$counts), log = TRUE))
        for (title in setdiff(names(got), "time")) {
            pairs <- got[[title]]
            groups <- split(as.character(p$design$Run), p$design$group)[c("K1", "K2", "K3", "K4")]
            expected <- sum(vapply(groups, function(g) choose(length(g), 2), 0))
            aud("2 k", k, title, "pairs:", nrow(pairs), "expected:", expected, "groups:", paste(sort(unique(pairs$group)), collapse = ","),
                "range:", paste(format(range(pairs$pearson_correlation), digits = 4), collapse = "-"))
        }
        mats <- lapply(stats::setNames(nm = c("raw", "tmm", "ruvs")), function(s) withWorkflowStateScope(p$owner, function()
            trxStageMatrix(p$owner, getWorkflowStateReference(p$owner), s, inputs)))
        differences <- mapply(function(title, mat) max(abs(got[[title]]$pearson_correlation -
            mapply(function(a, b) stats::cor(mat[, a], mat[, b]), as.character(got[[title]]$Run.x), as.character(got[[title]]$Run.y)))),
            setdiff(names(got), "time"), mats)
        aud("2 k", k, "max difference to cor():", paste(format(differences), collapse = " "))
        aud("2 k", k, "raw stage is unnormalised logCPM, max difference:", format(max(abs(mats$raw - own$raw[rownames(mats$raw), colnames(mats$raw)]))))
        published <- file.path(p$paths$gene_qc_dir, "ruv_normalised_log_values.tsv")
        aud("2 k", k, "ruvs equals tmm:", isTRUE(all.equal(mats$ruvs, mats$tmm)), "table written yet:", file.exists(published))
        expect_true(all(differences < 1e-9))
    })
}

for (inside in c(FALSE, TRUE)) test_that(paste("AUDIT 1c: two comparisons, three groups, names missing, shuffled design, a pooled sample in K1:", inside), {
    root <- withr::local_tempdir()
    p <- audProject(root, inside = inside)
    withr::defer(closeDIAStateAdapter(p$owner))
    audNormalise(p, 2L)
    manifest <- runTrxReferenceDaAnalysis(p$owner, getWorkflowStateReference(p$owner), list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), p$contrasts)
    results <- list(da_genes_long = as.data.frame(omicsDaTabResults(transcriptomicsDeclarationBinding,
        readWorkflowOmicsDaResults(transcriptomicsDeclarationBinding, p$owner, manifest))$da_genes_long))
    results$read_source <- function(ids) trxDaHeatmapValues(p$owner, NULL, ids)
    for (comparison in unique(results$da_genes_long$comparison)) {
        drawn <- generateTrxDAHeatmap(results, comparison, top_n = 400, scale_data = "none", show_gene_names = TRUE)
        rows <- results$da_genes_long[results$da_genes_long$comparison == comparison & results$da_genes_long$FDR < 0.05, ]
        labels <- unname(drawn$plot@row_names_param$labels)
        ids <- rownames(drawn$plot@matrix)
        aud("1c", comparison, "genes:", nrow(rows), "drawn:", nrow(drawn$plot@matrix), "samples drawn:", ncol(drawn$plot@matrix),
            "groups:", paste(unique(audGroupBar(drawn$plot)), collapse = ","), "bar right:",
            identical(audGroupBar(drawn$plot), p$design$group[match(colnames(drawn$plot@matrix), p$design$Run)]),
            "label of GENE00001/2:", paste(labels[ids %in% c("GENE00001", "GENE00002")], collapse = ","), "title:", drawn$plot@column_title)
        grDevices::png(file.path(root, "x.png"), 1200, 900)
        aud("1c draw:", audTry({
            ComplexHeatmap::draw(drawn$plot)
            "ok"
        }))
        grDevices::dev.off()
    }
    expect_true(length(unique(results$da_genes_long$comparison)) == 2L)
})

test_that("AUDIT 9: a project whose pooled and QC samples have groups of their own: does the analysis run?", {
    # the levels as the app's design page stores them
    root <- withr::local_tempdir()
    p <- audProject(root, pools = TRUE)
    withr::defer(closeDIAStateAdapter(p$owner))
    aud("9 levels the design page stores:", paste(trxDesignGroupLevels(p$design, character()), collapse = ","))
    checked <- trxDesignCheck(list(design_matrix = p$design, excluded_runs = character()), list(sample_columns = colnames(p$counts)))
    aud("9 the design page accepts it:", checked$valid, paste(checked$errors, collapse = " "))
    for (k in c(0L, 2L)) {
        audNormalise(p, k)
        said <- audTry({
            runTrxReferenceDaAnalysis(p$owner, getWorkflowStateReference(p$owner), list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), p$contrasts)
            "analysis done"
        })
        aud("9 k", k, "analysis:", said)
    }
    expect_true(checked$valid)
})

for (second in c("k1", "none")) test_that(paste("AUDIT 4: RUVIII export, saved heat map, then a new normalisation and analysis, then Copy; second normalisation:", second), {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- module_ci_trx_project(module_ci_trx_corpus())
    assign("project_dirs", fixture$project_dirs, envir = globalenv())
    withr::defer(if (exists("project_dirs", envir = globalenv())) rm("project_dirs", envir = globalenv()))
    qc <- fixture$paths$gene_qc_dir
    graphs <- fixture$paths$publication_graphs_dir
    result <- fixture$paths$results_summary_dir
    copy <- function(session, output, n) {
        session$setInputs(`summary-experiment_label` = "kit097", `summary-description` = "audit")
        session$setInputs(`summary-save_workflow_args` = n)
        session$flushReact()
        session$setInputs(`summary-copy_to_publication` = n)
        session$flushReact()
        aud("4", second, "copy", n, "status:", gsub("\n", " / ", audTry(output$`summary-copy_status`)))
        aud("4", second, "copy", n, "QC_figures:", paste(list.files(file.path(result, "QC_figures")), collapse = ","))
        aud("4", second, "copy", n, "Heatmap:", paste(list.files(file.path(result, "Publication_figures", "Heatmap")), collapse = ","))
    }
    heat <- function(session, output, contrast, label) {
        aud("4", second, label, "heat map output:", audTry({
            x <- output$`de-heatmap_plot`
            if (is.null(x)) "empty" else "picture"
        }), "| kept:", if (is.null(audDrawn(session))) "none" else paste(nrow(audDrawn(session)@matrix), "genes"))
    }
    shown <- function(output, label) for (stage in c("post_filter", "post_norm", "ruv_corrected")) {
        x <- audTry(output[[paste0("norm-correlation_", stage, "_assay1")]])
        aud("4", second, label, "correlation", stage, ":", if (is.list(x)) paste("src:", substr(as.character(x$src), 1, 30), "alt:", x$alt) else as.character(x))
    }
    out <- module_ci_trx_tabs_journey(fixture, norm = list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10), ruviii = "group",
        summary = function(session, output, out) {
            contrast <- unique(shiny::isolate(session$userData$da$da_results_list)$da_genes_long$comparison)[[1L]]
            copy(session, output, 1L)
            shown(output, "after run 1")
            audSet(session, audInputs(contrast))
            heat(session, output, contrast, "run 1")
            session$setInputs(`de-save_heatmap` = 1L)
            session$flushReact()
            saved <- list.files(file.path(graphs, "Heatmap"), full.names = TRUE)
            aud("4", second, "saved:", paste(basename(saved), collapse = ","))
            copy(session, output, 2L)
            first <- c(ruviii = audMd5(file.path(qc, "trx_ruviii_correlation.png")), ruvs = audMd5(file.path(qc, "trx_ruvs_correlation.png")),
                heat = audMd5(grep("heatmap.png$", saved, value = TRUE)))
            aud("4", second, "files after run 1:", paste(names(first), first, collapse = " "), "| ruviii_before_and_after:",
                file.exists(file.path(graphs, "ruviii_before_and_after.png")))
            if (second == "k1") {
                session$setInputs(`norm-ruv_mode` = "manual", `norm-ruv_k` = 1L, `norm-ruv_percentage` = 10)
            } else {
                session$setInputs(`norm-ruv_mode` = "automatic", `norm-ruv_design` = "none")
            }
            session$setInputs(`norm-run_normalization` = 2L)
            session$flushReact()
            heat(session, output, contrast, "after normalisation 2, before DA 2")
            shown(output, "after run 2")
            copy(session, output, 3L)
            session$setInputs(`de-run_da_analysis` = 2L)
            session$flushReact()
            heat(session, output, contrast, "after DA 2")
            copy(session, output, 4L)
            after <- c(ruviii = audMd5(file.path(qc, "trx_ruviii_correlation.png")), ruvs = audMd5(file.path(qc, "trx_ruvs_correlation.png")),
                heat = audMd5(grep("heatmap.png$", saved, value = TRUE)))
            aud("4", second, "files after run 2:", paste(names(after), after, collapse = " "), "| ruviii_before_and_after:",
                file.exists(file.path(graphs, "ruviii_before_and_after.png")))
            aud("4", second, "STALE RUVIII correlation in the copy:", file.exists(file.path(result, "QC_figures", "trx_ruviii_correlation.png")),
                "same file as run 1:", identical(first[["ruviii"]], audMd5(file.path(result, "QC_figures", "trx_ruviii_correlation.png"))),
                "| stale before/after in the copy:", file.exists(file.path(result, "QC_figures", "ruviii_before_and_after.png")))
            aud("4", second, "STALE heat map in the copy:", identical(first[["heat"]],
                audMd5(file.path(result, "Publication_figures", "Heatmap", basename(grep("heatmap.png$", saved, value = TRUE))))),
                "unmade says:", paste(basename(workflowDaFilesUnmade(fixture$owner, fixture$paths, "transcriptomics")), collapse = ","))
            session$setInputs(`norm-reset_normalization` = 1L)
            session$flushReact()
            heat(session, output, contrast, "after Undo")
            shown(output, "after Undo")
            aud("4", second, "after Undo, state:", fixture$owner$current_state, "DA status:", audTry(workflowDaResultStatus(fixture$owner)))
            copy(session, output, 5L)
        })
    aud("4", second, "errors:", if (length(out$errors)) paste(names(out$errors), out$errors, collapse = " | ") else "none")
    for (n in out$notes) if (grepl("heat map|correlation|Heatmap|earlier|out of date", n$message)) aud("4", second, "note", n$type, ":", substr(n$message, 1, 400))
    expect_identical(out$errors, character())
})

test_that("AUDIT 8: 20,000 genes from the real store: time and memory", {
    root <- withr::local_tempdir()
    p <- audProject(root, genes = 26000L, per = 8L)
    withr::defer(closeDIAStateAdapter(p$owner))
    time <- function(expr) {
        gc(reset = TRUE)
        before <- sum(gc()[, 2L])
        s <- system.time(expr)[["elapsed"]]
        sprintf("%.2f s, +%.0f MB peak", s, sum(gc()[, 6L]) - before)
    }
    aud("8 normalise k = 2:", time(audNormalise(p, 2L)))
    got <- audStages(p)
    aud("8 stage figures with correlation (s):", paste(names(got$time), unlist(got$time), collapse = " "))
    inputs <- trxAssayInputs(withWorkflowStateScope(p$owner, function() readTrxWorkflowState(p$owner, NULL)))
    mat <- withWorkflowStateScope(p$owner, function() trxStageMatrix(p$owner, getWorkflowStateReference(p$owner), "ruvs", inputs))
    aud("8 table:", paste(dim(mat), collapse = " x "), "correlation alone:", time(trxPearsonPairs(mat, trxFigureDesign(inputs))))
    aud("8 values of 50 genes read from the store:", time(trxDaHeatmapValues(p$owner, NULL, rownames(mat)[1:50])))
    long <- data.frame(GeneID = rownames(mat), GeneName = rownames(mat), comparison = "c", logFC = stats::rnorm(nrow(mat)), FDR = 0.01)
    results <- list(da_genes_long = long, read_source = function(ids) trxDaHeatmapValues(p$owner, NULL, ids))
    for (n in c(50, 200, 1000, 5000, 10000)) aud("8 heat map of", n, "genes, computed and drawn:", time({
        drawn <- generateTrxDAHeatmap(results, "c", top_n = n)
        grDevices::png(file.path(root, "x.png"), 1000, 600)
        ComplexHeatmap::draw(drawn$plot)
        grDevices::dev.off()
    }))
    expect_true(nrow(mat) > 15000L)
})
