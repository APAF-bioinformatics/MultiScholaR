# Audit probe (synthetic data only): real runs with the batch in the model, every report sentence on model, batch and unwanted
# variation beside the record. Lines starting R5 are the evidence.
r5 <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-audit-r4-real.R"))) if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("for"))) &&
    !grepl("test_that", paste(deparse(e), collapse = " "))) eval(e, r5)
r5_words <- "RUV|nwanted|formula|atrix|[Bb]atch|factor|covariate|EARLIER|No differential|remained for|remained[.]|odel|estimated|corrected|not recorded|tested"
r5_report <- function(manager, omic, tag, templates) {
    paths <- r5$r4$ap_paths(omic); src <- paths$source_dir
    kind <- c(proteomics = "lfq", lipidomics = "lipid", metabolomics = "metab", transcriptomics = "trx")[[omic]]
    r5$r4$r3_earlier(paths, kind); r5$r4$au_publication(paths, kind, omic)
    utils::write.table(data.frame(Run = paste0("s", 1:4), group = c("a", "a", "b", "b"), replicates = c(1, 2, 1, 2), tech_rep_group = paste0("s", 1:4)),
        file.path(src, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
    writeWorkflowAnalysisRecord(manager, file.path(src, "analysis_record.json"))
    r <- jsonlite::read_json(file.path(src, "analysis_record.json"), simplifyVector = FALSE)
    js <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null"))
    for (st in r$steps) if (grepl("ruv", st$operation)) { o <- st$outcomes; cat("R5REC|", tag, "|", st$operation, substr(js(o[grepl("ruv|^k$|k_per", names(o))]), 1, 1800), "\n") }
    cat("R5MOD|", tag, "|", substr(js(r$analyses$differential_abundance$model), 1, 2500), "\n")
    cat(paste0("R5SET|", tag, "| ", workflowRuvDesignStudyLines(r)), sep = "\n")
    for (t in templates) {
        out <- r5$r4$ap_render(omic, t, paths, "aud", "word_document")
        if (is.null(out)) { cat("R5|", tag, "|", t, "| RENDER FAILED\n"); next }
        lines <- r5$r4$ap_md(out); cat(paste0("R5|", tag, "|", t, "| ", substr(lines[grepl(r5_words, lines)], 1, 2600)), sep = "\n")
    }
}
assign("r4_report", function(manager, omic, tag, templates, leftover = TRUE) r5_report(manager, omic, tag, templates), r5)
r5_trx <- function(tag, parameters, test = NULL, da = TRUE, export = FALSE) {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    skipWithoutTrxDeclReference()
    ref <- trxDeclReference("trx_edge_12", env = environment())
    design <- as.data.frame(vroom::vroom(file.path(ref$dir, "design_matrix.tab"), show_col_types = FALSE))
    design$batch <- ave(seq_len(nrow(design)), design$group, FUN = seq_along) %% 2L; design$batch <- paste0("b", design$batch + 1L)
    cat("R5DES|", tag, "|", paste(design$group, design$batch, collapse = " "), "\n")
    fx <- trxDeclarationsOwner(withr::local_tempdir(), ref$dir, design = design)
    withr::defer(closeDIAStateAdapter(fx$owner))
    quiet <- r5$r4$kit129Quiet
    quiet(runTrxReferenceExpressionFilter(fx$owner, list()))
    commitWorkflowOmicsStoreStep(fx$owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    quiet(runTrxReferenceRuvs(fx$owner, NULL, list(), design_parameters = parameters))
    source <- withWorkflowStateScope(fx$owner, function() getWorkflowStateReference(fx$owner))
    if (da) {
        done <- quiet(runTrxReferenceDaAnalysis(fx$owner, source, c(list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), if (!is.null(test)) list(da_test = test)), fx$workflow$contrasts_tbl))
        r5$r4_try(paste0(tag, "-compare"), {
            saved <- trxDeclValue(fx$owner, done$manifest$results[[1L]]$products$da_contrast)$assays[[1L]]$results$top_table
            x <- trxAssayInputs(withWorkflowStateScope(fx$owner, function() readTrxWorkflowState(fx$owner, source)))
            pd <- data.frame(group = factor(as.character(x$design$group)), batch = factor(x$design$batch), x$design[grep("^W_", names(x$design))])
            y <- edgeR::calcNormFactors(edgeR::DGEList(counts = x$counts, group = pd$group))
            for (f in list(setdiff(names(pd), "batch"), names(pd))) {
                m <- stats::model.matrix(stats::as.formula(paste("~ 0 +", paste(f, collapse = " + "))), pd)
                q <- edgeR::glmQLFTest(edgeR::glmQLFit(edgeR::estimateDisp(y, m, robust = TRUE), m, robust = TRUE), contrast = c(-1, 1, rep(0, ncol(m) - 2L)))
                p <- stats::setNames(q$table$PValue, rownames(q$table)); s <- stats::setNames(saved$PValue, if (is.null(saved$GeneID)) rownames(saved) else saved$GeneID)
                cat("R5FIT|", tag, "|", paste(f, collapse = " + "), "| largest p difference", format(max(abs(p[names(s)] - s))), "\n")
            }
        })
    }
    if (export) quiet(runTrxReferenceRuviiiExport(fx$owner))
    r5_report(fx$owner, "transcriptomics", tag, "transcriptomics_report.rmd")
}
b <- function(design, k = NA_integer_, rule = NA_character_, ...) c(trxRuvDesignParameters(design, k, rule, ...), if (grepl("batch", design)) list(ruv_batch_column = "batch"))
test_that("trx", {
    r5$r4_try("trx-batch-alone", r5_trx("trx-batch-alone", b("batch_in_model")))
    r5$r4_try("trx-batch-alone-voom", r5_trx("trx-batch-alone-voom", b("batch_in_model"), test = "limma_voom"))
    r5$r4_try("trx-batch-alone-wilcoxon", r5_trx("trx-batch-alone-wilcoxon", b("batch_in_model"), test = "wilcoxon"))
    r5$r4_try("trx-batch-alone-noda", r5_trx("trx-batch-alone-noda", b("batch_in_model"), da = FALSE))
    r5$r4_try("trx-batch-k1", r5_trx("trx-batch-k1", b("groups_all_features_batch", 1L, "user"), export = TRUE))
    r5$r4_try("trx-batch-rule", r5_trx("trx-batch-rule", b("groups_all_features_batch", rule = "num_sv_be")))
    r5$r4_try("trx-k2", r5_trx("trx-k2", b("groups_all_features", 2L, "user"), export = TRUE))
    r5$r4_try("trx-first-pass", r5_trx("trx-first-pass", b("first_pass_nulls", 1L, "user")))
    r5$r4_try("trx-batch-in-design-none", r5_trx("trx-batch-in-design-none", b("none")))
})
for (omic in c("lipidomics", "metabolomics")) local({ omic <- omic; q <- function(...) r5$r4$kit129OmicsRuvParameters(...)
    test_that(omic, {
        alone <- c(utils::modifyList(q("batch_in_model"), list(ruv_k = NULL, ruv_k_rule = NULL)), list(ruv_batch_column = "batch"))
        r5$r4_try(paste0(omic, "-batch-alone"), r5$r4_omics(omic, paste0(omic, "-batch-alone"), alone, batch = TRUE))
        r5$r4_try(paste0(omic, "-batch-alone-noda"), r5$r4_omics(omic, paste0(omic, "-batch-alone-noda"), alone, batch = TRUE, da = FALSE))
        r5$r4_try(paste0(omic, "-batch-k1"), r5$r4_omics(omic, paste0(omic, "-batch-k1"), c(q("groups_all_features_batch"), list(ruv_batch_column = "batch")), batch = TRUE))
        r5$r4_try(paste0(omic, "-batch-k0"), r5$r4_omics(omic, paste0(omic, "-batch-k0"), c(q("groups_all_features_batch", NULL, "num_sv_be"), list(ruv_batch_column = "batch")), batch = TRUE, zero = TRUE))
    })
})
test_that("prot", {
    none <- r5$r4$kit129ProtParameters("skip"); none["ruv_design"] <- "batch_in_model"; none["ruv_batch_column"] <- "batch"; none[c("ruv_k_rule", "ruv_k_seed")] <- list(NULL, NULL)
    r5$r4_try("prot-batch-alone", r5$r4_prot("prot-batch-alone", list(none), batch = TRUE))
    r5$r4_try("prot-batch-k1", r5$r4_prot("prot-batch-k1", list(r5$r4_declared("groups_all_features_batch", ruv_batch_column = "batch")), batch = TRUE))
})
