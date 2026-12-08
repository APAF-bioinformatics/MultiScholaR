# KIT-325 (VAL-714): Benjamini-Hochberg adjusted p-values decide significance by default; Storey's q-value is the option.

test_that("the method helpers default to BH, name the column, and read an absent method as Storey", {
    expect_identical(daSignificanceMethod(NULL), "bh")
    expect_identical(daSignificanceMethod("storey"), "storey")
    expect_identical(daSignificanceColumn(), "fdr_value_bh_adjustment")
    expect_identical(daSignificanceColumn("storey"), "fdr_qvalue")
    expect_identical(daSignificanceColumn("bh", "fdr_value_bh"), "fdr_value_bh")
    expect_error(daSignificanceMethod("holm"), class = "da_significance_method_invalid")
    # results with no recorded method (every fixture and stored result made before KIT-325) keep their Storey reading
    expect_identical(daResultsSignificanceMethod(list(da_lipids_long = data.frame())), "storey")
    expect_identical(daResultsSignificanceMethod(list(da_significance_method = "bh")), "bh")
    expect_identical(daSignificanceMethodOfColumn("fdr_qvalue"), "storey")
})

test_that("the proteomics entry points take the column from the method, not a Storey default", {
    expect_null(formals(daAnalysisWrapperFunction)$qvalue_column)
    expect_identical(formals(runLipidsDA)$da_significance_method, "bh")
    expect_identical(formals(runMetabolitesDA)$da_significance_method, "bh")
})

daSignificanceFixture <- function() {
    tbl <- data.frame(logFC = c(2, -2, 2), raw_pvalue = c(0.001, 0.002, 0.05),
        fdr_qvalue = c(0.01, 0.02, 0.2), fdr_value_bh = c(0.04, 0.08, 0.3), row.names = c("f1", "f2", "f3"))
    list(tbl = tbl, annotation = data.frame(lipid_id = c("f1", "f2", "f3"), metabolite_id = c("f1", "f2", "f3")))
}

test_that("lipid: BH calls fewer features than Storey on the same table, and Storey reproduces the old calls", {
    fx <- daSignificanceFixture()
    testthat::local_mocked_bindings(createLipidDaResultsLongFormat = function(lfc_qval_tbl, ...) lfc_qval_tbl)
    run <- function(...) formatLipidDaContrastTable(fx$tbl, "c", "a", "c", fx$annotation, NULL, NULL, "s", "g", 0.05, 0, ...)
    expect_identical(run(significance_method = "storey")$significant, c("Up", "Down", "NS"))
    expect_identical(run(significance_method = "bh")$significant, c("Up", "NS", "NS"))
    expect_identical(run()$significant, c("Up", "Down", "NS"))
})

test_that("metabolites: BH calls fewer features than Storey on the same table, and Storey reproduces the old calls", {
    fx <- daSignificanceFixture()
    testthat::local_mocked_bindings(createMetabDaResultsLongFormat = function(lfc_qval_tbl, ...) lfc_qval_tbl)
    run <- function(...) formatMetabDaContrastTable(fx$tbl, "c", "a", "c", fx$annotation, NULL, NULL, "s", "g", 0.05, 0, ...)
    expect_identical(run(significance_method = "storey")$significant, c("Up", "Down", "NS"))
    expect_identical(run(significance_method = "bh")$significant, c("Up", "NS", "NS"))
})

test_that("the DA tab shows the deciding column, the other beside it, and names the method", {
    da <- list(significance_choice = TRUE, columns = list(fold_change = "logFC", pvalue = "raw_pvalue", significance = "fdr_qvalue"),
        summary = list(noun = "lipids", significance_label = "Q"))
    long <- data.frame(logFC = 1, raw_pvalue = 0.01, fdr_qvalue = 0.02, fdr_value_bh = 0.03)
    bh <- omicDaMethodDisplay(da, list(lipids_long = long, da_significance_method = "bh"), "lipids_long")
    expect_identical(bh$columns$significance, "fdr_value_bh")
    expect_identical(bh$columns$also_show, "fdr_qvalue")
    expect_match(bh$summary$significance_label, "BH")
    storey <- omicDaMethodDisplay(da, list(lipids_long = long), "lipids_long")
    expect_identical(storey$columns$significance, "fdr_qvalue")
    expect_match(storey$summary$significance_label, "Storey")
    # a group without the choice (transcriptomics) is unchanged
    tr <- list(columns = list(significance = "FDR"), summary = list(significance_label = "FDR (BH)"))
    expect_identical(omicDaMethodDisplay(tr, list(), "x"), list(columns = tr$columns, summary = tr$summary))
})

test_that("the record names BH as deciding and keeps the fallback reason, and Storey keeps the KIT-268 reading", {
    bh <- workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list(a = TRUE)), "bh")
    expect_identical(bh$fdr_method, "BH_decides")
    expect_true(nzchar(bh$fdr_fallback_reason))
    old <- workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list(a = TRUE)), "storey")
    expect_identical(old$fdr_method, "BH")
    expect_true(nzchar(old$fdr_fallback_reason))
    expect_identical(workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list())), list(fdr_method = "qvalue"))
})

# ---- per route: the proteomics S4 helper, on DIA, label-free and TMT objects, and the limpa (dpcDE) engine --------------

kit325Matrix <- function() {
    j <- 1:30
    mu <- 20 + 0.25 * (j - 1)
    sigma <- 0.20 * (1 + 0.05 * ((j - 1) %% 5))
    beta <- ifelse(j <= 6, 2, (0.30 + 0.05 * (j - 7)) * sigma)
    gamma <- ifelse(j <= 6, 2, 0)
    e <- list(A = c(-1.5, -0.5, 0.5, 1.5), B = c(0.5, 1.5, -1.5, -0.5), C = c(1.5, -1.5, -0.5, 0.5))
    x <- cbind(mu + outer(sigma, e$A), mu + beta + outer(sigma, e$B), mu + gamma + outer(sigma, e$C))
    dimnames(x) <- list(sprintf("P%02d", j), paste0("S", 1:12))
    x
}

kit325Object <- function(type, args = list()) {
    x <- kit325Matrix()
    runs <- paste0("S", 1:12)
    design <- data.frame(Run = runs, group = rep(c("A", "B", "C"), each = 4L), replicates = runs, stringsAsFactors = FALSE)
    ProteinQuantitativeData(protein_quant_table = data.frame(Protein.Ids = rownames(x), x, row.names = NULL,
        check.names = FALSE, stringsAsFactors = FALSE), design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = rownames(x), gene_names = paste0("GENE_", rownames(x)),
            stringsAsFactors = FALSE),
        args = c(list(globalParameters = list(workflow_type = type)), args))
}

kit325Da <- function(object, ...) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = "B_vs_A=groupB-groupA", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE,
        eBayes_robust = TRUE, args_row_id = "Protein.Ids", raw_pvalue_column = "raw_pvalue", ...))))
    value
}

# The number of proteins called up by the table's own column.
kit325Up <- function(value, column) {
    table <- as.data.frame(value$contrasts_results_table)
    fold <- table$log2FC %||% table$logFC
    sum(fold > 0 & table[[column]] < 0.05, na.rm = TRUE)
}

kit325Counted <- function(value) {
    counts <- as.data.frame(value$num_sig_da_molecules)
    up <- counts$counts[counts$status == "Significant and Up"]
    if (length(up)) as.integer(up) else 0L
}

for (route in c("DIA", "LFQ", "TMT")) {
    test_that(paste("KIT-325:", route, "route: BH decides by default; the Storey option reproduces the old calls"), {
        object <- kit325Object(route)
        default <- kit325Da(object)
        expect_identical(default$da_significance_method, "bh")
        expect_identical(kit325Counted(default), kit325Up(default, "fdr_value_bh_adjustment"))
        # the old default column, asked for by name, and the stored setting, both give the Storey calls
        old <- kit325Da(object, qvalue_column = "fdr_qvalue")
        expect_identical(kit325Counted(old), kit325Up(old, "fdr_qvalue"))
        # the faceted volcano's axis names the method that decided (audit R-3)
        yLabel <- function(value) tryCatch(ggplot2::get_labs(value$volplot_plot)$y, error = function(e) value$volplot_plot$labels$y)
        # KIT-333 (VAL-820): the height is -log10 of the raw p-value; the line stands at the largest raw p-value that the
        # deciding column calls significant (BH by default, Storey when asked), so it differs between the two
        expect_match(paste(deparse(yLabel(default)), collapse = ""), "italic(p)", fixed = TRUE)
        yLine <- function(value) {
            plot <- value$volplot_plot
            layer <- plot$layers[[which(vapply(plot$layers, function(l) inherits(l$geom, "GeomHline"), NA))[[1L]]]]
            layer$data$yintercept
        }
        table <- as.data.frame(default$contrasts_results_table)
        expect_equal(yLine(default), -log10(max(table$raw_pvalue[table$fdr_value_bh_adjustment < 0.05])))
        expect_equal(yLine(old), -log10(max(table$raw_pvalue[table$fdr_qvalue < 0.05])))
        expect_equal(default$volplot_plot$data$lqm, -log10(default$volplot_plot$data$raw_pvalue))
        stored <- kit325Da(kit325Object(route, list(deAnalysisParameters = list(da_significance_method = "storey"))))
        expect_identical(stored$da_significance_method, "storey")
        expect_identical(kit325Counted(stored), kit325Counted(old))
        expect_true(all(c("fdr_qvalue", "fdr_value_bh_adjustment") %in% names(default$contrasts_results_table)))
    })
}

test_that("KIT-325: DIA with limpa (dpcDE engine): BH decides by default; the Storey option reproduces the old calls", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("limma")
    mocked <- function(elist, design, plot = FALSE, block = NULL) limma::lmFit(elist$E, design)
    testthat::local_mocked_bindings(dpcDE = mocked, .package = "limpa")
    elist <- new("EList", list(E = kit325Matrix()))
    limpa_args <- list(limpa_dpc_quant_results = list(quantified_elist = elist))
    default <- kit325Da(kit325Object("DIA", limpa_args))
    expect_identical(default$da_significance_method, "bh")
    expect_identical(kit325Counted(default), kit325Up(default, "fdr_value_bh_adjustment"))
    old <- kit325Da(kit325Object("DIA", limpa_args), qvalue_column = "fdr_qvalue")
    expect_identical(kit325Counted(old), kit325Up(old, "fdr_qvalue"))
})

# ---- replay and the tables enrichment reads -------------------------------------------------------------------------

test_that("a record with no method replays as Storey; a record with a method replays with it", {
    expect_identical(daReplayMethod(NULL), "storey")
    expect_identical(daReplayMethod(NA_character_), "storey")
    expect_identical(daReplayMethod("bh"), "bh")
    expect_identical(daReplayMethod("storey"), "storey")
})

test_that("enrichment lists and the reference mapping follow the column that decided significance", {
    table <- data.frame(Protein.Ids = c("a", "b", "c"), log2FC = c(2, -2, 2), raw_pvalue = c(0.001, 0.002, 0.05),
        fdr_qvalue = c(0.01, 0.02, 0.2), fdr_value_bh_adjustment = c(0.04, 0.08, 0.3))
    expect_identical(daEnrichmentColumn(list(table)), "fdr_qvalue")
    expect_identical(daEnrichmentColumn(structure(list(table), significance_column = "fdr_value_bh_adjustment")),
        "fdr_value_bh_adjustment")
    expect_identical(referenceMappingChanged(table, 0.05, 0, 0), c(TRUE, TRUE, FALSE))
    expect_identical(referenceMappingChanged(table, 0.05, 0, 0, "fdr_value_bh_adjustment"), c(TRUE, FALSE, FALSE))
    expect_identical(enrichmentTestedRows(table, "fdr_value_bh_adjustment")$left_out, 0L)
})

reportTemplateFunctions <- function(path) {
    lines <- readLines(path, warn = FALSE)
    starts <- grep("^```\\{r", lines)
    ends <- grep("^```\\s*$", lines)
    env <- new.env(parent = asNamespace("MultiScholaR"))
    for (start in starts) {
        end <- ends[ends > start][1L]
        if (is.na(end) || end - start < 2L) next
        exprs <- tryCatch(parse(text = lines[(start + 1L):(end - 1L)], keep.source = FALSE), error = function(e) NULL)
        for (expr in exprs) {
            is_function <- is.call(expr) && identical(expr[[1L]], as.name("<-")) && is.name(expr[[2L]]) &&
                is.call(expr[[3L]]) && identical(expr[[3L]][[1L]], as.name("function"))
            if (is_function) eval(expr, env)
        }
    }
    env
}

test_that("the report sentences name the method that decided, rendered from the record fact", {
    templates <- Sys.glob(file.path(system.file("reports", package = "MultiScholaR"), "*", "*_report.rmd"))
    skip_if(length(templates) == 0L)
    templates <- templates[!grepl("transcriptomics|integration", templates)]
    skip_if(length(templates) == 0L)
    bh_numbers <- list(report_facts = list(fdr = data.frame(fdr_method = "BH_decides")))
    storey_numbers <- list(report_facts = list(fdr = data.frame(fdr_method = "storey")))
    for (path in templates) {
        env <- reportTemplateFunctions(path)
        label <- basename(path)
        expect_identical(env$ReportQNoun(bh_numbers), "adjusted p-value (Benjamini-Hochberg)", label = label)
        expect_identical(env$ReportQNoun(storey_numbers), "q-value", label = label)
        expect_identical(env$ReportQNoun(list()), "q-value", label = label)
        noun <- env$ReportQNoun(bh_numbers)
        sentence <- env$ReportSignificanceSentence(list(state = "zero"), 0.05, "features", noun)
        expect_false(grepl("q-value", sentence, fixed = TRUE), label = label)
        expect_match(sentence, "adjusted p-value (Benjamini-Hochberg)", fixed = TRUE, label = label)
        # the summary-table sentence takes the noun too (no live Storey wording where BH decided)
        if (!is.function(env$FormatDESummaryTable)) next
        table_path <- tempfile(fileext = ".tsv")
        if ("figure_present" %in% names(formals(env$FormatDESummaryTable))) {
            utils::write.table(data.frame(contrast = "A_vs_B", up_regulated = 0L, down_regulated = 0L, q_threshold = 0.05),
                table_path, sep = "\t", quote = FALSE, row.names = FALSE)
        } else {
            utils::write.table(data.frame(comparison = "A_vs_B", status = "Significant and Up", counts = 3L, q_threshold = 0.05),
                table_path, sep = "\t", quote = FALSE, row.names = FALSE)
        }
        text <- env$FormatDESummaryTable(table_path, q_noun = noun)
        expect_false(grepl("q-value", text, fixed = TRUE), label = label)
        expect_match(text, "adjusted p-value (Benjamini-Hochberg)", fixed = TRUE, label = label)
        unlink(table_path)
    }
})

test_that("KIT-325 F-03: the scripted wrapper's output carries the column outputDeAnalysisResults defaults to", {
    testthat::local_mocked_bindings(plotRle = function(...) ggplot2::ggplot(), plotPca = function(...) ggplot2::ggplot(),
        plotNumOfValuesNoLog = function(...) ggplot2::ggplot(), .package = "MultiScholaR")
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(protein_deAnalysisWrapperFunction(kit325Object("DIA"),
        contrasts_tbl = tibble::tibble(contrasts = "B_vs_A=groupB-groupA"), formula_string = "~ 0 + group",
        de_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, args_row_id = "Protein.Ids"))))
    # no recorded method on the scripted route's result: Storey's column, which its long table holds
    default_column <- daSignificanceColumn(daResultsSignificanceMethod(value))
    expect_identical(default_column, "fdr_qvalue")
    expect_true(default_column %in% names(value$de_proteins_long))
    # end to end: the paired output function runs on the wrapper's result (it stopped with "column not found" under a BH default)
    # A stand-in reads the two columns the real writer reads from the table, so a missing column still stops the run
    # without needing Glimma or pandoc (the writer itself is tested in test-kit332-glimma-gene-names.R).
    glimma_calls <- 0L
    testthat::local_mocked_bindings(getGlimmaVolcanoProteomics = function(volcano_plot_tab, fdr_column, log2fc_column, ...) {
        glimma_calls <<- glimma_calls + 1L
        dplyr::mutate(volcano_plot_tab, FDR = !!rlang::sym(fdr_column), logFC = !!rlang::sym(log2fc_column))
        invisible(NULL)
    }, .package = "MultiScholaR")
    root <- tempfile("kit325-scripted-pair-")
    dir.create(file.path(root, "de"), recursive = TRUE)
    dir.create(file.path(root, "pub"), recursive = TRUE)
    withr::defer(unlink(root, recursive = TRUE, force = TRUE))
    ids <- rownames(kit325Matrix())
    uniprot_tbl <- data.frame(Entry = ids, `Gene Names` = paste0("GENE_", ids), best_uniprot_acc = ids,
        check.names = FALSE, stringsAsFactors = FALSE)
    expect_no_error(suppressWarnings(suppressMessages(utils::capture.output(outputDeAnalysisResults(value,
        theObject = kit325Object("DIA"), uniprot_tbl = uniprot_tbl, de_output_dir = file.path(root, "de"),
        publication_graphs_dir = file.path(root, "pub"), file_prefix = "de_proteins", plots_format = "png",
        args_row_id = "Protein.Ids", de_q_val_thresh = 0.05)))))
    # the stand-in ran, so the column check above was reached (a skipped writer would pass without testing anything)
    expect_gt(glimma_calls, 0L)
    # the formals that resolve the column are NULL, so the entry points take it from the results
    for (fun in list(outputDeAnalysisResults, outputDaAnalysisResults, writeInteractiveVolcanoPlotProteomicsMain)) {
        expect_null(formals(fun)$fdr_column)
    }
})

test_that("KIT-325 F-04: the proteomics fallback notice is raised only when Storey decides", {
    manifest <- list(
        results = list(`A-B` = list(qvalue_warnings = list(`A-B` = TRUE))),
        contrasts = data.frame(contrasts = "A-B", friendly_names = "A_vs_B", stringsAsFactors = FALSE))
    notes <- 0L
    testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
        notes <<- notes + 1L
        invisible(NULL)
    }, .package = "shiny")
    warnDaQvalueFallback(manifest)
    expect_identical(notes, 1L)
    manifest$parameters <- list(significance_method = "bh")
    warnDaQvalueFallback(manifest)
    expect_identical(notes, 1L)
    manifest$parameters <- list(significance_method = "storey")
    warnDaQvalueFallback(manifest)
    expect_identical(notes, 2L)
    # the record keeps the fallback reason when Benjamini-Hochberg decided (F-12)
    kept <- workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list(TRUE)), "bh")
    expect_identical(kept$fdr_method, "BH_decides")
    expect_true(nzchar(kept$fdr_fallback_reason))
    expect_null(workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list()), "bh")$fdr_fallback_reason)
})
