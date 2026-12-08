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

test_that("the record names BH as deciding with no fallback, and Storey keeps the KIT-268 reading", {
    bh <- workflowRecordDaFdrMethod("DA-contrast-output", list(qvalue_warnings = list(a = TRUE)), "bh")
    expect_identical(bh$fdr_method, "BH_decides")
    expect_null(bh$fdr_fallback_reason)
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

test_that("the report sentences name the method that decided", {
    templates <- Sys.glob(file.path(system.file("reports", package = "MultiScholaR"), "*", "*_report.rmd"))
    skip_if(length(templates) == 0L)
    for (path in templates) {
        text <- paste(readLines(path, warn = FALSE), collapse = "\n")
        if (grepl("transcriptomics|integration", path)) next
        expect_false(grepl('with a q-value below "', text, fixed = TRUE), label = basename(path))
    }
})
