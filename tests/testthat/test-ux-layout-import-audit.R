# The Import page after its independent audit (B1 to B3, N1 to N8). Made-up data only.
library(testthat)

local({
    for (e in parse(testthat::test_path("test-ux-fix2-import-omics.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
})

auditProteomics <- function(workflow, code) {
    withr::local_options(multischolar.test_mode = TRUE)
    shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
        experiment_paths = list(source_dir = withr::local_tempdir()), config = omicGuiConfig("proteomics")), {
        session$setInputs(format_override = "auto", taxon_id = 9606, mixed_species_fasta = FALSE, dia_route = "DIA")
        session$flushReact()
        code(session, output)
    })
}

auditBus <- function() {
    shiny::reactiveValues(tab_status = list(setup_import = "complete", design_matrix = "pending"),
        processing_log = list(setup_import = list(detected_format = "maxquant", data_type = "protein", n_rows = 4000,
            n_runs = 10, n_proteins = 400, search_file = "proteinGroups.txt")),
        data_tbl = data.frame(x = 1), data_format = "maxquant", data_type = "protein")
}

test_that("B1: the bar and card count what is left after keeping one organism, as the Data Summary does", {
    testthat::local_mocked_bindings(protImportSummaryLogAfterFilter = function(setupImportLog) {
        setupImportLog$n_proteins <- 200
        setupImportLog
    })
    auditProteomics(auditBus(), function(session, output) {
        expect_match(uxfText(output$card_head), "Import done: 200 protein groups in 10 samples", fixed = TRUE)
        expect_no_match(uxfText(output$bar_status), "400", fixed = TRUE)
    })
})

test_that("B2: Columns read names the file's own headings, and nothing where they are not known", {
    expect_identical(protImportFileColumns(c("Accession", "Abundance: F1: 126, Sample, WT", "Description"), "pd_tmt"),
        "Accession, the 'Abundance: ...' columns")
    maxquant <- c("Protein IDs", "Majority protein IDs", "Gene names", "Intensity A", "LFQ intensity A",
        "Potential contaminant", "Reverse")
    expect_identical(protImportFileColumns(maxquant, "maxquant",
        list(quantity_used = "lfq", flags_filtered = c("Potential.contaminant", "Reverse"))),
        "Majority protein IDs, Gene names, the 'LFQ intensity ...' columns, Potential contaminant, Reverse")
    expect_identical(protImportFileColumns(c("Protein ID", "WT_1 Intensity", "WT_1 MaxLFQ Intensity"), "fragpipe",
        list(quantity_used = "maxlfq")), "Protein ID, the '...MaxLFQ Intensity' columns")
    expect_identical(protImportFileColumns(c("Run", "Protein.Group", "Stripped.Sequence", "Precursor.Normalised",
        "Precursor.Quantity", "Q.Value"), "diann"),
        "Protein.Group, Stripped.Sequence, Run, Precursor.Quantity, Precursor.Normalised, Q.Value")
    expect_identical(protImportFileColumns(c("R.FileName", "PG.ProteinGroups", "PG.Quantity"), "spectronaut"),
        "PG.ProteinGroups, R.FileName, PG.Quantity")
    expect_null(protImportFileColumns(c("a", "b"), "maxquant", list(quantity_used = "lfq")))
    expect_null(protImportFileColumns(c("a", "b"), "pd_tmt"))
})

test_that("B3: a refusal ends when another file is chosen or the taxonomy number is corrected", {
    dir <- withr::local_tempdir()
    pick <- function(session, id, name, lines) {
        path <- file.path(dir, name)
        writeLines(lines, path)
        value <- data.frame(name = name, size = file.size(path), type = "text/plain", datapath = path)
        do.call(session$setInputs, stats::setNames(list(value), id))
        session$flushReact()
    }
    workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
        processing_log = list(), data_tbl = NULL)
    auditProteomics(workflow, function(session, output) {
        pick(session, "search_results_standard", "one.tsv", c("a\tb", "1\t2"))
        pick(session, "fasta_file_standard", "p.fasta", c(">sp|P1|A_HUMAN x OX=9606", "MK"))
        session$setInputs(process_data = 1)
        session$flushReact()
        expect_match(uxfText(output$card_head), "Not done", fixed = TRUE)
        pick(session, "search_results_standard", "two.tsv", c("c\td", "1\t2"))
        expect_no_match(uxfText(output$card_head), "Not done", fixed = TRUE)
        expect_no_match(uxfText(output$bar_status), "Not done", fixed = TRUE)

        session$setInputs(taxon_id = -1, process_data = 2)
        session$flushReact()
        expect_match(uxfText(output$card_head), "Not done", fixed = TRUE)
        session$setInputs(taxon_id = 9606)
        session$flushReact()
        expect_no_match(uxfText(output$card_head), "Not done", fixed = TRUE)
    })
})

test_that("N8: a project opened from a peptide checkpoint does not show the earlier import's facts or counts", {
    workflow <- auditBus()
    shiny::isolate(workflow$native_session_restored <- NULL)
    auditProteomics(workflow, function(session, output) {
        workflow$native_session_restored <- Sys.time()
        session$flushReact()
        expect_no_match(uxfText(output$card_head), "400", fixed = TRUE)
        expect_no_match(uxfText(output$card_facts), "Read from the file", fixed = TRUE)
    })
})

test_that("N1, N6: a red check turns the button off with its reason, and the bar does not repeat the counts", {
    skip_if_not(workflowOwnerCapable())
    dir <- uxfDir()
    table <- uxfTable(id = "GeneID")
    bad <- uxfWrite(table, dir, "fractional.tsv")
    table[uxfSamples] <- round(table[uxfSamples])
    good <- uxfWrite(table, dir, "counts.tsv")
    uxfServer("transcriptomics", dir, function(session, output, workflow) {
        uxfColumns(session, "transcriptomics", "GeneID")
        uxfChoose(session, bad)
        session$setInputs(gene_id_col = "GeneID")
        session$flushReact()
        expect_match(output$process_import_why, "Correct what 'Validation Failed' lists", fixed = TRUE)
        expect_identical(shiny::isolate(workflow$page_states$setup_import$state), "not_ready")
        uxfChoose(session, good)
        session$flushReact()
        session$setInputs(process_import = 1)
        session$flushReact()
        expect_identical(shiny::isolate(workflow$page_states$setup_import$state), "done")
        expect_no_match(uxfText(output$bar_status), "genes", fixed = TRUE)
        expect_match(uxfText(output$card_head), "Import done: 4 genes", fixed = TRUE)
    })
})

test_that("N2, N8: two tables are counted apart, and a changed setting takes the green box away", {
    skip_if_not(workflowOwnerCapable())
    dir <- uxfDir()
    first <- uxfWrite(uxfTable(), dir, "pos.tsv")
    second <- uxfWrite(uxfTable(), dir, "neg.tsv")
    uxfServer("lipidomics", dir, function(session, output, workflow) {
        uxfColumns(session, "lipidomics")
        uxfChoose(session, first)
        uxfChoose(session, second, "assay2")
        session$setInputs(assay2_name = "LCMS_Neg")
        session$flushReact()
        session$setInputs(process_import = 1)
        session$flushReact()
        expect_match(uxfText(output$card_head), "LCMS_Pos: 4 and LCMS_Neg: 4 lipids in 6 samples", fixed = TRUE)
        expect_match(uxfText(output$import_status), "next step", fixed = TRUE)
        session$setInputs(sanitize_names = TRUE)
        session$flushReact()
        expect_true(shiny::isolate(workflow$page_states$setup_import_changed))
        expect_no_match(uxfText(output$import_status), "next step", fixed = TRUE)
    })
})

test_that("N3: a sample missing from the second file is refused with both file names", {
    skip_if_not(workflowOwnerCapable())
    dir <- uxfDir()
    first <- uxfWrite(uxfTable(), dir, "pos.tsv")
    second <- uxfWrite(uxfTable(samples = uxfSamples[-1L]), dir, "second.tsv")
    uxfServer("lipidomics", dir, function(session, output, workflow) {
        uxfColumns(session, "lipidomics")
        uxfChoose(session, first)
        uxfChoose(session, second, "assay2")
        session$setInputs(assay2_name = "LCMS_Neg")
        session$flushReact()
        session$setInputs(process_import = 1)
        session$flushReact()
        expect_match(uxfText(output$card_head), "are in pos.tsv but not in second.tsv: KO_1", fixed = TRUE)
        expect_null(workflow$processing_log$setup_import)
    })
})

test_that("N7: the help explains Spectronaut's file, the counts table and the peptide checkpoint in plain words", {
    proteomics <- as.character(mod_omic_import_ui("import", omicGuiConfig("proteomics")))
    expect_match(proteomics, "Spectronaut: a report with the columns", fixed = TRUE)
    expect_match(proteomics, "A peptide checkpoint is a saved copy", fixed = TRUE)
    counts <- as.character(mod_omic_import_ui("import", omicGuiConfig("transcriptomics")))
    expect_match(counts, "not the separate output file of each sample", fixed = TRUE)
    lipids <- as.character(mod_omic_import_ui("import", omicGuiConfig("lipidomics")))
    expect_no_match(lipids, "cannot be read", fixed = TRUE)
})
