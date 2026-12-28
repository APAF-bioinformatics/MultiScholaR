# The Import page on the shared page parts (action bar, result card, next line). Made-up data only.
library(testthat)

local({
    for (e in parse(testthat::test_path("test-ux-fix2-import-omics.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
    }
})

layoutImportCount <- function(html, pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))

test_that("each omic has one bar with one sentence for its import button, a file help and a result card", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        html <- as.character(mod_omic_import_ui("import", omicGuiConfig(omic)))
        id <- if (omic == "proteomics") "import-process_data" else "import-process_import"
        expect_identical(layoutImportCount(html, sprintf("id=\"%s\"", id)), 1L, info = omic)
        expect_identical(layoutImportCount(html, sprintf("data-omic-why=\"%s\"", id)), 1L, info = omic)
        expect_identical(layoutImportCount(html, "class=\"omic-bar\""), 1L, info = omic)
        expect_identical(layoutImportCount(html, "Which file do I need?"), 1L, info = omic)
        expect_match(html, "data-testid=\"omic-result-card\"", fixed = TRUE, info = omic)
    }
})

test_that("every state of the page gives a next line that names the page's own button", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        for (state in c("not_ready", "ready", "done", "refused")) {
            line <- omicNextStep(omic, NULL, list(page = "setup_import", state = state, button = "Process Imported Data",
                tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
                normalised = NA, no_samples = FALSE, comparisons = 0L, outdated = character()))
            expect_true(nzchar(line$text), info = paste(omic, state))
            if (state != "done") expect_match(line$text, "Process Imported Data", fixed = TRUE)
        }
    }
    expect_identical(omicImportPageState(FALSE, NULL, FALSE, "why"), "not_ready")
    expect_identical(omicImportPageState(FALSE, NULL, FALSE, NULL), "ready")
    expect_identical(omicImportPageState(FALSE, NULL, TRUE, NULL), "done")
    expect_identical(omicImportPageState(FALSE, "no", TRUE, NULL), "refused")
    expect_identical(omicImportPageState(TRUE, "no", TRUE, NULL), "running")
})

test_that("lipidomics: the bar, the card and the next line follow the import, and a later change is named", {
    skip_if_not(workflowOwnerCapable())
    dir <- uxfDir()
    good <- uxfWrite(uxfTable(), dir, "table.tsv")
    uxfServer("lipidomics", dir, function(session, output, workflow) {
        uxfColumns(session, "lipidomics")
        state <- function() shiny::isolate(workflow$page_states$setup_import$state)
        session$flushReact()
        expect_identical(state(), "not_ready")
        expect_match(output$process_import_why, "Process Imported Data is off. Choose a data file first.", fixed = TRUE)
        expect_match(uxfText(output$card_head), "No result yet", fixed = TRUE)

        uxfChoose(session, good)
        session$flushReact()
        expect_identical(state(), "ready")

        session$setInputs(process_import = 1)
        session$flushReact()
        expect_identical(state(), "done")
        expect_match(uxfText(output$card_head), "Import done: 4 lipids in 6 samples", fixed = TRUE)
        facts <- uxfText(output$card_facts)
        for (sample in uxfSamples) expect_match(facts, sample, fixed = TRUE)
        expect_match(facts, "Missing or zero values", fixed = TRUE)

        session$setInputs(sanitize_names = TRUE)
        session$flushReact()
        expect_identical(state(), "ready")
        expect_match(uxfText(output$bar_status), "Out of date", fixed = TRUE)
        expect_match(uxfText(output$card_head), "Out of date", fixed = TRUE)
    })
})

test_that("proteomics: the reasons name what is missing and a number box that cannot be used", {
    expect_null(protImportPsmCutoffProblem(0.01))
    expect_match(protImportPsmCutoffProblem(0), "above 0 and at most 1", fixed = TRUE)
    expect_match(protImportPsmCutoffProblem(NA_real_), "You entered: nothing.", fixed = TRUE)
    expect_identical(protImportFormatWords("diann"), "DIA-NN")
    withr::local_options(multischolar.test_mode = TRUE)
    workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
        processing_log = list(), data_tbl = NULL)
    shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
        experiment_paths = list(source_dir = withr::local_tempdir()), config = omicGuiConfig("proteomics")), {
        session$setInputs(format_override = "auto", taxon_id = -1, mixed_species_fasta = FALSE, dia_route = "DIA")
        session$flushReact()
        expect_match(output$process_data_why,
            "Process Imported Data is off. Choose the results file and the FASTA file first.", fixed = TRUE)
        expect_match(uxfText(output$taxon_note), "Taxonomy ID -1 is not an NCBI taxonomy number", fixed = TRUE)
        expect_match(uxfText(output$card_head), "No result yet", fixed = TRUE)
        expect_identical(shiny::isolate(workflow$page_states$setup_import$state), "not_ready")
    })
})
