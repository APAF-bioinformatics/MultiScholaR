# UX review round two, lane undo, second part: what an Undo or a new file leaves on the later pages (G3-01, G1-07), the
# Undo button under the history and the refusals' names (G3-02), limpa's next step (G3-19), two untrue sentences, and the
# question before another project's saved folder.

test_that("G3-01, audit H3: the modules of the undone steps are told; nothing is removed or hidden in the browser", {
    testthat::local_mocked_bindings(runjs = function(code) stop("the browser's content was touched"), .package = "shinyjs")
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        keys <- vapply(omicGuiConfig(omic)$shell$tabs, `[[`, "", "status_key")
        bus <- shiny::reactiveValues()
        undone <- if (omic == "proteomics") "protein_replicate_filtered" else
            paste0(c(lipidomics = "lipid", metabolomics = "metab", transcriptomics = "trx")[[omic]], "_qc_complete")
        clearUndoneStepResults(bus, "head_state", undone, keys[-(1:3)])
        expect_identical(shiny::isolate(bus$analysis_undone)$steps, keys[-(1:3)])
    }
})

test_that("audit H3: an Undo keeps the run's start for Reset to judge; a new file drops it", {
    for (history in list(c("initial", "lipid_raw_data_s4"), "initial")) {
        normData <- shiny::reactiveValues(post_filter_obj = "start", post_norm_obj = "made", itsd_outcome = "Last run: 3")
        bus <- shiny::reactiveValues(state_manager = list())
        testthat::local_mocked_bindings(diaStateHistory = function(manager) history)
        restartOmicNormState(normData, bus, "lipidomics")
        expect_identical(shiny::isolate(normData$post_filter_obj), if (length(history) > 1L) "start")
        expect_null(shiny::isolate(normData$post_norm_obj))
        expect_null(shiny::isolate(normData$itsd_outcome))
    }
})

test_that("G3-01, G1-07: Summary and Enrichment hold nothing after a new file or an Undo, in every omic", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        captured <- list()
        testthat::local_mocked_bindings(onOmicAnalysisRestart = function(workflowData, clear, step = NULL) {
            captured[[length(captured) + 1L]] <<- list(clear = clear, step = step)
        })
        config <- omicGuiConfig(omic)$summary
        bus <- shiny::reactiveValues(tab_status = list(), state_manager = NULL)
        shiny::testServer(function(input, output, session) {
            runOmicSummaryServer(input, output, session, list(), omic, NULL, bus, config)
        }, {
            values <- environment(captured[[length(captured)]]$clear)$values
            values$workflow_args_saved <- values$files_copied <- values$report_generated <- TRUE
            values$report_path <- "old.docx"
            for (hook in captured) shiny::isolate(hook$clear())
            expect_false(shiny::isolate(values$workflow_args_saved))
            expect_false(shiny::isolate(values$files_copied))
            expect_false(shiny::isolate(values$report_generated))
            expect_null(shiny::isolate(values$report_path))
        })
        expect_true(all(vapply(captured, function(hook) identical(hook$step, "session_summary"), logical(1))))
    }
    tab <- omicEnrichTabState()
    ran <- shiny::reactiveVal(list(significance_rule = "qvalue"))
    shiny::isolate({
        tab$enrichment_results <- "old"
        tab$analysis_complete <- TRUE
        tab$enrichment_plots <- list(a = 1)
        restartOmicEnrichState(tab, ran)
        expect_null(tab$enrichment_results)
        expect_false(tab$analysis_complete)
        expect_identical(tab$enrichment_plots, list())
        expect_null(ran())
    })
})

test_that("G1-07: another project's saved folder is asked about before it replaces the open project's data", {
    root <- withr::local_tempdir()
    own <- file.path(root, "one", "scripts", "lipidomics")
    other <- file.path(root, "two", "scripts", "lipidomics")
    for (dir in c(own, other)) dir.create(dir, recursive = TRUE)
    for (dir in c(own, other)) writeLines("x", file.path(dir, "data_cln.tab"))
    bus <- shiny::reactiveValues(data_tbl = data.frame(x = 1), state_manager = NULL, design_matrix = NULL)
    paths <- list(source_dir = own)
    expect_true(omicDesignFolderIsForeign(bus, paths, other))
    expect_false(omicDesignFolderIsForeign(bus, paths, own))
    unlink(file.path(other, "data_cln.tab"))
    expect_false(omicDesignFolderIsForeign(bus, paths, other)) # a design file alone is applied to this project's data
    writeLines("x", file.path(other, "data_cln.tab"))
    expect_false(omicDesignFolderIsForeign(shiny::reactiveValues(data_tbl = NULL, state_manager = NULL,
        design_matrix = NULL), paths, other))
    shown <- NULL
    proceeded <- 0L
    handler <- NULL
    guard <- installForeignDesignGuard(list(), list(ns = function(id) id), bus, paths,
        observeEventFn = function(event, expr) handler <<- function() expr, showModal = function(ui) shown <<- as.character(ui),
        removeModal = function() NULL)
    guard(other, function() proceeded <<- proceeded + 1L)
    expect_identical(proceeded, 0L)
    expect_match(shown, other, fixed = TRUE)
    expect_match(shown, "Keep the current analysis", fixed = TRUE)
    handler()
    expect_identical(proceeded, 1L)
    guard(own, function() proceeded <<- proceeded + 1L)
    expect_identical(proceeded, 2L)
})

test_that("G1-07: a folder the other omics saved (assay_manifest.txt, no data_cln.tab) is asked about too", {
    root <- withr::local_tempdir()
    own <- file.path(root, "one", "scripts", "metabolomics")
    other <- file.path(root, "two", "scripts", "metabolomics")
    for (dir in c(own, other)) dir.create(dir, recursive = TRUE)
    for (file in c("assay_manifest.txt", "data_cln_LCMS_Pos.tab")) writeLines("LCMS_Pos", file.path(other, file))
    bus <- shiny::reactiveValues(data_tbl = data.frame(x = 1), state_manager = NULL, design_matrix = NULL)
    expect_true(omicDesignFolderIsForeign(bus, list(source_dir = own), other))
})

test_that("G3-02: the Finalize QC tab has the Undo button under its history", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        html <- as.character(mod_omic_qc_finalize_ui("x", omicGuiConfig(omic)))
        expect_match(html, "x-undo_last", fixed = TRUE)
        expect_true(regexpr("x-state_history", html, fixed = TRUE) < regexpr("x-undo_last", html, fixed = TRUE))
    }
})

test_that("G3-02: the normalisation refusals name the tab, the button and the step as the history shows it", {
    texts <- omicNormGuardTexts()
    for (text in texts[c("qc_revert", "run_revert")]) {
        expect_match(text, "Quality Control tab, then Finalize QC", fixed = TRUE)
        expect_match(text, "'Undo last step'", fixed = TRUE)
        expect_false(grepl("Revert until", text, fixed = TRUE))
    }
    expect_identical(omicNormStepName(NULL, "lipid_qc_complete"), "'Quality control finished'")
})

test_that("G3-19: DIA with limpa keeps the next step on the page", {
    norm <- list(normalization_complete = TRUE, correlation_filtering_complete = FALSE)
    bus <- list(state_manager = list(workflow_type = "DIA_LIMPA"))
    expect_identical(protNormNextStepText(bus, norm), "Next: open the 'Correlation Filtering' tab.")
    norm$correlation_filtering_complete <- TRUE
    testthat::local_mocked_bindings(protNormRuvPendingForDa = function(workflowData) TRUE)
    expect_match(protNormNextStepText(bus, norm), "Compute RUV-III Covariates", fixed = TRUE)
    testthat::local_mocked_bindings(protNormRuvPendingForDa = function(workflowData) FALSE)
    expect_identical(protNormNextStepText(bus, norm), "Next: open the Differential abundance tab.")
    bus$state_manager$workflow_type <- "DIA"
    expect_null(protNormNextStepText(bus, norm))
})

test_that("after an Undo or a redone Quality Control the refusals say what happened", {
    source <- list(class = "LipidomicsAssayData", no_data = "No lipidomics data loaded. Please load a filtered session first.")
    held <- function(history) list(state_manager = list(getHistory = function() history))
    expect_match(omicDaNoSourceText(held(c("initial", "lipid_raw_data_s4", "lipid_qc_complete")), source),
        "press 'Run Normalization Pipeline'", fixed = TRUE)
    expect_identical(omicDaNoSourceText(held("initial"), source), source$no_data)
    expect_identical(omicDaNoSourceText(list(state_manager = NULL), source), source$no_data)
})

# Audit H1/H2: projects of earlier versions whose normalised table was made from an undone table.
stale1224Owner <- function(envir = parent.frame()) {
    f <- protNormCoreOwner(envir = envir)
    f$old <- withDIAStateScope(f$manager, function() getDIAStateReference(f$manager))
    f$object <- f$original
    f
}

test_that("H2: a table normalised after every step was undone is never taken again", {
    f <- stale1224Owner()
    f$manager$state_history <- list("initial")
    f$manager$current_state <- "initial"
    withDIAStateScope(f$manager, function() f$manager$saveState("normalized", f$object, list(), "old version"))
    norm <- new.env()
    norm$normalization_input_reference <- f$old
    expect_error(withDIAStateScope(f$manager, function() diaNormalizationSource(f$manager, norm)),
        class = "prot_norm_no_qc_table")
    notice <- withDIAStateScope(f$manager, function() discardDIAStaleNormalisation(f$manager, f$old))
    expect_match(notice, "press 'Save Design'", fixed = TRUE)
    expect_identical(diaStateHistory(f$manager), "initial")
})

test_that("H1: a normalised table made from another table than the Quality Control tab's is set aside on loading", {
    f <- stale1224Owner()
    stricter <- f$object
    stricter@protein_quant_table <- utils::head(stricter@protein_quant_table, -3L)
    stricter@protein_id_table <- utils::head(stricter@protein_id_table, -3L)
    withDIAStateScope(f$manager, function() {
        f$manager$saveState("protein_replicate_filtered", stricter, list(), "stricter")
        f$manager$saveState("normalized", f$object, list(), "from the undone table")
    })
    current <- withDIAStateScope(f$manager, function() getDIAStateReference(f$manager, "protein_replicate_filtered"))
    withDIAStateScope(f$manager, function() {
        expect_false(diaNormalisationStale(f$manager, current))
        expect_false(diaNormalisationStale(f$manager, NULL))
        cat("DBG history", unlist(diaStateHistory(f$manager)), "| qc", diaQcTableState(f$manager), "\n")
        cat("DBG isref", isSavedWorkflowReference(f$old), isSavedWorkflowReference(current), f$old$entity_id == current$entity_id, "\n")
        utils::str(list(old = readDIALineageRecord(f$manager, f$old), current = readDIALineageRecord(f$manager, current),
            qc = readDIALineageRecord(f$manager, getDIAStateReference(f$manager, diaQcTableState(f$manager)))), max.level = 4)
        expect_null(discardDIAStaleNormalisation(f$manager, current))
        r <- readDIALineageRecord(f$manager, f$old)
        q <- readDIALineageRecord(f$manager, getDIAStateReference(f$manager, diaQcTableState(f$manager)))
        cat("DBG2", usesDIAReferenceStates(f$manager), "|", unlist(diaStateHistory(f$manager)), "| qc", diaQcTableState(f$manager), "| null", is.null(r), is.null(q),
            "| same", identical(r$components, q$components), "| stale", diaNormalisationStale(f$manager, f$old), diaNormalisedAnotherTable(f$manager, f$old), "\n")
        expect_match(discardDIAStaleNormalisation(f$manager, f$old), "Run Normalization & RUV", fixed = TRUE)
    })
    expect_identical(utils::tail(diaStateHistory(f$manager), 1L), "protein_replicate_filtered")
    expect_true(f$manager$.context$normalisation_undone)
})

test_that("H2: an adopted old session without Quality Control states is as it was", {
    f <- stale1224Owner()
    f$manager$state_history <- list("initial")
    f$manager$current_state <- "initial"
    withDIAStateScope(f$manager, function() f$manager$saveState("normalized", f$object, list(), "adopted"))
    f$manager$.context$snapshot$step_provenance$normalized$adopted <- TRUE
    expect_false(withDIAStateScope(f$manager, function() diaNormalisationStale(f$manager)))
})

test_that("G3-01: pressing Undo and confirming tells the later pages (the button, not the marking function)", {
    for (omic in c("lipid", "metab", "trx")) {
        history <- c("initial", paste0(omic, "_raw_data_s4"), paste0(omic, "_qc_complete"))
        manager <- new.env()
        manager$getHistory <- function() as.list(history)
        testthat::local_mocked_bindings(selectWorkflowStateReference = function(manager, state_name)
            history <<- history[seq_len(match(state_name, history))])
        config <- omicGuiConfig(c(lipid = "lipidomics", metab = "metabolomics", trx = "transcriptomics")[[omic]])
        keys <- vapply(config$shell$tabs, `[[`, "", "status_key")
        bus <- shiny::reactiveValues(state_manager = manager,
            tab_status = stats::setNames(as.list(rep("complete", length(keys))), keys))
        shiny::testServer(function(input, output, session) {
            registerOmicQcRevertObserver(input, output, "undo_last", bus, "finalize_results", function() NULL,
                "Undid the last quality-control step to", "Undo last step")
        }, {
            session$setInputs(undo_last = 1L)
            expect_length(history, 3L) # asked first
            session$setInputs(undo_last_confirm = 1L)
            expect_length(history, 2L)
            expect_identical(shiny::isolate(bus$analysis_undone)$count, 1L, info = omic)
            expect_identical(shiny::isolate(bus$tab_status)$session_summary, "disabled", info = omic)
        })
    }
})

test_that("audit low: the step before the last one is named after the saved design, and the empty state in plain words", {
    fake <- list(getHistory = function() list("initial", "protein_s4_initial", "protein_accession_cleaned"))
    expect_match(qcUndoConfirmText(fake), "how it was when you saved the design", fixed = TRUE)
    expect_identical(qcUndoDoneText("protein_s4_initial"), "Undone. The table is back to how it was when you saved the design.")
    fixture <- protNormCoreOwner()
    fixture$manager$state_history <- list("initial")
    fixture$manager$current_state <- "initial"
    expect_error(withDIAStateScope(fixture$manager, function() readDIAStateMetadata(fixture$manager)), "there is no table yet")
})

test_that("G3-01, G1-07: a QC sub-tab drops its figures' values and texts; the tab whose Undo was pressed keeps its text", {
    bus <- shiny::reactiveValues()
    server <- function(id) shiny::moduleServer(id, function(input, output, session) {
        value <- shiny::reactiveVal("drawn")
        output$said <- shiny::renderText("result of the step")
        dropOmicQcOnRestart(bus, output, "intensity", list(value), "said")
    })
    for (case in c("restart", "undone", "pressed", "other")) {
        shiny::testServer(server, {
            session$flushReact()
            value("drawn")
            if (case == "restart") bus$analysis_restart <- 1L else
                bus$analysis_undone <- list(count = 1L, pressed = if (case == "pressed") session$ns(""),
                    qc = if (case == "other") "filter" else "intensity")
            session$flushReact()
            expect_identical(value(), if (case == "other") "drawn", info = case)
            if (case %in% c("restart", "undone")) expect_identical(output$said, "", info = case) else
                expect_identical(output$said, "result of the step", info = case)
        })
        shiny::isolate({ bus$analysis_restart <- NULL; bus$analysis_undone <- NULL })
    }
})

test_that("G3-01: every Quality Control state that can be undone names a sub-tab that drops what it drew", {
    servers <- c(mget(grep("^mod_prot_qc_(peptide|protein)_[a-z_2]+_server$", ls(asNamespace("MultiScholaR")), value = TRUE),
        envir = asNamespace("MultiScholaR")), mget(c("registerOmicQcIntensity", "registerOmicQcDuplicates",
        "registerOmicQcFinalize", "registerOmicQcSamples", "mod_trx_qc_filter_server", "mod_trx_qc_compare_server"),
        envir = asNamespace("MultiScholaR")))
    calls <- unlist(lapply(servers, function(f) regmatches(paste(deparse(body(f)), collapse = " "),
        gregexpr("dropOmicQcOnRestart\\([a-zA-Z_]+, +output, +\"[^\"]+\"", paste(deparse(body(f)), collapse = " ")))[[1L]]))
    named <- sub(".*\"([^\"]+)\"$", "\\1", calls)
    peptide <- c("qvalue_filtered", "protein_peptide_filtered", "precursor_rollup", "intensity_filtered", "sample_filtered",
        "replicate_filtered", "imputed", "log2_matrix", "peptide_accession_cleaned", "protein_s4_created",
        "protein_accession_cleaned", "protein_intensity_filtered", "duplicates_removed", "protein_replicate_filtered",
        "protein_dpc_quant", "protein_normalised", "peptide_count_filtered")
    states <- c(as.vector(outer(c("lipid", "metab", "trx"), c("intensity_filtered", "duplicates_resolved", "samples_removed",
        "qc_complete"), paste, sep = "_")), "trx_expression_filtered")
    expect_setequal(setdiff(c(omicQcStateTabs(peptide, "proteomics"), omicQcStateTabs(states)), named), character())
})
