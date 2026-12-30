# The Summary page, Copy, study_parameters.txt and the analysis page describe the run that was made.

# Copy for an owner of another omic, its guards passed and the run's comparisons given: what reaches the copy.
uxlCopy <- function(omic, design, run, failures = list(), env = parent.frame()) {
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        assertWorkflowSummaryDaCurrent = function(...) invisible(TRUE),
        assertWorkflowDaPublicationComplete = function(...) invisible(TRUE),
        assertWorkflowSummarySaveCurrent = function(...) invisible(TRUE),
        workflowEnrichmentCurrentFiles = function(...) NULL, workflowSummaryNotDue = function(...) character(),
        workflowDaComparisons = function(...) run, .package = "MultiScholaR", .env = env)
    root <- withr::local_tempdir(.local_envir = env)
    paths <- list(source_dir = root, results_summary_dir = file.path(root, "summary"))
    had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
    previous <- if (had) get("project_dirs", envir = .GlobalEnv)
    withr::defer(if (had) assign("project_dirs", previous, envir = .GlobalEnv) else
        suppressWarnings(rm("project_dirs", envir = .GlobalEnv)), envir = env)
    seen <- new.env()
    notes <- character()
    workflow <- list2env(list(state_manager = NULL, contrasts_tbl = design, design_matrix = data.frame(Run = "a")))
    result <- suppressMessages(copyWorkflowSummaryResults(list(copy = list(required = character(), inherits = TRUE)),
        workflow, stats::setNames(list(paths), omic), omic, "uxl", "d", TRUE,
        function(text, ...) notes <<- c(notes, text), copyFn = function(..., contrasts_tbl) {
            seen$contrasts <- contrasts_tbl
            if (is.null(contrasts_tbl)) list(list(type = "object", display_name = "Contrasts Table")) else list()
        }, catFn = function(...) NULL))
    list(contrasts = seen$contrasts, result = result, notes = paste(notes, collapse = " | "))
}

for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
    omic <- omic
    test_that(paste(omic, "Copy writes the run's comparisons, not the design's present ones"), {
        run <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
        design <- data.frame(contrasts = "groupA-groupB", friendly_names = "A_vs_B")
        copied <- uxlCopy(omic, design, run)
        expect_null(copied$result$error)
        expect_identical(as.character(copied$contrasts$contrasts), "groupB-groupA")
        # the same list, however the design holds it, stays the design's own table
        same <- uxlCopy(omic, cbind(run, extra = 1), run)
        expect_identical(names(same$contrasts), c("contrasts", "friendly_names", "extra"))
    })
    test_that(paste(omic, "Copy of a project without comparisons is not called incomplete"), {
        copied <- uxlCopy(omic, NULL, NULL)
        expect_null(copied$result$error)
        expect_no_match(copied$notes, "incomplete", fixed = TRUE)
    })
})

test_that("a worker's peptide accession cleanup leaves its record on the page", {
    # the two fixtures the declaration tests build this stage with
    for (call in parse(testthat::test_path("test-workflow-prot-declarations.R"))) {
        if (is.call(call) && identical(call[[1L]], as.name("<-")) &&
            as.character(call[[2L]])[[1L]] %in% c("proteinDeclarationFixtureManager", "rolledPeptideFixture")) {
            eval(call, environment())
        }
    }
    rolled <- rolledPeptideFixture()
    manager <- proteinDeclarationFixtureManager(rolled, withr::local_tempdir(), "precursor_rollup")
    withr::defer(closeDIAStateAdapter(manager))
    manager$setWorkflowType("DIA_LIMPA")
    workflow <- list2env(list(state_manager = manager, qc_params = list(peptide_qc = list())))
    value <- withDIAStateScope(manager, function() {
        log2 <- computeDIAReferencePeptideLog2Matrix(manager, getDIAStateReference(manager), list())
        setDIAStepProvenance(manager, "peptide_log2_matrix", "whole", character(), list(nonpositive_to_na = TRUE))
        finishDIAReferencePeptideStep(workflow, log2$checkpoint, log2$state_name, log2$description, log2$config, log2$section, NULL)
        computeDIAReferencePeptideAccessionCleanup(manager, getDIAStateReference(manager),
            list(delimiter = ";", aggregation_method = "mean"))
    })
    testthat::local_mocked_bindings(assertWorkflowController = function(...) invisible(TRUE), .package = "MultiScholaR")
    completed <- completeWorkflowAction(list(manager = manager, accepting = TRUE), "peptide_accession_cleanup", value,
        context = list(peptide_qc = list()))
    bus <- shiny::reactiveValues(qc_params = list())
    withDIAStateScope(manager, function()
        readManagedPeptideResult(manager, list(state_reference = completed$stateReference), bus))
    record <- shiny::isolate(bus$accession_cleanup_results)
    expect_identical(record, value$accession_cleanup_results)
    expect_false(is.null(record$had_full_metadata))
})

# study_parameters.txt of a window that ran an enrichment, for a record with and without an enrichment step.
uxlStudyParameters <- function(steps, env = parent.frame()) {
    testthat::local_mocked_bindings(usesDIAReferenceStates = function(...) TRUE,
        buildWorkflowAnalysisRecord = function(...) list(steps = steps, analyses = list()),
        # the fake owner has no saved data to ask: its enrichment is current where the record holds the step
        withDIAStateScope = function(manager, operation) operation(),
        diaEnrichmentProduct = function(manager) if (length(steps)) list(state = "enrichment_completed"),
        .package = "MultiScholaR", .env = env)
    root <- withr::local_tempdir(.local_envir = env)
    workflow <- list(state_manager = structure(list(), class = "DIAStateAdapter"),
        enrichment_ui_params = list(q_value_cutoff = 0.0123),
        enrichment_organism_filter = list(enabled = TRUE))
    suppressMessages(utils::capture.output(createWorkflowArgsFromConfig("uxl", source_dir_path = root,
        workflow_data = workflow, omic_type = "proteomics")))
    paste(readLines(file.path(root, "study_parameters.txt")), collapse = "\n")
}

test_that("study_parameters.txt holds enrichment settings only where the current analysis was enriched", {
    text <- uxlStudyParameters(list())
    expect_no_match(text, "Enrichment Analysis UI Parameters", fixed = TRUE)
    expect_no_match(text, "Organism Filtering", fixed = TRUE)
    text <- uxlStudyParameters(list(list(operation = "enrichment")))
    expect_match(text, "q_value_cutoff = 0.0123", fixed = TRUE)
    expect_match(text, "Organism Filtering", fixed = TRUE)
})

test_that("the analysis page says when its results are of an earlier list of comparisons", {
    run <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
    testthat::local_mocked_bindings(workflowDaComparisons = function(...) run, .package = "MultiScholaR")
    bus <- function(contrasts) list(contrasts_tbl = data.frame(contrasts = contrasts, friendly_names = contrasts))
    done <- list(analysis_complete = TRUE)
    expect_false(omicDaComparisonsChanged(done, bus("groupB-groupA")))
    expect_true(omicDaComparisonsChanged(done, bus("groupA-groupB")))
    expect_false(omicDaComparisonsChanged(list(analysis_complete = FALSE), bus("groupA-groupB")))
    expect_identical(omicDaNextRunContrasts("A_vs_B", TRUE), "For the next run:\nA_vs_B")
    expect_identical(omicDaCompleteStatus("Analysis Complete", FALSE, "Run DA Analysis"), "Analysis Complete")
    expect_match(omicDaCompleteStatus("Analysis Complete", TRUE, "Run DA Analysis"), "Press 'Run DA Analysis'", fixed = TRUE)
})

test_that("older files refused without a current analysis lead to the dialog, not to removing them by hand", {
    testthat::local_mocked_bindings(workflowLineUnknown = function(...) FALSE,
        workflowDaResultStatus = function(...) "none", workflowDaFilesUnmade = function(...) "/p/da_output/x.xlsx",
        usesWorkflowReferenceStates = function(...) TRUE, .package = "MultiScholaR")
    refused <- tryCatch(assertWorkflowSummaryDaCurrent(list(state_manager = NULL), "lipidomics", list(), files = TRUE),
        error = function(e) e)
    expect_match(conditionMessage(refused), "a dialog lists it", fixed = TRUE)
    expect_no_match(conditionMessage(refused), "remove this file", fixed = TRUE)
    expect_null(refused$unmade)
})

# G3-16: a copy that lacks a required table says which, and writes nothing.
for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
    omic <- omic
    test_that(paste(omic, "Copy without the required tables is refused before anything is written"), {
        base <- withr::local_tempdir()
        paths <- list(base_dir = base, source_dir = file.path(base, "scripts"),
            results_summary_dir = file.path(base, "results_summary"))
        for (folder in paths) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
        said <- character()
        out <- copyWorkflowSummaryResults(omicGuiConfig(omic)$summary, list(), stats::setNames(list(paths), omic), omic,
            "uxl", "d", argsSaved = FALSE, notify = function(message, type, duration) said <<- c(said, message),
            copyFn = function(...) stop("the copy must not run"))
        expected <- paste("Nothing was copied, because the comparisons and the design matrix are missing. To copy, save the",
            "design on the Design page, then press 'Copy to Publication Directory' again.")
        expect_identical(out$error, expected)
        expect_identical(said, paste("Copy error:", expected))
        expect_identical(list.files(base, recursive = TRUE), character())
    })
})

# G3-15: a repeated copy says where the earlier one went, with the number of files now there.
test_that("a repeated copy says that the earlier copy was kept", {
    base <- withr::local_tempdir()
    paths <- list(results_summary_dir = file.path(base, "results_summary", "lipidomics"))
    dir.create(file.path(paths$results_summary_dir, "Study_report"), recursive = TRUE)
    writeLines("x", file.path(paths$results_summary_dir, "Study_report", "a.tab"))
    expect_identical(workflowSummaryEarlierCopies(paths, "lipidomics", "uxl"), character())
    expect_null(omicSummaryCopiedAgainText(NULL, paths$results_summary_dir))
    backup <- file.path(base, "results_summary", "lipidomics_uxl_backup_20261228_180000")
    dir.create(backup)
    expect_identical(workflowSummaryEarlierCopies(paths, "lipidomics", "uxl"), backup)
    expect_identical(omicSummaryCopiedAgainText(backup, paths$results_summary_dir),
        paste0("Copied again: 1 file. The earlier copy is kept in ", backup, "."))
})

# G3-39: the report tells a list answered without terms from one with no protein to test; a failed one stops the run.
test_that("the g:Profiler lists without terms and without proteins are recorded and named", {
    results <- methods::new("EnrichmentResults", contrasts = tibble::tibble(), enrichment_data = list(
        "groupB-groupA" = list(up = list(result = data.frame(term_id = "GO:1")), down = NULL),
        "groupC-groupA" = list(up = NULL, down = NULL)))
    contrasts <- data.frame(contrasts = c("groupB-groupA", "groupC-groupA"), friendly_names = c("B_vs_A", "C_vs_A"))
    outcomes <- workflowEnrichmentListOutcomes(results, contrasts,
        not_tested = data.frame(comparison = "C_vs_A", direction = "up"),
        no_list = data.frame(comparison = "C_vs_A", direction = "down"))
    expect_identical(outcomes, list(enrichment_lists_without_terms = "B_vs_A: down",
        enrichment_lists_no_proteins = "C_vs_A: down"))
    text <- reportGprofilerListsText(outcomes)
    expect_match(text, "Answered with no significant term (or with none of its gene names recognised): B_vs_A (down-regulated).",
        fixed = TRUE)
    expect_match(text, "Not run, because no protein passed the cut-offs: C_vs_A (down-regulated).", fixed = TRUE)
    expect_match(reportGprofilerListsText(list()), "cannot be told apart", fixed = TRUE)
    # no list sent: nothing is said to have been answered
    none <- workflowEnrichmentListOutcomes(methods::new("EnrichmentResults", contrasts = tibble::tibble(),
        enrichment_data = list("groupB-groupA" = list(up = NULL, down = NULL))), contrasts[1L, ],
        no_list = data.frame(comparison = "B_vs_A", direction = c("up", "down")))
    expect_identical(none$enrichment_lists_without_terms, "no list sent")
    expect_identical(reportGprofilerListsText(none), paste("No list was sent to g:Profiler. Not run, because no protein",
        "passed the cut-offs: B_vs_A (up-regulated); B_vs_A (down-regulated)."))
    expect_identical(workflowSummaryMissingText("Study Parameters"), paste("Nothing was copied, because the saved",
        "settings (study_parameters.txt) are missing. To copy, press 'Save Workflow Arguments', then press",
        "'Copy to Publication Directory' again."))
    expect_match(workflowSummaryMissingText("Contrasts Table"), "the comparisons are missing", fixed = TRUE)
    expect_match(workflowSummaryMissingText("Design Matrix"), "the design matrix is missing", fixed = TRUE)
})

# Audit of e95b2e2c and cd663d15, on results made by the analysis itself: a run's own comparisons are no change, in the
# forms real runs keep them; an added, removed or edited one is; Copy keeps the design table's columns.
uxlRunComparisons <- function(manager, contrasts, tested = contrasts) {
    bus <- function(table) list(state_manager = manager, contrasts_tbl = table)
    changed <- function(table) omicDaComparisonsChanged(list(analysis_complete = TRUE), bus(table))
    expect_false(is.null(workflowDaComparisons(bus(contrasts))))
    expect_false(changed(contrasts))
    expect_identical(workflowAnalysedContrasts(contrasts, bus(contrasts)), tested)
    other <- contrasts[1L, , drop = FALSE]
    other$contrasts <- "groupZ-groupY"
    other$friendly_names <- "Z_vs_Y"
    if ("full_format" %in% names(contrasts)) other$full_format <- "Z_vs_Y=groupZ-groupY"
    added <- rbind(contrasts, other)
    for (table in list(added = added, edited = rbind(contrasts[-1L, , drop = FALSE], other))) {
        expect_true(changed(table))
        written <- workflowAnalysedContrasts(table, bus(table))
        expect_true(all(names(table) %in% names(written)))
        expect_false("Z_vs_Y" %in% written$friendly_names)
        expect_false(anyNA(written[, names(table)]))
    }
}

test_that("RNA: a run's comparisons are the design's; a changed list is reported and Copy keeps the columns", {
    skipWithoutTrxDeclReference()
    reference <- trxDeclReference("trx_edge_12")
    fixture <- trxDeclarationsOwner(withr::local_tempdir(), reference$dir)
    withr::defer(closeDIAStateAdapter(fixture$owner))
    owner <- fixture$owner
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) {
            owner$job <- NULL
            list(status = status)
        }, .package = "MultiScholaR")
    # the design table as the app holds it: the expression, the name and the "name=expression" entry
    entries <- fixture$workflow$contrasts_tbl
    fixture$workflow$contrasts_tbl <- data.frame(contrasts = sub("^[^=]*=", "", entries$contrasts),
        friendly_names = unname(entries$friendly_names), full_format = entries$contrasts, stringsAsFactors = FALSE)
    suppressWarnings(suppressMessages({
        runTrxReferenceExpressionFilter(owner, list())
        commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete")
        runTrxReferenceRuvs(owner, NULL, list(), design_parameters = trxRuvDesignParameters("none"))
        runTrxReferenceDaAnalysis(owner, getWorkflowStateReference(owner),
            list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 1),
            trxDaContrastEntries(fixture$workflow$contrasts_tbl))  # the entries the tab hands the run
    }))
    uxlRunComparisons(owner, fixture$workflow$contrasts_tbl)
})

test_that("lipidomics: a run's comparisons are the design's; a changed list is reported and Copy keeps the columns", {
    fixture <- lipidDeclarationsOwner(withr::local_tempdir())
    withr::defer(closeDIAStateAdapter(fixture$owner))
    utils::capture.output(suppressWarnings(suppressMessages(lipidDeclarationsJourney(fixture))))
    uxlRunComparisons(fixture$owner, fixture$workflow$contrasts_tbl)
})

test_that("metabolomics: a run's comparisons are the design's; a changed list is reported and Copy keeps the columns", {
    fixture <- metabDeclarationsOwner(withr::local_tempdir())
    withr::defer(closeDIAStateAdapter(fixture$owner))
    utils::capture.output(suppressWarnings(suppressMessages(metabDeclarationsJourney(fixture))))
    uxlRunComparisons(fixture$owner, fixture$workflow$contrasts_tbl)
})

# A proteomics DA of groups A, B and C, run by the analysis itself.
uxlProteomicsRun <- function(formula, env = parent.frame(), listed = TRUE) {
    root <- withr::local_tempdir(.local_envir = env)
    paths <- lapply(stats::setNames(nm = c("source_dir", "da_output_dir", "publication_graphs_dir")),
        function(name) file.path(root, name))
    for (folder in paths) dir.create(folder)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "uxl-project", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    manager$.context$experiment_paths <- paths
    ids <- paste0("P", 1:60)
    values <- withr::with_seed(1L, matrix(stats::rnorm(540L, 22, 0.3), 60L, dimnames = list(NULL, paste0("S", 1:9))))
    # group C is alone in its batch, so no comparison with C can be estimated beside the batch
    design <- data.frame(Run = paste0("S", 1:9), group = rep(c("A", "B", "C"), each = 3L),
        batch = c("b1", "b2", "b1", "b2", "b1", "b2", "b3", "b3", "b3"), stringsAsFactors = FALSE)
    object <- methods::new("ProteinQuantitativeData",
        protein_quant_table = data.frame(Protein.Ids = ids, values, check.names = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = ids, gene_names = paste0("GENE", seq_along(ids))),
        args = list(globalParameters = list(workflow_type = "DIA", use_limpa = FALSE),
            deAnalysisParameters = list(formula_string = formula)))
    setDIAStepProvenance(manager, "design_builder")
    manager$saveState("correlation_filtered", object, list(), "fixture")
    contrasts <- data.frame(contrasts = c("groupB-groupA", "groupC-groupA"), friendly_names = c("B_vs_A", "C_vs_A"),
        full_format = c("B_vs_A=groupB-groupA", "C_vs_A=groupC-groupA"), stringsAsFactors = FALSE)
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = if (listed) contrasts, tab_status = list(),
        config_list = list()))
    withDIAStateScope(manager, function() {
        data <- new.env(parent = emptyenv())
        data$current_s4_object <- getDIAStateReference(manager)
        data$contrasts_available <- c(contrasts$contrasts, if (!listed) "groupC-groupB")
        suppressWarnings(suppressMessages(runDIAReferenceDaAnalysis(list(formula_string = formula,
            da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), data, workflow, paths, contrasts = if (listed) contrasts,
            publish = FALSE)))
    })
    list(manager = manager, contrasts = contrasts)
}

test_that("proteomics: a run's comparisons are the design's; a changed list is reported and Copy keeps the columns", {
    run <- uxlProteomicsRun("~ 0 + group")
    uxlRunComparisons(run$manager, run$contrasts)
})

test_that("proteomics: a comparison the run could not estimate is no change; removing it from the design is one", {
    run <- uxlProteomicsRun("~ 0 + group + batch")
    expect_identical(workflowDaComparisons(list(state_manager = run$manager))$friendly_names, "B_vs_A")
    # the copied table: the tested comparison only, in the design's columns
    uxlRunComparisons(run$manager, run$contrasts, tested = run$contrasts[1L, , drop = FALSE])
    removed <- run$contrasts[1L, ]
    expect_true(omicDaComparisonsChanged(list(analysis_complete = TRUE),
        list(state_manager = run$manager, contrasts_tbl = removed)))
})

test_that("proteomics: a run without comparisons that left a pair out is not called one whose comparisons were removed", {
    localOldNoComparisonRun(c("groupB-groupA", "groupC-groupA", "groupC-groupB"), generated = FALSE)
    run <- uxlProteomicsRun("~ 0 + group + batch", listed = FALSE)
    analysed <- workflowDaComparisons(list(state_manager = run$manager))
    expect_null(analysed$chosen_by)
    expect_false(omicDaComparisonsChanged(list(analysis_complete = TRUE),
        list(state_manager = run$manager, contrasts_tbl = NULL)))
})

# An earlier version's run of a design without comparisons stores every pair and no mark: after its session is opened
# nothing was removed. "Removed" is said of a run made here with comparisons.
test_that("proteomics: a stored run without a mark is never said to have had its comparisons removed", {
    run <- uxlProteomicsRun("~ 0 + group")
    bus <- list(state_manager = run$manager, contrasts_tbl = NULL)
    done <- list(analysis_complete = TRUE)
    expect_false(omicDaComparisonsChanged(done, bus))
    testthat::local_mocked_bindings(noticeProtDaBeforeReason = function(...) NULL, .package = "MultiScholaR")
    workflow <- list2env(list(state_manager = run$manager, contrasts_tbl = run$contrasts, tab_status = list()))
    withDIAStateScope(run$manager, function() completeDIADaDisplay(new.env(), workflow, list()))
    expect_true(omicDaComparisonsChanged(done, bus))
    # another result than the one seen running
    run$manager$.context$listed_da_run <- list()
    expect_false(omicDaComparisonsChanged(done, bus))
})

# Audit of e95b2e2c: after a second run the heading goes, although analysis_complete stays TRUE.
test_that("the comparisons box is drawn again when a second run delivers its results", {
    state <- new.env()
    state$changed <- TRUE
    testthat::local_mocked_bindings(omicDaContrastsText = function(...) "WT_vs_KO",
        omicDaComparisonsChanged = function(...) state$changed, omicsDaSampleRoleNote = function(text, ...) text,
        registerDaRunRefusalReset = function(...) NULL, .package = "MultiScholaR")
    server <- function(input, output, session) {
        tab <- shiny::reactiveValues(analysis_complete = TRUE, da_results_list = list(run = 1L))
        registerOmicDaTextOutputs(output, list(), tab, list(model = list(editable = TRUE)), list(omic_type = "lipidomics"))
    }
    shiny::testServer(server, {
        expect_match(output$contrasts_display, "For the next run:", fixed = TRUE)
        state$changed <- FALSE
        tab$da_results_list <- list(run = 2L)
        session$flushReact()
        expect_no_match(output$contrasts_display, "For the next run:", fixed = TRUE)
    })
})
