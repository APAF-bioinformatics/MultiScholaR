# Second re-audit of the export repairs: the replicate fields of a differential analysis made again (A, B, A), the note on
# files an Open kept, the saved status after a change, the notice on the settings file, a second Copy after a report
# without a Save, and the protein counts of a session file that has none.
for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R")) for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
ux2k <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-kit243-summary-current-outputs.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, ux2k)
}

ux2Da <- function(fx, formula) {
    use <- list(formula_string = formula, da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
    fx$paths$da_output_dir <- fx$paths$da_output_dir %||% file.path(fx$root, "da")
    protNormCoreQuiet(withDIAStateScope(fx$manager, function() {
        data <- new.env(parent = emptyenv())
        data$current_s4_object <- getDIAStateReference(fx$manager)
        data$contrasts_available <- ux2k$k212ProtContrasts$contrasts
        runDIAReferenceDaAnalysis(use, data, fx$workflow, fx$paths, contrasts = ux2k$k212ProtContrasts, publish = FALSE)
    }))
}

# The project bound to its route by the import's own function; the technical pairs share an effect that `age` explains,
# so the replicate correlation of "~ 0 + group + age" differs from that of "~ 0 + group".
ux2Owner <- function(type, env) {
    real <- protNormCoreOwner
    environment(real) <- list2env(list(
        initializeDIANativeImport = function(w, p, s, format, method) initializeDIANativeImport(w, p, s,
            c(DIA = "diann", LFQ = "maxquant", TMT = "pd_tmt")[[type]], "iq"),
        makeWorkflowCheckpointProtein = function(recipe) {
            object <- makeWorkflowCheckpointProtein(recipe)
            design <- object@design_matrix
            unit <- match(design$tech_rep_group, unique(design$tech_rep_group))
            object@design_matrix$age <- c(31, 52, 40, 47, 35, 58)[unit]
            table <- object@protein_quant_table
            withr::with_seed(1, slope <- stats::rnorm(nrow(table), 0, 0.15))
            for (i in seq_len(nrow(design))) {
                run <- as.character(design$Run[i])
                table[[run]] <- table[[run]] + slope * (object@design_matrix$age[i] - 44)
            }
            object@protein_quant_table <- table
            object
        }), parent = environment(protNormCoreOwner))
    helper <- ux2k$k212Prot
    environment(helper) <- list2env(list(protNormCoreOwner = real), parent = ux2k)
    helper(env)
}

ux2Fields <- function(manifest) manifest$model[c("block_reason", "uses_duplicate_correlation", "consensus_correlation",
    "replicate_averaging", "group_id", "technical_replicate_id", "formula_used")]

for (type in c("DIA", "LFQ", "TMT")) local({
    type <- type
    test_that(paste("A, B, A keeps the replicate fields of A:", type), {
        testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
        fx <- ux2Owner(type, environment())
        first <- ux2Da(fx, "~ 0 + group")
        second <- ux2Da(fx, "~ 0 + group + age")
        again <- ux2Da(fx, "~ 0 + group")
        expect_false(is.null(first$model$consensus_correlation))
        expect_false(identical(first$model$consensus_correlation, second$model$consensus_correlation))
        expect_equal(ux2Fields(again), ux2Fields(first))
    })
})

test_that("A, B, A keeps the replicate fields of A: DIA with limpa", {
    skip_if_not_installed("limpa")
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    fx <- protNormW1LimpaOwner()
    fx$paths$da_output_dir <- file.path(fx$root, "da")
    dir.create(fx$paths$da_output_dir)
    fx$workflow <- list2env(as.list(fx$workflow))
    first <- ux2Da(fx, "~ 0 + group")
    ux2Da(fx, "~ group")
    expect_equal(ux2Fields(ux2Da(fx, "~ 0 + group")), ux2Fields(first))
})

test_that("an Open names as differing or not restored only files the session file holds", {
    words <- diaNativeKeptFilesText(NULL, "src", NULL, NULL)
    expect_null(words)
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    source <- fixture$paths$source_dir
    settings <- file.path(source, "study_parameters.txt")
    record <- file.path(source, "analysis_record.json")
    # a session file that holds neither of the two
    unlink(c(settings, record))
    uxaExport(fixture, norm)
    archive <- list.files(source, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    held <- file.path(withr::local_tempdir(), basename(archive))
    file.copy(archive, held)
    writeLines("My settings", settings)
    writeLines("{\"steps\": []}", record)
    view <- uxaOpen(fixture, held)
    expect_null(view$kept_files_note)
    expect_identical(readLines(settings), "My settings")
})

test_that("a change after a Save of this session is not said to be saved", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    source <- fixture$paths$source_dir
    withWorkflowStateScope(fixture$manager, function() writeWorkflowAnalysisRecord(fixture$manager,
        file.path(source, "analysis_record.json")))
    values <- list(workflow_args_saved = TRUE)
    expect_true(omicSummaryArgsSaved(values, fixture$workflow, list(source_dir = source)))
    uxaNormaliseWith(fixture, norm, "none")
    expect_false(omicSummaryArgsSaved(values, fixture$workflow, list(source_dir = source)))
})

test_that("a record that cannot be written does not say the settings file is locked", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    unlink(file.path(dirs$proteomics$source_dir, "study_parameters.txt"))
    notes <- character()
    done <- protNormCoreQuiet(withDIAStateScope(fixture$manager, function() workflowSummaryReportSettings(
        omicGuiConfig("proteomics")$summary, fixture$workflow, dirs$proteomics, "proteomics", "uxa", "d",
        createFn = function(...) NULL, recordFn = function(...) stop("record failed"),
        notify = function(message, ...) notes <<- c(notes, message))))
    done()
    expect_identical(notes, character())
})

test_that("a second Copy after a report without a Save keeps the report's settings", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    source <- file.path(fixture$paths$source_dir, "study_parameters.txt")
    unlink(source)
    dirs$proteomics$study_report_dir <- file.path(dirs$proteomics$results_summary_dir, "Study_report")
    published <- file.path(dirs$proteomics$study_report_dir, "study_parameters.txt")
    copy <- function() {
        uxfGlobalDirs()
        if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
        utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function()
            copyWorkflowSummaryResults(omicGuiConfig("proteomics")$summary, fixture$workflow, dirs, "proteomics", "uxa",
                "d", argsSaved = FALSE, notify = function(...) NULL)))))
        readLines(published, warn = FALSE)
    }
    # before any report: the placeholder, with the true reason
    expect_match(paste(copy(), collapse = " "), "'Save Workflow Arguments' was not pressed", fixed = TRUE)
    unlink(source)
    uxaReport(fixture, dirs)
    real <- readLines(published, warn = FALSE)
    expect_true(any(grepl("quantile", real)))
    expect_identical(copy(), real)
    expect_identical(copy(), real)
    # another analysis: the report's settings no longer belong to it
    uxaNormaliseWith(fixture, norm, "none")
    expect_false(identical(copy(), real))
})

test_that("a session file without protein counts does not keep the previous analysis's", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    fixture$workflow$protein_counts <- NULL
    uxaExport(fixture, norm)
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    workflow$protein_counts <- list(after_qc = 4321L)
    imported <- protNormCoreQuiet(openDIANativeSession(archive, fixture$paths$source_dir))
    protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, fixture$paths$source_dir, fixture$paths))
    withr::defer(closeDIAStateAdapter(workflow$state_manager))
    expect_null(workflow$protein_counts)
})
