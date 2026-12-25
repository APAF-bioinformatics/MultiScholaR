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
    ux2Da(fx, "~ 0 + group + batch")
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

# Declared edit (export nit N3): the report is not made without its record, and the page says which file it is.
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
    expect_null(done)
    expect_identical(notes, paste0("The report was not made: the analysis record (analysis_record.json) was not ",
        "written in ", dirs$proteomics$source_dir, ". Check that the folder can be written and has free space, then ",
        "make the report again."))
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

test_that("a locked settings file stops the report before it is rendered", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    source <- file.path(dirs$proteomics$source_dir, "study_parameters.txt")
    writeLines("Study Parameters", source)
    Sys.chmod(source, "0444")
    withr::defer(Sys.chmod(source, "0644"))
    skip_if(file.access(source, 2L) == 0L, "this user can write a read-only file")
    rendered <- FALSE
    seen <- uxaReport(fixture, dirs, render = function() rendered <<- TRUE)
    expect_false(rendered)
    expect_true(paste0("The report was not made: the settings file study_parameters.txt in ",
        dirs$proteomics$source_dir, " could not be written. If it is open in another program, close it and make the ",
        "report again.") %in% seen$notes)
    expect_identical(readLines(source), "Study Parameters")
})

test_that("the refusal of an outdated Save names the enrichment analysis too", {
    expect_match(omicNormGuardTexts()$summary_save_stale, "differential analysis or the enrichment analysis", fixed = TRUE)
})

test_that("the settings file states the normalisation method and RUV-III k a step used, or no line", {
    write <- function(args, omic = "proteomics") {
        folder <- withr::local_tempdir()
        config <- list(globalParameters = list(workflow_type = "DIA"), normaliseBetweenSamples = list(method = "cyclicloess"),
            limpaProteinNormalisation = list(method = "none"),
            ruvIII_C_Varying = list(ruv_grouping_variable = "group", ruv_number_k = 5))
        utils::capture.output(suppressMessages(suppressWarnings(file <- createWorkflowArgsFromConfig(
            workflow_name = "w", source_dir_path = folder, omic_type = omic,
            workflow_data = list(config_list = utils::modifyList(config, args))))))
        readLines(file)
    }
    none <- write(list())
    expect_false(any(grepl("cyclicloess|Ruv Number k|ruv_number_k|limpaProteinNormalisation", none)))
    used <- write(list(normaliseBetweenSamplesFn = list(normalisation_method = "quantile"),
        ruvIII_C_VaryingFn = list(ruv_number_k = 2)))
    expect_false(any(grepl("cyclicloess", used)))
    expect_true("  Method: quantile" %in% used)
    expect_true("  Ruv Number k: 2" %in% used)
    expect_false(any(grepl("limpa", write(list(), "lipidomics"))))
})

test_that("the copy log does not call a figure that was never due a failure", {
    paths <- uxfPaths()
    paths$gene_qc_dir <- paths$feature_qc_dir
    copy <- copyToResultsSummary
    environment(copy) <- list2env(list(getProjectPaths = function(...) paths), parent = environment(copyToResultsSummary))
    log <- function(...) {
        failures <- NULL
        text <- utils::capture.output(suppressWarnings(suppressMessages(failures <- copy("transcriptomics", "uxa",
            data.frame(contrasts = "B-A"), data.frame(Sample_ID = "S1"), force = TRUE, ...))))
        list(lines = grep("^RUVIII Before and After .*(->|not made)", text, value = TRUE),
            failed = vapply(failures, function(failure) failure$display_name, ""))
    }
    due <- log()
    expect_true(all(grepl("FAIL", due$lines)))
    never <- log(not_made = "RUVIII Before and After")
    expect_length(never$lines, 2L)
    expect_false(any(grepl("FAIL", never$lines)))
    expect_false(any(startsWith(never$failed, "RUVIII Before and After")))
})

test_that("a Copy with no enrichment list and no file that was never due reaches the file copy", {
    for (omic in c("proteomics", "lipidomics", "metabolomics")) {
        config <- omicGuiConfig(omic)$summary
        config$copy$gate <- NULL
        uxfGlobalDirs()
        called <- FALSE
        out <- NULL
        utils::capture.output(suppressWarnings(suppressMessages(out <- copyWorkflowSummaryResults(config, list(),
            stats::setNames(list(uxfPaths()), omic), omic, "uxa", "d", argsSaved = TRUE,
            notify = function(...) NULL, copyFn = function(...) {
                called <<- TRUE
                list()
            }))))
        expect_true(called, info = omic)
        expect_null(out$error, info = omic)
    }
})

test_that("settings that cannot be made give a way out in plain words, not R's message", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    unlink(file.path(dirs$proteomics$source_dir, "study_parameters.txt"))
    notes <- character()
    done <- protNormCoreQuiet(withDIAStateScope(fixture$manager, function() workflowSummaryReportSettings(
        omicGuiConfig("proteomics")$summary, fixture$workflow, dirs$proteomics, "proteomics", "uxa", "d",
        createFn = function(...) stop("object 'x' not found"), recordFn = function(...) NULL,
        notify = function(message, ...) notes <<- c(notes, message))))
    expect_null(done)
    expect_identical(notes, paste("The report was not made: the current settings could not be written. Press",
        "'Save Workflow Arguments', then make the report again. If that fails too, the application log says why."))
})

test_that("a Copy whose held report settings cannot be put back still ends with the copy's own result", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    unlink(file.path(fixture$paths$source_dir, "study_parameters.txt"))
    dirs$proteomics$study_report_dir <- file.path(dirs$proteomics$results_summary_dir, "Study_report")
    published <- file.path(dirs$proteomics$study_report_dir, "study_parameters.txt")
    uxaReport(fixture, dirs)
    Sys.chmod(published, "0444")
    withr::defer(Sys.chmod(published, "0644"))
    skip_if(file.access(published, 2L) == 0L, "this user can write a read-only file")
    uxfGlobalDirs()
    if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
    result <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(result <- withDIAStateScope(fixture$manager, function()
        copyWorkflowSummaryResults(omicGuiConfig("proteomics")$summary, fixture$workflow, dirs, "proteomics", "uxa",
            "d", argsSaved = FALSE, notify = function(...) NULL)))))
    expect_false(grepl("cannot open", paste(result$error, collapse = ""), fixed = TRUE))
})

test_that("the limpa normalisation line is the protein QC step's method, not the Normalization tab's", {
    sections <- list(normaliseBetweenSamples = list(method = "cyclicloess"),
        limpaProteinNormalisation = list(method = "none"))
    for (pair in list(c(step = "none", tab = "quantile"), c(step = "quantile", tab = "none"))) {
        used <- studyParameterUsedValues(sections,
            list(normaliseBetweenSamplesFn = list(normalisation_method = pair[["tab"]])), pair[["step"]])
        expect_identical(used$limpaProteinNormalisation$method, pair[["step"]])
        expect_identical(used$normaliseBetweenSamples$method, pair[["tab"]])
    }
    expect_null(studyParameterUsedValues(sections,
        list(normaliseBetweenSamplesFn = list(normalisation_method = "quantile")))$limpaProteinNormalisation$method)
})

test_that("unrecorded replicate handling is said only for a design with technical replicates", {
    expect_match(reportTechRepUnrecordedText(c("a", "a", "b", "c")), "running the differential analysis again",
        fixed = TRUE)
    expect_identical(reportTechRepUnrecordedText(c("a", "b", "c")), "")
    expect_identical(reportTechRepUnrecordedText(NULL), "")
})
