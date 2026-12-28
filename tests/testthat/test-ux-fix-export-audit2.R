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

# Declared edit (check of the export nits, F1): a record that cannot be made no longer stops the report.
uxa2Settings <- function(source_dir_path, ...) {
    path <- file.path(source_dir_path, "study_parameters.txt")
    writeLines("Study Parameters", path)
    path
}

test_that("a record that cannot be made does not stop the report, in any omic", {
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        workflowSummaryFinalState = function(...) list(), workflowSummaryRecords = function(...) TRUE,
        workflowSummaryNoteReportSettings = function(...) NULL)
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        root <- withr::local_tempdir()
        paths <- list(source_dir = file.path(root, "scripts"), study_report_dir = file.path(root, "report"))
        for (path in paths) dir.create(path)
        notes <- character()
        done <- workflowSummaryReportSettings(list(), list(state_manager = NULL), paths, omic, "uxa", "d",
            createFn = uxa2Settings, recordFn = function(manager, path) {
                writeLines("{", path)
                stop("subscript out of bounds")
            }, notify = function(message, ...) notes <<- c(notes, message))
        expect_true(is.function(done), info = omic)
        expect_true(isTRUE(attr(done, "noRecord")), info = omic)
        expect_identical(notes, character(), info = omic)
        expect_false(file.exists(file.path(paths$source_dir, "analysis_record.json")), info = omic)
        expect_true(file.exists(file.path(paths$source_dir, ".report_without_record")), info = omic)
        expect_true(file.exists(file.path(paths$study_report_dir, "study_parameters.txt")), info = omic)
        done()
        expect_identical(list.files(paths$source_dir, all.files = TRUE, no.. = TRUE), character(), info = omic)
    }
})

test_that("Report gives a report when the record cannot be made: without Save, after Save and after Copy", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    dirs$proteomics$study_report_dir <- file.path(dirs$proteomics$results_summary_dir, "Study_report")
    template <- file.path(dirs$proteomics$base_dir, "scripts", "proteomics", "my_report.rmd")
    dir.create(dirname(template), recursive = TRUE, showWarnings = FALSE)
    writeLines(c("---", "output: word_document", "---", "", "Body of the report."), template)
    config <- omicGuiConfig("proteomics")$summary
    config$report$template <- function(...) "my_report.rmd"
    testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) stop("subscript out of bounds"))
    report <- function() {
        uxfGlobalDirs()
        notes <- character()
        made <- NULL
        utils::capture.output(suppressWarnings(suppressMessages(made <- withDIAStateScope(fixture$manager, function()
            renderWorkflowSummaryReport(config, fixture$workflow, dirs, "proteomics", "uxa",
                notify = function(message, ...) notes <<- c(notes, message), progress = function(...) NULL,
                renderFn = function(...) rmarkdown::render(template, output_file = "made.docx", quiet = TRUE),
                exportRecordFn = function(...) stop("not to be called"))))))
        list(path = made$path, notes = notes)
    }
    first_lines <- function(path) {
        folder <- withr::local_tempdir()
        utils::unzip(path, "word/document.xml", exdir = folder)
        xml <- paste(readLines(file.path(folder, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
        gsub("<[^>]+>", "", gsub("</w:p>", "\n", sub("^.*<w:body>", "", xml), fixed = TRUE))
    }
    saved <- function() protNormCoreQuiet(withDIAStateScope(fixture$manager, function() saveWorkflowSummaryParameters(
        omicGuiConfig("proteomics")$summary, fixture$workflow, dirs, "proteomics", "uxa", "d",
        notify = function(...) NULL, done = function(saved) NULL, failed = function(error) NULL)))
    copied <- function() {
        if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
        uxfGlobalDirs()
        utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function()
            copyWorkflowSummaryResults(omicGuiConfig("proteomics")$summary, fixture$workflow, dirs, "proteomics", "uxa",
                "d", argsSaved = FALSE, notify = function(...) NULL)))))
    }
    for (before in list("nothing" = function() NULL, "save" = saved, "copy" = copied)) {
        before()
        got <- report()
        expect_false(is.null(got$path))
        expect_true(workflowSummaryNoRecordText() %in% got$notes)
        expect_match(strsplit(first_lines(got$path), "\n")[[1L]][[1L]], workflowSummaryNoRecordText(), fixed = TRUE)
    }
})

test_that("the folder is named only when a test write in it fails", {
    folder <- withr::local_tempdir()
    expect_true(workflowSummaryFolderWritable(folder))
    expect_identical(list.files(folder, all.files = TRUE, no.. = TRUE), character())
    Sys.chmod(folder, "0555")
    withr::defer(Sys.chmod(folder, "0755"))
    skip_if(file.access(folder, 2L) == 0L, "this user can write a read-only folder")
    expect_false(workflowSummaryFolderWritable(folder))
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
        paths <- uxfPaths()
        # G3-16: the files a lipid or metabolite copy requires are there
        for (name in c("design_matrix.tab", "contrasts_tbl.tab", "study_parameters.txt")) writeLines("a",
            file.path(paths$source_dir, name))
        utils::capture.output(suppressWarnings(suppressMessages(out <- copyWorkflowSummaryResults(config, list(),
            stats::setNames(list(paths), omic), omic, "uxa", "d", argsSaved = TRUE,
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
    expect_identical(notes, paste("The report was not made: the current settings could not be written.",
        workflowSummaryFailureHint()))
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
    expect_identical(reportTechRepUnrecordedText(c("a", "a", "b", "c")),
        " How technical replicates were modelled was not recorded for these results.")
    expect_identical(reportTechRepUnrecordedText(c("a", "b", "c")), "")
    expect_identical(reportTechRepUnrecordedText(NULL), "")
})

# A report made without the record, when the folder cannot take the marker the templates read.
test_that("in a read-only folder the templates are still told that the record is missing", {
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        workflowSummaryFinalState = function(...) list(), workflowSummaryRecords = function(...) TRUE,
        workflowSummaryNoteReportSettings = function(...) NULL)
    root <- withr::local_tempdir()
    paths <- list(source_dir = file.path(root, "scripts"), results_summary_dir = file.path(root, "report"))
    for (path in paths) dir.create(path)
    writeLines("Study Parameters", file.path(paths$source_dir, "study_parameters.txt"))
    Sys.chmod(paths$source_dir, "0555")
    withr::defer(Sys.chmod(paths$source_dir, "0755"))
    skip_if(file.access(paths$source_dir, 2L) == 0L, "this user can write a read-only folder")
    done <- workflowSummaryReportSettings(list(), list(state_manager = NULL), paths, "proteomics", "uxa", "d",
        createFn = function(source_dir_path, ...) file.path(source_dir_path, "study_parameters.txt"),
        recordFn = function(manager, path) stop("subscript out of bounds"))
    expect_true(isTRUE(attr(done, "noRecord")))
    told <- NA
    workflowSummaryRenderReport(list(), list(), paths, "proteomics", "uxa", "made.rmd", NULL, function(...) NULL,
        function(...) NULL, renderFn = function(...) { told <<- reportMadeWithoutRecord(paths$source_dir); NULL },
        exportRecordFn = function(...) NULL, noRecord = TRUE)
    expect_true(told)
    expect_false(reportMadeWithoutRecord(paths$source_dir))
    done()
})

test_that("the report keeps its content when the notice line cannot be written into it", {
    folder <- withr::local_tempdir()
    source <- file.path(folder, "made.Rmd")
    writeLines(c("---", "output: word_document", "---", "", "Body of the report."), source)
    skip_if_not(rmarkdown::pandoc_available())
    path <- rmarkdown::render(source, quiet = TRUE)
    before <- unname(tools::md5sum(path))
    testthat::local_mocked_bindings(zip = function(zipfile, ...) {
        writeLines("part", zipfile)
        stop("disk full")
    }, .package = "zip")
    expect_error(workflowSummaryAddReportNote(path, "A line."), "disk full")
    expect_identical(unname(tools::md5sum(path)), before)
    expect_identical(sort(list.files(folder, all.files = TRUE, no.. = TRUE)), sort(c("made.Rmd", basename(path))))
})

test_that("Report says when the published copy of the settings could not be replaced", {
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        workflowSummaryFinalState = function(...) list(), workflowSummaryRecords = function(...) FALSE,
        workflowSummaryNoteReportSettings = function(...) NULL)
    root <- withr::local_tempdir()
    paths <- list(source_dir = file.path(root, "scripts"), study_report_dir = file.path(root, "report"))
    for (path in paths) dir.create(path)
    published <- file.path(paths$study_report_dir, "study_parameters.txt")
    writeLines("earlier settings", published)
    Sys.chmod(published, "0444")
    withr::defer(Sys.chmod(published, "0644"))
    skip_if(file.access(published, 2L) == 0L, "this user can write a read-only file")
    notes <- character()
    done <- workflowSummaryReportSettings(list(), list(state_manager = NULL), paths, "proteomics", "uxa", "d",
        createFn = uxa2Settings, notify = function(message, ...) notes <<- c(notes, message))
    expect_true(is.function(done))
    expect_match(notes, "still holds earlier settings", all = FALSE)
    expect_match(notes, paths$study_report_dir, fixed = TRUE, all = FALSE)
    done()
})

test_that("a marker left by a report during which R stopped is removed when a saved record is there", {
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE)
    source <- withr::local_tempdir()
    file.create(file.path(source, c(".report_without_record", "analysis_record.json")))
    workflowSummaryReportSettings(list(), list(state_manager = NULL), list(source_dir = source), "proteomics", "uxa", "d")
    expect_identical(list.files(source, all.files = TRUE, no.. = TRUE), "analysis_record.json")
    expect_false(reportMadeWithoutRecord(source))
})

test_that("a report whose scripts folder cannot be written to says so and names the folder", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    scripts <- file.path(dirs$proteomics$base_dir, "scripts", "proteomics")
    dir.create(scripts, recursive = TRUE, showWarnings = FALSE)
    writeLines(c("---", "output: word_document", "---", "", "Body."), file.path(scripts, "my_report.rmd"))
    config <- omicGuiConfig("proteomics")$summary
    config$report$template <- function(...) "my_report.rmd"
    Sys.chmod(scripts, "0555")
    withr::defer(Sys.chmod(scripts, "0755"))
    skip_if(file.access(scripts, 2L) == 0L, "this user can write a read-only folder")
    uxfGlobalDirs()
    notes <- character()
    made <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(made <- withDIAStateScope(fixture$manager, function()
        renderWorkflowSummaryReport(config, fixture$workflow, dirs, "proteomics", "uxa",
            notify = function(message, ...) notes <<- c(notes, message), progress = function(...) NULL,
            renderFn = function(...) stop("not to be called"), exportRecordFn = function(...) NULL)))))
    expect_null(made$path)
    expect_identical(notes, paste0("The report was not made: the folder ", scripts,
        " cannot be written to. Give your account write access to it, then press 'Generate Report' again."))
})
