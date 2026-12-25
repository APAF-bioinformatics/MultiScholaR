# Sixth check's probes (audit branches only; never merged). Lines starting AU9 are the evidence.
for (e in parse(testthat::test_path("test-audit-export8-probes.R"))[1:5]) eval(e, environment())
au9 <- function(...) cat("AU9", ..., "\n")
try9 <- function(label, code) tryCatch(code, error = function(e) au9(label, "PROBE ERROR", words(conditionMessage(e))))
top9 <- function(path) {
    if (is.null(path)) return("no report")
    if (!length(path) || !file.exists(path)) return("no file")
    out <- tempfile(fileext = ".txt")
    rmarkdown::pandoc_convert(normalizePath(path), to = "plain", output = out, options = "--wrap=none")
    read <- if (requireNamespace("officer", quietly = TRUE)) tryCatch({ officer::docx_summary(officer::read_docx(path)); "officer reads it" }, error = function(e) "officer CANNOT read it") else "no officer"
    lines <- readLines(out, warn = FALSE); paste(read, "|", paste(lines[nzchar(lines)][1:2], collapse = " // "))
}
report9 <- function(manager, workflow, dirs, omic, label, bundle = function(...) NULL) {
    template <- file.path(dirs[[omic]]$base_dir, "scripts", omic, "my_report.rmd")
    dir.create(dirname(template), recursive = TRUE, showWarnings = FALSE)
    if (!file.exists(template)) writeLines(c("---", "title: Title & more", "output: word_document", "---", "", "Body of the report."), template)
    config <- omicGuiConfig(omic)$summary; config$report$template <- function(...) "my_report.rmd"
    notes <- character(); made <- NULL; marker <- NA
    uxfGlobalDirs()
    utils::capture.output(suppressWarnings(suppressMessages(made <- withWorkflowStateScope(manager, function() renderWorkflowSummaryReport(config, workflow, dirs, omic, "au9",
        notify = function(message, ...) notes <<- c(notes, message), progress = function(...) NULL,
        renderFn = function(...) { marker <<- file.exists(file.path(dirs[[omic]]$source_dir, ".report_without_record"))
            rmarkdown::render(template, output_file = "made.docx", output_dir = withr::local_tempdir(.local_envir = globalenv()), intermediates_dir = tempdir(), quiet = TRUE) },
        exportRecordFn = bundle)))))
    au9(label, "| marker while rendering:", marker, "| page:", words(notes), "| top:", try9(label, top9(made$path)),
        "| left in source:", paste(list.files(dirs[[omic]]$source_dir, all.files = TRUE, pattern = "without_record|write-test|analysis_record"), collapse = ","))
}
test_that("AU9-1 proteomics", {
    for (kind in c("control", "error")) {
        x <- ready8(environment()); go <- function(label, ...) report9(x$fixture$manager, x$fixture$workflow, x$dirs, "proteomics", paste("proteomics", kind, label), ...)
        run <- function() {
            go("alone"); save2(x$fixture, x$dirs, "s"); go("after Save"); copy2(x$fixture, x$dirs, "c", saved = TRUE); go("after Copy")
        }
        if (kind == "control") run() else {
            copy2(x$fixture, x$dirs, "c")
            go("first, record fine, real bundle", bundle = exportWorkflowAnalysisRecordBundle)
            pub <- x$dirs$proteomics$study_report_dir
            au9("published before:", paste(list.files(pub), collapse = ","))
            testthat::with_mocked_bindings(run(), buildWorkflowAnalysisRecord = function(...) stop("subscript out of bounds"), .package = "MultiScholaR")
            au9("published after:", paste(list.files(pub), collapse = ","))
        }
    }
    succeed()
})
test_that("AU9-2 lipidomics and metabolomics, real owners", {
    seen <- k$k194Notes()
    for (class in c("lipid", "metab")) for (kind in c("control", "error")) try9(paste(class, kind), {
        omic <- k$k194Omic(class); root <- withr::local_tempdir()
        fx <- k$k207Normalised(root, class, k$k194Input(method = "quantile"), da = FALSE)$fx
        fx$workflow$config_list <- fx$workflow$config_list %||% ini7()
        dirs <- k$k207Dirs(withr::local_tempdir(), omic)
        dirs[[omic]]$results_summary_dir <- file.path(dirs[[omic]]$base_dir, "results_summary", omic)
        dirs[[omic]]$study_report_dir <- file.path(dirs[[omic]]$results_summary_dir, "Study_report"); dir.create(dirs[[omic]]$study_report_dir, recursive = TRUE)
        m <- k$k194Owner(fx)
        run <- function() {
            report9(m, fx$workflow, dirs, omic, paste(omic, kind, "alone"))
            s <- k$k207Save(fx$workflow, omic, dirs); au9(omic, kind, "Save said:", words(s$notes))
            report9(m, fx$workflow, dirs, omic, paste(omic, kind, "after Save"))
            n <- character(); uxfGlobalDirs()
            utils::capture.output(suppressWarnings(suppressMessages(copyWorkflowSummaryResults(omicGuiConfig(omic)$summary, fx$workflow, dirs, omic, "au9", "d", argsSaved = TRUE, notify = function(message, ...) n <<- c(n, message)))))
            au9(omic, kind, "Copy said:", words(n))
            report9(m, fx$workflow, dirs, omic, paste(omic, kind, "after Copy"))
        }
        if (kind == "control") run() else testthat::with_mocked_bindings(run(), buildWorkflowAnalysisRecord = function(...) stop("subscript out of bounds"), .package = "MultiScholaR")
    })
    succeed()
})
test_that("AU9-3 folder read-only, settings failure, installed app's hint", {
    x <- ready8(environment()); src <- x$dirs$proteomics$source_dir
    writeLines("Study Parameters", file.path(src, "study_parameters.txt")); Sys.chmod(src, "0555")
    try9("read-only", report9(x$fixture$manager, x$fixture$workflow, x$dirs, "proteomics", "folder read-only"))
    Sys.chmod(src, "0755")
    testthat::local_mocked_bindings(createWorkflowArgsFromConfig = function(...) stop("object 'x' not found"), .package = "MultiScholaR")
    try9("settings", report9(x$fixture$manager, x$fixture$workflow, x$dirs, "proteomics", "settings fail, from R"))
    withr::local_envvar(MSR_BUNDLE = "1")
    try9("settings", report9(x$fixture$manager, x$fixture$workflow, x$dirs, "proteomics", "settings fail, installed app"))
    succeed()
})
test_that("AU9-4 published settings locked while the report is made", {
    x <- ready8(environment()); copy2(x$fixture, x$dirs, "c")
    published <- file.path(x$dirs$proteomics$study_report_dir, "study_parameters.txt")
    note <- file.path(x$dirs$proteomics$source_dir, ".report_settings.json")
    if (!file.exists(published)) writeLines("older settings", published)
    before <- hash(published)
    local({ can <- hold(published); report9(x$fixture$manager, x$fixture$workflow, x$dirs, "proteomics", paste("published locked", can)) })
    au9("locked: published unchanged:", identical(before, hash(published)), "| noted:", file.exists(note))
    report9(x$fixture$manager, x$fixture$workflow, x$dirs, "proteomics", "published free")
    au9("free: published changed:", !identical(before, hash(published)), "| noted:", file.exists(note), "| published:", method(published))
    # an older note, then a locked file and another analysis
    norm <- new.env(parent = emptyenv()); normalise(x$fixture, norm, "none"); correlation(x$fixture, norm, 0.5, TRUE)
    md5 <- hash(note)
    local({ hold(published); report9(x$fixture$manager, x$fixture$workflow, x$dirs, "proteomics", "another analysis, published locked") })
    au9("another analysis, locked: note unchanged:", identical(md5, hash(note)))
    copy2(x$fixture, x$dirs, "c"); au9("then Copy, published:", method(published))
    succeed()
})
test_that("AU9-5 transcriptomics, a real owner", {
    skip_if_not_installed("edgeR")
    seen <- k$k194Notes()
    for (kind in c("control", "error")) try9(paste("trx", kind), {
        project <- module_ci_trx_project(module_ci_trx_corpus())
        k$k194TrxRun(project, omicNormReactiveState(), list(ruv_mode = "manual", ruv_k = 2L, ruv_percentage = 10), seen)
        kit172Quiet(runTrxReferenceRuviiiExport(project$owner, "group"))
        omic <- "transcriptomics"; dirs <- k$k207Dirs(withr::local_tempdir(), omic)
        dirs[[omic]]$results_summary_dir <- file.path(dirs[[omic]]$base_dir, "results_summary", omic)
        dirs[[omic]]$study_report_dir <- file.path(dirs[[omic]]$results_summary_dir, "Study_report"); dir.create(dirs[[omic]]$study_report_dir, recursive = TRUE)
        run <- function() {
            report9(project$owner, project$workflow, dirs, omic, paste("trx", kind, "alone"))
            s <- k$k207Save(project$workflow, omic, dirs); au9("trx", kind, "Save said:", words(s$notes))
            report9(project$owner, project$workflow, dirs, omic, paste("trx", kind, "after Save"))
        }
        if (kind == "control") run() else testthat::with_mocked_bindings(run(), buildWorkflowAnalysisRecord = function(...) stop("subscript out of bounds"), .package = "MultiScholaR")
    })
    succeed()
})
