# Second audit's probes (audit branches only; never merged). Lines starting AU2 are the evidence.
for (e in parse(testthat::test_path("test-audit-export-probes.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("for"))) eval(e, environment())
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
au2 <- function(...) cat("AU2", ..., "\n")
hash <- function(file) if (dir.exists(file)) "folder" else if (file.exists(file)) unname(tools::md5sum(file)) else "absent"
words <- function(text) gsub("\n+", " / ", cli::ansi_strip(paste(text, collapse = " ")))
sudo <- function(...) suppressWarnings(system2("sudo", c("-n", ...), stdout = FALSE, stderr = FALSE)) == 0L
# A file no program can write, replace or delete: a file another program holds open on Windows.
hold <- function(file, envir = parent.frame()) {
    ok <- sudo("chattr", "+i", shQuote(file))
    withr::defer(sudo("chattr", "-i", shQuote(file)), envir = envir)
    ok
}
normalise <- function(fixture, norm, method = "quantile") {
    settings <- uxfSettings
    settings$norm_method <- method
    args <- list(settings = settings, workflow = fixture$workflow, norm_data = norm, paths = fixture$paths,
        omic_type = "proteomics", experiment_label = "core", post_qc = function(reference) invisible(NULL),
        ruv_qc = function(reference) invisible(NULL), grouping = function() "group", pre_qc = NULL)
    protNormCoreQuiet(do.call(runDIAReferenceNormalization,
        args[intersect(names(args), names(formals(runDIAReferenceNormalization)))]))
    norm$normalization_complete <- TRUE
}
correlation <- function(fixture, norm, threshold, skipped) {
    protNormCoreQuiet(runDIAReferenceCorrelation(fixture$workflow, norm, fixture$paths, threshold, skipped, "proteomics",
        "core", if (skipped) function() NULL else function() "group", function() list(color_var = "group", shape_var = NULL)))
    norm$correlation_filtering_complete <- TRUE
}
project <- function(fixture, norm) {
    dirs <- audProject(fixture, norm)
    unlink(file.path(dirs$proteomics$source_dir, "study_parameters.txt"))
    dirs$proteomics$study_report_dir <- file.path(dirs$proteomics$results_summary_dir, "Study_report")
    dir.create(file.path(dirs$proteomics$base_dir, "scripts", "proteomics"), recursive = TRUE, showWarnings = FALSE)
    writeLines("my template", file.path(dirs$proteomics$base_dir, "scripts", "proteomics", "my_report.rmd"))
    dirs
}
config2 <- function() {
    config <- omicGuiConfig("proteomics")$summary
    config$report$template <- function(...) "my_report.rmd"
    config
}
copy2 <- function(fixture, dirs, label, saved = FALSE) {
    uxfGlobalDirs()
    if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
    notes <- character()
    out <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function() {
        out <<- copyWorkflowSummaryResults(config2(), fixture$workflow, dirs, "proteomics", "au2", "d", argsSaved = saved,
            notify = function(message, type, duration) notes <<- c(notes, message))
    }))))
    au2(label, "| copy notes:", words(notes))
    invisible(list(out = out, notes = notes))
}
report2 <- function(fixture, dirs, label, render = NULL) {
    uxfGlobalDirs()
    notes <- character()
    called <- FALSE
    file <- file.path(dirs$proteomics$base_dir, "r.docx")
    unlink(file)
    out <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function() {
        out <<- renderWorkflowSummaryReport(config2(), fixture$workflow, dirs, "proteomics", "au2",
            notify = function(message, ...) notes <<- c(notes, message), progress = function(...) NULL,
            renderFn = function(...) {
                called <<- TRUE
                if (!is.null(render)) render()
                writeLines("r", file)
                file
            }, exportRecordFn = function(...) NULL)
    }))))
    au2(label, "| report made:", called, "| notes:", words(notes))
    invisible(list(made = called, notes = notes))
}
save2 <- function(fixture, dirs, label) {
    uxfGlobalDirs()
    notes <- character()
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function()
        saveWorkflowSummaryParameters(config2(), fixture$workflow, dirs, "proteomics", "au2", "d",
            notify = function(message, ...) notes <<- c(notes, message), done = function(saved) NULL,
            failed = function(error) NULL)))))
    au2(label, "| save notes:", words(notes))
    invisible(notes)
}
method <- function(file) if (!file.exists(file)) "no file" else {
    lines <- readLines(file, warn = FALSE)
    if (any(grepl("could not be saved", lines))) return("placeholder")
    words(unique(trimws(grep("normali[sz]ation_method|norm_method|normalisation method", lines, value = TRUE, ignore.case = TRUE))))
}
open2 <- function(archive, paths) {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    said <- tryCatch({
        imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
        protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths))
        "opened"
    }, error = function(e) cli::ansi_strip(conditionMessage(e)))
    workflow$contrasts_tbl <- workflow$contrasts_tbl %||% data.frame(contrasts = "grouptreated-groupcontrol")
    list(said = said, workflow = workflow, manager = workflow$state_manager, paths = paths)
}
newest <- function(source) {
    files <- list.files(source, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    files[which.max(file.mtime(files))]
}

test_that("AU2-6 workbooks really held open during Copy", {
    paths <- uxfPaths()
    table <- uxrTable("clusterprofiler", c("alpha process", "beta process"), c(TRUE, TRUE))
    openxlsx::write.xlsx(data.frame(id = "a", logFC = 1), file.path(paths$da_output_dir, "da_B-A_long_annot.xlsx"))
    readr::write_tsv(table, file.path(paths$pathway_dir, "B-A_up_enrichment_results.tsv"))
    audFail("proteomics", paths)
    tables <- file.path(paths$results_summary_dir, "Publication_tables")
    au2("6 files:", paste(list.files(tables), collapse = ", "))
    config <- omicGuiConfig("proteomics")$summary
    config$copy$gate <- NULL
    uxfGlobalDirs()
    held <- file.path(tables, c("DA_results_proteomics.xlsx", "Pathway_enrichment_results_proteomics.xlsx"))
    before <- vapply(held, hash, "")
    can <- c(FALSE, FALSE)
    for (i in 1:2) can[[i]] <- sudo("chattr", "+i", shQuote(held[[i]]))
    withr::defer(for (file in held) sudo("chattr", "-i", shQuote(file)))
    au2("6 a held file resists deletion:", unlink(held[[1L]]) != 0L || file.exists(held[[1L]]))
    openxlsx::write.xlsx(data.frame(id = "b", logFC = 2), file.path(paths$da_output_dir, "da_B-A_long_annot.xlsx"))
    notes <- character()
    copy <- copyToResultsSummary
    environment(copy) <- list2env(list(getProjectPaths = function(...) paths), parent = environment(copyToResultsSummary))
    out <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(out <- copyWorkflowSummaryResults(config, list(contrasts_tbl =
        data.frame(contrasts = "B-A"), design_matrix = data.frame(Sample_ID = "S1")), list(proteomics = paths), "proteomics",
        "au2", "d", argsSaved = TRUE, notify = function(message, ...) notes <<- c(notes, message), copyFn = copy))))
    au2("6 held:", paste(can, collapse = " "), "| old workbooks still there:", identical(before, vapply(held, hash, "")),
        "| notes:", words(notes))
    au2("6 page:", words(omicSummaryCopyStatusText(out)), "| error:", out$error %||% "none")
    if (audHas("reportEnrichmentFindings")) au2("6 report says:", words(reportEnrichmentFindings(tables)))
    if (all(can)) expect_true(any(grepl("DA_results_proteomics.xlsx", notes)))
})

