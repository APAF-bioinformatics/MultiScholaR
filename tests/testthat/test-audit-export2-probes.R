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

test_that("AU2-1 a report without a Save, then another normalisation, then Copy: whose settings are published", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    normalise(fixture, norm, "quantile")
    correlation(fixture, norm, 0.5, TRUE)
    dirs <- project(fixture, norm)
    source <- file.path(dirs$proteomics$source_dir, "study_parameters.txt")
    published <- file.path(dirs$proteomics$study_report_dir, "study_parameters.txt")
    copy2(fixture, dirs, "1a")
    au2("1a settings after the first Copy:", method(published))
    report2(fixture, dirs, "1b")
    au2("1b settings after the report:", method(source), "| published:", method(published), "| record:",
        file.exists(file.path(dirs$proteomics$source_dir, "analysis_record.json")))
    normalise(fixture, norm, "none")
    correlation(fixture, norm, 0.5, TRUE)
    second <- copy2(fixture, dirs, "1c")
    au2("1c settings published with the new table:", method(published), "| status:", omicSummaryCopyStatusText(second$out))
    expect_false(grepl("quantile", method(published)))
    held <- withr::local_tempdir()
    utils::untar(newest(dirs$proteomics$source_dir), exdir = held)
    inside <- list.files(held, recursive = TRUE, full.names = TRUE)
    texts <- Filter(function(f) file.size(f) < 1e6 && any(grepl("^Study Parameters", suppressWarnings(readLines(f, 5L, warn = FALSE)), useBytes = TRUE)), inside)
    au2("1c settings inside the new session file:", if (length(texts)) paste(vapply(texts, method, ""), collapse = " ; ") else "none")
    report2(fixture, dirs, "1d")
    au2("1d settings published after a new report:", method(published))
    expect_false(grepl("quantile", method(published)))
})

test_that("AU2-2 a session opened in a project whose Save describes a later analysis", {
    uxfShiny()
    for (later in c("same", "threshold", "method")) {
        fixture <- uxfOwner()
        norm <- new.env(parent = emptyenv())
        normalise(fixture, norm)
        correlation(fixture, norm, 0.5, TRUE)
        dirs <- project(fixture, norm)
        paths <- dirs$proteomics
        au2("2", later, "export:", audExport(fixture, norm))
        archive <- newest(paths$source_dir)
        kept <- file.path(withr::local_tempdir(), basename(archive))
        file.copy(archive, kept)
        if (later == "threshold") {
            normalise(fixture, norm)
            correlation(fixture, norm, 0.01, FALSE)
        }
        if (later == "method") {
            normalise(fixture, norm, "none")
            correlation(fixture, norm, 0.5, TRUE)
        }
        if (later != "same") au2("2", later, "export of the later analysis:", audExport(fixture, norm))
        save2(fixture, dirs, paste("2", later))
        files <- file.path(paths$source_dir, c("study_parameters.txt", "analysis_record.json", "filtered_session_summary.txt"))
        before <- vapply(files, hash, "")
        opened <- open2(kept, fixture$paths)
        au2("2", later, "| open:", opened$said, "| the three files unchanged:", identical(before, vapply(files, hash, "")))
        expect_identical(before, vapply(files, hash, ""))
        if (!identical(opened$said, "opened")) next
        au2("2", later, "| Save status after the open:", workflowSummarySaveStatus(opened$manager, paths$source_dir))
        norm2 <- new.env(parent = emptyenv())
        copy2(opened, dirs, paste("2", later, "copy after the open"), saved = FALSE)
        report2(opened, dirs, paste("2", later, "report after the open"))
    }
})

test_that("AU2-3 a session opened where the project's settings file is of another analysis and there is no record", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    normalise(fixture, norm)
    correlation(fixture, norm, 0.5, TRUE)
    dirs <- project(fixture, norm)
    paths <- dirs$proteomics
    save2(fixture, dirs, "3")
    au2("3 export:", audExport(fixture, norm))
    unlink(file.path(paths$source_dir, "analysis_record.json"))
    writeLines(c("Study Parameters", "Workflow Name: ANOTHER ANALYSIS"), file.path(paths$source_dir, "study_parameters.txt"))
    opened <- open2(newest(paths$source_dir), fixture$paths)
    au2("3 open:", opened$said, "| record restored:", file.exists(file.path(paths$source_dir, "analysis_record.json")))
    if (identical(opened$said, "opened")) {
        copy2(opened, dirs, "3 copy")
        published <- file.path(paths$study_report_dir, "study_parameters.txt")
        au2("3 published settings are the other analysis's:", file.exists(published) && any(grepl("ANOTHER", readLines(published))))
    }
    succeed()
})

test_that("AU2-4 a template edited by the user, over several reports", {
    skip_if_not(audHas("workflowReportReplaceWithdrawn"))
    folder <- withr::local_tempdir()
    for (name in c("DIANN_limpa_report.rmd", "DIANN_report.rmd", "LFQ_report.rmd", "TMT_report.rmd")) {
        packaged <- system.file("reports", "proteomics", name, package = "MultiScholaR")
        old <- file.path(folder, "old", name)
        dir.create(dirname(old), showWarnings = FALSE)
        file.copy(testthat::test_path("audit-old-templates", name), old)
        mine <- file.path(folder, name)
        contents <- list()
        notes <- character()
        for (press in 1:3) {
            writeLines(c(paste("MY EDIT", press), readLines(old, warn = FALSE)), mine)
            contents[[press]] <- hash(mine)
            notes <- c(notes, workflowReportReplaceWithdrawn(mine, packaged, function(...) NULL))
            again <- workflowReportReplaceWithdrawn(mine, packaged, function(...) NULL)
            notes <- c(notes, again)
        }
        stems <- list.files(folder, pattern = paste0("^", tools::file_path_sans_ext(name), "_earlier"), full.names = TRUE)
        au2("4", name, "| replaced:", paste(notes, collapse = " "), "| kept:", paste(basename(stems), collapse = ", "),
            "| every edit kept:", all(unlist(contents) %in% vapply(stems, hash, "")), "| current is the package's:",
            identical(hash(mine), hash(packaged)))
        expect_true(all(unlist(contents) %in% vapply(stems, hash, "")))
    }
    # A template held open: neither lost nor half replaced.
    held <- file.path(folder, "held", "DIANN_report.rmd")
    dir.create(dirname(held))
    file.copy(file.path(folder, "old", "DIANN_report.rmd"), held)
    before <- hash(held)
    local({
        can <- hold(held)
        said <- tryCatch(suppressWarnings(workflowReportReplaceWithdrawn(held, packaged, function(...) NULL)),
            error = function(e) cli::ansi_strip(conditionMessage(e)))
        au2("4 held:", can, "|", words(said), "| unchanged:", identical(before, hash(held)), "| files:",
            paste(list.files(dirname(held)), collapse = ", "))
    })
    expect_identical(before, hash(held))
})

test_that("AU2-5 a true Save's record is never changed by a report; what a stop in between leaves", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    normalise(fixture, norm)
    correlation(fixture, norm, 0.5, TRUE)
    dirs <- project(fixture, norm)
    source <- dirs$proteomics$source_dir
    record <- file.path(source, "analysis_record.json")
    settings <- file.path(source, "study_parameters.txt")
    save2(fixture, dirs, "5")
    before <- c(hash(record), hash(settings))
    copy2(fixture, dirs, "5 saved", saved = TRUE)
    report2(fixture, dirs, "5 saved")
    expect_identical(c(hash(record), hash(settings)), before)
    report2(fixture, dirs, "5 saved, render fails", function() stop("render failed"))
    expect_identical(c(hash(record), hash(settings)), before)
    writeLines("{ not json", record)
    report2(fixture, dirs, "5 unreadable record")
    au2("5 unreadable record kept:", identical(readLines(record), "{ not json"))
    unlink(record)
    report2(fixture, dirs, "5 no record, render fails", function() stop("render failed"))
    au2("5 record left after a failed report:", file.exists(record))
    # R stops while the report is made: what is on disk at that moment stays.
    snap <- withr::local_tempdir()
    report2(fixture, dirs, "5 stop", function() file.copy(c(record, settings), snap))
    if (file.exists(file.path(snap, "analysis_record.json"))) {
        file.copy(file.path(snap, "analysis_record.json"), record)
        au2("5 after a stop, Save status:", workflowSummarySaveStatus(fixture$manager, source))
        report2(fixture, dirs, "5 after a stop")
        au2("5 after a stop, record then:", file.exists(record))
        normalise(fixture, norm, "none")
        correlation(fixture, norm, 0.5, TRUE)
        copy2(fixture, dirs, "5 after a stop and another normalisation")
        unlink(record)
    }
    # Settings file held open: is the user told that the report was made from other settings?
    writeLines(c("Study Parameters", "Workflow Name: OLD SETTINGS"), settings)
    can <- hold(settings)
    report2(fixture, dirs, paste("5 settings file held open", can))
    au2("5 held settings still old:", any(grepl("OLD SETTINGS", readLines(settings))), "| record:", file.exists(record))
    succeed()
})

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
    can <- vapply(held, hold, TRUE)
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

test_that("AU2-7 other files of the session export held open, and a Save with one held open", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    normalise(fixture, norm)
    correlation(fixture, norm, 0.5, TRUE)
    dirs <- project(fixture, norm)
    source <- dirs$proteomics$source_dir
    au2("7 export:", audExport(fixture, norm))
    normalise(fixture, norm, "none")
    correlation(fixture, norm, 0.5, TRUE)
    ready <- function() tryCatch({ assertDIAExportReady(fixture$manager); "ready" }, error = function(e) cli::ansi_strip(conditionMessage(e)))
    for (name in c("filtered_session_latest.json", "filtered_session_summary.txt")) local({
        can <- hold(file.path(source, name))
        copy <- copy2(fixture, dirs, paste("7", name, "held", can))
        au2("7", name, "| Run:", ready(), "| archives:", length(list.files(source, "msdia[.]tar$")), "| requests:",
            length(list.dirs(file.path(source, ".workflow-export"), recursive = FALSE)), "| session copied:",
            file.exists(file.path(dirs$proteomics$results_summary_dir, "Publication_tables", "filtered_session.msdia.tar")))
        expect_identical(ready(), "ready")
        expect_null(copy$out$error)
    })
    copy2(fixture, dirs, "7 files free again")
    au2("7 free again | archives:", length(list.files(source, "msdia[.]tar$")), "| session copied:",
        file.exists(file.path(dirs$proteomics$results_summary_dir, "Publication_tables", "filtered_session.msdia.tar")))
    normalise(fixture, norm, "quantile")
    correlation(fixture, norm, 0.5, TRUE)
    local({
        can <- hold(file.path(source, "filtered_session_summary.txt"))
        save2(fixture, dirs, paste("7 Save with the summary held", can))
        au2("7 Save | Run:", ready())
    })
})
