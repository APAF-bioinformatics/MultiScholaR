# Third audit's probes (audit branches only; never merged). Lines starting AU4 are the evidence.
for (e in parse(testthat::test_path("test-audit-export2-probes.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("for"))) eval(e, environment())
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
k <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-kit243-summary-current-outputs.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, k)
}
au4 <- function(...) cat("AU4", ..., "\n")
da4 <- function(fx, settings = list()) {
    use <- utils::modifyList(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), settings)
    fx$paths$da_output_dir <- fx$paths$da_output_dir %||% file.path(fx$root, "da")
    protNormCoreQuiet(withDIAStateScope(fx$manager, function() {
        data <- new.env(parent = emptyenv())
        data$current_s4_object <- getDIAStateReference(fx$manager)
        data$contrasts_available <- k$k212ProtContrasts$contrasts
        runDIAReferenceDaAnalysis(use, data, fx$workflow, fx$paths, contrasts = k$k212ProtContrasts, publish = FALSE)
    }))
}
tables4 <- function(m) sort(unname(vapply(collectDIANativeReferences(m$results), function(r) r$entity_id, "")))
page4 <- function(fx, source, saved) {
    file <- withr::local_tempfile()
    paths <- list(source_dir = source)
    omicSummaryArgsWord(if (exists("omicSummaryArgsSaved", envir = asNamespace("MultiScholaR"))) omicSummaryArgsSaved(list(workflow_args_saved = saved),
        fx$workflow, paths) else TRUE)
}
unset4 <- function(m) paste(names(Filter(is.null, m$model[c("group_id", "technical_replicate_id", "uses_duplicate_correlation", "consensus_correlation", "block_reason")])), collapse = ",")
say4 <- function(label, fx, m, first, source) {
    au4(label, "| source same:", identical(m$source$entity_id, first$source$entity_id), "| tables same:", identical(tables4(m), tables4(first)),
        "| model same:", identical(m$model, first$model), "| formula in model:", paste(unlist(m$model$formula), collapse = " "),
        "| q, lfc, method recorded:", m$parameters$qvalue, m$parameters$lfc, m$parameters$significance_method, "| unset:", unset4(m),
        "| Save:", workflowSummarySaveStatus(fx$manager, source), "| page, never saved here:", page4(fx, source, FALSE),
        "| page, saved in this session:", page4(fx, source, TRUE))
}
start4 <- function(type, env) {
    fx <- k$k212Prot(env)
    fx$manager$setWorkflowType(type)
    fx
}
record4 <- function(fx, source) {
    dir.create(source, recursive = TRUE, showWarnings = FALSE)
    withWorkflowStateScope(fx$manager, function() writeWorkflowAnalysisRecord(fx$manager, file.path(source, "analysis_record.json")))
}
for (type in c("DIA", "LFQ", "TMT")) local({
    type <- type
    test_that(paste("AU4-1", type, "repeat and changed settings, same session and reopened"), {
        testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
        fx <- start4(type, environment())
        first <- da4(fx)
        source <- file.path(fx$root, "saved")
        record4(fx, source)
        say4(paste(type, "same session, first"), fx, first, first, source)
        k$k212Export(fx, fx$norm)
        archive <- newest(fx$paths$source_dir)
        say4(paste(type, "same session, repeat"), fx, da4(fx), first, source)
        changes <- list(q049 = list(da_q_val_thresh = 0.049), lfc = list(treat_lfc_cutoff = 0.3), batch = list(formula_string = "~ 0 + group + batch"),
            storey = list(da_significance_method = "storey"), spaces = list(formula_string = "~0+group"))
        for (name in names(changes)) {
            again <- k$k212Reopen(archive, environment())
            au4(type, name, "| workflow type after open:", again$manager$workflow_type, "| Save after open:", workflowSummarySaveStatus(again$manager, source))
            result <- tryCatch({
                changed <- da4(again, changes[[name]])
                say4(paste(type, "reopened, changed", name), again, changed, first, source)
                back <- da4(again)
                say4(paste(type, "reopened, changed", name, "and back"), again, back, first, source)
                record4(again, file.path(again$root, "new"))
                au4(type, name, "| after a new Save:", workflowSummarySaveStatus(again$manager, file.path(again$root, "new")))
                say4(paste(type, "then repeated", name), again, da4(again), first, file.path(again$root, "new"))
            }, error = function(e) au4(type, name, "ERROR", words(conditionMessage(e))))
        }
        again <- k$k212Reopen(archive, environment())
        say4(paste(type, "reopened, repeat"), again, da4(again), first, source)
        say4(paste(type, "reopened, repeat twice"), again, da4(again), first, source)
        same <- da4(fx, changes$batch)
        say4(paste(type, "same session, changed batch"), fx, same, first, source)
        say4(paste(type, "same session, changed batch and back"), fx, da4(fx), first, source)
        succeed()
    })
    test_that(paste("AU4-2", type, "design changed, tables equal; rule changed; other contrast name"), {
        testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
        fx <- start4(type, environment())
        first <- da4(fx)
        source <- file.path(fx$root, "saved")
        record4(fx, source)
        k$k212Export(fx, fx$norm)
        archive <- newest(fx$paths$source_dir)
        again <- k$k212Reopen(archive, environment())
        tryCatch({
            withDIAStateScope(again$manager, function() {
                object <- again$manager$getState()
                object@design_matrix$my_note <- "changed"
                protNormCoreQuiet(again$manager$saveState("correlation_filtered", object, list(), "design changed"))
            })
            say4(paste(type, "reopened, design changed"), again, da4(again), first, source)
        }, error = function(e) au4(type, "design ERROR", words(conditionMessage(e))))
        withr::with_options(list(MultiScholaR.replicate_averaging_rule = workflowReplayRuleMarkers$replicate_averaging$earlier), {
            again <- k$k212Reopen(archive, environment())
            m <- da4(again)
            say4(paste(type, "earlier replicate rule"), again, m, first, source)
            au4(type, "rule recorded:", paste(unlist(m$model$replicate_averaging_rule), collapse = ""))
        })
        succeed()
    })
})
test_that("AU4-3 Arguments saved: the record gone, or the settings file gone", {
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    fx <- start4("DIA", environment())
    first <- da4(fx)
    source <- file.path(fx$root, "saved")
    dir.create(source)
    au4("3 no Save:", page4(fx, source, FALSE))
    record4(fx, source)
    au4("3 record, no settings file:", page4(fx, source, FALSE))
    da4(fx, list(da_q_val_thresh = 0.01))
    au4("3 Save, then another analysis:", workflowSummarySaveStatus(fx$manager, source), page4(fx, source, TRUE), "| record only:", page4(fx, source, FALSE))
    writeLines("{ not json", file.path(source, "analysis_record.json"))
    au4("3 unreadable:", workflowSummarySaveStatus(fx$manager, source), page4(fx, source, TRUE), "| not saved here:", page4(fx, source, FALSE))
    succeed()
})
test_that("AU4-4 the notes on files kept", {
    skip_if_not(exists("diaNativeKeptFilesText", envir = asNamespace("MultiScholaR")))
    uxfShiny()
    make <- function(before) {
        fixture <- uxfOwner(envir = parent.frame())
        norm <- new.env(parent = emptyenv())
        normalise(fixture, norm)
        correlation(fixture, norm, 0.5, TRUE)
        dirs <- project(fixture, norm)
        if (before) save2(fixture, dirs, "4")
        audExport(fixture, norm)
        list(fixture = fixture, dirs = dirs, source = dirs$proteomics$source_dir, archive = newest(dirs$proteomics$source_dir))
    }
    note <- function(p) {
        imported <- protNormCoreQuiet(openDIANativeSession(p$archive, p$source))
        au4("4 in the archive:", paste(basename(vapply(imported$dependencies, `[[`, "", "destination")), collapse = ", "))
        kept <- attr(restoreDIANativeGuiFiles(imported, p$fixture$paths), "kept")
        au4("4 note:", if (length(kept)) diaNativeKeptFilesText(kept, "<source>") else "none", "| in the project now:",
            paste(intersect(list.files(p$source), c("study_parameters.txt", "analysis_record.json")), collapse = ", "))
    }
    p <- make(FALSE)
    au4("4a untouched project"); note(p)
    copy2(p$fixture, p$dirs, "4b"); au4("4b after a Copy without a Save"); note(p)
    report2(p$fixture, p$dirs, "4c"); au4("4c after a report without a Save"); note(p)
    save2(p$fixture, p$dirs, "4d"); au4("4d after a Save that the archive lacks"); note(p)
    p <- make(TRUE)
    au4("4e saved, exported, reopened"); note(p)
    unlink(file.path(p$source, "analysis_record.json"))
    au4("4f only the same settings file left"); note(p)
    writeLines("Study Parameters", file.path(p$source, "study_parameters.txt")); unlink(file.path(p$source, "analysis_record.json"))
    au4("4g only another settings file"); note(p)
    succeed()
})
test_that("AU4-5 a report whose record cannot be written while the settings can", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    normalise(fixture, norm)
    correlation(fixture, norm, 0.5, TRUE)
    dirs <- project(fixture, norm)
    copy2(fixture, dirs, "5")
    source <- dirs$proteomics$source_dir
    done <- NULL
    said <- character()
    args <- list(config2(), fixture$workflow, dirs$proteomics, "proteomics", "au4", "d", recordFn = function(...) stop("record failed"), catFn = function(...) NULL)
    if ("notify" %in% names(formals(workflowSummaryReportSettings))) args$notify <- function(message, ...) said <<- c(said, message)
    uxfGlobalDirs()
    protNormCoreQuiet(withDIAStateScope(fixture$manager, function() done <<- do.call(workflowSummaryReportSettings, args)))
    au4("5 settings written:", method(file.path(source, "study_parameters.txt")), "| said:", words(said))
    done()
    succeed()
})
