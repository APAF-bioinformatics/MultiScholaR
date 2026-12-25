# Fourth audit's probes (audit branches only; never merged). Lines starting AU7 are the evidence.
for (file in c("test-audit-export5-probes.R", "test-audit-export6-probes.R")) for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("for")) && !grepl("test_that(", paste(deparse(e), collapse = ""), fixed = TRUE)) eval(e, environment())
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
au7 <- function(...) cat("AU7", ..., "\n")
ini7 <- function() suppressWarnings(suppressMessages(readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"), create_workers = FALSE)))
keep7 <- function(file) {
    if (!file.exists(file)) return("no file")
    lines <- readLines(file, warn = FALSE)
    paste(trimws(grep("cyclicloess|quantile|[Mm]ethod|Ruv Number|ruv_number_k|Best k|limpaProt|\\[normalise|\\[ruvIII|NormaliseBetween", lines, value = TRUE)), collapse = " ; ")
}
settings7 <- function(workflow, object, omic, label) {
    folder <- withr::local_tempdir()
    said <- tryCatch({
        utils::capture.output(suppressWarnings(suppressMessages(createWorkflowArgsFromConfig("au7", source_dir_path = folder, final_s4_object = object,
            workflow_data = workflow, omic_type = omic))))
        "ok"
    }, error = function(e) words(conditionMessage(e)))
    au7(label, "|", said, "|", keep7(file.path(folder, "study_parameters.txt")))
}
test_that("AU7-1 the fit after other analyses, reopened", {
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    for (type in c("DIA", "LFQ")) {
        fx <- owner6(type, environment())
        A <- da4(fx); B <- da4(fx, list(formula_string = "~ 0 + group + age")); A2 <- da4(fx); B2 <- da4(fx, list(formula_string = "~ 0 + group + age"))
        au7(type, "A", short6(A)); au7(type, "B", short6(B)); au7(type, "A2 as A:", diff5(A$model, A2$model), "| B2 as B:", diff5(B$model, B2$model))
        da4(fx)
        k$k212Export(fx, fx$norm)
        archive <- newest(fx$paths$source_dir)
        for (name in c("repeat", "B", "BA", "q", "qback", "new")) {
            again <- k$k212Reopen(archive, environment())
            m <- switch(name, `repeat` = da4(again), B = da4(again, list(formula_string = "~ 0 + group + age")),
                BA = { da4(again, list(formula_string = "~ 0 + group + age")); da4(again) },
                q = da4(again, list(da_q_val_thresh = 0.01)), qback = { da4(again, list(da_q_val_thresh = 0.01)); da4(again) },
                new = { da4(again, list(formula_string = "~ 0 + group + batch")); da4(again) })
            au7(type, "reopened,", name, "|", short6(m), "| group_id", m$model$group_id %||% "blank")
        }
        # two owners open in one session
        other <- owner6(type, environment())
        o <- da4(other, list(formula_string = "~ 0 + group + age"))
        au7(type, "first project again while another is open |", short6(da4(fx)), "| other:", short6(da4(other)))
    }
    succeed()
})
test_that("AU7-2 limpa: two normalisation steps with two methods", {
    skip_if_not_installed("limpa")
    for (qc in c("none", "quantile", "cyclicloess")) for (tab in c("none", "quantile")) {
        made <- protNormW1LimpaOwner
        text <- gsub("norm_method = \"none\"", sprintf("norm_method = \"%s\"", qc), deparse(protNormW1LimpaOwner), fixed = TRUE)
        made <- eval(parse(text = text), environment(protNormW1LimpaOwner))
        fx <- tryCatch(made(), error = function(e) { au7("limpa", qc, "owner error", words(conditionMessage(e))); NULL })
        if (is.null(fx)) next
        fx$workflow$config_list <- ini7()
        fx$workflow$config_list$globalParameters$workflow_type <- "DIA_LIMPA"
        fx$workflow$contrasts_tbl <- data.frame(contrasts = "grouptreated-groupcontrol")
        settings7(fx$workflow, withDIAStateScope(fx$manager, function() fx$manager$getState()), "proteomics", paste("limpa QC", qc, "before the tab"))
        norm <- new.env(parent = emptyenv())
        out <- tryCatch({ normalise(fx, norm, tab); "ran" }, error = function(e) words(conditionMessage(e)))
        settings7(fx$workflow, withDIAStateScope(fx$manager, function() fx$manager$getState()), "proteomics", paste("limpa QC", qc, "tab", tab, "(", out, ") history",
            paste(unlist(fx$manager$getHistory()), collapse = ">")))
    }
    succeed()
})
test_that("AU7-3 the settings file of every other omic", {
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    for (type in c("DIA", "LFQ", "TMT")) for (method in c("quantile", "none")) {
        fx <- owner6(type, environment())
        base <- ini7(); base$globalParameters$workflow_type <- type
        norm <- new.env(parent = emptyenv())
        fx$workflow$config_list <- base
        out <- tryCatch({ normalise(fx, norm, method); correlation(fx, norm, 0.5, TRUE); "ran" }, error = function(e) words(conditionMessage(e)))
        settings7(fx$workflow, withDIAStateScope(fx$manager, function() fx$manager$getState()), "proteomics", paste(type, method, out))
    }
    fx <- owner6("DIA", environment())
    base <- ini7(); base$globalParameters$workflow_type <- "DIA"; fx$workflow$config_list <- base
    norm <- new.env(parent = emptyenv())
    out <- tryCatch({
        args <- list(settings = utils::modifyList(uxfSettings, list(ruv_mode = "manual", ruv_k = 1)), workflow = fx$workflow, norm_data = norm, paths = fx$paths,
            omic_type = "proteomics", experiment_label = "core", post_qc = function(reference) invisible(NULL), ruv_qc = function(reference) invisible(NULL),
            grouping = function() "group", pre_qc = NULL)
        protNormCoreQuiet(do.call(runDIAReferenceNormalization, args[intersect(names(args), names(formals(runDIAReferenceNormalization)))])); "ran" },
        error = function(e) words(conditionMessage(e)))
    settings7(fx$workflow, withDIAStateScope(fx$manager, function() fx$manager$getState()), "proteomics", paste("DIA RUV k=1", out))
    for (class in c("lipid", "metab")) for (method in c("quantile", "none")) {
        res <- tryCatch({
            fx <- k$k207Normalised(withr::local_tempdir(), class, k$k194Input(method = method), da = TRUE)$fx
            fx$workflow$config_list <- utils::modifyList(ini7(), as.list(fx$workflow$config_list))
            object <- readWorkflowOmicsState(fx$binding, k$k194Owner(fx), k$k194Ref(fx))
            settings7(fx$workflow, object, k$k194Omic(class), paste(class, method))
            dirs <- k$k207Dirs(withr::local_tempdir(), k$k194Omic(class))
            k$k207Save(fx$workflow, k$k194Omic(class), dirs)
            au7(class, method, "by Save |", keep7(file.path(dirs[[1L]]$source_dir, "study_parameters.txt")))
        }, error = function(e) au7(class, method, "ERROR", words(conditionMessage(e))))
    }
    succeed()
})
test_that("AU7-4 the settings in the publication folder are locked at the next Copy", {
    uxfShiny()
    fixture <- uxfOwner(); norm <- new.env(parent = emptyenv())
    normalise(fixture, norm, "quantile"); correlation(fixture, norm, 0.5, TRUE)
    dirs <- project(fixture, norm)
    copy2(fixture, dirs, "7a")
    report2(fixture, dirs, "7b")
    published <- file.path(dirs$proteomics$study_report_dir, "study_parameters.txt")
    au7("4 after the report:", method(published))
    au7("4 notes file in source:", paste(list.files(dirs$proteomics$source_dir, all.files = TRUE, pattern = "report_settings"), collapse = ","))
    local({
        can <- hold(published)
        got <- copy2(fixture, dirs, "7c")
        au7("4 Copy with the published settings locked", can, "| error:", words(got$out$error %||% "none"), "| notes:", words(got$notes))
    })
    copy2(fixture, dirs, "7d"); au7("4 free again:", method(published))
    # the enrichment is not part of the compared identity; the record cannot be written while the settings can
    normalise(fixture, norm, "none"); correlation(fixture, norm, 0.5, TRUE)
    said <- character()
    uxfGlobalDirs()
    done <- protNormCoreQuiet(withDIAStateScope(fixture$manager, function() workflowSummaryReportSettings(config2(), fixture$workflow, dirs$proteomics,
        "proteomics", "au7", "d", recordFn = function(...) stop("record failed"), notify = function(message, ...) said <<- c(said, message))))
    au7("4 record not written, new analysis none | report goes on:", is.function(done), "| said:", words(said), "| published settings say:", method(published))
    if (is.function(done)) done()
    said <- character()
    done <- protNormCoreQuiet(withDIAStateScope(fixture$manager, function() workflowSummaryReportSettings(config2(), fixture$workflow, dirs$proteomics,
        "proteomics", "au7", "d", createFn = function(...) stop("object 'x' not found"), notify = function(message, ...) said <<- c(said, message))))
    au7("4 settings fail for another reason | goes on:", is.function(done), "| said:", words(said))
    succeed()
})
