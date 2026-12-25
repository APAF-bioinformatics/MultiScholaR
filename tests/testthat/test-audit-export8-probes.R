# Fifth check's probes (audit branches only; never merged). Lines starting AU8 are the evidence.
for (file in c("test-audit-export5-probes.R", "test-audit-export6-probes.R", "test-audit-export7-probes.R")) for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("for")) && !grepl("test_that(", paste(deparse(e), collapse = ""), fixed = TRUE)) eval(e, environment())
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
au8 <- function(...) cat("AU8", ..., "\n")
try8 <- function(label, code) tryCatch(code, error = function(e) au8(label, "PROBE ERROR", words(conditionMessage(e))))
ready8 <- function(env) {
    uxfShiny(env)
    fixture <- uxfOwner(env); norm <- new.env(parent = emptyenv())
    normalise(fixture, norm, "quantile"); correlation(fixture, norm, 0.5, TRUE)
    list(fixture = fixture, dirs = project(fixture, norm))
}
state8 <- function(dirs) paste("settings:", method(file.path(dirs$proteomics$source_dir, "study_parameters.txt")), "| published:",
    method(file.path(dirs$proteomics$study_report_dir, "study_parameters.txt")), "| record:", file.exists(file.path(dirs$proteomics$source_dir, "analysis_record.json")))
round8 <- function(label, x) {
    try8(label, {
        r <- report2(x$fixture, x$dirs, label); au8(label, "Report | made:", r$made, "| said:", words(r$notes), "|", state8(x$dirs))
        s <- save2(x$fixture, x$dirs, label); au8(label, "then Save | said:", words(s), "|", state8(x$dirs))
        r <- report2(x$fixture, x$dirs, label); au8(label, "then Report | made:", r$made, "| said:", words(r$notes), "|", state8(x$dirs))
        copy2(x$fixture, x$dirs, label, saved = TRUE)
        r <- report2(x$fixture, x$dirs, label); au8(label, "then Copy, Report | made:", r$made, "| said:", words(r$notes), "|", state8(x$dirs))
    })
}
test_that("AU8-1 the record stops on a program error; the folder is fine", {
    x <- ready8(environment()); copy2(x$fixture, x$dirs, "8-1 copy")
    round8("control", x)
    x <- ready8(environment()); copy2(x$fixture, x$dirs, "8-1b copy")
    testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) stop("subscript out of bounds"), .package = "MultiScholaR")
    round8("record program error", x)
    succeed()
})
test_that("AU8-2 the settings writer stops on a program error", {
    x <- ready8(environment()); copy2(x$fixture, x$dirs, "8-2 copy")
    testthat::local_mocked_bindings(createWorkflowArgsFromConfig = function(...) stop("object 'x' not found"), .package = "MultiScholaR")
    round8("settings program error", x)
    succeed()
})
test_that("AU8-3 the folder takes no new file", {
    x <- ready8(environment()); copy2(x$fixture, x$dirs, "8-3 copy")
    src <- x$dirs$proteomics$source_dir
    writeLines("Study Parameters", file.path(src, "study_parameters.txt"))
    Sys.chmod(src, "0555"); withr::defer(Sys.chmod(src, "0755"))
    au8("folder read-only:", file.access(src, 2L) != 0L)
    round8("read-only folder", x)
    succeed()
})
test_that("AU8-4 the sentence on unrecorded replicates: does running again record it", {
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    file <- system.file("reports", "proteomics", "DIANN_report.rmd", package = "MultiScholaR")
    text <- readLines(file); chunks <- new.env(parent = globalenv())
    for (name in c("ReportKnown", "ReportBlockClause")) {
        at <- grep(paste0("^", name, " <- "), text)[1L]; end <- at - 1L + which(text[at:length(text)] == "}")[1L]
        eval(parse(text = text[at:end]), chunks)
    }
    assign("%||%", function(a, b) if (is.null(a)) b else a, chunks)
    clause <- function(fx, m) {
        design <- withDIAStateScope(fx$manager, function() buildWorkflowAnalysisRecord(fx$manager))$design
        ids <- design$rows[[design$technical_replicate_id]]
        chunks$ReportBlockClause(list(record_present = TRUE, da_block_reason = m$model$block_reason, report_facts = list(design = list(ids = as.character(ids)),
            replicate_averaging = m$model$replicate_averaging)), per_assay = FALSE)
    }
    for (type in c("DIA", "LFQ", "TMT")) try8(type, {
        fx <- owner6(type, environment())
        m <- da4(fx); au8(type, "first |", clause(fx, m))
        k$k212Export(fx, fx$norm); archive <- newest(fx$paths$source_dir)
        again <- k$k212Reopen(archive, environment())
        da4(again, list(da_q_val_thresh = 0.01))
        m <- da4(again); au8(type, "reopened, q changed and back |", clause(again, m))
        for (i in 1:3) { m <- da4(again); au8(type, "analysis run again,", i, "|", clause(again, m)) }
    })
    succeed()
})
test_that("AU8-5 limpa: the QC step's line", {
    skip_if_not_installed("limpa")
    for (qc in c("none", "quantile")) for (tab in c("none", "cyclicloess")) try8("limpa", {
        made <- eval(parse(text = gsub("norm_method = \"none\"", sprintf("norm_method = \"%s\"", qc), deparse(protNormW1LimpaOwner), fixed = TRUE)), environment(protNormW1LimpaOwner))
        fx <- made(); norm <- new.env(parent = emptyenv()); normalise(fx, norm, tab)
        folder <- withr::local_tempdir()
        fx$workflow$config_list <- ini7(); fx$workflow$config_list$globalParameters$workflow_type <- "DIA_LIMPA"
        utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fx$manager, function() createWorkflowArgsFromConfig("au8", source_dir_path = folder,
            final_s4_object = NULL, workflow_data = fx$workflow, omic_type = "proteomics")))))
        lines <- readLines(file.path(folder, "study_parameters.txt")); at <- grep("limpaProteinNorm|limpa Protein Norm", lines, ignore.case = TRUE)
        au8("limpa QC", qc, "tab", tab, "|", paste(unlist(lapply(at, function(i) trimws(lines[i:min(i + 3L, length(lines))]))), collapse = " ; "))
    })
    succeed()
})
