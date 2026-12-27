# Diagnostic only (not for merge): what the record holds for Apply hi, Skip, Apply lo, scripted and through the app.
library(testthat)
probeEnv <- new.env(parent = globalenv())
for (expression in parse(testthat::test_path("test-kit254-omics-correlation-skip.R"))) {
    if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression, probeEnv)
}
list2env(as.list(probeEnv, all.names = TRUE), environment())

probe <- function(tag, fx, root) {
    owner <- kit254Owner(fx)
    say <- function(...) cat("E16PROBE", tag, ..., "\n")
    say("history:", paste(kit254History(fx), collapse = " > "))
    record <- buildWorkflowAnalysisRecord(owner)
    for (step in record$steps) say("step", step$state, step$operation, "in=", substr(paste(unlist(step$input_entity_ids), collapse = ","), 1, 8),
        "out=", substr(step$result_entity_id, 1, 8), "thr=", paste(unlist(lapply(step$parameters,
            function(p) if (identical(p$name, "min_pearson_correlation_threshold")) p$value)), collapse = ""))
    walk <- workflowLineWalk(owner)
    say("walk line:", paste(walk$line, collapse = " > "), "again=", walk$again, "unknown=", workflowLineUnknown(owner))
    say("unrecorded:", paste(unlist(record$quality_control_unrecorded), collapse = ","), "note=", !is.null(record$quality_control_note))
    analysed <- kit254Runs(fx)
    say("analysed runs:", paste(analysed, collapse = ","))
    out <- kit254Replay(fx, file.path(root, paste0(gsub(" ", "-", tag), "-replay")))
    say("replay error:", format(out$error %||% "none"))
    say("replayed runs:", paste(out$runs, collapse = ","))
    say("statement:", format(out$value$correlation_statement %||% "<none>"))
    folder <- withr::local_tempdir()
    writeWorkflowAnalysisRecord(owner, file.path(folder, "analysis_record.json"))
    say("report:", reportOmicsCorrelationText(reportStepFacts(folder), fx$prefix))
}

for (class in c("lipid", "metab")) {
    test_that(paste("probe", class), {
        root <- withr::local_tempdir()
        seen <- kit254Notes()
        hi <- kit254T[[class]][["hi"]]
        lo <- kit254T[[class]][["lo"]]
        q <- kit254Ran(file.path(root, "scripted"), class)
        kit254Scripted(q$fx, list(hi, "skip", lo))
        probe(paste(class, "scripted"), q$fx, root)
        q <- kit254Ran(file.path(root, "app"), class)
        kit254Apply(q$fx, q$nd, threshold = hi)
        kit254Skip(q$fx, q$nd)
        kit254Apply(q$fx, q$nd, threshold = lo)
        probe(paste(class, "app"), q$fx, root)
        expect_true(TRUE)
    })
}
