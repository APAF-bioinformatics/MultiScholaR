# probe: unmarked data by value, run unchanged on staging and on the head.
umSlots <- function(tag, x) {
    say <- function(...) message(paste(...))
    if (!isS4(x)) return(paste(tag, "whole", guiEntryDigest(x)))
    out <- character()
    for (slot in methods::slotNames(x)) {
        value <- methods::slot(x, slot)
        if (identical(slot, "design_matrix")) {
            value <- as.data.frame(value)
            if ("sample_role" %in% names(value)) out <- c(out, paste(tag, "sample_role", paste(unique(as.character(value$sample_role)), collapse = "|")))
            value$sample_role <- NULL
        }
        if (identical(slot, "args")) {
            for (name in sort(names(value))) out <- c(out, paste(tag, paste0("args$", name), guiEntryDigest(value[[name]])))
        } else out <- c(out, paste(tag, slot, guiEntryDigest(value)))
    }
    out
}

umLanes <- function(lanes) {
    real_digests <- guiEntryStateDigests
    kept <- new.env()
    run_env <- environment(guiEntryRunLane)
    assign("guiEntryStateDigests", function(manager, cache) {
        for (name in unique(guiEntryHistory(manager))) {
            key <- paste(kept$lane, name)
            if (!is.null(kept[[key]])) next
            x <- tryCatch(withWorkflowStateScope(manager, function() manager$getState(name)), error = function(e) NULL)
            if (!is.null(x)) kept[[key]] <- umSlots(paste(kept$lane, name), x)
        }
        real_digests(manager, cache)
    }, envir = run_env)
    on.exit(assign("guiEntryStateDigests", real_digests, envir = run_env))
    for (lane in lanes) {
        kept$lane <- lane
        record <- guiEntryRunLane(lane)
        for (key in sort(grep(paste0("^", lane, " "), ls(kept), value = TRUE))) for (line in kept[[key]]) cat("UMS", line, "\n")
        for (step in record$steps) for (name in names(step$artifacts))
            cat("UMA", lane, step$step, name, paste(unlist(step$artifacts[[name]]), collapse = ""), "\n")
        cat("UMD", lane, "steps", length(record$steps), "\n")
    }
}

test_that("probe: unmarked prot lanes by value", {
    # the interface's default for Min Groups Required (2); the fixture's 1 is the approved VAL-1248 difference
    real_settings <- guiEntryProtQcSettings
    env <- environment(guiEntryProtSteps)
    assign("guiEntryProtQcSettings", function() utils::modifyList(real_settings(), list(min_groups = 2)), envir = env)
    on.exit(assign("guiEntryProtQcSettings", real_settings, envir = env))
    umLanes(c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq", "prot_lfq_fragpipe"))
    expect_true(TRUE)
})
