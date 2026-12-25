# probe: every leaf of each entry lane's record, to compare the head with staging outside the run.
gdLeaves <- function(x, path) {
    if (is.list(x) && length(x)) {
        names_x <- names(x)
        if (is.null(names_x)) names_x <- as.character(seq_along(x))
        for (i in seq_along(x)) gdLeaves(x[[i]], paste0(path, "/", names_x[[i]]))
    } else {
        value <- gsub("[\r\n\t]+", " ", paste(format(unlist(x), digits = 17), collapse = "|"))
        cat("GD\t", path, "\t", digest::digest(x), "\t", substr(value, 1L, 600L), "\n", sep = "")
    }
}
gdLanes <- function(lanes, tag) {
    for (lane in lanes) {
        record <- guiEntryRunLane(lane)
        steps <- guiEntryComparable(record)
        for (step in names(steps)) gdLeaves(steps[[step]], paste(tag, lane, step, sep = "/"))
        cat("GDD", tag, lane, length(steps), "\n")
    }
}

test_that("probe: entry records prot2", {
    real_settings <- guiEntryProtQcSettings
    env <- environment(guiEntryProtSteps)
    assign("guiEntryProtQcSettings", function() utils::modifyList(real_settings(), list(min_groups = 2)), envir = env)
    on.exit(assign("guiEntryProtQcSettings", real_settings, envir = env))
    gdLanes(c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq", "prot_lfq_fragpipe"), "mg2")
    expect_true(TRUE)
})
