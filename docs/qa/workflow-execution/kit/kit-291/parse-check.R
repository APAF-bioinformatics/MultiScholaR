# KIT-291: parse every R file of the harness (no evaluation), so that a syntax error is found before a long request. Exits 1 on any error.
files <- c("sim-k291.R", "score-k291.R", "replay-l1.R", "check-cal-structure.R")
base <- "docs/qa/workflow-execution/kit/kit-291"
bad <- 0L
for (f in files) {
    result <- tryCatch({
        parse(file.path(base, f), keep.source = FALSE)
        "ok"
    }, error = function(e) conditionMessage(e))
    cat(sprintf("%s: %s\n", f, result))
    if (!identical(result, "ok")) bad <- bad + 1L
}
quit(save = "no", status = if (bad) 1L else 0L)
