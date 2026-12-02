# KIT-286: parse every R file of the instrument before the series starts; any error stops with exit status 1.
files <- list.files("docs/qa/workflow-execution/kit/kit-286", pattern = "[.]R$", full.names = TRUE)
failed <- 0L
for (f in files) {
    result <- tryCatch({ parse(f); "ok" }, error = function(e) conditionMessage(e))
    cat(sprintf("parse %s: %s\n", f, result))
    if (!identical(result, "ok")) failed <- failed + 1L
}
if (failed) quit(status = 1L)
