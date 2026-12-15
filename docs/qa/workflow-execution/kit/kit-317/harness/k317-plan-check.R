# KIT-317 7.4 request-generation check: every option cell's `baseline_run` is in the same generated plan.
# Usage (package root): Rscript <this file> requests <request.json>...    each counted.R script's groups (opts, n2, designb, bd, bdn2) hold `none`
#                       Rscript <this file> plan <plan.tsv>...            a cell plan (plan-format.md): every baseline_run is the `none` run of the same set, unit, variant, design
# Exit 1 with class k317_baseline_not_in_plan on the first refusal. The request generator calls it on every generated request before it writes any.
source("docs/qa/workflow-execution/kit/kit-317/harness/k317-harness-lib.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2L || !a[[1L]] %in% c("requests", "plan")) { cat("usage: k317-plan-check.R requests|plan <file>...\n"); quit(status = 1L) }
for (f in a[-1L]) {
    tryCatch({
        if (a[[1L]] == "requests") k317CheckRequestBaselines(jsonlite::read_json(f, simplifyVector = FALSE))
        else k317CheckBaselineInPlan(utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "", comment.char = "", check.names = FALSE))
        cat("ok", basename(f), "\n")
    }, k317_harness_error = function(e) { cat("REFUSED", basename(f), class(e)[[1L]], conditionMessage(e), "\n"); quit(status = 1L) })
}
