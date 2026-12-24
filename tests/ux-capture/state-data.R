# Test tooling only: per state of the metabolomics and lipidomics GUI-entry lanes, hash the numeric tables apart from the
# rest of the object, to say whether a changed state digest is changed data or changed records.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
dir.create("ux-out", showWarnings = FALSE)
out <- file.path(normalizePath("ux-out"), "state-data.txt")
setwd("tests/testthat")
Sys.setenv(TESTTHAT = "true")
env <- environment(guiEntryRunLane)
original <- get("guiEntryStateDigests", envir = env)
lane_now <- ""
h <- function(x) substr(digest::digest(x, algo = "sha256"), 1L, 16L)
replacement <- function(manager, ...) {
    for (name in unique(guiEntryHistory(manager))) try({
        s4 <- withWorkflowStateScope(manager, function() manager$getState(name))
        slot <- intersect(c("metabolite_data", "lipid_data"), methods::slotNames(s4))
        if (!length(slot)) next
        assays <- methods::slot(s4, slot)
        cat(sprintf("%s %s data %s args %s argnames %s\n", lane_now, name,
            paste(vapply(assays, function(a) paste0(h(as.data.frame(a)), ":", nrow(a)), ""), collapse = ","),
            h(s4@args), paste(names(s4@args), collapse = ",")), file = out, append = TRUE)
        for (key in names(s4@args)) cat(sprintf("%s %s arg %s %s %s\n", lane_now, name, key, h(s4@args[[key]]),
            substr(paste(deparse(s4@args[[key]]), collapse = " "), 1L, 300L)), file = out, append = TRUE)
    })
    original(manager, ...)
}
assign("guiEntryStateDigests", replacement, envir = env)
for (lane in c("metab_lc", "metab_gc", "metab_combined", "lipid_canonical")) {
    lane_now <- lane
    try(invisible(guiEntryRunLane(lane)))
}
