# macOS has no installed application: the helper that places a unit's TMPDIR, and R's own start-up, in a spaced folder.
code <- parse("R/utils_workflow_execution.R", encoding = "UTF-8")
for (e in code) if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
    as.character(e[[2L]])[1L] %in% c("workflowUnitScratch", "createWorkflowUnitScratch", "workflowPlainLauncher")) eval(e)
rscript <- file.path(R.home("bin"), "Rscript")
start <- function(scratch) suppressWarnings(system2(rscript, c("--vanilla", "-e", shQuote("cat(tempdir())")),
    env = paste0("TMPDIR=", shQuote(scratch)), stdout = TRUE, stderr = TRUE))
for (name in c("Analyse data", "Analyse  my donn\u00e9es \u00e9")) {
    folder <- file.path(normalizePath(tempdir()), name, "request")
    dir.create(file.path(folder, "worker-scratch"), recursive = TRUE)
    before <- start(file.path(folder, "worker-scratch"))
    cat("UXSPACES macOS, the base's location:", before, "\n")
    for (config in list(list(launcher = "process"), list())) {
        scratch <- createWorkflowUnitScratch(config, folder, "worker")
        after <- start(scratch)
        cat("UXSPACES macOS, the new location:", scratch, "->", after, "\n")
        stopifnot(any(grepl("contains space", before)), is.null(attr(after, "status")), !grepl("[[:space:]]", after))
    }
}
cat("UXSPACES-RESULT macOS: passed\n")
