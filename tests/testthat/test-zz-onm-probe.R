library(testthat)

# Diagnostic only (not for merge): the omic-norm module test's scenarios, with the captured outputs themselves written to
# the log, so that two commits can be compared output by output.
test_that("probe: captured norm outputs after each step", {
    skip_if_not(workflowOwnerCapable())
    source_lines <- readLines(testthat::test_path("test-omic-norm-module.R"))
    old <- "outputs = omicNormSha(lapply(stats::setNames(others, others), function(id) guiEntryOutputValue(read(id), root))),"
    at <- which(trimws(source_lines) == old)
    expect_length(at, 1L)
    source_lines[[at]] <- "outputs = probeKeep(step, lapply(stats::setNames(others, others), function(id) read(id)), root),"
    env <- new.env(parent = environment())
    kept <- new.env()
    env$probeKeep <- function(step, values, root) {
        digested <- lapply(values, guiEntryOutputValue, root)
        kept$steps[[step]] <- list(root = root, values = values, digested = digested)
        env$omicNormSha(digested)
    }
    for (e in parse(text = source_lines, keep.source = FALSE)) {
        if (!(is.call(e) && identical(e[[1L]], as.name("test_that")))) eval(e, env)
    }
    # The manual scenario captures nothing before its run: here with a capture first, without and with the tab entry.
    manual <- env$omicNormScenarioSteps("manual")
    scenarios <- list(skip = env$omicNormScenarioSteps("skip"), manual = manual,
        manual_before = c(list(before = function(ctx) ctx$capture("before")), manual),
        manual_tab = c(list(entry = function(ctx) {
            ctx$tab("norm")
            ctx$capture("entry")
        }), manual))
    for (scenario in names(scenarios)) for (omic in c("lipid", "metab")) {
        kept$steps <- list()
        run <- env$omicNormDrive(omic, scenarios[[scenario]])
        for (step in names(run$captures)) cat("\nPROBESHA", omic, scenario, step, run$captures[[step]]$outputs, "\n")
        cat("\nPROBERDS", omic, scenario,
            base64enc::base64encode(memCompress(serialize(kept$steps, NULL, version = 3L), "xz")), "\n")
    }
})
