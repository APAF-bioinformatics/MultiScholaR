# IA443P1-01 / IA443P1-02 (KIT-443 PRE-1 audit): the test-feature options reach the workers, and the enrichment starts
# on the mapped reference only when a mapping exists.

refmapHtml <- function(tags) as.character(htmltools::renderTags(tags)$html)

refmapOptionsPassed <- function(envir = parent.frame()) {
    withr::local_options(MultiScholaR.reference_mapping = TRUE, MultiScholaR.ruv_design_panel = TRUE, .local_envir = envir)
    root <- withr::local_tempdir(.local_envir = envir)
    request <- file.path(root, "request.rds")
    config <- list(root = root, slice = "x.slice", library = "/library", mode = "gui", policy = list(diagnostic = FALSE))
    list(root = root, request = request, config = config)
}

test_that("the plain launcher gives the worker the session's reference mapping and RUV panel options", {
    run <- refmapOptionsPassed()
    captured <- new.env()
    testthat::local_mocked_bindings(workflowProcessStart = function(unit, command, args, environment, ...)
        captured$environment <- environment, .package = "MultiScholaR")
    workflowLaunchProcess(run$config, "u", "worker", "MultiScholaR:::workflowWorkerMain(commandArgs(TRUE))", run$request, "h", 60)
    expect_identical(captured$environment[["MULTISCHOLAR_OPT_REFERENCE_MAPPING"]], "TRUE")
    expect_identical(captured$environment[["MULTISCHOLAR_OPT_RUV_DESIGN_PANEL"]], "TRUE")
})

test_that("a systemd worker unit is given the same options, and the worker sets them from them", {
    run <- refmapOptionsPassed()
    captured <- NULL
    testthat::local_mocked_bindings(workflowSystemd = function(args, required = TRUE, command = "systemctl") {
        captured <<- args
        invisible(NULL)
    }, .package = "MultiScholaR")
    withr::local_envvar(MSR_BUNDLE = NA)
    workflowLaunchService(run$config, "u.service", "worker", run$request, "h", deadline = 60L)
    expect_true("--setenv=MULTISCHOLAR_OPT_REFERENCE_MAPPING=TRUE" %in% captured)
    expect_true("--setenv=MULTISCHOLAR_OPT_RUV_DESIGN_PANEL=TRUE" %in% captured)
    # What the unit passes is what the worker turns back into the options (a --vanilla process has none).
    withr::local_options(MultiScholaR.reference_mapping = NULL, MultiScholaR.ruv_design_panel = NULL)
    withr::with_envvar(c(MULTISCHOLAR_OPT_REFERENCE_MAPPING = "TRUE", MULTISCHOLAR_OPT_RUV_DESIGN_PANEL = "FALSE"),
        workflowWorkerApplyOptions())
    expect_true(referenceMappingEnabled())
    expect_identical(getOption("MultiScholaR.ruv_design_panel"), FALSE)
})

test_that("no option is passed to a worker when the session has none set", {
    withr::local_options(MultiScholaR.reference_mapping = NULL, MultiScholaR.ruv_design_panel = NULL)
    expect_length(workflowWorkerOptionEnvironment(), 0L)
})

test_that("the enrichment identifier choice starts on the imported accessions; a mapping selects the reference once", {
    withr::local_options(MultiScholaR.reference_mapping = TRUE)
    page <- refmapHtml(mod_omic_enrich_ui("x", omicGuiConfig("proteomics")$enrichment))
    checked <- regmatches(page, gregexpr('<input type="radio" name="x-id_source"[^>]*checked[^>]*>', page))[[1L]]
    expect_length(checked, 1L)
    expect_match(checked, 'value="imported"', fixed = TRUE)
    expect_false(referenceMappingStored(NULL))
    testthat::local_mocked_bindings(readReferenceMapping = function(manager) list(mapping = data.frame(), record = data.frame()))
    expect_true(referenceMappingStored(list()))
    testthat::local_mocked_bindings(readReferenceMapping = function(manager) NULL)
    expect_false(referenceMappingStored(list()))
})
