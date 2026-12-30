# G1-42: "Save Workflow Arguments" in a session that never held a normalised table (a project opened again) is refused
# before the earlier integration file is removed. Made-up folders, the app's own state owner.
laterSave <- function(omic, restarted = FALSE, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    dirs <- list(base_dir = root, source_dir = file.path(root, "scripts", omic),
        integration_dir = file.path(root, "integration"), results_dir = file.path(root, "results", omic),
        results_summary_dir = file.path(root, "results_summary", omic))
    for (d in unlist(dirs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    input_dir <- file.path(dirs$integration_dir, omic)
    dir.create(input_dir)
    writeLines("{\"earlier\": true}", file.path(input_dir, INTEGRATION_INPUT_MANIFEST))
    bus <- shiny::reactiveValues(tab_status = list(session_summary = "pending"))
    if (restarted) bus$analysis_restart <- 1L
    seen <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(omicSummaryNotify = function(message, type = "message", duration = NULL)
        seen$text <- c(seen$text, message), .env = env)
    utils::capture.output(suppressMessages(suppressWarnings(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = stats::setNames(list(dirs), omic), omic_type = omic, experiment_label = "later",
            workflow_data = bus, config = omicGuiConfig(omic)$summary), {
            workflow_data$state_manager <- createWorkflowSessionOwner(workflow_data, dirs, session, omic_type = omic)
            session$setInputs(experiment_label = "later", description = "")
            session$setInputs(save_workflow_args = 1L)
        }))))
    list(dirs = dirs, input = file.path(input_dir, INTEGRATION_INPUT_MANIFEST), said = seen$text)
}

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
    test_that(paste("G1-42: a Save with no table leaves the earlier integration file:", omic), {
        run <- laterSave(omic)
        expect_identical(readLines(run$input), "{\"earlier\": true}")
        expect_false(file.exists(file.path(run$dirs$source_dir, "study_parameters.txt")))
        expect_identical(sum(grepl("No normalisation has been run in this ", run$said,
            fixed = TRUE)), 1L)
        expect_false(any(grepl("was removed", run$said, fixed = TRUE)))
        expect_identical(sum(grepl("The file for the integration on disk is the earlier one, written ", run$said,
            fixed = TRUE)), 1L)
        expect_identical(sum(grepl("This Save wrote none.", run$said, fixed = TRUE)), 1L)
    })
    test_that(paste("G1-42: after a new import in the same window the earlier file is still removed:", omic), {
        expect_false(file.exists(laterSave(omic, restarted = TRUE)$input))
    })
}
