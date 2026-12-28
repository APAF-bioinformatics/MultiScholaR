# Metabolomics: the record after a Reset or a second run. Setup and purpose: helper-ux-fix2-record-line.R.
library(testthat)

for (omic in "metabolomics") {
    for (case in names(lineCases)) {
        for (route in c("Reset", "run again")) {
            test_that(sprintf("%s: %s (%s): the record is that of the second run alone", omic, case, route), {
                skip_if_not(workflowOwnerCapable())
                settings <- lineCases[[case]]
                project <- lineProject(omic)
                lineRun(project, settings$first)
                if (identical(route, "Reset")) lineReset(project) else
                    lineQuiet(selectWorkflowStateReference(project$owner, paste0(project$prefix, "_qc_complete")))
                da <- lineRun(project, settings$second)
                fresh <- lineProject(project$omic)
                expected_da <- lineRun(fresh, settings$second)
                expect_identical(da, expected_da)
                said <- lineDescription(project$owner)
                expected <- lineDescription(fresh$owner)
                for (field in names(expected)) expect_identical(said[[field]], expected[[field]], info = field)
                said <- lineValues(project)
                expected <- lineValues(fresh)
                for (field in names(expected)) expect_equal(said[[field]], expected[[field]], info = field)
            })
        }
    }

    test_that(sprintf("%s: a Reset with nothing run again records no normalisation", omic), {
        skip_if_not(workflowOwnerCapable())
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        fresh <- lineProject(omic)
        operations <- function(owner) vapply(buildWorkflowAnalysisRecord(owner)$steps, function(step) step$operation, "")
        expect_identical(operations(project$owner), operations(fresh$owner))
    })
}

# ---- a session saved with the steps a Reset left behind, and its stored record ----------------------------------------

for (omic in "metabolomics") {
    test_that(sprintf("%s: a saved session with undone RUV steps loads with the right record; an old record asks for Save", omic), {
        skip_if_not(workflowOwnerCapable())
        sessions <- lineBorrow(c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R"))
        case <- sessions$omicsSessionCase(omic)
        project <- lineProject(omic)
        lineRun(project, lineSettings())
        lineReset(project)
        lineRun(project, lineSettings(ruv = FALSE))
        project$workflow$design_matrix <- project$object@design_matrix
        project$workflow$qc_params <- list(min_pearson_correlation_threshold = 0.5)
        project$workflow[[case$counts_field]] <- list(n = 1L)
        lineQuiet(sessions$omicsSessionExport(case, project$workflow, project$source_dir))
        files <- list.files(project$source_dir, full.names = TRUE)
        files <- files[!dir.exists(files)]
        loaded <- lineQuiet(sessions$omicsParityLoad(case, files, withr::local_tempdir()))
        owner <- loaded$workflow$state_manager
        ran <- function(manager) vapply(buildWorkflowAnalysisRecord(manager)$steps, function(step) step$operation, "")
        expect_identical(ran(owner), ran(project$owner))
        expect_false(any(grepl("_ruv$|_reset$", ran(owner))))
        # The record an earlier version stored names the undone step: Copy and Report then ask for Save again.
        folder <- withr::local_tempdir()
        writeWorkflowAnalysisRecord(owner, file.path(folder, "analysis_record.json"))
        expect_identical(workflowSummarySaveStatus(owner, folder), "current")
        record <- jsonlite::read_json(file.path(folder, "analysis_record.json"), simplifyVector = FALSE)
        record$steps <- c(record$steps, record$steps[length(record$steps)])
        jsonlite::write_json(record, file.path(folder, "analysis_record.json"), auto_unbox = TRUE, null = "null", digits = NA)
        expect_identical(workflowSummarySaveStatus(owner, folder), "changed")
    })
}
