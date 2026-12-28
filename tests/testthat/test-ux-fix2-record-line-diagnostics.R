# The RUV diagnostics page. Setup and purpose: helper-ux-fix2-record-line.R.
library(testthat)

# ---- the RUV diagnostics page: before and after "Compute", the page's products and the record's section ----------------

for (omic in c("lipidomics", "metabolomics")) {
    for (case in list(list(first = lineSettings(ruv = FALSE), second = lineSettings(k = 2L, declared = TRUE)),
        list(first = lineSettings(declared = TRUE), second = lineSettings(ruv = FALSE)),
        list(first = lineSettings(declared = TRUE), second = lineSettings(k = 2L, declared = TRUE)))) {
        test_that(sprintf("%s: diagnostics, RUV %s %s then %s %s: page and record are those of the second run alone", omic,
            case$first$ruv, case$first$k, case$second$ruv, case$second$k), {
            skip_if_not(workflowOwnerCapable())
            project <- lineProject(omic)
            lineCompute(project)
            lineRun(project, case$first)
            lineCompute(project)
            lineReset(project)
            at_reset <- lineCompute(project)
            lineRun(project, case$second)
            after <- lineCompute(project)
            fresh <- lineProject(omic)
            expected_reset <- lineCompute(fresh)
            lineRun(fresh, case$second)
            expected <- lineCompute(fresh)
            # At the Reset the project holds both parts from its start; a new one has both after its second request.
            expect_equal(at_reset$shuffle, expected_reset$shuffle, info = "at the Reset")
            for (part in c("cheap", "shuffle")) {
                expect_equal(after[[part]], expected[[part]], info = paste("after the second run,", part))
            }
        })
    }
}
