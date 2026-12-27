# The differential analysis' arguments on the state (study_parameters.txt prints them) describe the last run.

uxaCommit <- function(fixture, contrasts, q = 0.05) {
  workflow <- new.env(parent = emptyenv())
  table <- data.frame(contrasts = sub("-", " - ", contrasts), friendly_names = contrasts, full_format = contrasts,
    stringsAsFactors = FALSE)
  withDIAStateScope(fixture$manager, function() {
    commitDIADaArguments(fixture$manager, list(da_q_val_thresh = q, treat_lfc_cutoff = 0, formula_string = "~ 0 + group"),
      workflow, table, "Protein.Group")
    readDIAStateMetadata(fixture$manager)$data$slots$args
  })
}

test_that("the recorded comparisons and thresholds are those of the last differential analysis", {
  skip_if_not(workflowOwnerCapable())
  fixture <- protNormCoreOwner()
  first <- uxaCommit(fixture, "groupB-groupA")
  expect_identical(first$differentialAbundanceAnalysis$contrasts_tbl$contrasts, "groupB-groupA")
  # Only the comparisons change: the settings of the page are the same.
  changed <- uxaCommit(fixture, "groupA-groupB")
  expect_identical(changed$differentialAbundanceAnalysis$contrasts_tbl$contrasts, "groupA-groupB")
  several <- uxaCommit(fixture, c("groupA-groupB", "groupB-groupA"))
  expect_identical(several$differentialAbundanceAnalysis$contrasts_tbl$contrasts, c("groupA-groupB", "groupB-groupA"))
  expect_identical(several$differentialAbundanceAnalysisHelper, several$differentialAbundanceAnalysis)
  stricter <- uxaCommit(fixture, "groupA-groupB", q = 0.01)
  expect_identical(stricter$differentialAbundanceAnalysis$da_q_val_thresh, 0.01)
  expect_null(stricter$differentialAbundanceAnalysisHelper)
})

test_that("the same differential analysis again leaves the state as it was", {
  skip_if_not(workflowOwnerCapable())
  fixture <- protNormCoreOwner()
  uxaCommit(fixture, "groupB-groupA")
  before <- getWorkflowStateReference(fixture$manager)$entity_id
  uxaCommit(fixture, "groupB-groupA")
  expect_identical(getWorkflowStateReference(fixture$manager)$entity_id, before)
})
