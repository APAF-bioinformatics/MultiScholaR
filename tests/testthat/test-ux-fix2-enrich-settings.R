# study_parameters.txt lists the enrichment's settings from the bus. A second differential analysis sets the enrichment
# back, so the settings of the run on the earlier analysis are not kept.

test_that("a new differential analysis drops the settings of the earlier enrichment run", {
  workflow <- list2env(list(tab_status = list(enrichment_analysis = "complete"), state_manager = NULL,
    enrichment_ui_params = list(q_value_cutoff = 0.05, organism_selected = "9606"),
    enrichment_organism_filter = list(enabled = TRUE)))
  completeDIADaDisplay(new.env(parent = emptyenv()), workflow, list(results = list()))
  expect_null(workflow$enrichment_ui_params)
  expect_null(workflow$enrichment_organism_filter)
  expect_identical(workflow$tab_status$enrichment_analysis, "pending")
})
