# The window's own export is not "already open" once the differential analysis has been run again with other settings.

test_that("a run with another significance threshold is not the saved session", {
  directory <- withr::local_tempdir()
  jsonlite::write_json(list(archive = "a.msdia.tar"), file.path(directory, "filtered_session_latest.json"),
    auto_unbox = TRUE)
  context <- new.env()
  context$snapshot <- list(da_results = list(qvalue = 0.05))
  manager <- structure(list(.context = context), class = "DIAStateAdapter")
  testthat::local_mocked_bindings(withWorkflowStateScope = function(manager, operation) operation(),
    getWorkflowStateReference = function(...) list(entity_id = "table"),
    resolveDIAStateValue = function(context, reference) list(parameters = list(qvalue = reference$qvalue, lfc = 0,
      formula = "~ 0 + group")))
  bus <- list(state_manager = manager, design_matrix = data.frame(Run = "r1", group = "a"), contrasts_tbl = NULL,
    config_list = list())
  context$session_export_mark <- list(archive = "a.msdia.tar",
    content = omicsSessionOpenContent(manager, bus), da = trxSessionDaSettings(manager),
    project = omicsSessionProjectState(list(source_dir = directory)))
  expect_true(omicsSessionFileIsOpen(bus, NULL, list(source_dir = directory)))
  # run again with the same settings: still the same
  context$snapshot$da_results <- list(qvalue = 0.05)
  expect_true(omicsSessionFileIsOpen(bus, NULL, list(source_dir = directory)))
  context$snapshot$da_results <- list(qvalue = 0.01)
  expect_false(omicsSessionFileIsOpen(bus, NULL, list(source_dir = directory)))
  # an export made before any run holds no settings to differ from
  context$session_export_mark$da <- list()
  expect_true(omicsSessionFileIsOpen(bus, NULL, list(source_dir = directory)))
})
