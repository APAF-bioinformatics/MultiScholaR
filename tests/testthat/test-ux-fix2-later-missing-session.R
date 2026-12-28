library(testthat)
library(shiny)

test_that("with no saved session, the load says so and does not first ask about replacing the analysis", {
  module_ci_prot_da_with_globals(code = {
    paths <- module_ci_prot_da_paths()
    dir.create(paths$source_dir, recursive = TRUE)
    da_data <- shiny::reactiveValues(da_results_list = list(a = 1))
    workflow_data <- module_ci_prot_da_workflow()
    captured <- module_ci_prot_da_shiny_mocks()

    testServer(module_ci_prot_da_load_module(da_data, workflow_data, paths), {
      session$setInputs(load_filtered_session = 1)
      session$flushReact()
    })

    expect_null(captured$modal)
    expect_match(paste(vapply(captured$notifications, function(n) n$message, ""), collapse = " "),
      "No exported session data found", fixed = TRUE)
  })
})
