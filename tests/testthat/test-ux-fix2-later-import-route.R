library(testthat)

test_that("a loaded session's DIA-NN workflow is put on the Import tab", {
  sent <- list()
  local_mocked_bindings(updateRadioButtons = function(session, inputId, ..., selected = NULL) {
    sent[[length(sent) + 1L]] <<- c(inputId, selected)
  }, .package = "shiny")
  owner <- function(type) structure(list(workflow_type = type), class = "DIAStateAdapter")
  for (type in c("DIA", "DIA_LIMPA", "TMT", "LFQ")) followProtLoadedRoute(NULL, owner(type))
  followProtLoadedRoute(NULL, NULL)
  expect_identical(sent, list(c("dia_route", "DIA"), c("dia_route", "DIA_LIMPA")))
})
