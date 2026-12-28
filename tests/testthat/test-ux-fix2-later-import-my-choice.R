library(testthat)

test_that("an input changed away and back to the loaded value is no longer the load's", {
  server <- function(input, output, session) {
    tab <- shiny::reactiveValues()
    trackSessionFilled(input, tab)
  }
  shiny::testServer(server, {
    tab$session_filled <- list(a = 0.1, b = "x")
    session$setInputs(a = 0.05, b = "x")
    expect_identical(names(tab$session_filled), c("a", "b"))
    session$setInputs(a = 0.1)
    session$setInputs(a = 0.2)
    session$setInputs(a = 0.1)
    expect_identical(tab$session_filled, list(b = "x"))
  })
})
