library(testthat)

# The design import's plain messages are one message at its end; outside an import each is shown as before.
test_that("plain messages are kept during a design import and said once at its end", {
  session <- shiny::MockShinySession$new()
  shown <- list()
  notify <- function(ui, ...) shown[[length(shown) + 1L]] <<- ui
  shiny::withReactiveDomain(session, {
    protDesignImportNote("A.", notify = notify)
    expect_identical(shown, list("A."))
    shown <- list()
    startProtDesignImportNotes()
    protDesignImportNote("B.", notify = notify)
    protDesignImportNote("C.", notify = notify)
    expect_length(shown, 0L)
    sayProtDesignImportNotes(notify)
    expect_identical(shown, list("B. C."))
    shown <- list()
    protDesignImportNote("D.", notify = notify)
    expect_identical(shown, list("D."))
  })
})
