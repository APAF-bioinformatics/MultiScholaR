library(testthat)

# Continue in the setup window with a box left empty says what is missing under the box and starts nothing.
for (expression in parse(testthat::test_path("test-ux-fix2-shell.R"), keep.source = FALSE)) {
  if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}

test_that("Continue with an empty label or folder says which box is empty and creates nothing", {
  shell2Harness()
  base <- withr::local_tempdir()
  withr::with_options(list(multischolar.test_mode = TRUE), testServer(app_server, {
    shell2Start(session, "lipidomics", base, label = "")
    expect_null(values$project_base_dir)
    expect_match(shell2Html(output$experiment_label_problem), "Continue did nothing: type a name for the experiment.", fixed = TRUE)
    session$setInputs(experiment_label = "  ", project_dir = "", confirm_setup = 2)
    session$flushReact()
    expect_null(values$project_base_dir)
    expect_match(shell2Html(output$experiment_label_problem), "Continue did nothing: type a name for the experiment.", fixed = TRUE)
    expect_match(shell2Html(output$project_dir_problem), "folder to save the project in", fixed = TRUE)
    expect_identical(list.files(base), character())
  }))
})

test_that("an emptied path box says once what is still chosen, and keeps it", {
  said <- character()
  state <- new.env(parent = emptyenv())
  taken <- NULL
  take <- function(text) syncChooserTypedPath(text, state, current = function() taken,
    accept = function(path) taken <<- path, "dir", session = shiny::MockShinySession$new(), typedId = "box",
    resolveFn = function(typed, ...) list(ok = TRUE, path = typed),
    notifyFn = function(ui, ...) said <<- c(said, ui))
  take("")
  expect_length(said, 0L)
  take("/data/study")
  take("")
  take("")
  expect_identical(taken, "/data/study")
  expect_length(said, 1L)
  expect_match(said, "still chosen: /data/study", fixed = TRUE)
})
