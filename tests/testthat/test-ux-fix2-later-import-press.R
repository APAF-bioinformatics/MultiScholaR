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
    expect_match(shell2Html(output$experiment_label_problem), "Type an experiment label", fixed = TRUE)
    session$setInputs(experiment_label = "  ", project_dir = "", confirm_setup = 2)
    session$flushReact()
    expect_null(values$project_base_dir)
    expect_match(shell2Html(output$experiment_label_problem), "Type an experiment label", fixed = TRUE)
    expect_match(shell2Html(output$project_dir_problem), "folder to save the project in", fixed = TRUE)
    expect_identical(list.files(base), character())
  }))
})
