library(testthat)

test_that("ci impact workflow exposes detect-impact and dynamic matrix jobs", {
  workflow <- ci_impact_workflow_text()

  expect_match(workflow, "detect-impact:", fixed = TRUE)
  expect_match(workflow, "Rscript tools/ci/detect-impact.R", fixed = TRUE)
  expect_match(workflow, "module-ci-impacted:", fixed = TRUE)
  expect_match(workflow, "matrix: ${{ fromJSON(needs.detect-impact.outputs.module_matrix) }}", fixed = TRUE)
  expect_match(workflow, "module-ci-browser-impacted:", fixed = TRUE)
  expect_match(workflow, "e2e-impacted:", fixed = TRUE)
  expect_match(workflow, "Rscript tools/ci/run-e2e-ci.R", fixed = TRUE)
  expect_match(workflow, "impact-routing-summary:", fixed = TRUE)
})

test_that("ci impact workflow keeps full nightly and release gates conservative", {
  workflow <- ci_impact_workflow_text()

  expect_match(workflow, "full-gates:", fixed = TRUE)
  expect_match(workflow, "filter = \"^e2e-\"", fixed = TRUE)
  expect_match(workflow, "release-candidate-gate:", fixed = TRUE)
  expect_match(workflow, "test \"${{ needs.full-gates.result }}\" = \"success\"", fixed = TRUE)
})

test_that("ci impact workflow uploads only allowlisted artifact roots", {
  workflow <- ci_impact_workflow_text()

  expected <- c(
    "tests/testthat/_module_ci_artifacts/impact/",
    "tests/testthat/_module_ci_artifacts/full/",
    "tests/testthat/_module_ci_artifacts/release-gate/",
    "tests/testthat/_e2e_artifacts/impact/",
    "tests/testthat/_e2e_artifacts/full/"
  )
  invisible(lapply(expected, function(path) expect_match(workflow, path, fixed = TRUE)))

  forbidden <- c("dev/", "renv/", "renv.lock", ".Rprofile", ".ticket-config.json", "Workbooks/")
  # The `> /dev/null` redirections (VAL-410 family 0) are not artifact paths: strip exactly those before the scan (VAL-712 FS-01).
  scanned <- gsub("> /dev/null", "", workflow, fixed = TRUE)
  expect_false(any(vapply(forbidden, grepl, logical(1), x = scanned, fixed = TRUE)))
  expect_true(grepl("dev/", gsub("> /dev/null", "", "x > /dev/null\n  path: dev/artifacts/", fixed = TRUE), fixed = TRUE))
  expect_true(grepl("dev/", gsub("> /dev/null", "", "x > /dev/null\n  path: ./dev/null_out/", fixed = TRUE), fixed = TRUE))
})
