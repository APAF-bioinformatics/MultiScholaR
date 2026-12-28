# A proteomics design saved without comparisons: the differential analysis compares every pair of groups, and enrichment
# tests those comparisons (before, it stopped with "Missing contrasts_tbl or design_matrix required ...").

test_that("enrichment runs on the comparisons of a design saved without any, with the same results", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("clusterProfiler")
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  annotations <- goPropAnnotate(goPropT7Raw(), withr::local_tempdir())
  run <- function(saved) {
    root <- withr::local_tempdir(.local_envir = parent.frame())
    utils::capture.output(out <- suppressMessages(suppressWarnings(
      goPropRunProject(root, annotations, saved_comparisons = saved))))
    out
  }
  with_table <- run(TRUE)
  without <- run(FALSE)
  results <- function(x) goPropRunEvidence(x$state, x$paths$pathway_dir)
  expect_identical(results(without)$tables, results(with_table)$tables)
})

test_that("the tab finds the comparisons of the finished differential analysis when the design holds none", {
  tested <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A")
  bus <- shiny::reactiveValues(contrasts_tbl = NULL, da_analysis_results_list = list(contrasts = tested))
  table <- resolveProtEnrichContrastsTable(bus)
  expect_identical(table, tested)
  expect_identical(resolveProtEnrichRawContrastName("B_vs_A", table)$rawContrastName, "groupB-groupA")
  expect_null(resolveProtEnrichContrastsTable(shiny::reactiveValues(contrasts_tbl = NULL)))
})
