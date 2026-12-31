# A proteomics run of a design saved without comparisons (made before 29 Dec 2026) compared every pair of groups, and
# enrichment tests those comparisons (before, it stopped with "Missing contrasts_tbl or design_matrix required ...").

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
  localOldNoComparisonRun("groupB-groupA")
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

test_that("a comparison saved after the differential analysis leaves enrichment running with the same results", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("clusterProfiler")
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  annotations <- goPropAnnotate(goPropT7Raw(), withr::local_tempdir())
  run <- function(saved_after) {
    root <- withr::local_tempdir(.local_envir = parent.frame())
    utils::capture.output(out <- suppressMessages(suppressWarnings(
      goPropRunProject(root, annotations, saved_after = saved_after))))
    out
  }
  extra <- data.frame(contrasts = c("groupB-groupA", "groupC-groupA"), full_format = c("B_vs_A=groupB-groupA",
    "C_vs_A=groupC-groupA"), friendly_names = c("B_vs_A", "C_vs_A"), stringsAsFactors = FALSE)
  results <- function(x) goPropRunEvidence(x$state, x$paths$pathway_dir)
  expect_identical(results(run(extra))$tables, results(run(NULL))$tables)
})

test_that("the line under the status names each saved comparison that is left out, and why", {
  tested <- data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT")
  saved <- data.frame(contrasts = c("groupKO-groupWT", "groupHT-groupWT", "groupWT-groupKO"),
    friendly_names = c("KO_vs_WT", "HT_vs_WT", "WT_vs_KO"))
  manifest <- list(contrasts = tested, model = list(not_estimable = list(list(comparison = "HT_vs_WT",
    reason = "the difference between HT and WT cannot be separated from the batch"))))
  expect_identical(strsplit(omicEnrichLeftOutText(saved, manifest), "\n", fixed = TRUE)[[1L]], c(
    "Not included: HT_vs_WT. The model cannot test it: the difference between HT and WT cannot be separated from the batch.",
    paste("Not included: WT_vs_KO. It has not been analysed yet: press 'Run differential abundance' on the",
      "Differential abundance tab to include it.")))
  before_accept <- list(contrasts = tested, not_estimable = manifest$model$not_estimable)
  expect_identical(omicEnrichLeftOutText(saved, before_accept), omicEnrichLeftOutText(saved, manifest))
  expect_null(omicEnrichLeftOutText(saved[1L, ], manifest))
  expect_null(omicEnrichLeftOutText(NULL, manifest))
  expect_null(omicEnrichLeftOutText(saved, NULL))
})

test_that("the results of a comparison are found after other comparisons are saved on Design", {
  made_with <- data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT")
  terms <- data.frame(term_id = "GO:1")
  seen <- new.env()
  local_mocked_bindings(
    resolveProtEnrichSelectedContrastResults = function(selected, all_results, contrasts_tbl) {
      seen$table <- contrasts_tbl
      list(found = FALSE)
    },
    restoreOmicEnrichRun = function(...) NULL, .package = "MultiScholaR")
  shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
    tab <- shiny::reactiveValues(analysis_complete = TRUE, da_results_data = list(contrasts = made_with),
      all_enrichment_results = list("groupKO-groupWT" = list(gprofiler_results = terms)))
    saved <- shiny::reactiveValues(contrasts_tbl = data.frame(contrasts = "groupHT-groupWT", friendly_names = "HT_vs_WT"))
    registerOmicEnrichSelectedContrastObserver(input, tab, saved, list())
  }), {
    session$setInputs(selected_contrast = "KO_vs_WT")
    expect_identical(seen$table, made_with)
  })
})
