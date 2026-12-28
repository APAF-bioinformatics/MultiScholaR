# After the comparisons are edited on the design, the result views describe the run: they offer what it tested, show no
# R error, and the run itself still takes the design's comparisons.

.uxc_manifest <- function() list(schema = "dia.da_results.v1",
  contrasts = data.frame(contrasts = "groupKO-groupWT", friendly_names = "groupKO-groupWT", full_format = "KO_vs_WT=groupKO-groupWT"),
  results = list("groupKO-groupWT" = list()), parameters = list(qvalue = 0.05, lfc = 0))

test_that("proteomics' result lists offer the tested comparisons, not the design's", {
  offered <- list()
  local_mocked_bindings(updateSelectInput = function(session, inputId, ..., choices = NULL, selected = NULL)
    offered[[inputId]] <<- choices, .package = "shiny")
  values <- NULL
  module <- function(id) shiny::moduleServer(id, function(input, output, session) {
    values <<- shiny::reactiveValues(da_results_list = NULL, contrasts_available = "groupKO-groupWT")
    da_server_init_handlers(input, output, session, values,
      shiny::reactiveValues(state_manager = NULL, contrasts_tbl = NULL), shiny::reactive("none"))
  })
  shiny::testServer(module, {
    session$flushReact()
    expect_identical(unname(offered$volcano_contrast), "groupKO-groupWT")
    values$da_results_list <- .uxc_manifest()
    values$contrasts_available <- c("groupWT-groupKO", "groupKO-groupXX")
    session$flushReact()
    for (id in c("volcano_contrast", "heatmap_contrast", "table_contrast"))
      expect_identical(unname(offered[[id]]), "groupKO-groupWT", label = id)
  })
})

test_that("a comparison the results do not hold stops the views quietly, with no R error", {
  results <- .uxc_manifest()
  quiet <- function(view) expect_s3_class(tryCatch(view, error = identity), "shiny.silent.error")
  local_mocked_bindings(diaGuiProteinKey = function(...) "Protein.Ids", diaRunLfcCutoff = function(...) 0)
  quiet(diaDaVolcanoGlimmaView(results, "groupWT-groupKO", 0.05, NULL, tempdir()))
  quiet(diaDaStaticVolcanoView(results, "groupWT-groupKO", 0.05, 0, TRUE, 10))
  quiet(diaDaHeatmapView(list(da_results_list = results), "groupWT-groupKO", 50, "ward.D2", "euclidean", "both", "row",
    "RdBu", FALSE, 0.05, "none", 3, 10, 5, TRUE))
  quiet(diaDaResultsTableView(results, "groupWT-groupKO", "all", 0.05, 0, 25, new.env()))
  quiet(diaDaSummaryStatsView(results, "groupWT-groupKO", 0.05, 0))
  expect_identical(daTestedComparisons(results), "groupKO-groupWT")
  expect_null(daTestedComparisons(NULL))
})

test_that("transcriptomics' interactive volcano finds the tested comparison by its name", {
  results <- list(contrasts_results = list(counts = list(results = list("KO_vs_WT=groupKO-groupWT" =
    list(qlf = NULL, top_table = data.frame(W = 1, PValue = 0.5))))))
  # the rank test's entry is found, so its own plain refusal is raised; a miss would return NULL in silence
  expect_error(trxVolcanoWidget(results, "KO_vs_WT", "counts"), class = "trx_volcano_unavailable")
  expect_error(trxVolcanoWidget(results, "KO_vs_WT=groupKO-(groupWT)", "counts"), class = "trx_volcano_unavailable")
  expect_null(trxVolcanoWidget(results, "WT_vs_KO", "counts"))
})
