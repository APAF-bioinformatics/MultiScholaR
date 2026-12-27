# Re-audit of the DA lane: saved states with no sample left, the status beside finished results, numbers as identifiers in
# an older project, and two refusals in plain words.

test_that("proteomics with no sample left: Run names the correlation filter and what to do", {
  testthat::local_mocked_bindings(readDIAStateGuiMetadata = function(...) list(design_matrix = data.frame(Run = character())),
    workflowSessionRunningStep = function(...) NULL)
  manager <- new.env()
  manager$workflow_type <- "DIA_LIMPA"
  manager$current_state <- "correlation_filtered"
  expect_match(shiny::isolate(omicDaPluginRunBlocker(list(state_manager = manager))),
    "^No samples are left: the correlation filter removed all of them")
})

test_that("the proteomics status says why Run is grey, beside finished results and instead of 'no data'", {
  texts <- c(status_waiting = "Waiting.", status_not_ready = "[NOT READY] No data is loaded yet.", contrasts_none = "None.")
  blocker <- "Not ready yet: finish the Normalization tab first."
  done <- diaDaStatusView(TRUE, c("B-A"), texts, TRUE, blocker)
  expect_match(done, "Analysis Complete", fixed = TRUE)
  expect_match(done, "[NOT READY] Finish the Normalization tab first.", fixed = TRUE)
  pending <- protDaCorrelationPendingText()
  expect_identical(diaDaStatusView(FALSE, c("B-A"), texts, FALSE, pending), sub("^Not ready yet: finish", "[NOT READY] Finish", pending))
  # before the import, a step's own blocker does not hide that there is no data
  expect_identical(diaDaStatusView(FALSE, c("B-A"), texts, FALSE, "Compute the covariates."), texts[["status_not_ready"]])
  expect_no_match(diaDaStatusView(TRUE, c("B-A"), texts, TRUE, NULL), "NOT READY")
})

test_that("an assay with no result for the comparison is said so, not 'Could not generate'", {
  long <- data.frame(comparison = "B-A", friendly_name = "B vs A", assay = c("pos", "neg"), logFC = c(1, NA),
    raw_pvalue = c(0.01, NA))
  ui <- function(assay) paste(as.character(omicDaVolcanoGlimmaUi(list(da_long = long), "B-A", assay, 0.05,
    function(...) NULL)), collapse = " ")
  expect_match(ui("neg"), "Assay &#39;neg&#39; has no result for B-A|Assay 'neg' has no result for B-A")
  expect_match(ui("pos"), "Could not generate Glimma plot")
})

# The identifier columns of an older saved state: numbers, which the normalisation would write as 1e+05.
numberIds <- function(n) seq.int(100000L, by = 100000L, length.out = n)

for (omic in c("lipid", "metab")) {
  test_that(paste("an older state with numbers as identifiers is normalised with the identifiers as written,", omic), {
    binding <- if (omic == "lipid") lipidomicsDeclarationBinding else metabolomicsDeclarationBinding
    object <- omicsDaContrastsFixture(omic)
    id <- methods::slot(object, binding$id_slot)
    assays <- lapply(methods::slot(object, binding$data_slot), function(table) {
      table[[id]] <- numberIds(nrow(table))
      table
    })
    methods::slot(object, binding$data_slot, check = FALSE) <- assays
    store <- list(checkpoint = function(x, name, from = NULL) x)
    value <- suppressMessages(omicsLog2Operation(binding)$kernel(object, list(offset = 1), store))
    for (table in methods::slot(value$final, binding$data_slot)) {
      expect_identical(table[[id]][1:3], c("100000", "200000", "300000"))
    }
  })
}

test_that("an older proteomics state with numbers as identifiers is normalised with the identifiers as written", {
  set.seed(5L)
  runs <- kit172Design()$Run
  values <- matrix(stats::rnorm(60L * length(runs), 20, 1), 60L, dimnames = list(NULL, runs))
  table <- data.frame(Protein.Ids = numberIds(60L), values, check.names = FALSE)
  object <- methods::new("ProteinQuantitativeData", protein_quant_table = data.frame(Protein.Ids = as.character(table$Protein.Ids),
      values, check.names = FALSE), protein_id_column = "Protein.Ids", design_matrix = kit172Design(), sample_id = "Run",
    group_id = "group", technical_replicate_id = "tech_rep_group", args = list())
  methods::slot(object, "protein_quant_table", check = FALSE) <- table
  methods::slot(object, "protein_id_table", check = FALSE) <- data.frame(Protein.Ids = table$Protein.Ids)
  parameters <- list(norm_method = "cyclicloess", ruv_mode = "skip", auto_percentage_min = 1, auto_percentage_max = 20,
    separation_metric = "max_difference", k_penalty_weight = 0.5, adaptive_k_penalty = TRUE, ruv_percentage = 10,
    ruv_k = 1L, grouping = "group")
  value <- suppressWarnings(suppressMessages(diaNormalizationOperation()$kernel(object, parameters,
    list(checkpoint = function(x, name, from = NULL) x))))
  ids <- value$normalized@protein_quant_table$Protein.Ids
  expect_true(is.character(ids))
  expect_true(all(c("100000", "200000") %in% ids))
  # the accession table follows, so that a later join of the two tables does not meet numbers and text
  expect_type(value$normalized@protein_id_table$Protein.Ids, "character")
})

test_that("lipids and metabolites: a press before the correlation filter step names that step, as the status does", {
  notes <- character()
  testthat::local_mocked_bindings(omicDaRunData = function(...) list(refusal = "no_data"),
    omicDaFilterPending = function(...) TRUE)
  testthat::local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, ui), .package = "shiny")
  da <- list(model = list(editable = FALSE), texts = c(status_waiting = "Finish the Normalization tab."),
    source = list(no_data = "No data loaded."))
  suppressMessages(runOmicDaAnalysis(list(), NULL, list(), list(), list(), da, list()))
  expect_identical(notes, "Finish the Normalization tab.")
})
