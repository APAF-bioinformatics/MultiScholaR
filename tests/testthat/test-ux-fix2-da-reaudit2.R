# Third audit of the DA lane: a correlation filter that removes every sample, with the real filter.

emptiedByTheRealFilter <- function() {
  runs <- paste0(rep(c("ctrl_", "treat_"), each = 3L), 1:3)
  set.seed(11L, kind = "Mersenne-Twister", normal.kind = "Inversion")
  values <- matrix(stats::rnorm(30L * 6L, 20, 2), 30L, dimnames = list(NULL, runs))
  object <- methods::new("ProteinQuantitativeData",
    protein_quant_table = data.frame(Protein.Ids = sprintf("P%02d", 1:30), values, check.names = FALSE),
    protein_id_column = "Protein.Ids",
    design_matrix = data.frame(Run = runs, group = rep(c("ctrl", "treat"), each = 3L), tech_rep_group = runs),
    sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = list())
  pairs <- utils::combn(runs, 2L)
  correlations <- data.frame(Run.x = pairs[1L, ], Run.y = pairs[2L, ], pearson_correlation = 0.5)
  suppressWarnings(suppressMessages({
    utils::capture.output(filtered <- filterSamplesByProteinCorrelationThreshold(object,
      pearson_correlation_per_pair = correlations, min_pearson_correlation_threshold = 1))
  }))
  filtered
}

test_that("the real correlation filter at 1 leaves a design with no sample column, and that is 'no samples left'", {
  filtered <- emptiedByTheRealFilter()
  expect_identical(ncol(filtered@protein_quant_table), 1L)
  expect_identical(nrow(filtered@design_matrix), 6L)
  expect_true(omicDaNoSamples(filtered))
})

for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT", "FRAGPIPE")) {
  test_that(paste("no sample left after the real filter: status and Run name the filter,", type), {
    filtered <- emptiedByTheRealFilter()
    metadata <- c(stats::setNames(lapply(methods::slotNames(filtered), function(name) methods::slot(filtered, name)),
      methods::slotNames(filtered)), list(dimensions = list(columns = names(filtered@protein_quant_table))))
    metadata$protein_quant_table <- NULL
    testthat::local_mocked_bindings(readDIAStateGuiMetadata = function(...) metadata,
      workflowSessionRunningStep = function(...) NULL, protNormRuvPendingForDa = function(...) TRUE)
    manager <- new.env()
    manager$workflow_type <- type
    manager$current_state <- "correlation_filtered"
    blocker <- shiny::isolate(omicDaPluginRunBlocker(list(state_manager = manager)))
    expect_match(blocker, "^No samples are left: the correlation filter removed all of them")
    texts <- c(status_not_ready = "[NOT READY] No data is loaded yet.", contrasts_none = "None.")
    expect_match(diaDaStatusView(FALSE, "B-A", texts, FALSE, blocker), "removed all of them", fixed = TRUE)
  })
}

test_that("a table that keeps one sample, a peptide table and an assay object are not 'no samples left'", {
  filtered <- emptiedByTheRealFilter()
  filtered@protein_quant_table$ctrl_1 <- 1
  expect_false(omicDaNoSamples(filtered))
  peptide <- list(design_matrix = data.frame(Run = "a"), protein_id_column = "Protein.Ids", sample_id = "Run",
    peptide_sequence_column = "Stripped.Sequence", dimensions = list(columns = c("Protein.Ids", "Run", "quantity")))
  expect_false(omicDaNoSamples(peptide))
  for (omic in c("lipid", "metab")) {
    object <- omicsDaContrastsFixture(omic)
    slot <- if (omic == "lipid") "lipid_data" else "metabolite_data"
    assays <- methods::slot(object, slot)
    assays$pos <- assays$pos[, 1:2]
    methods::slot(object, slot, check = FALSE) <- assays
    expect_false(omicDaNoSamples(object), label = omic)
  }
})

test_that("the run handler names the empty table before the RUV step, and after an Undo says what the status says", {
  press <- function(manager) {
    notes <- character()
    testthat::local_mocked_bindings(
      showNotification = function(ui, ...) {
        notes <<- c(notes, as.character(ui))
        "id"
      }, removeNotification = function(...) NULL, .package = "shiny")
    testthat::local_mocked_bindings(installWorkflowManagedStep = function(...) list(apply = function(...) NULL),
      workflowSessionApplication = function(session) NULL, getDIAActiveManager = function() NULL,
      withDIAStateScope = function(manager, operation) operation(), protNormRuvPendingForDa = function(...) TRUE,
      protDaNoSamplesText = function(manager) if (identical(manager$current_state, "correlation_filtered")) "No samples.",
      .package = "MultiScholaR")
    module <- function(id) shiny::moduleServer(id, function(input, output, session) {
      da_server_run_analysis_handler(input, output, session, session$ns, shiny::reactiveValues(),
        shiny::reactiveValues(state_manager = manager), list())
    })
    utils::capture.output(shiny::testServer(module, session$setInputs(run_da_analysis = 1)))
    notes
  }
  manager <- structure(list(workflow_type = "DIA_LIMPA", current_state = "correlation_filtered"), class = "DIAStateAdapter")
  expect_identical(press(manager), "No samples.")
  manager$current_state <- "protein_dpc_quant"
  expect_identical(press(manager), "No data is loaded yet. Finish the Normalization tab, then come back here.")
  expect_match(omicGuiConfig("proteomics")$da$texts[["status_not_ready"]], "No data is loaded yet", fixed = TRUE)
})

test_that("values before normalisation are kept when one side holds the identifier as a number", {
  long <- data.frame(Protein.Ids = c("100000", "200000"), numerator = "B", denominator = "A", raw.s1.B = 0, raw.s2.A = 0)
  before <- list(id_column = "Protein.Ids", table = data.frame(Protein.Ids = c(100000, 200000), s1 = 1:2, s2 = 3:4))
  out <- labelProtDaBeforeColumns(long, before, "Protein.Ids")
  expect_null(out$reason)
  expect_identical(out$table$log2_before_normalisation.s1.B, 1:2)
})

test_that("one group left, or a missing group, is said in plain words with the group names", {
  design <- data.frame(Run = c("a", "b"), group = c("WT", "WT"))
  errors <- "Lipidomics DA formula cannot produce a model matrix: contrasts can be applied only to factors with 2 or more levels"
  contrasts <- data.frame(contrasts = "groupKO-groupWT")
  expect_match(omicsDaPlainGroupErrors(errors, design, "group", contrasts), "^Only one group has samples [(]'WT'[)]")
  design$group <- c("WT", "RES")
  missing <- "Lipidomics DA contrast 'groupKO-groupWT' references terms absent from the model matrix: groupKO"
  expect_identical(omicsDaPlainGroupErrors(missing, design, "group", contrasts), paste("The comparison 'groupKO-groupWT'",
    "needs group 'KO', which has no sample. Groups with samples: 'RES' and 'WT'. Change the comparison on the Design tab,",
    "or keep samples of that group in the earlier steps."))
  other <- "Lipidomics DA formula cannot produce a model matrix: object 'batch' not found"
  expect_identical(omicsDaPlainGroupErrors(other, design, "group", contrasts), other)
})

test_that("lipids and metabolites: the refusal before the correlation filter stays until it is closed", {
  durations <- list()
  testthat::local_mocked_bindings(omicDaRunData = function(...) list(refusal = "no_data"),
    omicDaFilterPending = function(...) TRUE)
  testthat::local_mocked_bindings(showNotification = function(ui, action = NULL, duration = 5, ...) {
    durations <<- c(durations, list(duration))
  }, .package = "shiny")
  da <- list(model = list(editable = FALSE), texts = c(status_waiting = "Finish."), source = list(no_data = "No data."))
  suppressMessages(runOmicDaAnalysis(list(), NULL, list(), list(), list(), da, list()))
  expect_identical(durations, list(NULL))
})
