# Third audit of the DA lane, adapted when the correlation filter was made to refuse a threshold that would remove every
# sample: the refusal is asserted through the real filter, and 'no samples left' on the state an earlier version saved.

correlationObject <- function(groups = rep(c("ctrl", "treat"), each = 3L)) {
  runs <- paste0(groups, "_", stats::ave(seq_along(groups), groups, FUN = seq_along))
  set.seed(11L, kind = "Mersenne-Twister", normal.kind = "Inversion")
  values <- matrix(stats::rnorm(30L * length(runs), 20, 2), 30L, dimnames = list(NULL, runs))
  methods::new("ProteinQuantitativeData",
    protein_quant_table = data.frame(Protein.Ids = sprintf("P%02d", 1:30), values, check.names = FALSE),
    protein_id_column = "Protein.Ids",
    design_matrix = data.frame(Run = runs, group = groups, tech_rep_group = runs),
    sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = list())
}

# What an earlier version saved when its filter removed every sample: the identifier column and the design as it was.
emptiedByAnEarlierVersion <- function() {
  object <- correlationObject()
  object@protein_quant_table <- object@protein_quant_table[, "Protein.Ids", drop = FALSE]
  object
}

for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT", "FRAGPIPE")) {
  test_that(paste("the real correlation filter at 1 is refused: table, design and history unchanged,", type), {
    fixture <- protNormCoreOwner()
    manager <- fixture$manager
    object <- correlationObject()
    manager$saveState("protein_replicate_filtered", object, list(), "correlation input")
    manager$workflow_type <- type
    source <- getDIAStateReference(manager)
    history <- manager$.context$snapshot$state_history
    state <- manager$current_state
    refusal <- "A correlation threshold of 1 would remove all 6 samples, so nothing was changed"
    withDIAStateScope(manager, function() {
      expect_error(protNormCoreQuiet(computeDIAReferenceCorrelation(manager, source, "group", 1)), refusal,
        class = "omics_correlation_empty")
      pairs <- runSavedOperation(manager, diaPearsonPairsOperation(), source, diaPearsonPairsParameters("group"))$value
      expect_error(protNormCoreQuiet(filterSamplesByProteinCorrelationThreshold(object,
        pearson_correlation_per_pair = pairs, min_pearson_correlation_threshold = 1)), refusal,
        class = "omics_correlation_empty")
    })
    expect_identical(getDIAStateReference(manager), source)
    expect_identical(manager$current_state, state)
    expect_identical(manager$.context$snapshot$state_history, history)
    kept <- manager$getState(state)
    expect_identical(kept@protein_quant_table, object@protein_quant_table)
    expect_identical(kept@design_matrix, object@design_matrix)
  })
}

test_that("a saved table with no sample column, from an earlier version, is 'no samples left'", {
  saved <- emptiedByAnEarlierVersion()
  expect_identical(ncol(saved@protein_quant_table), 1L)
  expect_identical(nrow(saved@design_matrix), 6L)
  expect_true(omicDaNoSamples(saved))
})

for (type in c("DIA", "DIA_LIMPA", "LFQ", "TMT", "FRAGPIPE")) {
  test_that(paste("no sample left in a saved state: status and Run name the filter,", type), {
    saved <- emptiedByAnEarlierVersion()
    metadata <- c(stats::setNames(lapply(methods::slotNames(saved), function(name) methods::slot(saved, name)),
      methods::slotNames(saved)), list(dimensions = list(columns = names(saved@protein_quant_table))))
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

# Not covered by the refusal (it is for zero samples only): what the analysis says when one group or one sample is left.
test_that("one group or one sample left: the proteomics analysis names the group column", {
  contrasts <- data.frame(contrasts = "grouptreat-groupctrl")
  for (groups in list(rep("ctrl", 3L), "ctrl")) {
    expect_error(validateProtDaModelAndContrasts(correlationObject(groups), "~ 0 + group", contrasts),
      "Differential analysis formula variable 'group' has a single level in the design; a model term needs at least two", fixed = TRUE)
  }
  shown <- tryCatch(validateProtDaModelAndContrasts(correlationObject(rep(c("ctrl", "other"), each = 3L)), "~ 0 + group",
    contrasts), error = conditionMessage)
  cat("\n[one compared group gone]", paste(as.character(shown), collapse = " | "), "\n")
  expect_type(shown, "character")
})

test_that("a table that keeps one sample, a peptide table and an assay object are not 'no samples left'", {
  filtered <- emptiedByAnEarlierVersion()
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
  expect_identical(press(manager), "No data is loaded yet. Finish the Normalisation tab, then come back here.")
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
  errors <- "Lipidomics differential abundance formula cannot produce a model matrix: contrasts can be applied only to factors with 2 or more levels"
  contrasts <- data.frame(contrasts = "groupKO-groupWT")
  expect_match(omicsDaPlainGroupErrors(errors, design, "group", contrasts), "^Only one group has samples [(]'WT'[)]")
  design$group <- c("WT", "RES")
  missing <- "Lipidomics differential analysis contrast 'groupKO-groupWT' references terms absent from the model matrix: groupKO"
  expect_identical(omicsDaPlainGroupErrors(missing, design, "group", contrasts), paste("The comparison 'groupKO-groupWT'",
    "needs group 'KO', which has no sample. Groups with samples: 'RES' and 'WT'. Change the comparison on the Design tab,",
    "or keep samples of that group in the earlier steps."))
  other <- "Lipidomics differential abundance formula cannot produce a model matrix: object 'batch' not found"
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
