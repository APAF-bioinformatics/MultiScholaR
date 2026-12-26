library(testthat)

# VAL-1259: a column named for a person, an animal or a pairing holds labels, and the analysis page says before Run how
# each column of numbers is used. A formula that does not fit the design is refused on every route. Made-up data only.

.uxfm_design <- function() {
  data.frame(Run = paste0("s", 1:6), group = rep(c("WT", "KO"), each = 3L), Donor = rep(1:3, 2L),
    PatientID = rep(1:3, 2L), donor_id = rep(1:3, 2L), subject.no = rep(1:3, 2L), MOUSE = rep(1:3, 2L),
    pair = rep(1:3, 2L), block = rep(1:3, 2L), animal_id = rep(1:3, 2L), participant = rep(1:3, 2L),
    individual = rep(1:3, 2L), age = c(20, 31, 45, 22, 36, 51), dose = rep(c(0, 1, 2), 2L), time = rep(1:3, 2L),
    weight = c(60.1, 70.2, 80.3, 65.4, 75.5, 85.6), paired_dose = rep(1:3, 2L))
}
.uxfm_units <- c("Donor", "PatientID", "donor_id", "subject.no", "MOUSE", "pair", "block", "animal_id", "participant",
  "individual")
.uxfm_amounts <- c("age", "dose", "time", "weight", "paired_dose")

test_that("columns that name a person, an animal or a pairing are labels; amounts stay numbers", {
  used <- asOmicsDesignLabels(.uxfm_design())
  for (column in .uxfm_units) expect_type(used[[column]], "character")
  for (column in .uxfm_amounts) expect_true(is.numeric(used[[column]]), info = column)
  # an analysis recorded before the rule replays as it ran
  withr::with_options(list(MultiScholaR.design_columns = "as_read"),
    expect_identical(asOmicsDesignLabels(.uxfm_design()), .uxfm_design()))
  expect_identical(omicsDesignNumberLabelColumns(.uxfm_design(), "~ 0 + group + Donor + age"), "Donor")
})

test_that("before Run the page says how each column of numbers will be used", {
  lines <- daPlannedColumnUseLines(.uxfm_design(), "~ 0 + group + Donor + age")
  expect_length(lines, 2L)
  expect_match(lines[[1L]], "'Donor' holds numbers and is used as labels", fixed = TRUE)
  expect_match(lines[[2L]], "'age' is used as a number", fixed = TRUE)
  expect_length(daPlannedColumnUseLines(.uxfm_design(), "~ 0 + group"), 0L)
  expect_length(daPlannedColumnUseLines(.uxfm_design(), "~ 0 + group +"), 0L)
  expect_length(daPlannedColumnUseLines(NULL, "~ 0 + group + age"), 0L)
  output <- new.env()
  bus <- shiny::reactiveValues(design_matrix = .uxfm_design(),
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group + Donor")))
  shiny::testServer(function(input, output, session) {
    registerOmicDaPreRunWarnings(output, bus, "lipidomics", input)
  }, {
    session$flushReact()
    expect_match(output$da_residual_df_lines$html, "'Donor' holds numbers and is used as labels", fixed = TRUE)
    session$setInputs(formula_string = "~ 0 + group + dose")
    expect_match(output$da_residual_df_lines$html, "'dose' is used as a number", fixed = TRUE)
  })
})

test_that("a formula-only save with a formula that does not fit the design is refused (every omic but proteomics)", {
  results <- list(design_matrix = .uxfm_design()[c("Run", "group")], data_cln = list(),
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group + nosuch")))
  seen <- new.env()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) seen$text <- c(seen$text, as.character(ui)),
    .package = "shiny")
  testthat::local_mocked_bindings(compareOmicsDesignResult = function(...) "unchanged",
    omicsDesignCompared = function(...) list(), omicsDesignLaterStates = function(...) "later",
    omicsDesignFormulaChange = function(...) c(from = "~ 0 + group", to = "changed"),
    runOmicsDesignResaveGate = function(...) seen$gate <- TRUE)
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
    for (formula in c("~ 0 + group + nosuch", "~ 0 + group +")) {
      seen$text <- NULL
      results$config_list$deAnalysisParameters$formula_string <- formula
      config <- omicGuiConfig(omic)
      suppressMessages(runOmicsDesignCommit(results, list(state_manager = NULL), list(source_dir = tempdir()), NULL,
        config, session = NULL))
      expect_match(paste(seen$text, collapse = " "), "The design was not saved:", fixed = TRUE, info = omic)
      expect_null(seen$gate)
    }
  }
})

test_that("a proteomics formula-only save with a formula that does not fit the design is refused", {
  seen <- new.env()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) seen$text <- c(seen$text, as.character(ui)),
    .package = "shiny")
  testthat::local_mocked_bindings(compareOmicsDesignResult = function(...) "unchanged",
    omicsDesignCompared = function(...) list(), omicsDesignLaterStates = function(...) "later",
    omicsDesignFormulaChange = function(...) c(from = "~ 0 + group", to = "changed"),
    protDesignStateName = function(...) "raw_data_s4", runOmicsDesignResaveGate = function(...) seen$gate <- TRUE)
  for (formula in c("~ 0 + group + nosuch", "~ 0 + group +")) {
    seen$text <- NULL
    results <- list(design_matrix = .uxfm_design()[c("Run", "group")],
      config_list = list(deAnalysisParameters = list(formula_string = formula)))
    suppressMessages(runProtDesignBuilderObserverShell(results,
      list(state_manager = structure(list(), class = "DIAStateAdapter")), list(source_dir = tempdir()), NULL,
      showProcessingModal = function() NULL, hydrateBuilderResults = function(...) NULL,
      runBuilderSaveFlow = function(...) NULL))
    expect_match(paste(seen$text, collapse = " "), "The design was not saved:", fixed = TRUE)
    expect_null(seen$gate)
  }
})

test_that("a saved proteomics folder whose formula names no column of its design is refused", {
  folder <- withr::local_tempdir()
  utils::write.table(.uxfm_design()[c("Run", "group")], file.path(folder, "design_matrix.tab"), sep = "\t",
    row.names = FALSE, quote = FALSE)
  writeLines("Run\tProtein.Ids", file.path(folder, "data_cln.tab"))
  ini::write.ini(list(globalParameters = list(workflow_type = "LFQ"),
    deAnalysisParameters = list(formula_string = "~ 0 + group + nosuch")), file.path(folder, "config.ini"))
  project <- withr::local_tempdir()
  file.copy(system.file("config", "config.ini", package = "MultiScholaR"), file.path(project, "config.ini"))
  workflow <- new.env()
  expect_error(suppressMessages(loadProtDesignImportedConfigAndTables(workflow, list(source_dir = project),
    file.path(folder, "design_matrix.tab"), file.path(folder, "data_cln.tab"),
    file.path(folder, "contrast_strings.tab"),
    readConfig = function(file) readConfigFile(file, create_workers = FALSE), showNotification = function(...) NULL)),
    "no column named 'nosuch'", fixed = TRUE)
})

# VAL-1258: estimability is judged on the model that is fitted, on the samples that are fitted.

.uxfm_crossed <- function() {
  data.frame(Run = paste0("s", 1:6), group = rep(c("WT", "KO"), each = 3L), stringsAsFactors = FALSE)
}

test_that("a comparison an assay's own samples cannot estimate is refused for that assay, and named", {
  design <- data.frame(Run = paste0("s", 1:8), group = rep(c("WT", "KO"), each = 4L),
    batch = c("a", "a", "b", "b", "a", "a", "b", "b"), stringsAsFactors = FALSE)
  whole <- daSplitEstimableDesign(design, "~ 0 + group + batch", "groupKO-groupWT")
  expect_length(whole$not_estimable, 0L)
  # the assay holds only the WT samples of batch a and the KO samples of batch b
  assay <- daSplitEstimableDesign(design, "~ 0 + group + batch", "groupKO-groupWT",
    samples = c("s1", "s2", "s7", "s8"), sample_column = "Run")
  expect_length(assay$contrasts, 0L)
  named <- daAssayNotEstimable(assay$not_estimable, whole$not_estimable, "lc_pos")
  expect_match(daNotEstimableLines(named), "(assay lc_pos) was not tested", fixed = TRUE)
})

test_that("too many unwanted-variation factors are named as the cause, not the batch", {
  design <- cbind(.uxfm_crossed(), batch = c("a", "b", "a", "b", "a", "b"))
  set.seed(1L)
  for (factor in paste0("W", 1:4)) design[[factor]] <- stats::rnorm(6L)
  split <- daSplitEstimableDesign(design, "~ 0 + group + W1 + W2 + W3 + W4 + batch", "groupKO-groupWT")
  expect_length(split$contrasts, 0L)
  expect_match(split$not_estimable[[1L]]$reason, "4 unwanted-variation factors, too many", fixed = TRUE)
})

for (omic in c("lipid", "metab")) local({
  omic <- omic
  test_that(sprintf("%s: a model with more columns than the samples carry is refused with the factors in it", omic), {
    skip_if_not_installed("limma")
    design <- .uxfm_crossed()
    set.seed(2L)
    w <- matrix(stats::rnorm(30L), 6L, 5L, dimnames = list(design$Run, paste0("W", 1:5)))
    values <- matrix(stats::rnorm(60L, 20), 10L, 6L, dimnames = list(paste0("f", 1:10), design$Run))
    input <- applyOmicsRuvFactorsToDaInput(values, design, "~ 0 + group", "Run",
      list(assay = "a", status = "applied", W = w, not_tested = character()), "a", "group", NULL, "groupKO-groupWT")
    split <- daSplitEstimableDesign(input$design_matrix, input$formula_string, "groupKO-groupWT", NULL, "KO-WT",
      samples = colnames(input$expr_matrix), sample_column = "Run")
    expect_length(split$contrasts, 0L)
  })
})

test_that("a script that tests a comparison the model cannot estimate is warned, and gets its table", {
  design <- data.frame(group = rep(c("WT", "KO"), each = 3L), batch = rep(c("a", "b"), each = 3L),
    replicates = rep(1:3, 2L))
  rownames(design) <- paste0("s", 1:6)
  set.seed(3L)
  values <- matrix(stats::rnorm(60L, 20), 10L, 6L, dimnames = list(paste0("f", 1:10), rownames(design)))
  expect_warning(result <- suppressMessages(runTestsContrasts(values, "KOvsWT=groupKO-groupWT", design,
    "~ 0 + group + batch")), "cannot estimate the comparison(s) KOvsWT", fixed = TRUE)
  expect_length(result$results, 1L)
})

test_that("the reason a run tested nothing stays on the page, once", {
  bus <- shiny::reactiveValues(design_matrix = NULL, config_list = NULL)
  refused <- shiny::reactiveVal("The comparison KO-WT was not tested: it cannot be separated.")
  shiny::testServer(function(input, output, session) {
    registerOmicDaPreRunWarnings(output, bus, "lipidomics", input, function() refused())
  }, {
    session$flushReact()
    expect_match(output$da_residual_df_lines$html, "was not tested", fixed = TRUE)
    refused(character())
    session$flushReact()
    expect_false(grepl("was not tested", paste(output$da_residual_df_lines$html, collapse = ""), fixed = TRUE))
  })
})

test_that("batch and replicate columns, plurals and number endings are labels; rep and plate stay numbers", {
  labels <- c("Batch", "BATCH", "batch_id", "batches", "replicate", "Replicates", "donors", "patient_number", "mice",
    "subject_ids", "blockNo")
  numbers <- c("rep", "plate", "age", "batch_size", "number")
  design <- as.data.frame(stats::setNames(rep(list(1:3), length(c(labels, numbers))), c(labels, numbers)))
  used <- asOmicsDesignLabels(design)
  for (column in labels) expect_type(used[[column]], "character")
  for (column in numbers) expect_true(is.numeric(used[[column]]), info = column)
  expect_match(daPlannedColumnUseLines(design, "~ plate"), "'plate' is used as a number", fixed = TRUE)
})

test_that("a column inside a function is called what the fitted model makes of it: before Run, record and report", {
  design <- .uxfm_design()
  design$plate <- rep(1:2, 3L)
  forms <- list("log2(age)" = "number", "scale(age)" = "number", "I(age/10)" = "number", "poly(age, 2)" = "number",
    "factor(plate)" = "labels")
  for (form in names(forms)) {
    formula <- paste("~ 0 + group +", form)
    column <- all.vars(stats::as.formula(paste("~", form)))
    expected <- if (forms[[form]] == "number") sprintf("'%s' is used as a number, through %s", column, form) else
      sprintf("'%s' holds numbers and is used as labels", column)
    expect_match(daPlannedColumnUseLines(design, formula), expected, fixed = TRUE, info = form)
    record <- daModelResidualDf(design, formula)
    expect_identical(record$number_columns[[1L]]$use, forms[[form]], info = form)
    text <- daResidualDfReportText(list(da_residual_df = record), omicGuiRuvTexts("lipids"), "lipids")
    expect_match(text, expected, fixed = TRUE, info = form)
  }
})

test_that("a model the user does not write is described as fitted, and unused columns are named before Run", {
  bus <- shiny::reactiveValues(design_matrix = .uxfm_design(), state_manager = NULL,
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group + Donor + age")))
  shiny::testServer(function(input, output, session) {
    registerOmicDaPreRunWarnings(output, bus, "transcriptomics", input, fitted = function(manager) "~ 0 + group + W_1")
  }, {
    session$flushReact()
    html <- output$da_residual_df_lines$html
    expect_match(html, "also names 'Donor', 'age'. This analysis does not use them", fixed = TRUE)
    expect_false(grepl("is used as", html, fixed = TRUE))
    expect_match(html, "For the next run", fixed = TRUE)
  })
})

test_that("reasons that end in a full stop are joined without one before the semicolon", {
  expect_identical(joinDaReasons(c("A was not tested: x.", "B was not tested: y.")),
    "A was not tested: x; B was not tested: y.")
})

test_that("a column with a space in its name keeps its degrees of freedom and is described", {
  design <- .uxfm_design()
  design[["Patient age"]] <- c(31, 44, 52, 38, 61, 47)
  formula <- "~ 0 + group + `Patient age`"
  record <- daModelResidualDf(design, formula)
  expect_identical(record$status, "ok", info = record$reason)
  expect_identical(record$residual_df, 3L)
  expect_match(daPlannedColumnUseLines(design, formula), "'Patient age' is used as a number: the model fits",
    fixed = TRUE)
  expect_match(daPlannedColumnUseLines(design, "~ 0 + group + log2(`Patient age`)"),
    "'Patient age' is used as a number, through log2(`Patient age`)", fixed = TRUE)
})

test_that("categories made from a number and a number used twice are described as the model has them", {
  design <- .uxfm_design()
  design$age <- c(31, 44, 52, 38, 61, 47)
  for (form in c("cut(age, 2)", "I(age > 40)")) {
    said <- daPlannedColumnUseLines(design, paste("~ 0 + group +", form))
    expect_match(said, sprintf("'age' is used through %s in the model formula, as categories", form), fixed = TRUE)
    expect_false(grepl("each number is its own level", said, fixed = TRUE), info = form)
  }
  expect_match(daPlannedColumnUseLines(design, "~ 0 + group + age + log2(age)"),
    "'age' is used as a number, as it is and through log2(age)", fixed = TRUE)
})

test_that("unused configuration columns are named before the normalisation has made a model", {
  bus <- shiny::reactiveValues(design_matrix = .uxfm_design(), state_manager = NULL,
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + group + Donor + age")))
  shiny::testServer(function(input, output, session) {
    registerOmicDaPreRunWarnings(output, bus, "transcriptomics", input, fitted = function(manager) NULL)
  }, {
    session$flushReact()
    expect_match(output$da_residual_df_lines$html, "also names 'Donor', 'age'. This analysis does not use them",
      fixed = TRUE)
  })
})

test_that("results fitted with numbered replicates as a measurement are marked from what their record holds", {
  design <- data.frame(Run = letters[1:6], group = rep(c("KO", "WT"), each = 3L), replicates = rep(1:3, 2L))
  old <- list(formula_used = "~ 0 + group + replicates")
  expect_identical(daEarlierNumberColumns(old, design), list(fitted_as_numbers = "replicates"))
  # a record of the label rule, labels held as text, a model without the column, and two numbers (the same model)
  expect_identical(daEarlierNumberColumns(c(old, list(design_columns = "labels")), design), list())
  expect_identical(daEarlierNumberColumns(old, transform(design, replicates = as.character(replicates))), list())
  expect_identical(daEarlierNumberColumns(list(formula_used = "~ 0 + group"), design), list())
  expect_identical(daEarlierNumberColumns(old, transform(design, replicates = rep(c(1L, 2L, 2L), 2L))), list())
  # not knowable: no design, or no formula
  expect_identical(daEarlierNumberColumns(old, NULL), list(fitted_as_numbers_unknown = TRUE))
  expect_identical(daEarlierNumberColumns(list(), design), list(fitted_as_numbers_unknown = TRUE))
})

test_that("the page and the report paragraph say that stored results used replicates as a measurement", {
  model <- list(formula_used = "~ 0 + group + replicates", fitted_as_numbers = list("replicates"))
  words <- "numbers in 'replicates' used as a measurement"
  expect_match(daResidualDfReportText(model, omicGuiRuvTexts("proteins"), "proteins"), words, fixed = TRUE)
  testthat::local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) {
    list(analyses = list(differential_abundance = list(model = model)))
  })
  shown <- paste(as.character(omicDaResidualDfTags(structure(list(), class = "DIAStateAdapter"))), collapse = "")
  expect_match(gsub("&#39;", "'", shown), words, fixed = TRUE)
  # and nothing for a record without the mark
  expect_identical(daResidualDfReportText(list(formula_used = "~ 0 + group"), omicGuiRuvTexts("proteins"), "proteins"), "")
})
