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
    expect_match(output$da_residual_df_lines$html, "&#39;Donor&#39; holds numbers and is used as labels", fixed = TRUE)
    session$setInputs(formula_string = "~ 0 + group + dose")
    expect_match(output$da_residual_df_lines$html, "&#39;dose&#39; is used as a number", fixed = TRUE)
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
