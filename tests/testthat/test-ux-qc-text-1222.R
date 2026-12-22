# UX review 2026-12-22, package qc-text: A8, A11, A17, A21, A22, A23, A24, A25. Fail-first tests for the texts and CSS.

ux_html <- function(tag) paste(as.character(tag), collapse = " ")

test_that("A8 the IQ rollup result text names the samples it dropped", {
  note <- iqRollupDroppedNote(c("S07", "S11"))
  expect_match(note, "2 samples were dropped because they had too few peptides to quantify: S07, S11", fixed = TRUE)
  expect_match(note, "left out of every later step", fixed = TRUE)
  expect_match(iqRollupDroppedNote("S07"), "1 sample was dropped because it had too few peptides", fixed = TRUE)
  expect_identical(iqRollupDroppedNote(character()), "")
})

test_that("A11 the completion sentence is read from a route's last step and 'Pipeline complete!' is gone", {
  text <- paste("Peptide Count Filter Applied Successfully\n", "x\n",
    "\nQuality control is complete: 393 proteins remain. Next: open the Normalization tab.")
  expect_identical(qcCompletionNotice(text), "Quality control is complete: 393 proteins remain. Next: open the Normalization tab.")
  expect_null(qcCompletionNotice("Peptide Count Filter Applied Successfully"))
  for (f in c("R/mod_prot_qc_protein_replicate.R", "R/utils_workflow_dia_qc_rollup.R")) {
    source_text <- paste(readLines(testthat::test_path("..", "..", f), warn = FALSE), collapse = "\n")
    expect_false(grepl("pipeline complete", source_text, ignore.case = TRUE), info = f)
  }
})

test_that("A11 the replicate filter's toast carries the completion sentence", {
  notes <- list()
  workflow <- new.env(parent = emptyenv())
  workflow$state_manager <- new.env(parent = emptyenv())
  workflow$state_manager$current_state <- "protein_intensity_filtered"
  runProteinReplicateFilterApplyObserver(workflow, list(), "group", 4, new.env(), function(...) NULL, "proteomics", "x",
    runApplyStepFn = function(...) list(resultText = "t\n\nQuality control is complete: 400 proteins remain. Next: open the Normalization tab.",
      filteredS4 = NULL),
    updateOutputsFn = function(...) NULL, completeQcStatusFn = function(...) NULL,
    showNotificationFn = function(text, ...) notes[[length(notes) + 1L]] <<- text,
    removeNotificationFn = function(...) NULL, logInfoFn = function(...) NULL, logErrorFn = function(...) NULL)
  expect_true("Quality control is complete: 400 proteins remain. Next: open the Normalization tab." %in% unlist(notes))
})

test_that("A21 a skipped step is announced as skipped with its reason in plain words", {
  fasta <- "Protein Accession Cleanup Skipped\n ===\n Proteins remaining: 5\n Reason: no FASTA file was loaded at import, so proteins keep their original IDs.\n"
  expect_identical(qcSkipNotice("Protein accession cleanup", fasta),
    "Protein accession cleanup was skipped: no FASTA file was loaded at import, so proteins keep their original IDs.")
  imputation <- sprintf("Missing Value Imputation Skipped\n ===\n Skip reason: %s.\n", qcSkipReasonText("technical_replicate_column_not_declared"))
  expect_match(qcSkipNotice("Missing value imputation", imputation), "no technical replicates are marked in the design", fixed = TRUE)
  expect_false(grepl("technical_replicate_column_not_declared", qcSkipNotice("Missing value imputation", imputation)))
  expect_null(qcSkipNotice("Protein accession cleanup", "Protein Accession Cleanup Applied Successfully\n Proteins remaining: 5\n"))
  expect_null(qcSkipNotice("Normalisation", "Between-Sample Normalisation Skipped (none)\n Method: none\n"))
})

test_that("A21 the in-process accession cleanup toast says skipped", {
  notes <- list()
  runProteinAccessionCleanupApplyObserver(new.env(), ";", "mean", new.env(), function(...) NULL, "proteomics", "x",
    runApplyStepFn = function(...) list(cleanupApplied = FALSE,
      resultText = "Protein Accession Cleanup Skipped\n Reason: no FASTA file was loaded at import, so proteins keep their original IDs.\n"),
    updateOutputsFn = function(...) NULL,
    showNotificationFn = function(text, type = "default", ...) notes[[length(notes) + 1L]] <<- list(text = text, type = type),
    removeNotificationFn = function(...) NULL, logInfoFn = function(...) NULL, logErrorFn = function(...) NULL)
  last <- notes[[length(notes)]]
  expect_match(last$text, "was skipped: no FASTA file was loaded", fixed = TRUE)
  expect_identical(last$type, "warning")
})

test_that("A22 A23 A24 A25 the filter descriptions state the rule the code applies", {
  replicate <- ux_html(mod_prot_qc_protein_replicate_ui("r"))
  expect_match(replicate, "Removes every protein that does not have at least 2 values in at least 2 groups.", fixed = TRUE)
  expect_false(grepl("only one replicate", replicate, fixed = TRUE))
  expect_match(replicate, "this step runs on one core", fixed = TRUE)
  expect_false(grepl("Number of cores for parallel processing", replicate, fixed = TRUE))

  peptide <- ux_html(mod_prot_qc_peptide_intensity_ui("p"))
  expect_match(peptide, "keeps only peptides measured at or above the intensity floor in every run", fixed = TRUE)
  expect_false(grepl("missing values in ANY sample", peptide, fixed = TRUE))

  protein <- ux_html(mod_prot_qc_protein_intensity_ui("q"))
  expect_match(protein, "At least this many values in the largest group", fixed = TRUE)
  expect_match(protein, "Smaller groups are held to the same share of missing values", fixed = TRUE)

  dedup <- ux_html(mod_prot_qc_protein_dedup_ui("d"))
  expect_false(grepl("by taking the mean", dedup, fixed = TRUE))
  expect_match(dedup, "combined into one, using the method below (default: mean)", fixed = TRUE)
})

ux_contrast <- function(a, b) {
  lum <- function(hex) {
    v <- strtoi(substring(hex, c(2, 4, 6), c(3, 5, 7)), 16L) / 255
    v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
    sum(v * c(0.2126, 0.7152, 0.0722))
  }
  hi <- max(lum(a), lum(b)); lo <- min(lum(a), lum(b))
  (hi + 0.05) / (lo + 0.05)
}

test_that("A17 the info boxes and help text meet 4.5:1 in both themes and no inline colours remain", {
  css <- paste(readLines(testthat::test_path("..", "..", "R", "app_ui.R"), warn = FALSE), collapse = "\n")
  expect_match(css, "body.dark-mode .qc-info-box", fixed = TRUE)
  expect_match(css, "body.dark-mode .help-block", fixed = TRUE)
  expect_gte(ux_contrast("#e4e4e4", "#1a4a6e"), 4.5)
  expect_gte(ux_contrast("#c8cfd8", "#16213e"), 4.5)
  expect_gte(ux_contrast("#333333", "#f0f0f0"), 4.5)
  expect_gte(ux_contrast("#595959", "#ffffff"), 4.5)
  for (ui in list(mod_prot_qc_peptide_intensity_ui("p"), mod_prot_qc_protein_intensity_ui("q"), mod_prot_qc_protein_cleanup_ui("c"))) {
    html <- ux_html(ui)
    expect_match(html, "qc-info-box", fixed = TRUE)
    expect_false(grepl("background-color: #f", html, fixed = TRUE))
    expect_false(grepl("background-color: #e7f3ff", html, fixed = TRUE))
  }
  expect_false(grepl("#666", ux_html(mod_prot_import_ui("i")), fixed = TRUE))
})

test_that("A44 the proteomics QC tab says what to do until the design is saved, then shows the route's steps", {
  testthat::local_mocked_bindings(
    mod_prot_qc_peptide_ui = function(...) shiny::div("peptide steps"),
    mod_prot_qc_protein_ui = function(...) shiny::div("protein steps"),
    mod_prot_qc_peptide_server = function(...) NULL,
    mod_prot_qc_protein_server = function(...) NULL,
    .package = "MultiScholaR")
  workflow <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA"))
  trigger <- shiny::reactiveVal(FALSE)
  shiny::testServer(mod_prot_qc_server, args = list(workflow_data = workflow, experiment_paths = list(),
      omic_type = "proteomics", experiment_label = "a44", qc_trigger = trigger), {
    session$flushReact()
    before <- paste(as.character(output$dynamic_qc_tabs$html), collapse = " ")
    expect_match(before, "Quality control opens after you import your data and save the design", fixed = TRUE)
    expect_false(grepl("peptide steps", before, fixed = TRUE))
    trigger(TRUE)
    session$flushReact()
    after <- paste(as.character(output$dynamic_qc_tabs$html), collapse = " ")
    expect_match(after, "peptide steps", fixed = TRUE)
  })
})
