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
  fasta <- "Protein Accession Cleanup Skipped\n ===\n Proteins remaining: 5\n Reason: this project has no usable FASTA file (none was loaded, or it could not be read), so proteins keep their original IDs.\n"
  expect_identical(qcSkipNotice("Protein accession cleanup", fasta),
    "Protein accession cleanup was skipped: this project has no usable FASTA file (none was loaded, or it could not be read), so proteins keep their original IDs.")
  imputation <- sprintf("Missing Value Imputation Skipped\n ===\n Skip reason: %s.\n", qcSkipReasonText("technical_replicate_column_not_declared"))
  expect_match(qcSkipNotice("Missing value imputation", imputation), "no technical replicates are marked in the design", fixed = TRUE)
  expect_false(grepl("technical_replicate_column_not_declared", qcSkipNotice("Missing value imputation", imputation)))
  expect_null(qcSkipNotice("Protein accession cleanup", "Protein Accession Cleanup Applied Successfully\n Proteins remaining: 5\n"))
  expect_identical(qcSkipNotice("between-sample normalisation", "Between-Sample Normalisation Skipped (none)\n Method: none\n"),
    "Between-sample normalisation was skipped: the method is None (the default for this route), so the values are carried unchanged.")
  expect_identical(qcSkipNotice("missing value imputation", "Missing Value Imputation Skipped\n Skip reason: x.\n"),
    "Missing value imputation was skipped: x.")
})

test_that("A21 the in-process accession cleanup toast says skipped", {
  notes <- list()
  runProteinAccessionCleanupApplyObserver(new.env(), ";", "mean", new.env(), function(...) NULL, "proteomics", "x",
    runApplyStepFn = function(...) list(cleanupApplied = FALSE,
      resultText = "Protein Accession Cleanup Skipped\n Reason: this project has no usable FASTA file (none was loaded, or it could not be read), so proteins keep their original IDs.\n"),
    updateOutputsFn = function(...) NULL,
    showNotificationFn = function(text, type = "default", ...) notes[[length(notes) + 1L]] <<- list(text = text, type = type),
    removeNotificationFn = function(...) NULL, logInfoFn = function(...) NULL, logErrorFn = function(...) NULL)
  last <- notes[[length(notes)]]
  expect_match(last$text, "was skipped: this project has no usable FASTA file", fixed = TRUE)
  expect_identical(last$type, "message")
})

test_that("A22 A23 A24 A25 the filter descriptions state the rule the code applies", {
  replicate <- ux_html(mod_prot_qc_protein_replicate_ui("r"))
  # G1-29: the number of groups is the Protein Intensity Filter's "Min Groups Required".
  expect_match(replicate, "at least as many groups as 'Min Groups Required' on the Protein Intensity Filter tab (2 unless you change it there)", fixed = TRUE)
  expect_match(replicate, "Control proteins you supplied are kept if they have any value.", fixed = TRUE)
  expect_false(grepl("only one replicate", replicate, fixed = TRUE))
  expect_match(replicate, "this step runs on one core", fixed = TRUE)
  expect_false(grepl("Number of cores for parallel processing", replicate, fixed = TRUE))

  peptide <- ux_html(mod_prot_qc_peptide_intensity_ui("p"))
  expect_match(peptide, "keeps only peptides measured at or above the intensity threshold set below in every run", fixed = TRUE)
  expect_false(grepl("missing values in ANY sample", peptide, fixed = TRUE))

  protein <- ux_html(mod_prot_qc_protein_intensity_ui("q"))
  expect_match(protein, "At least this many values in the largest group", fixed = TRUE)
  expect_match(protein, "Smaller groups are held to the same share of missing values", fixed = TRUE)
  expect_match(protein, "A group smaller than this number needs every value", fixed = TRUE)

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

# The colour a CSS rule sets: the rule is the text from `start` to the next closing brace.
ux_css_colour <- function(css, start, property) {
  pos <- regexpr(start, css, fixed = TRUE)
  stopifnot(pos > 0)
  rule <- substring(css, pos, pos + regexpr("}", substring(css, pos), fixed = TRUE) - 1L)
  m <- regmatches(rule, regexec(paste0("(^|[ ;{])", property, ": (#[0-9a-fA-F]{6})"), rule))[[1]]
  stopifnot(length(m) == 3L)
  m[[3]]
}

test_that("A17 the info boxes, help text and the RUV skip box meet 4.5:1 in both themes, read from the CSS", {
  css <- paste(readLines(testthat::test_path("..", "..", "R", "app_ui.R"), warn = FALSE), collapse = "\n")
  dark_box <- ux_css_colour(css, "body.dark-mode .box,", "background-color")
  info <- "body.dark-mode .qc-info-box,"
  expect_gte(ux_contrast(ux_css_colour(css, info, "color"), ux_css_colour(css, info, "background-color")), 4.5)
  expect_gte(ux_contrast(ux_css_colour(css, "body.dark-mode .help-block,", "color"), dark_box), 4.5)
  expect_gte(ux_contrast(ux_css_colour(css, ".qc-info-box {", "color"), ux_css_colour(css, ".qc-info-box {", "background-color")), 4.5)
  expect_gte(ux_contrast(ux_css_colour(css, ".help-text-muted {", "color"), "#ffffff"), 4.5)
  skip_box <- "body.dark-mode div[style*='background-color: #fff3cd']"
  skip_bg <- ux_css_colour(css, paste0(skip_box, " {"), "background-color")
  expect_gte(ux_contrast(ux_css_colour(css, paste0(skip_box, " h5,"), "color"), skip_bg), 4.5)
  # The box itself is unchanged markup (the rule matches its inline colour).
  expect_match(paste(readLines(testthat::test_path("..", "..", "R", "mod_omic_norm_panels.R"), warn = FALSE), collapse = "\n"),
    "background-color: #fff3cd", fixed = TRUE)
  for (ui in list(mod_prot_qc_peptide_intensity_ui("p"), mod_prot_qc_protein_intensity_ui("q"), mod_prot_qc_protein_cleanup_ui("c"))) {
    html <- ux_html(ui)
    expect_match(html, "qc-info-box", fixed = TRUE)
    expect_false(grepl("background-color: #f", html, fixed = TRUE))
    expect_false(grepl("background-color: #e7f3ff", html, fixed = TRUE))
  }
  expect_false(grepl("#666", ux_html(mod_prot_import_ui("i")), fixed = TRUE))
})

test_that("A11 A21 the managed step's toast text carries the completion or skip sentence, in sentence case", {
  expect_identical(qcStepOutcomeNotice("protein accession cleanup", "Protein Accession Cleanup Skipped\n Reason: nothing to do.\n")$text,
    "Protein accession cleanup was skipped: nothing to do.")
  expect_true(qcStepOutcomeNotice("protein accession cleanup", "Protein Accession Cleanup Skipped\n Reason: nothing to do.\n")$skipped)
  expect_identical(qcStepOutcomeNotice("peptide count filter", "x\n\nQuality control is complete: 3 proteins remain. Next: open the Normalization tab.")$text,
    "Quality control is complete: 3 proteins remain. Next: open the Normalization tab.")
  expect_identical(qcStepOutcomeNotice("q-value filter", "Q-value filter applied\n")$text, "q-value filter applied successfully")
})

test_that("A44 the proteomics QC tab says what to do until the design is saved, then shows the route's steps", {
  testthat::local_mocked_bindings(
    mod_prot_qc_peptide_ui = function(...) shiny::div("peptide steps"),
    mod_prot_qc_protein_ui = function(...) shiny::div("protein steps"),
    mod_prot_qc_peptide_server = function(...) NULL,
    mod_prot_qc_protein_server = function(...) NULL,
    .package = "MultiScholaR")
  workflow <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA"))
  trigger <- shiny::reactiveVal(NULL)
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
