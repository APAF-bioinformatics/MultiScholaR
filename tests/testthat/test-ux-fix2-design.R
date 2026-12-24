# Repairs of the Design page from the 2026-12-24 UX audit (lane "design").

uxFix2CaptureEvents <- function(env = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$events <- character()
    add <- function(event) seen$events <- c(seen$events, event)
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default", duration = 5, id = NULL) {
            add(sprintf("note[%s|%s|%s]: %s", type, if (is.null(duration)) "NULL" else duration, id %||% "",
                paste(as.character(ui), collapse = " ")))
            invisible(NULL)
        },
        removeNotification = function(id, ...) add(paste("remove_note:", id)),
        showModal = function(ui, ...) add("modal"),
        removeModal = function(...) add("remove_modal"),
        .package = "shiny", .env = env)
    seen
}


uxFix2Contrasts <- function() {
  data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT", full_format = "KO_vs_WT=groupKO-groupWT",
    stringsAsFactors = FALSE)
}

test_that("G1-33 a design saved without comparisons leaves none to reopen", {
  payload <- module_ci_lipid_design_payload()
  source_dir <- withr::local_tempdir()
  results <- payload[c("design_matrix", "data_cln", "contrasts_tbl")]
  writeOmicsDesignArtifacts(source_dir, results, payload$column_mapping, NULL)
  path <- file.path(source_dir, "contrast_strings.tab")
  expect_identical(readLines(path), "groupKO-groupWT")
  results$contrasts_tbl <- uxFix2Contrasts()[0, ]
  writeOmicsDesignArtifacts(source_dir, results, payload$column_mapping, NULL)
  expect_null(readOmicsDesignImportContrasts(path))

  # Proteomics and the standalone applet write the same file.
  testthat::local_mocked_bindings(writeDIADesignTable = function(...) invisible(NULL),
    resolveDIAOwnedValue = function(value, owner) value)
  writeLines("groupKO-groupWT", path)
  persistProtDesignBuilderArtifacts(list(design_matrix = payload$design_matrix, contrasts_tbl = NULL,
    config_list = list()), list(), source_dir)
  expect_false(file.exists(path))
  writeLines("groupKO-groupWT", path)
  suppressMessages(writeDesignAppletResult(list(design_matrix = payload$design_matrix, contrasts_tbl = NULL), NULL,
    source_dir, file.path(source_dir, "design_matrix_results.rds")))
  expect_false(file.exists(path))
})

# The lipid builder with a saved design that lacks RES_1 and RES_2, as after a save that removed them.
uxFix2Builder <- function(code, existing = NULL) {
  payload <- module_ci_lipid_design_payload(kind = "two_group", layout = "lc_pair")
  env <- environment()
  shiny::testServer(mod_lipid_design_builder_server, args = list(data_tbl = function() payload$data_cln,
    config_list = shiny::reactive(payload$config_list), column_mapping = shiny::reactive(payload$column_mapping),
    existing_design_matrix = existing), {
    session$flushReact()
    eval(code, list2env(list(session = session, output = output), parent = environment()))
  })
}

uxFix2Reset <- function(session, scope, n) {
  session$setInputs(reset_scope = scope)
  session$setInputs(confirm_reset = n)
}

test_that("G1-39 All changes and a new import list every imported sample again", {
  saved <- module_ci_lipid_design_matrix("two_group")
  short <- saved[!saved$Run %in% "KO_2", ]
  uxFix2Builder(quote({
    # The saved, shorter design: the sample left out is listed, without a group.
    expect_setequal(design_matrix()$Run, c("WT_1", "WT_2", "KO_1", "KO_2"))
    expect_identical(design_matrix()$group[design_matrix()$Run == "KO_2"], NA_character_)
    uxFix2Reset(session, "all", 1L)
    expect_setequal(design_matrix()$Run, c("WT_1", "WT_2", "KO_1", "KO_2"))
    expect_true(all(is.na(design_matrix()$group)))
    expect_identical(removed_samples(), character(0))
  }), existing = shiny::reactive(short))
})

test_that("P-4 each reset changes exactly what its question lists", {
  uxFix2Builder(quote({
    session$setInputs(selected_runs = c("WT_1", "WT_2"), factor1_select = "WT", factor2_select = "",
      factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
    session$setInputs(sample_to_rename = "WT_1", new_sample_name = "ctrl_1", rename_sample = 1L)
    session$setInputs(samples_to_remove = "KO_2", remove_samples = 1L)
    uxFix2Reset(session, "sample_names", 1L)
    expect_setequal(design_matrix()$Run, c("WT_1", "WT_2", "KO_1", "KO_2"))
    expect_identical(design_matrix()$group[design_matrix()$Run == "WT_1"], "WT")
    expect_identical(removed_samples(), "KO_2")
    expect_true("WT_1" %in% names(resolveWorkflowOwnedValue(data_cln_reactive(), NULL)$LCMS_Pos))
    uxFix2Reset(session, "factors", 2L)
    expect_true(all(is.na(design_matrix()$group)))
    expect_identical(removed_samples(), "KO_2")
  }))
})

test_that("P-4 Undo changes since the last save restores the saved design, renames included", {
  uxFix2Builder(quote({
    session$setInputs(selected_runs = c("WT_1", "WT_2"), factor1_select = "WT", factor2_select = "",
      factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
    session$setInputs(selected_runs = c("KO_1", "KO_2"), factor1_select = "KO", assign_metadata = 2L)
    session$setInputs(sample_to_rename = "WT_1", new_sample_name = "ctrl_1", rename_sample = 1L)
    session$setInputs(contrast_group1 = "KO", contrast_group2 = "WT", add_contrast = 1L)
    session$setInputs(formula_string = "~ 0 + group", save_results = 1L)
    saved <- shiny::isolate(session$returned())
    session$userData$omics_design_saved_lipidomics <- function() list(design_matrix = saved$design_matrix,
      contrasts_tbl = saved$contrasts_tbl, config_list = saved$config_list)
    session$setInputs(sample_to_rename = "ctrl_1", new_sample_name = "x", rename_sample = 2L)
    session$setInputs(samples_to_remove = "KO_2", remove_samples = 1L)
    uxFix2Reset(session, "last_save", 1L)
    expect_setequal(design_matrix()$Run, c("ctrl_1", "WT_2", "KO_1", "KO_2"))
    expect_identical(design_matrix()$group[design_matrix()$Run == "ctrl_1"], "WT")
    expect_identical(removed_samples(), character(0))
    expect_true("ctrl_1" %in% names(data_cln_reactive()$LCMS_Pos))
    expect_identical(nrow(contrasts()), 1L)
  }))
})

test_that("G2-12 a renamed sample is saved under its new name, reopens, and saves again", {
  payload <- module_ci_lipid_design_payload(kind = "two_group", layout = "lc_pair")
  workflow <- module_ci_lipid_design_workflow(payload)
  paths <- module_ci_lipid_design_paths()
  config <- omicGuiConfig("lipidomics")
  saved <- NULL
  shiny::testServer(mod_lipid_design_builder_server, args = list(data_tbl = function() payload$data_cln,
    config_list = shiny::reactive(payload$config_list), column_mapping = shiny::reactive(payload$column_mapping)), {
    session$flushReact()
    session$setInputs(selected_runs = c("WT_1", "WT_2"), factor1_select = "WT", factor2_select = "",
      factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
    session$setInputs(selected_runs = c("KO_1", "KO_2"), factor1_select = "KO", assign_metadata = 2L)
    session$setInputs(sample_to_rename = "WT_1", new_sample_name = "ctrl_1", rename_sample = 1L)
    session$setInputs(formula_string = "~ 0 + group", save_results = 1L)
    saved <<- shiny::isolate(session$returned())
  })
  shiny::withReactiveDomain(shiny::MockShinySession$new(),
    runOmicsDesignCommit(saved, workflow, paths, NULL, config))
  expect_setequal(workflow$design_matrix$Run, c("ctrl_1", "WT_2", "KO_1", "KO_2"))
  expect_setequal(workflow$column_mapping$sample_columns, c("ctrl_1", "WT_2", "KO_1", "KO_2"))
  mapping <- jsonlite::read_json(file.path(paths$source_dir, "column_mapping.json"), simplifyVector = TRUE)
  expect_true("ctrl_1" %in% mapping$sample_columns)

  # Reopened in the same session: the imported tables still hold WT_1.
  shiny::testServer(mod_lipid_design_builder_server, args = list(data_tbl = function() payload$data_cln,
    config_list = shiny::reactive(payload$config_list),
    column_mapping = shiny::reactive(workflow$column_mapping),
    existing_design_matrix = shiny::reactive(workflow$design_matrix)), {
    session$flushReact()
    expect_setequal(design_matrix()$Run, c("ctrl_1", "WT_2", "KO_1", "KO_2"))
    expect_identical(design_matrix()$group[design_matrix()$Run == "ctrl_1"], "WT")
    expect_true("ctrl_1" %in% names(data_cln_reactive()$LCMS_Pos))
    session$setInputs(formula_string = "~ 0 + group", save_results = 1L)
    again <- shiny::isolate(session$returned())
    expect_setequal(again$design_matrix$Run, c("ctrl_1", "WT_2", "KO_1", "KO_2"))
    uxFix2Reset(session, "sample_names", 1L)
    session$setInputs(save_results = 2L)
    expect_identical(shiny::isolate(session$returned())$sample_renames, character(0))
  })
  expect_setequal(omicsDesignRenamedMapping(workflow$column_mapping, character(0))$sample_columns,
    payload$column_mapping$sample_columns)
})

test_that("G2-19 a rename to an existing or empty name changes nothing (lipidomics, metabolomics, transcriptomics)", {
  uxFix2Builder(quote({
    before <- design_matrix()
    session$setInputs(sample_to_rename = "WT_1", new_sample_name = "WT_2", rename_sample = 1L)
    expect_identical(design_matrix(), before)
    session$setInputs(samples_to_transform = c("WT_1", "WT_2"), transform_mode = "before_underscore",
      range_start = 1, range_end = 1, bulk_rename = 1L)
    expect_identical(design_matrix(), before)
    expect_identical(renames(), character(0))
    expect_true(all(c("WT_1", "WT_2") %in% names(data_cln_reactive()$LCMS_Pos)))
  }))
})

test_that("G2-30 three factors reopen and import with all their labels; groups alone give their names", {
  design <- module_ci_lipid_design_matrix("two_group")
  design$factor2 <- rep(c("male", "female"), 2L)
  design$factor3 <- rep(c("day1", "day2"), each = 2L)
  uxFix2Builder(quote({
    expect_true(all(c("day1", "day2") %in% factors()))
  }), existing = shiny::reactive(design))
  initial <- list(design_matrix = design, sample_names = design$Run)
  adopted <- adoptOmicsDesignImport(initial, list(design_matrix = design))
  expect_true(all(c("day1", "day2", "male", "WT") %in% adopted$factors))

  bare <- design[, c("Run", "group", "replicates")]
  uxFix2Builder(quote({
    expect_setequal(factors(), c("WT", "KO"))
  }), existing = shiny::reactive(bare))
  expect_setequal(adoptOmicsDesignImport(initial, list(design_matrix = bare))$factors, c("WT", "KO"))
})

test_that("G1-05 transcriptomics shows its fixed model read-only, and no typed or saved formula stops the run", {
  config <- omicGuiConfig("transcriptomics")
  html <- as.character(htmltools::renderTags(mod_omic_design_builder_ui("b", config))$html)
  expect_false(grepl("b-formula_string", html, fixed = TRUE))
  expect_match(html, "In transcriptomics the model is set for you: one average per group", fixed = TRUE)
  expect_false(grepl("Formula only", html, fixed = TRUE))

  payload <- module_ci_lipid_design_payload(layout = "gc")
  shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() payload$data_cln,
    config_list = shiny::reactive(module_ci_lipid_design_config("~ 0 + batch + group")),
    column_mapping = shiny::reactive(payload$column_mapping), config = config), {
    session$flushReact()
    session$setInputs(selected_runs = c("WT_1", "WT_2"), factor1_select = "WT", factor2_select = "",
      factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
    session$setInputs(selected_runs = c("KO_1", "KO_2"), factor1_select = "KO", assign_metadata = 2L)
    session$setInputs(contrast_group1 = "KO", contrast_group2 = "WT", add_contrast = 1L)
    session$setInputs(formula_string = "~ 0 + batch + group", save_results = 1L)
    result <- shiny::isolate(session$returned())
    expect_identical(result$contrasts_tbl$contrasts, "groupKO-groupWT")
  })
  # A project saved before this repair holds the bare comparison.
  entries <- trxDaContrastEntries(data.frame(full_format = c("KO_vs_WT=KO-WT", "A_vs_B=groupA-groupB")))
  expect_identical(entries, trxContrastsTable(c("KO_vs_WT=groupKO-groupWT", "A_vs_B=groupA-groupB")))
})

test_that("G2-21 the standalone design applet opens with the folders setupDirectories() returns", {
  opened <- 0L
  testthat::local_mocked_bindings(runApp = function(appDir, ...) {
    opened <<- opened + 1L
    NULL
  }, .package = "shiny")
  data_tbl <- data.frame(Run = c("S1", "S2"), Precursor.Quantity = c(1, 2))
  config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
  project_dirs <- suppressMessages(setupDirectories(base_dir = withr::local_tempdir(), omic_types = "proteomics",
    label = "exp", force = TRUE))
  suppressMessages(RunApplet("designMatrix", "proteomics", "exp", force = TRUE))
  expect_identical(opened, 1L)

  project_dirs$proteomics_exp$results_dir <- file.path(tempdir(), "ux-fix2-absent")
  expect_error(RunApplet("designMatrix", "proteomics", "exp", force = TRUE), class = "design_applet_folder_missing")
  expect_identical(opened, 1L)
})

test_that("G3-03 a saved, a refused and a cancelled save each give one message", {
  payload <- module_ci_lipid_design_payload(layout = "lc_pair")
  config <- omicGuiConfig("lipidomics")
  seen <- uxFix2CaptureEvents()
  shiny::testServer(mod_lipid_design_builder_server, args = list(data_tbl = function() payload$data_cln,
    config_list = shiny::reactive(payload$config_list), column_mapping = shiny::reactive(payload$column_mapping)), {
    session$flushReact()
    session$setInputs(formula_string = "~ 0 + group", save_results = 1L)
    session$setInputs(selected_runs = c("WT_1", "WT_2"), factor1_select = "WT", factor2_select = "",
      factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
    session$setInputs(selected_runs = c("KO_1", "KO_2"), factor1_select = "KO", assign_metadata = 2L)
    session$setInputs(save_results = 2L)
  })
  expect_identical(seen$events,
    "note[warning|5|]: The design was not saved. No samples have been assigned to groups.")

  expect_identical(omicsDesignSavedMessage(payload$design_matrix, payload$contrasts_tbl), paste(
    "Design matrix and contrasts saved successfully! 4 samples in 2 groups (KO 2, WT 2), 1 comparison (KO vs WT).",
    "Next: open the Quality Control tab."))
  expect_match(omicsDesignSavedMessage(payload$design_matrix, NULL), "Design saved without comparisons", fixed = TRUE)

  session <- shiny::MockShinySession$new()
  seen <- uxFix2CaptureEvents()
  ran <- FALSE
  shiny::withReactiveDomain(session, {
    registerOmicsDesignResaveConfirmation(session)
    assign(omicsDesignResaveKey(session), function() ran <<- TRUE, envir = session$userData)
    session$flushReact()
    session$setInputs(cancel_design_resave = 1L)
  })
  expect_false(ran)
  expect_true(any(grepl("The design was not saved.", seen$events, fixed = TRUE)))
})

test_that("G3-04 a refused proteomics design is not given to the session", {
  workflow <- new.env(parent = emptyenv())
  workflow$design_matrix <- "earlier"
  payload <- module_ci_lipid_design_payload()
  results <- list(design_matrix = payload$design_matrix, config_list = payload$config_list,
    contrasts_tbl = data.frame(contrasts = "groupAA-groupWT", friendly_names = "AA_vs_WT",
      full_format = "AA_vs_WT=groupAA-groupWT"))
  seen <- uxFix2CaptureEvents()
  runProtDesignBuilderObserverShell(results, workflow, list(source_dir = withr::local_tempdir()), NULL,
    showProcessingModal = function() NULL, runBuilderSaveFlow = function(...) stop("not saved"))
  expect_identical(workflow$design_matrix, "earlier")
  expect_true(any(grepl("The design was not saved. Invalid proteomics design", seen$events, fixed = TRUE)))
})

test_that("G3-05 both builder pages show the same texts", {
  render <- function(tags) as.character(htmltools::renderTags(tags)$html)
  wide <- render(mod_omic_design_builder_ui("b", omicGuiConfig("lipidomics")))
  prot <- render(mod_prot_design_builder_ui("b"))
  for (text in c("New group label (for example KO, WT, Control):", "Add group label", "First part to keep:",
    "Each sample needs its own name", "You can restore removed samples", "<b>Groups:</b>",
    "gives each group its own average", "Group labels and all assignments", "All changes: back to the imported")) {
    expect_true(grepl(text, wide, fixed = TRUE) && grepl(text, prot, fixed = TRUE), info = text)
  }
  expect_false(grepl("New Factor Name|Start Underscore Index", wide))
})

test_that("G3-07 the pages say whether the entered batch is in the model", {
  expect_match(as.character(htmltools::renderTags(omicsDesignBatchControls(shiny::NS("b")))$html),
    "Use the batch you entered in the model", fixed = TRUE)
  unused <- "You entered a batch, but the approach selected here does not use it."
  declared <- list(options = list(list(id = "none"), list(id = "batch_in_model")))
  expect_identical(omicNormRuvBatchUseNote(declared, "none"), unused)
  expect_null(omicNormRuvBatchUseNote(declared, "batch_in_model"))
  expect_null(omicNormRuvBatchUseNote(list(options = list(list(id = "none"))), "none"))
  testthat::local_mocked_bindings(omicGuiRuvBatchOptionsEnabled = function() TRUE)
  tmt <- list(options = list(list(id = "none")), selected_with_batch = "batch_in_model")
  expect_match(omicNormRuvBatchUseNote(tmt, "none"), "more than one TMT plex", fixed = TRUE)
})

test_that("G3-22 sanitised run names carry no old names and the change is said with an example", {
  sanitized <- sanitizeProtImportTable(data.frame(Run = c("126_WT_1", "126_WT_1", "127_KO_1"), q = 1:3), "Run")
  expect_null(names(sanitized$data$Run))
  expect_identical(sanitized$data$Run, c("x126_wt_1", "x126_wt_1", "x127_ko_1"))
  expect_identical(protImportSanitizedText(sanitized$example),
    "Names were simplified at import, for example 126_WT_1 is now x126_wt_1.")
  expect_identical(protImportSanitizedText(sanitizeProtImportTable(data.frame(Run = "a_1"), "Run")$example),
    "Sample names sanitized for R compatibility.")
})

test_that("G3-23 emptying a group marks its comparisons, the save is refused, and each can be removed", {
  seen <- uxFix2CaptureEvents()
  uxFix2Builder(quote({
    session$setInputs(selected_runs = c("WT_1", "WT_2"), factor1_select = "WT", factor2_select = "",
      factor3_select = "", replicate_start = 1L, assign_metadata = 1L)
    session$setInputs(selected_runs = c("KO_1", "KO_2"), factor1_select = "KO", assign_metadata = 2L)
    session$setInputs(formula_string = "~ 0 + group", contrast_group1 = "KO", contrast_group2 = "WT", add_contrast = 1L)
    session$setInputs(contrast_group1 = "WT", contrast_group2 = "KO", add_contrast = 2L)
    session$setInputs(samples_to_remove = c("KO_1", "KO_2"), remove_samples = 1L)
    expect_match(output$defined_contrasts_display$html,
      "KO minus WT: no sample is in group KO any more. Remove this comparison or assign samples to KO.", fixed = TRUE)
    session$setInputs(save_results = 1L)
    expect_null(shiny::isolate(session$returned()))
    session$setInputs(remove_contrast = "KO.vs.WT")
    expect_identical(contrasts()$contrast_name, "WT.vs.KO")
  }))
  expect_true(any(grepl("The design was not saved. KO minus WT", seen$events, fixed = TRUE)))
})
