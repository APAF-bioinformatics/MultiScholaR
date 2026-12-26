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
  expect_identical(seen$events[[1L]], paste("note[warning|NULL|design_save_refused]:",
    "The design was not saved. No samples have been assigned to groups."))
  expect_false(any(grepl("saved successfully", seen$events, fixed = TRUE)))

  expect_identical(omicsDesignSavedMessage(payload$design_matrix, payload$contrasts_tbl), paste(
    "Design matrix and comparisons saved successfully! 4 samples in 2 groups (KO 2, WT 2), 1 comparison (KO vs WT).",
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
  unused <- "You entered a batch, but the approach selected here does not use it, unless your formula contains it."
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
    NULL)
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

# Correction after the audit of d833e196: the values follow the names through every save, folder and import.

# The values each sample of `tables` holds, by sample name.
uxFix2Values <- function(tables, runs) {
  lapply(stats::setNames(sort(runs), sort(runs)), function(run) unlist(lapply(tables, function(table) table[[run]])))
}

# Two groups of three from the lipid or metabolite fixtures' layout, one assay, every value different.
uxFix2Wide <- function(omic) {
  runs <- paste0("s", 1:6)
  id <- switch(omic, lipidomics = "lipid_id", metabolomics = "metabolite_id", transcriptomics = "gene_id")
  table <- data.frame(paste0("f", 1:4), stringsAsFactors = FALSE)
  names(table) <- id
  for (i in seq_along(runs)) table[[runs[[i]]]] <- i * 1000 + 1:4
  mapping <- list(sample_columns = runs)
  mapping[[switch(omic, lipidomics = "lipid_id_col", metabolomics = "metabolite_id_col", transcriptomics = "lipid_id_col")]] <- id
  list(runs = runs, data = list(assay = table), mapping = mapping)
}

# The imported name of the sample that carries each name afterwards.
uxFix2Renames <- list(
  rename = list(c(s1 = "x1")),
  swap = list(c(s1 = "tmp"), c(s4 = "s1"), c(tmp = "s4")),
  three_way = list(c(s1 = "tmp"), c(s4 = "s1"), c(s2 = "s4"), c(tmp = "s2")))

uxFix2Server <- function(omic) {
  switch(omic, lipidomics = mod_lipid_design_builder_server, metabolomics = mod_metab_design_builder_server,
    transcriptomics = function(id, ...) mod_omic_design_builder_server(id, ..., config = omicGuiConfig("transcriptomics")))
}

# A save in the builder over `data`, after `act(session)`; the builder's payload.
uxFix2Save <- function(omic, data, mapping, act, existing = NULL, contrasts = NULL) {
  out <- new.env(parent = emptyenv())
  shiny::testServer(uxFix2Server(omic), args = list(data_tbl = function() data,
    config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
    column_mapping = shiny::reactive(mapping), existing_design_matrix = existing, existing_contrasts = contrasts), {
    session$flushReact()
    session$setInputs(formula_string = "~ 0 + group")
    act(session)
    session$setInputs(save_results = 1L)
    out$saved <- shiny::isolate(session$returned())
  })
  out$saved
}

uxFix2Assign <- function(session) {
  session$setInputs(selected_runs = c("s1", "s2", "s3"), factor1_select = "A", factor2_select = "", factor3_select = "",
    replicate_start = 1L, assign_metadata = 1L)
  session$setInputs(selected_runs = c("s4", "s5", "s6"), factor1_select = "B", assign_metadata = 2L)
}

uxFix2Rename <- function(session, steps) {
  for (i in seq_along(steps)) {
    session$setInputs(sample_to_rename = names(steps[[i]]), new_sample_name = unname(steps[[i]]), rename_sample = i)
  }
}

test_that("B1 and M1: a renamed, swapped or rotated sample keeps its own values through save, folder and save again", {
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
    wide <- uxFix2Wide(omic)
    for (kind in names(uxFix2Renames)) {
      info <- paste(omic, kind)
      steps <- uxFix2Renames[[kind]]
      saved <- uxFix2Save(omic, wide$data, wide$mapping, function(session) {
        uxFix2Assign(session)
        uxFix2Rename(session, steps)
      })
      # The values by name the design was made with.
      truth <- uxFix2Values(saved$data_cln, saved$design_matrix$Run)
      expect_false(identical(truth, uxFix2Values(wide$data, wide$runs)), info = info)
      folder <- withr::local_tempdir()
      writeOmicsDesignArtifacts(folder, saved, omicsDesignRenamedMapping(wide$mapping, saved$sample_renames),
        saved$config_list)
      expect_null(jsonlite::read_json(file.path(folder, "column_mapping.json"))$sample_renames, info = info)
      config <- omicGuiConfig(omic)
      opened <- readOmicsDesignImport(folder, config)
      # A folder written before the repair still carries the record: it is not applied to the folder's tables.
      mapping <- jsonlite::read_json(file.path(folder, "column_mapping.json"), simplifyVector = TRUE)
      mapping$sample_renames <- as.list(saved$sample_renames)
      jsonlite::write_json(mapping, file.path(folder, "column_mapping.json"), auto_unbox = TRUE)
      expect_null(readOmicsDesignImport(folder, config)$column_mapping$sample_renames, info = info)
      again <- uxFix2Save(omic, opened$assay_list, opened$column_mapping, function(session) NULL,
        existing = shiny::reactive(opened$design_matrix))
      expect_false(is.null(again), info = info)
      expect_identical(uxFix2Values(again$data_cln, again$design_matrix$Run), truth, info = info)
      # A saved session keeps the imported tables and the record: read back, the renames apply once.
      file <- withr::local_tempfile(fileext = ".rds")
      saveRDS(list(data = wide$data, mapping = omicsDesignRenamedMapping(wide$mapping, saved$sample_renames)), file)
      session_file <- readRDS(file)
      resumed <- uxFix2Save(omic, session_file$data, session_file$mapping, function(session) NULL,
        existing = shiny::reactive(saved$design_matrix))
      expect_identical(uxFix2Values(resumed$data_cln, resumed$design_matrix$Run), truth, info = info)
    }
  }
})

test_that("B2: an import of a design file undoes unsaved renames together with their record", {
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
    wide <- uxFix2Wide(omic)
    first <- uxFix2Save(omic, wide$data, wide$mapping, uxFix2Assign)
    design <- first$design_matrix
    imported <- shiny::reactiveVal(NULL)
    for (steps in uxFix2Renames) {
      session_mapping <- shiny::reactiveVal(wide$mapping)
      out <- new.env(parent = emptyenv())
      shiny::testServer(mod_omic_design_builder_server, args = list(config = omicGuiConfig(omic),
        data_tbl = function() wide$data,
        config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
        column_mapping = session_mapping, design_imported = imported), {
        session$flushReact()
        session$setInputs(formula_string = "~ 0 + group")
        uxFix2Assign(session)
        uxFix2Rename(session, steps)
        for (i in 1:2) {
          imported(list(design_matrix = design, contrasts_tbl = NULL, group_order = c("A", "B"), stamp = i))
          session$flushReact()
          session$setInputs(save_results = i)
          out$saved <- shiny::isolate(session$returned())
          expect_identical(uxFix2Values(out$saved$data_cln, out$saved$design_matrix$Run),
            uxFix2Values(wide$data, wide$runs), info = paste(omic, length(steps), i))
          expect_length(out$saved$sample_renames, 0L)
          # As the commit does: the session's mapping takes the record, and the builder then reads it again.
          if (!is.null(out$saved$sample_renames)) {
            session_mapping(omicsDesignRenamedMapping(session_mapping(), unlist(out$saved$sample_renames)))
            session$flushReact()
          }
          expect_identical(session_mapping()$sample_columns, wide$runs, info = paste(omic, length(steps), i))
        }
      })
      imported(NULL)
    }
  }
})

test_that("a bulk rename that hands one name on keeps two samples apart, and a taken column name is refused", {
  design <- data.frame(Run = c("a_b_c", "b_c"), stringsAsFactors = FALSE)
  map <- c(a_b_c = "b_c", b_c = "c")
  expect_identical(renameOmicsDesignRuns(design, map)$Run, c("b_c", "c"))
  expect_identical(omicsDesignComposeRenames(character(0), map), map)
  expect_identical(omicsDesignComposeRenames(c(x = "y"), c(y = "z")), c(x = "z"))
  expect_match(omicsDesignColumnNameRefusal(design, c(b_c = "lipid_id"), c("lipid_id", "a_b_c", "b_c")),
    "name of another column", fixed = TRUE)
  expect_match(protDesignRenameRefusal(data.frame(Run = c("a ", "b")), c(b = "a")), "same name", fixed = TRUE)
})

test_that("comparisons of groups whose names start with 'group' are read back as those groups", {
  for (written in c("group1-group2", "groupgroup1-groupgroup2")) {
    state <- buildOmicsDesignContrastState(data.frame(contrasts = written), c("group1", "group2"))
    expect_identical(c(state$numerator, state$denominator), c("group1", "group2"), info = written)
  }
  state <- buildOmicsDesignContrastState(data.frame(contrasts = "groupKO-groupWT"), c("KO", "WT"))
  expect_identical(c(state$numerator, state$denominator), c("KO", "WT"))
})

test_that("small corrections: numeric batch column, texts, no notice when no name changed", {
  state <- protDesignPrefillBatch(list(design_matrix = data.frame(Run = c("a", "b"), batch = NA_character_),
    data_cln = data.frame(Run = c("a", "b"), Batch = 1:2)))
  expect_identical(state$design_matrix$batch, c("1", "2"))
  expect_identical(omicsDesignRefusedText("The design was not saved: a batch is missing."),
    "The design was not saved: a batch is missing.")
  expect_identical(omicsDesignRefusedText("Bad design: x (trx_design_runs_extra)"), "The design was not saved. Bad design: x")
  expect_null(protImportSanitizedText(NULL))
})

test_that("a transcriptomics study_parameters.txt prints the fitted formula", {
  record <- list(analyses = list(differential_abundance = list(
    model = list(formula_used = "~ 0 + group + W_1"))))
  testthat::local_mocked_bindings(usesDIAReferenceStates = function(...) TRUE,
    buildWorkflowAnalysisRecord = function(...) record)
  folder <- withr::local_tempdir()
  workflow_data <- shiny::reactiveValues(
    state_manager = structure(new.env(), class = "DIAStateAdapter"),
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + replicates")))
  utils::capture.output(path <- shiny::isolate(createWorkflowArgsFromConfig("uxfix2", source_dir_path = folder,
    workflow_data = workflow_data, omic_type = "transcriptomics")))
  written <- readLines(path)
  expect_true(any(grepl("~ 0 + group + W_1", written, fixed = TRUE)))
  expect_false(any(grepl("~ 0 + replicates", written, fixed = TRUE)))
})

# B3 and M3 (re-audit of 696b3b4b): the saved names go back to the samples through the project's record, never by name.
# A sample is identified by its VALUES: sample i holds i * 1000 + 1:4, plus 100000 in a changed file.

uxFix2Orig <- function(values) paste0("s", (values %% 100000) %/% 1000)

# One row per sample as the builder shows it: the imported sample whose values it holds, its name and its group.
uxFix2Identity <- function(design, values_of) {
  design <- as.data.frame(design)
  first <- vapply(as.character(design$Run), function(run) as.numeric(values_of(run)[[1L]]), 0)
  rows <- data.frame(orig = uxFix2Orig(first), changed = first > 100000, name = as.character(design$Run),
    group = as.character(design$group))
  rows <- rows[order(rows$orig), ]
  rownames(rows) <- NULL
  rows
}

# The saved names and groups per imported sample s1..s6 after `steps`.
uxFix2Expected <- function(steps, names = TRUE, groups = TRUE, changed = FALSE) {
  now <- stats::setNames(paste0("s", 1:6), paste0("s", 1:6))
  for (step in steps) now[now == names(step)] <- unname(step)
  data.frame(orig = paste0("s", 1:6), changed = changed, name = if (names) unname(now) else paste0("s", 1:6),
    group = if (groups) rep(c("A", "B"), each = 3L) else rep(NA_character_, 6L))
}

uxFix2Reader <- function(workflow) {
  if (exists("omicsDesignSavedState")) return(omicsDesignSavedState(workflow))
  shiny::isolate(list(design_matrix = workflow$design_matrix, contrasts_tbl = workflow$contrasts_tbl,
    config_list = workflow$config_list))
}

uxFix2Prefill <- function(workflow) {
  if (exists("omicsDesignPrefillDesign")) return(omicsDesignPrefillDesign(workflow, function(...) NULL))
  workflow$design_matrix
}

uxFix2Changed <- function(tables) lapply(tables, function(table) {
  table[-1L] <- lapply(table[-1L], function(column) column + 100000)
  table
})

# A wide-omic session: the first save through the real commit, then `transition`, then Undo or not, then save.
uxFix2WideJourney <- function(omic, kind, transition, undo) {
  wide <- uxFix2Wide(omic)
  steps <- uxFix2Renames[[kind]]
  paths <- module_ci_lipid_design_paths()
  config <- omicGuiConfig(omic)
  settings <- module_ci_lipid_design_config("~ 0 + group")
  data <- shiny::reactiveVal(wide$data)
  workflow <- shiny::reactiveValues(column_mapping = wide$mapping, config_list = settings, design_matrix = NULL,
    contrasts_tbl = NULL)
  result <- list()
  run <- function(code) {
    shiny::testServer(uxFix2Server(omic), args = list(data_tbl = function() data(),
      config_list = shiny::reactive(settings), column_mapping = shiny::reactive(workflow$column_mapping),
      existing_design_matrix = shiny::reactive(uxFix2Prefill(workflow))), {
      session$userData[[paste0("omics_design_saved_", omic)]] <- function() uxFix2Reader(workflow)
      session$flushReact()
      session$setInputs(formula_string = "~ 0 + group")
      code(session, shiny::isolate(function() session$returned()), design_matrix, data_cln_reactive)
    })
  }
  # What the commit keeps on the bus.
  keep <- function(saved) {
    if (exists("omicsDesignRenameRecord")) {
      mapping <- shiny::isolate(workflow$column_mapping)
      if (!is.null(saved$sample_renames)) mapping <- omicsDesignRenamedMapping(mapping, unlist(saved$sample_renames))
      workflow$design_renames <- omicsDesignRenameRecord(mapping)
    }
    if (!is.null(saved$sample_renames)) {
      workflow$column_mapping <- omicsDesignRenamedMapping(shiny::isolate(workflow$column_mapping),
        unlist(saved$sample_renames))
    }
    workflow$design_matrix <- saved$design_matrix
  }
  after <- function(session, returned, design_matrix, data_cln_reactive) {
    if (undo) uxFix2Reset(session, "last_save", 1L)
    values <- function(run) shiny::isolate(data_cln_reactive())$assay[[run]]
    result$shown <<- uxFix2Identity(shiny::isolate(design_matrix()), values)
    session$setInputs(save_results = 2L)
    saved <- shiny::isolate(returned())
    result$saved <<- if (!is.null(saved)) uxFix2Identity(saved$design_matrix, function(run) saved$data_cln$assay[[run]])
  }
  run(function(session, returned, design_matrix, data_cln_reactive) {
    uxFix2Assign(session)
    uxFix2Rename(session, steps)
    session$setInputs(save_results = 1L)
    saved <- shiny::isolate(returned())
    keep(saved)
    result$folder <<- file.path(paths$source_dir, "saved")
    dir.create(result$folder, showWarnings = FALSE)
    writeOmicsDesignArtifacts(result$folder, saved, shiny::isolate(workflow$column_mapping), settings)
    if (transition == "same file") {
      workflow$column_mapping <- wide$mapping
      session$flushReact()
      after(session, returned, design_matrix, data_cln_reactive)
    }
    if (transition == "changed file") {
      workflow$column_mapping <- wide$mapping
      data(uxFix2Changed(wide$data))
      session$flushReact()
      after(session, returned, design_matrix, data_cln_reactive)
    }
  })
  # A reopened session keeps the mapping and the imported tables; wide omics do not restore the design table.
  if (transition == "restart") {
    workflow$design_matrix <- NULL
    workflow$design_renames <- NULL
    run(after)
  }
  if (transition == "saved folder") {
    opened <- readOmicsDesignImport(result$folder, config)
    data(opened$assay_list)
    workflow$column_mapping <- opened$column_mapping
    workflow$design_renames <- opened$design_renames
    workflow$design_matrix <- opened$design_matrix
    run(after)
  }
  result
}

test_that("M3 and B3, wide omics: after any way back, each sample keeps its own values, name and group", {
  for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
    for (kind in names(uxFix2Renames)) {
      for (transition in c("restart", "same file", "changed file", "saved folder")) {
        for (undo in c(FALSE, TRUE)) {
          info <- paste(omic, kind, transition, if (undo) "undo" else "no undo")
          got <- uxFix2WideJourney(omic, kind, transition, undo)
          steps <- uxFix2Renames[[kind]]
          # A new import without Undo shows the imported names; a reopened project has names and no groups.
          # A reopened wide project has no saved design table: Undo there is "All changes", the imported names.
          imported <- (transition == "changed file" && !undo) || (transition == "restart" && undo)
          want <- uxFix2Expected(steps, names = !imported, groups = transition != "restart",
            changed = transition == "changed file")
          expect_identical(got$shown, want, info = info)
          if (transition != "restart") expect_identical(got$saved, want, info = info)
        }
      }
    }
  }
})

uxFix2Long <- function(quantity, offset = 0) {
  table <- data.frame(Run = rep(paste0("s", 1:6), each = 4L), Protein.Ids = paste0("p", rep(1:4, 6L)),
    Precursor.Id = paste0("q", rep(1:4, 6L)))
  table[[quantity]] <- rep(1:6, each = 4L) * 1000 + 1:4 + offset
  table
}

# A DIA state owner over the long table, as the app holds it (`load` gives it a new table).
uxFix2ProtOwner <- function(quantity, envir = parent.frame()) {
  owner <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = envir), "ux-fix2", "DIA"),
    WorkflowState$new(audit_enabled = FALSE))
  owner$.context$reference_states <- TRUE
  withr::defer(closeDIAStateAdapter(owner), envir = envir)
  mapping <- list(run_col = "Run", protein_col = "Protein.Ids", quantity_col = quantity)
  settings <- list(deAnalysisParameters = list(formula_string = "~ 0 + group"))
  load <- function(offset = 0) {
    table <- prepareDIAParserTable(uxFix2Long(quantity, offset))
    reference <- prepareDIAGUIReferences(owner, list(data_tbl = table, data_cln = table, data_type = "peptide",
      column_mapping = mapping, config_list = settings))$data_tbl
    owner$.context$design_adoption_pending <- NULL
    reference
  }
  list(manager = owner, load = load, mapping = mapping, settings = settings)
}

# The same for proteomics (long tables; LFQ and DIA name the quantity differently).
uxFix2ProtJourney <- function(quantity, kind, transition, undo, record = TRUE, held = FALSE) {
  steps <- uxFix2Renames[[kind]]
  owner <- uxFix2ProtOwner(quantity)
  settings <- owner$settings
  mapping <- owner$mapping
  data <- shiny::reactiveVal(owner$load())
  provider <- function() resolveDIAOwnedValue(data(), owner$manager)
  attr(provider, "dia_reference") <- data
  workflow <- shiny::reactiveValues(column_mapping = mapping, config_list = settings, design_matrix = NULL,
    contrasts_tbl = NULL)
  result <- list()
  run <- function(code) {
    # The shared builder the proteomics module wraps (the wrapper may set up an output of its own first).
    shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = provider,
      config_list = shiny::reactive(settings), column_mapping = shiny::reactive(mapping),
      config = omicGuiConfig("proteomics")), {
      session$userData$dia_capacity_manager <- owner$manager
      session$userData$omics_design_saved_proteomics <- function() uxFix2Reader(workflow)
      session$flushReact()
      session$setInputs(formula_string = "~ 0 + group")
      code(session, shiny::isolate(function() session$returned()), design_matrix, data_cln_reactive)
    })
  }
  identity <- function(design, table) {
    table <- as.data.frame(resolveDIAOwnedValue(table, owner$manager))
    uxFix2Identity(design, function(run) table[[quantity]][table$Run == run])
  }
  after <- function(session, returned, design_matrix, data_cln_reactive) {
    events <- uxFix2CaptureEvents()
    if (undo) uxFix2Reset(session, "last_save", 1L)
    result$events <<- events$events
    result$shown <<- identity(shiny::isolate(design_matrix()), shiny::isolate(data_cln_reactive()))
    session$setInputs(save_results = 2L)
    saved <- shiny::isolate(returned())
    result$saved <<- if (!is.null(saved)) identity(saved$design_matrix, saved$data_reference %||% saved$data_cln)
  }
  run(function(session, returned, design_matrix, data_cln_reactive) {
    uxFix2Assign(session)
    uxFix2Rename(session, steps)
    session$setInputs(save_results = 1L)
    saved <- shiny::isolate(returned())
    workflow$design_matrix <- saved$design_matrix
    # What a restored session holds besides: the saved long table, from which an older project's names are matched.
    if (held) workflow$data_cln <- saved$data_reference
    if (record && exists("omicsDesignRenameRecord")) {
      workflow$design_renames <- omicsDesignRenameRecord(mapping, saved$sample_renames)
    }
    if (transition == "same file") after(session, returned, design_matrix, data_cln_reactive)
    if (transition == "changed file") {
      data(owner$load(100000))
      session$flushReact()
      after(session, returned, design_matrix, data_cln_reactive)
    }
  })
  if (transition == "restart") run(after)
  result
}

test_that("B3 and M3, proteomics: Undo gives the saved names to the samples that had them, or says why not", {
  for (quantity in c("Intensity", "Precursor.Quantity")) {
    for (kind in names(uxFix2Renames)) {
      for (transition in c("restart", "same file", "changed file")) {
        for (undo in c(FALSE, TRUE)) {
          info <- paste(quantity, kind, transition, if (undo) "undo" else "no undo")
          got <- uxFix2ProtJourney(quantity, kind, transition, undo)
          # Without Undo, a rebuilt builder shows the imported names and no groups: nothing is laid on by name.
          rebuilt <- transition != "same file" && !undo
          want <- uxFix2Expected(uxFix2Renames[[kind]], names = !rebuilt, groups = !rebuilt,
            changed = transition == "changed file")
          expect_identical(got$shown, want, info = info)
          if (!rebuilt) expect_identical(got$saved, want, info = info)
        }
      }
    }
  }
})

test_that("M5: an older project's saved names are matched to the samples by their values", {
  for (quantity in c("Intensity", "Precursor.Quantity")) {
    for (kind in names(uxFix2Renames)) {
      got <- uxFix2ProtJourney(quantity, kind, "restart", TRUE, record = FALSE, held = TRUE)
      expect_identical(got$saved, uxFix2Expected(uxFix2Renames[[kind]]), info = paste(quantity, kind))
    }
  }
  long <- uxFix2Long("Intensity")
  mapping <- list(run_col = "Run", quantity_col = "Intensity")
  swapped <- long
  swapped$Run <- unname(c(s1 = "s4", s2 = "s2", s3 = "s3", s4 = "s1", s5 = "s5", s6 = "s6")[swapped$Run])
  expect_identical(omicsDesignRecordByValues(long, swapped, mapping)$renames, c(s4 = "s1", s1 = "s4")[c("s4", "s1")])
  # Two samples with the same values, or a saved sample no imported one has: no record.
  twins <- long
  twins$Intensity[twins$Run == "s2"] <- twins$Intensity[twins$Run == "s1"]
  expect_null(omicsDesignRecordByValues(twins, twins, mapping))
  other <- swapped
  other$Intensity[other$Run == "s2"] <- other$Intensity[other$Run == "s2"] + 1
  expect_null(omicsDesignRecordByValues(long, other, mapping))
})

test_that("a record that cannot be used counts as none, and is said to be unreadable", {
  folder <- withr::local_tempdir()
  path <- file.path(folder, "manifest.json")
  for (text in c('{"sample_renames":["a","b"]}', '{"sample_renames":{"a":"c","b":"c"}}', '{"sample_renames":{"a":""}}',
      '{"sample_renames":{"a":"b","a":"c"}}', '{"sample_renames":"text"}', '{"sample_renames":{"a":["b","c"]}}',
      '{"sample_renames":')) {
    writeLines(text, path)
    got <- omicsDesignFolderMapping(list(run_col = "Run"), folder)
    expect_true(got$record$unreadable, info = text)
    expect_true(got$mapping$folder_unknown, info = text)
    expect_match(omicsDesignRestoreRefusal(got$record), "cannot be read", fixed = TRUE)
  }
  writeLines('{"sample_renames":{}}', path)
  expect_true(omicsDesignFolderRenames(folder)$from_original)
  writeLines('{"data_path":"x"}', path)
  expect_null(omicsDesignFolderRenames(folder))
  expect_match(omicsDesignRestoreRefusal(NULL), "does not record", fixed = TRUE)
  expect_match(omicsDesignRestoreRefusal(NULL), "Assign the groups again.", fixed = TRUE)
})

test_that("B3: without a record, Undo is refused and nothing changes", {
  for (kind in c("swap", "three_way")) {
    for (transition in c("restart", "changed file")) {
      got <- uxFix2ProtJourney("Intensity", kind, transition, TRUE, record = FALSE)
      expect_identical(got$shown, uxFix2Expected(uxFix2Renames[[kind]], names = FALSE, groups = FALSE,
        changed = transition == "changed file"), info = paste(kind, transition))
      expect_true(any(grepl("Assign the groups again.", got$events, fixed = TRUE)), info = paste(kind, transition))
      if (transition == "restart") {
        expect_null(got$saved, info = paste(kind, transition))
      } else expect_false(any(got$saved$changed), info = paste(kind, transition))
    }
  }
})

test_that("M3: a saved design that cannot be matched to the data is not filled in, and it is said", {
  workflow <- new.env(parent = emptyenv())
  workflow$design_matrix <- data.frame(Run = c("a", "b"), group = c("A", "B"))
  workflow$design_renames <- list(renames = character(0), from_original = FALSE)
  workflow$column_mapping <- list(sample_columns = c("a", "b"))
  said <- character()
  expect_null(omicsDesignPrefillDesign(workflow, function(ui, ...) said <<- c(said, ui)))
  expect_match(said, "The saved design was not filled in", fixed = TRUE)
})

test_that("the design folder records which sample each name is, and reading it gives the record back", {
  wide <- uxFix2Wide("lipidomics")
  saved <- uxFix2Save("lipidomics", wide$data, wide$mapping, function(session) {
    uxFix2Assign(session)
    uxFix2Rename(session, uxFix2Renames$swap)
  })
  folder <- withr::local_tempdir()
  writeOmicsDesignArtifacts(folder, saved, omicsDesignRenamedMapping(wide$mapping, saved$sample_renames),
    saved$config_list)
  record <- omicsDesignFolderRenames(folder)
  expect_identical(record$renames[c("s1", "s4")], c(s1 = "s4", s4 = "s1"))
  opened <- readOmicsDesignImport(folder, omicGuiConfig("lipidomics"))
  expect_identical(opened$design_renames, record)
  # A folder written without the record: the imported names are not known.
  manifest <- jsonlite::read_json(file.path(folder, "manifest.json"))
  manifest$sample_renames <- NULL
  jsonlite::write_json(manifest, file.path(folder, "manifest.json"), auto_unbox = TRUE)
  opened <- readOmicsDesignImport(folder, omicGuiConfig("lipidomics"))
  expect_false(opened$design_renames$from_original)
  expect_true(opened$column_mapping$folder_unknown)
})

test_that("a rename to a column's name is refused in any letter case, and in proteomics", {
  design <- data.frame(Run = c("a", "b"), stringsAsFactors = FALSE)
  expect_match(omicsDesignColumnNameRefusal(design, c(a = "LIPIDNAME"), c("LipidName", "a", "b")),
    "name of another column", fixed = TRUE)
  owner <- uxFix2ProtOwner("Intensity")
  reference <- shiny::reactiveVal(owner$load())
  provider <- function() resolveDIAOwnedValue(reference(), owner$manager)
  attr(provider, "dia_reference") <- reference
  seen <- uxFix2CaptureEvents()
  shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = provider,
    config_list = shiny::reactive(owner$settings), column_mapping = shiny::reactive(owner$mapping),
    config = omicGuiConfig("proteomics")), {
    session$userData$dia_capacity_manager <- owner$manager
    session$flushReact()
    session$setInputs(sample_to_rename = "s1", new_sample_name = "Protein.Ids", rename_sample = 1L)
    expect_true("s1" %in% design_matrix()$Run)
  })
  expect_true(any(grepl("name of another column", seen$events, fixed = TRUE)))
})

test_that("transcriptomics: no formula is mentioned, and group1-group2 comparisons of older projects are read", {
  declared <- list(options = list(list(id = "none"), list(id = "batch_in_model")))
  expect_identical(omicNormRuvBatchUseNote(declared, "none", formula = FALSE),
    "You entered a batch, but the approach selected here does not use it.")
  entries <- trxDaContrastEntries(data.frame(full_format = c("x=group1-group2", "y=group2-group1")),
    c("group1", "group2"))
  expect_identical(entries, trxContrastsTable(c("x=groupgroup1-groupgroup2", "y=groupgroup2-groupgroup1")))
})

test_that("a transcriptomics study_parameters.txt with no analysis prints no typed formula", {
  testthat::local_mocked_bindings(usesDIAReferenceStates = function(...) TRUE,
    buildWorkflowAnalysisRecord = function(...) list())
  folder <- withr::local_tempdir()
  workflow_data <- shiny::reactiveValues(
    state_manager = structure(new.env(), class = "DIAStateAdapter"),
    config_list = list(deAnalysisParameters = list(formula_string = "~ 0 + replicates")))
  utils::capture.output(path <- shiny::isolate(createWorkflowArgsFromConfig("uxfix2b", source_dir_path = folder,
    workflow_data = workflow_data, omic_type = "transcriptomics")))
  expect_false(any(grepl("~ 0 + replicates", readLines(path), fixed = TRUE)))
})

test_that("the standalone design applet leaves no rename record of an earlier save in the folder", {
  folder <- withr::local_tempdir()
  jsonlite::write_json(list(data_path = "data_cln.tab", sample_renames = list(a = "b")),
    file.path(folder, "manifest.json"), auto_unbox = TRUE)
  testthat::local_mocked_bindings(writeDIADesignTable = function(...) invisible(NULL),
    resolveDIAOwnedValue = function(value, owner) value)
  suppressMessages(writeDesignAppletResult(list(design_matrix = data.frame(Run = "a", group = "A")), NULL, folder,
    file.path(folder, "result.rds")))
  expect_null(omicsDesignFolderRenames(folder))
  expect_identical(jsonlite::read_json(file.path(folder, "manifest.json"))$data_path, "data_cln.tab")
})
