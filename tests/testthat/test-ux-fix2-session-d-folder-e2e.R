library(testthat)

# In the real app: after a session load, a saved design folder that has its own model formula is imported. The formula
# box must hold the folder's formula, before and after the run, whether it differs from the loaded run's or equals it.

.uxf2_loaded <- "~ -1 + group"
.uxf2_formulas <- c(different = "~ group + 0", same = "~ -1 + group")

# A copy of a saved design folder whose config.ini names `formula`.
.uxf2_folder <- function(source, formula) {
  folder <- tempfile("uxf2-folder-")
  dir.create(folder)
  stopifnot(all(file.copy(list.files(source, "[.](tab|ini|txt|json|fasta|RDS|rds)$", full.names = TRUE), folder)))
  config <- readLines(file.path(folder, "config.ini"), warn = FALSE)
  line <- paste("formula_string =", formula)
  at <- grep("^\\s*formula_string\\s*=", config)
  config <- if (length(at)) replace(config, at, line) else {
    section <- grep("^\\[deAnalysisParameters\\]", config)
    if (length(section)) append(config, line, section[[1L]]) else c(config, "[deAnalysisParameters]", line)
  }
  writeLines(config, file.path(folder, "config.ini"))
  folder
}

.uxf2_box <- function(driver, omic, tab) {
  e2e_switch_workflow_tab(driver, omic, tab, timeout = 240000L)
  Sys.sleep(8)
  e2e_wait_for_idle(driver, timeout = 240000L)
  driver$get_value(input = e2e_input_id(omic, "da", "formula_string"))
}

.uxf2_load <- function(driver, omic) {
  until <- Sys.time() + 600
  said <- ""
  while (!grepl("loaded[.]", said) && Sys.time() < until) {
    Sys.sleep(1)
    for (confirm in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
      "var b=document.getElementById(%s); if (b) b.click(); true",
      jsonlite::toJSON(e2e_input_id(omic, "da", confirm), auto_unbox = TRUE)))
    said <- as.character(driver$get_js(
      "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' ')"))
  }
  e2e_wait_for_idle(driver, timeout = 600000L)
}

.uxf2_start <- function(omic, label, root, reopen = FALSE) {
  driver <- e2e_new_app_driver(case_id = paste0(label, if (reopen) "-again"), launch_surface = "run_app",
    timeout = 60000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  if (reopen) e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  e2e_wait_for_idle(driver, timeout = 240000L)
  driver
}

.uxf2_wait_for_file <- function(path) {
  until <- Sys.time() + 300
  while (!file.exists(path)) {
    if (Sys.time() > until) stop("Timed out waiting for the session file", call. = FALSE)
    Sys.sleep(1)
  }
}

# Without a load: what the box holds after a folder import alone (recorded, to tell a load's effect from the import's own).
test_that("E2E-UXD lipidomics: a design folder with its own formula and no load", {
  skip_if_no_e2e_browser()
  omic <- "lipidomics"
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  root <- file.path(tempdir(), paste0("E2E-UXF2-fresh-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  first <- .uxf2_start(omic, "UXF2-fresh-a", root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, "UXF2-fresh-a", {
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, omic)
    e2e_answer_start_again(first)
    e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 120000L)
    e2e_complete_lipid_design_from_manifest(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
  })
  e2e_stop_driver(first)
  folder <- .uxf2_folder(e2e_lipidomics_project_paths(root, "UXF2-fresh-a")$source_dir, .uxf2_formulas[["different"]])
  second <- .uxf2_start(omic, "UXF2-fresh-b", root)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, "UXF2-fresh-b", {
    e2e_switch_workflow_tab(second, omic, "design", timeout = 240000L)
    e2e_click_input_id(second, input("design", "show_import_modal"), timeout = 120000L)
    e2e_set_input_and_idle(second, input("design", "import_dir"), folder, timeout = 60000L)
    e2e_click_input_id(second, input("design", "confirm_import"), timeout = 120000L)
    e2e_answer_start_again(second)
    # Same design, another formula, over later steps: the page asks before it saves (KIT-277).
    e2e_click_optional_input_id(second, input("design", "confirm_design_resave"), timeout = 120000L)
    e2e_wait_for_step_status(second, omic, "design_matrix", "complete", timeout = 180000L)
    box <- .uxf2_box(second, omic, "de")
    cat("\nBOX | lipidomics | no load | folder:", .uxf2_formulas[["different"]], "| after the import:", box, "\n")
    expect_true(is.character(box))
  })
})

for (case in names(.uxf2_formulas)) local({
  kind <- case
  formula <- .uxf2_formulas[[case]]

  test_that(paste("E2E-UXD lipidomics: a design folder with a", kind, "formula after a load keeps the folder's"), {
    skip_if_no_e2e_browser()
    omic <- "lipidomics"
    lane <- read_e2e_manifest()[["lipid_canonical"]]
    root <- file.path(tempdir(), paste0("E2E-UXF2-lipid-", kind, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    labels <- c(a = paste0("UXF2-lipid-", kind, "-a"), b = paste0("UXF2-lipid-", kind, "-b"))
    source_dir <- e2e_lipidomics_project_paths(root, labels[["a"]])$source_dir
    input <- function(tab, id) e2e_input_id(omic, tab, id)
    differential <- function(driver) {
      e2e_click_da_run(driver, omic, timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 240000L)
    }
    first <- .uxf2_start(omic, labels[["a"]], root)
    on.exit(e2e_stop_driver(first), add = TRUE)
    e2e_with_failure_artifacts(first, labels[["a"]], {
      e2e_upload_lane_inputs(first, lane)
      e2e_click_process_import(first, omic)
      e2e_answer_start_again(first)
      e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 120000L)
      e2e_complete_lipid_design_from_manifest(first, lane, timeout = 180000L)
      e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
      e2e_run_lipid_qc_finalize(first, timeout = 120000L)
      e2e_run_lipid_normalization_export(first, timeout = 240000L)
      e2e_wait_for_step_status(first, omic, "normalization", "complete", timeout = 240000L)
      e2e_switch_workflow_tab(first, omic, "de", timeout = 240000L)
      e2e_set_input_and_idle(first, input("da", "formula_string"), .uxf2_loaded, timeout = 240000L)
      differential(first)
      e2e_switch_workflow_tab(first, omic, "norm", timeout = 240000L)
      e2e_click_norm_export(first, omic)
      .uxf2_wait_for_file(file.path(source_dir, "filtered_session_latest.json"))
      Sys.sleep(10)
      e2e_wait_for_idle(first, timeout = 240000L)
    })
    e2e_stop_driver(first)
    folder <- .uxf2_folder(source_dir, formula)
    archive <- list.files(source_dir, "[.]msdia[.]tar$", full.names = TRUE)
    archive <- archive[which.max(file.mtime(archive))]

    second <- .uxf2_start(omic, labels[["b"]], root)
    on.exit(e2e_stop_driver(second), add = TRUE)
    e2e_with_failure_artifacts(second, labels[["b"]], {
      e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
      e2e_upload_file(second, input("da", "session_archive_standard"), archive)
      Sys.sleep(5)
      e2e_wait_for_idle(second, timeout = 240000L)
      e2e_click_testid(second, "lipid-da-load-session", timeout = 240000L)
      .uxf2_load(second, omic)
      expect_identical(.uxf2_box(second, omic, "de"), .uxf2_loaded)
      e2e_switch_workflow_tab(second, omic, "design", timeout = 240000L)
      e2e_click_input_id(second, input("design", "show_import_modal"), timeout = 120000L)
      e2e_set_input_and_idle(second, input("design", "import_dir"), folder, timeout = 60000L)
      e2e_click_input_id(second, input("design", "confirm_import"), timeout = 120000L)
      e2e_answer_start_again(second)
      # Same design, another formula, over later steps: the page asks before it saves (KIT-277).
      e2e_click_optional_input_id(second, input("design", "confirm_design_resave"), timeout = 120000L)
      e2e_wait_for_step_status(second, omic, "design_matrix", "complete", timeout = 180000L)
      box <- .uxf2_box(second, omic, "de")
      cat("\nBOX | lipidomics |", kind, "| folder:", formula, "| after the import:", box, "\n")
      expect_identical(box, formula)
      e2e_run_lipid_qc_finalize(second, timeout = 120000L)
      e2e_run_lipid_normalization_export(second, timeout = 240000L)
      e2e_wait_for_step_status(second, omic, "normalization", "complete", timeout = 240000L)
      e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
      differential(second)
      box <- .uxf2_box(second, omic, "de")
      cat("\nBOX | lipidomics |", kind, "| after the run:", box, "\n")
      expect_identical(box, formula)
    })
  })

  test_that(paste("E2E-UXD proteomics: a design folder with a", kind, "formula after a load keeps the folder's"), {
    skip_if_no_e2e_browser()
    omic <- "proteomics"
    lane <- read_e2e_manifest()[["prot_dia"]]
    root <- file.path(tempdir(), paste0("E2E-UXF2-prot-", kind, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    label <- paste0("UXF2-prot-", kind)
    paths <- e2e_proteomics_project_paths(root, label)
    input <- function(tab, id) e2e_input_id(omic, tab, id)
    normalise <- function(driver) {
      e2e_run_prot_dia_qc(driver, timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L)
      e2e_run_prot_normalization_export(driver, timeout = 900000L)
      e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 900000L)
    }
    differential <- function(driver) {
      e2e_click_da_run(driver, omic)
      e2e_click_optional_input_id(driver, input("da", "acknowledge_qvalue_warning"), timeout = 240000L)
      e2e_wait_for_step_status(driver, omic, "differential_expression", "complete", timeout = 600000L)
      e2e_wait_for_idle(driver, timeout = 600000L)
    }
    first <- .uxf2_start(omic, label, root)
    on.exit(e2e_stop_driver(first), add = TRUE)
    e2e_with_failure_artifacts(first, label, {
      guiEntryInstallUniprotCache(paths)
      e2e_upload_lane_inputs(first, lane)
      e2e_click_process_import(first, omic)
      e2e_answer_start_again(first)
      e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 180000L)
      e2e_complete_prot_design_from_manifest(first, lane, timeout = 180000L)
      e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
      normalise(first)
      e2e_switch_workflow_tab(first, omic, "differential_expression", timeout = 240000L)
      e2e_set_input_and_idle(first, input("da", "formula_string"), .uxf2_loaded, timeout = 240000L)
      differential(first)
      e2e_switch_workflow_tab(first, omic, "normalization", timeout = 240000L)
      e2e_click_input_id(first, input("norm", "export_filtered_session"), timeout = 240000L)
      Sys.sleep(20)
      e2e_wait_for_idle(first, timeout = 600000L)
      .uxf2_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
    })
    e2e_stop_driver(first)
    folder <- .uxf2_folder(paths$source_dir, formula)

    # The same project opened again: the test file chooser cannot hand a proteomics archive to another project.
    second <- .uxf2_start(omic, label, root, reopen = TRUE)
    on.exit(e2e_stop_driver(second), add = TRUE)
    e2e_with_failure_artifacts(second, paste0(label, "-again"), {
      guiEntryInstallUniprotCache(paths)
      e2e_switch_workflow_tab(second, omic, "differential_expression", timeout = 240000L)
      e2e_click_da_load_session(second, omic)
      .uxf2_load(second, omic)
      expect_identical(.uxf2_box(second, omic, "differential_expression"), .uxf2_loaded)
      e2e_switch_workflow_tab(second, omic, "design_matrix", timeout = 240000L)
      e2e_click_testid(second, "prot-design-import-existing", timeout = 120000L)
      e2e_set_input_and_idle(second, input("design", "import_dir_text"), folder, timeout = 60000L)
      e2e_click_testid(second, "prot-design-import-confirm", timeout = 120000L)
      e2e_answer_start_again(second)
      # Same design, another formula, over later steps: the page asks before it saves (KIT-277), as in lipidomics.
      e2e_click_optional_input_id(second, input("design", "confirm_design_resave"), timeout = 120000L)
      e2e_wait_for_step_status(second, omic, "design_matrix", "complete", timeout = 180000L)
      box <- .uxf2_box(second, omic, "differential_expression")
      cat("\nBOX | proteomics |", kind, "| folder:", formula, "| after the import:", box, "\n")
      expect_identical(box, formula)
      normalise(second)
      e2e_switch_workflow_tab(second, omic, "differential_expression", timeout = 240000L)
      differential(second)
      box <- .uxf2_box(second, omic, "differential_expression")
      cat("\nBOX | proteomics |", kind, "| after the run:", box, "\n")
      expect_identical(box, formula)
    })
  })
})

# A formula run after the export is the project's newer one: loading the session again leaves config.ini as it is.
test_that("E2E-UXD proteomics: a formula saved after the export is not moved aside by the load", {
  skip_if_no_e2e_browser()
  omic <- "proteomics"
  lane <- read_e2e_manifest()[["prot_dia"]]
  root <- file.path(tempdir(), paste0("E2E-UXF2-later-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  label <- "UXF2-later"
  paths <- e2e_proteomics_project_paths(root, label)
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  config <- file.path(paths$source_dir, "config.ini")
  formula_line <- function() grep("^\\s*formula_string", readLines(config, warn = FALSE), value = TRUE)
  differential <- function(driver, formula) {
    e2e_switch_workflow_tab(driver, omic, "differential_expression", timeout = 240000L)
    e2e_set_input_and_idle(driver, input("da", "formula_string"), formula, timeout = 240000L)
    e2e_click_da_run(driver, omic)
    e2e_click_optional_input_id(driver, input("da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "differential_expression", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  first <- .uxf2_start(omic, label, root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, label, {
    guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, omic)
    e2e_answer_start_again(first)
    e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_dia_qc(first, timeout = 240000L)
    e2e_wait_for_step_status(first, omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_prot_normalization_export(first, timeout = 900000L)
    e2e_wait_for_step_status(first, omic, "normalization", "complete", timeout = 900000L)
    differential(first, .uxf2_loaded)
    e2e_switch_workflow_tab(first, omic, "normalization", timeout = 240000L)
    e2e_click_input_id(first, input("norm", "export_filtered_session"), timeout = 240000L)
    Sys.sleep(20)
    e2e_wait_for_idle(first, timeout = 600000L)
    .uxf2_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
    differential(first, .uxf2_formulas[["different"]])
  })
  e2e_stop_driver(first)
  later <- formula_line()
  expect_match(later, .uxf2_formulas[["different"]], fixed = TRUE)

  second <- .uxf2_start(omic, label, root, reopen = TRUE)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(label, "-again"), {
    guiEntryInstallUniprotCache(paths)
    e2e_switch_workflow_tab(second, omic, "differential_expression", timeout = 240000L)
    e2e_click_da_load_session(second, omic)
    .uxf2_load(second, omic)
    box <- .uxf2_box(second, omic, "differential_expression")
    cat("\nBOX | proteomics | formula run after the export | after the load:", box, "| config.ini:", formula_line(), "\n")
    expect_identical(formula_line(), later)
    moved <- list.files(file.path(paths$source_dir, "replaced_by_session_load"), recursive = TRUE)
    cat("\nMOVED |", paste(moved, collapse = " "), "\n")
    expect_false(any(basename(moved) == "config.ini"))
  })
})

# The same in lipidomics: the box shows the later formula and the results fitted with the other one are announced.
test_that("E2E-UXD lipidomics: a formula run after the export stays, is shown and the older results are announced", {
  skip_if_no_e2e_browser()
  omic <- "lipidomics"
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  root <- file.path(tempdir(), paste0("E2E-UXF2-lipid-later-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  label <- "UXF2-lipid-later"
  source_dir <- e2e_lipidomics_project_paths(root, label)$source_dir
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  config <- file.path(source_dir, "config.ini")
  formula_line <- function() grep("^\\s*formula_string", readLines(config, warn = FALSE), value = TRUE)
  differential <- function(driver, formula) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 240000L)
    e2e_set_input_and_idle(driver, input("da", "formula_string"), formula, timeout = 240000L)
    e2e_click_da_run(driver, omic, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
  }
  first <- .uxf2_start(omic, label, root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, label, {
    e2e_upload_lane_inputs(first, lane)
    e2e_click_process_import(first, omic)
    e2e_answer_start_again(first)
    e2e_wait_for_step_status(first, omic, "setup_import", "complete", timeout = 120000L)
    e2e_complete_lipid_design_from_manifest(first, lane, timeout = 180000L)
    e2e_wait_for_step_status(first, omic, "design_matrix", "complete", timeout = 180000L)
    e2e_run_lipid_qc_finalize(first, timeout = 120000L)
    e2e_run_lipid_normalization_export(first, timeout = 240000L)
    e2e_wait_for_step_status(first, omic, "normalization", "complete", timeout = 240000L)
    differential(first, .uxf2_loaded)
    e2e_switch_workflow_tab(first, omic, "norm", timeout = 240000L)
    e2e_click_norm_export(first, omic)
    .uxf2_wait_for_file(file.path(source_dir, "filtered_session_latest.json"))
    Sys.sleep(10)
    e2e_wait_for_idle(first, timeout = 240000L)
    differential(first, .uxf2_formulas[["different"]])
  })
  e2e_stop_driver(first)
  later <- formula_line()
  expect_match(later, .uxf2_formulas[["different"]], fixed = TRUE)

  second <- .uxf2_start(omic, label, root, reopen = TRUE)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(label, "-again"), {
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    e2e_click_testid(second, "lipid-da-load-session", timeout = 240000L)
    .uxf2_load(second, omic)
    said <- e2e_read_until(function() as.character(second$get_js(
      "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' ')")),
      "opened without differential abundance results")
    cat("\nSAID | lipidomics |", said, "\n")
    box <- .uxf2_box(second, omic, "de")
    cat("\nBOX | lipidomics | formula run after the export | after the load:", box, "| config.ini:", formula_line(), "\n")
    expect_identical(formula_line(), later)
    expect_identical(box, .uxf2_formulas[["different"]])
    expect_match(said, "opened without differential abundance results", fixed = TRUE)
    moved <- list.files(file.path(source_dir, "replaced_by_session_load"), recursive = TRUE)
    cat("\nMOVED |", paste(moved, collapse = " "), "\n")
    expect_false(any(basename(moved) == "config.ini"))
  })
})
