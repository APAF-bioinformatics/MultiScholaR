# Probe (not for merge): which design a reopened project uses after a changed-design folder import.

probeListen <- function(driver) driver$get_js(paste0("window.__seen=window.__seen||[]; if(!window.__obs){window.__obs=",
  "new MutationObserver(function(){document.querySelectorAll('.shiny-notification-content-text,.modal-body').forEach(",
  "function(e){var t=e.innerText.trim(); if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}); ",
  "window.__obs.observe(document.body,{childList:true,subtree:true,characterData:true});} true"))
probeHeard <- function(driver, when) {
  said <- gsub("[[:space:]]+", " ", paste(unlist(driver$get_js("window.__seen")), collapse = " | "))
  driver$get_js("window.__seen=[]; true")
  probeSay("said", when, ":", substr(said, 1L, 1500L))
}

probeSteps <- function(driver, omic, when) {
  steps <- c("setup_import", "design_matrix", "quality_control", "normalization",
    if (identical(omic, "proteomics")) "differential_expression" else "differential_analysis")
  found <- vapply(steps, function(step) tryCatch(as.character(e2e_digest_step_status(e2e_state_digest(driver), omic, step))[[1L]],
    error = function(e) "?"), "")
  probeSay("steps", when, ":", paste(steps, found, sep = "=", collapse = " "))
  stats::setNames(found, steps)
}

probeTab <- function(driver, omic, tab) {
  if (identical(tab, "design")) tab <- if (identical(omic, "proteomics")) "design_matrix" else "design"
  if (identical(tab, "da")) tab <- if (identical(omic, "proteomics")) "differential_expression" else "da"
  if (identical(tab, "norm") && identical(omic, "proteomics")) tab <- "normalization"
  e2e_switch_workflow_tab(driver, omic, tab, timeout = 240000L)
  e2e_wait_for_idle(driver, timeout = 300000L)
}

# What the Design page lists: its comparisons and every visible line naming a group.
probeDesignPage <- function(driver, omic, when) {
  probeTab(driver, omic, "design")
  e2e_set_input(driver, e2e_input_id(omic, "design", "builder-main_tabs"), "Contrasts", timeout = 60000L)
  Sys.sleep(5)
  codes <- unlist(driver$get_js(sprintf("Array.from(document.querySelectorAll('#%s code')).map(function(e){return e.innerText.trim();})",
    e2e_input_id(omic, "design", "builder-defined_contrasts_display"))))
  probeSay("Design page comparisons", when, ":", paste(codes, collapse = " ; "))
  text <- strsplit(as.character(driver$get_js("document.body.innerText")), "\n")[[1L]]
  lines <- unique(trimws(text[grepl("Zed|(^|[^A-Za-z])(KO|WT)([^A-Za-z_0-9]|$)|[Gg]roup[A-Z]", text)]))
  probeSay("Design page lines naming groups", when, ":", substr(paste(head(lines, 25L), collapse = " || "), 1L, 1200L))
}

probeProjectFiles <- function(base, omic, when) {
  source_dir <- file.path(base, "scripts", omic)
  design <- file.path(source_dir, "design_matrix.tab")
  if (file.exists(design)) {
    table <- utils::read.delim(design, stringsAsFactors = FALSE)
    probeSay("project design_matrix.tab", when, ":", paste(paste(table[[1L]], table$group, sep = "="), collapse = " "))
  }
  contrasts <- file.path(source_dir, "contrast_strings.tab")
  if (file.exists(contrasts)) probeSay("project contrast_strings.tab", when, ":", paste(readLines(contrasts, warn = FALSE), collapse = " ; "))
}

probeLaunch <- function(root, case_id, omic, tile, tag, env = parent.frame()) {
  driver <- e2e_new_app_driver(case_id = paste0(case_id, "-", tag), launch_surface = "run_app", timeout = 60000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = env)
  e2e_wait_for_selector(driver, tile, timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  probeListen(driver)
  e2e_complete_project_setup(driver, case_id, root, timeout = 120000L)
  e2e_wait_for_idle(driver, timeout = 180000L)
  Sys.sleep(4)
  probeHeard(driver, paste("at opening the project,", tag))
  # a project that exists asks: Use Existing Project, or Overwrite
  if (isTRUE(driver$get_js("!!document.querySelector('[data-testid=\"btn-reuse-project\"]')"))) {
    driver$get_js("document.querySelector('[data-testid=\"btn-reuse-project\"]').click(); true")
    e2e_wait_for_idle(driver, timeout = 300000L)
    Sys.sleep(8)
    probeHeard(driver, paste("after Use Existing Project,", tag))
  }
  driver
}

probeImportData <- function(driver, omic, lane, root, case_id) {
  prefix <- switch(omic, proteomics = "prot-tab-setup", lipidomics = "lipid-tab-import")
  if (identical(omic, "proteomics")) {
    guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
  }
  e2e_wait_for_selector(driver, prefix, timeout = 60000L)
  probeListen(driver)
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, omic)
  e2e_wait_for_idle(driver, timeout = 300000L)
  Sys.sleep(5)
}

probeQcNorm <- function(driver, omic) {
  if (identical(omic, "proteomics")) {
    e2e_run_prot_protein_qc(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_prot_normalization_export(driver, timeout = 300000L)
  } else {
    e2e_run_lipid_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_lipid_normalization_export(driver, timeout = 300000L)
  }
  e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 300000L)
}

# The comparisons of the result files written since `since`.
probeDaFiles <- function(base, since, when) {
  files <- list.files(file.path(base, "results"), pattern = "^de_.*long_annot[.]tsv$", recursive = TRUE, full.names = TRUE)
  files <- files[file.mtime(files) > since]
  probeSay("DA files written", when, ":", paste(basename(files), collapse = " "))
}

probeRunDa <- function(driver, omic, lane, base, when, load_first = FALSE) {
  since <- Sys.time()
  Sys.sleep(2)
  if (identical(omic, "proteomics")) {
    e2e_run_prot_da(driver, timeout = 300000L)
  } else if (load_first) {
    e2e_run_lipid_da(driver, expected_assays = unlist(lane$assays), timeout = 300000L)
  } else {
    probeTab(driver, omic, "da")
    e2e_click_da_run(driver, omic, timeout = 300000L)
  }
  e2e_wait_for_idle(driver, timeout = 600000L)
  Sys.sleep(5)
  probeDaFiles(base, since, when)
}

probeStage <- function(name, expr) tryCatch(expr, error = function(e) probeSay("STAGE FAILED:", name, substr(conditionMessage(e), 1L, 600L)))

# Set up: design A saved, folder B imported.
probeFirstSession <- function(omic, lane_id, tile, case_id, env = parent.frame()) {
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  base <- e2e_project_base_dir(root, case_id)
  lane <- read_e2e_manifest()[[lane_id]]
  driver <- probeLaunch(root, case_id, omic, tile, "first", env)
  probeImportData(driver, omic, lane, root, case_id)
  e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
  if (identical(omic, "proteomics")) e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L) else
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
  info <- probeFolderB(file.path(base, "scripts", omic))
  probeListen(driver)
  probeImport(driver, omic, info$folder)
  probeProjectFiles(base, omic, "after the import of B")
  list(root = root, base = base, lane = lane, driver = driver, info = info)
}

# The project is closed after a run under B and opened again, with and without the session file.
probeReopenJourney <- function(omic, lane_id, tile, case_id) {
  first <- probeFirstSession(omic, lane_id, tile, case_id)
  probeStage("first run under B", {
    probeQcNorm(first$driver, omic)
    probeRunDa(first$driver, omic, first$lane, first$base, "in the first session", load_first = TRUE)
  })
  e2e_stop_driver(first$driver)

  probeStage("reopen and Load Filtered Session", {
    driver <- probeLaunch(first$root, case_id, omic, tile, "load")
    probeSteps(driver, omic, "at reopening")
    probeTab(driver, omic, "da")
    probeListen(driver)
    since <- Sys.time()
    Sys.sleep(2)
    e2e_click_da_load_session(driver, omic)
    for (i in 1:6) {
      Sys.sleep(5)
      for (button in c("confirm_load_session", "confirm_replace_session")) driver$get_js(sprintf(
        "var b=document.getElementById(%s); if (b) b.click(); true", jsonlite::toJSON(e2e_input_id(omic, "da", button), auto_unbox = TRUE)))
    }
    e2e_wait_for_idle(driver, timeout = 600000L)
    probeHeard(driver, "at Load Filtered Session")
    probeSteps(driver, omic, "after Load Filtered Session")
    probeDesignPage(driver, omic, "after Load Filtered Session")
    probeTab(driver, omic, "da")
    probeListen(driver)
    e2e_click_da_run(driver, omic, timeout = 300000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
    Sys.sleep(5)
    probeHeard(driver, "at the DA run after the load")
    probeDaFiles(first$base, since, "after the load")
    probeProjectFiles(first$base, omic, "after Load Filtered Session")
    e2e_stop_driver(driver)
  })

  probeStage("reopen without a session file", {
    driver <- probeLaunch(first$root, case_id, omic, tile, "fresh")
    steps <- probeSteps(driver, omic, "at reopening without a session")
    if (!identical(unname(steps[["setup_import"]]), "complete")) {
      probeImportData(driver, omic, first$lane, first$root, case_id)
      probeHeard(driver, "at importing the data again")
      steps <- probeSteps(driver, omic, "after importing the data again")
    }
    probeStage("Design page", probeDesignPage(driver, omic, "in the reopened project"))
    probeProjectFiles(first$base, omic, "in the reopened project")
    if (!identical(unname(steps[["design_matrix"]]), "complete")) probeSay("the Design step is not complete: a design must be made or imported before going on")
    probeStage("QC, normalisation and DA in the reopened project", {
      probeListen(driver)
      probeQcNorm(driver, omic)
      probeRunDa(driver, omic, first$lane, first$base, "in the reopened project")
      probeHeard(driver, "at QC to DA in the reopened project")
    })
  })
}

# The advice to test: press Save on the Design page right after the import.
probeSaveJourney <- function(omic, lane_id, tile, case_id) {
  first <- probeFirstSession(omic, lane_id, tile, case_id)
  driver <- first$driver
  probeTab(driver, omic, "design")
  probeListen(driver)
  e2e_click_input_id(driver, e2e_input_id(omic, "design", "builder-save_results"), timeout = 180000L)
  e2e_wait_for_idle(driver, timeout = 300000L)
  for (id in c("confirm_design_resave", "builder-confirm_design_resave")) {
    e2e_click_optional_input_id(driver, e2e_input_id(omic, "design", id), timeout = 10000L)
    e2e_wait_for_idle(driver, timeout = 300000L)
  }
  Sys.sleep(5)
  probeHeard(driver, "at Save Design after the import")
  probeSteps(driver, omic, "after Save Design")
  probeProjectFiles(first$base, omic, "after Save Design")
  probeStage("QC, normalisation and DA after Save", {
    probeQcNorm(driver, omic)
    probeRunDa(driver, omic, first$lane, first$base, "after Save", load_first = TRUE)
  })
  probeStage("report after Save", {
    report <- probeSummary(driver, omic, first$info, case_id)
    probeReport(report, first$info)
  })
  probeProjectFiles(first$base, omic, "at the end")
  e2e_stop_driver(driver)
  probeStage("reopen after Save", {
    driver <- probeLaunch(first$root, case_id, omic, tile, "reopen")
    steps <- probeSteps(driver, omic, "at reopening")
    if (!identical(unname(steps[["setup_import"]]), "complete")) probeImportData(driver, omic, first$lane, first$root, case_id)
    probeHeard(driver, "at importing the data again")
    probeSteps(driver, omic, "after importing the data again")
    probeStage("Design page", probeDesignPage(driver, omic, "reopened after Save"))
  })
}
