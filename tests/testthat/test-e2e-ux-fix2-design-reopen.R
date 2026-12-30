library(testthat)

# In the running app: a project with a saved design (one sample renamed, one removed) is closed, opened again and its
# filtered session loaded from the analysis page. The Design page then lists the saved design; saving it unchanged marks
# nothing as out of date. In lipidomics and metabolomics the loaded session holds its data, so a reset works too: what the
# user has after it is checked below. Lines starting `UXP` are what the run found.

.uxp_id <- function(app, input) e2e_input_id(app$omic, "design", paste0("builder-", input))
.uxp_set <- function(app, input, value) e2e_set_input_and_idle(app$driver, .uxp_id(app, input), value, timeout = 90000L)
.uxp_click <- function(app, input) e2e_click_input_id(app$driver, .uxp_id(app, input), timeout = 90000L)
.uxp_tab <- function(app, tab) {
  e2e_switch_workflow_tab(app$driver, app$omic, tab, timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 120000L)
}
.uxp_design_tab <- function(app) .uxp_tab(app, if (identical(app$omic, "proteomics")) "design_matrix" else "design")
.uxp_text <- function(app, id) gsub("[[:space:]]+", " ", app$driver$get_js(sprintf(
  "(function(){var e=document.getElementById(%s); return e ? (e.closest('details:not([open])') || e.querySelector('details:not([open])') ? e.textContent : e.innerText) : 'absent';})()",
  jsonlite::toJSON(id, auto_unbox = TRUE))))
.uxp_said <- function(app) gsub("[[:space:]]+", " ", app$driver$get_js(
  "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"))

# Every notification text the page shows from here on, also one that has gone again.
.uxp_watch <- function(app) app$driver$run_js(paste("window.uxpSaid = []; new MutationObserver(function(){",
  "document.querySelectorAll('.shiny-notification').forEach(function(e){",
  "if (window.uxpSaid.indexOf(e.innerText) < 0) window.uxpSaid.push(e.innerText); });",
  "}).observe(document.body, {childList: true, subtree: true, characterData: true});"))
.uxp_watched <- function(app) gsub("[[:space:]]+", " ", app$driver$get_js("(window.uxpSaid || []).join(' | ')"))

# The design table and comparisons as the Design page shows them.
.uxp_page <- function(app, when) {
  .uxp_design_tab(app)
  Sys.sleep(3)
  page <- list(table = .uxp_text(app, .uxp_id(app, "data_table")),
    comparisons = .uxp_text(app, .uxp_id(app, "defined_contrasts_display")))
  cat("UXP", app$label, when, "| design table:", substr(page$table, 1L, 500L), "\n")
  cat("UXP", app$label, when, "| comparisons:", substr(page$comparisons, 1L, 300L), "\n")
  page
}

# The lane's groups and first comparison, one sample renamed and one removed, saved.
.uxp_first_design <- function(app, lane, rename = TRUE) {
  design <- e2e_read_lane_design(lane)
  groups <- unique(design$group)
  .uxp_design_tab(app)
  .uxp_set(app, "main_tabs", "Factors")
  for (group in groups) {
    .uxp_set(app, "new_factor", group)
    .uxp_click(app, "add_factor")
  }
  .uxp_set(app, "main_tabs", "Assign Metadata")
  runs <- e2e_selectize_option_values(app$driver, .uxp_id(app, "selected_runs"), timeout = 60000L)
  for (group in groups) {
    e2e_set_selectize_values(app$driver, .uxp_id(app, "selected_runs"),
      e2e_match_available_values(design$sample[design$group == group], runs), timeout = 60000L)
    e2e_wait_for_input_id(app$driver, .uxp_id(app, "replicate_start"), timeout = 60000L)
    e2e_set_selectize_values(app$driver, .uxp_id(app, "factor1_select"), group, timeout = 60000L, multiple = FALSE)
    .uxp_click(app, "assign_metadata")
  }
  if (rename) {
    renamed <- e2e_match_available_values(design$sample[design$group == groups[[1L]]][[1L]], runs)
    .uxp_set(app, "main_tabs", "Rename Samples")
    e2e_set_selectize_values(app$driver, .uxp_id(app, "sample_to_rename"), renamed, timeout = 60000L, multiple = FALSE)
    .uxp_set(app, "new_sample_name", "uxp_renamed")
    .uxp_click(app, "rename_sample")
    e2e_wait_for_idle(app$driver, timeout = 120000L)
    # Lipids and metabolites: a KO sample also takes the renamed sample's old name, so that going by name alone after a
    # new import would put it in the wrong group.
    if (!identical(app$omic, "proteomics")) {
      freed <- design$sample[design$group == groups[[1L]]][[1L]]
      taken <- design$sample[design$group == groups[[2L]]][[1L]]
      e2e_set_selectize_values(app$driver, .uxp_id(app, "sample_to_rename"), taken, timeout = 60000L, multiple = FALSE)
      .uxp_set(app, "new_sample_name", freed)
      .uxp_click(app, "rename_sample")
      e2e_wait_for_idle(app$driver, timeout = 120000L)
    }
  }
  contrast <- strsplit(lane$expected_contrasts[[1L]], "_vs_", fixed = TRUE)[[1L]]
  .uxp_set(app, "main_tabs", "Contrasts")
  choices <- e2e_selectize_option_values(app$driver, .uxp_id(app, "contrast_group1"), timeout = 60000L)
  for (side in 1:2) e2e_set_selectize_values(app$driver, .uxp_id(app, paste0("contrast_group", side)),
    e2e_match_available_values(contrast[[side]], choices), timeout = 60000L, multiple = FALSE)
  .uxp_click(app, "add_contrast")
  .uxp_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  e2e_wait_for_step_status(app$driver, app$omic, "design_matrix", "complete", timeout = 180000L)
}

.uxp_qc_norm <- function(app, lane_id) {
  driver <- app$driver
  if (identical(app$omic, "lipidomics")) {
    e2e_run_lipid_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_lipid_normalization_export(driver, timeout = 240000L)
  } else if (identical(app$omic, "metabolomics")) {
    e2e_run_metab_qc_finalize(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, app$omic, "quality_control", "complete", timeout = 240000L)
    e2e_run_metab_normalization_export(driver, timeout = 240000L)
  } else if (identical(lane_id, "prot_dia_limpa")) {
    e2e_run_prot_dia_limpa_qc(driver, timeout = 300000L)
    e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 300000L)
  } else {
    if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 300000L) else
      e2e_run_prot_protein_qc(driver, timeout = 180000L)
    e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_run_prot_normalization_export(driver, timeout = 240000L)
  }
  e2e_wait_for_idle(driver, timeout = 240000L)
  # the export writes its files in the worker: they can follow the page going idle, and the app is stopped next
  written <- file.path(app$source_dir, c("filtered_session_latest.json", "filtered_session_data_latest.rds"))
  until <- Sys.time() + 300
  while (!any(file.exists(written)) && Sys.time() < until) Sys.sleep(2)
  cat("UXP", lane_id, "session export written:", any(file.exists(written)), "\n")
}

.uxp_start <- function(lane_id, omic, root, reuse, envir = parent.frame()) {
  driver <- e2e_new_app_driver(case_id = paste0("UXP", if (reuse) "B", "-", lane_id), launch_surface = "run_app",
    timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, "uxp", root, timeout = 60000L)
  if (reuse) {
    Sys.sleep(2)
    e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L)
  }
  Sys.sleep(3)
  list(driver = driver, omic = omic, label = lane_id,
    source_dir = file.path(e2e_project_base_dir(root, "uxp"), "scripts", omic))
}

.uxp_files <- function(dir) {
  files <- list.files(dir, pattern = "^(design_matrix[.]tab|contrast_strings[.]tab|data_cln.*[.]tab|manifest[.]json)$")
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}

.uxp_lane <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  if (identical(lane_id, "prot_dia_limpa")) skip_if_not_installed("limpa")
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxp-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  prot <- identical(omic, "proteomics")
  cache <- function() if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxp"))
  saved <- NULL

  first <- .uxp_start(lane_id, omic, root, FALSE)
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (prot) {
      cache()
      e2e_wait_for_selector(first$driver, "prot-import-process", timeout = 180000L)
      e2e_wait_for_idle(first$driver, timeout = 180000L)
    }
    e2e_upload_lane_inputs(first$driver, lane)
    if (identical(lane_id, "prot_dia_limpa")) e2e_set_input_and_idle(first$driver,
      e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(first, lane)
    saved <- .uxp_page(first, "control, after the save")
    .uxp_qc_norm(first, lane_id)
  })
  e2e_stop_driver(first$driver)
  expect_match(saved$table, "uxp_renamed", fixed = TRUE)

  second <- .uxp_start(lane_id, omic, root, TRUE)
  e2e_with_failure_artifacts(second$driver, second$label, {
    cache()
    .uxp_page(second, "before the session is loaded")
    said <- e2e_read_until(function() second$driver$get_js(
      "Array.from(document.querySelectorAll('.tab-pane.active')).map(function(e){return e.innerText;}).join(' ')"),
      "step first")
    expect_match(said, "step first", fixed = TRUE)
    .uxp_tab(second, if (prot) "differential_expression" else "de")
    .uxp_watch(second)
    e2e_click_da_load_session(second$driver, omic, timeout = 120000L)
    said <- ""
    for (attempt in 1:90) {
      # the load may ask first
      second$driver$get_js(paste0("document.querySelectorAll('[id$=confirm_load_session], ",
        "[id$=confirm_replace_session]').forEach(function(b){b.click();}); true"))
      said <- .uxp_watched(second)
      if (grepl("Session (of [^\n]*)?loaded|Error loading session", said)) break
      Sys.sleep(2)
    }
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    expect_match(said, "Session (of [^\n]*)?loaded")
    shown <- e2e_read_until(function() .uxp_page(second, "after the session is loaded"),
      function(page) identical(page$table, saved$table) && identical(page$comparisons, saved$comparisons))
    expect_identical(shown$table, saved$table)
    expect_identical(shown$comparisons, saved$comparisons)
    before <- .uxp_files(second$source_dir)
    manifest <- function() paste(readLines(file.path(second$source_dir, "manifest.json"), warn = FALSE), collapse = " ")
    cat("UXP", second$label, "manifest before:", gsub("[[:space:]]+", " ", manifest()), "\n")
    # every text the page shows from the click on; a short one is gone before the page is idle again
    second$driver$run_js(paste("window.uxpSaid = []; new MutationObserver(function(){",
        "document.querySelectorAll('.shiny-notification').forEach(function(e){",
        "if (window.uxpSaid.indexOf(e.innerText) < 0) window.uxpSaid.push(e.innerText); });",
        "}).observe(document.body, {childList: true, subtree: true, characterData: true});"))
    .uxp_click(second, "save_results")
    Sys.sleep(12)
    e2e_wait_for_idle(second$driver, timeout = 180000L)
    refusal <- "nothing changed"
    note <- e2e_read_until(function() gsub("[[:space:]]+", " ", second$driver$get_js("window.uxpSaid.join(' | ')")),
      refusal)
    cat("UXP", second$label, "from Save Design on the page said:", substr(note, 1L, 500L), "\n")
    cat("UXP", second$label, "12 s after Save Design the page says:", substr(.uxp_said(second), 1L, 500L), "\n")
    cat("UXP", second$label, "manifest after:", gsub("[[:space:]]+", " ", manifest()), "\n")
    after <- .uxp_files(second$source_dir)
    changed <- union(names(before), names(after))
    changed <- changed[!vapply(changed, function(file) identical(unname(before[file]), unname(after[file])), NA)]
    cat("UXP", second$label, "files changed:", paste(changed, collapse = ", "), "\n")
    expect_match(note, "Design saved; nothing changed.", fixed = TRUE)
    expect_length(changed, 0L)
    if (!prot) .uxp_reset_after_load(second, lane, shown)
  })
}

# Every file of the project, so that "nothing is written" covers the results too.
.uxp_all_files <- function(dir) {
  files <- list.files(dir, recursive = TRUE, all.files = TRUE)
  files <- files[!grepl("[.]log$|(^|/)logs?/", files)]
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}

.uxp_changed <- function(before, after) {
  files <- union(names(before), names(after))
  files[!vapply(files, function(file) identical(unname(before[file]), unname(after[file])), NA)]
}

# What was written to the project. The page's working copy of its tables is a new entry in the session's own store
# (`.workflow-entities`); an entry that was there before must not be rewritten or removed.
.uxp_written <- function(before, after) {
  files <- .uxp_changed(before, after)
  files[!(grepl(".workflow-entities/entities/", files, fixed = TRUE) & !files %in% names(before))]
}

.uxp_steps <- function(app) {
  steps <- e2e_state_digest(app$driver)$step_status_per_omic[[app$omic]]
  paste(names(steps), unlist(steps), sep = "=", collapse = " ")
}

# An analysis run from the loaded session, then "Reset" of everything on the Design page, then Save.
.uxp_reset_after_load <- function(app, lane, shown) {
  project <- dirname(dirname(app$source_dir))
  analysis <- function() {
    .uxp_tab(app, "de")
    Sys.sleep(3)
    gsub("[[:space:]]+", " ", app$driver$get_js(
      "Array.from(document.querySelectorAll('.tab-pane.active')).map(function(e){return e.innerText;}).join(' ')"))
  }
  status <- function() .uxp_text(app, e2e_input_id(app$omic, "da", "da_status"))
  .uxp_tab(app, "de")
  e2e_click_da_run(app$driver, app$omic, timeout = 120000L)
  e2e_wait_for_idle(app$driver, timeout = 300000L)
  Sys.sleep(10)
  e2e_wait_for_idle(app$driver, timeout = 300000L)
  ran <- analysis()
  said <- status()
  cat("UXR", app$label, "analysis status:", substr(said, 1L, 400L), "\n")
  cat("UXR", app$label, "steps after the analysis:", .uxp_steps(app), "\n")

  .uxp_design_tab(app)
  files <- .uxp_all_files(project)
  .uxp_watch(app)
  .uxp_set(app, "reset_scope", "all")
  .uxp_click(app, "reset_changes")
  e2e_wait_for_input_id(app$driver, .uxp_id(app, "confirm_reset"), timeout = 60000L)
  .uxp_click(app, "confirm_reset")
  e2e_wait_for_idle(app$driver, timeout = 120000L)
  done <- "Reset completed: back to the imported sample list."
  expect_match(e2e_read_until(function() .uxp_watched(app), done), done, fixed = TRUE)
  reset <- .uxp_page(app, "after the reset")
  # every run is listed, none with a group, and no comparison
  for (sample in e2e_read_lane_design(lane)$sample) expect_match(reset$table, paste0(" ", sample, " "), fixed = TRUE)
  expect_false(grepl(" KO | WT |uxp_renamed", reset$table))
  expect_false(grepl("KO_vs_WT", reset$comparisons, fixed = TRUE))
  wrote <- .uxp_written(files, .uxp_all_files(project))
  cat("UXR", app$label, "files changed by the reset:", paste(wrote, collapse = ", "), "\n")
  expect_length(wrote, 0L)
  # the analysis page is as it was: the saved design is still the one in use
  expect_identical(status(), said)
  expect_identical(analysis(), ran)

  # Save with no groups assigned is refused and nothing is set back
  .uxp_design_tab(app)
  steps <- .uxp_steps(app)
  files <- .uxp_all_files(project)
  .uxp_watch(app)
  .uxp_click(app, "save_results")
  e2e_wait_for_idle(app$driver, timeout = 180000L)
  refused <- e2e_read_until(function() .uxp_watched(app), "group")
  cat("UXR", app$label, "Save after the reset said:", substr(gsub("[[:space:]]+", " ", refused), 1L, 500L), "\n")
  wrote <- .uxp_written(files, .uxp_all_files(project))
  cat("UXR", app$label, "files changed by that Save:", paste(wrote, collapse = ", "), "\n")
  expect_length(wrote, 0L)
  expect_identical(.uxp_steps(app), steps)
  expect_identical(status(), said)

  # The same data imported again: the page asks first, and says that the analysis starts again. It does: the saved design
  # is not filled in, so Save is refused until the groups are assigned, and the files stay as they were until then.
  .uxp_tab(app, "import")
  e2e_upload_lane_inputs(app$driver, lane)
  files <- .uxp_files(app$source_dir)
  e2e_click_process_import(app$driver, app$omic)
  expect_true(e2e_answer_start_again(app$driver, timeout = 180000L))
  e2e_wait_for_step_status(app$driver, app$omic, "setup_import", "complete", timeout = 180000L)
  again <- .uxp_page(app, "after the data are imported again")
  for (sample in e2e_read_lane_design(lane)$sample) expect_match(again$table, paste0(" ", sample, " "), fixed = TRUE)
  expect_false(grepl(" KO | WT |uxp_renamed", again$table))
  after_import <- .uxp_steps(app)
  cat("UXR", app$label, "steps after the new import:", after_import, "\n")
  expect_false(grepl("differential_analysis=complete|normalization=complete", after_import))
  # the import writes its data files; the saved design and comparisons are the ones saved before
  wrote <- .uxp_changed(files, .uxp_files(app$source_dir))
  cat("UXR", app$label, "files changed by the new import:", paste(wrote, collapse = ", "), "\n")
  expect_length(intersect(wrote, c("design_matrix.tab", "contrast_strings.tab")), 0L)
  files <- .uxp_files(app$source_dir)
  # Save Design is off while no sample has a group, and says so beside the button
  off <- e2e_read_until(function() .uxp_text(app, .uxp_id(app, "save_results_why")), "No sample has a group yet")
  expect_match(off, "Save Design is off. No sample has a group yet.", fixed = TRUE)
  expect_true(app$driver$get_js(sprintf("document.getElementById(%s).disabled",
    jsonlite::toJSON(.uxp_id(app, "save_results"), auto_unbox = TRUE))))
  expect_length(.uxp_changed(files, .uxp_files(app$source_dir)), 0L)

  .uxp_first_design(app, lane, rename = FALSE)
  saved_design <- utils::read.delim(file.path(app$source_dir, "design_matrix.tab"))
  given <- e2e_read_lane_design(lane)
  got <- stats::setNames(saved_design$group, saved_design$Run)
  cat("UXR", app$label, "saved after the new import:", paste(names(got), got, sep = "=", collapse = " "), "\n")
  expect_identical(got[order(names(got))], stats::setNames(given$group, given$sample)[order(given$sample)])
}

# Saved and normalised (that exports the session) without renames; then the names of one sample of each group are
# exchanged and their groups with them, and saved: the design table is the session's again, its names mean other
# samples. Reopened, that session is loaded and the same data imported: each sample has the session's group.
.uxp_corrected <- function(lane_id, omic) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  root <- file.path(tempdir(), paste0("uxc-", lane_id, "-", Sys.getpid()))
  dir.create(root)
  prot <- identical(omic, "proteomics")
  cache <- function() if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "uxp"))
  # the sample names as the page holds them (a DIA run name differs from the design file's in case)
  expected <- groups <- pair <- NULL
  by_name <- function(dir) {
    table <- utils::read.delim(file.path(dir, "design_matrix.tab"))
    stats::setNames(table$group, table$Run)[order(table$Run)]
  }

  first <- .uxp_start(lane_id, omic, root, FALSE)
  e2e_with_failure_artifacts(first$driver, first$label, {
    if (prot) {
      cache()
      e2e_wait_for_selector(first$driver, "prot-import-process", timeout = 180000L)
      e2e_wait_for_idle(first$driver, timeout = 180000L)
    }
    e2e_upload_lane_inputs(first$driver, lane)
    e2e_click_process_import(first$driver, omic)
    e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(first, lane, rename = FALSE)
    expected <- by_name(first$source_dir)
    groups <- unique(unname(expected))
    pair <- vapply(groups[1:2], function(group) names(expected)[expected == group][[1L]], "", USE.NAMES = FALSE)
    .uxp_qc_norm(first, lane_id)

    .uxp_design_tab(first)
    .uxp_set(first, "main_tabs", "Rename Samples")
    for (step in list(c(pair[[1L]], "uxc_held"), c(pair[[2L]], pair[[1L]]), c("uxc_held", pair[[2L]]))) {
      e2e_set_selectize_values(first$driver, .uxp_id(first, "sample_to_rename"), step[[1L]], timeout = 60000L,
        multiple = FALSE)
      .uxp_set(first, "new_sample_name", step[[2L]])
      .uxp_click(first, "rename_sample")
      e2e_wait_for_idle(first$driver, timeout = 120000L)
    }
    .uxp_set(first, "main_tabs", "Assign Metadata")
    for (side in 1:2) {
      e2e_set_selectize_values(first$driver, .uxp_id(first, "selected_runs"), pair[[side]], timeout = 60000L)
      e2e_wait_for_input_id(first$driver, .uxp_id(first, "replicate_start"), timeout = 60000L)
      e2e_set_selectize_values(first$driver, .uxp_id(first, "factor1_select"), groups[[side]], timeout = 60000L,
        multiple = FALSE)
      .uxp_click(first, "assign_metadata")
      e2e_wait_for_idle(first$driver, timeout = 120000L)
    }
    .uxp_click(first, "save_results")
    e2e_wait_for_idle(first$driver, timeout = 120000L)
    try(e2e_click_input_id(first$driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 20000L))
    e2e_wait_for_idle(first$driver, timeout = 240000L)
    Sys.sleep(5)
    cat("UXC", lane_id, "after the second save:", paste(names(by_name(first$source_dir)), by_name(first$source_dir),
      sep = "=", collapse = " "), "\n")
    expect_identical(by_name(first$source_dir), expected)
  })
  e2e_stop_driver(first$driver)

  second <- .uxp_start(lane_id, omic, root, TRUE)
  e2e_with_failure_artifacts(second$driver, second$label, {
    cache()
    .uxp_tab(second, if (prot) "differential_expression" else "de")
    .uxp_watch(second)
    before <- .uxp_files(second$source_dir)
    e2e_click_da_load_session(second$driver, omic, timeout = 120000L)
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    # The project holds newer work than the session (the exchanged names): the load asks before it moves it aside.
    for (confirm in c("confirm_load_session", "confirm_replace_session")) {
      e2e_click_optional_input_id(second$driver, e2e_input_id(omic, "da", confirm), timeout = 240000L)
    }
    Sys.sleep(10)
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    if (prot) {
      # the design was saved again after the session: the session is refused and nothing on disk changes
      said <- e2e_read_until(function() .uxp_watched(second),
        "changed after the session was saved, so the session was not opened")
      cat("UXC", lane_id, "said:", substr(said, 1L, 600L), "\n")
      expect_match(said, "changed after the session was saved, so the session was not opened", fixed = TRUE)
      expect_identical(.uxp_files(second$source_dir), before)
    } else {
    .uxp_page(second, "after the session is loaded")
    .uxp_tab(second, if (prot) "setup" else "import")
    e2e_upload_lane_inputs(second$driver, lane)
    e2e_click_process_import(second$driver, omic)
    e2e_wait_for_step_status(second$driver, omic, "setup_import", "complete", timeout = 180000L)
    rows <- paste0(" ", names(expected), " ", expected, " ")
    page <- e2e_read_until(function() .uxp_page(second, "after the data are imported again"),
      function(page) all(vapply(rows, grepl, NA, x = page$table, fixed = TRUE)))
    cat("UXC", lane_id, "said:", substr(.uxp_said(second), 1L, 600L), "\n")
    # each row of the page's table: the sample name and its group
    for (sample in names(expected)) expect_match(page$table, paste0(" ", sample, " ", expected[[sample]], " "),
      fixed = TRUE, info = sample)
    .uxp_click(second, "save_results")
    e2e_wait_for_idle(second$driver, timeout = 120000L)
    try(e2e_click_input_id(second$driver, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 20000L))
    e2e_wait_for_idle(second$driver, timeout = 240000L)
    Sys.sleep(5)
    cat("UXC", lane_id, "saved:", paste(names(by_name(second$source_dir)), by_name(second$source_dir), sep = "=",
      collapse = " "), "\n")
    expect_identical(by_name(second$source_dir), expected)
    }
  })
}

test_that("UXC lipidomics: a session saved before names were exchanged brings its own names", {
  .uxp_corrected("lipid_canonical", "lipidomics")
})
test_that("UXC metabolomics: a session saved before names were exchanged brings its own names", {
  .uxp_corrected("metab_lc", "metabolomics")
})
test_that("UXC DIA: a session saved before names were exchanged brings its own names", {
  .uxp_corrected("prot_dia", "proteomics")
})

test_that("UXP DIA: the Design page after a reopened session", {
  .uxp_lane("prot_dia", "proteomics")
})
test_that("UXP DIA with limpa: the Design page after a reopened session", {
  .uxp_lane("prot_dia_limpa", "proteomics")
})
test_that("UXP TMT: the Design page after a reopened session", {
  .uxp_lane("prot_tmt", "proteomics")
})
test_that("UXP MaxQuant LFQ: the Design page after a reopened session", {
  .uxp_lane("prot_lfq", "proteomics")
})
test_that("UXP lipidomics: the Design page after a reopened session", {
  .uxp_lane("lipid_canonical", "lipidomics")
})
test_that("UXP metabolomics: the Design page after a reopened session", {
  .uxp_lane("metab_lc", "metabolomics")
})
