library(testthat)

# In the real app: an analysis with chosen options is exported and loaded, then new data is imported in the same window.
# The Normalization and differential pages must show what a new project shows there, not what the load filled in, and the
# new data must run. One case per family.

.uxd_values <- function(driver, ids) lapply(stats::setNames(nm = ids), function(id) driver$get_value(input = id))

# The options of both pages, each read with its tab shown.
.uxd_pages <- function(driver, omic, norm_ids, da_tab, da_ids, norm_tab = "norm") {
  read <- function(tab, ids) {
    e2e_switch_workflow_tab(driver, omic, tab, timeout = 240000L)
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 240000L)
    .uxd_values(driver, ids)
  }
  c(read(norm_tab, norm_ids), read(da_tab, da_ids))
}

.uxd_wait_for_file <- function(path) {
  until <- Sys.time() + 300
  while (!file.exists(path)) {
    if (Sys.time() > until) stop("Timed out waiting for the session file", call. = FALSE)
    Sys.sleep(1)
  }
}

.uxd_start <- function(omic, label, root) {
  driver <- e2e_new_app_driver(case_id = label, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, timeout = 60000L)
  e2e_complete_project_setup(driver, label, root, timeout = 60000L)
  driver
}

.uxd_press_load <- function(driver, omic, button) {
  e2e_click_testid(driver, button, timeout = 240000L)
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
  cat("\n---- said ----\n", said, "\n")
  e2e_wait_for_idle(driver, timeout = 240000L)
}

.uxd_report <- function(omic, fresh, loaded, after) {
  for (id in names(fresh)) cat("\nPAGE |", omic, "|", id, "| new project:", paste(fresh[[id]], collapse = ","),
    "| after the load:", paste(loaded[[id]], collapse = ","), "| after the new import:", paste(after[[id]], collapse = ","))
  cat("\n")
  # The load did fill something, so that the comparison below can fail.
  expect_false(identical(loaded, fresh))
  expect_identical(after, fresh)
}

test_that("E2E-UXD lipidomics: a new import after a load shows the page defaults and runs", {
  skip_if_no_e2e_browser()
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  omic <- "lipidomics"
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  root <- file.path(tempdir(), paste0("E2E-UXD-lipid-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  labels <- c(a = "UXD-lipid-a", b = "UXD-lipid-b")
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  norm_ids <- input("norm", c("ruv_design", "ruv_k_rule", "ruv_k_user", "norm_method"))
  da_ids <- input("da", "formula_string")
  to_quality_control <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "import", timeout = 240000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_answer_start_again(driver)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
    e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    e2e_run_lipid_qc_finalize(driver, timeout = 120000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 120000L)
  }

  first <- .uxd_start(omic, labels[["a"]], root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, labels[["a"]], {
    to_quality_control(first)
    e2e_switch_workflow_tab(first, omic, "norm", timeout = 240000L)
    e2e_set_input_and_idle(first, input("norm", "apply_itsd"), FALSE, timeout = 240000L)
    e2e_set_input_and_idle(first, input("norm", "norm_method"), "quantile", timeout = 240000L)
    e2e_set_input_and_idle(first, input("norm", "ruv_design"), "groups_all_features", timeout = 240000L)
    e2e_set_input_and_idle(first, input("norm", "ruv_k_rule"), "user", timeout = 240000L)
    e2e_set_input_and_idle(first, input("norm", "ruv_k_user"), 1, timeout = 240000L)
    e2e_click_testid(first, "lipid-norm-run", timeout = 240000L)
    e2e_wait_for_norm_step(first, omic, 1L)
    e2e_set_input_and_idle(first, input("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
    e2e_click_input_id(first, input("norm", "skip_correlation_filter"), timeout = 240000L)
    e2e_wait_for_norm_step(first, omic, 2L)
    e2e_click_norm_export(first, omic)
    .uxd_wait_for_file(file.path(e2e_lipidomics_project_paths(root, labels[["a"]])$source_dir, "filtered_session_latest.json"))
    e2e_wait_for_idle(first, timeout = 240000L)
  })
  e2e_stop_driver(first)
  archive <- list.files(e2e_lipidomics_project_paths(root, labels[["a"]])$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
  expect_length(archive, 1L)

  second <- .uxd_start(omic, labels[["b"]], root)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, labels[["b"]], {
    fresh <- .uxd_pages(second, omic, norm_ids, "de", da_ids)
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    e2e_upload_file(second, input("da", "session_archive_standard"), archive)
    Sys.sleep(5)
    e2e_wait_for_idle(second, timeout = 240000L)
    .uxd_press_load(second, omic, "lipid-da-load-session")
    loaded <- .uxd_pages(second, omic, norm_ids, "de", da_ids)
    to_quality_control(second)
    after <- .uxd_pages(second, omic, norm_ids, "de", da_ids)
    .uxd_report(omic, fresh, loaded, after)
    e2e_run_lipid_normalization_export(second, timeout = 240000L)
    e2e_wait_for_step_status(second, omic, "normalization", "complete", timeout = 240000L)
    e2e_switch_workflow_tab(second, omic, "de", timeout = 240000L)
    e2e_click_da_run(second, omic, timeout = 240000L)
    e2e_wait_for_step_status(second, omic, "differential_analysis", "complete", timeout = 240000L)
    e2e_assert_no_error_notifications(second)
  })
})

test_that("E2E-UXD transcriptomics: a new import after a load shows the page defaults and runs", {
  skip_if_no_e2e_browser()
  skipWithoutTrxDeclReference()
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  omic <- "transcriptomics"
  h <- new.env(parent = environment())
  for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, h)
  }
  reference <- trxDeclReference("trx_edge_12")
  design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
  root <- file.path(tempdir(), paste0("E2E-UXD-trx-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  labels <- c(a = "UXD-trx-a", b = "UXD-trx-b")
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  norm_ids <- input("norm", c("ruv_design", "ruv_k_rule", "ruv_k_user"))
  da_ids <- input("da", c("da_test", "formula_string"))
  timeout <- 300000L
  to_quality_control <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "import", timeout = timeout)
    h$.e2e_trx_import(driver, file.path(reference$dir, "counts.tsv"), timeout)
    e2e_answer_start_again(driver)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = timeout)
    h$.e2e_trx_design(driver, design, timeout)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = timeout)
    h$.e2e_trx_qc(driver, timeout)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = timeout)
  }
  normalise <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = timeout)
    e2e_click_testid(driver, "trx-norm-run", timeout = timeout)
    e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = timeout)
  }
  differential <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "de", timeout = timeout)
    e2e_click_testid(driver, "trx-da-run", timeout = timeout)
    e2e_wait_for_step_status(driver, omic, "differential_analysis", "complete", timeout = timeout)
  }

  first <- .uxd_start(omic, labels[["a"]], root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, labels[["a"]], {
    to_quality_control(first)
    e2e_switch_workflow_tab(first, omic, "norm", timeout = timeout)
    e2e_set_input_and_idle(first, input("norm", "ruv_design"), "groups_all_features", timeout = timeout)
    e2e_set_input_and_idle(first, input("norm", "ruv_k_rule"), "user", timeout = timeout)
    e2e_set_input_and_idle(first, input("norm", "ruv_k_user"), 2, timeout = timeout)
    normalise(first)
    e2e_switch_workflow_tab(first, omic, "de", timeout = timeout)
    e2e_set_input_and_idle(first, input("da", "da_test"), "limma_voom", timeout = timeout)
    differential(first)
    e2e_switch_workflow_tab(first, omic, "norm", timeout = timeout)
    e2e_click_testid(first, "trx-norm-export-session", timeout = timeout)
    .uxd_wait_for_file(file.path(h$.e2e_trx_project_paths(root, labels[["a"]])$source_dir, "filtered_session_latest.json"))
    e2e_wait_for_idle(first, timeout = timeout)
  })
  e2e_stop_driver(first)
  archive <- list.files(h$.e2e_trx_project_paths(root, labels[["a"]])$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
  expect_length(archive, 1L)

  second <- .uxd_start(omic, labels[["b"]], root)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, labels[["b"]], {
    fresh <- .uxd_pages(second, omic, norm_ids, "de", da_ids)
    e2e_switch_workflow_tab(second, omic, "de", timeout = timeout)
    e2e_upload_file(second, input("da", "session_archive_standard"), archive)
    Sys.sleep(5)
    e2e_wait_for_idle(second, timeout = timeout)
    .uxd_press_load(second, omic, "trx-da-load-session")
    loaded <- .uxd_pages(second, omic, norm_ids, "de", da_ids)
    to_quality_control(second)
    after <- .uxd_pages(second, omic, norm_ids, "de", da_ids)
    .uxd_report(omic, fresh, loaded, after)
    normalise(second)
    differential(second)
    e2e_assert_no_error_notifications(second)
  })
})

test_that("E2E-UXD proteomics: a new import after a load shows the page defaults and runs", {
  skip_if_no_e2e_browser()
  # The product's RUV panel, as the other cases: with it off (the browser harness's default) the tab has no observer that
  # puts a loaded run's options back to the page's defaults at a new import.
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  omic <- "proteomics"
  lane <- read_e2e_manifest()[["prot_dia"]]
  root <- file.path(tempdir(), paste0("E2E-UXD-prot-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  label <- "UXD-prot-a"
  paths <- e2e_proteomics_project_paths(root, label)
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  norm_ids <- input("norm", c("norm_method", "min_pearson_correlation_threshold"))
  da_ids <- input("da", c("formula_string", "da_q_val_thresh", "treat_lfc_cutoff", "da_significance_method"))
  to_quality_control <- function(driver) {
    guiEntryInstallUniprotCache(paths)
    e2e_switch_workflow_tab(driver, omic, "setup_import", timeout = 240000L)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_answer_start_again(driver)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
    e2e_run_prot_dia_qc(driver, timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L)
  }
  differential <- function(driver) {
    e2e_switch_workflow_tab(driver, omic, "differential_expression", timeout = 240000L)
    e2e_click_da_run(driver, omic)
    e2e_click_optional_input_id(driver, input("da", "acknowledge_qvalue_warning"), timeout = 240000L)
    e2e_wait_for_step_status(driver, omic, "differential_expression", "complete", timeout = 600000L)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }

  first <- .uxd_start(omic, label, root)
  on.exit(e2e_stop_driver(first), add = TRUE)
  e2e_with_failure_artifacts(first, label, {
    to_quality_control(first)
    e2e_switch_workflow_tab(first, omic, "normalization", timeout = 240000L)
    e2e_set_input_and_idle(first, input("norm", "norm_method"), "quantile", timeout = 240000L)
    e2e_run_prot_normalization_export(first, timeout = 900000L)
    e2e_wait_for_step_status(first, omic, "normalization", "complete", timeout = 900000L)
    differential(first)
    e2e_switch_workflow_tab(first, omic, "normalization", timeout = 240000L)
    .uxd_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
  })
  e2e_stop_driver(first)

  # The same project opened again: the test file chooser cannot hand a proteomics archive to another project.
  second <- .uxd_start(omic, label, root)
  on.exit(e2e_stop_driver(second), add = TRUE)
  e2e_with_failure_artifacts(second, paste0(label, "-again"), {
    e2e_click_testid(second, "btn-reuse-project", timeout = 60000L)
    e2e_wait_for_idle(second, timeout = 240000L)
    fresh <- .uxd_pages(second, omic, norm_ids, "differential_expression", da_ids, "normalization")
    e2e_switch_workflow_tab(second, omic, "differential_expression", timeout = 240000L)
    .uxd_press_load_prot <- function() {
      e2e_click_da_load_session(second, omic)
      until <- Sys.time() + 600
      said <- ""
      while (!grepl("Next: press 'Run DA Analysis'", said, fixed = TRUE) && Sys.time() < until) {
        Sys.sleep(1)
        for (confirm in c("confirm_load_session", "confirm_replace_session")) second$get_js(sprintf(
          "var b=document.getElementById(%s); if (b) b.click(); true",
          jsonlite::toJSON(input("da", confirm), auto_unbox = TRUE)))
        said <- as.character(second$get_js(
          "Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' ')"))
      }
      cat("\n---- said ----\n", said, "\n")
      e2e_wait_for_idle(second, timeout = 600000L)
    }
    .uxd_press_load_prot()
    loaded <- .uxd_pages(second, omic, norm_ids, "differential_expression", da_ids, "normalization")
    to_quality_control(second)
    after <- .uxd_pages(second, omic, norm_ids, "differential_expression", da_ids, "normalization")
    .uxd_report(omic, fresh, loaded, after)
    e2e_run_prot_normalization_export(second, timeout = 900000L)
    e2e_wait_for_step_status(second, omic, "normalization", "complete", timeout = 900000L)
    differential(second)
    e2e_assert_no_error_notifications(second)
  })
})
