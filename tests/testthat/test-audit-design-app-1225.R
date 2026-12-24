# Audit probe (branch audit-design-1225 only): what the author did not prove in the running app. Lines starting `AUA`.
pre <- parse("test-e2e-ux-fix2-design.R"); for (e in pre) if (identical(e[[1L]], as.name("<-"))) eval(e, globalenv())
AUA_FILES <- "^(design_matrix|contrast_strings|data_cln.*|assay_manifest|column_mapping|manifest|config)\\.(tab|txt|json|ini)$"
aua <- function(...) cat("AUA", ..., "\n")
aua_start <- function(id, omic, lane, envir, import = TRUE) {
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  root <- file.path(tempdir(), paste0(id, "-", Sys.getpid())); dir.create(root)
  driver <- e2e_new_app_driver(case_id = id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
  e2e_select_omics(driver, omic, assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, id, root, timeout = 60000L)
  paths <- switch(omic, proteomics = e2e_proteomics_project_paths(root, id), lipidomics = e2e_lipidomics_project_paths(root, id))
  app <- list(driver = driver, omic = omic, paths = paths)
  if (omic == "proteomics") guiEntryInstallUniprotCache(paths)
  if (import) { e2e_upload_lane_inputs(driver, lane); e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L) }
  .uxd_notes(app, "start")
  e2e_switch_workflow_tab(driver, omic, if (omic == "proteomics") "design_matrix" else "design", timeout = 120000L)
  e2e_wait_for_idle(driver, timeout = 120000L); app
}
aua_assign <- function(app, runs, f1, f2 = NULL, f3 = NULL) {
  .uxd_set(app, "main_tabs", "Assign Metadata"); .uxd_select(app, "selected_runs", runs, TRUE)
  e2e_wait_for_input_id(app$driver, .uxd_id(app, "replicate_start"), timeout = 60000L)
  .uxd_select(app, "factor1_select", f1); if (!is.null(f2)) .uxd_select(app, "factor2_select", f2); if (!is.null(f3)) .uxd_select(app, "factor3_select", f3)
  .uxd_click(app, "assign_metadata") }
aua_factors <- function(app, x) { .uxd_set(app, "main_tabs", "Factors"); for (f in x) { .uxd_set(app, "new_factor", f); .uxd_click(app, "add_factor") } }
aua_contrast <- function(app, a, b) { .uxd_set(app, "main_tabs", "Contrasts"); .uxd_select(app, "contrast_group1", a); .uxd_select(app, "contrast_group2", b); .uxd_click(app, "add_contrast") }
aua_save <- function(app, when) { .uxd_click(app, "save_results"); Sys.sleep(3); e2e_wait_for_idle(app$driver, timeout = 180000L); .uxd_notes(app, when)
  aua(app$omic, when, "windows:", .uxd_text(app, ".modal-body"), "| folder:", list.files(app$paths$source_dir, AUA_FILES)) }
aua_import <- function(app, folder, when) {
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "show_import_modal"), timeout = 120000L)
  e2e_set_input_and_idle(app$driver, e2e_input_id(app$omic, "design", if (app$omic == "proteomics") "import_dir_text" else "import_dir"), folder, timeout = 60000L)
  e2e_click_input_id(app$driver, e2e_input_id(app$omic, "design", "confirm_import"), timeout = 120000L); Sys.sleep(3)
  e2e_wait_for_idle(app$driver, timeout = 180000L); .uxd_notes(app, when); aua(app$omic, when, "windows:", .uxd_text(app, ".modal-body"))
  .uxd_set(app, "main_tabs", "Assign Metadata"); aua(app$omic, when, "listed:", .uxd_runs(app)) }
aua_main <- function(omic, lane_id) test_that(paste("AUA", omic, lane_id), {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; folder <- tempfile("aua-saved-"); dir.create(folder)
  app <- aua_start(paste0("AUA-", lane_id), omic, lane, environment()); runs <- .uxd_runs(app); design <- e2e_read_lane_design(lane)
  g <- split(design$sample, design$group); g <- lapply(g, e2e_match_available_values, available = runs)
  aua(omic, "listed after import:", runs); aua_factors(app, c("KO", "WT", "m", "aa", "zz"))
  for (n in names(g)) { h <- length(g[[n]]) %/% 2L; aua_assign(app, g[[n]][seq_len(h)], n, "m", "zz"); aua_assign(app, g[[n]][-seq_len(h)], n, "m", "aa") }
  aua_contrast(app, "KO_m_zz", "WT_m_zz")
  if (omic == "proteomics") { .uxd_set(app, "main_tabs", "Formula"); .uxd_set(app, "formula_string", "~ 0 + group + nonsense"); aua_save(app, "refused design")
    aua("status after refusal:", e2e_digest_step_status(e2e_state_digest(app$driver), omic, "design_matrix")); aua_save(app, "refused design again")
    .uxd_set(app, "formula_string", "~ 0 + group") }
  aua_save(app, "three factors"); file.copy(list.files(app$paths$source_dir, AUA_FILES, full.names = TRUE), folder)
  few <- tempfile("aua-few-"); dir.create(few); d <- utils::read.delim(file.path(folder, "design_matrix.tab"), colClasses = "character")
  gone <- d$Run[[1L]]; utils::write.table(d[-1L, ], file.path(few, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  aua(omic, "design file without", gone); aua_import(app, few, "new design"); aua_save(app, "saved with a sample without group")
  .uxd_set(app, "main_tabs", "Remove Samples"); .uxd_select(app, "samples_to_remove", gone, TRUE); .uxd_click(app, "remove_samples"); aua_contrast(app, "KO_m_aa", "WT_m_aa"); aua_save(app, "saved after removing it")
  e2e_stop_driver(app$driver)
  second <- aua_start(paste0("AUA2-", lane_id), omic, lane, environment(), import = FALSE); aua_import(second, folder, "opened in a new project")
  aua(omic, "factor3 labels:", e2e_selectize_option_values(second$driver, .uxd_id(second, "factor3_select"), timeout = 60000L)); aua(omic, "comparisons:", .uxd_comparisons(second))
  expect_true(TRUE)
})
aua_main("proteomics", "prot_lfq"); aua_main("lipidomics", "lipid_canonical")

test_that("AUA TMT plex sentence", {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[["prot_tmt"]]
  for (batch in c(FALSE, TRUE)) { app <- aua_start(paste0("AUATMT", batch), "proteomics", lane, environment()); runs <- .uxd_runs(app); design <- e2e_read_lane_design(lane)
    g <- lapply(split(design$sample, design$group), e2e_match_available_values, available = runs); aua_factors(app, names(g)); for (n in names(g)) aua_assign(app, g[[n]], n)
    if (batch) for (v in 1:2) { .uxd_select(app, "selected_runs", unlist(lapply(g, function(x) x[seq_along(x) %% 2L == v - 1L])), TRUE); .uxd_set(app, "batch_value", as.character(v)); .uxd_click(app, "assign_batch") }
    aua_contrast(app, "KO", "WT"); aua_save(app, "TMT design"); e2e_run_prot_protein_qc(app$driver, timeout = 180000L); e2e_wait_for_step_status(app$driver, "proteomics", "quality_control", "complete", timeout = 180000L)
    e2e_switch_workflow_tab(app$driver, "proteomics", "normalization"); Sys.sleep(15); e2e_wait_for_idle(app$driver, timeout = 120000L)
    aua("TMT batch entered", batch, "| sentence:", .uxd_text(app, "[id$=ruv_default_note]"), "| selected:", app$driver$get_js("(document.querySelector('input[name$=ruv_design]:checked')||{}).value||'none checked'")); e2e_stop_driver(app$driver) }
  expect_true(TRUE)
})

test_that("AUA the design applet over setupDirectories()", {
  skip_if_no_e2e_browser(); base <- tempfile("aua-applet-"); dir.create(base); pkg <- normalizePath(file.path("..", "..")); log <- tempfile()
  p <- callr::r_bg(function(base, pkg) { pkgload::load_all(pkg, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE); options(shiny.port = 7651L)
    e <- new.env(parent = globalenv()); e$base <- base
    eval(quote({ project_dirs <- MultiScholaR::setupDirectories(base_dir = base, omic_types = "proteomics", label = "exp", force = TRUE); print(names(project_dirs)); print(names(project_dirs[[1]]))
      data_tbl <- data.frame(Run = rep(c("S1", "S2", "S3", "S4"), each = 2), Protein.Group = rep(c("P1", "P2"), 4), Stripped.Sequence = "AAK", Precursor.Quantity = 1:8 * 10, Q.Value = 0.001)
      config_list <- list(deAnalysisParameters = list(formula_string = "~ 0 + group")); options(browser = function(url) invisible(NULL))
      r <- MultiScholaR::RunApplet("designMatrix", "proteomics", "exp", force = TRUE); print(names(r)); print(r$design_matrix); print(list.files(base, recursive = TRUE)) }), e) },
    list(base = base, pkg = pkg), stdout = log, stderr = "2>&1")
  withr::defer(if (p$is_alive()) p$kill())
  for (i in 1:90) { if (!p$is_alive() || !inherits(try(suppressWarnings(readLines("http://127.0.0.1:7651", n = 1L)), silent = TRUE), "try-error")) break; Sys.sleep(2) }
  try({ d <- shinytest2::AppDriver$new("http://127.0.0.1:7651", load_timeout = 60000)
    set <- function(id, v) { d$run_js(sprintf("Shiny.setInputValue('designBuilder-%s', %s, {priority:'event'})", id, jsonlite::toJSON(v, auto_unbox = TRUE))); Sys.sleep(2) }
    n <- 0; for (f in c("Ctl", "Trt")) { set("new_factor", f); set("add_factor", n <- n + 1) }
    for (x in list(list(c("S1", "S2"), "Ctl"), list(c("S3", "S4"), "Trt"))) { set("selected_runs", x[[1]]); set("factor1_select", x[[2]]); set("factor2_select", ""); set("factor3_select", ""); set("replicate_start", 1); set("assign_metadata", n <- n + 1) }
    set("contrast_group1", "Trt"); set("contrast_group2", "Ctl"); set("add_contrast", 1); set("formula_string", "~ 0 + group"); set("save_results", 1); Sys.sleep(8)
    aua("applet says:", try(d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText}).join(' | ')"), silent = TRUE)) })
  p$wait(20000); aua("applet still running:", p$is_alive()); cat(paste("AUA applet:", utils::tail(readLines(log), 40)), sep = "\n"); expect_true(TRUE)
})
