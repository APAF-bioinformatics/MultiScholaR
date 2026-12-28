library(testthat)
# Audit: a comparison with two meanings, on the page: Save refused and nothing saved; corrected and saved; an earlier folder with the bare text, run.
here <- environment(); for (e in parse(testthat::test_path("test-ux-fix2-session-d-folder-e2e.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, here)
ampTell <- function(...) message("AMP ", gsub("\\s+", " ", paste0(...)))
ampNotes <- function(d) as.character(d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' // ')"))
ampDesign <- function(f, groups, contrast) { environment(f) <- list2env(list(e2e_read_lane_design = function(lane) { d <- e2e_read_lane_design(lane); d$group <- rep(groups, length.out = nrow(d)); d }), parent = environment(f))
  function(driver, lane) { lane$expected_contrasts <- list(contrast); f(driver, lane, timeout = 180000L) } }
ampStart <- function(omic, label, groups, contrast) { lane <- read_e2e_manifest()[[if (omic == "proteomics") "prot_dia" else "lipid_canonical"]]
  root <- file.path(tempdir(), paste0(label, "-", Sys.getpid())); dir.create(root, recursive = TRUE, showWarnings = FALSE); d <- .uxf2_start(omic, label, root)
  paths <- if (omic == "proteomics") e2e_proteomics_project_paths(root, label) else e2e_lipidomics_project_paths(root, label)
  if (omic == "proteomics") guiEntryInstallUniprotCache(paths)
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_answer_start_again(d); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
  before <- sort(list.files(paths$source_dir)); ampDesign(if (omic == "proteomics") e2e_complete_prot_design_from_manifest else e2e_complete_lipid_design_from_manifest, groups, contrast)(d, lane)
  Sys.sleep(6); list(d = d, root = root, paths = paths, before = before, lane = lane) }
ampState <- function(s, omic, what) ampTell(omic, " ", what, " | page: ", ampNotes(s$d), " | design step: ", e2e_digest_step_status(e2e_state_digest(s$d), omic, "design_matrix"), " | new files: ", paste(setdiff(list.files(s$paths$source_dir), s$before), collapse = ","),
  " | comparisons file: ", paste(tryCatch(readLines(file.path(s$paths$source_dir, "contrast_strings.tab"), warn = FALSE), error = function(e) "none", warning = function(e) "none"), collapse = ","))
test_that("AMP run of an earlier folder", { skip_if_no_e2e_browser(); omic <- "proteomics"
  s <- ampStart(omic, "AMP-r", c("A", "B", "groupA", "groupB"), "groupB_vs_groupA"); on.exit(e2e_stop_driver(s$d), add = TRUE); ampState(s, omic, "Save of groupB_vs_groupA")
  e2e_wait_for_step_status(s$d, omic, "design_matrix", "complete", timeout = 180000L)
  files <- list.files(s$root, recursive = TRUE, full.names = TRUE); files <- files[!grepl("[.](log|txt)$|/logs?/|workflow_state|[.]store", files)]; kept <- tools::md5sum(files); b <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
  e2e_set_input_and_idle(s$d, b("main_tabs"), "Contrasts", timeout = 90000L); Sys.sleep(4); e2e_set_selectize_values(s$d, b("contrast_group1"), "B", timeout = 90000L, multiple = FALSE); e2e_set_selectize_values(s$d, b("contrast_group2"), "A", timeout = 90000L, multiple = FALSE)
  e2e_click_input_id(s$d, b("add_contrast"), timeout = 90000L); e2e_click_input_id(s$d, b("save_results"), timeout = 90000L); Sys.sleep(6); e2e_click_optional_input_id(s$d, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 20000L); Sys.sleep(6)
  ampState(s, omic, "second Save with B_vs_A added"); now <- tools::md5sum(names(kept)); ampTell("files watched: ", length(kept), " | changed by the refused Save: ", paste(basename(names(kept))[is.na(now) | now != kept], collapse = ","), " | new: ", paste(setdiff(basename(list.files(s$root, recursive = TRUE)), basename(files)), collapse = ","))
  e2e_stop_driver(s$d)
  folder <- .uxf2_folder(s$paths$source_dir, "~ -1 + group"); writeLines("groupB-groupA", file.path(folder, "contrast_strings.tab"))
  d <- .uxf2_start(omic, "AMP-r2", s$root); on.exit(e2e_stop_driver(d), add = TRUE); paths <- e2e_proteomics_project_paths(s$root, "AMP-r2"); guiEntryInstallUniprotCache(paths)
  e2e_switch_workflow_tab(d, omic, "design_matrix", timeout = 240000L); e2e_click_testid(d, "prot-design-import-existing", timeout = 120000L)
  e2e_set_input_and_idle(d, e2e_input_id(omic, "design", "import_dir_text"), folder, timeout = 60000L); e2e_click_testid(d, "prot-design-import-confirm", timeout = 120000L)
  e2e_answer_start_again(d); e2e_click_optional_input_id(d, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = 120000L); Sys.sleep(5); ampTell("after the folder import: ", ampNotes(d))
  e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
  e2e_run_prot_dia_qc(d, timeout = 240000L); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = 240000L)
  e2e_run_prot_normalization_export(d, timeout = 900000L); e2e_wait_for_step_status(d, omic, "normalization", "complete", timeout = 900000L)
  e2e_switch_workflow_tab(d, omic, "differential_expression", timeout = 240000L); Sys.sleep(5)
  d$run_js("window.__n=[];var f=function(){document.querySelectorAll('.shiny-notification').forEach(function(e){if(window.__n.indexOf(e.innerText)<0)window.__n.push(e.innerText);});};new MutationObserver(f).observe(document.body,{childList:true,subtree:true,characterData:true});")
  e2e_click_da_run(d, omic, timeout = 240000L); Sys.sleep(75)
  ampTell("run | notices: ", d$get_js("window.__n.join(' // ')"), " | status: ", d$get_js(sprintf("(document.getElementById('%s')||{}).innerText||'absent'", e2e_input_id(omic, "da", "da_status"))),
    " | step: ", e2e_digest_step_status(e2e_state_digest(d), omic, "differential_expression"), " | da files: ", paste(list.files(paths$source_dir, "da_|de_", recursive = TRUE), collapse = ","))
  expect_true(TRUE) })
