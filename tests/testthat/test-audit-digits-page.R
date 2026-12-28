library(testthat)
# Audit: DIA with groups 11h and 1h through analysis, summary and a reopened session: where does the internal name grp_ show?
here <- environment(); for (e in parse(testthat::test_path("test-ux-fix2-session-d-folder-e2e.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, here)
adg <- function(...) message("ADG ", gsub("\\s+", " ", paste0(...)))
adgScan <- function(root) for (f in list.files(root, recursive = TRUE, full.names = TRUE)) { short <- sub(root, "", f, fixed = TRUE); if (grepl("grp_[0-9]", basename(f))) adg("FILE NAME ", short)
  parts <- f; if (grepl("[.](xlsx|docx)$", f)) { x <- tempfile("adgx"); dir.create(x); try(utils::unzip(f, exdir = x), silent = TRUE); parts <- list.files(x, "[.]xml$", recursive = TRUE, full.names = TRUE) }
  if (grepl("[.]rds$", f, ignore.case = TRUE)) { v <- tryCatch(readRDS(f), error = function(e) NULL); txt <- tryCatch(paste(capture.output(str(v, max.level = 5, vec.len = 20)), collapse = "\n"), error = function(e) ""); if (grepl("grp_[0-9]", txt)) adg("RDS ", short, " : ", regmatches(txt, regexpr(".{0,60}grp_[0-9].{0,40}", txt))); next }
  for (p in parts) { b <- tryCatch(readBin(p, "raw", file.size(p)), error = function(e) raw()); b[b == 0] <- as.raw(32); s <- rawToChar(b); if (length(m <- grep("grp_[0-9]", s, useBytes = TRUE))) adg("CONTENT ", short, " : ", regmatches(s, regexpr(".{0,60}grp_[0-9].{0,40}", s, useBytes = TRUE, perl = TRUE))) } }
adgPage <- function(d, what) adg(what, " | grp_ on the page: ", d$get_js("(document.body.innerHTML.match(/.{0,50}grp_[0-9].{0,40}/g)||[]).slice(0,5).join(' ## ')"), " | comparison boxes: ",
  d$get_js("Array.from(document.querySelectorAll('select[id*=contrast]')).map(function(s){return s.id.split('-').pop()+'='+Array.from(s.options).map(function(o){return o.value;}).join(',');}).join(' ; ')"))
test_that("ADG", { skip_if_no_e2e_browser(); omic <- "proteomics"; label <- "ADG"; lane <- read_e2e_manifest()[["prot_dia"]]; lane$expected_contrasts <- list("11h_vs_1h")
  root <- file.path(tempdir(), paste0("ADG-", Sys.getpid())); dir.create(root); d <- .uxf2_start(omic, label, root); on.exit(e2e_stop_driver(d), add = TRUE); paths <- e2e_proteomics_project_paths(root, label); guiEntryInstallUniprotCache(paths)
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_answer_start_again(d); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
  f <- e2e_complete_prot_design_from_manifest; environment(f) <- list2env(list(e2e_read_lane_design = function(lane) { x <- e2e_read_lane_design(lane); x$group <- ifelse(x$group == "KO", "11h", "1h"); x }), parent = environment(f))
  f(d, lane, timeout = 180000L); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
  e2e_run_prot_dia_qc(d, timeout = 240000L); e2e_wait_for_step_status(d, omic, "quality_control", "complete", timeout = 240000L)
  e2e_run_prot_normalization_export(d, timeout = 900000L); e2e_wait_for_step_status(d, omic, "normalization", "complete", timeout = 900000L)
  e2e_run_prot_da(d, timeout = 240000L); e2e_wait_for_step_status(d, omic, "differential_expression", "complete", timeout = 300000L); Sys.sleep(10); adgPage(d, "after the analysis")
  tryCatch({ s <- e2e_run_prot_enrichment_backend(d, "gprofiler2", expected_contrast = "11h_vs_1h", timeout = 120000L); adg("enrichment: ", s$status_text) }, error = function(e) adg("enrichment not finished: ", substr(conditionMessage(e), 1, 300))); adgPage(d, "enrichment page")
  tryCatch({ e2e_run_prot_summary_report(d, lane, file.path(root, label), label, case_id = "ADG", timeout = 300000L); adg("summary done") }, error = function(e) adg("summary not finished: ", substr(conditionMessage(e), 1, 300)))
  Sys.sleep(10); adg("files naming the comparison: ", paste(unique(basename(list.files(root, "1h", recursive = TRUE))), collapse = ", ")); adgScan(root); e2e_stop_driver(d)
  d2 <- .uxf2_start(omic, label, root, reopen = TRUE); on.exit(e2e_stop_driver(d2), add = TRUE); guiEntryInstallUniprotCache(paths); e2e_switch_workflow_tab(d2, omic, "differential_expression", timeout = 240000L)
  e2e_click_da_load_session(d2, omic, timeout = 240000L); .uxf2_load(d2, omic); Sys.sleep(8); adgPage(d2, "reopened session"); adg("reopened, status: ", d2$get_js(sprintf("(document.getElementById('%s')||{}).innerText||'absent'", e2e_input_id(omic, "da", "da_status"))))
  expect_true(TRUE) })
