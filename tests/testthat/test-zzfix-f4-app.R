# Probe only: the running app with a comparison the model cannot estimate (C measured only in batch 2), then numbered
# replicates in the formula. Lipidomics, then proteomics LFQ. Lines starting AUD are the evidence.
.f4_text <- function(a, id) substr(gsub("[[:space:]]+", " ", audJs(a, sprintf("(document.getElementById('%s')||{}).innerText", id))), 1, 1500)
.f4_record <- function(a, label) {
  files <- list.files(a$paths$base_dir, pattern = "analysis_record.json$", recursive = TRUE, full.names = TRUE)
  if (!length(files)) return(aud(a$lane, "|", label, "| no analysis_record.json"))
  model <- jsonlite::read_json(files[order(file.mtime(files), decreasing = TRUE)][1L], simplifyVector = FALSE)$analyses$differential_abundance$model
  aud(a$lane, "|", label, "| record:", as.character(jsonlite::toJSON(model[intersect(c("formula_used", "not_estimable", "da_residual_df"), names(model))], auto_unbox = TRUE)))
}
.f4_report <- function(a, label) {
  files <- list.files(a$paths$base_dir, pattern = "_report_.*[.]docx$", recursive = TRUE, full.names = TRUE)
  if (!length(files)) return(aud(a$lane, "|", label, "| no report"))
  xml <- paste(readLines(unz(files[order(file.mtime(files), decreasing = TRUE)][1L], "word/document.xml"), warn = FALSE), collapse = "")
  text <- gsub("<[^>]+>", "", gsub("</w:p>", "\n", xml))
  aud(a$lane, "|", label, "| report:", paste(grep("not tested|left out|used as|repeat", strsplit(text, "\n")[[1L]], value = TRUE), collapse = " / "))
}
.f4 <- function(lane_id) {
  skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; omic <- lane$omic_type
  a <- c(audAppStart(paste0("F4-", lane_id), omic, file.path(tempdir(), paste0("f4-", lane_id))), lane = lane_id); d <- a$d; t <- 60000L
  b <- function(x) e2e_input_id(omic, "design", paste0("builder-", x))
  e2e_upload_lane_inputs(d, lane); e2e_click_process_import(d, omic); e2e_wait_for_step_status(d, omic, "setup_import", "complete", timeout = 180000L)
  design <- e2e_read_lane_design(lane); audGo(a, "design")
  groups <- rep(c("A", "B", "C"), length.out = nrow(design)); groups <- sort(groups)
  e2e_set_input_and_idle(d, b("main_tabs"), "Factors", timeout = t)
  for (g in unique(groups)) { e2e_set_input_and_idle(d, b("new_factor"), g, timeout = t); e2e_click_input_id(d, b("add_factor"), timeout = t) }
  e2e_set_input_and_idle(d, b("main_tabs"), "Assign Metadata", timeout = t)
  sample <- e2e_match_available_values(design$sample, e2e_selectize_option_values(d, b("selected_runs"), timeout = t))
  for (g in unique(groups)) { e2e_set_selectize_values(d, b("selected_runs"), sample[groups == g], timeout = t); e2e_wait_for_input_id(d, b("replicate_start"), timeout = t)
    e2e_set_selectize_values(d, b("factor1_select"), g, timeout = t, multiple = FALSE); e2e_click_input_id(d, b("assign_metadata"), timeout = t) }
  for (v in c("1", "2")) { e2e_set_selectize_values(d, b("selected_runs"), sample[(groups == "C") == (v == "2")], timeout = t); e2e_set_input_and_idle(d, b("batch_value"), v, timeout = t); e2e_click_input_id(d, b("assign_batch"), timeout = t) }
  e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = t)
  for (g in c("B", "C")) { ch <- e2e_selectize_option_values(d, b("contrast_group1"), timeout = t)
    e2e_set_selectize_values(d, b("contrast_group1"), e2e_match_available_values(g, ch), timeout = t, multiple = FALSE); e2e_set_selectize_values(d, b("contrast_group2"), e2e_match_available_values("A", ch), timeout = t, multiple = FALSE); e2e_click_input_id(d, b("add_contrast"), timeout = t) }
  e2e_set_input_and_idle(d, b("main_tabs"), "Formula", timeout = t); e2e_set_input_and_idle(d, b("formula_string"), "~ 0 + group + batch", timeout = t)
  Sys.sleep(3); aud(lane_id, "| design page:", .f4_text(a, b("residual_df_line")))
  e2e_click_input_id(d, b("save_results"), timeout = 120000L); e2e_wait_for_step_status(d, omic, "design_matrix", "complete", timeout = 180000L)
  audAppNorm(a)
  run <- function(label, formula = NULL) tryCatch({
    audAppRun(a, label, formula); Sys.sleep(5); audGo(a, "da")
    aud(lane_id, "|", label, "| analysis page:", .f4_text(a, e2e_input_id(omic, "da", "da_residual_df_lines")))
    audAppRecords(a, label); .f4_record(a, label); .f4_report(a, label)
  }, error = function(e) { aud(lane_id, "|", label, "| APP ERROR:", gsub("\\s+", " ", substr(conditionMessage(e), 1, 500))); audSaid(a, label) })
  run("batch confounded")
  run("replicates", "~ 0 + group + replicates")
  testthat::succeed()
}
test_that("probe: a comparison the model cannot estimate, lipidomics", .f4("lipid_canonical"))
test_that("probe: a comparison the model cannot estimate, proteomics LFQ", .f4("prot_lfq"))
