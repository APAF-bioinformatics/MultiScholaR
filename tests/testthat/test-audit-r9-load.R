# Audit probe (synthetic data only). Proteomics designs of three groups: the pairs compared without comparisons, by value,
# in each route; the page, the copy and the report. LFQ also: comparisons taken out after the analysis; a refused run, a
# session load. Lines starting R7| are the evidence.
for (e in parse(testthat::test_path("test-e2e-ux-export-buttons.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
r7_say <- function(...) cat("\nR7|", ..., "\n")
r7_js <- function(driver, id, what = "textContent") gsub("\\s+", " ", paste(driver$get_js(sprintf("(document.getElementById(%s)||{}).%s||'(none)'",
  jsonlite::toJSON(id, auto_unbox = TRUE), what)), collapse = " "))
r7_lane <- function(lane_id, held = TRUE, groups = 3L, after = function(x) NULL) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("R7-", lane_id, if (!held) "-typed", if (groups == 2L) "-two")
  home <- environment(e2e_complete_prot_design_from_manifest)
  original <- get("e2e_read_lane_design", envir = home)
  # three groups in an order that is not alphabetical: WT, MID, KO
  three <- function(lane) { d <- original(lane); if (groups == 2L) return(d); wt <- which(d$group == "WT"); ko <- which(d$group == "KO")
    if (length(wt) >= 4L) d$group[utils::tail(wt, 2L)] <- "MID" else { d$group[wt[3L]] <- "MID"; d$group[ko[1L]] <- "MID" }
    d[order(match(d$group, c("WT", "MID", "KO"))), ] }
  locked <- bindingIsLocked("e2e_read_lane_design", home); if (locked) unlockBinding("e2e_read_lane_design", home)
  assign("e2e_read_lane_design", three, envir = home); withr::defer(assign("e2e_read_lane_design", original, envir = home))
  app <- .uxf_start(case_id, "proteomics"); driver <- app$driver; base <- app$base; T <- 240000L
  paths <- e2e_proteomics_project_paths(app$root, case_id)
  norm <- function(i) e2e_input_id("proteomics", "norm", i); da <- function(i) e2e_input_id("proteomics", "da", i); sm <- function(i) e2e_input_id("proteomics", "summary", i)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
    e2e_upload_lane_inputs(driver, lane)
    if (lane_id == "prot_dia_limpa") e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
    e2e_click_process_import(driver, "proteomics"); e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = T)
    if (held) {
      driver$run_js(paste0("document.addEventListener('click',function(e){var b=e.target.closest('button');",
        "if(!window.__r7open&&b&&/add_contrast$/.test(b.id)){e.stopImmediatePropagation();e.preventDefault();}},true);"))
      e2e_complete_prot_design_without_comparisons(driver, lane, timeout = T)
    } else e2e_complete_prot_design_from_manifest(driver, lane, timeout = T)
    e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = T)
    if (lane_id == "prot_dia_limpa") { e2e_run_prot_dia_limpa_qc(driver, timeout = T); e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = T)
    } else { if (lane_id == "prot_dia") e2e_run_prot_dia_qc(driver, timeout = T) else e2e_run_prot_protein_qc(driver, timeout = T)
      e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = T) }
    e2e_switch_workflow_tab(driver, "proteomics", "normalization"); e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 60000L)
    e2e_set_input_and_idle(driver, norm("ruv_mode"), "skip", timeout = T); e2e_click_testid(driver, "prot-norm-run", timeout = T)
    if (lane_id != "prot_dia_limpa") e2e_wait_for_r6_state(driver, "proteomics", "normalized", timeout = T)
    e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = T)
    e2e_click_input_id(driver, norm("skip_correlation_filter"), timeout = T); e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = T)
    e2e_wait_for_idle(driver, timeout = T)
    run <- function(formula = NULL, q = NULL) { e2e_switch_workflow_tab(driver, "proteomics", "differential_expression"); e2e_wait_for_selector(driver, "prot-tab-da", timeout = T); Sys.sleep(4)
      if (!is.null(formula)) e2e_set_input_and_idle(driver, da("formula_string"), formula, timeout = T)
      if (!is.null(q)) e2e_set_input_and_idle(driver, da("da_q_val_thresh"), q, timeout = T)
      driver$run_js(sprintf("document.getElementById('%s').click(); true", da("run_da_analysis")))
      e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 60000L); Sys.sleep(20); e2e_wait_for_idle(driver, timeout = T)
      r7_say(case_id, "run", formula, q, "| status:", r7_js(driver, da("da_status")), "| listed:", r7_js(driver, da("contrasts_display")), "| notes:", .uxf_notes(driver)) }
    run(); e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = T)
    tables <- function(when) {
      made <- list.files(paths$results_dir, "long_annot[.]tsv$", recursive = TRUE, full.names = TRUE); design <- three(lane)
      for (f in made) tryCatch({ x <- utils::read.delim(f, check.names = FALSE); fc <- intersect(c("log2FC", "logFC"), names(x))[[1L]]
        sides <- sub("^group", "", strsplit(sub("^da_proteins_(.*)_long_annot.*$", "\\1", basename(f)), "-")[[1L]])
        pick <- function(g) { s <- unlist(lapply(design$sample[design$group == g], function(s) grep(paste0("^log2norm.*[^A-Za-z0-9]", s, "[^0-9]"), names(x), value = TRUE, ignore.case = TRUE)))
          list(columns = s, mean = rowMeans(x[, s, drop = FALSE])) }
        p <- pick(sides[[1L]]); q <- pick(sides[[2L]]); d <- p$mean - q$mean; ok <- is.finite(d) & is.finite(x[[fc]])
        r7_say(case_id, when, basename(f), "| comparison", unique(x$comparison), "| rows", nrow(x), "| columns", paste(grep("^log2norm", names(x), value = TRUE), collapse = ","), "| compared by value", sum(ok), "| samples", paste(p$columns, collapse = ","), "minus", paste(q$columns, collapse = ","),
          "| max difference", max(abs(x[[fc]] - d)[ok]), "| max difference if reversed", max(abs(x[[fc]] + d)[ok]), "| same sign", mean(sign(x[[fc]][ok]) == sign(d[ok]))) }, error = function(e) r7_say(case_id, basename(f), "PROBE ERROR", conditionMessage(e), "| columns:", paste(names(utils::read.delim(f, check.names = FALSE)), collapse = ",")))
    }
    summarise <- function(when, report = TRUE) {
      e2e_switch_workflow_tab(driver, "proteomics", "session_summary"); e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = T)
      e2e_set_input_and_idle(driver, sm("experiment_label"), case_id, timeout = 60000L)
      e2e_seed_report_template(lane, base); file.copy(system.file("reports", "proteomics", lane$report_template, package = "MultiScholaR"), file.path(base, "scripts", "proteomics", lane$report_template), overwrite = TRUE)
      e2e_click_summary_action(driver, "proteomics", "copy_publication"); Sys.sleep(20); e2e_wait_for_idle(driver, timeout = T)
      r7_say(case_id, when, "copy without Save:", r7_js(driver, sm("copy_status")))
      e2e_click_summary_action(driver, "proteomics", "save_workflow_args"); Sys.sleep(10); e2e_wait_for_idle(driver, timeout = T)
      e2e_click_summary_action(driver, "proteomics", "copy_publication"); Sys.sleep(20); e2e_wait_for_idle(driver, timeout = T)
      r7_say(case_id, when, "copy after Save:", r7_js(driver, sm("copy_status")))
      f <- file.path(paths$results_summary_dir, "Study_report", "contrasts_tbl.tab"); r7_say(case_id, when, "contrasts table:", if (file.exists(f)) paste(readLines(f), collapse = " // ") else "absent")
      if (!report) return(invisible()); old <- list.files(paths$results_summary_dir, "[.]docx$", full.names = TRUE); unlink(old)
      e2e_click_summary_action(driver, "proteomics", "generate_report"); until <- Sys.time() + 500
      while (!length(d <- list.files(paths$results_summary_dir, "[.]docx$", full.names = TRUE)) && Sys.time() < until) Sys.sleep(3)
      e2e_wait_for_idle(driver, timeout = T); if (!length(d)) return(r7_say(case_id, when, "NO REPORT", .uxf_notes(driver)))
      out <- tempfile(fileext = ".md"); rmarkdown::pandoc_convert(normalizePath(d[[1L]]), to = "plain", output = out, options = "--wrap=none"); x <- readLines(out, warn = FALSE)
      for (l in x[grepl("Differential abundance analysis of proteins was performed|every pair|refused", x)]) r7_say(case_id, when, "report:", substr(l, 1, 1200))
    }
    if (held) { tables("first"); summarise("first") }
    after(list(driver = driver, run = run, tables = tables, summarise = summarise, da = da, base = base, paths = paths, case_id = case_id, T = T))
  })
  succeed()
}
r7_design <- function(x, reset = FALSE, add = NULL, when) {
  d <- x$driver; b <- function(i) e2e_input_id("proteomics", "design", paste0("builder-", i))
  e2e_switch_workflow_tab(d, "proteomics", "design_matrix")
  if (reset) { e2e_set_input_and_idle(d, b("main_tabs"), "Settings", timeout = x$T); e2e_set_input_and_idle(d, b("reset_scope"), "contrasts", timeout = x$T)
    e2e_click_input_id(d, b("reset_changes"), timeout = x$T); Sys.sleep(3); e2e_click_input_id(d, b("confirm_reset"), timeout = x$T); Sys.sleep(4) }
  if (length(add)) { d$run_js("window.__r7open = true;"); e2e_set_input_and_idle(d, b("main_tabs"), "Contrasts", timeout = x$T); Sys.sleep(5)
    for (i in 1:2) { id <- b(paste0("contrast_group", i)); e2e_set_selectize_values(d, id, e2e_match_available_values(add[[i]], e2e_selectize_option_values(d, id, timeout = x$T)), timeout = x$T, multiple = FALSE) }
    e2e_click_input_id(d, b("add_contrast"), timeout = x$T); Sys.sleep(4) }
  r7_say(when, "design lists:", r7_js(d, b("defined_contrasts_display")))
  e2e_click_input_id(d, b("save_results"), timeout = x$T); Sys.sleep(10); r7_say(when, "after the design save:", .uxf_notes(d)); r7_page(x, when)
}
r7_page <- function(x, when) { e2e_switch_workflow_tab(x$driver, "proteomics", "differential_expression"); Sys.sleep(6)
  r7_say(when, "PAGE:", r7_js(x$driver, x$da("da_status")), "| listed:", r7_js(x$driver, x$da("contrasts_display"))) }
r7_export <- function(x) { e2e_switch_workflow_tab(x$driver, "proteomics", "normalization"); e2e_click_norm_export(x$driver, "proteomics"); Sys.sleep(20); e2e_wait_for_idle(x$driver, timeout = x$T) }
r7_load <- function(x, when) { r7_page(x, paste(when, "before the load")); e2e_click_da_load_session(x$driver, "proteomics"); Sys.sleep(5)
  r7_say(when, "question:", gsub("\\s+", " ", x$driver$get_js("(document.querySelector('.modal-body')||{}).textContent||'(none)'")))
  e2e_click_optional_input_id(x$driver, x$da("confirm_load_session"), timeout = 20000L); Sys.sleep(20); e2e_wait_for_idle(x$driver, timeout = x$T)
  r7_say(when, "load notes:", .uxf_notes(x$driver)); r7_page(x, paste(when, "after the load")) }
r9_poll <- function(d, when) { seen <- character(); for (i in 1:35) { n <- paste(.uxf_notes(d), collapse = " "); if (nzchar(n) && !n %in% seen) { seen <- c(seen, n); r7_say(when, "NOTE", i, "s:", n) }; Sys.sleep(1) } }
r9_clear <- function(d) d$run_js("document.querySelectorAll('.shiny-notification').forEach(function(n){n.remove();});")
r9_press <- function(d, id) d$run_js(sprintf("var b=document.getElementById('%s'); if(b) b.click(); true", id))
r9_load <- function(x, when, d = x$driver) { r9_clear(d); e2e_click_da_load_session(d, "proteomics"); Sys.sleep(5)
  r7_say(when, "question:", d$get_js("(document.querySelector('.modal-body')||{}).textContent||'(none)'")); r9_press(d, x$da("confirm_load_session")); r9_poll(d, when)
  e2e_wait_for_idle(d, timeout = x$T); r7_say(when, "PAGE:", r7_js(d, x$da("da_status")), "| listed:", r7_js(d, x$da("contrasts_display"))) }
test_that("R9 completed loads, a fresh project, a second run copied", r7_lane("prot_lfq", after = function(x) {
  r7_export(x); r7_page(x, "no comparisons"); r9_load(x, "load without comparisons")
  r7_design(x, add = c("KO", "MID"), when = "one added"); r7_export(x); r7_page(x, "one added"); r9_load(x, "load with one added"); x$summarise("after that load")
  # the second run in the first project, with the earlier run's files removed as the page asks
  x$run(); old <- grep("groupWT-|groupMID-groupKO|WT_vs|MID_vs_KO", list.files(x$paths$results_dir, recursive = TRUE, full.names = TRUE), value = TRUE)
  unlink(old); r7_say("removed", length(old)); x$summarise("second run, earlier files removed"); x$tables("second run")
  # the same file in a fresh app and project
  a <- sort(list.files(x$base, "[.]msdia[.]tar$", recursive = TRUE, full.names = TRUE)); r7_say("archives:", paste(basename(a), collapse = ","))
  other <- .uxf_start("R9-fresh", "proteomics"); d <- other$driver; keep <- tempfile(fileext = ".msdia.tar"); file.copy(a[[2L]], keep)
  try(e2e_switch_workflow_tab(d, "proteomics", "differential_expression")); Sys.sleep(5)
  do.call(d$upload_file, stats::setNames(list(keep), x$da("session_archive_standard"))); Sys.sleep(8); r9_load(x, "fresh project", d)
  sm <- function(i) e2e_input_id("proteomics", "summary", i); try(e2e_switch_workflow_tab(d, "proteomics", "session_summary")); Sys.sleep(5)
  e2e_set_input_and_idle(d, sm("experiment_label"), "R9-fresh", timeout = 60000L)
  for (act in c("save_workflow_args", "copy_publication")) { e2e_click_summary_action(d, "proteomics", act); Sys.sleep(20); e2e_wait_for_idle(d, timeout = x$T) }
  r7_say("fresh project copy:", r7_js(d, sm("copy_status")), "| notes:", .uxf_notes(d))
  for (f in list.files(other$base, "^contrasts_tbl[.]tab$", recursive = TRUE, full.names = TRUE)) r7_say("fresh project", sub(other$base, "", f, fixed = TRUE), paste(readLines(f), collapse = " // "))
}))
