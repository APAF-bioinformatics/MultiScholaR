# Audit probe (synthetic data only). Proteomics designs of three groups: the pairs compared without comparisons, by value,
# in each route; the page, the copy and the report. LFQ also: comparisons taken out after the analysis; a refused run, a
# session load. Lines starting R7| are the evidence.
for (e in parse(testthat::test_path("test-e2e-ux-export-buttons.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
r7_say <- function(...) cat("\nR7|", ..., "\n")
r7_js <- function(driver, id, what = "textContent") gsub("\\s+", " ", paste(driver$get_js(sprintf("(document.getElementById(%s)||{}).%s||'(none)'",
  jsonlite::toJSON(id, auto_unbox = TRUE), what)), collapse = " "))
r7_lane <- function(lane_id, held = TRUE, after = function(x) NULL) {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[[lane_id]]
  case_id <- paste0("R7-", lane_id, if (!held) "-typed")
  home <- environment(e2e_complete_prot_design_from_manifest)
  original <- get("e2e_read_lane_design", envir = home)
  # three groups in an order that is not alphabetical: WT, MID, KO
  three <- function(lane) { d <- original(lane); wt <- which(d$group == "WT"); ko <- which(d$group == "KO")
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
        "if(b&&/add_contrast$/.test(b.id)){e.stopImmediatePropagation();e.preventDefault();}},true);"))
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
      e2e_click_da_run(driver, "proteomics")
      e2e_click_optional_input_id(driver, da("acknowledge_qvalue_warning"), timeout = 60000L); Sys.sleep(20); e2e_wait_for_idle(driver, timeout = T)
      r7_say(case_id, "run", formula, q, "| status:", r7_js(driver, da("da_status")), "| listed:", r7_js(driver, da("contrasts_display")), "| notes:", .uxf_notes(driver)) }
    run(); e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = T)
    tables <- function(when) {
      made <- list.files(paths$results_dir, "long_annot[.]tsv$", recursive = TRUE, full.names = TRUE)
      quant <- utils::read.delim(list.files(paths$results_dir, "normalised_results_cln_with_replicates.tsv$", recursive = TRUE, full.names = TRUE)[[1L]], check.names = FALSE)
      design <- three(lane); r7_say(case_id, when, "analysis files:", paste(basename(made), collapse = " ; "))
      for (f in made) { long <- utils::read.delim(f, check.names = FALSE); fc <- intersect(c("log2FC", "logFC"), names(long))[[1L]]
        for (comparison in unique(long$comparison)) { x <- long[long$comparison == comparison, ]
          sides <- sub("^group", "", strsplit(sub("^.*=", "", comparison), "-|_vs_|[.]vs[.]")[[1L]])
          id <- names(quant)[[1L]]; key <- intersect(c(id, "Protein.Ids", "Protein.Group", "protein_id"), names(x))[[1L]]; rows <- match(x[[key]], quant[[id]])
          pick <- function(g) { s <- names(quant)[vapply(names(quant), function(n) any(vapply(design$sample[design$group == g], function(s) grepl(s, n, fixed = TRUE), NA)), NA)]; rowMeans(quant[rows, s, drop = FALSE]) }
          d <- pick(sides[[1L]]) - pick(sides[[2L]])
          r7_say(case_id, when, basename(f), "| comparison", comparison, "| tested", nrow(x), "| max |logFC - (first - second)|", max(abs(x[[fc]] - d), na.rm = TRUE), "| correlation", stats::cor(x[[fc]], d, use = "complete.obs")) } }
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
test_that("R7 dia", r7_lane("prot_dia"))
test_that("R7 limpa", r7_lane("prot_dia_limpa"))
test_that("R7 tmt", r7_lane("prot_tmt"))
test_that("R7 lfq, refused run and session load", r7_lane("prot_lfq", after = function(x) {
  x$run("~ group", 0.01); x$summarise("after the refused run"); x$tables("after the refused run")
  e2e_switch_workflow_tab(x$driver, "proteomics", "normalization"); e2e_click_norm_export(x$driver, "proteomics"); Sys.sleep(15)
  e2e_switch_workflow_tab(x$driver, "proteomics", "differential_expression"); r7_say("before load:", r7_js(x$driver, x$da("da_status")))
  e2e_click_da_load_session(x$driver, "proteomics"); Sys.sleep(20); e2e_wait_for_idle(x$driver, timeout = x$T)
  r7_say("after load:", r7_js(x$driver, x$da("da_status")), "| listed:", r7_js(x$driver, x$da("contrasts_display")), "| notes:", .uxf_notes(x$driver))
  x$run("~ 0 + group", 0.05)
}))
test_that("R7 lfq typed: the comparison is taken out after the analysis", r7_lane("prot_lfq", held = FALSE, after = function(x) {
  x$summarise("typed"); builder <- function(i) e2e_input_id("proteomics", "design", paste0("builder-", i)); d <- x$driver
  e2e_switch_workflow_tab(d, "proteomics", "design_matrix"); e2e_set_input_and_idle(d, builder("main_tabs"), "Settings", timeout = x$T)
  e2e_set_input_and_idle(d, builder("reset_scope"), "contrasts", timeout = x$T); e2e_click_input_id(d, builder("reset_changes"), timeout = x$T)
  Sys.sleep(3); e2e_click_input_id(d, builder("confirm_reset"), timeout = x$T); Sys.sleep(4); r7_say("typed: listed after the reset:", r7_js(d, builder("defined_contrasts_display")))
  e2e_click_input_id(d, builder("save_results"), timeout = x$T); Sys.sleep(10); r7_say("typed: after the design save:", .uxf_notes(d))
  e2e_switch_workflow_tab(d, "proteomics", "differential_expression"); Sys.sleep(5)
  r7_say("typed: analysis page:", r7_js(d, x$da("da_status")), "| listed:", r7_js(d, x$da("contrasts_display")))
  x$summarise("comparison taken out, analysis not run again"); x$tables("comparison taken out")
}))
