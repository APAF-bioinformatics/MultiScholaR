test_that("audit trx page lines", {
  skip_if_no_e2e_browser()
  env <- new.env(parent = environment(aud)); for (e in parse(testthat::test_path("test-e2e-ux-fix2-designio-b.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
  env$.uxd_check_page <- function(app, folder, when) NULL
  start0 <- env$.uxd_start; n <- 0L; tm <- 300000L
  env$.uxd_start <- function(case_id, omic, envir = parent.frame()) { n <<- n + 1L; if (n == 2L) { f <- file.path(tempdir(), paste0("uxd-saved-trx_screen-", Sys.getpid()))
      d <- utils::read.delim(file.path(f, "design_matrix.tab"), check.names = FALSE); d$donor <- ave(seq_len(nrow(d)), d$group, FUN = seq_along); d$age <- 20 + seq_len(nrow(d)); utils::write.table(d, file.path(f, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
      x <- readLines(file.path(f, "config.ini")); x[grepl("^\\s*formula_string\\s*=", x)] <- "formula_string = ~ 0 + group + donor + age"; writeLines(x, file.path(f, "config.ini")) }
    app <- start0(case_id, omic, envir = envir); e2e_wait_for_selector(app$driver, "trx-tab-import", timeout = tm); e2e_wait_for_idle(app$driver, timeout = tm); Sys.sleep(5); if (n == 2L) keep <<- app; app }
  keep <- NULL
  env$.uxd_check_page <- function(app, folder, when) tryCatch({ d <- app$driver; o <- "transcriptomics"; say <- function(l) { e2e_switch_workflow_tab(d, o, "de", timeout = tm); Sys.sleep(5); aud("trx |", l, "| lines:", gsub("\\s+", " ", d$get_js("Array.from(document.querySelectorAll('[id$=da_residual_df_lines],[id$=residual_df_line]')).map(function(e){return e.id+': '+e.innerText}).join(' || ')"))); aud("trx |", l, "| page text with formula:", substr(gsub("\\s+", " ", d$get_js("Array.from(document.querySelectorAll('.tab-pane.active')).slice(-1).map(function(e){return e.innerText}).join(' ')")), 1, 1500)) }
    aud("trx | import said:", gsub("\\s+", " ", d$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' || ')")))
    say("before the run")
    e2e_switch_workflow_tab(d, o, "qc", timeout = tm); e2e_click_testid(d, "trx-qc-apply-filter", timeout = tm); e2e_wait_for_r6_state(d, o, "trx_expression_filtered", timeout = tm)
    e2e_set_input_and_idle(d, e2e_input_id(o, "qc", "trx_qc_tabs"), "Finalize QC", timeout = tm); e2e_click_input_id(d, e2e_input_id(o, "qc", "s4_finalize-finalize_qc"), timeout = tm); e2e_wait_for_step_status(d, o, "quality_control", "complete", timeout = tm)
    e2e_switch_workflow_tab(d, o, "norm", timeout = tm); e2e_click_testid(d, "trx-norm-run", timeout = tm); e2e_wait_for_step_status(d, o, "normalization", "complete", timeout = tm); say("normalised, before the run")
    e2e_click_testid(d, "trx-da-run", timeout = tm); e2e_wait_for_step_status(d, o, "differential_analysis", "complete", timeout = tm); Sys.sleep(8); say("after the run")
    r <- list.files(dirname(dirname(app$source_dir)), "analysis_record.json", recursive = TRUE, full.names = TRUE); aud("trx | record model:", substr(paste(readLines(r[1], warn = FALSE), collapse = "") |> (\(z) regmatches(z, gregexpr('"formula"[^}]{0,200}|design_formula[^}]{0,150}', z))[[1]] |> paste(collapse = " ## "))(), 1, 900))
  }, error = function(e) aud("trx ERROR", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 800)))
  tryCatch(env$.uxd_other("trx_screen", "transcriptomics"), error = function(e) aud("trx outer ERROR", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 800)))
  testthat::succeed()
})
