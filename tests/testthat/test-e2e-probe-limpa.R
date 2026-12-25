library(testthat)
# Probe only (synthetic data). Does the app lose the first press of the analysis button on limpa after Reset?
for (e in parse(testthat::test_path("test-e2e-probe-prot.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
}
pr_watch <- function(driver) driver$run_js(paste0("window.prSeen=[]; if(window.prObs) window.prObs.disconnect();",
  "window.prObs=new MutationObserver(function(){document.querySelectorAll('.shiny-notification, .modal.show .modal-body').forEach(function(n){",
  "var t=n.textContent.replace(/\\s+/g,' ').trim(); if(t && window.prSeen.indexOf(t)<0) window.prSeen.push(t);});});",
  "window.prObs.observe(document.body,{childList:true,subtree:true,characterData:true});"))
pr_seen <- function(driver) driver$get_js("(window.prSeen||[]).join(' || ')")
pr_button_state <- function(driver) driver$get_js(paste0("(function(){var e=document.querySelector(\"[data-testid='prot-da-run']\");",
  "return !e?'absent':'bound='+e.classList.contains('shiny-bound-input')+' disabled='+(!!e.disabled)+' visible='+(e.offsetParent!==null)",
  "+' value='+(window.jQuery(e).data('val'));})()"))
pr_factor_lines <- function(app, label) {
  driver <- app$driver
  e2e_switch_workflow_tab(driver, "proteomics", "normalization")
  Sys.sleep(2); e2e_wait_for_idle(driver, timeout = T_)
  value <- function(id) driver$get_js(paste0("(function(){var e=document.getElementById('", nm_(id), "'); if(!e) return 'absent';",
    " var c=e.querySelector('input:checked'); return String(c?c.value:e.value);})()"))
  pr_say(app$tag, "PAGE ", label, ": ruv_design=", value("ruv_design"), "; ruv_k_rule=", value("ruv_k_rule"), "; ruv_k_user=", value("ruv_k_user"))
  pr_say(app$tag, "PAGE ", label, " text: ", driver$get_js(paste0("document.body.innerText.split('\\n').filter(function(l){",
    "return /number of factors|estimated number|your own|unwanted factor|RUV-III factors/i.test(l);}).join(' | ')")))
}
pr_da_watched <- function(app, label, wait = 420) pr_step(app$tag, paste("analysis", label), {
  driver <- app$driver
  e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
  e2e_wait_for_selector(driver, "prot-tab-da", timeout = T_)
  pr_clear(driver); pr_watch(driver)
  pr_say(app$tag, label, " button before: ", pr_button_state(driver))
  e2e_click_da_run(driver, "proteomics")
  pr_say(app$tag, label, " button after: ", pr_button_state(driver))
  e2e_click_optional_input_id(driver, e2e_input_id("proteomics", "da", "acknowledge_qvalue_warning"), timeout = 30000L)
  start <- Sys.time()
  repeat {
    status <- e2e_state_digest(driver)$step_status$proteomics$differential_expression
    if (identical(status, "complete") || as.numeric(Sys.time() - start, units = "secs") > wait) break
    Sys.sleep(5)
  }
  pr_say(app$tag, label, " status=", status %||% "unknown", " after ", round(as.numeric(Sys.time() - start, units = "secs")), " s")
  pr_say(app$tag, label, " messages: ", substr(pr_seen(driver), 1, 900))
  pr_say(app$tag, label, " history: ", paste(unlist(e2e_digest_r6_state_history(e2e_state_digest(driver), "proteomics")), collapse = " "))
})

test_that("limpa: the first press of the analysis button", {
  skip_if_no_e2e_browser()
  app <- pr_prot("PRlimpa", "prot_dia_limpa")
  e2e_with_failure_artifacts(app$driver, app$tag, {
    pr_import(app)
    e2e_set_input_and_idle(app$driver, qc_("qc_tabs_lfq"), "Peptide QC", timeout = T_)
    pr_apply(app, "peptide_qc", "Q-Value Filter", "qvalue_filter-apply_qvalue_filter", "qvalue_filtered")
    pr_apply(app, "peptide_qc", "Precursor Rollup", "rollup-apply_rollup", "precursor_rollup")
    pr_apply(app, "peptide_qc", "Log2 Matrix", "log2_matrix-apply_log2_matrix", "log2_matrix")
    pr_apply(app, "peptide_qc", "Peptide Accession Cleanup", "accession_cleanup-apply_peptide_accession", "peptide_accession_cleaned")
    e2e_set_input_and_idle(app$driver, qc_("qc_tabs_lfq"), "Protein QC", timeout = T_)
    pr_apply(app, "protein_qc", "DPC Quantification", "dpc_quant-apply_dpc_quant", "protein_dpc_quant")
    pr_apply(app, "protein_qc", "Between-Sample Normalisation", "normalisation-apply_protein_normalisation", "protein_normalised")
    pr_limpa_norm(app, NULL)
    pr_da_watched(app, "1 fresh, RUV not computed")
    pr_reset(app)
    pr_limpa_norm(app, "groups_all_features", k = 1)
    pr_factor_lines(app, "after typed k = 1")
    pr_da_watched(app, "2 with factors")
    pr_reset(app)
    pr_factor_lines(app, "after Reset")
    pr_limpa_norm(app, NULL)
    pr_da_watched(app, "3 after Reset, RUV not computed, first press")
    pr_da_watched(app, "4 after Reset, second press", wait = 120)
    pr_reset(app)
    pr_limpa_norm(app, "groups_all_features")
    pr_factor_lines(app, "run again without touching the rule")
    pr_da_watched(app, "5 with factors again")
    logs <- as.data.frame(app$driver$get_logs())
    cat(paste("PRLOG|", tail(grep("differential|dpc|DA |error|Error|warn", logs$message, value = TRUE), 120)), sep = "\n")
  })
  expect_true(TRUE)
})
