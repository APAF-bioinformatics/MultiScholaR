# probe: the newer helper's RUV design choice, the same on both versions; never merge
e2e_choose_ruv_design <- function(driver, omic, design, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT, ruv_k = NULL) {
  if (is.null(design)) return(invisible(driver))
  id <- e2e_input_id(omic, "norm", "ruv_design")
  radio <- jsonlite::toJSON(sprintf("#%s input[value=\"%s\"]", id, design), auto_unbox = TRUE)
  e2e_wait_for_element(driver, e2e_input_selector(id), "el.classList.contains('shiny-bound-input')", "bound", timeout)
  e2e_wait_for_js(driver, sprintf("!!document.querySelector(%s) && !document.querySelector(%s).disabled", radio, radio),
    timeout = timeout)
  driver$get_js(sprintf("var r=document.querySelector(%s); if (r && !r.checked) r.click(); true", radio))
  e2e_wait_for_idle(driver, timeout = timeout)
  e2e_wait_for_js(driver, sprintf("!!document.querySelector(%s) && document.querySelector(%s).checked", radio, radio),
    timeout = timeout)
  if (!is.null(ruv_k)) {
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "ruv_k_rule"), "user", timeout = timeout)
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "norm", "ruv_k_user"), ruv_k, timeout = timeout)
  }
  invisible(driver)
}

e2e_run_prot_dia_limpa_normalization_export <- function(driver, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT,
    ruv_design = "groups_all_features") {
  # KIT-104 F-25: the DIA_LIMPA normalisation as the entry lane runs it (guiEntryProtSteps): the run at the tab's
  # defaults (the route sets the RUV mode to covariates), the correlation filter at 0.5, the RUV-III covariates, then
  # the session export, waited on its notification.
  norm <- function(input) e2e_input_id("proteomics", "norm", input)
  e2e_switch_workflow_tab(driver, "proteomics", "normalization")
  e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = timeout)
  e2e_choose_ruv_design(driver, "proteomics", ruv_design, timeout = timeout)
  e2e_click_testid(driver, "prot-norm-run", timeout = timeout)
  e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = timeout)
  e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), 0.5, timeout = timeout)
  e2e_click_input_id(driver, norm("apply_correlation_filter"), timeout = timeout)
  e2e_wait_for_r6_state(driver, "proteomics", "correlation_filtered", timeout = timeout)
  e2e_click_input_id(driver, norm("apply_ruv_covariates"), timeout = timeout)
  e2e_wait_for_r6_state(driver, "proteomics", "ruv_covariates", timeout = timeout)
  e2e_click_norm_export(driver, "proteomics")
  e2e_wait_for_js(driver, sprintf(
    "Array.from(document.querySelectorAll('.shiny-notification')).some(function(n){return (n.textContent||'').indexOf(%s)!==-1;})",
    jsonlite::toJSON("Filtered session data exported successfully!", auto_unbox = TRUE)), timeout = timeout)
  invisible(driver)
}
e2e_wait_for_element <- function(driver, selector, condition, what, timeout = .E2E_BROWSER_DEFAULT_TIMEOUT) {
  script <- sprintf("(function(){var el=document.querySelector(%s); return !!(el && (%s));})()",
    jsonlite::toJSON(selector, auto_unbox = TRUE), condition)
  tryCatch(e2e_wait_for_js(driver, script = script, timeout = timeout), error = function(e) {
    stop(sprintf("Timed out waiting for %s to be %s. Page: %s", selector, what, e2e_page_state(driver, selector)),
      call. = FALSE)
  })
}
e2e_page_state <- function(driver, selector) "not read (probe)"
