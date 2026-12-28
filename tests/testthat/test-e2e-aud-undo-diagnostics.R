library(testthat)

# What the Normalization page's RUV diagnostics show after each "Undo last step", per omic (audit of e3b46e8e).
for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) test_that(paste("AUD undo and the RUV diagnostics:", omic), {
  skip_if_no_e2e_browser()
  case_id <- paste0("AUDU-", omic)
  app <- .uxe_window(omic, case_id)
  driver <- app$driver
  family <- .uxe_family(omic)
  log <- function(...) cat("AUD", case_id, "|", ..., "\n")
  settle <- function(s) { Sys.sleep(s); e2e_wait_for_idle(driver, timeout = 600000L) }
  hist <- function() paste(e2e_digest_r6_state_history(e2e_state_digest(driver, timeout = 180000L), omic), collapse = ",")
  prefix <- .uxe_prefix[[omic]]
  shown <- function(at) {
    app$tab("norm")
    driver$get_js(paste0("document.querySelectorAll('section.ruv-design details, section.ruv-diagnostics details').forEach(function(x){x.open=true;",
      "if(window.jQuery){jQuery(x).trigger('shown'); jQuery(window).trigger('resize');}}); true"))
    settle(12)
    text <- as.character(driver$get_js(paste0("Array.from(document.querySelectorAll('section.ruv-diagnostics details [id*=\"ruv_diag_assay\"]'))",
      ".map(function(e){return e.textContent.replace(/\\s+/g,' ').trim();}).join(' ## ')")))
    log(at, "| history", hist(), "| length", nchar(text), "| after-run caption:", grepl("after", text, ignore.case = TRUE), "| text:", substr(text, 1L, 1500L))
    text
  }
  choose_ruv <- function() {
    app$tab("norm")
    driver$get_js("document.querySelectorAll('section.ruv-design details').forEach(function(x){x.open=true;}); true")
    options <- as.character(unlist(driver$get_js(sprintf(paste0("Array.from(document.querySelectorAll('input[name=\"%s\"]')).filter(",
      "function(e){return !e.disabled;}).map(function(e){return e.value;})"), app$input("norm", "ruv_design")))))
    pick <- "groups_all_features"
    log("RUV approaches offered:", paste(options, collapse = ","), "| chosen:", pick)
    e2e_set_input_and_idle(driver, app$input("norm", "ruv_design"), pick, timeout = 120000L)
  }
  undo <- function() {
    if (identical(omic, "proteomics")) {
      e2e_switch_workflow_tab(driver, omic, "quality_control", timeout = 240000L)
      e2e_set_input_and_idle(driver, app$input("qc", "protein_qc-protein_filter_tabs"), "Protein Replicate Filter", timeout = 120000L)
      id <- app$input("qc", "protein_qc-replicate_filter-revert_protein_replicate_filter")
    } else {
      app$tab("qc")
      e2e_set_input_and_idle(driver, app$input("qc", paste0(prefix, "_qc_tabs")), "Finalize QC", timeout = 120000L)
      id <- app$input("qc", "s4_finalize-undo_last")
    }
    app$clear()
    app$press(id); settle(3)
    log("undo says:", gsub("\\s+", " ", app$said()))
    app$press(paste0(id, "_confirm")); settle(6)
  }
  import_trx <- function(app) {
    helpers <- new.env(parent = environment())
    for (e in parse(testthat::test_path("test-e2e-trx-journey.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    family$import(app)
    design <- utils::read.delim(file.path(dirname(family$seed), "design_matrix.tab"), stringsAsFactors = FALSE)
    helpers$.e2e_trx_design(driver, design, 300000L)
    e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 300000L)
    helpers$.e2e_trx_qc(driver, 300000L)
    e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 300000L)
    shown("before the run")
    choose_ruv()
    e2e_click_testid(driver, "trx-norm-run", timeout = 300000L)
    settle(40)
    log("the run says:", gsub("\\s+", " ", app$said()))
  }
  tryCatch({
    if (identical(omic, "transcriptomics")) {
      import_trx(app)
    } else {
      lane <- read_e2e_manifest()[[c(proteomics = "prot_lfq", lipidomics = "lipid_canonical", metabolomics = "metab_gc")[[omic]]]]
      if (identical(omic, "proteomics")) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(app$root, case_id))
      family$import(app)
      switch(omic, proteomics = e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L),
        lipidomics = e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L),
        metabolomics = e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L))
      e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
      switch(omic, proteomics = e2e_run_prot_protein_qc(driver, timeout = 180000L),
        lipidomics = e2e_run_lipid_qc_finalize(driver, timeout = 180000L),
        metabolomics = e2e_run_metab_qc_finalize(driver, timeout = 180000L))
      e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 300000L)
      shown("before the run")
      if (!identical(omic, "proteomics")) e2e_set_input_and_idle(driver, app$input("norm", "apply_itsd"), FALSE, timeout = 120000L)
      log("RUV choice on the page:", driver$get_js(sprintf(paste0("Array.from(document.querySelectorAll('input[type=radio]:checked')).filter(function(e){",
        "return e.name.indexOf('ruv')>=0;}).map(function(e){return e.name+'='+e.value;}).join(' ; ')"))))
      choose_ruv()
      e2e_click_testid(driver, paste0(prefix, "-norm-run"), timeout = 600000L)
      settle(40)
      log("the run says:", gsub("\\s+", " ", app$said()))
      shown("after the run")
      e2e_set_input_and_idle(driver, app$input("norm", "norm_qc_tabs"), "Correlation Filtering", timeout = 240000L)
      e2e_click_input_id(driver, app$input("norm", "skip_correlation_filter"), timeout = 240000L)
      settle(15)
    }
    shown("normalisation finished")
    for (i in 1:4) {
      undo()
      shown(paste("after Undo", i))
    }
  }, error = function(e) {
    log("STOPPED:", gsub("\\s+", " ", substr(conditionMessage(e), 1L, 600L)), "| page says:", tryCatch(app$said(), error = function(e) ""))
    fail(conditionMessage(e))
  })
  succeed()
})
