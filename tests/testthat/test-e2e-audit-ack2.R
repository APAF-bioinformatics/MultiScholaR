# Independent audit, last re-check: with the background worker, each step's FIRST run is confirmed whether its tab stays
# open or another one is opened while it runs; the column lists before any step. Synthetic data.
library(testthat)
skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
for (e in as.list(parse(testthat::test_path("test-e2e-ux-layout-screens-qcprot.R")))) {
  if (!identical(as.character(e[[1L]])[[1L]], "test_that")) eval(e)
}
qcId <- function(x) e2e_input_id("proteomics", "qc", x)
js <- function(driver, code) paste(as.character(unlist(driver$get_js(sprintf("(function(){%s})()", code)))), collapse = "\n")
# a button of a closed tab is redrawn when its tab is opened: only the ones on the screen count
buttons <- "Array.from(document.querySelectorAll('.omic-substeps .omic-main button')).filter(function(b){return b.offsetParent!==null;})"
bad <- character()
one <- function(driver, name, group, tab, key, apply, state, leave = NULL) {
  screensQcTab(driver, group, tab); Sys.sleep(3)
  before <- js(driver, sprintf("var f=document.getElementById('%s'),c=f.closest('.omic-card');return 'figure box before the run: '+Math.round(f.getBoundingClientRect().height)+' px, card '+Math.round(c.getBoundingClientRect().height)+' px, circles '+Array.from(c.querySelectorAll('.recalculating')).filter(function(e){return e.offsetParent!==null&&getComputedStyle(e).visibility!=='hidden';}).length;", qcId(paste0(key, "-figure"))))
  screensNote(name, before)
  id <- qcId(paste0(key, "-", apply))
  driver$wait_for_js(sprintf("!document.getElementById('%s').disabled", id), timeout = 60000L)
  seen <- as.integer(js(driver, "return (window.MultiScholaRPerf107AckState||{received:0}).received;"))
  go <- if (is.null(leave)) "" else sprintf("Array.from(document.querySelectorAll('.nav a')).filter(function(e){return e.getAttribute('data-value')==='%s'&&(!/^(design|qc)$/.test('%s')||!!e.closest('#proteomics_workflow-workflow_tabs'));})[0].click();", leave, leave)
  driver$run_js(sprintf("document.getElementById('%s').click();%s", id, go))
  start <- Sys.time(); saved <- free <- NA; sent <- NA
  repeat {
    t <- round(as.numeric(difftime(Sys.time(), start, units = "secs")), 1)
    a <- js(driver, sprintf("var a=window.MultiScholaRPerf107AckState||{received:0};return [a.received>%d, a.received>%d&&a.sent, %s.some(function(b){return b.disabled||b.classList.contains('msr-pressed');})].join(' ');", seen, seen, buttons))
    a <- strsplit(a, " ")[[1]]
    if (is.na(saved) && a[[1]] == "true") saved <- t
    if (is.na(sent) && a[[2]] == "true") sent <- t
    if (!is.na(saved) && is.na(free) && a[[3]] == "false") free <- t
    if (!is.na(free) || t > 75) break
    Sys.sleep(0.2)
  }
  screensNote(name, sprintf("result with the page %s s, confirmed %s s, all buttons on %s s after the press | %s", saved, sent, free,
    js(driver, "return Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText.replace(/\\s+/g,' ').slice(0,110);}).join(' / ');")))
  if (!isTRUE(sent - saved < 10) || (!identical(leave, "design") && !isTRUE(free - saved < 12))) bad <<- c(bad, name)
  tryCatch(e2e_wait_for_r6_state(driver, "proteomics", state, timeout = 5000L), error = function(e) screensNote(name, "STATE NOT SAVED"))
  if (!is.null(leave)) {
    driver$run_js("Array.from(document.querySelectorAll('#proteomics_workflow-workflow_tabs a')).filter(function(e){return e.getAttribute('data-value')==='qc';})[0].click();")
    screensQcTab(driver, group, tab); Sys.sleep(2)
    screensNote(name, paste0(js(driver, sprintf("var f=document.getElementById('%s'),i=f.querySelector('img');return 'back on the tab: figure box '+Math.round(f.getBoundingClientRect().height)+' px, '+getComputedStyle(f).visibility+', image '+(i?i.naturalWidth+'x'+i.naturalHeight:'none');", qcId(paste0(key, "-figure")))), " | its button off: ", js(driver, sprintf("return document.getElementById('%s').disabled;", id))))
    screensShoot(driver, gsub("[^A-Za-z0-9]+", "-", name))
  }
}

test_that("the first run of a step is confirmed, on its tab and from another one", {
  screensQcCase("audit-qc-ack2", function(driver) {
    screensQcStart(driver, "audit-qc-ack2", read_e2e_manifest()[["prot_dia"]])
    for (step in list(c("peptide_qc", "Imputation", "peptide_qc-imputation-exclusion_column"), c("peptide_qc", "Replicate Filter", "peptide_qc-replicate_filter-replicate_group_column"),
      c("protein_qc", "Protein Replicate Filter", "protein_qc-replicate_filter-protein_grouping_variable"))) {
      screensQcTab(driver, step[[1]], step[[2]]); Sys.sleep(2)
      screensNote(paste("list, no step applied,", step[[2]]), js(driver, sprintf("var e=document.getElementById('%s');return Array.from(e.options).map(function(o){return o.text;}).join(', ')+' | shown '+e.selectedOptions[0].text;", qcId(step[[3]]))))
    }
    box <- qcId("peptide_qc-imputation-exclusion_column")
    driver$run_js(sprintf("window.auditLog=[];$(document).on('shiny:inputchanged',function(e){if(e.name.indexOf('exclusion_column')>=0)window.auditLog.push(e.value);});var e=document.getElementById('%s');['group','Run',''].forEach(function(v,i){setTimeout(function(){e.value=v;e.dispatchEvent(new Event('change',{bubbles:true}));},80*i);});", box))
    Sys.sleep(8)
    screensNote("list, three choices in 0.2 s", js(driver, sprintf("return window.auditLog.length+' changes: '+JSON.stringify(window.auditLog.slice(0,20))+' | shown '+document.getElementById('%s').selectedOptions[0].text;", box)))
    one(driver, "Q-value, another step's tab at once", "peptide_qc", "Q-Value Filter", "peptide_qc-qvalue_filter", "apply_qvalue_filter", "qvalue_filtered", "Sample Quality")
    one(driver, "Protein Evidence, tab stays", "peptide_qc", "Protein Evidence", "peptide_qc-protein_peptide_filter", "apply_protein_peptide_filter", "protein_peptide_filtered")
    one(driver, "Rollup, page Design at once", "peptide_qc", "Precursor Rollup", "peptide_qc-rollup", "apply_rollup", "precursor_rollup", "design")
    one(driver, "Imputation, tab stays", "peptide_qc", "Imputation", "peptide_qc-imputation", "apply_imputation", "imputed")
    one(driver, "IQ rollup, tab Peptide QC at once", "protein_qc", "IQ Protein Rollup", "protein_qc-rollup", "apply_iq_rollup", "protein_s4_created", "Peptide QC")
    one(driver, "Accession Cleanup, another step's tab at once", "protein_qc", "Accession Cleanup", "protein_qc-cleanup", "apply_accession_cleanup", "protein_accession_cleaned", "Duplicate Removal")
    one(driver, "Duplicate Removal, tab stays", "protein_qc", "Duplicate Removal", "protein_qc-duplicate_removal", "apply_duplicate_removal", "duplicates_removed")
    expect_identical(bad, character())
  }, open = screensWorkerDriver)
})
