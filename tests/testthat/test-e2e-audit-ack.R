# Independent audit: with the background worker, does the page confirm a finished step while the user stays on its tab,
# and how long are the other buttons refused? The same file runs on the head and on the layout's base. Synthetic data.
library(testthat)
skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
for (e in as.list(parse(Sys.getenv("AUDIT_SCREENS_FILE", testthat::test_path("test-e2e-ux-layout-screens-qcprot.R"))))) {
  if (!identical(as.character(e[[1L]])[[1L]], "test_that")) eval(e)
}
side <- Sys.getenv("AUDIT_SIDE", "head")
qcId <- function(x) e2e_input_id("proteomics", "qc", x)
js <- function(driver, code) paste(as.character(unlist(driver$get_js(sprintf("(function(){%s})()", code)))), collapse = "\n")
click <- function(driver, input) driver$run_js(sprintf("document.getElementById('%s').click()", qcId(input)))
facts <- function(driver, key, apply, plot, other) js(driver, sprintf(paste0(
  "var a=window.MultiScholaRPerf107AckState||{},b=document.getElementById('%s'),o=document.getElementById('%s'),p=document.getElementById('%s'),i=p&&p.querySelector('img');",
  "return 'ack received='+a.received+' text='+a.text_ready+' plot='+a.plot_ready+' image='+a.image_ready+' sent='+a.sent+' timed_out='+a.timed_out",
  "+' | own off='+(b&&b.disabled)+' pressed='+(b&&b.classList.contains('msr-pressed'))+' | other off='+(o&&o.disabled)",
  "+' | figure: shown='+!!(p&&p.offsetParent)+' image='+!!i+' busy='+(p&&p.classList.contains('recalculating'))",
  "+' | bar: '+Array.from(document.querySelectorAll('.omic-substeps .omic-bar [id$=bar_status]')).filter(function(x){return x.closest('.omic-bar').offsetParent!==null;}).map(function(e){return e.innerText;}).join('')",
  "+' | notices: '+Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText.slice(0,110);}).join(' / ');"),
  qcId(paste0(key, "-", apply)), qcId(other), qcId(paste0(key, "-", plot))))
follow <- function(driver, name, seconds, ...) {
  start <- Sys.time(); last <- ""
  repeat {
    t <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    now <- gsub("\\s+", " ", facts(driver, ...))
    if (!identical(now, last)) screensNote(paste(side, name), sprintf("%5.1f s %s", t, now))
    last <- now
    if (t > seconds) break
    Sys.sleep(0.25)
  }
}

test_that("a finished step is confirmed while its tab stays open", {
  screensQcCase("audit-qc-ack", function(driver) {
    screensQcStart(driver, "audit-qc-ack", read_e2e_manifest()[["prot_dia"]])
    # nothing else touches the page while a step runs
    screensQcTab(driver, "peptide_qc", "Q-Value Filter"); Sys.sleep(3)
    click(driver, "peptide_qc-qvalue_filter-apply_qvalue_filter")
    follow(driver, "1 Q-value, tab stays", 60, "peptide_qc-qvalue_filter", "apply_qvalue_filter", "qvalue_plot", "peptide_qc-rollup-apply_rollup")
    screensShoot(driver, paste0(side, "-ack1"))
    screensQcTab(driver, "peptide_qc", "Protein Evidence"); Sys.sleep(3)
    click(driver, "peptide_qc-protein_peptide_filter-apply_protein_peptide_filter")
    follow(driver, "2 Protein Evidence, tab stays", 60, "peptide_qc-protein_peptide_filter", "apply_protein_peptide_filter", "protein_peptide_plot", "peptide_qc-rollup-apply_rollup")
    screensShoot(driver, paste0(side, "-ack2"))
    screensQcTab(driver, "peptide_qc", "Precursor Rollup"); Sys.sleep(3)
    click(driver, "peptide_qc-rollup-apply_rollup")
    Sys.sleep(0.8)
    driver$run_js("Array.from(document.querySelectorAll('.nav a')).filter(function(e){return e.getAttribute('data-value')==='Sample Quality';})[0].click()")
    e2e_set_input(driver, qcId("peptide_qc-sample_filter-min_peptides_per_sample"), 1, wait = FALSE)
    follow(driver, "3 Rollup, another tab at once", 60, "peptide_qc-rollup", "apply_rollup", "rollup_plot", "peptide_qc-sample_filter-apply_sample_filter")
    screensShoot(driver, paste0(side, "-ack3"))
    # pressed 3 s after the step's result is saved, from another tab
    click(driver, "peptide_qc-sample_filter-apply_sample_filter")
    Sys.sleep(0.8)
    driver$run_js("Array.from(document.querySelectorAll('.nav a')).filter(function(e){return e.getAttribute('data-value')==='Replicate Filter';})[0].click()")
    tryCatch(e2e_wait_for_r6_state(driver, "proteomics", "sample_filtered", timeout = 120000L), error = function(e) screensNote(side, "sample filter not saved"))
    Sys.sleep(3)
    click(driver, "peptide_qc-replicate_filter-apply_replicate_filter")
    follow(driver, "4 Replicate Filter pressed 3 s after Sample Quality was saved", 50, "peptide_qc-replicate_filter", "apply_replicate_filter", "replicate_plot", "peptide_qc-imputation-apply_imputation")
    screensShoot(driver, paste0(side, "-ack4"))
    expect_true(TRUE)
  }, open = screensWorkerDriver)
})
