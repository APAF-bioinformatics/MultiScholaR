# Independent audit of the 29 Dec quality-control decisions, in a browser with the background worker. Synthetic data.
# 1: Duplicate Removal recorded without a press, while its tab was never opened. 2: the Replicate Filter's column of an old project.
library(testthat)
skip_if(!nzchar(Sys.getenv("MULTISCHOLAR_SCREENS_DIR")), "MULTISCHOLAR_SCREENS_DIR is not set")
for (e in as.list(parse(testthat::test_path("test-e2e-ux-layout-screens-qcprot.R")))) {
  if (!identical(as.character(e[[1L]])[[1L]], "test_that")) eval(e)
}
qcId <- function(x) e2e_input_id("proteomics", "qc", x)
js <- function(driver, code) paste(as.character(unlist(driver$get_js(sprintf("(function(){%s})()", code)))), collapse = "\n")
qc3Look <- function(driver) js(driver, paste0("var a=window.MultiScholaRPerf107AckState||{};",
  "var off=Array.from(document.querySelectorAll('.omic-substeps .omic-main button')).filter(function(b){return b.offsetParent!==null&&(b.disabled||b.classList.contains('msr-pressed'));}).length;",
  "var t=function(s){return Array.from(document.querySelectorAll(s)).filter(function(e){return e.offsetParent!==null;}).map(function(e){return e.innerText.replace(/\\s+/g,' ').trim();}).join(' / ');};",
  "var f=document.getElementById('", qcId("protein_qc-duplicate_removal-duplicate_removal_plot"), "');",
  "return 'messages '+(a.received||0)+' sent '+a.sent+' text '+a.text_ready+' image '+a.image_ready+' timed out '+(a.timed_out||false)+' | plot '+(a.plot_identity||'')+' | dup img '+!!(f&&f.querySelector('img'))+' | open button off '+off+' | why: '+t('[id$=_why]')+' | next: '+t('.omic-next')+' | notices: '+t('.shiny-notification');"))

for (lane_id in c("prot_lfq", "prot_tmt")) test_that(paste("the unpressed step is confirmed and frees the page:", lane_id), {
  screensQcCase(paste0("audit-qc3-", lane_id), function(driver) {
    screensQcStart(driver, paste0("audit-qc3-", lane_id), read_e2e_manifest()[[lane_id]])
    set <- function(input, value) e2e_set_input_and_idle(driver, qcId(input), value, timeout = 60000L)
    tab <- function(name) { set("qc_tabs_tmt", "Protein QC"); set("protein_qc-protein_filter_tabs", name) }
    tab("Accession Cleanup")
    driver$run_js(sprintf("document.getElementById('%s').click()", qcId("protein_qc-cleanup-apply_accession_cleanup")))
    e2e_wait_for_r6_state(driver, "proteomics", "protein_accession_cleaned", timeout = 120000L); Sys.sleep(6)
    tab("Protein Intensity Filter")
    set("protein_qc-intensity_filter-use_strict_mode", FALSE); set("protein_qc-intensity_filter-min_reps_per_group", 1)
    set("protein_qc-intensity_filter-min_groups", 1); set("protein_qc-intensity_filter-proteins_intensity_cutoff_percentile", 0.1)
    driver$run_js(sprintf("document.getElementById('%s').click()", qcId("protein_qc-intensity_filter-apply_protein_intensity_filter")))
    start <- Sys.time(); last <- ""
    repeat {
      t <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      now <- qc3Look(driver)
      if (!identical(now, last)) screensNote(lane_id, sprintf("%.1f s: %s", t, now))
      last <- now
      if (t > 80) break
      Sys.sleep(0.5)
    }
    screensShoot(driver, paste0("qc3-", lane_id, "-after-80s"))
    lines <- grep("did not confirm|uplicate", utils::capture.output(print(driver$get_logs())), value = TRUE)
    screensNote(lane_id, c("log:", utils::tail(lines, 12L)))
    tab("Duplicate Removal"); Sys.sleep(5)
    screensNote(lane_id, js(driver, "return 'the step: '+Array.from(document.querySelectorAll('.omic-card')).filter(function(e){return e.offsetParent!==null;}).map(function(e){return e.innerText.replace(/\\s+/g,' ').slice(0,500);}).join(' / ');"))
    screensShoot(driver, paste0("qc3-", lane_id, "-its-tab"))
    # a button of the next step, before anything else is pressed
    tab("Protein Replicate Filter"); Sys.sleep(3)
    screensNote(lane_id, qc3Look(driver))
    expect_false(any(grepl("did not confirm", lines, fixed = TRUE)), info = lane_id)
  }, open = screensWorkerDriver)
})

test_that("the column box after an old project is opened", {
  app <- function() {
    library(MultiScholaR)
    ns <- asNamespace("MultiScholaR")
    utils::assignInNamespace("readProteinIntensityDesignMatrix", function(...) data.frame(Run = c("s1", "s2"), group = c("a", "b"), replicates = 1:2), "MultiScholaR")
    states <- new.env(); states$now <- "raw_data_s4"
    config <- function(column) list(removePeptidesWithOnlyOneReplicate = list(replicate_group_column = column))
    shiny::shinyApp(shiny::fluidPage(shinyjs::useShinyjs(), shiny::numericInput("busy", "busy", 0), shiny::actionButton("old", "old"), shiny::actionButton("new", "new"),
      shiny::tabsetPanel(MultiScholaR::mod_prot_qc_peptide_replicate_ui("qc-peptide_qc-replicate_filter"))), function(input, output, session) {
        data <- shiny::reactiveValues(state_manager = list(workflow_type = "DIA", getHistory = function() as.list(states$now)), state_update_trigger = 0,
          tab_status = list(design_matrix = "complete", quality_control = "pending"), filtering_progress = NULL, config_list = config("group"), qc_params = NULL)
        ns$registerProtQcPage("qc", data)
        open <- function(column, history) {
          Sys.sleep(shiny::isolate(input$busy))
          states$now <- history; data$config_list <- config(column); data$state_update_trigger <- Sys.time()
        }
        shiny::observeEvent(input$old, open("replicates", c("raw_data_s4", "qvalue_filtered")))
        shiny::observeEvent(input$new, open("group", "raw_data_s4"))
      })
  }
  skip_if_no_e2e_browser()
  driver <- shinytest2::AppDriver$new(app_dir = app, name = "audit-qc3-box", timeout = 30000L, load_timeout = 90000L)
  on.exit(driver$stop(), add = TRUE)
  box <- function() js(driver, "return document.getElementById('qc-peptide_qc-replicate_filter-replicate_group_column').value;")
  wrong <- 0L
  Sys.sleep(3); screensNote("box", c("start:", box()))
  for (i in 1:16) {
    busy <- c(0, 0.6, 1.2, 2.5)[[(i - 1L) %% 4L + 1L]]
    driver$set_inputs(busy = busy, wait_ = FALSE); Sys.sleep(0.5)
    driver$run_js("document.getElementById('old').click()"); Sys.sleep(busy + 4)
    got <- box(); if (!identical(got, "replicates")) wrong <- wrong + 1L
    screensNote("box", sprintf("old project opened, the app busy %.1f s: the box holds %s", busy, got))
    driver$run_js("document.getElementById('new').click()"); Sys.sleep(busy + 4)
    screensNote("box", c("   then a project with 'group':", box()))
  }
  expect_identical(wrong, 0L)
})
