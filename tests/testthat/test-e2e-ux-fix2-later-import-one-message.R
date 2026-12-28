library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

# In the running app: a proteomics project saves a design and opens that folder again with Import Existing Design. What
# was read and filled in is said in one message. Lines starting `UXO` are what was found.

for (expression in parse(testthat::test_path("test-e2e-ux-fix2-design-own-folder.R"), keep.source = FALSE)) {
  if (is.call(expression) && identical(expression[[1L]], as.name("<-"))) eval(expression)
}

test_that("UXM DIA: one message says what the design import read and filled in", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_dia"]]
  root <- file.path(tempdir(), paste0("uxm-one-", Sys.getpid()))
  dir.create(root)
  app <- .uxo_start("UXM-one", "proteomics", root)
  e2e_with_failure_artifacts(app$driver, app$label, {
    e2e_upload_lane_inputs(app$driver, lane)
    e2e_click_process_import(app$driver, "proteomics")
    e2e_wait_for_step_status(app$driver, "proteomics", "setup_import", "complete", timeout = 180000L)
    .uxp_first_design(app, lane)
    # Every message raised from here on is collected, also one that has closed again.
    app$driver$get_js("document.querySelectorAll('.shiny-notification').forEach(function(e){e.remove();}); true")
    # Only the message itself: the panel around it, with its close button, would count the same message twice.
    app$driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){",
      "document.querySelectorAll('.shiny-notification-content-text').forEach(function(e){var t=e.innerText.trim(); ",
      "if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
      "{childList:true,subtree:true,characterData:true}); true"))
    .uxp_design_tab(app)
    e2e_click_input_id(app$driver, e2e_input_id("proteomics", "design", "show_import_modal"), timeout = 120000L)
    dir_input <- e2e_input_id("proteomics", "design", "import_dir_text")
    e2e_wait_for_input_id(app$driver, dir_input, timeout = 120000L)
    e2e_set_input_and_idle(app$driver, dir_input, app$source_dir, timeout = 60000L)
    e2e_click_input_id(app$driver, e2e_input_id("proteomics", "design", "confirm_import"), timeout = 120000L)
    seen <- e2e_read_until(function() as.character(unlist(app$driver$get_js("window.__seen"))),
      function(x) any(grepl("Design imported successfully", x, fixed = TRUE)), 240000L)
    Sys.sleep(5)
    seen <- unique(as.character(unlist(app$driver$get_js("window.__seen"))))
    for (message in seen) cat("\nUXO message:", message, "\n")
    done <- grep("Design imported successfully", seen, value = TRUE, fixed = TRUE)
    expect_length(done, 1L)
    expect_match(done, "Protein annotations loaded|FASTA file processed|UniProt annotations retrieved")
    expect_length(grep("FASTA file processed|Protein annotations loaded|retrieved successfully|default config", seen), 1L)
  })
})
