library(testthat)

# In the running app: what the page says, or proposes, for inputs that were handled silently or wrongly. All inputs are
# synthetic. Lines starting `UXG` are what was found.

# The whole page's text: a refusal can stand on the page or in a window, not only in a notification.
.uxg_said <- function(driver, pattern) {
  text <- e2e_read_until(function() gsub("[[:space:]]+", " ", driver$get_js("document.body.innerText")), pattern, 180000L)
  at <- regexpr(pattern, text, fixed = TRUE)
  if (at > 0L) return(substr(text, max(1L, at - 400L), at + 300L))
  paste(gsub("[[:space:]]+", " ", driver$get_js(paste0("Array.from(document.querySelectorAll('.shiny-notification,",
    ".modal-body,.alert')).map(function(e){return e.innerText;}).join(' | ')"))), "| page:", substr(text, 1L, 1500L))
}

.uxg_app <- function(case_id, omic, code, assert_digest = !identical(omic, "transcriptomics")) {
  skip_if_no_e2e_browser()
  root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
  dir.create(root)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
    e2e_select_omics(driver, omic, assert_digest = assert_digest, timeout = 60000L)
    e2e_complete_project_setup(driver, "uxg", root, timeout = 60000L)
    Sys.sleep(5)
    code(driver, root)
  })
}

test_that("UXG RNA: the gene column is proposed, not the row numbers", {
  .uxg_app("UXG-gene", "transcriptomics", function(driver, root) {
    file <- file.path(root, "counts.tsv")
    counts <- data.frame(X = 1:40, Geneid = sprintf("ENSG%011d", 1:40))
    for (sample in paste0("S", 1:4)) counts[[sample]] <- seq_len(40) * 7L
    utils::write.table(counts, file, sep = "\t", row.names = FALSE, quote = FALSE)
    e2e_wait_for_selector(driver, "trx-tab-import", timeout = 120000L)
    e2e_upload_file(driver, e2e_input_id("transcriptomics", "import", "assay1_file_std"), file)
    e2e_wait_for_idle(driver, timeout = 120000L)
    select <- e2e_input_id("transcriptomics", "import", "lipid_id_col")
    chosen <- e2e_read_until(function() driver$get_js(sprintf(
      "(function(){var e=document.getElementById('%s'); return e ? e.value : '';})()", select)), "Geneid", 90000L)
    cat("\nUXG gene ID proposed:", chosen, "\n")
    expect_identical(chosen, "Geneid")
  })
})

test_that("UXG DIA: a FASTA file that cannot be read is said on the page", {
  .uxg_app("UXG-fasta", "proteomics", function(driver, root) {
    lane <- read_e2e_manifest()[["prot_dia"]]
    bad <- file.path(root, "bad.fasta")
    writeLines(c("hello", "world"), bad)
    lane$fasta_file <- NULL
    e2e_upload_lane_inputs(driver, lane)
    e2e_upload_file(driver, e2e_input_id("proteomics", "import", "fasta_file_standard"), bad)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_click_process_import(driver, "proteomics")
    said <- .uxg_said(driver, "FASTA file could not be read")
    cat("\nUXG after the import with a bad FASTA:", said, "\n")
    expect_match(said, "FASTA file could not be read", fixed = TRUE)
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
  })
})

test_that("UXG TMT: a heading that is there twice is called repeated", {
  .uxg_app("UXG-tmt", "proteomics", function(driver, root) {
    lane <- read_e2e_manifest()[["prot_tmt"]]
    lines <- readLines(e2e_lane_seed_path(lane))
    lines[[1L]] <- sub("Abundance: F1: 127N, WT_2", "Abundance: 126",
      sub("Abundance: F1: 126, WT_1", "Abundance: 126", lines[[1L]], fixed = TRUE), fixed = TRUE)
    file <- file.path(root, basename(e2e_lane_seed_path(lane)))
    writeLines(lines, file)
    # The lane's own upload, FASTA included, with the altered table in the search results' place.
    upload <- e2e_upload_lane_inputs
    environment(upload) <- list2env(list(e2e_lane_seed_path = function(...) file), parent = environment(upload))
    upload(driver, lane)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_click_process_import(driver, "proteomics")
    said <- .uxg_said(driver, "heading")
    cat("\nUXG after the import with a repeated heading:", said, "\n")
    expect_match(said, "same 'Abundance' heading more than once", fixed = TRUE)
  })
})

.uxg_design <- function(label, table_of, pattern) {
  .uxg_app(paste0("UXG-design-", label), "metabolomics", function(driver, root) {
    lane <- read_e2e_manifest()[["metab_lc"]]
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "metabolomics")
    e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 180000L)
    design <- e2e_read_lane_design(lane)
    folder <- file.path(root, "given")
    dir.create(folder)
    utils::write.table(table_of(design), file.path(folder, "design_matrix.tab"), sep = "\t", row.names = FALSE,
      quote = FALSE)
    e2e_switch_workflow_tab(driver, "metabolomics", "design", timeout = 180000L)
    e2e_click_input_id(driver, e2e_input_id("metabolomics", "design", "show_import_modal"), timeout = 120000L)
    dir_input <- e2e_input_id("metabolomics", "design", "import_dir")
    e2e_wait_for_input_id(driver, dir_input, timeout = 120000L)
    e2e_set_input_and_idle(driver, dir_input, folder, timeout = 60000L)
    # Every message is collected as it is raised, also one that has closed again by the time the page is read.
    driver$get_js(paste0("window.__seen=[]; new MutationObserver(function(){",
      "document.querySelectorAll('.shiny-notification-content-text').forEach(function(e){var t=e.innerText.trim(); ",
      "if(t && window.__seen.indexOf(t)<0) window.__seen.push(t);});}).observe(document.body,",
      "{childList:true,subtree:true,characterData:true}); true"))
    e2e_click_input_id(driver, e2e_input_id("metabolomics", "design", "confirm_import"), timeout = 120000L)
    said <- e2e_read_until(function() gsub("[[:space:]]+", " ",
      paste(unlist(driver$get_js("window.__seen")), collapse = " | ")), pattern, 180000L)
    cat("\nUXG", label, "said:", said, "\n")
    expect_match(said, pattern, fixed = TRUE)
  })
}

test_that("UXG metabolomics: a design for other samples is refused in plain words", {
  .uxg_design("other", function(design) data.frame(Run = paste0("zz", seq_along(design$sample)), group = design$group,
    replicates = seq_along(design$sample)), "You can also enter the design on the Design page.")
})
test_that("UXG metabolomics: Na for a replicate number is named", {
  .uxg_design("na", function(design) data.frame(Run = design$sample, group = design$group, replicates = "Na"),
    "is read as \"no number\"")
})
