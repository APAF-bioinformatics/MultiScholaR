# In the running app: a good file, then a file that cannot be read, then the good file again. The last one is imported.
library(testthat)

test_that("lipidomics: the good file chosen again after an unreadable one is imported", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["lipid_canonical"]]
  root <- withr::local_tempdir()
  driver <- e2e_new_app_driver(case_id = "UXR-lipid", launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, "UXR-lipid", {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "uxr", root, timeout = 60000L)
    input <- e2e_input_id("lipidomics", "import", "assay1_file_std")
    button <- e2e_input_id("lipidomics", "import", "process_import")
    disabled <- function() driver$get_js(sprintf("document.getElementById(%s).disabled",
      jsonlite::toJSON(button, auto_unbox = TRUE)))
    page <- function() driver$get_js("document.body.innerText")
    e2e_upload_lane_inputs(driver, lane)
    e2e_wait_for_idle(driver, timeout = 300000L)
    expect_false(disabled())
    bad <- file.path(root, "unreadable.tsv")
    set.seed(1224)
    writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad)
    e2e_upload_file(driver, input, bad)
    e2e_wait_for_idle(driver, timeout = 300000L)
    expect_true(disabled())
    expect_match(page(), "This file was not read: unreadable.tsv", fixed = TRUE)
    e2e_upload_file(driver, input, e2e_lane_seed_path(lane))
    e2e_wait_for_idle(driver, timeout = 300000L)
    expect_false(disabled())
    expect_no_match(page(), "This file was not read", fixed = TRUE)
    e2e_click_process_import(driver, "lipidomics")
    e2e_wait_for_step_status(driver, "lipidomics", "setup_import", "complete", timeout = 300000L)
    cat("\nUXR imported after the unreadable file\n")
  })
})

# The custom format: no ID column is chosen for the user. The button says so, and a choice from the list holds.
test_that("metabolomics: a custom table imports once its ID column is chosen from the list", {
  skip_if_no_e2e_browser()
  seed <- e2e_lane_seed_path(read_e2e_manifest()[["metab_gc"]])
  root <- withr::local_tempdir()
  driver <- e2e_new_app_driver(case_id = "UXR-metab", launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, "UXR-metab", {
    e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
    e2e_select_omics(driver, "metabolomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "uxm", root, timeout = 60000L)
    input <- function(id) e2e_input_id("metabolomics", "import", id)
    quoted <- function(id) jsonlite::toJSON(input(id), auto_unbox = TRUE)
    off <- function() driver$get_js(sprintf("document.getElementById(%s).disabled", quoted("process_import")))
    why <- function() driver$get_js(sprintf(
      "(function(){var w=document.querySelector('[data-omic-why=\"' + %s + '\"]'); return w ? w.textContent : '';})()",
      quoted("process_import")))
    e2e_set_input_and_idle(driver, input("vendor_format"), "custom")
    e2e_upload_file(driver, input("assay1_file_std"), seed)
    e2e_wait_for_js(driver, script = sprintf(
      "(function(){var s=document.getElementById(%s); return !!(s && s.selectize && s.selectize.options['Feature.Name']);})()",
      quoted("metabolite_id_col_custom")), timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)
    expect_true(off())
    expect_match(e2e_read_until(why, "ID column", 60000L), "Type or choose the ID column first", fixed = TRUE)
    # Chosen as soon as the list holds it.
    driver$run_js(sprintf("document.getElementById(%s).selectize.setValue('Feature.Name');",
      quoted("metabolite_id_col_custom")))
    Sys.sleep(5)
    e2e_wait_for_idle(driver, timeout = 120000L)
    expect_identical(driver$get_js(sprintf("document.getElementById(%s).value", quoted("metabolite_id_col_custom"))),
      "Feature.Name")
    expect_false(off())
    # A later read: the list holds the earlier file's names meanwhile, so it is locked until the new ones arrive.
    lists <- vapply(c("metabolite_id_col", "annotation_col", "metabolite_id_col_custom", "annotation_col_custom"),
      input, character(1L), USE.NAMES = FALSE)
    ids <- jsonlite::toJSON(lists)
    driver$run_js(sprintf(paste0("window.__lock={}; %s.forEach(function(id){var s=document.getElementById(id);",
      " window.__lock[id]=[]; new MutationObserver(function(){window.__lock[id].push(s.disabled);})",
      ".observe(s, {attributeFilter:['disabled']});});"), ids))
    locked_then_open <- sprintf(paste0("%s.every(function(id){var l=window.__lock[id];",
      " return l.indexOf(true) >= 0 && l[l.length-1] === false;})"), ids)
    e2e_upload_file(driver, input("assay1_file_std"), seed)
    e2e_wait_for_js(driver, script = locked_then_open, timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)
    expect_identical(driver$get_js(sprintf("document.getElementById(%s).value", quoted("metabolite_id_col_custom"))),
      "Feature.Name")
    expect_false(off())
    # Never locked for good: after a file that cannot be read every list is open, and the next file opens them too.
    bad <- file.path(root, "unreadable.tsv")
    set.seed(1224)
    writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad)
    open <- sprintf("%s.every(function(id){var s=document.getElementById(id); return !s.disabled && !s.selectize.isDisabled;})", ids)
    driver$run_js(sprintf("window.__lock={}; %s.forEach(function(id){window.__lock[id]=[];});", ids))
    e2e_upload_file(driver, input("assay1_file_std"), bad)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_wait_for_js(driver, script = open, timeout = 60000L)
    expect_true(off())
    e2e_upload_file(driver, input("assay1_file_std"), seed)
    e2e_wait_for_js(driver, script = sprintf(
      "(function(){var s=document.getElementById(%s); return !!(s.selectize && s.selectize.options['Feature.Name']);})()",
      quoted("metabolite_id_col_custom")), timeout = 120000L)
    e2e_wait_for_idle(driver, timeout = 120000L)
    e2e_wait_for_js(driver, script = open, timeout = 60000L)
    e2e_set_input_and_idle(driver, input("metabolite_id_col_custom"), "Feature.Name")
    expect_false(off())
    e2e_click_process_import(driver, "metabolomics")
    e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 300000L)
  })
})

# The boxes a read fills: what is typed by hand, also while the file is being read, stays.
test_that("lipidomics: a typed standard pattern and second assay name stay; untouched boxes are filled", {
  skip_if_no_e2e_browser()
  seed <- e2e_lane_seed_path(read_e2e_manifest()[["lipid_canonical"]])
  root <- withr::local_tempdir()
  driver <- e2e_new_app_driver(case_id = "UXR-boxes", launch_surface = "run_app", timeout = 90000L,
    load_timeout = 180000L)
  withr::defer(e2e_stop_driver(driver))
  e2e_with_failure_artifacts(driver, "UXR-boxes", {
    e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
    e2e_select_omics(driver, "lipidomics", timeout = 60000L)
    e2e_complete_project_setup(driver, "uxb", root, timeout = 60000L)
    input <- function(id) e2e_input_id("lipidomics", "import", id)
    quoted <- function(id) jsonlite::toJSON(input(id), auto_unbox = TRUE)
    value <- function(id) driver$get_js(sprintf("document.getElementById(%s).value", quoted(id)))
    upload <- function(id, path) {
      e2e_upload_file(driver, input(id), path)
      e2e_wait_for_idle(driver, timeout = 300000L)
    }
    # Typed at the moment the page says it is reading the next file.
    type_during_read <- function(id, text) driver$run_js(sprintf(paste0(
      "var o=new MutationObserver(function(){if(!document.querySelector('.omics-reading')) return; o.disconnect();",
      " var e=document.getElementById(%s); e.value=%s; $(e).trigger('change');});",
      " o.observe(document.body, {childList:true});"), quoted(id), jsonlite::toJSON(text, auto_unbox = TRUE)))
    copy <- function(name) {
      path <- file.path(root, name)
      file.copy(seed, path)
      path
    }
    # During a read neither the status line nor the next step is shown; both are back after it.
    words <- paste0("Array.from(document.querySelectorAll('.omic-bar .omic-status, .omic-next'))",
      ".filter(function(e){return e.offsetParent !== null;}).map(function(e){return getComputedStyle(e).visibility;})")
    driver$run_js(sprintf(paste0("window.__words=null; var o=new MutationObserver(function(){",
      "if(!document.querySelector('.omics-reading')) return; o.disconnect(); window.__words=%s;});",
      " o.observe(document.body, {childList:true});"), words))
    upload("assay1_file_std", seed)
    during <- unlist(driver$get_js("window.__words"))
    expect_gte(length(during), 2L)
    expect_true(all(during == "hidden"))
    after <- unlist(driver$get_js(words))
    expect_gte(length(after), 2L)
    expect_true(all(after == "visible"))
    expect_true(nzchar(value("is_pattern")))
    type_during_read("is_pattern", "^MINE")
    upload("assay1_file_std", seed)
    expect_identical(value("is_pattern"), "^MINE")
    bad <- file.path(root, "unreadable.tsv")
    set.seed(1224)
    writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad)
    upload("assay1_file_std", bad)
    expect_identical(value("is_pattern"), "^MINE")
    upload("assay2_file_std", copy("first.tsv"))
    expect_identical(value("assay2_name"), "first")
    upload("assay2_file_std", copy("second.tsv"))
    expect_identical(value("assay2_name"), "second")
    type_during_read("assay2_name", "MyName")
    upload("assay2_file_std", copy("third.tsv"))
    expect_identical(value("assay2_name"), "MyName")
  })
})
