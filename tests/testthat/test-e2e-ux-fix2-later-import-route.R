library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

# In the real app: a limpa session is exported, loaded in a new window on an empty project without choosing the workflow
# first, and new data are imported. The choice must show the session's workflow and the import must complete.
test_that("after a limpa session load the workflow choice follows it and new data import", {
  skip_if_no_e2e_browser()
  family <- .uxn_prot("prot_dia_limpa")
  root <- file.path(tempdir(), paste0("E2E-LIR-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  lane <- read_e2e_manifest()[["prot_dia_limpa"]]
  input <- function(tab, id) e2e_input_id("proteomics", tab, id)
  paths <- family$paths(root, "LIR-a")
  run <- function(label, code) {
    driver <- .uxn_start("proteomics", label, root)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, label, code(driver))
  }
  run("LIR-a", function(driver) {
    family$analyse(driver, family$seed, paths)
    .uxn_export_again(driver, "proteomics", paths, family$export)
  })
  .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
  archives <- .uxn_archives(paths)
  archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]
  second_paths <- family$paths(root, "LIR-b")
  run("LIR-b", function(driver) {
    dir.create(second_paths$source_dir, recursive = TRUE, showWarnings = FALSE)
    stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")),
      second_paths$source_dir)))
    family$load(driver, archive)
    e2e_switch_workflow_tab(driver, "proteomics", "setup_import", timeout = 240000L)
    e2e_wait_for_idle(driver, timeout = 240000L)
    route <- driver$get_js(sprintf("var r=document.querySelector('input[name=\"%s\"]:checked'); r ? r.value : ''",
      input("import", "dia_route")))
    cat("\nROUTE after the load:", route, "\n")
    expect_identical(route, "DIA_LIMPA")
    guiEntryInstallUniprotCache(second_paths)
    .uxn_watch(driver)
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, "proteomics")
    e2e_answer_start_again(driver)
    e2e_wait_for_idle(driver, timeout = 240000L)
    Sys.sleep(10)
    e2e_wait_for_idle(driver, timeout = 240000L)
    cat("\nSAID after the import:", paste(unlist(driver$get_js("window.__seen")), collapse = " | "), "\n")
    e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
  })
})
