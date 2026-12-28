library(testthat)
source(testthat::test_path("uxn-newdata-body.R"), local = TRUE)

# In the real app: a proteomics analysis with chosen options is exported and loaded; an import then fails late (a FASTA
# with "Mixed species FASTA" ticked that holds none of the data's proteins) and another is cancelled in the organism
# window. The pages keep the loaded options and Run DA gives the saved table.

test_that("E2E-UXF proteomics: a failed and a cancelled import after a load leave the options and the table", {
  skip_if_no_e2e_browser()
  withr::local_envvar(MULTISCHOLAR_E2E_RUV_PANEL = "1")
  family <- .uxn_prot("prot_dia")
  lane <- read_e2e_manifest()[["prot_dia"]]
  omic <- "proteomics"
  input <- function(tab, id) e2e_input_id(omic, tab, id)
  root <- file.path(tempdir(), paste0("E2E-UXF-", Sys.getpid()))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  run <- function(label, code) {
    driver <- .uxn_start(omic, label, root)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, label, code(driver))
  }
  paths <- family$paths(root, "UXF-a")
  run("UXF-a", function(driver) {
    family$analyse(driver, family$seed, paths, ready = function(driver) .uxn_choose(driver, omic, family$choices))
    .uxn_export_again(driver, omic, paths, family$export)
  })
  .uxn_wait_for_file(file.path(paths$source_dir, "filtered_session_latest.json"))
  saved <- .uxn_tables(paths)
  saved <- saved[names(saved) != "data_cln.tab"]
  expect_gt(length(saved), 0L)
  archives <- .uxn_archives(paths)
  archive <- archives[[which.max(as.numeric(file.mtime(archives)))]]

  absent <- tempfile("uxf-", fileext = ".fasta")
  writeLines(c(">sp|Z99999|ABSENT_HUMAN Not in the data OS=Homo sapiens OX=9606 GN=ABSENT PE=1 SV=1",
    "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGE"), absent)
  organisms <- normalizePath(file.path(.e2e_fixture_root(), lane$fixture_dir, lane$fasta_file), mustWork = TRUE)
  said <- function(driver) as.character(driver$get_js("document.body.innerText"))
  wait_for <- function(driver, what, done) {
    until <- Sys.time() + 600
    while (!done() && Sys.time() < until) Sys.sleep(1)
    if (!done()) stop("Timed out waiting for ", what, call. = FALSE)
    e2e_wait_for_idle(driver, timeout = 600000L)
  }
  start_import <- function(driver, fasta) {
    e2e_switch_workflow_tab(driver, omic, "setup_import", timeout = 240000L)
    upload <- e2e_upload_lane_inputs
    upload(driver, lane)
    e2e_upload_file(driver, input("import", "fasta_file_standard"), fasta)
    e2e_set_input_and_idle(driver, input("import", "mixed_species_fasta"), TRUE, timeout = 240000L)
    e2e_click_process_import(driver, omic)
    e2e_answer_start_again(driver)
  }

  second_paths <- family$paths(root, "UXF-empty")
  run("UXF-empty", function(driver) {
    dir.create(second_paths$source_dir, recursive = TRUE, showWarnings = FALSE)
    stopifnot(all(file.copy(c(archive, file.path(paths$source_dir, "filtered_session_latest.json")),
      second_paths$source_dir)))
    guiEntryInstallUniprotCache(second_paths)
    family$load(driver, archive)
    page <- function() .uxn_page(driver, omic, family$norm_tab, family$da_tab)
    loaded <- page()

    start_import(driver, absent)
    wait_for(driver, "the refused import", function() grepl("Your earlier import is unchanged", said(driver), fixed = TRUE))
    failed <- page()

    start_import(driver, organisms)
    button <- jsonlite::toJSON(input("import", "cancel_organism"), auto_unbox = TRUE)
    wait_for(driver, "the organism window", function() isTRUE(driver$get_js(sprintf("!!document.getElementById(%s)", button))))
    driver$get_js(sprintf("document.getElementById(%s).click(); true", button))
    wait_for(driver, "the cancelled import", function() grepl("no organism was chosen", said(driver), fixed = TRUE))
    cancelled <- page()

    for (id in names(loaded)) cat("\nPAGE |", id, "| after the load:", loaded[[id]], "| after the refused import:",
      failed[id], "| after the cancelled import:", cancelled[id])
    cat("\n")
    expect_identical(failed, loaded)
    expect_identical(cancelled, loaded)

    e2e_switch_workflow_tab(driver, omic, "differential_expression", timeout = 240000L)
    e2e_click_da_run(driver, omic)
    e2e_click_optional_input_id(driver, input("da", "acknowledge_qvalue_warning"), timeout = 240000L)
    wait_for(driver, "the DA tables", function() all(names(saved) %in% names(.uxn_tables(second_paths))))
    after <- .uxn_tables(second_paths)
    cat("\nCOMPARED | files:", length(saved), "| equal to the saved session's:", identical(after[names(saved)], saved), "\n")
    expect_identical(after[names(saved)], saved)
  })
})
