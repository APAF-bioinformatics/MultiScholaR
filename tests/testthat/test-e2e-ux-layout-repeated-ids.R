# Browser journey: a label-free file that lists proteins twice is refused at import; the ordinary file then imports.
library(testthat)

test_that("a label-free file with a repeated protein ID is refused at import with a sentence", {
    skip_if_no_e2e_browser()
    case_id <- "ux-repeated-ids-lfq"
    lane <- read_e2e_manifest()[["prot_lfq"]]
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    table <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, colClasses = "character")
    plain <- which(!grepl("CON__|REV__", table[[1L]]))
    again <- file.path(root, lane$seed_file)
    utils::write.table(rbind(table, table[utils::head(plain, 2L), ]), again, sep = "\t", quote = FALSE,
        row.names = FALSE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L,
        load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        upload <- function(path) e2e_upload_file(driver,
            e2e_input_id("proteomics", "import", "search_results_standard"), path)
        upload(again)
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "fasta_file_standard"),
            normalizePath(file.path(dirname(e2e_lane_seed_path(lane)), lane$fasta_file)))
        e2e_set_input(driver, e2e_input_id("proteomics", "import", "format_override"), lane$import_tool)
        e2e_note_notices(driver)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_noted(driver, "lists the same protein ID on more than one row", timeout = 240000L)
        e2e_wait_for_idle(driver, timeout = 180000L)
        page <- as.character(driver$get_js("document.body.innerText"))
        expect_match(page, "The import stopped: This file lists the same protein ID on more than one row")
        expect_match(page, "Nothing was imported.", fixed = TRUE)
        upload(e2e_lane_seed_path(lane))
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
    })
})
