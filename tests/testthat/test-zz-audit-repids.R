# Audit probe of the repeated-ID refusal (not for merging). Synthetic data only.
library(testthat)

test_that("probe: what Save Design shows when the net refuses", {
    source_dir <- tempfile("src"); dir.create(source_dir)
    runs <- c("s1", "s2", "s3", "s4")
    design <- data.frame(Run = runs, group = rep(c("A", "B"), each = 2), replicates = rep(1:2, 2))
    long <- expand.grid(Protein.Ids = c("P1", "P2", "P3"), Run = runs, stringsAsFactors = FALSE)
    long$Intensity <- seq_len(nrow(long)) * 100
    long <- rbind(long, long[long$Protein.Ids == "P2", ])
    bus <- new.env()
    bus$state_manager <- list(workflow_type = "LFQ")
    bus$design_matrix <- design
    bus$data_cln <- long
    bus$column_mapping <- list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Intensity")
    bus$config_list <- list()
    shown <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) shown <<- c(shown, as.character(ui)),
        .package = "shiny")
    testthat::local_mocked_bindings(persistProtDesignBuilderArtifacts = function(...) invisible(NULL),
        .package = "MultiScholaR")
    out <- runProtDesignBuilderSaveFlow(list(design_matrix = design, contrasts_tbl = data.frame(), config_list = list()),
        bus, list(source_dir = source_dir), session = NULL)
    message("PROBE save-shown: ", paste(shown, collapse = " || "))
    expect_match(paste(shown, collapse = " "), "lists the same protein ID on more than one row", fixed = TRUE)
})

test_that("probe: two TMT plexes in a zip, the same IDs and one blank ID in each, are not refused", {
    plex <- function(path) {
        table <- data.frame(Accession = c("P1", "P2", "P3", ""), check.names = FALSE)
        for (channel in c("126", "127N", "127C", "128N")) table[[paste0("Abundance: F1: ", channel, ", Sample")]] <- 1:4 * 10
        utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    }
    dir <- tempfile("zip"); dir.create(dir)
    plex(file.path(dir, "plexA.txt")); plex(file.path(dir, "plexB.txt"))
    archive <- file.path(dir, "both.zip")
    withr::with_dir(dir, utils::zip(archive, c("plexA.txt", "plexB.txt"), flags = "-q"))
    read <- importProteomeDiscovererTMTData(archive)
    message("PROBE zip runs: ", paste(unique(read$data$Run), collapse = ", "), "; rows ", nrow(read$data))
    expect_no_error(refuseProtImportRepeatedIds(read, "pd_tmt"))
})

test_that("probe: blank, spaces-only and NA-text IDs in one MaxQuant file", {
    table <- data.frame(`Majority protein IDs` = c("P1", "", "  ", "NA", "P2"), check.names = FALSE)
    for (run in c("s1", "s2")) table[[paste("LFQ intensity", run)]] <- 1:5 * 10
    path <- tempfile(fileext = ".txt")
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE)
    read <- importMaxQuantData(path)
    message("PROBE blanks: ", protRepeatedIdText(read$data, "Protein.Ids", "Run"))
    succeed()
})

test_that("probe: cost on a large long table", {
    long <- data.frame(Protein.Ids = rep(sprintf("P%06d", 1:20000), 300), Run = rep(sprintf("r%03d", 1:300), each = 20000))
    time <- system.time(text <- protRepeatedIdText(long, "Protein.Ids", "Run"))[["elapsed"]]
    message("PROBE cost: ", nrow(long), " rows, ", round(time, 2), " s")
    expect_null(text)
})

test_that("probe: a refused import after a good one leaves the project's files as they were", {
    skip_if_no_e2e_browser()
    case_id <- "audit-repids-second"
    lane <- read_e2e_manifest()[["prot_lfq"]]
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    table <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, colClasses = "character")
    plain <- which(!grepl("CON__|REV__", table[[1L]]))
    again <- file.path(root, lane$seed_file)
    utils::write.table(rbind(table, table[utils::head(plain, 2L), ]), again, sep = "\t", quote = FALSE, row.names = FALSE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        paths <- e2e_proteomics_project_paths(root, case_id)
        guiEntryInstallUniprotCache(paths)
        upload <- function(path) e2e_upload_file(driver,
            e2e_input_id("proteomics", "import", "search_results_standard"), path)
        upload(e2e_lane_seed_path(lane))
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "fasta_file_standard"),
            normalizePath(file.path(dirname(e2e_lane_seed_path(lane)), lane$fasta_file)))
        e2e_set_input(driver, e2e_input_id("proteomics", "import", "format_override"), lane$import_tool)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_wait_for_idle(driver, timeout = 180000L)
        state <- function() {
            files <- list.files(paths$base_dir, recursive = TRUE, all.files = TRUE)
            files <- list.files(dirname(dirname(paths$source_dir)), recursive = TRUE, all.files = TRUE)
            stats::setNames(unname(tools::md5sum(file.path(dirname(dirname(paths$source_dir)), files))), files)
        }
        before <- state()
        upload(again)
        e2e_note_notices(driver)
        e2e_click_process_import(driver, "proteomics")
        e2e_answer_start_again(driver, timeout = 180000L)
        e2e_wait_for_noted(driver, "lists the same protein ID on more than one row", timeout = 240000L)
        e2e_wait_for_idle(driver, timeout = 180000L)
        after <- state()
        message("PROBE notices: ", paste(unlist(driver$get_js("window.__noted || []")), collapse = " // "))
        message("PROBE files: ", length(before), " before, ", length(after), " after; added ",
            paste(setdiff(names(after), names(before)), collapse = ", "), "; removed ",
            paste(setdiff(names(before), names(after)), collapse = ", "), "; changed ",
            paste(Filter(function(f) !identical(before[[f]], after[[f]]), intersect(names(before), names(after))),
                collapse = ", "))
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
        message("PROBE design after refused second import: complete")
    })
})
