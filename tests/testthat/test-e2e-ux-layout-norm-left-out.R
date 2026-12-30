# Label-free data with the Protein Replicate Filter left out: the run, the analysis from the saved and loaded session, the
# report, the record and study_parameters.txt. In the data 40 proteins have one value per group, so the filter left out
# would have removed them. LEFTOUT lines are what two builds are compared by. Synthetic data only.
library(testthat)

# The lane's table with 40 ordinary proteins blanked in every sample but the first of each group.
leftOutTable <- function(lane, directory) {
    table <- utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, colClasses = "character")
    values <- grep("^LFQ intensity |^LFQ\\.intensity\\.", names(table), value = TRUE)
    ordinary <- which(!grepl("CON__|REV__", table[[1L]]) & rowSums(table[values] != "0") == length(values))
    rows <- utils::head(ordinary, 40L)
    table[rows, values[!grepl("_1$", values)]] <- "0"
    file <- file.path(directory, lane$seed_file)
    utils::write.table(table, file, sep = "\t", quote = FALSE, row.names = FALSE)
    list(file = file, ids = table[[1L]][rows], values = length(values))
}

# A digest of a result table that does not depend on the order of its rows or on the last digits of its numbers.
leftOutDigest <- function(path) {
    table <- utils::read.delim(path, check.names = FALSE)
    numbers <- vapply(table, is.numeric, logical(1))
    table[numbers] <- lapply(table[numbers], signif, 8)
    table <- table[do.call(order, c(unname(as.list(table[!numbers])), unname(as.list(table[numbers])))),
        sort(names(table)), drop = FALSE]
    out <- tempfile()
    on.exit(unlink(out))
    utils::write.table(table, out, sep = "\t", quote = FALSE, row.names = FALSE)
    unname(tools::md5sum(out))
}

leftOutReportText <- function(path) {
    if (!grepl("[.]docx$", path)) return(readLines(path, warn = FALSE))
    directory <- tempfile()
    utils::unzip(path, "word/document.xml", exdir = directory)
    xml <- paste(readLines(file.path(directory, "word", "document.xml"), warn = FALSE), collapse = "")
    trimws(gsub("<[^>]+>", "", strsplit(xml, "</w:p>", fixed = TRUE)[[1L]]))
}

test_that("label-free without the Protein Replicate Filter: every later record says it was not applied", {
    skip_if_no_e2e_browser()
    head_build <- exists("protNormQcTable", envir = asNamespace("MultiScholaR"))
    lane <- read_e2e_manifest()[["prot_lfq"]]
    case_id <- "UXL-left-out-lfq"
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    base <- e2e_project_base_dir(root, case_id)
    paths <- e2e_proteomics_project_paths(root, case_id)
    data <- leftOutTable(lane, root)
    expect_length(data$ids, 40L)
    say <- function(label, value) for (line in value) message("LEFTOUT ", label, " | ", line)
    words <- "replicate filter|replicate_filtered|OnlyOneReplicate|not applied"
    named <- function(label, lines) {
        found <- grep(words, lines, value = TRUE, ignore.case = TRUE)
        say(label, if (length(found)) substr(trimws(found), 1L, 400L) else "(no line names it)")
        lines
    }

    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    page <- function(label) named(label, strsplit(as.character(e2e_call_driver_method(driver, "get_js",
        script = "document.body.innerText")), "\n", fixed = TRUE)[[1L]])

    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(paths)
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "search_results_standard"), data$file)
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "fasta_file_standard"),
            normalizePath(file.path(dirname(e2e_lane_seed_path(lane)), lane$fasta_file)))
        e2e_set_input(driver, e2e_input_id("proteomics", "import", "format_override"), lane$import_tool)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)

        e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
        e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 180000L)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "qc", "qc_tabs_tmt"), "Protein QC",
            timeout = 180000L)
        e2e_run_prot_protein_qc_steps(driver, e2e_prot_protein_qc_steps(driver, 180000L)[1:3], 180000L)

        e2e_switch_workflow_tab(driver, "proteomics", "normalization")
        e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 180000L)
        e2e_wait_for_idle(driver, timeout = 600000L)
        before <- page("page before the run")
        e2e_run_prot_normalization_export(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 600000L)
        after <- page("page after the run")

        # the analysis loads the exported session first
        since <- Sys.time() - 1
        e2e_run_prot_da(driver, timeout = 600000L)
        e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 600000L)
        e2e_wait_for_idle(driver, timeout = 600000L)
        page("DA page")
        e2e_switch_workflow_tab(driver, "proteomics", "normalization")
        e2e_wait_for_idle(driver, timeout = 600000L)
        loaded <- page("page after the session was loaded")

        results <- list.files(file.path(base, "results", "proteomics", "da_proteins"), pattern = "[.]tsv$",
            recursive = TRUE, full.names = TRUE)
        results <- results[file.mtime(results) > since]
        expect_gt(length(results), 0L)
        for (path in results[order(basename(results))]) {
            table <- readLines(path, warn = FALSE)
            held <- sum(vapply(data$ids, function(id) any(grepl(id, table, fixed = TRUE)), logical(1)))
            say("DA", sprintf("%s rows=%d blanked=%d md5=%s", basename(path), length(table) - 1L, held,
                leftOutDigest(path)))
            # every row, so that a difference between two builds can be traced to its column
            rows <- utils::read.delim(path, check.names = FALSE, colClasses = "character")
            say("DACOLUMNS", paste(names(rows), collapse = " | "))
            say("DAROW", do.call(paste, c(unname(as.list(rows)), sep = "\t")))
        }

        e2e_switch_workflow_tab(driver, "proteomics", "session_summary")
        e2e_wait_for_selector(driver, "prot-tab-session-summary", timeout = 180000L)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", "experiment_label"), case_id,
            timeout = 180000L)
        e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "summary", "description"), "left out",
            timeout = 180000L)
        # the report template the application ships, not the short one the other journeys use
        e2e_seed_report_template(lane, base)
        file.copy(system.file("reports", "proteomics", lane$report_template, package = "MultiScholaR", mustWork = TRUE),
            file.path(base, "scripts", "proteomics", lane$report_template), overwrite = TRUE)
        e2e_click_summary_action(driver, "proteomics", "save_workflow_args")
        e2e_wait_for_idle(driver, timeout = 600000L)
        e2e_click_summary_action(driver, "proteomics", "copy_publication")
        e2e_wait_for_idle(driver, timeout = 600000L)
        e2e_click_summary_action(driver, "proteomics", "generate_report")
        e2e_wait_for_selector(driver, "prot-summary-download-report", timeout = 900000L)
        report <- e2e_get_download(driver, e2e_input_id("proteomics", "summary", "download_report"),
            artifact_dir = e2e_case_artifact_dir(case_id), filename = "left-out-report.docx")
        page("summary page")

        report_text <- named("report", leftOutReportText(report))
        found <- list.files(base, pattern = "^(study_parameters[.]txt|analysis_record[.]json)$", recursive = TRUE,
            full.names = TRUE)
        record_path <- found[basename(found) == "analysis_record.json"][[1L]]
        states <- vapply(jsonlite::read_json(record_path)$steps, function(step) as.character(step$state %||% ""),
            character(1))
        say("record states", paste(states, collapse = " "))
        named("record", readLines(record_path, warn = FALSE))
        parameters <- named("study_parameters", readLines(found[basename(found) == "study_parameters.txt"][[1L]],
            warn = FALSE))

        for (at in grep("OnlyOneReplicate|not Applied|Not Applied", parameters)) {
            say("parameters section", parameters[seq(max(1L, at - 1L), min(length(parameters), at + 6L))])
        }

        expect_false("protein_replicate_filtered" %in% states)
        expect_false(any(grepl("protein replicate filter kept", report_text, ignore.case = TRUE)))
        expect_true(any(grepl("protein replicate filter was not applied", report_text, ignore.case = TRUE)))
        # the statistics the testers' version gave on this data
        tested <- utils::read.delim(testthat::test_path("fixtures", "ux-layout-norm-left-out-da-6fec0c6c.tsv"),
            check.names = FALSE)
        given <- utils::read.delim(results[[grep("_long_annot[.]tsv$", results)[[1L]]]], check.names = FALSE)
        expect_identical(as.character(given$Protein.Ids), as.character(tested$Protein.Ids))
        for (column in setdiff(names(tested), "Protein.Ids")) {
            expect_identical(is.na(given[[column]]), is.na(tested[[column]]), info = column)
            expect_lte(max(0, abs(given[[column]] - tested[[column]]), na.rm = TRUE), 1e-8)
        }
        if (head_build) {
            expect_true("Protein Replicate Filter: not applied in this analysis" %in% parameters)
            expect_false(any(grepl("removeProteinsWithOnlyOneReplicate", parameters, fixed = TRUE)))
            expect_true(any(grepl("Not applied: Protein Replicate Filter.", before, fixed = TRUE)))
            for (shown in list(after, loaded)) {
                expect_true(any(grepl("Not applied in this analysis: Protein Replicate Filter.", shown, fixed = TRUE)))
            }
        }
    })
})
