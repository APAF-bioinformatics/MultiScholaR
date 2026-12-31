# Audit probe, never merged: what the Normalisation page shows for a repeated protein ID, for an estimate of 0 factors
# and for the NA% text. LOOK lines are read by the auditor. Synthetic data only.
library(testthat)

lookSay <- function(driver, label) {
    text <- function(selector) as.character(driver$get_js(sprintf(paste0("Array.from(document.querySelectorAll('%s'))",
        ".filter(function(e) { return e.offsetParent !== null; }).map(function(e) { return e.innerText; }).join(' ')",
        ".replace(/\\s+/g, ' ')"), selector)))
    message("LOOK ", label, " | line: ", text(".omic-next"), " | bar: ", text(".tab-pane.active .omic-bar"), " | card: ",
        text(".tab-pane.active [data-testid=\"omic-result-card\"]"), " | notices: ",
        paste(unlist(driver$get_js("window.__noted || []")), collapse = " // "))
    lines <- strsplit(as.character(driver$get_js(
        "Array.from(document.querySelectorAll('pre')).map(function(e) { return e.textContent; }).join('\\n')")), "\n")[[1L]]
    message("LOOK ", label, " texts | ", paste(grep("ontrol|RUV|NA%|Proteins ", lines, value = TRUE), collapse = " / "))
}

lookIdle <- function(driver) {
    for (i in 1:2) {
        e2e_wait_for_idle(driver, timeout = 600000L)
        Sys.sleep(8)
    }
    e2e_wait_for_idle(driver, timeout = 600000L)
}

lookRun <- function(driver, label) {
    e2e_note_notices(driver)
    e2e_click_testid(driver, "prot-norm-run", timeout = 240000L)
    lookIdle(driver)
    lookSay(driver, label)
}

lookPress <- function(driver, input, label) {
    e2e_note_notices(driver)
    e2e_click_input_id(driver, e2e_input_id("proteomics", "norm", input), timeout = 240000L)
    lookIdle(driver)
    lookSay(driver, label)
}

# Every value replaced by its feature's own level and independent noise: no factor to find.
lookNoise <- function(level, feature, samples) {
    set.seed(20261231L)
    signif(exp(log(ave(level, feature, FUN = stats::median)) + stats::rnorm(length(level), sd = 0.25)), 7)
}

lookProject <- function(case_id, lane_name, change, journey, limpa = FALSE) {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[[lane_name]]
    root <- file.path(tempdir(), paste0(case_id, "-", Sys.getpid()))
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    table <- change(utils::read.delim(e2e_lane_seed_path(lane), check.names = FALSE, colClasses = "character"))
    file <- file.path(root, lane$seed_file)
    utils::write.table(table, file, sep = "\t", quote = FALSE, row.names = FALSE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case_id))
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "search_results_standard"), file)
        e2e_upload_file(driver, e2e_input_id("proteomics", "import", "fasta_file_standard"),
            normalizePath(file.path(dirname(e2e_lane_seed_path(lane)), lane$fasta_file)))
        e2e_set_input(driver, e2e_input_id("proteomics", "import", "format_override"), lane$import_tool)
        if (limpa) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), "DIA_LIMPA", timeout = 60000L)
        e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 180000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 180000L)
        journey(driver)
        expect_true(TRUE)
    })
}

lookQc <- function(driver, steps) {
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control")
    e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 180000L)
    e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "qc", "qc_tabs_tmt"), "Protein QC", timeout = 180000L)
    e2e_run_prot_protein_qc_steps(driver, e2e_prot_protein_qc_steps(driver, 180000L)[steps], 180000L)
}

lookNorm <- function(driver) {
    e2e_switch_workflow_tab(driver, "proteomics", "normalization")
    e2e_wait_for_selector(driver, "prot-tab-normalization", timeout = 180000L)
    lookIdle(driver)
}

lfqColumns <- function(table) grep("^LFQ\\.intensity\\.", names(table), value = TRUE)

# Ten ordinary proteins repeated under the same ID, with other values.
lfqRepeated <- function(table) {
    values <- lfqColumns(table)
    rows <- utils::head(which(!grepl("CON__|REV__", table[[1L]]) & rowSums(table[values] != "0") == length(values)), 10L)
    extra <- table[rows, ]
    extra[values] <- lapply(extra[values], function(x) as.character(as.numeric(x) * 1.3))
    rbind(table, extra)
}

for (steps in list(2L, 1:2)) local({
    steps <- steps
    name <- paste0("repeated-", paste(steps, collapse = ""))
    test_that(paste("a repeated protein ID in label-free data, QC steps", paste(steps, collapse = " and ")), {
        lookProject(paste0("audit-late-", name), "prot_lfq", lfqRepeated, function(driver) {
            lookQc(driver, steps)
            lookNorm(driver)
            e2e_choose_ruv_design(driver, "proteomics", "none", timeout = 240000L)
            lookSay(driver, paste(name, "before the press"))
            lookRun(driver, paste(name, "after the press"))
            lookQc(driver, 3L)
            lookNorm(driver)
            lookSay(driver, paste(name, "after Duplicate Removal"))
            lookRun(driver, paste(name, "run again"))
        })
    })
})

test_that("label-free data without a factor to find, then the ordinary data", {
    noise <- function(table) {
        values <- lfqColumns(table)
        numbers <- as.matrix(as.data.frame(lapply(table[values], as.numeric)))
        numbers[numbers == 0] <- NA
        level <- apply(numbers, 1L, stats::median, na.rm = TRUE)
        level[is.na(level)] <- 1e5
        set.seed(20261231L)
        made <- signif(exp(log(level) + matrix(stats::rnorm(length(numbers), sd = 0.25), nrow(numbers))), 7)
        table[values] <- as.data.frame(apply(made, 2L, as.character))
        table
    }
    for (case in c("zero", "ordinary")) {
        lookProject(paste0("audit-late-lfq-", case), "prot_lfq", if (case == "zero") noise else identity, function(driver) {
            lookQc(driver, 1:4)
            lookNorm(driver)
            e2e_choose_ruv_design(driver, "proteomics", "groups_all_features", timeout = 240000L)
            lookRun(driver, paste("lfq", case, "run"))
        })
    }
})

test_that("limpa without a factor to find: covariates, the run again; then the ordinary data", {
    noise <- function(table) {
        level <- as.numeric(table$Precursor.Quantity)
        made <- as.character(lookNoise(level, table$Precursor.Id))
        table$Precursor.Quantity <- made
        table$Precursor.Normalised <- made
        table
    }
    for (case in c("zero", "ordinary")) {
        lookProject(paste0("audit-late-limpa-", case), "prot_dia_limpa", if (case == "zero") noise else identity, function(driver) {
            e2e_run_prot_dia_limpa_qc(driver, timeout = 180000L)
            e2e_wait_for_r6_state(driver, "proteomics", "peptide_count_filtered", timeout = 60000L)
            lookNorm(driver)
            e2e_choose_ruv_design(driver, "proteomics", "groups_all_features", timeout = 240000L)
            lookRun(driver, paste("limpa", case, "run"))
            lookPress(driver, "skip_correlation_filter", paste("limpa", case, "skipped"))
            lookPress(driver, "apply_ruv_covariates", paste("limpa", case, "computed"))
            lookRun(driver, paste("limpa", case, "run again"))
        }, limpa = TRUE)
    }
})
