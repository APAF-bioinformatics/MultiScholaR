# Probe of the independent audit (not for merging): marks followed through the running app.
library(testthat)
aJs <- function(driver, script) e2e_call_driver_method(driver, "get_js", script = script)
aText <- function(driver, id) aJs(driver, sprintf("(function(){var e=document.getElementById(%s);return e?e.textContent:'MISSING';})()", jsonlite::toJSON(id, auto_unbox = TRUE)))
aSay <- function(...) message("AUDIT ", gsub("\\s+", " ", paste0(...)))
aNotes <- function(driver) aJs(driver, "Array.from(document.querySelectorAll('.shiny-notification')).map(function(n){return n.textContent}).join(' | ')")
aMark <- function(driver, builder, run, role) {
    e2e_set_selectize_values(driver, builder("sample_role_runs"), run, timeout = 60000L)
    e2e_set_input_and_idle(driver, builder("sample_role_type"), role, timeout = 60000L)
    e2e_click_input_id(driver, builder("set_sample_role"), timeout = 60000L)
}
aFiles <- function(root, label, pooled, blank) {
    files <- list.files(root, recursive = TRUE, full.names = TRUE)
    for (path in files[grepl("(integration/|integration_).*\\.(tsv|txt|csv)$", files) | grepl("normalised.*\\.tsv$|normalized_data", files)]) {
        head <- readLines(path, n = 1L, warn = FALSE)
        aSay(label, " file ", sub(root, "", path, fixed = TRUE), ": pooled column ", grepl(pooled, head, fixed = TRUE), ", blank column ", grepl(blank, head, fixed = TRUE))
    }
    for (path in grep("integration/.*(matrix|samples|corrected).*parquet$", files, value = TRUE)) { t <- tryCatch(as.data.frame(arrow::read_parquet(path)), error = function(e) as.data.frame(nanoparquet::read_parquet(path)))
        aSay(label, " integration ", basename(path), ": ", if (grepl("samples", path)) paste(t[[1L]], collapse = ",") else paste(names(t), collapse = ",")) }
    for (path in grep("integration_input.json$", files, value = TRUE)) aSay(label, " manifest left out ", jsonlite::toJSON(jsonlite::fromJSON(path, simplifyVector = FALSE)$left_out_samples, auto_unbox = TRUE))
    for (path in grep("study_parameters.txt$|config.ini$|analysis_record.json$", files, value = TRUE)) {
        body <- readLines(path, warn = FALSE)
        aSay(label, " ", basename(path), " names the marks: ", paste(utils::head(grep("sample_role|sampleRoles|removed_blank|pooled_left_out|[Pp]ooled", body, value = TRUE), 6), collapse = " ; "))
    }
    for (path in utils::head(grep("(da|de)_.*long_annot\\.tsv$", files, value = TRUE), 2L)) {
        t <- utils::read.delim(path, check.names = FALSE)
        value <- grep("^(log2norm|intensity)\\.", names(t), value = TRUE)
        group <- sub(".*\\.", "", value)
        aSay(label, " ", basename(path), " rows ", nrow(t), " value columns ", paste(value, collapse = ","))
        m <- as.matrix(t[, value]); x <- stats::model.matrix(~ 0 + group); g <- sub("group", "", regmatches(basename(path), gregexpr("group[A-Za-z]+", basename(path)))[[1L]])
        cm <- stats::setNames(numeric(ncol(x)), colnames(x)); cm[paste0("group", g[[1L]])] <- 1; cm[paste0("group", g[[2L]])] <- -1
        own <- tryCatch(limma::topTable(limma::eBayes(limma::contrasts.fit(limma::lmFit(m, x), cm), trend = TRUE, robust = TRUE), number = Inf, sort.by = "none"), error = function(e) NULL)
        lfc <- intersect(c("log2FC", "logFC"), names(t))[[1L]]
        if (!is.null(own)) aSay(label, " own limma without the marked samples: largest logFC gap ", signif(max(abs(own$logFC - t[[lfc]]), na.rm = TRUE), 3), "; largest P gap ", signif(max(abs(own$P.Value - t$raw_pvalue), na.rm = TRUE), 3))
    }
}
aProt <- function(lane_id, route = NULL) {
    lane <- read_e2e_manifest()[[lane_id]]; case_id <- paste0("AUDIT-", lane_id); root <- file.path(tempdir(), paste0(case_id, Sys.getpid())); dir.create(root)
    paths <- e2e_proteomics_project_paths(root, case_id)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); on.exit(e2e_stop_driver(driver), add = TRUE)
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
        e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L); guiEntryInstallUniprotCache(paths)
        e2e_upload_lane_inputs(driver, lane)
        if (!is.null(route)) e2e_set_input_and_idle(driver, e2e_input_id("proteomics", "import", "dia_route"), route, timeout = 60000L)
        e2e_click_process_import(driver, "proteomics"); e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 180000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L); e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        builder <- function(input) e2e_input_id("proteomics", "design", paste0("builder-", input))
        design <- e2e_read_lane_design(lane); runs <- e2e_selectize_option_values(driver, builder("sample_role_runs"), timeout = 60000L)
        g <- unique(design$group); pooled <- e2e_match_available_values(design$sample[design$group == g[[1L]]][[1L]], runs); blank <- e2e_match_available_values(design$sample[design$group == g[[2L]]][[2L]], runs)
        aSay(lane_id, " groups ", paste(names(table(design$group)), table(design$group), collapse = ","), " pooled ", pooled, " blank ", blank)
        if (identical(lane_id, "prot_tmt")) {
            e2e_set_selectize_values(driver, builder("sample_to_rename"), pooled, timeout = 60000L); e2e_set_input_and_idle(driver, builder("new_sample_name"), "Pool_9", timeout = 60000L); e2e_click_input_id(driver, builder("rename_sample"), timeout = 60000L); Sys.sleep(3); pooled <- "Pool_9"
            before <- unname(tools::md5sum(file.path(paths$source_dir, "design_matrix.tab")))
            e2e_click_input_id(driver, builder("save_results"), timeout = 180000L); Sys.sleep(3); aSay(lane_id, " question: ", aJs(driver, "Array.from(document.querySelectorAll('.modal.in, .modal.show')).map(function(n){return n.textContent}).join(' | ')"))
            aJs(driver, "(function(){document.querySelector('.modal [data-dismiss=modal], .modal [data-bs-dismiss=modal]').click();return 1;})()"); Sys.sleep(4)
            aSay(lane_id, " after Cancel the saved design is untouched: ", identical(before, unname(tools::md5sum(file.path(paths$source_dir, "design_matrix.tab")))))
            aMark(driver, builder, blank, "blank"); e2e_click_input_id(driver, builder("save_results"), timeout = 180000L); Sys.sleep(3); e2e_click_input_id(driver, builder("sample_roles_use"), timeout = 180000L)
        } else { aMark(driver, builder, pooled, "pooled"); aMark(driver, builder, blank, "blank")
        e2e_click_input_id(driver, builder("save_results"), timeout = 180000L) }; Sys.sleep(8)
        aSay(lane_id, " after save: ", aNotes(driver))
        saved <- utils::read.delim(file.path(paths$source_dir, "design_matrix.tab")); aSay(lane_id, " saved: ", paste(saved$Run, saved$sample_role, sep = "/", collapse = " "))
        if (identical(route, "DIA_LIMPA")) { e2e_run_prot_dia_limpa_qc(driver, timeout = 240000L); e2e_run_prot_dia_limpa_normalization_export(driver, timeout = 300000L) } else {
            if (identical(lane_id, "prot_dia")) e2e_run_prot_dia_qc(driver, timeout = 240000L) else e2e_run_prot_protein_qc(driver, timeout = 240000L)
            for (part in c("peptide_qc-intensity_filter-intensity_results", "peptide_qc-replicate_filter-replicate_results", "protein_qc-intensity_filter-protein_intensity_filter_results", "protein_qc-replicate_filter-protein_replicate_filter_results"))
                aSay(lane_id, " ", part, ": ", aText(driver, e2e_input_id("proteomics", "qc", part)))
            e2e_run_prot_normalization_export(driver, timeout = 300000L) }
        e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 300000L)
        if (identical(lane_id, "prot_tmt")) { e2e_click_da_load_session(driver, "proteomics", timeout = 120000L); Sys.sleep(5); aSay(lane_id, " session loaded: ", aNotes(driver)) }
        e2e_run_prot_da(driver, timeout = 300000L); e2e_wait_for_step_status(driver, "proteomics", "differential_expression", "complete", timeout = 300000L)
        aSay(lane_id, " DA page: ", aJs(driver, "Array.from(document.querySelectorAll('[id$=contrasts_display],[id$=da_status]')).map(function(n){return n.textContent}).join(' | ')"))
        aFiles(root, lane_id, pooled, blank)
    })
    expect_true(TRUE)
}
test_that("app: DIA", { skip_if_no_e2e_browser(); aProt("prot_dia") })
test_that("app: DIA limpa", { skip_if_no_e2e_browser(); aProt("prot_dia_limpa", "DIA_LIMPA") })
test_that("app: TMT, session loaded before the analysis", { skip_if_no_e2e_browser(); aProt("prot_tmt") })
