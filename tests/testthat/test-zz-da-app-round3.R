# Temporary app probe (not for merge): the statuses, refusals and per-sample columns of the third round, in the real app.
r3_button <- function(driver, id) da_js(driver, sprintf("(function(){var b=document.getElementById('%s'); return b ? 'disabled='+(b.disabled||b.classList.contains('disabled')) : 'absent';})()", id))
# every notice with how long it stayed (seconds)
r3_watch <- function(driver) da_js(driver, "(function(){window.r3={}; if(window.r3t) clearInterval(window.r3t); window.r3t=setInterval(function(){[].slice.call(document.querySelectorAll('.shiny-notification')).forEach(function(e){var k=e.innerText.replace(/\\n+/g,' '); window.r3[k]=(window.r3[k]||0)+0.25;});},250); return 1;})()")
r3_seen <- function(driver, label) da_obs(paste(label, "notices and seconds on screen"), da_js(driver, "JSON.stringify(window.r3)"))
r3_start <- function(omic, case_id, root) {
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(driver, omic, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L); driver }
r3_guard <- function(driver, expr) tryCatch(expr, error = function(e) { da_obs("journey stopped", conditionMessage(e)); da_notices(driver, "stopped")
    logs <- as.data.frame(driver$get_logs()); da_obs("app log tail", utils::tail(grep("rror|abort|failed", logs$message, value = TRUE), 30L)) })

test_that("app probe round 3 proteomics", {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[["prot_lfq"]]
    files <- c(e2e_lane_seed_path(lane), e2e_lane_design_path(lane)); saved <- lapply(files, readLines)
    on.exit(for (i in seq_along(files)) writeLines(saved[[i]], files[[i]]), add = TRUE)
    for (f in files) writeLines(gsub("KO_2\\b", "drug", gsub("KO_1\\b", "treated", gsub("WT_2\\b", "mock", gsub("WT_1\\b", "plain", readLines(f), perl = TRUE), perl = TRUE), perl = TRUE), perl = TRUE), f)
    root <- file.path(tempdir(), "r3-prot"); dir.create(root); case <- "R3-prot"
    driver <- r3_start("proteomics", case, root); on.exit(e2e_stop_driver(driver), add = TRUE)
    norm <- function(i) e2e_input_id("proteomics", "norm", i); da <- function(i) e2e_input_id("proteomics", "da", i)
    look <- function(label) { e2e_switch_workflow_tab(driver, "proteomics", "differential_expression"); Sys.sleep(12)
        da_obs(paste(label, "status"), da_text(driver, paste0("#", da("da_status")))); da_obs(paste(label, "run button"), r3_button(driver, da("run_da_analysis"))); da_notices(driver, label) }
    r3_guard(driver, {
        e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L); Sys.sleep(5)
        guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, case))
        e2e_upload_lane_inputs(driver, lane); e2e_click_process_import(driver, "proteomics")
        e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
        e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L)
        e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
        e2e_run_prot_protein_qc(driver, timeout = 120000L); e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 120000L)
        e2e_run_prot_normalization_export(driver, timeout = 240000L); e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
        look("before run"); e2e_run_prot_da(driver, timeout = 240000L); Sys.sleep(60); look("after run")
        base <- e2e_project_base_dir(root, case)
        long <- list.files(base, "long_annot[.]tsv$", recursive = TRUE, full.names = TRUE); norm_file <- list.files(base, "normalised_results|normalized_protein_matrix", recursive = TRUE, full.names = TRUE)
        da_obs("long files", long)
        for (f in long) { x <- utils::read.delim(f, check.names = FALSE); da_obs("columns", grep("^(log2norm|log2_before)", names(x), value = TRUE)); k <- order(x[[1]])[1:2]; da_obs("rows", utils::capture.output(print(x[k, c(1, grep("^log2norm", names(x)))], row.names = FALSE))) }
        for (f in norm_file) { x <- utils::read.delim(f, check.names = FALSE); da_obs(paste("normalised", basename(f)), utils::capture.output(print(x[order(x[[1]])[1:2], ], row.names = FALSE))) }
        # normalise again: results stay, Run is grey
        e2e_switch_workflow_tab(driver, "proteomics", "normalization"); e2e_click_testid(driver, "prot-norm-run", timeout = 240000L); Sys.sleep(30); look("normalised again")
        # a threshold that removes every sample
        e2e_switch_workflow_tab(driver, "proteomics", "normalization"); e2e_set_input_and_idle(driver, norm("norm_qc_tabs"), "Correlation Filtering", timeout = 120000L)
        e2e_set_input_and_idle(driver, norm("min_pearson_correlation_threshold"), 1, timeout = 60000L); e2e_click_input_id(driver, norm("apply_correlation_filter"), timeout = 120000L); Sys.sleep(30); look("threshold 1")
    })
    da_logs(driver); expect_true(TRUE)
})

for (omic in c("lipidomics", "metabolomics")) local({ omic <- omic
test_that(paste("app probe round 3", omic), {
    skip_if_no_e2e_browser()
    lane <- read_e2e_manifest()[[if (omic == "lipidomics") "lipid_canonical" else "metab_combined"]]; short <- if (omic == "lipidomics") "lipid" else "metab"
    root <- file.path(tempdir(), paste0("r3-", short)); dir.create(root); driver <- r3_start(omic, paste0("R3-", short), root); on.exit(e2e_stop_driver(driver), add = TRUE)
    norm <- function(i) e2e_input_id(omic, "norm", i); de <- function(i) e2e_input_id(omic, "da", i)
    look <- function(label) { da_obs(paste(label, "status"), da_text(driver, paste0("#", de("da_status")))); da_obs(paste(label, "contrasts"), da_text(driver, paste0("#", de("contrasts_display")))); da_obs(paste(label, "run button"), r3_button(driver, de("run_da_analysis"))); da_notices(driver, label) }
    r3_guard(driver, {
        e2e_upload_lane_inputs(driver, lane); e2e_click_process_import(driver, omic); e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 120000L)
        if (short == "lipid") e2e_complete_lipid_design_from_manifest(driver, lane, timeout = 180000L) else e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
        if (short == "lipid") e2e_run_lipid_qc_finalize(driver) else e2e_run_metab_qc_finalize(driver); e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 120000L)
        e2e_switch_workflow_tab(driver, omic, "norm", timeout = 120000L)
        e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE); e2e_set_input_and_idle(driver, norm("norm_method"), "none"); e2e_set_input_and_idle(driver, norm("ruv_mode"), "skip")
        e2e_click_testid(driver, paste0(short, "-norm-run"), timeout = 240000L); Sys.sleep(30)
        tryCatch({ e2e_switch_workflow_tab(driver, omic, "de", timeout = 60000L); Sys.sleep(5); r3_watch(driver); e2e_click_da_run(driver, omic); Sys.sleep(12); r3_seen(driver, "press before the filter"); look("press before the filter") }, error = function(e) da_obs("press before the filter", conditionMessage(e)))
        if (short == "lipid") e2e_run_lipid_normalization_export(driver, timeout = 240000L) else e2e_run_metab_normalization_export(driver, timeout = 240000L)
        e2e_wait_for_step_status(driver, omic, "normalization", "complete", timeout = 240000L); e2e_switch_workflow_tab(driver, omic, "de", timeout = 120000L); Sys.sleep(8); look("ready")
        file <- list.files(root, "filtered_session_data_latest[.]rds$", recursive = TRUE, full.names = TRUE)[[1L]]; v <- readRDS(file); da_obs("session assays", v$assay_names); v$assay_names[[1L]] <- "Another"; v$contrasts_tbl <- v$contrasts_tbl[0, , drop = FALSE]; saveRDS(v, file)
        r3_watch(driver); e2e_click_da_load_session(driver, omic); Sys.sleep(8); if (nzchar(da_text(driver, "#shiny-modal .modal-content")) && da_text(driver, "#shiny-modal .modal-content") != "<absent>") e2e_click_input_id(driver, de("confirm_load_session"), timeout = 30000L)
        Sys.sleep(8); r3_seen(driver, "mismatched session"); look("mismatched session"); e2e_click_da_run(driver, omic); Sys.sleep(45); look("run after refusal")
    })
    da_logs(driver); expect_true(TRUE)
}) })
