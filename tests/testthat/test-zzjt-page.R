options(chromote.timeout = 90)
library(testthat)
# Audit probe (not for merge): the design table after a folder import, one sample's number changed, saved.
source(testthat::test_path("zzj-uxd.R"), local = TRUE)
test_that("ZZJT page", {
  skip_if_no_e2e_browser()
  for (k in list(list("lipid_canonical", "lipidomics"), list("metab_lc", "metabolomics"))) tryCatch({ lane <- read_e2e_manifest()[[k[[1]]]]; omic <- k[[2]]; T <- 240000L
    first <- .uxd_start(paste0("ZZT1", omic), omic); e2e_upload_lane_inputs(first$driver, lane); e2e_click_process_import(first$driver, omic); e2e_wait_for_step_status(first$driver, omic, "setup_import", "complete", timeout = T)
    (if (omic == "lipidomics") e2e_complete_lipid_design_from_manifest else e2e_complete_metab_design_from_manifest)(first$driver, lane, timeout = T); e2e_wait_for_step_status(first$driver, omic, "design_matrix", "complete", timeout = T); Sys.sleep(5)
    saved <- file.path(tempdir(), paste0("zzt-", omic)); dir.create(saved); file.copy(list.files(first$source_dir, full.names = TRUE, all.files = FALSE), saved, recursive = TRUE); .uxd_tab(first); x <- .uxd_table(first); cat("\nZZT", omic, "page after its own save:", paste(names(x), collapse = ","), "\n"); e2e_stop_driver(first$driver)
    second <- .uxd_start(paste0("ZZT2", omic), omic); .uxd_import(second, saved); .uxd_tab(second); x <- .uxd_table(second); cat("ZZT", omic, "page after the folder import:", paste(names(x), collapse = ","), "\n")
    d <- second$driver; .uxd_set(second, "main_tabs", "Assign Metadata"); e2e_set_selectize_values(d, .uxd_builder(second, "selected_runs"), as.character(x$Run[1]), timeout = 60000L); e2e_wait_for_input_id(d, .uxd_builder(second, "replicate_start"), timeout = 60000L)
    e2e_set_input_and_idle(d, .uxd_builder(second, "replicate_start"), 7, timeout = T); e2e_set_selectize_values(d, .uxd_builder(second, "factor1_select"), as.character(x$factor1[1]), timeout = 60000L, multiple = FALSE); .uxd_click(second, "assign_metadata"); e2e_wait_for_idle(d, timeout = T); Sys.sleep(3)
    y <- .uxd_table(second); cat("ZZT", omic, "page row after number 7 for", x$Run[1], ":", paste(names(y), unlist(y[y$Run == x$Run[1], ]), sep = "=", collapse = " "), "\n")
    .uxd_click(second, "save_results"); Sys.sleep(5); e2e_click_optional_input_id(d, e2e_input_id(omic, "design", "confirm_design_resave"), timeout = T); e2e_wait_for_idle(d, timeout = T); Sys.sleep(8)
    z <- utils::read.delim(file.path(second$source_dir, "design_matrix.tab"), colClasses = "character"); cat("ZZT", omic, "saved:", paste(z$Run, z$group, z$replicates, z$tech_rep_group, sep = "/", collapse = " "), "| right:", identical(z$tech_rep_group, paste(z$group, z$replicates, sep = "_")), "\n"); e2e_stop_driver(d) }, error = function(e) { cat("ZZT", k[[2]], "stopped:", conditionMessage(e), "\n"); try(e2e_stop_driver(second$driver), silent = TRUE) })
  expect_true(TRUE)
})
