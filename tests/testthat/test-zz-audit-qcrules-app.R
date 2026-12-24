# Audit probe (not for merging): the real app on an input where both rules decide something.
library(testthat)
test_that("AUDIT app", {
  skip_if_no_e2e_browser()
  lane <- read_e2e_manifest()[["prot_lfq"]]; src <- file.path(.e2e_fixture_root(), lane$fixture_dir); dst <- file.path(.e2e_fixture_root(), "audit_qcrules"); dir.create(dst)
  file.copy(list.files(src, full.names = TRUE), dst); f <- file.path(dst, "proteinGroups.txt"); L <- strsplit(readLines(f), "\t")
  hd <- L[[1]]; ko <- grep("KO_", hd); id <- vapply(L, `[[`, "", 1)
  a <- L[[which(id == "P00253")]]; b <- L[[which(id == "P00346")]]
  L[[which(id == "P00346")]][1:2] <- "P00253-2"; L[[which(id == "P00025")]][ko] <- "0"
  writeLines(vapply(L, paste, "", collapse = "\t"), f); lane$fixture_dir <- "audit_qcrules"
  case_id <- "AUDIT-qcrules"; root <- file.path(tempdir(), paste0(case_id, Sys.getpid())); dir.create(root); base <- e2e_project_base_dir(root, case_id); paths <- e2e_proteomics_project_paths(root, case_id)
  driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L); on.exit(e2e_stop_driver(driver), add = TRUE)
  e2e_with_failure_artifacts(driver, case_id, {
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L); e2e_select_omics(driver, "proteomics", assert_digest = TRUE, timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L); e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 60000L); guiEntryInstallUniprotCache(paths)
    e2e_upload_lane_inputs(driver, lane); e2e_click_process_import(driver, "proteomics"); e2e_wait_for_step_status(driver, "proteomics", "setup_import", "complete", timeout = 120000L)
    e2e_complete_prot_design_from_manifest(driver, lane, timeout = 120000L); e2e_wait_for_step_status(driver, "proteomics", "design_matrix", "complete", timeout = 120000L)
    e2e_switch_workflow_tab(driver, "proteomics", "quality_control"); e2e_wait_for_selector(driver, "prot-tab-qc", timeout = 120000L)
    qc <- function(i) e2e_input_id("proteomics", "qc", i); e2e_set_input_and_idle(driver, qc("qc_tabs_tmt"), "Protein QC", timeout = 120000L)
    steps <- e2e_prot_protein_qc_steps(driver, 120000L); steps[[1]]$configure <- function() e2e_set_input_and_idle(driver, qc("protein_qc-cleanup-aggregation_method"), "sum", timeout = 120000L)
    e2e_run_prot_protein_qc_steps(driver, steps, 120000L); e2e_wait_for_step_status(driver, "proteomics", "quality_control", "complete", timeout = 120000L)
    t <- utils::read.delim(grep("remove_proteins_with_only_one_rep\\.tsv$", list.files(root, recursive = TRUE, full.names = TRUE), value = TRUE)[1], check.names = FALSE)
    message("AUDIT rows ", nrow(t), " P00025 kept ", "P00025" %in% t$Protein.Ids)
    w <- grep("LFQ", hd); x <- suppressWarnings(rbind(as.numeric(a[w]), as.numeric(b[w]))); x[x == 0] <- NA
    want <- apply(x, 2, function(z) if (all(is.na(z))) NA else log2(sum(z, na.rm = TRUE))); got <- unlist(t[t$Protein.Ids == "P00253", grep("WT_|KO_", names(t))])
    message("AUDIT P00253 want ", paste(round(want, 6), collapse = " "), "\nAUDIT P00253 got ", paste(names(got), round(got, 6), collapse = " "))
    e2e_run_prot_normalization_export(driver, timeout = 240000L); e2e_wait_for_step_status(driver, "proteomics", "normalization", "complete", timeout = 240000L)
    e2e_run_prot_da_summary_report(driver, lane = lane, project_base_dir = base, experiment_label = case_id, case_id = paste0(case_id, "-report"), description = "audit", timeout = 240000L)
    sp <- readLines(file.path(paths$source_dir, "study_parameters.txt")); i <- grep("group|OnlyOneReplicate|accession_sum|aggregation", sp, ignore.case = TRUE); message(paste0("AUDIT study | ", sp[i], collapse = "\n"))
    for (r in list.files(paths$results_summary_dir, "^LFQ_report_proteomics_.*\\.docx$", full.names = TRUE)) { d <- tempfile(); utils::unzip(r, "word/document.xml", exdir = d)
      z <- paste(readLines(file.path(d, "word/document.xml"), warn = FALSE), collapse = " "); z <- gsub("<[^>]+>", " ", z); z <- gsub(" +", " ", z)
      for (p in c("only one replicate", "groups", "aggregated using")) for (k in head(gregexpr(p, z)[[1]], 6)) if (k > 0) message("AUDIT report [", p, "] ", substr(z, max(1, k - 200), k + 200)) }
    for (j in grep("analysis_record.*json$", list.files(root, recursive = TRUE, full.names = TRUE), value = TRUE)[1]) { rec <- jsonlite::read_json(j); for (s in rec$steps) message("AUDIT record ", s$operation, ": ", paste(vapply(s$parameters, function(p) paste0(p$name, "=", workflowRecordValueText(p$value)), ""), collapse = "; ")) }
    expect_true("P00025" %in% t$Protein.Ids) }) })
