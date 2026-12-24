library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
# Loading analysis A into the project of a finished, different analysis B.
zzOver <- function(omic) {
  skip_if_no_e2e_browser()
  tag <- substr(omic, 1, 5); root <- file.path(tempdir(), paste0("ZZB-", tag)); dir.create(root); app <- zzApp(omic, root)
  A <- zzStudy(paste0("bA_", tag), omic, seed = 21L, assays = c("LCMS_Pos", "LCMS_Neg"), prefix = "A")
  B <- zzStudy(paste0("bB_", tag), omic, seed = 22L, assays = c("LCMS_Pos", "GCMS"), prefix = "B")
  whole <- function(label, lane) {
    d <- app$start(label); e2e_with_failure_artifacts(d, label, {
      app$to_qc(d, lane); e2e_switch_workflow_tab(d, omic, "norm", timeout = 240000L); app$set(d, list(apply_itsd = FALSE, norm_method = "quantile")); app$normalise(d); app$correlation(d); app$export(d, label); app$da(d); app$report(d, lane, label) })
    d
  }
  d <- whole("ZZanaA", A); e2e_stop_driver(d); pA <- app$paths("ZZanaA"); tA <- zzTables(pA$da_output_dir); archive <- list.files(pA$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1]]; rds <- file.path(pA$source_dir, paste0(app$short, "_filtered_session_data_latest.rds"))
  for (route in c("archive", "rds")) {
    label <- paste0("ZZanaB", route); zzHead(tag, " B project, ", route); d <- whole(label, B); on.exit(try(e2e_stop_driver(d)), add = TRUE)
    e2e_with_failure_artifacts(d, label, {
      p <- app$paths(label); before <- zzFiles(p$base_dir); recB <- zzRecord(file.path(p$source_dir, "analysis_record.json")); cat("B record steps:", vapply(recB$steps, `[[`, "", "operation"), "\n"); cat("B project id:", tryCatch(readLines(file.path(p$source_dir, "session_project_id.txt")), error = function(e) "none"), "\n")
      # asked, then cancelled: nothing may change
      app$load(d, if (route == "archive") archive else rds, confirm = FALSE); zzCompareFiles(before, zzFiles(p$base_dir), "after Cancel")
      app$load(d, if (route == "archive") archive else rds); after <- zzFiles(p$base_dir); zzCompareFiles(before, after, "after the load"); cat("project id now:", tryCatch(readLines(file.path(p$source_dir, "session_project_id.txt")), error = function(e) "none"), "\n")
      left <- intersect(names(before), names(after)); left <- left[before[left] == after[left]]; cat("B's files still in their place:\n", paste(left, collapse = "\n "), "\n")
      # Save, Copy and Report before any differential analysis of A.
      zzHead(tag, " ", route, ": summary page before A's differential analysis"); zzClear(d); e2e_switch_workflow_tab(d, omic, "summary", timeout = 240000L)
      cat("summary text:", zzText(d, ".tab-pane.active .shiny-text-output"), "\n"); e2e_set_input_and_idle(d, app$id("summary", "experiment_label"), label, timeout = 60000L)
      for (act in c("copy_publication", "save_workflow_args", "copy_publication", "generate_report")) { zzClear(d); try(e2e_click_summary_action(d, omic, act)); Sys.sleep(4); try(e2e_wait_for_idle(d, timeout = 240000L)); zzNotes(d, act); now <- zzFiles(p$base_dir); zzCompareFiles(after, now, act); after <- now }
      # The next export of A: does it carry B's files?
      zzHead(tag, " ", route, ": A exported from B's project"); f <- app$export(d, label); zzNotes(d, "export")
      if (length(f)) { inside <- file.path(tempdir(), paste0("in-", label)); dir.create(inside); utils::untar(f, exdir = inside); x <- list.files(inside, recursive = TRUE, full.names = TRUE); m <- unname(tools::md5sum(x)); bfiles <- before[!grepl("config.ini|design_matrix|contrast|manifest.json", names(before))]
        cat("B files inside A's new session file:\n", paste(names(bfiles)[bfiles %in% m], collapse = "\n "), "\n") }
      zzHead(tag, " ", route, ": A's differential analysis in B's project"); app$da(d); zzNotes(d, "da"); tab <- zzTables(p$da_output_dir); zzSameTables(tA, tab, paste("A alone against A in B,", route)); app$report(d, A, label); zzNotes(d, "report")
      end <- zzFiles(p$base_dir); cat("B's files in the project at the end (outside replaced_by_session_load):\n", paste(names(before)[before %in% end[!grepl("replaced_by", names(end))]], collapse = "\n "), "\n")
      rec <- zzRecord(file.path(p$source_dir, "analysis_record.json")); cat("record steps at the end:", vapply(rec$steps, `[[`, "", "operation"), "\n"); int <- grep("(^|/)integration/", names(end), value = TRUE); cat("integration:", paste(int, end[int] %in% before), "\n")
      aint <- zzFiles(pA$base_dir); aint <- aint[grepl("(^|/)integration/", names(aint))]; cat("A's own integration:", paste(names(aint), aint %in% end), "\n")
    }); e2e_stop_driver(d)
  }
  expect_true(TRUE)
}
test_that("metabolomics: over a different analysis", zzOver("metabolomics"))
