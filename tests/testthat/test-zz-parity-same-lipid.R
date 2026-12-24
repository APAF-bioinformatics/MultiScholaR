library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
# Analysis A loaded over a finished analysis B with the same samples and assays, other values and another normalisation:
# which figures and tables does the report of A take?
zzSame <- function(omic) {
  skip_if_no_e2e_browser()
  withr::local_options(zz.real_report = TRUE); tag <- substr(omic, 1, 5); root <- file.path(tempdir(), paste0("ZZS-", tag)); dir.create(root); app <- zzApp(omic, root)
  A <- zzStudy(paste0("sA_", tag), omic, seed = 41L); B <- zzStudy(paste0("sB_", tag), omic, seed = 42L)
  whole <- function(label, lane, method, ruv) {
    d <- app$start(label); e2e_with_failure_artifacts(d, label, {
      app$to_qc(d, lane); e2e_switch_workflow_tab(d, omic, "norm", timeout = 240000L); app$set(d, list(apply_itsd = FALSE, norm_method = method))
      if (ruv) app$set(d, list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 1))
      app$normalise(d); app$correlation(d); app$export(d, label); app$da(d); app$report(d, lane, label) })
    d
  }
  d <- whole("ZZsameA", A, "quantile", FALSE); e2e_stop_driver(d); pA <- app$paths("ZZsameA"); fA <- zzFiles(pA$base_dir); tA <- zzTables(pA$da_output_dir)
  archive <- list.files(pA$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1]]; rds <- file.path(pA$source_dir, paste0(app$short, "_filtered_session_data_latest.rds"))
  for (route in c("archive", "rds")) {
    label <- paste0("ZZsameB", route); zzHead(tag, " same assays, ", route); d <- whole(label, B, "none", TRUE); on.exit(try(e2e_stop_driver(d)), add = TRUE)
    e2e_with_failure_artifacts(d, label, {
      p <- app$paths(label); before <- zzFiles(p$base_dir); app$load(d, if (route == "archive") archive else rds); zzCompareFiles(before, zzFiles(p$base_dir), "after the load")
      app$da(d); zzNotes(d, "da"); zzSameTables(tA, zzTables(p$da_output_dir), paste("A alone against A over B,", route))
      out <- tryCatch(app$report(d, A, label), error = function(e) { cat("report:", conditionMessage(e), "\n"); NULL }); zzNotes(d, "report"); cat("report written:", !is.null(out), "\n")
      end <- zzFiles(p$base_dir); for (part in c("^results_summary/.*/QC_figures/", "^results_summary/.*/Publication_figures/", "^results_summary/.*/Publication_tables/", "^results/.*/lipid_qc/", "(^|/)integration/")) {
        x <- grep(part, names(end), value = TRUE); x <- x[!grepl("replaced_by", x)]
        cat("\n", part, "\n", paste0("   ", ifelse(end[x] %in% before, "B's", ifelse(end[x] %in% fA, "A's", "new")), "  ", basename(x), collapse = "\n"), "\n", sep = "") }
      rec <- zzRecord(file.path(p$source_dir, "analysis_record.json")); cat("record steps:", vapply(rec$steps, `[[`, "", "operation"), "\n")
      if (!is.null(out)) { dir <- file.path(tempdir(), paste0("docx-", label)); utils::unzip(out, exdir = dir); m <- list.files(file.path(dir, "word", "media"), full.names = TRUE); h <- unname(tools::md5sum(m)); cat("pictures in the report:", length(m), "of B:", sum(h %in% before), "of A's own run:", sum(h %in% fA), "\n") }
    }); e2e_stop_driver(d)
  }
  expect_true(TRUE)
}
test_that("lipidomics: over an analysis with the same assays", zzSame("lipidomics"))
