library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
zz2Own <- function(omic, ruv) {
  skip_if_no_e2e_browser(); withr::local_options(zz.real_report = TRUE)
  top <- file.path(tempdir(), paste0("ZZO-", substr(omic, 1, 5), ruv)); r <- file.path(top, paste0("r", 0:3)); for (x in r) dir.create(x, recursive = TRUE); P <- "ZZP"
  a <- lapply(r, function(x) zz2App(omic, x)); s <- a[[1]]$short; A <- zz2Lane(paste0("o_", substr(omic, 1, 5), ruv), omic, 51L, c("LCMS_Pos", "LCMS_Neg"))
  set <- c(list(apply_itsd = TRUE, itsd_aggregation = "mean", norm_method = "quantile"), if (ruv) list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 1)); un <- list(lcms_pos = "ITSD_P3", lcms_neg = "ITSD_N3")
  # Reference: the analysis without any load.
  zzHead("reference, no load"); d <- a[[1]]$fresh(P); on.exit(try(e2e_stop_driver(d), silent = TRUE), add = TRUE)
  a[[1]]$import(d, A); a[[1]]$norm(d, set, 0.6, un); stopifnot(a[[1]]$run(d, 0.1, 0.3)); p0 <- a[[1]]$paths(P); t0 <- zzTables(p0$da_output_dir); v0 <- a[[1]]$values(d, "reference"); rep0 <- a[[1]]$report(d, A, P); rec0 <- zzRecord(file.path(p0$source_dir, "analysis_record.json")); a[[1]]$export(d, P); zz2Settings(p0$source_dir, s, "reference"); zz2Text(p0$source_dir, "reference"); f0 <- a[[1]]$files(P); e2e_stop_driver(d); cat("reference tables:", names(t0), "\n")
  # The same analysis, exported before the differential analysis, and closed.
  zzHead("own project: made, exported, closed"); d <- a[[2]]$fresh(P); a[[2]]$import(d, A); a[[2]]$norm(d, set, 0.6, un); E1 <- a[[2]]$export(d, P); zzNotes(d, "export"); e2e_stop_driver(d); p1 <- a[[2]]$paths(P); E1rds <- grep("latest", list.files(p1$source_dir, "session_data_.*[.]rds$", full.names = TRUE), invert = TRUE, value = TRUE)[[1]]
  after <- function(d, app, p, tag, thresholds = TRUE, report = TRUE) { e2e_with_failure_artifacts(d, tag, {
    v <- app$values(d, tag); cat("   settings unlike the reference:", paste(names(v)[v != v0], v[v != v0], "instead of", v0[v != v0], collapse = "; "), "\n")
    ok <- if (thresholds) app$run(d, 0.1, 0.3) else app$run(d); cat("   DA ran:", ok, "\n"); t <- zzTables(p$da_output_dir); zzSameTables(t0, t, tag); zzDaNumbers(p0$da_output_dir, p$da_output_dir, tag)
    if (report) { rp <- app$report(d, A, P); zz2Report(rep0, rp, P, tag); zz2Pictures(rp, f0, character(), tag); zzRecordDiff(rec0, zzRecord(file.path(p$source_dir, "analysis_record.json")), tag); zz2TextDiff(file.path(p0$source_dir, "study_parameters.txt"), file.path(p$source_dir, "study_parameters.txt"), paste("study parameters,", tag)); zz2Foreign(app$files(P), f0, character(), tag) } }) }
  zzHead("S1 own, exported, nothing newer: ordinary load"); d <- a[[2]]$open(P); b <- a[[2]]$files(P); a[[2]]$press(d, tag = "S1"); zzCompareFiles(b, a[[2]]$files(P), "S1 load"); a[[2]]$steps(d); after(d, a[[2]], p1, "S1")
  a[[2]]$export(d, P); zz2Settings(p1$source_dir, s, "S1 exported again"); f <- file.path(c(p0$source_dir, p1$source_dir), paste0(s, "_filtered_session_summary.txt")); zz2TextDiff(f[1], f[2], "export summary"); e2e_stop_driver(d)
  zzHead("S2 own, finished and exported after everything: ordinary load"); d <- a[[2]]$open(P); b <- a[[2]]$files(P); a[[2]]$press(d, tag = "S2"); zzCompareFiles(b, a[[2]]$files(P), "S2 load"); after(d, a[[2]], p1, "S2", thresholds = FALSE, report = FALSE); e2e_stop_driver(d); zz2Copy(file.path(r[2], P), file.path(r[4], P))
  zzHead("S3 own with newer work: the earlier session file"); d <- a[[2]]$open(P); b <- a[[2]]$files(P); a[[2]]$press(d, E1, answer = FALSE, tag = "S3"); zzCompareFiles(b, a[[2]]$files(P), "S3 cancelled"); a[[2]]$press(d, E1, tag = "S3"); n <- a[[2]]$files(P); zzCompareFiles(b, n, "S3 load"); cat("lost for good:", setdiff(b, n), "\n"); after(d, a[[2]], p1, "S3")
  if (!ruv) { zzHead("S5 normalise again, page as loaded"); d5 <- d; e2e_with_failure_artifacts(d, "S5", { e2e_switch_workflow_tab(d, omic, "norm", timeout = 240000L); v <- a[[2]]$values(d, "S5"); a[[2]]$normalise(d); a[[2]]$correlation(d, as.numeric(v[["min_pearson_correlation_threshold"]] %||% 0.6)); cat("DA ran:", a[[2]]$run(d, 0.1, 0.3), "\n"); zzSameTables(t0, zzTables(p1$da_output_dir), "S5"); zzDaNumbers(p0$da_output_dir, p1$da_output_dir, "S5") }) }
  e2e_stop_driver(d)
  zzHead("S4 own with newer work: the earlier .rds"); p3 <- a[[4]]$paths(P); f <- file.path(p3$source_dir, basename(E1rds)); d <- a[[4]]$open(P); b <- a[[4]]$files(P); a[[4]]$press(d, f, answer = FALSE, tag = "S4"); zzCompareFiles(b, a[[4]]$files(P), "S4 cancelled"); a[[4]]$press(d, f, tag = "S4"); n <- a[[4]]$files(P); zzCompareFiles(b, n, "S4 load"); cat("lost for good:", setdiff(b, n), "\n"); after(d, a[[4]], p3, "S4"); a[[4]]$export(d, P); zzNotes(d, "S4 export"); zz2Settings(p3$source_dir, s, "S4 exported again"); f <- file.path(c(p0$source_dir, p3$source_dir), paste0(s, "_filtered_session_summary.txt")); zz2TextDiff(f[1], f[2], "S4 export summary"); e2e_stop_driver(d)
  expect_true(TRUE)
}
test_that("metabolomics own project, ruv FALSE", zz2Own("metabolomics", FALSE))
