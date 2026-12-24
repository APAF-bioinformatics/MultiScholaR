library(testthat)
Sys.setenv(MULTISCHOLAR_E2E_RUV_PANEL = "1")
# The tables after a load are really made by the run pressed after the load: a session saved before any analysis, and file times.
zzFresh <- function(omic, ruv) {
  skip_if_no_e2e_browser(); tag <- substr(omic, 1, 5); root <- file.path(tempdir(), paste0("ZZF-", tag)); dir.create(root)
  app <- zzApp(omic, root); lane <- zzStudy(paste0("f_", tag), omic, seed = 11L); norm <- list(apply_itsd = TRUE, itsd_aggregation = "mean", norm_method = "quantile")
  if (ruv) norm <- c(norm, list(ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 1))
  stamp <- function(dir) { f <- list.files(dir, pattern = "[.](tsv|csv)$", recursive = TRUE); stats::setNames(as.numeric(file.mtime(file.path(dir, f))), f) }
  one <- app$start("ZZone"); on.exit(e2e_stop_driver(one), add = TRUE); p1 <- app$paths("ZZone")
  e2e_with_failure_artifacts(one, "ZZone", { app$to_qc(one, lane); e2e_switch_workflow_tab(one, omic, "norm", timeout = 240000L); app$untick(one, "lcms_pos", "ITSD_P3"); app$untick(one, "lcms_neg", "ITSD_N3")
    app$set(one, norm); app$normalise(one, 1L); app$correlation(one, 0.6); f <- app$export(one, "ZZone"); file.copy(f, file.path(root, "before-da.msdia.tar")); app$da(one, 0.1, 0.3); Sys.sleep(3); t1 <- zzTables(p1$da_output_dir)
    f <- app$export(one, "ZZone"); file.copy(f, file.path(root, "after-da.msdia.tar")) }); e2e_stop_driver(one)
  for (k in c("before", "after")) { label <- paste0("ZZ", k); d <- app$start(label); p <- app$paths(label)
    e2e_with_failure_artifacts(d, label, { zzHead(omic, " saved ", k, " the analysis"); app$load(d, file.path(root, paste0(k, "-da.msdia.tar"))); Sys.sleep(5); s0 <- stamp(p$da_output_dir); cat(k, ": DA tables in the project after the load, before Run:", length(s0), "\n")
      app$da(d, 0.1, 0.3); Sys.sleep(5); s1 <- stamp(p$da_output_dir); both <- intersect(names(s0), names(s1)); cat(k, ": DA tables after Run:", length(s1), "new:", length(setdiff(names(s1), names(s0))), "written again:", sum(s1[both] > s0[both]), "left as loaded:", sum(s1[both] == s0[both]), "\n")
      zzSameTables(t1, zzTables(p$da_output_dir), paste("saved", k, "the analysis")); zzDaNumbers(p1$da_output_dir, p$da_output_dir, paste("saved", k)) }); e2e_stop_driver(d) }
  expect_true(TRUE)
}
test_that("metabolomics: a run after a load writes the same tables", zzFresh("metabolomics", FALSE))
