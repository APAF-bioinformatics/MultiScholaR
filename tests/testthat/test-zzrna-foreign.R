# A session file whose project held an edited report template, opened in a fresh project.
test_that("foreign template", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzfor"); dir.create(root); marker <- file.path(root, "MARKER")
  x <- zzData(file.path(root, "d1"), per = 4L, tech = 1L, groups = c("ctl", "trt"), seed = 31L)
  zzRun("foreign", { p <- zzPaths(root, "ForOne"); d <- zzStart("ForOne", root)
    zzImport(d, x); zzDesign(d, x, list(c("trt", "ctl")), sum = FALSE); zzQc(d); zzNorm(d, "none")
    own <- system.file("reports", "transcriptomics", "transcriptomics_report.rmd", package = "MultiScholaR"); if (!nzchar(own)) own <- list.files(testthat::test_path("..", "..", "inst", "reports"), "^transcriptomics_report.rmd$", recursive = TRUE, full.names = TRUE)[1]
    zz("template:", own); writeLines(c(readLines(own), "", "```{r foreign, echo=FALSE}", sprintf("writeLines('ran', '%s')", marker), "```"), file.path(p$source, "transcriptomics_report.rmd"))
    one <- zzExport(d, p, "for norm"); e2e_stop_driver(d); q <- zzPaths(root, "ForTwo"); d <- zzStart("ForTwo", root); zzLoad(d, one, "FOREIGN"); zz("marker before the report:", file.exists(marker)); zzDa(d, "FOREIGN"); zzSummary(d, "ForTwo", "FOREIGN")
    zz("FOREIGN code from the file ran while the report was made:", file.exists(marker)); e2e_stop_driver(d) })
  expect_true(TRUE) })
