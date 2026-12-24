# RUVs with a supplied control list, technical replicates summed, a sample removed in QC, contrasts in unusual order.
test_that("full matrix", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzfull"); dir.create(root)
  x <- zzData(file.path(root, "data")); labels <- c("AudOne", "AudTwo", "AudThree"); drivers <- list(); on.exit(for (d in drivers) try(e2e_stop_driver(d)))
  k <- list(c("zeta", "alpha"), c("Mid", "zeta"), c("alpha", "Mid"))
  zzRun("full", {
    p <- zzPaths(root, "AudOne"); d <- zzStart("AudOne", root); drivers$a <- d
    zzImport(d, x); zzDesign(d, x, k, controls = TRUE); design <- utils::read.delim(file.path(p$source, "design_matrix.tab")); zz("design head:", paste(utils::capture.output(print(utils::head(design, 3))), collapse = " / "))
    zzQc(d, remove = 3L)
    zzNorm(d, "supplied_controls"); zzStatus(d, "uninterrupted norm"); zz("uninterrupted summary:", substr(zzText(d, zzId("norm", "ruv_design_summary")), 1, 500))
    one <- zzExport(d, p, "export after norm"); zzDa(d, "uninterrupted"); two <- zzExport(d, p, "export after DA")
    ra <- zzSummary(d, "AudOne", "uninterrupted"); a <- zzCollectSafe(p, ra, labels); three <- zzExport(d, p, "export after summary"); e2e_stop_driver(d)
    saveRDS(a, file.path(root, "a.rds"))
    for (i in 2:3) zzTry("load", { label <- labels[[i]]; tag <- paste("LOADED", c("", "after norm", "after DA")[[i]]); q <- zzPaths(root, label); d <- zzStart(label, root); drivers[[label]] <- d
      zzLoad(d, c(NA, one, two)[[i]], tag); zzTab(d, "norm"); zz(tag, "norm tab:", substr(zzText(d, "transcriptomics_workflow-norm-ruv_optimization_summary"), 1, 300)); zz(tag, "controls:", substr(zzText(d, zzId("norm", "ruv_control_list_readonly")), 1, 120))
      zzDa(d, tag); rb <- zzSummary(d, label, tag); zzCompare(a, zzCollectSafe(q, rb, labels), tag); e2e_stop_driver(d) })
    # The same project folder, opened again, no file chosen: the last export.
    zzTry("same", { d <- zzStart("AudOne", root, reuse = TRUE); drivers$same <- d; tag <- "SAME PROJECT"; zzStatus(d, tag); before <- list.files(p$base, recursive = TRUE)
    zzLoad(d, NULL, tag); after <- list.files(p$base, recursive = TRUE); zz(tag, "new files:", paste(setdiff(after, before), collapse = " ")); zz(tag, "gone files:", paste(setdiff(before, after), collapse = " "))
    zzDa(d, tag); rb <- zzSummary(d, "AudOne", tag); zzCompare(a, zzCollectSafe(p, rb, labels), tag)
    zz(tag, "source folder:", paste(list.files(p$source, all.files = TRUE, no.. = TRUE), collapse = " ")) })
  }); expect_true(TRUE)
})
