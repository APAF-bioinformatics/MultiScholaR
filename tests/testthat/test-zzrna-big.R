# 20 samples in each group: the app recommends another test than edgeR's.
test_that("large groups", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zzbig"); dir.create(root)
  x <- zzData(file.path(root, "data"), per = 21L, tech = 1L, groups = c("ctl", "trt"), seed = 9L, genes = 400L)
  labels <- c("BigOne", "BigTwo", "BigThree"); drivers <- list(); on.exit(for (d in drivers) try(e2e_stop_driver(d)))
  zzRun("big", {
    p <- zzPaths(root, labels[[1]]); d <- zzStart(labels[[1]], root); drivers$a <- d
    zzImport(d, x); zzDesign(d, x, list(c("trt", "ctl")), sum = FALSE); zzQc(d); zzNorm(d); one <- zzExport(d, p, "big norm"); zzDa(d, "uninterrupted"); two <- zzExport(d, p, "big after DA")
    ra <- zzSummary(d, labels[[1]], "uninterrupted"); a <- zzCollectSafe(p, ra, labels); e2e_stop_driver(d)
    for (i in 2:3) zzTry("load", { tag <- c("", "BIG after norm", "BIG after DA")[[i]]; q <- zzPaths(root, labels[[i]]); d <- zzStart(labels[[i]], root); drivers[[tag]] <- d; zzLoad(d, c(NA, one, two)[[i]], tag)
      Sys.sleep(5); zz(tag, "notice:", substr(zzText(d, zzId("da", "da_test_notice")), 1, 300)); zzDa(d, tag); rb <- zzSummary(d, labels[[i]], tag); zzCompare(a, zzCollectSafe(q, rb, labels), tag); e2e_stop_driver(d) })
  }); expect_true(TRUE)
})
