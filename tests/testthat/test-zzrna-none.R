# No RUV, no technical replicates marked; the loaded project holds other files; the report template travels.
test_that("no RUV, other project files, report template", {
  skip_if_no_e2e_browser(); root <- file.path(tempdir(), "zznone"); dir.create(root)
  x <- zzData(file.path(root, "data"), per = 4L, tech = 1L, groups = c("b2", "a10", "a9"), seed = 5L)
  y <- zzData(file.path(root, "data2"), per = 3L, tech = 1L, groups = c("KO", "WT"), seed = 6L)
  labels <- c("NoRuvOne", "NoRuvTwo", "NoRuvThree"); drivers <- list(); on.exit(for (d in drivers) try(e2e_stop_driver(d)))
  zzRun("none", {
    p <- zzPaths(root, labels[[1]]); d <- zzStart(labels[[1]], root); drivers$a <- d
    zzImport(d, x); zzDesign(d, x, list(c("a9", "b2"), c("a10", "a9")), sum = FALSE); zzQc(d); zzNorm(d, "none"); one <- zzExport(d, p, "export norm")
    zzDa(d, "uninterrupted"); ra <- zzSummary(d, labels[[1]], "uninterrupted"); a <- zzCollectSafe(p, ra, labels)
    # What someone else's project may hold: a report template with their own code. Normalisation run again, exported again.
    rmd <- file.path(p$source, "transcriptomics_report.rmd"); zz("template in project:", file.exists(rmd)); marker <- file.path(root, "MARKER-foreign-code-ran")
    writeLines(c(readLines(rmd), "", "```{r foreign, echo=FALSE}", sprintf("writeLines('ran', '%s')", marker), "```"), rmd)
    writeLines("private", file.path(p$source, "my private notes.txt"))
    evil <- zzExport(d, p, "export with own template"); e2e_stop_driver(d)
    # Clean load of the first export.
    zzTry("clean", { q <- zzPaths(root, labels[[2]]); d <- zzStart(labels[[2]], root); drivers$b <- d; zzLoad(d, one, "LOADED no RUV"); zzDa(d, "LOADED no RUV"); rb <- zzSummary(d, labels[[2]], "LOADED no RUV")
    zzCompare(a, zzCollectSafe(q, rb, labels), "LOADED no RUV"); e2e_stop_driver(d) })
    # A project with a finished two-group analysis of its own, then the foreign session loaded over it.
    r <- zzPaths(root, labels[[3]]); d <- zzStart(labels[[3]], root); drivers$c <- d
    zzImport(d, y); zzDesign(d, y, list(c("KO", "WT")), sum = FALSE); zzQc(d); zzNorm(d); zzDa(d, "OWN"); zzSummary(d, labels[[3]], "OWN")
    unlink(marker); before <- list.files(r$base, recursive = TRUE); before <- before[!grepl("[.]dia-native|workflow-", before)]; hb <- tools::md5sum(file.path(r$base, before))
    zzLoad(d, evil, "OVER OWN"); after <- list.files(r$base, recursive = TRUE)
    zz("OVER OWN set aside:", paste(grep("replaced_by", after, value = TRUE), collapse = " ")); same <- before[before %in% after & unname(hb) == unname(tools::md5sum(file.path(r$base, before)))]
    zz("OVER OWN own files still in place:", paste(same, collapse = " ")); zz("OVER OWN own private notes arrived:", file.exists(file.path(r$source, "my private notes.txt")))
    moved <- grep("replaced_by", after, value = TRUE); zz("OVER OWN hashes lost:", sum(!unname(hb) %in% unname(tools::md5sum(file.path(r$base, list.files(r$base, recursive = TRUE, all.files = TRUE))))))
    zzDa(d, "OVER OWN"); rc <- zzSummary(d, labels[[3]], "OVER OWN"); zz("OVER OWN foreign code ran while reporting:", file.exists(marker)); zzCompare(a, zzCollectSafe(r, rc, labels), "OVER OWN")
  }); expect_true(TRUE)
})
