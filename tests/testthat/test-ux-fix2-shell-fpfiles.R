# Test only: the files a FragPipe LFQ journey leaves behind, listed for base and head.
test_that("FragPipe LFQ: every file of the project, twice", {
  skip_if_no_e2e_browser()
  for (tag in c("one", "two")) {
    driver <- e2e_new_app_driver(paste0("ux-fix2-shell-fp-", tag), launch_surface = "run_app", timeout = 60000L, load_timeout = 180000L)
    folder <- uxf2Journeys("test-e2e-proteomics-tmt-lfq.R", driver, environment())("FragPipe LFQ", tag)
    driver$stop()
    expect_length(folder, 1L)
    files <- list.files(folder, recursive = TRUE, all.files = TRUE)
    plain <- gsub("[0-9]{8}[_-]?[0-9]{6}", "<T>", gsub("[0-9a-f]{8,}", "<H>", files))
    counts <- table(plain)
    message(paste(sprintf("FPF|%s|%d|%s", tag, as.integer(counts), names(counts)), collapse = "\n"))
    message("FPF total ", tag, " ", length(files))
  }
})
