library(testthat)
test_that("the chooser of the page as users have it", {
  withr::local_options(multischolar.test_mode = FALSE); withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  cat("\nchooser outside test mode:\n", as.character(omicsDaSessionChooser(shiny::NS("x"))), "\nproteomics:\n", as.character(prot_da_session_archive(shiny::NS("x"))), "\n", sep = ""); expect_true(TRUE)
})
test_that("Load pressed while the chosen file is still being sent", {
  skip_if_no_e2e_browser(); omic <- "lipidomics"; root <- file.path(tempdir(), "ZZR"); dir.create(root); app <- zzApp(omic, root)
  whole <- function(label, lane) { d <- app$start(label); e2e_with_failure_artifacts(d, label, { app$to_qc(d, lane); e2e_switch_workflow_tab(d, omic, "norm", timeout = 240000L); app$set(d, list(apply_itsd = FALSE, norm_method = "quantile")); app$normalise(d); app$correlation(d); app$export(d, label) }); d }
  A <- zzStudy("race_a", omic, seed = 51L, prefix = "A"); d <- whole("ZZRa", A); e2e_stop_driver(d); file <- list.files(app$paths("ZZRa")$source_dir, "[.]msdia[.]tar$", full.names = TRUE)
  B <- zzStudy("race_b", omic, seed = 52L, prefix = "B"); d <- whole("ZZRb", B); on.exit(try(e2e_stop_driver(d)))
  e2e_switch_workflow_tab(d, omic, "de", timeout = 240000L); zzClear(d); chrome <- d$get_chromote_session(); cat("file kB:", file.size(file) / 1024, "\n")
  chrome$Network$enable(); chrome$Network$emulateNetworkConditions(offline = FALSE, latency = 0, downloadThroughput = -1, uploadThroughput = file.size(file) / 25)
  try(e2e_upload_file(d, app$id("da", "session_archive_standard"), file, wait = FALSE)); Sys.sleep(1); zzClick(d, "x"); d$get_js("document.querySelector('[data-testid=\"lipid-da-load-session\"]').click(); true"); Sys.sleep(6)
  cat("question:", zzText(d, ".modal-dialog"), "\n"); zzNotes(d, "pressed while sending"); cat("file input now:", paste(d$get_value(input = app$id("da", "session_archive_standard"))$name), "\nprogress:", zzText(d, ".shiny-file-input-progress"), "\n"); expect_true(TRUE)
})
