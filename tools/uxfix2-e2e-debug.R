# Probe (not for merging): the two import e2e lanes, keeping their failure artifacts.
out <- file.path(getwd(), "uxfix2-e2e-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_E2E_ARTIFACT_DIR = out, NOT_CRAN = "true", MULTISCHOLAR_RUN_E2E = "true")
for (file in c("test-e2e-transcriptomics-screen.R", "test-e2e-proteomics-dia.R")) {
  result <- tryCatch(testthat::test_file(file.path("tests/testthat", file), package = "MultiScholaR", load_package = "installed",
    reporter = "summary", stop_on_failure = FALSE), error = function(e) print(conditionMessage(e)))
  print(as.data.frame(result)[, c("file", "failed", "error")])
}
