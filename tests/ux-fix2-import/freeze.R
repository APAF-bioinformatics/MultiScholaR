# Throwaway: record the entry lanes as they are now, to compare with the frozen ones (made-up fixtures).
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1")
for (file in c("test-gui-entry-lipidomics.R", "test-gui-entry-metabolomics.R", "test-gui-entry-transcriptomics.R")) {
  pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
  print(testthat::test_file(file.path("tests", "testthat", file), package = "MultiScholaR", load_package = "source", reporter = "summary", stop_on_failure = FALSE))
}
