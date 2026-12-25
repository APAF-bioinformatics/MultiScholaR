# Throwaway (never merged): run the metabolomics and lipidomics entry lanes and keep their states.
dir <- file.path(getwd(), "state-dump")
dir.create(dir)
Sys.setenv(MULTISCHOLAR_STATE_DUMP_DIR = dir)
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
for (file in c("test-gui-entry-metabolomics.R", "test-gui-entry-lipidomics.R")) {
    seen <- testthat::test_file(file.path("tests", "testthat", file), reporter = "summary", stop_on_failure = FALSE)
    print(as.data.frame(seen)[, c("test", "nb", "failed")])
}
