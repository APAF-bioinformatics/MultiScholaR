# Audit probe runner: one or more scenarios, output under audit-out/<scenario>.
args <- commandArgs(TRUE)
Sys.setenv(AUDIT_SCEN = paste(args, collapse = ","), AUDIT_OUT = file.path(getwd(), "audit-out"), NOT_CRAN = "true")
dir.create("audit-out", showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
try(logger::log_appender(logger::appender_tee(file.path(Sys.getenv("AUDIT_OUT"), "log.txt"))))
testthat::test_file("tests/testthat/test-zz-audit-da.R", reporter = "summary", stop_on_failure = FALSE)
