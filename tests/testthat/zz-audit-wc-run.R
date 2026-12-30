# Audit probe runner (not to be merged): the installed package, as the author's journey runs.
Sys.setenv(NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1", MULTISCHOLAR_E2E_RUV_PANEL = "1")
arguments <- commandArgs(TRUE)
library(testthat)
for (argument in arguments) {
    part <- strsplit(argument, ":", fixed = TRUE)[[1L]]
    Sys.setenv(AUDIT_CASE = part[[1L]], AUDIT_ENGINE = part[[2L]])
    cat("\n######## case ", part[[1L]], ", engine ", part[[2L]], "\n", sep = "")
    result <- as.data.frame(testthat::test_local(".", filter = "zz-audit-wc", load_package = "installed", stop_on_failure = FALSE,
        reporter = "summary"))
    print(result[c("test", "nb", "failed", "skipped", "error")])
}
