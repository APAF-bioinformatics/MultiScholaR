# Diagnostic (not for the layout): where the da_card output is invalidated while it renders.
out <- file.path(getwd(), "diag-out")
dir.create(out, showWarnings = FALSE)
Sys.setenv(MSR_DIAG = file.path(out, "dacard.txt"), NOT_CRAN = "true", MULTISCHOLAR_E2E_INSTALLED = "1",
    MULTISCHOLAR_E2E_RUV_PANEL = "1")
library(testthat)
testthat::test_local(".", filter = "e2e-ux-fix2-designio-h-lfq", load_package = "installed", stop_on_failure = FALSE,
    reporter = "summary")
