# The application as the desktop shell starts it (steps in worker processes), with the browser tests' hooks on.
a <- commandArgs(TRUE)
options(multischolar.test_mode = TRUE, shiny.testmode = TRUE, MultiScholaR.ruv_design_panel = FALSE, multischolar.enrichment_background = identical(Sys.getenv("AUDIT_BG"), "1"))
MultiScholaR:::runPackagedApplication(a)
