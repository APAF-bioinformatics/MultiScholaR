# Test tooling only: re-record the GUI-entry oracles of the named lanes.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
dir.create("ux-out/gui-entry", showWarnings = FALSE, recursive = TRUE)
Sys.setenv(MULTISCHOLAR_GUI_ENTRY_FREEZE = "1", MULTISCHOLAR_GUI_ENTRY_ORACLE_DIR = normalizePath("ux-out/gui-entry"),
    TESTTHAT = "true")
setwd("tests/testthat")
for (lane in c("prot_lfq", "prot_lfq_fragpipe")) try(guiEntryExpectLane(lane, ceiling = 7200))
