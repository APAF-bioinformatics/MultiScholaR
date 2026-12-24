# Probe only: the running app with batch names that are not R names (lipidomics, then proteomics LFQ).
assign("audBatches", function(n) rep(rep_len(c("2024-01-05", "plate-1", "day 1"), n), 2L), envir = environment(audUndo))
test_that("probe: batch names that are not R names, lipidomics", audUndo("lipid_canonical"))
test_that("probe: batch names that are not R names, proteomics LFQ", audUndo("prot_lfq"))
