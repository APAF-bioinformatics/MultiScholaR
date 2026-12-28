# Audit only: several lanes side by side.
lanes <- commandArgs(TRUE); dir.create("audit-out", showWarnings = FALSE)
library(parallel)
r <- mclapply(lanes, function(l) system2("timeout", c("3000", "Rscript", "tests/audit-figures/journey.R", l), stdout = file.path("audit-out", paste0(l, ".log")), stderr = file.path("audit-out", paste0(l, ".log"))), mc.cores = 2L, mc.preschedule = FALSE)
print(stats::setNames(r, lanes))
