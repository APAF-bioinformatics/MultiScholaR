# Audit only: lanes side by side; a lane whose Chrome did not open in time is started again (at most 3 starts).
lanes <- commandArgs(TRUE); dir.create("audit-out", showWarnings = FALSE)
cat("options(chromote.timeout = 60)\n", file = ".Rprofile", append = TRUE)
library(parallel)
options(chromote.timeout = 90); try({ b <- chromote::ChromoteSession$new(); b$close() })
one <- function(i) { l <- lanes[[i]]; log <- file.path("audit-out", paste0(l, ".log")); Sys.sleep(20 * ((i - 1) %% 2))
  for (n in 1:3) { s <- system2("timeout", c("3000", "Rscript", "tests/audit-figures/journey.R", l), stdout = log, stderr = log)
    if (s == 0 || !any(grepl("Chrome debugging port not open", readLines(log, warn = FALSE)))) break
    Sys.sleep(10) }
  c(status = s, starts = n) }
r <- mclapply(seq_along(lanes), one, mc.cores = 2L, mc.preschedule = FALSE)
print(stats::setNames(r, lanes))
