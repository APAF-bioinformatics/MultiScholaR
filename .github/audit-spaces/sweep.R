a <- commandArgs(TRUE); parent <- if (length(a) > 1L) a[[2L]] else "/var/tmp"
r <- tryCatch(MultiScholaR:::sweepWorkflowPrivateScratch(parent, age = as.numeric(a[[1L]])), error = function(e) paste("ERROR", conditionMessage(e)))
cat("AUDIT SWEEP removed", length(r), basename(r), "\n")
