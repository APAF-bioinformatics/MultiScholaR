# KIT-367, verification only: what the installed R says about the DIA admission checks of the installed MultiScholaR.
# Usage: Rscript --vanilla probe-admission.R      Prints PROBE|writer|<admitted or the refusal> and PROBE|rollup|<...>.
suppressPackageStartupMessages(loadNamespace("MultiScholaR"))
verdict <- function(expr) tryCatch({ force(expr); "admitted" }, error = function(e) conditionMessage(e))
cat("PROBE|writer|", verdict(MultiScholaR:::workflowFastWriterInfo()), "\n", sep = "")
cat("PROBE|rollup|", verdict(MultiScholaR:::diaRollupNativeInfo()), "\n", sep = "")
