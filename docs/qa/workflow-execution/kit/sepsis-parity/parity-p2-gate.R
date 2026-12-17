# Sepsis parity: the gate in front of the frozen KIT-443 P2 regeneration. The run-tests harness runs every script whatever the previous one's
# exit status; this wrapper starts the unchanged P2 driver only when the self-test and the check (--check --bind) passed in this folder
# (parity-selftest.ok and parity-check.ok written by parity.R). Arguments: the driver's path, then the driver's own arguments, passed through unchanged.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) { cat("CODE E09\n"); quit(save = "no", status = 1L) }
if (!file.exists("parity-selftest.ok") || !file.exists("parity-check.ok")) { cat("CODE E01\n"); quit(save = "no", status = 1L) }
status <- system2("Rscript", shQuote(args))
quit(save = "no", status = status)
