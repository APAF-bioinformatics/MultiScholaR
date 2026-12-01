# KIT-285 step 8: helpers shared by gen-store.R, measure.R and driver.R (the Windows port of KIT-283's common.R). Sourced from the
# package root. Counters come from ps::ps_memory_info(), which on Windows reports the process's working set and page-file use:
#   wset / peak_wset          current / peak working set (includes memory-mapped file pages)  ~ VmRSS / VmHWM
#   pagefile / peak_pagefile  current / peak commit (private bytes)                           ~ anonymous memory
# The peak counters cannot be reset, so a fresh process per measurement is used (as in KIT-283) and a run whose peak did not rise above the
# peak reached while loading the package and opening the store is flagged `peak_hidden` (its figure is then an upper bound of the load).
KIT285_DIR <- "packaging/verify/k285-memory"

kitArgs <- function(args = commandArgs(TRUE)) {
    stopifnot(all(grepl("^[a-z_0-9]+=", args)))
    stats::setNames(sub("^[a-z_0-9]+=", "", args), sub("=.*$", "", args))
}

#' Process memory counters in bytes (current and peak working set, current and peak commit).
kitProcMemory <- function() {
    m <- ps::ps_memory_info()
    need <- c("wset", "peak_wset", "pagefile", "peak_pagefile")
    if (!all(need %in% names(m))) stop("INSTRUMENT FAILURE: ps_memory_info() lacks ", paste(setdiff(need, names(m)), collapse = ", "),
        "; it has ", paste(names(m), collapse = ", "))
    as.numeric(m[need]) -> values
    stats::setNames(values, need)
}

#' R heap in MiB, from gc(): in use now, and max used since the last reset.
kitHeapMiB <- function(g) c(used = sum(g[, 2L]), max_used = sum(g[, 6L]))

GiB <- 1024^3

#' Condition classes the package uses to refuse (not fail): a refusal is a result.
KIT285_REFUSAL_CLASSES <- c("saved_entity_limit", "workflow_execution_unsupported", "dia_rollup_unavailable", "saved_entity_unsupported")
