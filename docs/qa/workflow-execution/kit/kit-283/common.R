# KIT-283 step one: helpers shared by gen-store.R, measure.R and driver.R. Sourced from the package root
# (the run-tests scripts run there). Linux only: it reads /proc.
KIT283_DIR <- "docs/qa/workflow-execution/kit/kit-283"

#' key=value command-line arguments as a named character vector.
kitArgs <- function(args = commandArgs(TRUE)) {
    stopifnot(all(grepl("^[a-z_0-9]+=", args)))
    stats::setNames(sub("^[a-z_0-9]+=", "", args), sub("=.*$", "", args))
}

#' Process counters in bytes from /proc/self/status: peak (VmHWM), current (VmRSS), anonymous, file-backed.
kitProcStatus <- function() {
    lines <- readLines("/proc/self/status", warn = FALSE)
    field <- function(name) {
        line <- grep(paste0("^", name, ":"), lines, value = TRUE)
        if (length(line) != 1L) return(NA_real_)
        as.numeric(sub("^[^:]+:[[:space:]]*([0-9]+).*$", "\\1", line)) * 1024
    }
    c(VmHWM = field("VmHWM"), VmRSS = field("VmRSS"), RssAnon = field("RssAnon"), RssFile = field("RssFile"))
}

#' Reset the kernel's peak-RSS mark to the current RSS, so VmHWM afterwards is the peak above this point.
kitResetPeak <- function() {
    ok <- tryCatch({ cat("5", file = "/proc/self/clear_refs"); TRUE }, error = function(e) FALSE,
        warning = function(w) FALSE)
    ok
}

#' The memory.peak of the cgroup this process runs in, in bytes, or NA with the reason in the attribute.
#' It is the container-like figure only when the process was started inside its own scope (KIT283_SCOPED=1).
kitCgroupPeak <- function() {
    value <- NA_real_
    reason <- "not readable"
    line <- tryCatch(grep("^0::", readLines("/proc/self/cgroup", warn = FALSE), value = TRUE), error = function(e) character())
    if (length(line) == 1L) {
        path <- file.path("/sys/fs/cgroup", sub("^0::/?", "", line), "memory.peak")
        if (file.exists(path)) {
            text <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
            if (length(text) == 1L && grepl("^[0-9]+$", text)) {
                value <- as.numeric(text)
                reason <- if (identical(Sys.getenv("KIT283_SCOPED"), "1")) "own scope" else "shared job cgroup (not per run)"
            } else reason <- "unreadable content"
        } else reason <- paste("absent:", path)
    } else reason <- "no cgroup v2 line"
    attr(value, "reason") <- reason
    value
}

#' R heap in MiB, from gc(): in use now, and max used since the last reset.
kitHeapMiB <- function(g) c(used = sum(g[, 2L]), max_used = sum(g[, 6L]))

GiB <- 1024^3

#' Condition classes the package uses to refuse (not fail): a refusal is a result.
KIT283_REFUSAL_CLASSES <- c("saved_entity_limit", "workflow_execution_unsupported", "dia_rollup_unavailable",
    "saved_entity_unsupported")
