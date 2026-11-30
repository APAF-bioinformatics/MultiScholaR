# KIT-286: helpers shared by gen-store.R, measure.R, chain.R and driver.R. PROVENANCE: copied from origin/kit-283
# (commit 4a5d38be, docs/qa/workflow-execution/kit/kit-283/common.R) and extended (kitCountsHash, kitValueBytes).
# WRITTEN, NOT RUN. Sourced from the package root
# (the run-tests scripts run there). Linux only: it reads /proc.
KIT286_DIR <- "docs/qa/workflow-execution/kit/kit-286"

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
#' It is the container-like figure only when the process was started inside its own scope (KIT286_SCOPED=1).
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
                reason <- if (identical(Sys.getenv("KIT286_SCOPED"), "1")) "own scope" else "shared job cgroup (not per run)"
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
KIT286_REFUSAL_CLASSES <- c("saved_entity_limit", "workflow_execution_unsupported", "dia_rollup_unavailable",
    "saved_entity_unsupported")

#' The counts of an accepted peptide table, hashed without `dependencies` (which carry entity ids): the summary, the run
#' list, the protein count and the row count. A counts value held by reference is resolved against the output table.
#' @param store,output Saved-entity owner and the accepted table reference.
#' @param counts The counts value of a worker or reference result: inline, a saved reference or NULL.
#' @param protein_column Active protein key of the table.
kitCountsHash <- function(store, output, counts, protein_column = "Protein.Group", resolve_saved = FALSE) {
    ns <- asNamespace("MultiScholaR")
    # resolve_saved (KIT-286 V4L repair): the Q-value step's handoff carries no counts element; its counts are the saved counts
    # product, read through summarizeSavedDIAFiltering (a hit on the product the compute half saved: nothing is recomputed).
    if (is.null(counts) && !isTRUE(resolve_saved)) return(NA_character_)
    if (is.null(counts) || get("isSavedWorkflowReference", ns)(counts)) {
        scope <- get("newWorkflowTableReadScope", ns)(store, output, reader = "arrow")
        on.exit(get("releaseWorkflowTableReadScope", ns)(scope), add = TRUE)
        counts <- get("summarizeSavedDIAFiltering", ns)(scope, NULL, protein_column, counts)
    }
    digest::digest(counts[c("summary", "runs", "proteins", "rows")], algo = "sha256")
}

#' Bytes of every top-level element of a value, by name, and the total (`object.size`), for the size bounds of
#' KIT-286 section 2.2 (the worker envelope 8,388,608; the 64 MiB products).
kitValueBytes <- function(value) {
    parts <- vapply(value, function(x) as.numeric(utils::object.size(x)), numeric(1))
    c(parts, TOTAL = as.numeric(utils::object.size(value)))
}

KIT286_WORKER_ENVELOPE_BYTES <- 8388608
KIT286_PRODUCT_BYTES <- 67108864
