# KIT-316, on-disk audit F-03 (tickets/kit/audits/AUDIT-ONDISK-20261205.md): the peak memory of the diagnostics action
# before and after a run, both parts, at the size of the KIT-086 large journey (200 samples, 20,000 features per assay,
# two assays, 30 % of the features with 15 % of their values missing), beside the peak of the RUV step it explains.
#   Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_action_memory.R <out dir>
# From the repository root with the package loadable. One process, the lipidomics route: a session owner on a
# temporary project (the fixture of the route's tests, `lipidDeclarationsOwner`), the RUV step as the worker runs it
# (`runWorkflowOmicsReferenceRuv`: supplied controls, 900 per assay measured in every sample, k = 1) and the worker's
# action `lipid_ruv_diagnostics` called as the in-process route calls it (`runWorkflowOmicsPublicationInProcess`), before
# the run and after it: the cheap part, the shuffle part as the tab requests it and the shuffle part as the analyst's
# "Compute" requests it (no size limit, no automatic deadline). Before the run no count estimate is saved, so "Compute"
# there runs a fresh shuffle inside the action (coordinator, 2026-12-05, ledger VAL-628); after the run the action reads
# the estimate the run saved. `d3_saved_estimate` in the statuses says which of the two a step did.
# Peaks, per step: the process's resident memory, highest since the reset before the step (VmHWM of /proc/self/status
# after "5" is written to /proc/self/clear_refs; `rss_reset` says whether that reset took), with the resident memory at
# the reset beside it, and R's own: what R holds in use at the reset (gc, after a full collection) and the highest it
# used since. The generated object is removed before the steps, so what is resident at a reset is the loaded package,
# the open store and whatever the process still holds of the steps before.
# Writes <out dir>/k316-action-memory.tsv: step, seconds, rss_start_mb, rss_peak_mb, rss_reset, gc_start_mb, gc_peak_mb,
# status.
# Generated data; seconds, megabytes and statuses only: no diagnostic value is written. Not counted evidence.
args <- commandArgs(TRUE)
if (length(args) < 1L) stop("usage: Rscript k316_action_memory.R <out dir>")
out_dir <- args[[1L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
logger::log_threshold(logger::FATAL)
`%||%` <- function(a, b) if (is.null(a)) b else a
options(MultiScholaR.ruv_design_panel = TRUE)
source("tests/testthat/helper-workflow-omics-owner.R")
source("tests/testthat/helper-workflow-lipid-declarations.R")

quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}
statusField <- function(field) {
    line <- grep(paste0("^", field, ":"), readLines("/proc/self/status", warn = FALSE), value = TRUE)
    if (length(line)) as.numeric(gsub("[^0-9]", "", line[[1L]])) / 1024 else NA_real_
}
rows <- list()
# One step: the reset, the step, its seconds and peaks; an error is recorded (its digits masked) and stops nothing.
measured <- function(step, compute) {
    at_reset <- gc(reset = TRUE, full = TRUE)
    reset <- tryCatch({ writeLines("5", "/proc/self/clear_refs"); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
    start <- statusField("VmRSS")
    started <- proc.time()[["elapsed"]]
    value <- tryCatch(compute(), error = function(e) e)
    seconds <- proc.time()[["elapsed"]] - started
    peak <- statusField("VmHWM")
    used <- gc(full = FALSE)
    status <- if (inherits(value, "error")) paste("error:", gsub("[0-9]", "#", gsub("[\t\r\n]+", " ", conditionMessage(value)))) else
        if (is.character(value)) paste(value, collapse = ",") else "ok"
    rows[[length(rows) + 1L]] <<- data.frame(step = step, seconds = round(seconds, 1), rss_start_mb = round(start), rss_peak_mb = round(peak),
        rss_reset = reset, gc_start_mb = round(sum(at_reset[, 2L])), gc_peak_mb = round(sum(used[, ncol(used)])), status = status,
        stringsAsFactors = FALSE)
    utils::write.table(do.call(rbind, rows), file.path(out_dir, "k316-action-memory.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("%-50s %8.1f s  rss %6.0f -> %6.0f MB  gc %6.0f -> %6.0f MB  %s\n", step, seconds, start, peak, sum(at_reset[, 2L]),
        sum(used[, ncol(used)]), status))
    if (inherits(value, "error")) NULL else value
}

# ---- the object: KIT-086's large size and its declared pattern of missing values (memory-parts.R), two assays ----------
set.seed(20261205L)
n <- 200L; p <- 20000L
design <- data.frame(Sample_ID = sprintf("S%03d", seq_len(n)), group = rep(c("A", "B"), length.out = n), stringsAsFactors = FALSE)
listed <- character()
tables <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
    base <- stats::rnorm(p, 15, 1.8)
    y <- outer(base, rep(0, n), "+") + matrix(rep(stats::rnorm(n, 0, 0.3), each = p), p, n) + matrix(stats::rnorm(n * p, 0, 0.3), p, n)
    dimnames(y) <- list(sprintf("%s_f%05d", assay, seq_len(p)), design$Sample_ID)
    for (f in order(base)[seq_len(round(p * 0.3))]) y[f, sample.int(n, round(n * 0.15))] <- NA_real_
    listed <<- c(listed, rownames(y)[order(-base)[seq_len(900L)]])          # measured in every sample
    table <- tibble::as_tibble(as.data.frame(y, check.names = FALSE))
    table <- tibble::add_column(table, database_identifier = rownames(y), .before = 1L)
    tibble::add_column(table, name = rownames(y), .after = 1L)
})
object <- methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier",
    annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
object@args[[QC_PROTECTED_ARGS_KEY]] <- listed
binding <- omicsDeclarationBindings()$lipidomics
fixture <- measured("project and the state before the run", function() {
    fixture <- quiet(lipidDeclarationsOwner(file.path(tempdir(), "k316-action-memory"), object = object))
    fixture$object <- NULL
    fixture
})
if (is.null(fixture)) stop("the project could not be made")
owner <- fixture$owner
config <- fixture$workflow$config_list
rm(object, tables)

# ---- the diagnostics before the run, the RUV step, the diagnostics after it -------------------------------------------
# The action, then (outside the measured step) the controller's acceptance of its product; the statuses of the part.
action <- function(stage, part, requested) {
    display <- NULL
    step <- sprintf("diagnostics %s the run, %s%s", stage, part, if (requested) ", requested" else "")
    done <- measured(step, function() {
        display <<- quiet(runWorkflowOmicsPublicationInProcess(binding, owner, "lipid_ruv_diagnostics",
            list(stage = stage, part = part, requested = requested, control_ids = listed, offset = 0), list()))
        if (!is.null(display$message)) stop(display$message)
        "ok"
    })
    if (is.null(done)) return(invisible(NULL))
    product <- quiet(acceptRuvDiagnosticsProduct(owner, display))
    for (assay in names(product$assays)) {
        entries <- Filter(is.list, product$assays[[assay]])
        statuses <- vapply(entries, function(d) as.character(d$status %||% "absent")[[1L]], character(1L))
        if (!is.null(entries$d3$saved_estimate)) statuses <- c(statuses, d3_saved_estimate = as.character(isTRUE(entries$d3$saved_estimate)))
        cat(sprintf("    %s: %s\n", assay, paste(names(statuses), statuses, sep = "=", collapse = " ")))
        rows[[length(rows)]]$status <<- paste(c(if (!identical(rows[[length(rows)]]$status, "ok")) rows[[length(rows)]]$status,
            sprintf("%s: %s", assay, paste(names(statuses), statuses, sep = "=", collapse = " "))), collapse = "; ")
    }
    utils::write.table(do.call(rbind, rows), file.path(out_dir, "k316-action-memory.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    invisible(NULL)
}
action("before", "cheap", FALSE)
action("before", "shuffle", FALSE)
action("before", "shuffle", TRUE)
ran <- measured("RUV step (supplied controls, k = 1)", function() {
    quiet(runWorkflowOmicsReferenceRuv(binding, owner, list(ruv_design = "supplied_controls", ruv_grouping_variable = "group", ruv_k = 1L,
        ruv_k_rule = "user", ruv_k_seed = NULL, ruv_control_ids = listed), config))
    "ok"
})
if (!is.null(ran)) {
    action("after", "cheap", FALSE)
    action("after", "shuffle", FALSE)
    action("after", "shuffle", TRUE)
}
quiet(closeDIAStateAdapter(owner))
cat("k316 action memory finished\n")
