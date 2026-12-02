# KIT-286: ONE measured run in its own fresh R process (started by driver.R, normally inside its own
# cgroup scope by run-scoped.sh). It opens a prepared store copy, takes a baseline, runs one operation, reads the
# process peak, and only afterwards fingerprints the output (so identity checking is not in the peak).
# PROVENANCE: copied from origin/kit-283 (commit 4a5d38be, docs/qa/workflow-execution/kit/kit-283/measure.R); the only
# extension is the counts hash (record$counts_sha256, from the result's counts without dependencies). WRITTEN, NOT RUN.
# Usage: Rscript docs/qa/workflow-execution/kit/kit-286/measure.R op=<op> store=<dir> out=<json> [backend=legacy|P14]
#   [mode=legacy|physical] [plant=none|refusal|failure|group_refusal]
# op: rollup   computeDIAReferencePrecursorRollup(manager, reference, backend)   (R/utils_workflow_dia_qc_rollup.R:1327)
#     filter   computeDIAReferenceSampleFilter(manager, reference, parameters, output_mode = mode)  (:1819)
#     plant_heap    allocate and release 1 GiB in R's heap (planted check a)
#     plant_extern  hold 1 GiB in a DuckDB in-memory table, outside R's heap (planted check a')
# plant=refusal|failure wraps the native/reference rollup call so it aborts with a refusal class / a plain error
# (planted checks c and the failure path); nothing in the package is edited.
source("docs/qa/workflow-execution/kit/kit-286/common.R")
main <- function() {
    a <- kitArgs()
    arg <- function(key) if (key %in% names(a)) a[[key]] else NULL
    op <- a[["op"]]
    out <- a[["out"]]
    plant <- arg("plant") %||% "none"
    stopifnot(op %in% c("rollup", "filter", "plant_heap", "plant_extern"), plant %in% c("none", "refusal", "failure", "group_refusal"))
    ns <- asNamespace("MultiScholaR")
    api <- function(name) get(name, ns)
    harness <- new.env(parent = ns)
    sys.source("tools/profiling/workflow_kit.R", harness)
    assign("kit286_events", character(), globalenv())
    assign("kit286_group", NA_character_, globalenv())
    # --- open the prepared store copy (as KIT-008's check does) ---
    manager <- reference <- NULL
    if (op %in% c("rollup", "filter")) {
        snapshot <- file.path(a[["store"]], ".workflow-entities")
        identity <- readSavedStoreIdentity(file.path(snapshot, "store.json"))
        manager <- newDIAStateAdapter(newWorkflowEntityStore(dirname(snapshot), identity$project_id,
            identity$workflow_id, max_cache_bytes = 0), reopen = TRUE)
        on.exit(closeDIAStateAdapter(manager), add = TRUE)
        manager$.context$reference_states <- TRUE
        reference <- getDIAStateReference(manager)
        # Which cursor path ran, and whether the input is a view (saved_table_codec.R:1888), per call.
        # Every event carries the group column of the cursor that opened it: a rollup opens a protein cursor and a
        # sample cursor (evidence and annotation columns are present), and the two take different paths.
        trace("openWorkflowTableGroups", print = FALSE, where = ns, tracer = quote({
            assign("kit286_group", group, globalenv())
            assign("kit286_events", c(get("kit286_events", globalenv()),
                paste0("groups:", group, ":view_null=", is.null(scope$view))), globalenv())
        }))
        trace("openWorkflowContiguousGroups", print = FALSE, where = ns, tracer = quote(assign("kit286_events",
            c(get("kit286_events", globalenv()), paste0("contiguous_path:", get("kit286_group", globalenv()))), globalenv())))
        trace("readWorkflowGroupCohortBlocks", print = FALSE, where = ns, tracer = quote(assign("kit286_events",
            c(get("kit286_events", globalenv()), paste0("cohort_read:", get("kit286_group", globalenv()))), globalenv())))
        if (plant == "refusal") trace("computeDIARelationalRollup", print = FALSE, where = ns,
            tracer = quote(cli::cli_abort("planted refusal", class = "dia_rollup_unavailable")))
        if (plant == "group_refusal") trace("rollUpPrecursorToPeptideHelper", print = FALSE, where = ns,
            tracer = quote(if (nrow(input_table) > 0L) cli::cli_abort("planted group refusal", class = "saved_entity_limit")))
        # (only a delivered group aborts: the zero-row template call before the cursor opens is unaffected)
        if (plant == "failure") trace("computeSavedWorkflowPrecursorRollup", print = FALSE, where = ns,
            tracer = quote(stop("planted failure")))
    }
    # --- baseline: after loading and opening, a full gc, then the heap and process counters are reset ---
    base_heap <- kitHeapMiB(gc(full = TRUE, reset = TRUE))
    before_reset <- kitProcStatus()
    cat(sprintf("baseline: VmHWM before reset %.3f GiB (planted check e: package load and store open only; no generation ran here)\n",
        before_reset[["VmHWM"]] / GiB))
    reset_ok <- kitResetPeak()
    base <- kitProcStatus()
    cat(sprintf("baseline: VmRSS %.3f GiB, VmHWM after reset %.3f GiB (reset %s), R heap in use %.1f MiB\n",
        base[["VmRSS"]] / GiB, base[["VmHWM"]] / GiB, if (reset_ok) "ok" else "FAILED", base_heap[["used"]]))
    # --- the operation ---
    status <- "completed"
    condition <- NULL
    value <- NULL
    planted <- list()
    started <- proc.time()[["elapsed"]]
    result <- tryCatch({
        if (op == "rollup") value <- computeDIAReferencePrecursorRollup(manager, reference, arg("backend"))
        if (op == "filter") value <- computeDIAReferenceSampleFilter(manager, reference,
            list(peptides_per_sample_cutoff = 1L, inclusion_list = character()), output_mode = arg("mode"))
        if (op == "plant_heap") {
            x <- numeric(GiB / 8)
            x[seq(1L, length(x), by = 512L)] <- 1
            planted$allocated_bytes <- GiB
            x <- NULL
        }
        if (op == "plant_extern") {
            con <- DBI::dbConnect(duckdb::duckdb())
            DBI::dbExecute(con, "CREATE TABLE planted AS SELECT random() AS x FROM range(134217728)")
            planted$allocated_bytes <- GiB
            planted$duckdb_rows <- DBI::dbGetQuery(con, "SELECT count(*) AS n FROM planted")$n
        }
        NULL
    }, error = function(e) e)
    seconds <- proc.time()[["elapsed"]] - started
    # --- peaks, read before anything else runs ---
    end <- kitProcStatus()
    heap <- kitHeapMiB(gc())
    cgroup <- kitCgroupPeak()
    if (inherits(result, "error")) {
        refused <- inherits(result, KIT286_REFUSAL_CLASSES)
        status <- if (refused) "refused" else "failed"
        condition <- list(class = paste(class(result), collapse = " > "), message = substr(conditionMessage(result), 1L, 500L))
    }
    record <- list(schema = "kit286.measure.v1", op = op, backend = arg("backend"), mode = arg("mode"), plant = plant,
        status = status, condition = condition, store = arg("store"), seconds = round(seconds, 2),
        # peak_kind: a refused or failed run reports the peak reached BEFORE it stopped; never a route figure.
        peak_kind = if (status == "completed") "complete" else paste0("before_", status),
        baseline_vmhwm_before_reset_bytes = before_reset[["VmHWM"]], baseline_vmrss_bytes = base[["VmRSS"]],
        vmhwm_bytes = end[["VmHWM"]], peak_above_baseline_bytes = end[["VmHWM"]] - base[["VmRSS"]],
        # END-OF-RUN values, not the composition at the peak.
        end_of_run_rss_anon_bytes = end[["RssAnon"]], end_of_run_rss_file_bytes = end[["RssFile"]],
        r_heap_baseline_mib = base_heap[["used"]], r_heap_max_used_mib = heap[["max_used"]],
        r_heap_peak_above_baseline_mib = heap[["max_used"]] - base_heap[["used"]],
        cgroup_memory_peak_bytes = as.numeric(cgroup), cgroup_reason = attr(cgroup, "reason"),
        cgroup_scoped = identical(Sys.getenv("KIT286_SCOPED"), "1"), peak_reset_ok = reset_ok,
        events = get("kit286_events", globalenv()), planted = planted)
    events <- get("kit286_events", globalenv())
    pathOf <- function(column) {
        if (paste0("contiguous_path:", column) %in% events) "contiguous" else
            if (paste0("cohort_read:", column) %in% events) "cohort" else "none_seen"
    }
    sample_column <- "Run"
    protein_column <- "Protein.Group"
    record$sample_cursor_path <- pathOf(sample_column)
    record$protein_cursor_path <- pathOf(protein_column)
    record$sample_cursor_view_null <- paste0("groups:", sample_column, ":view_null=TRUE") %in% events
    # --- identity of the output, after the peak was recorded ---
    if (status == "completed" && op %in% c("rollup", "filter")) {
        store <- manager$.context$store
        output <- if (op == "rollup") value$checkpoint$components$peptide_data else value$reference
        pages <- harness$kitFingerprintTablePages(store, output, api)
        scope <- newWorkflowTableReadScope(store, output)
        record$rows_out <- scope$metadata$rows
        record$columns_out <- scope$metadata$columns
        releaseWorkflowTableReadScope(scope)
        record$pages <- length(pages)
        record$page_hashes <- unname(pages)
        record$summary_sha256 <- digest::digest(value$summary, algo = "sha256")
        record$counts_sha256 <- kitCountsHash(store, output, value$counts, "Protein.Group")
        record$rows_in <- value$summary$input_precursor_rows %||% NA
        record$execution <- value$execution[intersect(names(value$execution), c("profile", "query_owner",
            "aggregation_frontend", "output_mode", "writer_backend"))]
    }
    jsonlite::write_json(record, out, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    cat(sprintf("measure %s %s%s: %s, %.1fs, VmHWM %.3f GiB (above baseline %.3f), heap +%.0f MiB, cgroup memory.peak %s (%s) [%s]\n",
        op, arg("backend") %||% arg("mode") %||% "", if (plant != "none") paste0(" plant=", plant) else "", status,
        seconds, record$vmhwm_bytes / GiB, record$peak_above_baseline_bytes / GiB, record$r_heap_peak_above_baseline_mib,
        if (is.na(record$cgroup_memory_peak_bytes)) "NA" else sprintf("%.3f GiB", record$cgroup_memory_peak_bytes / GiB),
        record$cgroup_reason, record$peak_kind))
    cat("events:", paste(record$events, collapse = " "), "\n")
    if (!is.null(condition)) cat("condition:", condition$class, "|", condition$message, "\n")
    invisible(record)
}
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
