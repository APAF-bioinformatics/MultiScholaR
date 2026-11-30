# KIT-285 step 8: ONE measured run in its own fresh R process (started by driver.R): the Windows port of KIT-283's measure.R.
# It opens a prepared store copy, takes a baseline, runs one operation, reads the process peaks, and only afterwards fingerprints the
# output. Usage: Rscript packaging/verify/k285-memory/measure.R op=<op> store=<dir> out=<json> [backend=P14] [mode=legacy|physical]
# op: rollup        computeDIAReferencePrecursorRollup(manager, reference, backend)   (the native rollup is backend P14)
#     filter        computeDIAReferenceSampleFilter(manager, reference, parameters, output_mode = mode)
#     plant_heap    allocate and release 1 GiB in R's heap (instrument check: seen by the peak working set AND by gc())
#     plant_extern  hold 1 GiB in a DuckDB in-memory table, outside R's heap (seen by the peak working set, NOT by gc())
source("packaging/verify/k285-memory/common.R")
main <- function() {
    a <- kitArgs()
    arg <- function(key) if (key %in% names(a)) a[[key]] else NULL
    op <- a[["op"]]
    out <- a[["out"]]
    stopifnot(op %in% c("rollup", "filter", "plant_heap", "plant_extern"))
    ns <- asNamespace("MultiScholaR")
    api <- function(name) get(name, ns)
    harness <- new.env(parent = ns)
    sys.source("tools/profiling/workflow_kit.R", harness)
    manager <- reference <- NULL
    if (op %in% c("rollup", "filter")) {
        snapshot <- file.path(a[["store"]], ".workflow-entities")
        identity <- readSavedStoreIdentity(file.path(snapshot, "store.json"))
        manager <- newDIAStateAdapter(newWorkflowEntityStore(dirname(snapshot), identity$project_id,
            identity$workflow_id, max_cache_bytes = 0), reopen = TRUE)
        on.exit(closeDIAStateAdapter(manager), add = TRUE)
        manager$.context$reference_states <- TRUE
        reference <- getDIAStateReference(manager)
    }
    # Baseline: after loading and opening, a full gc; the peak counters cannot be reset, so the peak reached by now is recorded too.
    base_heap <- kitHeapMiB(gc(full = TRUE, reset = TRUE))
    base <- kitProcMemory()
    cat(sprintf("baseline: wset %.3f GiB, peak_wset %.3f GiB, pagefile %.3f GiB, peak_pagefile %.3f GiB, R heap in use %.1f MiB (package load and store open only; no generation ran here)\n",
        base[["wset"]] / GiB, base[["peak_wset"]] / GiB, base[["pagefile"]] / GiB, base[["peak_pagefile"]] / GiB, base_heap[["used"]]))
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
    end <- kitProcMemory()
    heap <- kitHeapMiB(gc())
    if (inherits(result, "error")) {
        refused <- inherits(result, KIT285_REFUSAL_CLASSES)
        status <- if (refused) "refused" else "failed"
        condition <- list(class = paste(class(result), collapse = " > "), message = substr(conditionMessage(result), 1L, 500L))
    }
    record <- list(schema = "kit285.measure.v1", op = op, backend = arg("backend"), mode = arg("mode"), status = status,
        condition = condition, store = arg("store"), seconds = round(seconds, 2),
        peak_kind = if (status == "completed") "complete" else paste0("before_", status),
        baseline_wset_bytes = base[["wset"]], baseline_peak_wset_bytes = base[["peak_wset"]],
        baseline_pagefile_bytes = base[["pagefile"]], baseline_peak_pagefile_bytes = base[["peak_pagefile"]],
        peak_wset_bytes = end[["peak_wset"]], peak_pagefile_bytes = end[["peak_pagefile"]],
        peak_wset_above_baseline_bytes = end[["peak_wset"]] - base[["wset"]],
        peak_pagefile_above_baseline_bytes = end[["peak_pagefile"]] - base[["pagefile"]],
        # The peak counter cannot be reset: when it did not rise above the load-time peak, the figure above is an upper bound.
        peak_hidden = end[["peak_wset"]] <= base[["peak_wset"]],
        r_heap_baseline_mib = base_heap[["used"]], r_heap_max_used_mib = heap[["max_used"]],
        r_heap_peak_above_baseline_mib = heap[["max_used"]] - base_heap[["used"]], planted = planted)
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
        record$rows_in <- value$summary$input_precursor_rows %||% NA
        record$execution <- value$execution[intersect(names(value$execution), c("profile", "query_owner",
            "aggregation_frontend", "output_mode", "writer_backend"))]
    }
    jsonlite::write_json(record, out, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    cat(sprintf("measure %s %s: %s, %.1fs, peak_wset %.3f GiB (above baseline %.3f%s), peak_pagefile %.3f GiB (above baseline %.3f), R heap +%.0f MiB [%s]\n",
        op, arg("backend") %||% arg("mode") %||% "", status, seconds, record$peak_wset_bytes / GiB,
        record$peak_wset_above_baseline_bytes / GiB, if (record$peak_hidden) ", HIDDEN by the load-time peak" else "",
        record$peak_pagefile_bytes / GiB, record$peak_pagefile_above_baseline_bytes / GiB, record$r_heap_peak_above_baseline_mib, record$peak_kind))
    if (!is.null(condition)) cat("condition:", condition$class, "|", condition$message, "\n")
    if (status == "completed" && op %in% c("rollup", "filter")) cat("page_hash:", digest::digest(record$page_hashes, algo = "sha256"),
        "pages", record$pages, "summary", record$summary_sha256, "writer", paste(unlist(record$execution), collapse = "/"), "\n")
    invisible(record)
}
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
