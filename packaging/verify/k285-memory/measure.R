# KIT-285 step 8: ONE measured run in its own fresh R process (started by driver.R): the Windows port of KIT-283's measure.R.
# It opens a prepared store copy, takes a baseline, runs one operation, reads the process peaks, and only afterwards fingerprints the
# output. Usage: Rscript packaging/verify/k285-memory/measure.R op=<op> store=<dir> out=<json> [backend=P14] [mode=legacy|physical]
# plant=refusal|failure (rollup only): a planted refusal / plain failure inside the route, recorded as refused / failed.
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
        # Planted checks (K285I-06; nothing in the package is edited): a refusal and a plain failure inside the route.
        plant <- arg("plant") %||% "none"
        if (plant == "refusal") trace("computeDIARelationalRollup", print = FALSE, where = ns,
            tracer = quote(cli::cli_abort("planted refusal", class = "dia_rollup_unavailable")))
        if (plant == "failure") trace("computeSavedWorkflowPrecursorRollup", print = FALSE, where = ns,
            tracer = quote(stop("planted failure")))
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
    record <- list(schema = "kit285.measure.v1", op = op, backend = arg("backend"), mode = arg("mode"), plant = arg("plant") %||% "none", status = status,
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
    # The in-run sum() check runs AFTER the record is written, so that nothing in it can lose the measurement.
    if (status == "completed" && op == "rollup") {
        store <- manager$.context$store
        output <- value$checkpoint$components$peptide_data
        # K285I-04: exactness on THIS platform, outside the peak: the rollup's sums for the groups of the first run, recomputed with R's own
        # sum() on the main thread in stored order, compared bit for bit. (The inputs of two platforms may differ in their last bits, so
        # exactness at scale is judged here, not against another platform's stores.)
        check <- tryCatch({
            input_ref <- readDIAStateMetadata(manager, reference)$data$components$peptide_data
            page <- function(ref, offset, limit) {
                sc <- newWorkflowTableReadScope(store, ref, reader = "fastduckdb")
                on.exit(releaseWorkflowTableReadScope(sc), add = TRUE)
                readSavedWorkflowTable(store, ref, sc$metadata$columns, offset = offset, limit = limit,
                    max_columns = max(64L, length(sc$metadata$columns)), scope = sc)$data
            }
            out_page <- page(output, 0L, 400L)
            need_out <- c("Run", "Protein.Group", "Stripped.Sequence", "Peptide.RawQuantity", "Peptide.Normalised")
            if (!all(need_out %in% names(out_page))) stop("output columns: ", paste(names(out_page), collapse = ","))
            first_run <- out_page$Run[[1L]]
            pieces <- list()
            offset <- 0L
            repeat {
                part <- page(input_ref, offset, 10000L)
                if (!nrow(part)) break
                pieces[[length(pieces) + 1L]] <- part[part$Run == first_run, , drop = FALSE]
                if (any(part$Run != first_run)) break
                offset <- offset + 10000L
            }
            input <- do.call(rbind, pieces)
            target <- out_page[out_page$Run == first_run, , drop = FALSE]
            target <- target[seq_len(min(200L, nrow(target))), , drop = FALSE]
            raw_bad <- norm_bad <- 0L
            for (i in seq_len(nrow(target))) {
                rows <- input[input$Run == first_run & input$Protein.Group == target$Protein.Group[[i]] &
                    input$Stripped.Sequence == target$Stripped.Sequence[[i]], , drop = FALSE]
                if (".multischolar_order" %in% names(rows)) rows <- rows[order(rows$.multischolar_order), , drop = FALSE]
                # The rollup sums the OBSERVED precursors (the generator makes 2 to 12 percent of the quantities missing); none observed gives a missing value.
                observed <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
                raw_bad <- raw_bad + !identical(observed(rows$Precursor.Quantity), target$Peptide.RawQuantity[[i]])
                norm_bad <- norm_bad + !identical(observed(rows$Precursor.Normalised), target$Peptide.Normalised[[i]])
            }
            list(groups = nrow(target), raw_mismatches = raw_bad, normalised_mismatches = norm_bad)
        }, error = function(e) list(unavailable = substr(conditionMessage(e), 1L, 300L)))
        cat("sum_check:", tryCatch(if (!is.null(check$unavailable)) paste("unavailable:", check$unavailable) else
            sprintf("%d groups of the first run recomputed with sum(): %d raw and %d normalised mismatches", check$groups, check$raw_mismatches,
                check$normalised_mismatches), error = function(e) paste("unprintable:", conditionMessage(e))), "\n")
    }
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
