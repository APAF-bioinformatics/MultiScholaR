# KIT-286 section 6.2 item 3: the chain of DIA steps from the Q-value step, one step per fresh R process.
# WRITTEN, NOT RUN (the size series J0 to J3 is sent after ticket r1.2 and the auditor's word). Every assumption that
# the first small lifecycle run must prove is listed at the end of this header.
#
# Usage (driver, one chain on a prepared store):
#   Rscript docs/qa/workflow-execution/kit/kit-286/chain.R role=driver route=DIA|DIA_LIMPA store=<store dir>
#       out=<dir> launch=inprocess|managed [work=<dir>] [stop_after=<operation>]
#   (the driver copies the store to <work>, runs the steps in order on that one copy, each step in its own process
#   inside its own cgroup scope (run-scoped.sh), and writes <out>/steps.tsv after every step.)
# The step role is started by the driver: role=step op=<operation> store=<dir> params=<rds> out=<json> launch=...
#
# Steps (the GUI's order, tests/testdata/gui-entry/prot_dia.json and prot_dia_limpa.json):
#   DIA:        peptide_qvalue_filter, peptide_protein_evidence_filter, precursor_rollup, peptide_intensity_filter,
#               minimum_peptides_per_sample, peptide_replicate_filter, peptide_imputation, protein_iq_rollup
#   DIA_LIMPA:  peptide_qvalue_filter, precursor_rollup, peptide_log2_matrix, peptide_accession_cleanup,
#               protein_dpc_quant
# The chain stops at the IQ rollup (DIA) or the DPC quantification (DIA_LIMPA); the steps after it (normalisation,
# differential analysis) are NOT in this script (the ticket's "reaches differential analysis" is open, see the hand-back).
#
# launch=inprocess: the frozen request goes through workflowWorkerMain in this process, then acceptWorkflowActionResult
#   and resumeWorkflowAction on a controller without an application (tests/testthat/helper-workflow-omics-worker.R:10-73).
#   It exercises the worker code and the 8 MiB envelope; the process peak and seconds are the step's own.
# launch=managed: the plain launcher of hosted runners (audit K286-19 (2)): WorkflowExecutionApplication with
#   workflowProcessApplicationConfig(dir, diagnostic = FALSE, port = 0L), newWorkflowExecutionController,
#   beginWorkflowGUIAction, runWorkflowAction, a pollWorkflowAction loop and resumeWorkflowAction
#   (tests/testthat/test-workflow-execution-process.R:366-440). The worker is a separate process with the product's
#   policy (1,800 s deadline, 16 GiB memory_max as a number handed to the step). The plain launcher records NO memory
#   (R/utils_workflow_execution.R:1851-1852), so this process's peak is the controller's only; the cgroup scope of
#   run-scoped.sh (controller plus worker) is the memory reading, as in KIT-283. The systemd worker (its cgroup cap,
#   early stop, RuntimeMaxSec) is laptop-only and is NOT exercised.
#
# Per step it records: seconds, peak above baseline (VmHWM minus the baseline VmRSS, peak reset after open), the
# handoff file's bytes and every top-level element of the worker's result by name against 8,388,608 (the envelope) and
# 64 MiB, the output table's rows against the group index bounds (25,165,824 rows; 20 * rows + 33,554,432 > 536,870,912),
# the counts hash (summary, runs, proteins, rows; not dependencies), the page hashes of the output table and, for a
# refused or failed step, the condition's class and its text.
#
# ASSUMPTIONS the lifecycle proof must show (an instrument defect, not a result, if one fails; VAL-54):
#   1. The parameters below are accepted by the validators (R/utils_workflow_execution.R:2487-2660) and the synthetic
#      design carries the columns "group" and "replicates".
#   2. A DIA step accepted with no completion_context commits as the GUI's does (omicsWorkerAction passes one for
#      omics steps only).
#   3. testthat::local_mocked_bindings works outside a test for finishWorkflowExecutionJob (the in-process launch).
#   4. For the managed launch, experiment_paths = list(source_dir = <dir>) is enough for the peptide and protein steps'
#      publication (the fixture's context); a step that publishes figures may need the project's output directories.
#   5. IQ needs no working-directory parameter in the managed launch (peptide_qc_dir, protein_qc_dir are optional).
source("docs/qa/workflow-execution/kit/kit-286/common.R")

CHAIN_SCRIPT <- file.path(KIT286_DIR, "chain.R")
WRAPPER <- file.path(KIT286_DIR, "run-scoped.sh")

chainSteps <- function(route) {
    qvalue <- list(operation = "peptide_qvalue_filter", parameters = list(qvalue_threshold = 0.01,
        global_qvalue_threshold = 0.01, global_pg_qvalue_threshold = 0.01, proteotypic_only = TRUE,
        confidence_provenance_mode = "diann_main_report"))
    rollup <- list(operation = "precursor_rollup", parameters = list())
    if (route == "DIA_LIMPA") return(list(qvalue, rollup,
        list(operation = "peptide_log2_matrix", parameters = list()),
        list(operation = "peptide_accession_cleanup", parameters = list(delimiter = ";", aggregation_method = "sum")),
        list(operation = "protein_dpc_quant", parameters = list(engine = "fastlimpadpc", dpc_slope = 0.8, chunk = 1000))))
    list(qvalue,
        list(operation = "peptide_protein_evidence_filter", parameters = list(num_peptides_per_protein_thresh = 1,
            num_peptidoforms_per_protein_thresh = 2)),
        rollup,
        list(operation = "peptide_intensity_filter", parameters = list(strict_mode = FALSE, min_reps_per_group = 2,
            min_groups = 2, peptides_intensity_cutoff_percentile = 1, grouping_variable = "group")),
        list(operation = "minimum_peptides_per_sample", parameters = list(peptides_per_sample_cutoff = 1L,
            inclusion_list = character())),
        list(operation = "peptide_replicate_filter", parameters = list(replicate_group_column = "replicates")),
        list(operation = "peptide_imputation", parameters = list(proportion_missing_values = 0.5, skip = FALSE)),
        list(operation = "protein_iq_rollup", parameters = list()))
}

#' The condition's class and text, or NULL.
conditionRecord <- function(error) list(class = paste(class(error), collapse = " > "),
    message = substr(conditionMessage(error), 1L, 800L))

# --- one step, in this fresh process -------------------------------------------------------------------------------
stepMain <- function() {
    a <- kitArgs()
    op <- a[["op"]]
    launch <- a[["launch"]]
    stopifnot(launch %in% c("inprocess", "managed"))
    parameters <- readRDS(a[["params"]])
    ns <- asNamespace("MultiScholaR")
    harness <- new.env(parent = ns)
    sys.source("tools/profiling/workflow_kit.R", harness)
    snapshot <- file.path(a[["store"]], ".workflow-entities")
    identity <- readSavedStoreIdentity(file.path(snapshot, "store.json"))
    store <- newWorkflowEntityStore(dirname(snapshot), identity$project_id, identity$workflow_id, max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, reopen = TRUE)
    manager$.context$reference_states <- TRUE
    on.exit(closeDIAStateAdapter(manager), add = TRUE)
    base_heap <- kitHeapMiB(gc(full = TRUE, reset = TRUE))
    reset_ok <- kitResetPeak()
    base <- kitProcStatus()
    started <- proc.time()[["elapsed"]]
    handoff <- NULL
    accepted <- NULL
    paths <- NULL
    result <- tryCatch({
        if (launch == "inprocess") {
            testthat::local_mocked_bindings(finishWorkflowExecutionJob = function(...) invisible(NULL), .package = "MultiScholaR")
            controller <- WorkflowExecutionController$new()
            controller$manager <- manager
            controller$pid <- Sys.getpid()
            controller$lease <- filelock::lock(tempfile(fileext = ".lock"))
            controller$control <- list(schema = 1L, incarnation = store$identity$incarnation, generation = 1L,
                controller_id = "kit286-chain")
            store$execution_owner <- controller
            id <- paste0("wfx-", substr(digest::digest(list(tempfile(), op), algo = "sha256"), 1L, 32L))
            paths <- workflowExportPaths(store$directory, id)
            token <- list(request_id = id, incarnation = store$identity$incarnation,
                expected_head = workflowExecutionHead(store)$entity_id, generation = 1L, controller_id = "kit286-chain")
            writeWorkflowExecutionMessage(file.path(paths$request_dir, "publication-context.rds"),
                list(experiment_label = "kit286", experiment_paths = list(source_dir = dirname(store$directory)),
                    omic_type = "proteomics"))
            writeWorkflowExportJournal(paths, list(schema = "multischolar.workflow_action.v1", request_id = id,
                status = "admitting", expected_head = token$expected_head, token_hash = digest::digest(token, algo = "sha256")))
            request <- list(schema = 1L, build = workflowExecutionBuildIdentity(), operation = op,
                input_references = list(state = getDIAStateReference(manager)), parameters = parameters, token = token,
                owner = store$identity, project_root = dirname(store$directory), directory = paths$request_dir,
                config = list(mode = "adapters"), worker_cap = 12 * 1024^3)
            request_file <- file.path(paths$request_dir, "request.rds")
            writeWorkflowExecutionMessage(request_file, request)
            withr::with_envvar(c(MULTISCHOLAR_WORKFLOW_WORKER = "1"), suppressWarnings(suppressMessages(
                utils::capture.output(try(workflowWorkerMain(c(request_file, digest::digest(file = request_file,
                    algo = "sha256"))), silent = TRUE)))))
            handoff <- readRDS(file.path(paths$request_dir, "worker-result.rds"))
            if (!identical(handoff$status, "complete")) stop(handoff$error %||% "the worker did not complete")
            controller$job <- list(request = list(token = token, operation = op, config = list(mode = "adapters"),
                parameters = parameters), paths = paths)
            acceptWorkflowActionResult(controller, handoff[c("schema", "status", "token", "result")])
            accepted <- resumeWorkflowAction(controller, id)
        } else {
            directory <- tempfile("application-", tmpdir = dirname(store$directory))
            dir.create(directory)
            application <- WorkflowExecutionApplication$new()
            application$config <- workflowProcessApplicationConfig(directory, diagnostic = FALSE, port = 0L)
            application$pid <- Sys.getpid()
            stopifnot(checkWorkflowApplication(application))
            owner <- newWorkflowExecutionController(manager, application)
            on.exit(closeWorkflowExecutionController(owner), add = TRUE)
            reservation <- beginWorkflowGUIAction(application, manager, op, list(experiment_label = "kit286",
                experiment_paths = list(source_dir = dirname(store$directory)), omic_type = "proteomics"))
            id <- runWorkflowAction(op, list(state = getDIAStateReference(manager)), parameters, owner,
                reservation = reservation)
            paths <- owner$job$paths
            repeat {
                done <- pollWorkflowAction(owner)
                if (!done$status %in% c("admitting", "running")) break
                Sys.sleep(1)
            }
            if (!identical(done$status, "complete")) stop(structure(class = c("kit286_step_status", "error", "condition"),
                list(message = paste0("managed step ended ", done$status, ": ", done$error %||% ""), call = NULL)))
            handoff <- readRDS(file.path(paths$request_dir, "worker-result.rds"))
            accepted <- resumeWorkflowAction(owner, id)
        }
        NULL
    }, error = function(e) e)
    seconds <- proc.time()[["elapsed"]] - started
    end <- kitProcStatus()
    heap <- kitHeapMiB(gc())
    cgroup <- kitCgroupPeak()
    status <- "completed"
    condition <- NULL
    if (inherits(result, "error")) {
        status <- if (inherits(result, KIT286_REFUSAL_CLASSES)) "refused" else "failed"
        condition <- conditionRecord(result)
    }
    record <- list(schema = "kit286.chain-step.v1", operation = op, launch = launch, status = status, condition = condition,
        seconds = round(seconds, 2), peak_reset_ok = reset_ok,
        baseline_vmrss_bytes = base[["VmRSS"]], vmhwm_bytes = end[["VmHWM"]],
        peak_above_baseline_bytes = end[["VmHWM"]] - base[["VmRSS"]],
        r_heap_peak_above_baseline_mib = heap[["max_used"]] - base_heap[["used"]],
        cgroup_memory_peak_bytes = as.numeric(cgroup), cgroup_reason = attr(cgroup, "reason"),
        envelope_bound_bytes = KIT286_WORKER_ENVELOPE_BYTES, product_bound_bytes = KIT286_PRODUCT_BYTES)
    if (!is.null(handoff) && !is.null(paths)) {
        file <- file.path(paths$request_dir, "worker-result.rds")
        record$handoff_file_bytes <- file.size(file)
        record$worker_value_bytes <- as.list(kitValueBytes(handoff$result))
        record$worker_value_max_element_bytes <- max(unlist(record$worker_value_bytes[setdiff(names(record$worker_value_bytes), "TOTAL")]))
    }
    # --- identity and sizes of the output, after the peak was recorded ---
    if (status == "completed" && !is.null(handoff$result$reference)) {
        output <- handoff$result$reference
        scope <- newWorkflowTableReadScope(store, output)
        record$rows_out <- scope$metadata$rows
        record$group_index_rows_bound <- 25165824
        record$group_index_bytes_term <- 20 * scope$metadata$rows + 33554432
        releaseWorkflowTableReadScope(scope)
        record$page_hash_sha256 <- digest::digest(unname(harness$kitFingerprintTablePages(store, output,
            function(name) get(name, ns))), algo = "sha256")
        record$counts_sha256 <- tryCatch(kitCountsHash(store, output, handoff$result$counts, "Protein.Group"),
            error = function(e) NA_character_)
    }
    jsonlite::write_json(record, a[["out"]], auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    cat(sprintf("chain-step %s [%s]: %s, %.1fs, VmHWM above baseline %.3f GiB, worker value max element %s bytes\n",
        op, launch, status, seconds, record$peak_above_baseline_bytes / GiB,
        format(record$worker_value_max_element_bytes %||% NA)))
    if (!is.null(condition)) cat("condition:", condition$class, "|", condition$message, "\n")
    invisible(record)
}

# --- the chain, in the driver --------------------------------------------------------------------------------------
cell <- function(x) if (is.null(x) || !length(x)) NA else x[[1L]]

driverMain <- function() {
    a <- kitArgs()
    route <- a[["route"]]
    launch <- a[["launch"]]
    out_dir <- a[["out"]]
    stopifnot(route %in% c("DIA", "DIA_LIMPA"), launch %in% c("inprocess", "managed"), dir.exists(a[["store"]]))
    work <- if ("work" %in% names(a)) a[["work"]] else file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "kit286-chain")
    copy <- file.path(work, paste0("chain-", route, "-", launch))
    dir.create(file.path(out_dir, "steps"), recursive = TRUE)
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    stopifnot(!dir.exists(copy), identical(system2("cp", c("-a", "--reflink=auto", shQuote(a[["store"]]), shQuote(copy))), 0L))
    rscript <- file.path(R.home("bin"), "Rscript")
    scope <- if (identical(Sys.getenv("KIT286_SCOPE"), "1")) "1" else "0"
    steps <- chainSteps(route)
    if ("stop_after" %in% names(a)) steps <- steps[seq_len(match(a[["stop_after"]], vapply(steps, `[[`, "", "operation")))]
    rows <- list()
    for (i in seq_along(steps)) {
        step <- steps[[i]]
        id <- sprintf("%s_%s_%02d_%s", route, launch, i, step$operation)
        params <- file.path(work, paste0(id, ".params.rds"))
        saveRDS(step$parameters, params)
        json <- file.path(out_dir, "steps", paste0(id, ".json"))
        log <- file.path(out_dir, "steps", paste0(id, ".log"))
        started <- proc.time()[["elapsed"]]
        exit <- system2("bash", c(WRAPPER, rscript, "--vanilla", CHAIN_SCRIPT, "role=step", paste0("op=", step$operation),
            paste0("store=", copy), paste0("params=", params), paste0("out=", json), paste0("launch=", launch)),
            stdout = log, stderr = log, env = paste0("KIT286_SCOPE=", scope))
        wall <- proc.time()[["elapsed"]] - started
        cat(grep("^(chain-step|condition)", readLines(log, warn = FALSE), value = TRUE), sep = "\n")
        m <- if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
        rows[[i]] <- data.frame(step = i, operation = step$operation, route = route, launch = launch, exit = exit,
            status = cell(m$status) %||% "no_result", seconds = cell(m$seconds), wall_seconds = round(wall, 1),
            peak_above_baseline_gib = cell(m$peak_above_baseline_bytes) / GiB,
            cgroup_memory_peak_gib = cell(m$cgroup_memory_peak_bytes) / GiB, cgroup_reason = cell(m$cgroup_reason),
            handoff_file_bytes = cell(m$handoff_file_bytes), worker_value_max_element_bytes = cell(m$worker_value_max_element_bytes),
            worker_value_total_bytes = cell(m$worker_value_bytes$TOTAL), envelope_bound_bytes = KIT286_WORKER_ENVELOPE_BYTES,
            rows_out = cell(m$rows_out), group_index_bytes_term = cell(m$group_index_bytes_term),
            counts_sha256 = cell(m$counts_sha256), page_hash_sha256 = cell(m$page_hash_sha256),
            condition_class = cell(m$condition$class), condition_message = cell(m$condition$message),
            stringsAsFactors = FALSE)
        utils::write.table(do.call(rbind, rows), file.path(out_dir, "steps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        # A refused or failed step ends the chain: the next step has no accepted input.
        if (!identical(rows[[i]]$status, "completed")) break
    }
    unlink(copy, recursive = TRUE)
    invisible(rows)
}

`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x)) y else x
role <- kitArgs()[["role"]]
stopifnot(role %in% c("driver", "step"))
main <- if (role == "driver") driverMain else stepMain
environment(main) <- new.env(parent = asNamespace("MultiScholaR"))
main()
