# Test instrumentation only: sourced by a test-only line added to the INSTALLED entry.R. Wraps a few package
# functions so that every start, stop and error of a managed step is written to a file. No behaviour is changed.
local({
    file <- Sys.getenv("UX_TRACE_FILE")
    if (!nzchar(file)) return(invisible(NULL))
    ns <- loadNamespace("MultiScholaR")
    put <- function(...) try(cat(format(Sys.time(), "%H:%M:%OS3"), " ", paste0(...), "\n", sep = "", file = file,
        append = TRUE), silent = TRUE)
    one <- function(x) paste(substr(gsub("[\r\n]+", " ", paste(format(x), collapse = " ")), 1L, 400L))
    keep <- function(job, config, when) {
        to <- paste0(file, "-units"); dir.create(to, showWarnings = FALSE)
        put("job ", when, " unit=", job$worker_unit, " stage=", one(job$stage), " root=", config$root,
            " request_dir=", job$paths$request_dir, " error=", one(job$error))
        short <- substr(sub("^.*-w", "", job$worker_unit), 1L, 12L)
        log <- file.path(config$root, paste0("worker-", job$worker_unit, ".log"))
        if (file.exists(log)) file.copy(log, file.path(to, paste0("worker-", short, ".log")), overwrite = TRUE)
        put("job ", when, " worker log bytes=", one(file.size(log)), " files in request dir: ",
            one(paste(list.files(job$paths$request_dir), collapse = ",")))
        result <- file.path(job$paths$request_dir, "worker-result.rds")
        if (file.exists(result)) {
            value <- tryCatch(readRDS(result), error = function(e) NULL)
            put("job ", when, " worker-result status=", one(value$status), " error=", one(value$error))
        }
    }
    wrap <- function(name, before = NULL, after = NULL) {
        original <- get(name, ns)
        wrapped <- function(...) {
            put(name, " >")
            if (!is.null(before)) tryCatch(before(...), error = function(e) put(name, " (trace before) ", conditionMessage(e)))
            value <- withCallingHandlers(original(...),
                error = function(e) put(name, " ERROR ", one(conditionMessage(e))),
                warning = function(w) put(name, " WARNING ", one(conditionMessage(w))))
            put(name, " <")
            if (!is.null(after)) tryCatch(after(value, ...), error = function(e) put(name, " (trace after) ", conditionMessage(e)))
            value
        }
        tryCatch({ utils::assignInNamespace(name, wrapped, ns = "MultiScholaR"); put("wrapped ", name) },
            error = function(e) put("not wrapped ", name, " ", conditionMessage(e)))
    }
    wrap("runWorkflowAction", before = function(operation, ...) put("  operation=", operation),
        after = function(value, ...) put("  request id=", one(value)))
    wrap("finishWorkflowExecutionJob", before = function(owner, status) {
        put("  status=", status)
        if (!is.null(owner$job)) {
            state <- workflowUnitStateTraced(owner$application$config, owner$job$worker_unit)
            put("  unit state: ", one(paste(names(state), unlist(state), sep = "=", collapse = " ")))
            keep(owner$job, owner$application$config, "finishing")
        }
    }, after = function(value, ...) put("  finished status=", one(value$status)))
    assign("workflowUnitStateTraced", get("workflowUnitState", ns), envir = globalenv())
    wrap("finishWorkflowGUIAction", before = function(reservation, status, ...) put("  status=", status,
        " operation=", one(reservation$operation)))
    wrap("cancelWorkflowAction", before = function(owner, reason = "cancelled") put("  reason=", reason))
    wrap("beginWorkflowGUIAction", before = function(application, manager, operation, ...) put("  operation=", operation,
        " root=", application$config$root))
    for (name in c("diaDaRequest", "acceptDIADaManifest", "removeWorkflowDaOwnFigures", "publishWorkflowDaResult",
        "publishWorkflowFixtureResult", "acceptWorkflowActionResult", "resumeWorkflowAction", "readManagedDaResult",
        "completeDIADaDisplay", "clearWorkflowDaPublicationPending", "workflowProcessStop", "fetchProtDaAnnotations",
        "closeWorkflowExecutionController", "copyWorkflowFolder"))
        wrap(name)
    last <- new.env(parent = emptyenv())
    original_poll <- get("pollWorkflowAction", ns)
    utils::assignInNamespace("pollWorkflowAction", function(owner) {
        value <- tryCatch(original_poll(owner), error = function(e) { put("poll ERROR ", one(conditionMessage(e))); stop(e) })
        key <- paste(value$status, owner$job$worker_unit)
        if (!identical(key, last$key)) { last$key <- key; put("poll status=", one(value$status), " unit=", one(owner$job$worker_unit)) }
        value
    }, ns = "MultiScholaR")
    put("trace ready, R pid ", Sys.getpid())
    # A heartbeat from R's event loop: a gap means that R was blocked in a computation or a system call.
    beat <- function() { put("beat"); later::later(beat, 5) }
    later::later(beat, 5)
})
