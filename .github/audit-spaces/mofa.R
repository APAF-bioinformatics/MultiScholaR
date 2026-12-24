# MOFA2 (the bundle's Python) as a real managed step on a plain worker, in project folders with and without spaces.
source(file.path(commandArgs(TRUE)[[1L]], "ci/.github/audit-spaces/common.R"))
local({
    base <- commandArgs(TRUE)[[2L]]
    omics <- c("lipidomics", "metabolomics", "proteomics", "transcriptomics")
    say("MOFA capability ", paste(names(unlist(integrationMofaCapability())), unlist(integrationMofaCapability()), collapse = " | "))
    hashes <- character()
    kept <- list()
    for (label in if (nzchar(Sys.getenv("AUDIT_LABELS"))) strsplit(Sys.getenv("AUDIT_LABELS"), ",")[[1L]] else c("plain-1", "plain-2", "space 1")) tryCatch({
        root <- file.path(base, label); dir.create(root, recursive = TRUE)
        source_dir <- file.path(root, "scripts", "integration"); dir.create(source_dir, recursive = TRUE)
        for (omic in omics) { d <- file.path(root, "integration", omic); dir.create(d, recursive = TRUE)
            stopifnot(all(file.copy(list.files(file.path(repo, "tests/testdata/integration/corpus", omic), full.names = TRUE), d))) }
        app <- newApp(root, diagnostic = FALSE)
        manager <- newIntegrationStateOwner(file.path(source_dir, "state"))
        importIntegrationInputs(manager, file.path(root, "integration", omics))
        checked <- integrationModelPrecheck(manager, list())
        owner <- newWorkflowExecutionController(manager, app)
        paths <- list(source_dir = source_dir, results_dir = file.path(root, "results", "integration"))
        reservation <- beginWorkflowGUIAction(app, manager, INTEGRATION_MODEL_OPERATION,
            list(experiment_label = "audit", experiment_paths = paths, omic_type = "integration"))
        started <- Sys.time()
        id <- runWorkflowAction(INTEGRATION_MODEL_OPERATION, list(state = checked$source), checked$request, owner, reservation = reservation)
        dir <- owner$job$paths$request_dir
        scratch <- if (exists("workflowUnitScratch")) workflowUnitScratch(app$config, dir, "worker") else file.path(dir, "worker-scratch")
        done <- await(owner, scratch)
        logs <- list.files(app$config$root, "[.]log$", full.names = TRUE)
        if (!identical(done$status, "complete")) say("MOFA ", encodeString(label), " FAILED ", done$status, " ", done$error, " ",
            paste(utils::tail(unlist(lapply(logs, readLines, warn = FALSE)), 30), collapse = " / ")) else {
            result <- readManagedOmicsResult(manager, resumeWorkflowAction(owner, id), NULL)
            value <- result$value
            keep <- value[c("factors", "variance_explained", "variance_total", "elbo", "samples", "view_summary", "shared_samples", "versions")]
            kept[[label]] <- list(keep = keep, weights = withWorkflowStateScope(manager, function() integrationModelWeights(manager, value)))
            hashes[[label]] <- digest::digest(list(keep, withWorkflowStateScope(manager, function() integrationModelWeights(manager, value))), algo = "sha256")
            say("MOFA ", encodeString(label), " complete in ", round(as.numeric(difftime(Sys.time(), started, units = "secs"))), " s, factors ",
                ncol(value$factors) - 1L, ", iterations ", value$elbo$iterations, ", sha ", hashes[[label]])
        }
        say("MOFA scratch ", scratch, " left ", dir.exists(scratch), " peak bytes ", scratch_peak$bytes, " files ", scratch_peak$files)
        closeWorkflowExecutionController(owner); closeWorkflowStateOwner(manager)
    }, error = function(e) say("MOFA ", encodeString(label), " ERROR ", conditionMessage(e)))
    num <- function(x) { x <- rapply(x, function(v) if (is.numeric(v)) as.numeric(v) else NULL, how = "unlist"); x[is.finite(x)] }
    for (part in c("factors", "variance_explained", "elbo", "weights")) { get1 <- function(k) num(if (part == "weights") k$weights else k$keep[part])
        ref <- get1(kept[[1]]); for (l in names(kept)[-1]) { x <- get1(kept[[l]]); say("MOFA ", part, " ", encodeString(l), " against plain-1: largest difference relative to the largest value ",
            if (length(x) == length(ref)) format(max(abs(x - ref)) / max(abs(ref))) else "LENGTH DIFFERS") } }
    say("MOFA identical across the ", length(hashes), " folders: ", length(unique(hashes)) == 1L)
}, envir = new.env(parent = E))
