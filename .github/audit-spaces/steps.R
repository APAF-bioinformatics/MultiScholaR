# A real step (precursor rollup) on a plain worker, in many kinds of folder names.
source(file.path(commandArgs(TRUE)[[1L]], "ci/.github/audit-spaces/common.R"))
local({
    win <- identical(.Platform$OS.type, "windows")
    base <- commandArgs(TRUE)[[2L]]
    dir.create(base, recursive = TRUE, showWarnings = FALSE)
    names <- c(plain = "Analyse-data", space = "Analyse data", agrave = "d\u00e0ta\u0160", agrave_space = "d\u00e0 ta",
        nbsp = "Analyse\u00a0data", ideographic = "Analyse\u3000data", percent = "50% a&b data",
        long_plain = strrep("p", 60), long_space = paste0(strrep("p", 30), " ", strrep("p", 29)))
    if (!win) names <- c(names, tab = "Analyse\tdata", quote = "it's my \"data\"", 
        verylong_plain = paste(rep(strrep("q", 121), 5), collapse = "/"), long300_space = paste(rep(paste0(strrep("q", 30), " ", strrep("q", 30)), 3), collapse = "/"), verylong_space = paste(rep(paste0(strrep("q", 60), " ", strrep("q", 60)), 5), collapse = "/"))
    only <- commandArgs(TRUE)[-(1:2)]
    if (length(only)) names <- names[only]
    for (label in names(names)) tryCatch({
        parent <- file.path(base, names[[label]]); dir.create(parent, recursive = TRUE, showWarnings = FALSE)
        approot <- if (nzchar(Sys.getenv("AUDIT_APPROOT"))) Sys.getenv("AUDIT_APPROOT") else parent; app <- newApp(approot); manager <- newProject(parent, "project")
        owner <- newWorkflowExecutionController(manager, app)
        runWorkflowAction("precursor_rollup", list(state = getDIAStateReference(manager)), list(), owner)
        dir <- owner$job$paths$request_dir
        scratch <- if (exists("workflowUnitScratch")) workflowUnitScratch(app$config, dir, "worker") else file.path(dir, "worker-scratch")
        done <- await(owner, scratch)
        logs <- list.files(app$config$root, "[.]log$", full.names = TRUE)
        say("STEP ", label, " chars ", nchar(dir), " outside ", !startsWith(scratch, dir), " status ", done$status, " sha ",
            if (identical(done$status, "complete")) substr(digest::digest(manager$getState()@peptide_data, algo = "sha256"), 1, 16) else
            paste("-", done$error, paste(unlist(lapply(logs, readLines, warn = FALSE)), collapse = " / ")),
            " mode ", format(file.info(app$config$root)$mode), " project files sha ", projectSha(parent), " scratch left ", dir.exists(scratch), " peak bytes ", scratch_peak$bytes)
        closeWorkflowExecutionController(owner); closeDIAStateAdapter(manager)
    }, error = function(e) say("STEP ", label, " ERROR ", conditionMessage(e)))
    say("left in the session's folder: ", paste(msrFolders(), collapse = " "), ".")
}, envir = new.env(parent = E))
