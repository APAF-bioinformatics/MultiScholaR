# Starts a step that sleeps, writes what it holds, and waits to be stopped from outside.
source(file.path(commandArgs(TRUE)[[1L]], "ci/.github/audit-spaces/common.R"))
local({
    parent <- commandArgs(TRUE)[[2L]]; out <- commandArgs(TRUE)[[3L]]
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    app <- newApp(parent); manager <- newProject(parent, "project"); owner <- newWorkflowExecutionController(manager, app)
    runWorkflowAction("wfx_fixture", list(state = getDIAStateReference(manager)), list(mode = "sleep", seconds = 60), owner)
    dir <- owner$job$paths$request_dir
    repeat { r <- pollWorkflowAction(owner); if (file.exists(file.path(dir, "worker-started.rds"))) break
        if (!r$status %in% c("admitting", "running")) stop(r$status); Sys.sleep(0.05) }
    scratch <- workflowUnitScratch(app$config, dir, "worker")
    writeLines(c(Sys.getpid(), tempdir(), scratch, readRDS(file.path(dir, "worker-started.rds"))$pid), paste0(out, ".part"))
    file.rename(paste0(out, ".part"), out)
    if (identical(Sys.getenv("AUDIT_END"), "quit")) quit(status = 0L)
    if (identical(Sys.getenv("AUDIT_END"), "close")) { closeWorkflowExecutionController(owner); say("after a session close, scratch left: ", dir.exists(scratch)); quit(status = 0L) }
    repeat Sys.sleep(1)
}, envir = new.env(parent = E))
