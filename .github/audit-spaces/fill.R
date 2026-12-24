# The disk of the private folder fills while a step runs (or is freed while it runs): is the step's own folder removed afterwards?
source(file.path(commandArgs(TRUE)[[1L]], "ci/.github/audit-spaces/common.R"))
local({
    parent <- commandArgs(TRUE)[[2L]]; dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    for (case in c("control", "fills during the step", "freed during the step")) tryCatch({
        fill <- "/var/tmp/fill"; unlink(fill)
        full <- function() system(paste("head -c 100m /dev/zero >", fill, "2>/dev/null"))
        if (case == "freed during the step") full()
        root <- file.path(parent, gsub(" ", "-", case), "with space"); dir.create(root, recursive = TRUE)
        app <- newApp(root); manager <- newProject(root, "project"); owner <- newWorkflowExecutionController(manager, app)
        runWorkflowAction("wfx_fixture", list(state = getDIAStateReference(manager)), list(mode = "sleep", seconds = 6), owner)
        dir <- owner$job$paths$request_dir
        repeat { r <- pollWorkflowAction(owner); if (file.exists(file.path(dir, "worker-started.rds")) || !r$status %in% c("admitting", "running")) break; Sys.sleep(0.05) }
        where <- grep("/msr-", list.dirs(c(tempdir(), "/var/tmp"), recursive = TRUE), value = TRUE); where <- unique(sub("(/msr-[0-9a-f]+).*", "\\1", where))
        say("FILL ", case, ": the step's folder ", paste(where, collapse = " "), " ", r$status)
        if (case == "fills during the step") full() else unlink(fill)
        repeat { r <- pollWorkflowAction(owner); if (!r$status %in% c("admitting", "running")) break; Sys.sleep(0.1) }
        say("FILL ", case, ": ended ", r$status, "; folder left: ", paste(where[dir.exists(where)], collapse = " "))
        closeWorkflowExecutionController(owner); closeDIAStateAdapter(manager); unlink(fill)
        say("FILL ", case, ": after the session's close, left: ", paste(where[dir.exists(where)], collapse = " ")); unlink(where, recursive = TRUE)
    }, error = function(e) say("FILL ", case, " ERROR ", conditionMessage(e)))
}, envir = new.env(parent = E))
