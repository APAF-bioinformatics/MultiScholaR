newApp <- function(root, diagnostic = TRUE) {
    directory <- tempfile("application-", tmpdir = root); dir.create(directory)
    application <- WorkflowExecutionApplication$new()
    application$config <- workflowProcessApplicationConfig(directory, diagnostic = diagnostic, port = 0L)
    application$pid <- Sys.getpid()
    application
}
newProject <- function(root, label) {
    project <- file.path(root, label); dir.create(project)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(project, label, "DIA"), WorkflowState$new(audit_enabled = FALSE))
    manager$.context$reference_states <- TRUE
    manager$saveState("protein_peptide_filtered", makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small", repo)),
        list(), "audit fixture")
    manager
}
await <- function(owner, scratch, seconds = 1500) {
    end <- proc.time()[["elapsed"]] + seconds
    scratch_peak$bytes <- 0; scratch_peak$files <- ""
    repeat {
        measure(scratch)
        r <- pollWorkflowAction(owner)
        if (!r$status %in% c("admitting", "running")) return(r)
        if (proc.time()[["elapsed"]] > end) stop("wait exceeded")
        Sys.sleep(0.03)
    }
}
msrFolders <- function() c(list.files(tempdir(), "^msr-", full.names = TRUE), list.files(dirname(tempdir()), "^msr-", full.names = TRUE))
