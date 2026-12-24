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
# Every data table the step left in the project, by content (parquet and tsv; the stores' own metadata carries times and ids).
projectSha <- function(root) { f <- list.files(root, "[.](parquet|tsv|csv)$", recursive = TRUE, full.names = TRUE, all.files = TRUE)
    paste(length(f), substr(digest::digest(sort(vapply(f, function(x) digest::digest(file = x, algo = "sha256"), "")) |> unname(), algo = "sha256"), 1, 12)) }
