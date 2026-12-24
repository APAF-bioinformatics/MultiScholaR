# Runs inside the managed application's own systemd unit (mode "protocol"): each step on a systemd worker.
test_that("systemd route: a real step in project folders with spaces", {
    app <- workflow_test_application
    repo <- readLines(file.path(workflow_test_root, "repo.txt"))
    cat("\nUXSPACES systemd application root: ", app$config$root, "\nUXSPACES systemd application TMPDIR: ",
        Sys.getenv("TMPDIR"), "\nUXSPACES systemd application tempdir: ", tempdir(), "\n", sep = "")
    expect_false(grepl("[[:space:]]", tempdir()))
    scratchOf <- if (exists("workflowUnitScratch")) workflowUnitScratch else
        function(config, folder, role) file.path(folder, paste0(role, "-scratch"))
    values <- character()
    for (label in c("Analyse-data", "Analyse data", "Analyse  my donn\u00e9es \u00e9")) {
        project <- file.path(dirname(app$config$root), paste(basename(app$config$root), label))
        if (label == "Analyse-data") project <- file.path(tempfile("plain-", tmpdir = "/var/tmp"), label)
        dir.create(project, recursive = TRUE)
        store <- newWorkflowEntityStore(project, "project", "DIA")
        manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
        manager$.context$reference_states <- TRUE
        manager$saveState("protein_peptide_filtered",
            makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small", repo)), list(), "systemd spaces")
        owner <- newWorkflowExecutionController(manager, app)
        withCallingHandlers(
            runWorkflowAction("precursor_rollup", list(state = getDIAStateReference(manager)), list(), owner),
            error = function(e) print(utils::limitedLabels(sys.calls())))
        paths <- owner$job$paths
        scratch <- c(scratchOf(app$config, paths$request_dir, "worker"), scratchOf(app$config, paths$request_dir, "monitor"))
        deadline <- proc.time()[["elapsed"]] + 85
        repeat {
            result <- pollWorkflowAction(owner)
            if (!result$status %in% c("admitting", "running") || proc.time()[["elapsed"]] > deadline) break
            Sys.sleep(0.05)
        }
        cat(sprintf("UXSPACES systemd step %s: status %s %s scratch %s\n", encodeString(label), result$status,
            result$error %||% "", paste(scratch, collapse = " ")))
        expect_identical(result$status, "complete", info = label)
        expect_false(any(dir.exists(scratch)), info = label)
        if (identical(result$status, "complete")) {
            values[[label]] <- digest::digest(manager$getState()@peptide_data, algo = "sha256")
            cat(sprintf("UXSPACES systemd values %s %s\n", encodeString(label), values[[label]]))
        }
        closeWorkflowExecutionController(owner)
        closeDIAStateAdapter(manager)
    }
    expect_length(values, 3L)
    expect_length(unique(values), 1L)
})
