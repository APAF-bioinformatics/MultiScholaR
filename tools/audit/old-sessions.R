# Audit only: a session file written by v0.9.0, v0.9.1 and v0.9.2, opened by this commit, then copied without an export.
args <- commandArgs(TRUE)
here <- normalizePath(".")
if (!length(args)) {
    out <- tempfile("old-"); dir.create(out)
    for (tag in c("v0.9.0", "v0.9.1", "v0.9.2")) {
        tree <- file.path(out, paste0("tree-", tag))
        system2("git", c("worktree", "add", "--detach", tree, tag))
        cat("AUD write", tag, system2("Rscript", c(file.path(here, "tools/audit/old-sessions.R"), "write", tree, file.path(out, tag))), "\n")
        cat("AUD open", tag, system2("Rscript", c(file.path(here, "tools/audit/old-sessions.R"), "open", here, file.path(out, tag))), "\n")
    }
    quit(status = 0)
}
tree <- args[[2L]]; folder <- args[[3L]]
suppressMessages(library(testthat))
suppressMessages(pkgload::load_all(tree, export_all = TRUE, helpers = TRUE, quiet = TRUE))
Sys.setenv(NOT_CRAN = "true")
setwd(file.path(tree, "tests", "testthat"))
for (e in parse(file.path(here, "tests/testthat/test-ux-fix-export.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, globalenv())
hashOf <- function(manager) withDIAStateScope(manager, function() {
    object <- manager$getState()
    digest::digest(list(as.data.frame(object@protein_quant_table), as.data.frame(object@design_matrix)[order(names(object@design_matrix))]), algo = "sha256")
})
write <- function() {
    dir.create(folder)
    fixture <- uxfOwner(environment()); norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm); uxfSkipCorrelation(fixture, norm)
    protNormCoreQuiet(shiny::withReactiveDomain(shiny::MockShinySession$new(), withDIAStateScope(fixture$manager, function()
        runProtNormExportSessionWorkflow(workflowData = fixture$workflow, normData = norm, input = uxfSettings, sourceDir = fixture$paths$source_dir))))
    file.copy(list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE), folder)
    writeLines(hashOf(fixture$manager), file.path(folder, "hash.txt"))
}
open <- function() {
    archive <- list.files(folder, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    root <- tempfile("open-"); dir.create(root)
    paths <- list(source_dir = file.path(root, "scripts", "proteomics"), protein_qc_dir = file.path(root, "results", "protein_qc"),
        peptide_qc_dir = file.path(root, "results", "peptide_qc"), publication_graphs_dir = file.path(root, "results", "publication_graphs"),
        time_dir = file.path(root, "results", "publication_graphs", "filtering_qc"))
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    session <- new.env(parent = emptyenv()); session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv()); workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    imported <- openDIANativeSession(archive, paths$source_dir)
    view <- adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths)
    manager <- workflow$state_manager
    cat("AUD state", manager$current_state, "table as saved:", identical(hashOf(manager), readLines(file.path(folder, "hash.txt"))), "\n")
    for (field in c("contrasts_tbl", "design_matrix", "config_list")) workflow[[field]] <- view[[field]]
    norm <- new.env(parent = emptyenv()); norm$plot_refresh_trigger <- 0L
    restored <- shiny::withReactiveDomain(shiny::MockShinySession$new(), restoreProtNormTabState(shiny::MockShinySession$new(), workflow, norm))
    fixture <- list(manager = manager, workflow = workflow, paths = paths)
    workflow$export_session_for_copy <- function() uxfExport(fixture, norm)
    copy <- uxfSessionCopy(fixture)
    cat("AUD copy named:", if (length(copy$named)) copy$named else "nothing", "session copied:", file.exists(copy$file), "\n")
}
(if (args[[1L]] == "write") write else open)()
