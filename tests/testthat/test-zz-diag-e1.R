for (file in c("test-kit243-summary-current-outputs.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}
identityNow <- function(manager) workflowSummarySaveIdentity(withWorkflowStateScope(manager, function() buildWorkflowAnalysisRecord(manager)))
show <- function(label, a, b) {
    fa <- unlist(a); fb <- unlist(b)
    keys <- union(names(fa), names(fb))
    cat("DIAG", label, "identical:", identical(a, b), "\n")
    for (i in seq_along(fa)) if (!identical(unname(fa[i]), unname(fb[i]))) cat("DIAG", label, i, names(fa)[i], unname(fa[i]), "->", unname(fb[i]), "\n")
    cat("DIAG", label, "lengths", length(fa), length(fb), "\n")
}
test_that("diag E1", {
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    fixture <- k212Prot()
    k212ProtDa(fixture)
    before <- identityNow(fixture$manager)
    first <- fixture$manager$.context$snapshot
    k212ProtDa(fixture)
    show("rerun-same-session", before, identityNow(fixture$manager))
    saved <- identityNow(fixture$manager)
    k212Export(fixture, fixture$norm)
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    again <- k212Reopen(archive[[length(archive)]])
    show("reopen", saved, identityNow(again$manager))
    again$paths[c("da_output_dir", "publication_graphs_dir")] <- fixture$paths[c("da_output_dir", "publication_graphs_dir")]
    again$workflow$contrasts_tbl <- fixture$workflow$contrasts_tbl
    k212ProtDa(again)
    show("rerun-after-reopen", saved, identityNow(again$manager))
    cat("DIAG counts", paste(deparse(again$workflow$protein_counts), collapse = " "), "|", paste(deparse(fixture$workflow$protein_counts), collapse = " "), "\n")
})
