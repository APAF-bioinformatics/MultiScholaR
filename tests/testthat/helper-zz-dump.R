# Throwaway (never merged): every state the lanes digest is also saved, named by its digest, to compare slot by slot.
guiEntryStateDigestsOriginal <- guiEntryStateDigests
guiEntryStateDigests <- function(manager, cache) {
    out <- guiEntryStateDigestsOriginal(manager, cache)
    dir <- Sys.getenv("MULTISCHOLAR_STATE_DUMP_DIR")
    if (nzchar(dir)) for (name in names(out)) {
        file <- file.path(dir, paste0(name, "-", substr(out[[name]], 1L, 64L), ".rds"))
        if (!file.exists(file) && !startsWith(out[[name]], "<error>")) {
            saveRDS(withWorkflowStateScope(manager, function() manager$getState(name)), file)
        }
    }
    out
}
