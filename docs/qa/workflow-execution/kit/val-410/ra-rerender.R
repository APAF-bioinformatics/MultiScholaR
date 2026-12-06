# VAL-410 R-A (D2): re-render the legacy transcriptomics notebook on the runner for the three KIT-040 corpora, and compare
# each runner product fingerprint with the stored KIT-040 store. Writes candidate stores but applies nothing.
# Corpora are regenerated as tests/testthat/helper-workflow-trx-declarations.R does (tools/profiling/kit_omics_corpus.R).
# The driver (tools/profiling/trx_notebook_reference.R) is run unchanged in a fresh Rscript --vanilla with R_LIBS carried.
# Usage (package root): Rscript ra-rerender.R <out dir>
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) == 1L)
out_dir <- arguments[[1L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)
per_group <- c(trx_edge_12 = 3L, trx_edge_16 = 4L, trx_screen = 6L)
kit <- "docs/qa/workflow-execution/kit/kit-040"
meta <- character()
note <- function(...) { line <- paste0(...); meta <<- c(meta, line); cat(line, "\n") }

note("R ", R.version.string, "; BLAS ", extSoftVersion()[["BLAS"]], "; La ", La_library())
if (!rmarkdown::pandoc_available()) {
    note("pandoc not available: trying apt-get install pandoc")
    status <- system2("sudo", c("apt-get", "install", "-y", "pandoc"), stdout = file.path(out_dir, "pandoc-install.log"), stderr = file.path(out_dir, "pandoc-install.log"))
    note("apt-get exit ", status, "; pandoc available now: ", rmarkdown::pandoc_available())
} else note("pandoc ", as.character(rmarkdown::pandoc_version()))
note("edgeR ", as.character(utils::packageVersion("edgeR")), "; limma ", as.character(utils::packageVersion("limma")),
    "; RUVSeq ", as.character(utils::packageVersion("RUVSeq")), "; EDASeq ", as.character(utils::packageVersion("EDASeq")),
    "; ruv ", as.character(utils::packageVersion("ruv")))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))

generator <- new.env(parent = globalenv())
sys.source("tools/profiling/kit_omics_corpus.R", generator)
rows <- list()
for (corpus in names(per_group)) {
    dir <- file.path(tempdir(), paste0("corpus-", corpus))
    generator$writeKitTrxCorpus(dir, generator$kitOmicsRecipe("trx_screen", per_group[[corpus]]))
    out <- file.path(out_dir, corpus)
    status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "tools/profiling/trx_notebook_reference.R", dir,
        file.path(tempdir(), paste0("work-", corpus)), out), stdout = file.path(out_dir, paste0("driver-", corpus, ".txt")),
        stderr = file.path(out_dir, paste0("driver-", corpus, ".txt")))
    note(corpus, ": driver exit ", status)
    path <- file.path(out, "fingerprints.rds")
    if (!file.exists(path)) { note(corpus, ": no fingerprints.rds (instrument failure)"); next }
    new <- readRDS(path)
    old <- readRDS(file.path(kit, sprintf("reference-%s.rds", corpus)))
    note(corpus, ": new store complete=", new$complete, " absent=", length(new$absent), "; fields new: ", paste(names(new), collapse = ","),
        "; fields old: ", paste(names(old), collapse = ","))
    note(corpus, ": manifest new ", new$corpus_manifest_sha256, " old ", old$corpus_manifest_sha256,
        "; notebook copy equal ", identical(new$notebook_copy_sha256, old$notebook_copy_sha256),
        "; driver equal ", identical(new$driver_sha256, old$driver_sha256))
    products <- union(new$fingerprints$product, old$fingerprints$product)
    n <- new$fingerprints$sha256[match(products, new$fingerprints$product)]
    o <- old$fingerprints$sha256[match(products, old$fingerprints$product)]
    rows[[corpus]] <- data.frame(corpus = corpus, product = products, new_sha256 = n, old_sha256 = o, equal = !is.na(n) & !is.na(o) & n == o,
        stringsAsFactors = FALSE)
    stable_new <- new$stable_outputs; stable_old <- old$stable_outputs
    note(corpus, ": stable outputs new ", nrow(stable_new), " old ", nrow(stable_old), "; sha equal ",
        sum(stable_new$sha256[match(stable_old$path, stable_new$path)] == stable_old$sha256, na.rm = TRUE))
    # candidate store: the old store with the runner's values in the fields the render produces; addendum etc. kept from old
    candidate <- old
    for (field in intersect(c("complete", "incomplete", "absent", "corpus_manifest_sha256", "notebook_copy_sha256", "driver_sha256",
        "products_rds_sha256", "fingerprints", "stable_outputs", "recorded_at", "seconds"), names(new))) candidate[[field]] <- new[[field]]
    # VAL-663: the old store's laptop-render descriptors are stale for a runner render. Removed (no test reads them) and
    # recorded in `rerecord`; `addendum` (read as addendum$added by test-trx-publication.R) is kept, as the audit rules.
    stale <- intersect(c("reference_rds", "reference_rds_sha256", "render"), names(candidate))
    candidate$rerecord <- list(ticket = "VAL-410", ruling = "VAL-663", removed_stale_fields = stale,
        removed_values = old[stale], kept_from_old_store = "addendum", rendered_on = R.version.string,
        blas = extSoftVersion()[["BLAS"]], note = "fingerprints, stable_outputs, manifest and shas are the runner notebook's; not the laptop's")
    for (field in stale) candidate[[field]] <- NULL
    dir.create(file.path(out_dir, "candidates"), showWarnings = FALSE)
    saveRDS(candidate, file.path(out_dir, "candidates", sprintf("reference-%s.rds", corpus)), version = 3L)
    note(corpus, ": candidate store file sha256 ", digest::digest(file = file.path(out_dir, "candidates", sprintf("reference-%s.rds", corpus)), algo = "sha256"))
}
table <- do.call(rbind, rows)
utils::write.table(table, file.path(out_dir, "fingerprint-compare.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(aggregate(equal ~ corpus, table, function(x) paste(sum(x), "of", length(x))), file.path(out_dir, "fingerprint-summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(meta, file.path(out_dir, "meta.txt"))
