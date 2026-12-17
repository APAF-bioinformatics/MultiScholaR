# KIT-444 O1 (K444I-01): the offline UniProt cache carries the marks the package reads, so a
# single-species proteomics cell with the network closed keeps its UniProt annotation.

test_that("T-MARK-1: a single-species proteomics cell keeps its UniProt annotation with the network closed", {
    root <- driverPkgRoot()
    corpus <- valWriteCorpus("prot_lfq", withr::local_tempdir(), root)
    cell <- valCorpusCell("prot_lfq", corpus)
    script <- cell$script
    ids <- vapply(script$steps, function(s) s$id, character(1))
    script$steps <- script$steps[seq_len(match("design", ids))]
    res <- valRunWorkflow(script, files = cell$files, design = cell$design,
                          helpers = valGuiHelpers(root), forced_inputs = cell$forced_inputs,
                          uniprot_cache = cell$uniprot_cache, annotation = cell$annotation,
                          pkg_root = root, work_dir = withr::local_tempdir())
    # The rule after the design step refuses an empty or short annotation table (val_annotation_empty)
    expect_identical(res$exit, "completed",
                     info = paste(res$steps$step, res$steps$outcome, res$steps$reason,
                                  res$steps$class, res$steps$message, collapse = "; "))
    expect_true(is.na(res$fallback))
    expect_true("design" %in% res$steps$step)
})
