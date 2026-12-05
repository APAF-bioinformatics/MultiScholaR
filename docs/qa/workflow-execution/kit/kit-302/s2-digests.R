# KIT-302 S-2: digests of the Proteome Discoverer reader's whole return for protein-level inputs.
# Run on the base tree (before the PSM import) to produce tests/testdata/kit302/s2-digests.tsv; the test
# `KIT-302 S-2` compares the head's digests with it. Each digest is made twice and must agree.
# Usage (package installed, run from the package root): Rscript docs/qa/workflow-execution/kit/kit-302/s2-digests.R <out dir>
arguments <- commandArgs(trailingOnly = TRUE)
out <- if (length(arguments)) arguments[[1L]] else "."
dir.create(out, showWarnings = FALSE, recursive = TRUE)
env <- new.env(parent = asNamespace("MultiScholaR"))
sys.source("tests/testthat/helper-kit302-psm.R", envir = env)
inputs <- env$kit302ProteinInputs(normalizePath("."))
first <- vapply(inputs, env$kit302ImportDigest, character(1))
second <- vapply(inputs, env$kit302ImportDigest, character(1))
stopifnot(identical(first, second))
table <- data.frame(input = names(inputs), sha256 = unname(first), stringsAsFactors = FALSE)
utils::write.table(table, file.path(out, "s2-digests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table)
