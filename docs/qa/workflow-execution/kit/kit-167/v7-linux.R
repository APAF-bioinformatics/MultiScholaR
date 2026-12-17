# KIT-167 lifecycle, Linux side of V7 (K167B-17): the seed-0 SF370 main construction mapped at threads 1 and 4 and printed
# in the V7 grammar under stage `linux-lc`, to the job console (the check cell v7_s0 prints the same lines, but cell output
# goes to a private chunk.log). Runner only: Rscript v7-linux.R <work dir>. Same function as the cell: k167V7ConstructionLines.
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-lib"), .libPaths()))
out <- a[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
kit <- "docs/qa/workflow-execution/kit/kit-167"
for (f in c("construct-v8.R", "score-k167.R", "checks.R", "constructions-lifecycle.R", "arms-k167.R")) source(file.path(kit, f))
K167_ARM_THREADS <- 4L
source(file.path(kit, "ticket.R"))
options(timeout = 3600)
dm <- file.path(out, "diamond-linux64.tar.gz")
utils::download.file("https://github.com/bbuchfink/diamond/releases/download/v2.2.8/diamond-linux64.tar.gz", dm, mode = "wb", quiet = TRUE)
utils::untar(dm, exdir = file.path(out, "diamond"), tar = "internal")
k167EnsureEngine(list.files(file.path(out, "diamond"), "^diamond$", recursive = TRUE, full.names = TRUE)[[1L]])
fasta <- file.path("inst", "extdata", "reference_mapping", "references", "UP000000750.fasta")
con <- k167VerifiedUnit(K167_SEED0_UNIT, fasta)
ci <- tryCatch(readLines("/proc/cpuinfo", warn = FALSE), error = function(e) character())
model <- sub("^[^:]*:\\s*", "", grep("^model name", ci, value = TRUE)[1L])
avx <- any(grepl("^flags.*\\bavx512f\\b", ci))
cat(k167V7ConstructionLines(con, file.path(out, "construction"), "linux-lc", cpu_model = model, avx512f = avx), sep = "\n")
cat("\n")
