# KIT-314 runner entry: the KIT-313 harness lives on branch kit-313 (request field fetch_refs), not in this tree. This wrapper writes the files
# of K314_BASE_REF (default origin/kit-313) to a scratch directory, points K314_BASE_DIR at it and runs the named k314 script with the rest of
# the arguments:  Rscript k314_ci.R <script under sim/> <args...>
args <- commandArgs(TRUE)
if (length(args) < 1L) stop("usage: Rscript k314_ci.R <k314 script> <args...>")
ref <- Sys.getenv("K314_BASE_REF", "b51b7ba19d7b937222fce7634336ce5ba5b9da8a")  # pinned (repinned at the KIT-313 landing; the five files are byte-identical to the earlier pin 4c4a3c10)
src <- "docs/qa/workflow-execution/kit/kit-313/sim"
dest <- file.path(tempdir(), "k313-sim")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
for (f in c("k313_common.R", "s1_classic.R", "s2_limpa.R", "s3_trx.R", "s4_lipid_metab.R")) {
    txt <- system2("git", c("show", sprintf("%s:%s/%s", ref, src, f)), stdout = TRUE)
    writeLines(txt, file.path(dest, f))
}
cat("K314_BASE_DIR", dest, "from", ref, system2("git", c("rev-parse", ref), stdout = TRUE), "\n")
Sys.setenv(K314_BASE_DIR = dest, K314_BASE_REF = ref)
status <- system2("Rscript", c(file.path("docs/qa/workflow-execution/kit/kit-314/sim", args[[1L]]), args[-1L]))
quit(status = status)
