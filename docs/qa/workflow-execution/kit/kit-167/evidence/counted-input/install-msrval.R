# KIT-167 reader step, attempt 2: install msrval from the frozen harness tree, then the reader runs as its own step.
P <- "docs/qa/workflow-execution/kit/kit-159/harness/msrval"
frozen <- "7142e0a2b2f1d30f644c5d378721b0e05c8ac9a4"
want <- trimws(system2("git", c("rev-parse", paste0(frozen, ":", P)), stdout = TRUE))
have <- trimws(system2("git", c("rev-parse", paste0("HEAD:", P)), stdout = TRUE))
cat("msrval tree at frozen commit", frozen, ":", want, "\nmsrval tree at checkout HEAD", system2("git", c("rev-parse", "HEAD"), stdout = TRUE), ":", have, "\n")
if (!identical(want, have)) stop("msrval tree differs from the frozen tree; no install")
status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", P))
if (!identical(as.integer(status), 0L)) stop("msrval did not install")
cat("installed msrval version", as.character(utils::packageVersion("msrval")), "at", find.package("msrval"), "\n")
cat("reader sha256:", system2("sha256sum", "docs/qa/workflow-execution/kit/kit-167/evidence/counted/counted-reader.R", stdout = TRUE), "\n")
