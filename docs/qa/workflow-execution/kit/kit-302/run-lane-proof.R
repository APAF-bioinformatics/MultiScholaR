# KIT-302 K302I-06 (VAL-412 precondition): the lane kit302_psm_reader alone through packaging/verify/run-lanes.R, as the
# distributable's Linux lanes command runs it, against the installed package, with an empty test-tool library.
# Usage (package root, package installed): Rscript run-lane-proof.R <out dir>
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tools_lib <- tempfile("k302-tools-")
dir.create(tools_lib)
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "packaging/verify/run-lanes.R", ".", tools_lib,
  normalizePath(out), "kit302_psm_reader"))
writeLines(as.character(status), file.path(out, "exit-status.txt"))
cat("run-lanes.R exit status:", status, "\n")
quit(status = if (identical(status, 0L)) 0L else 1L)
