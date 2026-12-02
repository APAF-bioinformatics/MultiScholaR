# KIT-286: the paired check of the correlation-step repair (KIT-285 9cdd73b1), in one job and therefore on one CPU.
# Arm A: the installed package (the request's package_commit, the repair present). Arm B: a copy of the same tree with
# R/utils_workflow_dia_products.R taken from kit-286 e74b90f5 (before the merge; the repair absent), installed into a second library that
# R_LIBS puts first. Each arm runs driver.R (series mcpa, mcpb: the V4 DIA chain to the correlation step, in process, default RUV).
# Run from the package root: Rscript docs/qa/workflow-execution/kit/kit-286/paired-arms.R
stamp <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n", sep = " ")
rscript <- file.path(R.home("bin"), "Rscript")
driver <- "docs/qa/workflow-execution/kit/kit-286/driver.R"
pre_sha <- "e74b90f5e2b27185c983985a43ac2129ea923a73"
file_rel <- "R/utils_workflow_dia_products.R"
base_dir <- Sys.getenv("RUNNER_TEMP", tempdir())
tree_b <- file.path(base_dir, "k286-armB-tree")
lib_b <- file.path(base_dir, "k286-armB-lib")
out_dir <- "k286-paired"
unlink(c(tree_b, lib_b), recursive = TRUE)
dir.create(tree_b, recursive = TRUE)
dir.create(lib_b, recursive = TRUE)
# the copy first, before the output folder exists in the package tree
status <- system2("bash", c("-c", shQuote(sprintf("tar --exclude=.git -cf - . | tar -xf - -C %s", shQuote(tree_b)))))
stopifnot(identical(status, 0L))
status <- system2("git", c("show", sprintf("%s:%s", pre_sha, file_rel)), stdout = file.path(tree_b, file_rel))
stopifnot(identical(status, 0L))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stamp("arm B tree: %s replaced by the version of %s (%d lines)", file_rel, substr(pre_sha, 1, 8),
    length(readLines(file.path(tree_b, file_rel))))
started <- Sys.time()
status <- system2("R", c("CMD", "INSTALL", "--no-docs", "--no-multiarch", paste0("--library=", lib_b), tree_b),
    stdout = file.path(out_dir, "install-armB.log"), stderr = file.path(out_dir, "install-armB.log"))
stamp("arm B install: exit %s, %.0f s", status, as.numeric(difftime(Sys.time(), started, units = "secs")))
stopifnot(identical(status, 0L))
old_libs <- Sys.getenv("R_LIBS")
env_b <- paste0("R_LIBS=", paste(c(lib_b, if (nzchar(old_libs)) old_libs), collapse = ":"))
probe <- paste0('ns <- asNamespace("MultiScholaR"); cat("path", find.package("MultiScholaR"), "\\n"); ',
    'cat("short_staging", grepl("withWorkflowShortStaging", paste(deparse(ns$publishDIAReferenceCorrelation), collapse = "")), "\\n"); ',
    'cat("version", as.character(utils::packageVersion("MultiScholaR")), "\\n")')
check <- c(paste("ARM A", system2(rscript, c("--vanilla", "-e", shQuote(probe)), stdout = TRUE)),
    paste("ARM B", system2(rscript, c("--vanilla", "-e", shQuote(probe)), stdout = TRUE, env = env_b)))
writeLines(check, file.path(out_dir, "arm-check.txt"))
cat(check, sep = "\n")
if (!any(grepl("ARM A short_staging TRUE", check, fixed = TRUE)) || !any(grepl("ARM B short_staging FALSE", check, fixed = TRUE)))
    stop("the arms do not differ by the repair as intended")
failed <- 0L
for (arm in list(list(name = "a", series = "mcpa", env = character(0)), list(name = "b", series = "mcpb", env = env_b))) {
    started <- Sys.time()
    status <- system2(rscript, c(driver, paste0("series=", arm$series), paste0("out=", file.path(out_dir, arm$name))), env = arm$env)
    stamp("arm %s (%s): driver exit %s, %.0f s", toupper(arm$name), arm$series, status, as.numeric(difftime(Sys.time(), started, units = "secs")))
    if (!identical(status, 0L)) failed <- failed + 1L
}
if (failed) quit(status = 1L)
