# KIT-167: validates a committed declaration without running any cell (schema, pins, environment, and for the counted stage the
# order against the lifecycle). Rscript check-declaration.R [<stage> [<phase>]]: stage defaults to lifecycle, phase to the stage
# ("amended" reads declaration-amendments.json).
library_dir <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-lib")
if (!requireNamespace("msrval", lib.loc = library_dir, quietly = TRUE)) {
    dir.create(library_dir, recursive = TRUE, showWarnings = FALSE)
    st <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", paste0("--library=", library_dir),
                  "docs/qa/workflow-execution/kit/kit-159/harness/msrval"), stdout = FALSE, stderr = FALSE)
    if (!identical(as.integer(st), 0L)) stop("msrval did not install")
}
.libPaths(c(library_dir, .libPaths()))
ev <- "docs/qa/workflow-execution/kit/kit-167/evidence"
n_error <- 0L
step <- function(id, expr) {
    r <- tryCatch({ force(expr); "OK" }, error = function(e) paste0("ERROR class=", class(e)[1L]))
    if (startsWith(r, "ERROR")) n_error <<- n_error + 1L
    cat(sprintf("KIT167DECL step=%s status=%s\n", id, r))
    invisible(r)
}
args <- commandArgs(TRUE)
stage <- if (length(args)) args[[1L]] else "lifecycle"
phase <- if (length(args) >= 2L) args[[2L]] else stage
lib <- msrval::valLibraryTable()
chk <- NULL
step("check_declaration", chk <<- msrval::valCheckDeclaration(".", ev, stage, at = "HEAD", phase = phase, library_table = lib))
if (!is.null(chk)) {
    decl <- chk$declaration
    for (ds in decl$datasets) {
        step(paste0("units_", ds$id), {
            u <- msrval::valUnits(file.path(ev, stage, ds$units$table))
            msrval::valCheckDeclaration(".", ev, stage, at = "HEAD", phase = phase, library_table = lib, units = u$unit)
        })
    }
    step("regimes", msrval::valClassifierRegimes(decl, file.path(ev)))
    step("environment", msrval::valCheckEnvironment(lib, decl$environment$library_sha256, extra_packages = unlist(decl$environment$extra_packages)))
    step("manifest", msrval::valReadManifest(file.path(ev, stage, decl$inputs$path)))
}
cat("KIT167DECL done\n")
if (n_error > 0L) quit(status = 1L)
