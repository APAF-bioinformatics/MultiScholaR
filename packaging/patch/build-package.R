# In-place patch of an installed test build (Windows): the MultiScholaR package and the stamp the shell reads.
# Build time only. Run with the INSTALLED application's R (resources\runtime\R\bin\Rscript.exe), so the package is
# built against exactly the library it will sit in (src/build_dia_rsum.R hashes that library's duckdb binaries).
#
# Usage: Rscript --vanilla build-package.R <patch checkout> <payload folder> <patch commit> <installed VERSION.json>
#            <release label> <base commit> <on release line: true|false>
#
# Writes <payload folder>\MultiScholaR (R CMD INSTALL --no-test-load of the checkout, as install-library.R installs it,
# with Config/MultiScholaR/SourceCommit = <patch commit> in DESCRIPTION and Meta/package.rds) and
# <payload folder>\VERSION.json (the installed stamp with release, commit, package commit, release-line flag, build
# date and runner image replaced, and the patch's base commit added). Nothing else.

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 7L) {
    stop("usage: Rscript --vanilla build-package.R <checkout> <payload> <patch commit> <installed VERSION.json> <label> <base commit> <true|false>")
}
checkout <- normalizePath(arguments[[1L]], winslash = "/", mustWork = TRUE)
payload <- arguments[[2L]]
patch_commit <- arguments[[3L]]
installed_stamp <- arguments[[4L]]
label <- arguments[[5L]]
base_commit <- arguments[[6L]]
on_release_line <- arguments[[7L]]
for (commit in c(patch_commit, base_commit)) {
    if (!grepl("^[0-9a-f]{40}$", commit)) stop(sprintf("not a 40-character commit: '%s'", commit))
}
if (!on_release_line %in% c("true", "false")) stop("the release-line flag must be true or false")
if (dir.exists(payload) && length(list.files(payload, all.files = TRUE, no.. = TRUE))) stop("the payload folder is not empty: ", payload)
lib <- file.path(payload, "MultiScholaR-lib")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)

r_command <- file.path(R.home("bin"), "R.exe")
status <- system2(r_command, c("CMD", "INSTALL", "--no-test-load", paste0("--library=", shQuote(lib, type = "cmd")),
    shQuote(checkout, type = "cmd")))
if (status != 0L) stop("R CMD INSTALL failed for ", checkout)

installed_package <- file.path(lib, "MultiScholaR")
meta <- file.path(installed_package, "Meta", "package.rds")
package_meta <- readRDS(meta)
package_meta$DESCRIPTION["Config/MultiScholaR/SourceCommit"] <- patch_commit
saveRDS(package_meta, meta)
cat("Config/MultiScholaR/SourceCommit: ", patch_commit, "\n", sep = "", file = file.path(installed_package, "DESCRIPTION"),
    append = TRUE)
written <- c(DESCRIPTION = unname(read.dcf(file.path(installed_package, "DESCRIPTION"),
    fields = "Config/MultiScholaR/SourceCommit")[1L, 1L]),
    package.rds = unname(utils::packageDescription("MultiScholaR", lib.loc = lib,
        fields = "Config/MultiScholaR/SourceCommit")))
if (!all(written %in% patch_commit)) stop("Config/MultiScholaR/SourceCommit reads back as ", paste(written, collapse = ", "))
if (!file.rename(installed_package, file.path(payload, "MultiScholaR"))) stop("could not move the package into the payload")
unlink(lib, recursive = TRUE)

stamp <- jsonlite::fromJSON(installed_stamp, simplifyVector = FALSE)
if (!identical(stamp$commit, base_commit) || !identical(stamp$package_commit, base_commit)) {
    stop(sprintf("the installed stamp names commit %s and package commit %s, not the base %s", stamp$commit,
        stamp$package_commit, base_commit))
}
stamp$release <- label
stamp$commit <- patch_commit
stamp$package_commit <- patch_commit
stamp$package_on_release_line <- identical(on_release_line, "true")
stamp$build_date <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
stamp$runner_image <- trimws(paste(Sys.getenv("ImageOS"), Sys.getenv("ImageVersion")))
stamp$patch_base_commit <- base_commit
writeLines(jsonlite::toJSON(stamp, auto_unbox = TRUE, pretty = TRUE), file.path(payload, "VERSION.json"))
cat(sprintf("patch payload: MultiScholaR %s, SourceCommit %s; VERSION.json release '%s', commit %s, base %s\n",
    utils::packageDescription("MultiScholaR", lib.loc = payload, fields = "Version"), patch_commit, label, patch_commit,
    base_commit))
