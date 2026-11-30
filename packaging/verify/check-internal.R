# KIT-134 P2 step 4 (the token build): the two internal packages in the bundle, checked from the
# moved folder with the bundle's own R, as check-library.R is run. Build-time check, not package code.
#
# Usage: Rscript --vanilla check-internal.R <bundle directory> <required|attempt>
#
# For each of fastduckdb and fastlimpadpc: bundled or not, version and commit, loads from the bundle.
# fastduckdb: its reader (read_parquet_fast, which the lipidomics and metabolomics partitioned steps
# use for tables wider than 64 columns) reads back a 100-column Parquet file written by duckdb.
# Linux: the DIA manifest MultiScholaR's configure wrote (supported, native_query, the fastduckdb
# writer), whether the DIA rollup and the direct writer admit the build, and the DPC engine the
# DIA_LIMPA route resolves. "required" fails when a package is missing or any check fails;
# "attempt" (Windows, D4) reports and fails only when a bundled package does not load.

# KIT-285: every script of packaging/verify is parsed before any check runs, so a syntax error names its file in seconds (run 46395467895 was lost to one).
for (script_file in list.files(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "[.]R$", recursive = TRUE, full.names = TRUE))
    tryCatch(invisible(parse(script_file)), error = function(e) { cat(sprintf("PARSE FAILED: %s: %s\n", script_file, conditionMessage(e))); quit(save = "no", status = 1L) })
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L || !arguments[[2L]] %in% c("required", "attempt")) {
    stop("usage: Rscript --vanilla check-internal.R <bundle directory> <required|attempt>")
}
bundle <- normalizePath(arguments[[1L]], winslash = "/", mustWork = TRUE)
required <- identical(arguments[[2L]], "required")
is_windows <- .Platform$OS.type == "windows"
canonical <- function(paths) {
    paths <- normalizePath(paths, winslash = "/", mustWork = FALSE)
    if (is_windows) tolower(paths) else paths
}
failures <- character()
check <- function(name, passed, detail = "", counts = TRUE) {
    cat(sprintf("%s %s%s\n", if (passed) "ok  " else if (counts) "FAIL" else "note", name,
        if (nzchar(detail)) paste0(": ", detail) else ""))
    if (!passed && counts) failures <<- c(failures, name)
}
message_of <- function(expr) tryCatch({ force(expr); "admitted" }, error = function(e) paste("refused:", conditionMessage(e)))

for (package in c("fastduckdb", "fastlimpadpc")) {
    path <- find.package(package, lib.loc = .libPaths(), quiet = TRUE)
    if (!length(path)) {
        check(sprintf("%s is bundled", package), FALSE, "not in the bundle's library", counts = required)
        next
    }
    description <- utils::packageDescription(package, lib.loc = .libPaths())
    loaded <- tryCatch({ loadNamespace(package); "" }, error = function(e) conditionMessage(e))
    check(sprintf("%s loads from the bundle", package),
        !nzchar(loaded) && startsWith(canonical(getNamespaceInfo(package, "path")), paste0(canonical(bundle), "/")),
        sprintf("version %s, %s/%s%s@%s%s", description$Version, description$RemoteUsername %||% "?",
            description$RemoteRepo %||% "?", if (is.null(description$RemoteSubdir)) "" else paste0("/", description$RemoteSubdir),
            description$RemoteSha %||% "?", if (nzchar(loaded)) paste(";", loaded) else ""))
}

if ("fastduckdb" %in% loadedNamespaces()) {
    columns <- stats::setNames(lapply(seq_len(99L), function(i) as.numeric(seq_len(500L)) / i), sprintf("v%03d", seq_len(99L)))
    expected <- data.frame(id = sprintf("row%04d", seq_len(500L)), columns, stringsAsFactors = FALSE)
    file <- tempfile(fileext = ".parquet")
    roundTrip <- function() {
        con <- DBI::dbConnect(duckdb::duckdb())
        on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
        duckdb::duckdb_register(con, "expected", expected)
        DBI::dbExecute(con, sprintf("COPY expected TO '%s' (FORMAT parquet)", gsub("\\\\", "/", file)))
        as.data.frame(fastduckdb::read_parquet_fast(file, lazy_strings = FALSE))
    }
    read_back <- tryCatch(roundTrip(), error = function(e) conditionMessage(e))
    same <- is.data.frame(read_back) && identical(names(read_back), names(expected)) &&
        all(vapply(names(expected), function(column) identical(as.vector(read_back[[column]]), expected[[column]]), logical(1)))
    check("fastduckdb's reader reads back a 100-column Parquet file written by duckdb, identical", same,
        if (is.data.frame(read_back)) sprintf("%d rows, %d columns", nrow(read_back), ncol(read_back)) else read_back,
        counts = required)
}

# KIT-285: on Windows the DIA checks COUNT whatever the argument ("attempt" there since D4): DIA runs the same native routes
# as on Linux, and a bundle that cannot is a failed build, not an installer that refuses DIA at run time.
dia_required <- required || is_windows
{
    folder <- tryCatch(MultiScholaR:::diaNativePlatform(), error = function(e) NULL)
    if (is.null(folder)) folder <- if (is_windows) "windows_amd64" else "linux_amd64"
    manifest_path <- system.file("duckdb", folder, "manifest.rds", package = "MultiScholaR")
    manifest <- if (nzchar(manifest_path)) readRDS(manifest_path) else list()
    check("the DIA manifest: present and supported", isTRUE(manifest$supported),
        sprintf("folder %s, %s", folder, if (nzchar(manifest_path)) "found" else "absent"), counts = dia_required)
    check("the DIA manifest: native_query present", !is.null(manifest$native_query),
        if (is.null(manifest$native_query)) "absent (fastduckdb has no query-manifest.rds)" else manifest$native_query$api,
        counts = dia_required)
    check("the DIA manifest: the fastduckdb writer recorded", !is.null(manifest$fastduckdb),
        if (is.null(manifest$fastduckdb)) "absent (fastduckdb exports no parquet_writer_capabilities)" else "", counts = dia_required)
    rollup <- message_of(MultiScholaR:::diaRollupNativeInfo())
    check("the DIA precursor rollup admits this build", identical(rollup, "admitted"), rollup, counts = dia_required)
    writer <- message_of(MultiScholaR:::workflowFastWriterInfo())
    check("the direct Parquet writer admits this build", identical(writer, "admitted"), writer, counts = dia_required)
    engine <- tryCatch(MultiScholaR:::resolveLimpaDpcEngine(), error = function(e) paste("refused:", conditionMessage(e)))
    check("the DIA_LIMPA route resolves the fastlimpadpc engine", identical(engine, "fastlimpadpc"), engine, counts = dia_required)
    check("the query module's folder in fastduckdb (.Platform$r_arch)", nzchar(system.file(MultiScholaR:::diaQueryLibsFolder(),
        paste0("fastduckdb_query", .Platform$dynlib.ext), package = "fastduckdb")),
        sprintf("r_arch '%s', folder %s", .Platform$r_arch, MultiScholaR:::diaQueryLibsFolder()), counts = dia_required)
}

{
    # KIT-285 step 5: the provider's own exact sum on discriminating groups, bit for bit against R's sum(), with the main thread
    # forced to 53 bits (the provider's guard must give the 64-bit sums and restore the word), a refusal when the query module's hash
    # is perturbed, and the same query in a child R (the plain launcher's route). Counting checks: a Windows bundle that cannot do
    # the exact sum is a failed build. The lines are notes; the verdicts are the counted checks.
    d1_script <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "check-dia-query.R")
    d1 <- new.env()
    d1_loaded <- tryCatch({ source(d1_script, local = d1); TRUE }, error = function(e) {
        check("D1 the lifecycle script loads", FALSE, conditionMessage(e)); FALSE })
    if (d1_loaded) {
        failed_run <- function(e) list(lines = paste("D1 error:", conditionMessage(e)), ok = c(error = FALSE))
        plain <- tryCatch(d1$d1_run("plain"), error = failed_run)
        for (line in plain$lines) check(line, FALSE, "", counts = FALSE)
        check("D1 the provider's sum equals the exact values 2^53 + n and R's sum() bit for bit on every discriminating group", all(plain$ok),
            paste(names(plain$ok)[!plain$ok], collapse = ", "))
        check("D1 the comparison separates the 53-bit values from the 64-bit ones (it can fail)",
            !identical(rep(2^53, 4L), vapply(c(2, 4, 6, 8), function(n) sum(c(2^53, rep(1, n), rep(0, 9 - n))), numeric(1))))
        # Observation, recorded as note lines with every word read: R's main thread is forced to 53 bits (early: before the scope is opened; late:
        # immediately before the query) with DuckDB on one thread. Outcome B (run 46392734665): opening the scope and the query path re-establish
        # 64-bit precision on the calling thread, so the provider's guard cannot be exercised from R. Counted, true under B and able to fail: every word
        # read is 0x027f or 0x037f, the word after open_query_fast() (early) and after the query is 0x037f, the sums equal 2^53 + n and R's sum().
        if (is_windows) {
        for (variant in c("early", "late")) {
            forced <- tryCatch(d1$d1_run(variant), error = failed_run)
            for (line in forced$lines) check(line, FALSE, "", counts = FALSE)
            check(sprintf("D1 forced run (%s): sums exact, every word read 0x027f or 0x037f, word 0x037f after open_query_fast and after the query", variant),
                all(forced$ok), paste(names(forced$ok)[!forced$ok], collapse = ", "))
        }
        }
        child <- tryCatch(strsplit(processx::run(file.path(R.home("bin"), "Rscript"), c("--vanilla", d1_script),
            env = c("current", D1_CHILD = "1"), error_on_status = FALSE)$stdout, "\n")[[1L]], error = function(e) conditionMessage(e))
        check("D1 the child R's lines equal this process's", identical(sub("\r$", "", child), plain$lines),
            if (identical(sub("\r$", "", child), plain$lines)) "" else paste(child, collapse = " | "))
        if (is_windows) {
        planted <- MultiScholaR:::diaRollupNativeInfo
        environment(planted) <- list2env(list(readRDS = function(file, ...) {
            value <- base::readRDS(file, ...)
            if (is.list(value) && !is.null(value$native_query)) value$native_query$query_binary_sha256 <- strrep("0", 64L)
            value }), parent = asNamespace("MultiScholaR"))
        refusal <- tryCatch({ planted(); "admitted" }, error = function(e) paste(class(e), collapse = " > "))
        check("D1 a perturbed query-module hash is refused with dia_rollup_unavailable", grepl("dia_rollup_unavailable", refusal), refusal)
        }
    }
}

if (is_windows) {
    # KIT-285 step 5 (K285I-02): the real native rollup and the physical sample filter on a tiny store, each in a child R, against the R
    # reference routes; no temporary file left after the commits. Counted.
    root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "..", ".."), winslash = "/")
    route_script <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "check-dia-route.R")
    d2 <- new.env()
    source(route_script, local = d2)
    route <- tryCatch(d2$route_run(root, file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k285-d2")), error = function(e)
        list(lines = paste("D2 error:", conditionMessage(e)), ok = c(error = FALSE)))
    for (line in route$lines) check(line, FALSE, "", counts = FALSE)
    for (name in names(route$ok)) check(paste("D2", name), route$ok[[name]], "")
}

if (length(failures)) {
    cat(sprintf("KIT-134 CHECK FAILED: %s\n", paste(failures, collapse = "; ")))
    quit(save = "no", status = 1L)
}
cat("KIT-134 CHECK PASSED: the internal packages in the bundle\n")
