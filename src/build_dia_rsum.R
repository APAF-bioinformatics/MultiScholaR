# Build only at package installation, never at analysis runtime.
# The native route is qualified on Linux x86_64 and on Windows x86-64 (R reports the machine as "x86-64" there; "x86_64" is
# accepted too), both with 80-bit long double. `folder` names the manifest folder; an unqualified platform keeps the Linux
# folder name and `supported = FALSE`, as before. (A plain function so a test can read it from this file.)
native_platform <- function(info, longdouble_digits) {
    sysname <- info[["sysname"]]
    machine <- info[["machine"]]
    folder <- if (identical(sysname, "Linux") && identical(machine, "x86_64")) "linux_amd64" else
        if (identical(sysname, "Windows") && machine %in% c("x86-64", "x86_64")) "windows_amd64" else NA_character_
    list(folder = if (is.na(folder)) "linux_amd64" else folder, windows = identical(folder, "windows_amd64"),
        supported = !is.na(folder) && isTRUE(longdouble_digits == 64))
}
platform <- native_platform(Sys.info(), .Machine$longdouble.digits)
destination <- file.path("inst", "duckdb", platform$folder)
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
supported <- platform$supported
manifest <- list(schema = 3L, supported = supported, platform = platform$folder,
    duckdb = "1.5.5", duckplyr = "1.2.1", api = "v1.2.0", longdouble_digits = 64L,
    runtime_release_status = "held",
    release_holds = c("scoped_unsigned_exact_sum", "pinned_private_duckdb_relation_bridge"),
    configure_invocation = '"${R_HOME}/bin/Rscript" --vanilla src/build_dia_rsum.R')
manifest$fastduckdb <- NULL
manifest$dependencies <- lapply(c("duckdb", "duckplyr"), function(package) {
    root <- system.file(package = package)
    paths <- list.files(root, "[.](rdb|rdx|so|dll)$", recursive = TRUE)
    if (!nzchar(root) || !length(paths)) stop("exact-sum dependency artifacts are missing")
    list(package = package, files = stats::setNames(vapply(paths,
        function(path) digest::digest(file = file.path(root, path), algo = "sha256"),
        character(1)), paths))
})
if (requireNamespace("fastduckdb", quietly = TRUE) &&
    "parquet_writer_capabilities" %in% getNamespaceExports("fastduckdb")) {
    capability <- fastduckdb::parquet_writer_capabilities()
    binary <- getLoadedDLLs()[["fastduckdb"]][["path"]]
    writer_root <- system.file(package = "fastduckdb")
    writer_files <- c("R/fastduckdb.rdb", "R/fastduckdb.rdx", "NAMESPACE")
    writer_hashes <- stats::setNames(vapply(writer_files, function(path)
        digest::digest(file = file.path(writer_root, path), algo = "sha256"), character(1)), writer_files)
    manifest$fastduckdb <- list(capability = capability, files = writer_hashes,
        binary_sha256 = digest::digest(file = binary, algo = "sha256"))
}
# The historical unsigned extension is a Linux artifact: Windows builds only the native provider (workflow_dia_exact_sum.c).
if (supported && !platform$windows) {
    compiler <- Sys.which("cc")
    if (!nzchar(compiler)) stop("DIA exact-sum installation requires a C compiler")
    flags <- c("-std=c11", "-O2", "-fPIC", "-shared", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
        "-DDUCKDB_EXTENSION_API_VERSION_MAJOR=1", "-DDUCKDB_EXTENSION_API_VERSION_MINOR=2",
        "-DDUCKDB_EXTENSION_API_VERSION_PATCH=0", "-I", "src")
    library <- tempfile("dia_rsum-", fileext = ".so")
    status <- system2(compiler, c(flags, "src/dia_rsum.c", "-o", shQuote(library)))
    if (status != 0L) stop("DIA exact-sum extension compilation failed")
    output <- file.path(destination, "dia_rsum.duckdb_extension")
    stopifnot(file.copy(library, output, overwrite = TRUE))
    # DuckDB C extension footer: upstream extension-ci-tools ef15a2a format.
    con <- file(output, "ab")
    writeBin(c(as.raw(c(0, 147, 4, 16)), charToRaw("duckdb_signature"), as.raw(c(128, 4))), con)
    for (field in c("", "", "", "C_STRUCT", "dia025-v1", "v1.2.0", "linux_amd64", "4")) {
        bytes <- charToRaw(field)
        writeBin(c(bytes, raw(32L - length(bytes))), con)
    }
    writeBin(raw(256L), con)
    close(con)
    unlink(library)
    manifest$binary_sha256 <- digest::digest(file = output, algo = "sha256")
    inputs <- c("src/dia_rsum.c", "src/duckdb.h", "src/duckdb_extension.h",
        "src/build_dia_rsum.R", "configure")
    manifest$source_sha256 <- stats::setNames(vapply(inputs,
        function(path) digest::digest(file = path, algo = "sha256"), character(1)), basename(inputs))
    manifest$compiler <- system2(compiler, "--version", stdout = TRUE)[[1L]]
    manifest$flags <- flags
}
# Native provider admission is independent of the historical unsigned extension.
callback <- function(path) {
    lines <- readLines(path, warn = FALSE)
    first <- grep("^static void dia_rsum\\(", lines)
    last <- grep("^}", lines)[grep("^}", lines) > first][[1L]]
    paste(lines[seq.int(first, last)], collapse = "\n")
}
stopifnot(identical(callback("src/dia_rsum.c"), callback("src/workflow_dia_exact_sum.c")))
query_manifest <- system.file("query-manifest.rds", package = "fastduckdb")
if (nzchar(query_manifest)) {
    manifest$native_query <- list(api = "duckdb-c-scope-v1", registration = "dia_ordered_sum_v1",
        runtime_release_status = "unqualified", unsigned_loading = FALSE,
        kernel_sha256 = digest::digest(callback("src/dia_rsum.c"), algo = "sha256", serialize = FALSE),
        provider_source_sha256 = digest::digest(file = "src/workflow_dia_exact_sum.c", algo = "sha256"),
        query_manifest_sha256 = digest::digest(file = query_manifest, algo = "sha256"),
        query_binary_sha256 = digest::digest(file = system.file(
            if (nzchar(.Platform$r_arch)) file.path("libs", .Platform$r_arch) else "libs",
            paste0("fastduckdb_query", .Platform$dynlib.ext), package = "fastduckdb"), algo = "sha256"))
}
saveRDS(manifest, file.path(destination, "manifest.rds"), compress = FALSE, version = 3)
