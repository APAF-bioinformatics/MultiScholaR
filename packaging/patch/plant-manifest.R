# KIT-367, verification only (never part of a shipped patch): the case of a patch payload built against another fastduckdb.
# Usage: Rscript --vanilla plant-manifest.R <manifest.rds>
# Sets the two fastduckdb DLL hashes the admission check compares to 64 zeros and saves the file as configure.win does
# (uncompressed, version 3), so the payload's manifest names a build that is not on the machine.
path <- commandArgs(trailingOnly = TRUE)[[1L]]
manifest <- readRDS(path)
stopifnot(is.character(manifest$fastduckdb$binary_sha256), is.character(manifest$native_query$query_binary_sha256))
manifest$fastduckdb$binary_sha256 <- strrep("0", 64L)
manifest$native_query$query_binary_sha256 <- strrep("0", 64L)
saveRDS(manifest, path, compress = FALSE, version = 3L)
cat("planted:", path, "\n")
