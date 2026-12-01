# KIT-295 diagnostic (KIT-160 fetch): one clean download of one file, no resume, and the comparison
# with the manifest (size, SHA-256, magic bytes). Usage: Rscript dl-check.R <ticket> <role> <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
a <- commandArgs(trailingOnly = TRUE)
m <- utils::read.delim(sprintf("%s/kit-%s/inputs.tsv", K295_KIT, a[[1L]]), colClasses = "character",
                       na.strings = character(), quote = "")
z <- m[m$role == a[[2L]], ]
dir.create(a[[3L]], recursive = TRUE, showWarnings = FALSE)
dest <- file.path(k295Tmp(), "dl-check.bin")
t0 <- Sys.time()
r <- k295Curl(c("-L", "--fail", "--max-time", "3000", "-D", file.path(a[[3L]], "response-headers.txt"), z$url), dest)
size <- if (file.exists(dest)) file.size(dest) else NA_real_
sha <- if (file.exists(dest)) k295Sha256(dest) else NA_character_
magic <- function(p, from) { con <- file(p, "rb"); on.exit(close(con)); seek(con, from); paste(sprintf("%02x", as.integer(readBin(con, "raw", 4L))), collapse = "") }
res <- data.frame(role = z$role, curl_exit = r$status, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                  declared_bytes = as.numeric(z$bytes), got_bytes = size, size_equal = size == as.numeric(z$bytes),
                  declared_sha256 = z$sha256, got_sha256 = sha, sha_equal = identical(sha, z$sha256),
                  magic_head = if (!is.na(size)) magic(dest, 0) else NA, magic_tail = if (!is.na(size)) magic(dest, size - 4) else NA)
k295Write(res, file.path(a[[3L]], "dl-check.tsv"))
# 64 MiB chunk hashes (dd bs=64M, index from 0, the last chunk partial), for the comparison with the laptop copy
if (file.exists(dest)) {
    con <- file(dest, "rb")
    chunk <- 64 * 1024^2
    idx <- 0L
    rows <- list()
    repeat {
        b <- readBin(con, "raw", chunk)
        if (!length(b)) break
        rows[[length(rows) + 1L]] <- data.frame(index = idx, sha256 = digest::digest(b, algo = "sha256", serialize = FALSE))
        idx <- idx + 1L
    }
    close(con)
    k295Write(do.call(rbind, rows), file.path(a[[3L]], "chunks.tsv"))
}
print(res, row.names = FALSE)
