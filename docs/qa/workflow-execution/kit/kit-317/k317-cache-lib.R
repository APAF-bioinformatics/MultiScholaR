# KIT-317 public-input cache: helpers shared by the fill script and the restore-and-verify check.
# The cache is one folder (default $RUNNER_TEMP/k317-input-cache, or env K317_INPUT_CACHE):
#   blobs/<sha256>        one file per distinct input (IonStar: its four verified zip members, not the 4 GB zip)
#   input-manifest.tsv    copy of the manifest the cache was filled against
#   COMPLETE              written last, after every blob was re-hashed; names the manifest hash
# Nothing here reads a secret. Every byte that leaves the cache is checked by size and SHA-256 first.

K317_MANIFEST <- "docs/qa/workflow-execution/kit/kit-317/input-manifest.tsv"

k317CacheDir <- function() {
    Sys.getenv("K317_INPUT_CACHE", file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k317-input-cache"))
}

k317Sha256 <- function(path) digest::digest(file = path, algo = "sha256")

k317Refuse <- function(class, message) {
    stop(structure(class = c(class, "k317_refusal", "error", "condition"),
                   list(message = message, call = NULL)))
}

k317ReadManifest <- function(path = K317_MANIFEST) {
    m <- utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "")
    need <- c("ticket", "role", "kind", "name", "url", "sha256", "bytes", "source_bytes")
    if (!all(need %in% names(m))) stop("input manifest lacks columns: ", paste(setdiff(need, names(m)), collapse = ", "), call. = FALSE)
    if (!all(grepl("^[0-9a-f]{64}$", m$sha256)) || !all(m$kind %in% c("whole", "zip_member"))) {
        stop("input manifest is not valid", call. = FALSE)
    }
    m$bytes <- as.numeric(m$bytes)
    m$source_bytes <- as.numeric(m$source_bytes)
    m
}

k317Blob <- function(cache, sha256) file.path(cache, "blobs", sha256)

#' Distinct blobs of a manifest: sha256 and bytes
k317Blobs <- function(m) m[!duplicated(m$sha256), c("sha256", "bytes")]

#' Size then SHA-256 of one blob against the manifest; FALSE when absent or different
k317BlobOk <- function(cache, sha256, bytes) {
    p <- k317Blob(cache, sha256)
    file.exists(p) && file.size(p) == bytes && identical(k317Sha256(p), sha256)
}

#' Is the folder a complete cache for this manifest? Cheap: marker, manifest hash, blob presence and size.
#' Returns TRUE or refuses (k317_cache_absent, k317_cache_manifest_differs, k317_cache_incomplete).
k317CacheStatus <- function(cache, manifest_path = K317_MANIFEST) {
    marker <- file.path(cache, "COMPLETE")
    if (!file.exists(marker)) k317Refuse("k317_cache_absent", paste("no COMPLETE marker in", cache))
    want <- k317Sha256(manifest_path)
    got <- sub("^manifest_sha256=", "", grep("^manifest_sha256=", readLines(marker, warn = FALSE), value = TRUE))
    if (!identical(got, want)) k317Refuse("k317_cache_manifest_differs", "the cache was filled against another manifest")
    b <- k317Blobs(k317ReadManifest(manifest_path))
    p <- k317Blob(cache, b$sha256)
    if (!all(file.exists(p) & file.size(p) == b$bytes)) k317Refuse("k317_cache_incomplete", "a blob is absent or has another size")
    TRUE
}

#' Hash every blob of the cache: one row per manifest row, size_ok and sha_ok (each distinct blob is hashed once)
k317VerifyAll <- function(cache, m) {
    memo <- new.env()
    rows <- lapply(seq_len(nrow(m)), function(i) {
        s <- m$sha256[[i]]
        p <- k317Blob(cache, s)
        size_ok <- file.exists(p) && file.size(p) == m$bytes[[i]]
        if (is.null(memo[[s]])) memo[[s]] <- size_ok && identical(k317Sha256(p), s)
        data.frame(ticket = m$ticket[[i]], role = m$role[[i]], name = m$name[[i]], bytes = m$bytes[[i]],
                   size_ok = size_ok, sha_ok = memo[[s]], stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

#' Copy one blob out of the cache to `destfile` and verify it; a mismatch deletes the copy and refuses
k317Copy <- function(cache, sha256, bytes, destfile) {
    src <- k317Blob(cache, sha256)
    if (!file.exists(src)) k317Refuse("k317_cache_miss", paste("blob", substr(sha256, 1L, 12L), "is not in the cache"))
    dir.create(dirname(destfile), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(src, destfile, overwrite = TRUE)) k317Refuse("k317_cache_copy", "copy from the cache failed")
    if (file.size(destfile) != bytes || !identical(k317Sha256(destfile), sha256)) {
        unlink(destfile)
        k317Refuse("k317_cache_mismatch", paste("blob", substr(sha256, 1L, 12L), "differs from the manifest: refused"))
    }
    invisible(destfile)
}

#' The `download = (url, destfile)` function for msrval::valFetchInputs (as k295Download was): serves a declared
#' URL from the cache after size and SHA-256 checks. A URL the manifest does not hold, or a mismatching blob,
#' refuses. Only when the request declares env K317_ALLOW_DOWNLOAD=1 does a cache MISS (never a mismatch) fall
#' through to `fallback(url, destfile)` (the transport of the 0.9.1 harness, k295Download); the manifest hash is
#' still enforced by valFetchInputs afterwards.
k317Download <- function(cache = k317CacheDir(), manifest = K317_MANIFEST, fallback = NULL) {
    m <- k317ReadManifest(manifest)
    m <- m[m$kind == "whole", ]
    function(url, destfile) {
        i <- which(m$url == url)
        if (length(i) == 0L || !file.exists(k317Blob(cache, m$sha256[[i[[1L]]]]))) {
            if (identical(Sys.getenv("K317_ALLOW_DOWNLOAD"), "1") && is.function(fallback)) return(fallback(url, destfile))
            k317Refuse("k317_cache_miss", paste("not in the input cache:", url))
        }
        k317Copy(cache, m$sha256[[i[[1L]]]], m$bytes[[i[[1L]]]], destfile)
    }
}

#' The verified IonStar (or any zip_member) files of one ticket role, copied to `exdir/<member>`
k317RestoreMembers <- function(ticket, role, exdir, cache = k317CacheDir(), manifest = K317_MANIFEST) {
    m <- k317ReadManifest(manifest)
    m <- m[m$ticket == as.character(ticket) & m$role == role & m$kind == "zip_member", ]
    if (!nrow(m)) k317Refuse("k317_cache_miss", paste("no cached members for", ticket, role))
    vapply(seq_len(nrow(m)), function(i) {
        k317Copy(cache, m$sha256[[i]], m$bytes[[i]], file.path(exdir, m$name[[i]]))
    }, character(1L))
}
