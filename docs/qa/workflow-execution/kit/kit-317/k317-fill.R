# KIT-317 cache fill: download every public gold-standard input of the 0.9.1 counted harness ONCE, verify size and
# SHA-256 against the 0.9.1 manifests, and leave them as one cache folder (k317-cache-lib.R) that run-tests.yml saves
# as an actions/cache entry keyed by the manifest hash. Transport = the 0.9.1 amended harness code unchanged
# (k295-lib.R at 1e223c96b: https, then http, then ftp for ftp.pride.ebi.ac.uk; resume; 8 attempts; range reads for the
# IonStar zip members, so the 4 GB zip itself is never downloaded). No secret is read. No data value is printed.
# Usage (from the package root, request fetch_refs ["k295-run-fetchfix"]): Rscript <this file> <out dir>
SRC_COMMIT <- "1e223c96b0a29f632454d5d6ed1febdd68cbc20c"      # run commit of the VAL-557 amendment (k295-run-fetchfix)
KIT <- "docs/qa/workflow-execution/kit"
TICKETS <- c(160L, 161L, 162L, 163L, 165L, 166L, 168L)
source(file.path(KIT, "kit-317", "k317-cache-lib.R"))

out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tmpbase <- Sys.getenv("RUNNER_TEMP", tempdir())

# 1. the 0.9.1 harness code and manifests, read from git (nothing is checked out)
src <- file.path(tmpbase, "k317-src")
unlink(src, recursive = TRUE)
tree <- system2("git", c("ls-tree", "-r", "--name-only", SRC_COMMIT, "--", file.path(KIT, sprintf("kit-%d", TICKETS))),
                stdout = TRUE)
files <- c(file.path(KIT, "kit-295", "k295-lib.R"), grep("/(inputs|members-[^/]*)[.]tsv$", tree, value = TRUE))
for (f in files) {
    dir.create(file.path(src, dirname(f)), recursive = TRUE, showWarnings = FALSE)
    status <- system2("git", c("show", paste0(SRC_COMMIT, ":", f)), stdout = file.path(src, f))
    if (!identical(as.integer(status), 0L)) stop("cannot read ", f, " at ", SRC_COMMIT, call. = FALSE)
}
source(file.path(src, KIT, "kit-295", "k295-lib.R"))

# 2. the manifest the 0.9.1 tickets declare, against the committed input-manifest.tsv
expected <- do.call(rbind, lapply(TICKETS, function(t) {
    d <- file.path(src, KIT, sprintf("kit-%d", t))
    inp <- utils::read.delim(file.path(d, "inputs.tsv"), colClasses = "character", na.strings = character(), quote = "")
    do.call(rbind, lapply(seq_len(nrow(inp)), function(i) {
        x <- inp[i, ]
        if (t == 161L && x$role == "ionstar_zip") {
            mm <- utils::read.delim(file.path(d, "members-ionstar_zip.tsv"), colClasses = "character")
            data.frame(ticket = as.character(t), role = x$role, kind = "zip_member", name = mm$member, url = x$url,
                       sha256 = mm$sha256, bytes = as.numeric(mm$bytes), source_bytes = as.numeric(x$bytes),
                       stringsAsFactors = FALSE)
        } else {
            data.frame(ticket = as.character(t), role = x$role, kind = "whole", name = x$file, url = x$url,
                       sha256 = x$sha256, bytes = as.numeric(x$bytes), source_bytes = as.numeric(x$bytes),
                       stringsAsFactors = FALSE)
        }
    }))
}))
# the one declared extra row: the ERCC ExFold table, a pinned public input of the counted harness
# (counted.R at SRC_COMMIT, two call sites; kit-295/declaration-inputs.md item 11), not in any ticket inputs.tsv
extra <- data.frame(ticket = "counted.R", role = "ercc_exfold", kind = "whole", name = "cms_095046.txt",
                    url = "https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_095046.txt",
                    sha256 = "5151b394332477301851404d37b907cb6f27c9aaa2569e288531a839d6ca2b3b",
                    bytes = 4086, source_bytes = 4086, stringsAsFactors = FALSE)
expected <- rbind(expected, extra)
m <- k317ReadManifest()
rownames(m) <- NULL
rownames(expected) <- NULL
if (!identical(names(m), names(expected)) || !all(mapply(identical, as.list(m), as.list(expected)))) {
    stop("input-manifest.tsv differs from the 0.9.1 ticket manifests at ", SRC_COMMIT, " plus the declared ERCC ExFold row", call. = FALSE)
}
cat(sprintf("manifest: %d rows, %d distinct blobs, %.0f bytes; equals the 0.9.1 ticket manifests plus the ExFold row\n",
            nrow(m), nrow(k317Blobs(m)), sum(k317Blobs(m)$bytes)))

# 3. fill: whole files by the 0.9.1 download path, IonStar members by range
cache <- k317CacheDir()
unlink(cache, recursive = TRUE)
dir.create(file.path(cache, "blobs"), recursive = TRUE)
dl <- file.path(tmpbase, "k317-dl")
unlink(dl, recursive = TRUE)
dir.create(dl, recursive = TRUE)
Sys.setenv(K295_DL_LOG = file.path(out, "download.log"))
rows <- list()
add <- function(sha, name, bytes, ok, scheme, t0, msg = "") {
    rows[[length(rows) + 1L]] <<- data.frame(sha256 = substr(sha, 1L, 12L), name = name, bytes = bytes, ok = ok,
        scheme = scheme, seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
        message = substr(gsub("[\t\n]", " ", msg), 1L, 160L), stringsAsFactors = FALSE)
}
whole <- m[m$kind == "whole" & !duplicated(m$sha256), ]
for (i in seq_len(nrow(whole))) {
    w <- whole[i, ]
    t0 <- Sys.time()
    K295_STATE$scheme <- NA_character_
    options(k295.expected = stats::setNames(w$sha256, w$url))
    f <- file.path(dl, w$sha256)
    msg <- tryCatch({
        k295Download(w$url, f)
        if (file.size(f) != w$bytes || !identical(k317Sha256(f), w$sha256)) stop("size or SHA-256 differs", call. = FALSE)
        file.rename(f, k317Blob(cache, w$sha256))
        ""
    }, error = function(e) conditionMessage(e))
    unlink(f)
    add(w$sha256, w$name, w$bytes, !nzchar(msg), K295_STATE$scheme, t0, msg)
    cat(sprintf("%s %s %s\n", if (nzchar(msg)) "FAILED" else "ok", w$name, msg))
}
zm <- m[m$kind == "zip_member", ]
for (u in unique(zm$url)) {
    z <- zm[zm$url == u, ]
    t0 <- Sys.time()
    K295_STATE$scheme <- NA_character_
    mf <- file.path(dl, "members.tsv")
    k295Write(data.frame(member = z$name, sha256 = z$sha256, bytes = z$bytes), mf)
    got <- tryCatch(k295FetchZipMembers(u, z$source_bytes[[1L]], mf, file.path(dl, "members")),
                    error = function(e) conditionMessage(e))
    for (j in seq_len(nrow(z))) {
        ok <- is.data.frame(got) && identical(got$status[got$member == z$name[[j]]], "verified")
        msg <- if (is.data.frame(got)) "" else got
        if (ok && !file.exists(k317Blob(cache, z$sha256[[j]]))) {
            ok <- file.copy(file.path(dl, "members", z$name[[j]]), k317Blob(cache, z$sha256[[j]]))
        }
        add(z$sha256[[j]], paste0(z$role[[j]], ":", z$name[[j]]), z$bytes[[j]], ok, K295_STATE$scheme, t0, msg)
        cat(sprintf("%s %s %s\n", if (ok) "ok" else "FAILED", z$name[[j]], msg))
    }
}
res <- do.call(rbind, rows)
k295Write(res, file.path(out, "fill.tsv"))

# 4. re-hash the finished folder; only then the COMPLETE marker (run-tests.yml saves the cache only when it exists)
v <- k317VerifyAll(cache, m)
k295Write(v, file.path(out, "fill-verify.tsv"))
if (!all(res$ok) || !all(v$size_ok & v$sha_ok)) {
    cat("fill incomplete: no COMPLETE marker, nothing will be saved\n")
    quit(status = 1L)
}
file.copy(K317_MANIFEST, file.path(cache, "input-manifest.tsv"))
b <- k317Blobs(m)
writeLines(c(paste0("manifest_sha256=", k317Sha256(K317_MANIFEST)), paste0("blobs=", nrow(b)),
             paste0("bytes=", format(sum(b$bytes), scientific = FALSE)), paste0("filled=", k295Now()),
             paste0("source_commit=", SRC_COMMIT)), file.path(cache, "COMPLETE"))
writeLines(c(paste0("manifest_sha256=", k317Sha256(K317_MANIFEST)), paste0("blobs=", nrow(b)),
             paste0("bytes=", format(sum(b$bytes), scientific = FALSE)), paste0("rows_ok=", sum(res$ok), "/", nrow(res)),
             paste0("schemes=", paste(sort(unique(stats::na.omit(res$scheme))), collapse = ","))),
           file.path(out, "cache-summary.txt"))
cat("cache complete:", nrow(b), "blobs,", format(sum(b$bytes), scientific = FALSE), "bytes\n")
