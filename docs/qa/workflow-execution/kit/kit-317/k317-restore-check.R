# KIT-317 restore-and-verify: the cache restored by run-tests.yml must be complete for the committed manifest, every blob
# must hash to its manifest SHA-256, every file must come out through the `download` function and the member copier
# of k317-cache-lib.R verified, and a damaged blob or an unknown URL must be REFUSED. No network is used.
# Usage (package root): Rscript <this file> <out dir>
source("docs/qa/workflow-execution/kit/kit-317/k317-cache-lib.R")
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cache <- k317CacheDir()
m <- k317ReadManifest()
checks <- list()
chk <- function(what, ok, detail = "") checks[[length(checks) + 1L]] <<- data.frame(check = what, ok = isTRUE(ok), detail = substr(detail, 1L, 200L))
refused <- function(expr, class) tryCatch({ expr; "no refusal" }, error = function(e) if (inherits(e, class)) "refused" else paste("other:", class(e)[[1L]]))

st <- tryCatch(k317CacheStatus(cache), error = function(e) conditionMessage(e))
chk("cache complete for the committed manifest", isTRUE(st), if (isTRUE(st)) "" else st)
if (isTRUE(st)) {
    chk("cache copy of the manifest is the committed one", identical(k317Sha256(file.path(cache, "input-manifest.tsv")), k317Sha256(K317_MANIFEST)))
    v <- k317VerifyAll(cache, m)
    utils::write.table(v, file.path(out, "restore-verify.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    chk("every manifest row: size and SHA-256 of the restored blob", all(v$size_ok & v$sha_ok), sprintf("%d rows", nrow(v)))
    # served through the download function, as valFetchInputs would call it
    dest <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k317-restore-dest")
    unlink(dest, recursive = TRUE)
    dl <- k317Download(cache)
    w <- m[m$kind == "whole", ]
    got <- vapply(seq_len(nrow(w)), function(i) {
        f <- file.path(dest, w$ticket[[i]], w$name[[i]])
        tryCatch({ dl(w$url[[i]], f); file.exists(f) && file.size(f) == w$bytes[[i]] && identical(k317Sha256(f), w$sha256[[i]]) },
                 error = function(e) FALSE)
    }, logical(1L))
    chk("every whole file out through k317Download, verified", all(got), sprintf("%d of %d", sum(got), length(got)))
    ex <- m[m$role == "ercc_exfold", ]
    chk("the ERCC ExFold row is served through k317Download, verified (4,086 bytes)",
        nrow(ex) == 1L && ex$bytes == 4086 && file.exists(file.path(dest, ex$ticket, ex$name)) && got[match(ex$name, w$name)])
    z <- unique(m[m$kind == "zip_member", c("ticket", "role")])
    zok <- vapply(seq_len(nrow(z)), function(i) {
        p <- tryCatch(k317RestoreMembers(z$ticket[[i]], z$role[[i]], file.path(dest, "members")), error = function(e) NULL)
        !is.null(p) && all(file.exists(p))
    }, logical(1L))
    chk("zip members out through k317RestoreMembers, verified", all(zok))
    # refusal: a damaged blob, an absent blob, an unknown URL (no download is attempted)
    tiny <- w[which.min(w$bytes), ]
    bad <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k317-bad-cache")
    unlink(bad, recursive = TRUE)
    dir.create(file.path(bad, "blobs"), recursive = TRUE)
    writeLines("damaged", k317Blob(bad, tiny$sha256))
    chk("a damaged blob is refused (k317_cache_mismatch)",
        identical(refused(k317Download(bad)(tiny$url, file.path(dest, "bad")), "k317_cache_mismatch"), "refused"))
    chk("a damaged blob is not left behind", !file.exists(file.path(dest, "bad")))
    chk("an absent blob is refused (k317_cache_miss), no silent download",
        identical(refused(k317Download(bad)(w$url[[1L]], file.path(dest, "miss")), "k317_cache_miss"), "refused"))
    chk("an unknown URL is refused (k317_cache_miss)",
        identical(refused(k317Download(cache)("https://example.invalid/x", file.path(dest, "x")), "k317_cache_miss"), "refused"))
}
res <- do.call(rbind, checks)
utils::write.table(res, file.path(out, "restore-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
if (!all(res$ok)) quit(status = 1L)
