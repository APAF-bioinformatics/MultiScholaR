# KIT-295 fetch-only lifecycle (amendment-fetchfix): fetches exactly the inputs the cox-full and ion1-full cells
# need (kit-161 cox_zip, the two FASTA files, the four IonStar zip members) through the repaired transport path and
# writes one table: member, bytes, sha256 match, scheme used, seconds. No data values, no cell is run.
# Usage: Rscript fetch-check.R <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
kit <- file.path(K295_KIT, "kit-161")
m <- utils::read.delim(file.path(kit, "inputs.tsv"), colClasses = "character", na.strings = character(), quote = "")
dest <- file.path(k295Tmp(), "fetch-check")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(K295_DL_LOG = file.path(out, "fetch-check-download.log"))
rows <- list()
add <- function(member, bytes, ok, scheme, t0) {
    rows[[length(rows) + 1L]] <<- data.frame(member = member, bytes = bytes, sha256_match = ok,
        scheme = scheme, seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
        stringsAsFactors = FALSE)
}
err_row <- function(member, t0, e) add(member, NA_real_, FALSE, paste("error:", class(e)[[1L]]), t0)

# whole files by the download path: cox_zip and the two FASTA files
for (role in c("cox_zip", "fasta_human", "fasta_ecoli")) {
    z <- m[m$role == role, ]
    f <- file.path(dest, z$file)
    options(k295.expected = stats::setNames(z$sha256, z$url))
    K295_STATE$scheme <- NA_character_
    t0 <- Sys.time()
    tryCatch({
        k295Download(z$url, f)
        add(z$file, file.size(f), identical(k295Sha256(f), z$sha256) && file.size(f) == as.numeric(z$bytes),
            K295_STATE$scheme, t0)
    }, error = function(e) err_row(z$file, t0, e))
}
# the declared Cox members, from the downloaded zip
mc <- utils::read.delim(file.path(kit, "members-cox_zip.tsv"), colClasses = "character", stringsAsFactors = FALSE)
zf <- file.path(dest, m$file[m$role == "cox_zip"])
for (i in seq_len(nrow(mc))) {
    t0 <- Sys.time()
    tryCatch({
        p <- utils::unzip(zf, files = mc$member[[i]], exdir = file.path(dest, "cox-members"))
        add(paste0("cox_zip:", mc$member[[i]]), file.size(p),
            file.size(p) == as.numeric(mc$bytes[[i]]) && identical(k295Sha256(p), mc$sha256[[i]]), "zip", t0)
    }, error = function(e) err_row(paste0("cox_zip:", mc$member[[i]]), t0, e))
}
# the four IonStar zip members, by range (central directory first)
z <- m[m$role == "ionstar_zip", ]
mi <- utils::read.delim(file.path(kit, "members-ionstar_zip.tsv"), colClasses = "character", stringsAsFactors = FALSE)
cdir <- tryCatch(k295ZipDirectory(z$url, as.numeric(z$bytes)), error = function(e) e)
if (inherits(cdir, "error")) {
    add("ionstar_zip:central_directory", NA_real_, FALSE, paste("error:", class(cdir)[[1L]]), Sys.time())
} else {
    for (i in seq_len(nrow(mi))) {
        t0 <- Sys.time()
        K295_STATE$scheme <- NA_character_
        tryCatch({
            e <- cdir[cdir$name == mi$member[[i]], , drop = FALSE]
            if (nrow(e) != 1L) stop("absent", call. = FALSE)
            p <- file.path(dest, "ionstar-members", mi$member[[i]])
            k295ZipMember(z$url, e, p)
            add(paste0("ionstar_zip:", mi$member[[i]]), file.size(p),
                file.size(p) == as.numeric(mi$bytes[[i]]) && identical(k295Sha256(p), mi$sha256[[i]]),
                K295_STATE$scheme, t0)
        }, error = function(e) err_row(paste0("ionstar_zip:", mi$member[[i]]), t0, e))
    }
}
res <- do.call(rbind, rows)
k295Write(res, file.path(out, "fetch-check.tsv"))
print(res, row.names = FALSE)
if (!all(res$sha256_match)) quit(status = 1L)
