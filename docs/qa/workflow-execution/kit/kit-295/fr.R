# KIT-295 gate F-R: does PRIDE serve the IonStar zip by byte range? Reads the central directory and
# the four members by range and checks each against its MANIFEST SHA-256 (members-ionstar_zip.tsv).
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
m <- utils::read.delim(file.path(K295_KIT, "kit-161", "inputs.tsv"), colClasses = "character",
                       na.strings = character(), quote = "")
z <- m[m$role == "ionstar_zip", ]
t0 <- Sys.time()
head <- k295Head(z$url)
res <- tryCatch(
    k295FetchZipMembers(z$url, as.numeric(z$bytes), file.path(K295_KIT, "kit-161", "members-ionstar_zip.tsv"),
                        file.path(k295Tmp(), "fr-members")),
    error = function(e) data.frame(member = NA_character_, status = paste("error:", class(e)[[1L]]),
                                   bytes = NA_real_, sha_ok = FALSE))
res$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
k295Write(res, file.path(out, "fr-members.tsv"))
verdict <- data.frame(zip_bytes_served = head$length, zip_bytes_declared = as.numeric(z$bytes),
                      accept_ranges = head$ranges, http_code = head$code,
                      members_verified = sum(res$status == "verified"), members = nrow(res),
                      gate_F_R = if (all(res$status == "verified")) "passed" else "failed")
k295Write(verdict, file.path(out, "fr-verdict.tsv"))
print(verdict, row.names = FALSE)
print(res, row.names = FALSE)
