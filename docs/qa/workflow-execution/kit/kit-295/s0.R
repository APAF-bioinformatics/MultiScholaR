# KIT-295 stage S0 (3.2 item 5): sizes, HEAD results and URL liveness of every declared input, the
# SHA-256 of every input record and preparation file. Downloads nothing large.
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tickets <- c(160, 161, 162, 163, 165, 166, 168)
live <- list()
for (n in tickets) {
    f <- sprintf("%s/kit-%d/inputs.tsv", K295_KIT, n)
    m <- utils::read.delim(f, colClasses = "character", na.strings = character(), quote = "")
    for (i in seq_len(nrow(m))) {
        h <- if (grepl("^https://", m$url[[i]])) k295Head(m$url[[i]]) else
            list(code = NA_integer_, length = NA_real_, ranges = NA_character_, curl = NA_integer_)
        live[[length(live) + 1L]] <- data.frame(
            ticket = sprintf("KIT-%d", n), role = m$role[[i]], url_host = sub("^https://([^/]+)/.*", "\\1", m$url[[i]]),
            declared_bytes = as.numeric(m$bytes[[i]]), http_code = h$code, served_bytes = h$length,
            size_agrees = if (is.na(h$length)) NA else h$length == as.numeric(m$bytes[[i]]),
            accept_ranges = h$ranges, code_get_after_head_refused = h$code_get %||% NA_integer_,
            declared_sha256 = m$sha256[[i]], stringsAsFactors = FALSE)
    }
}
# the Bioconductor tarballs are pinned by both the current and the archive URL (3.2 item 4)
arch <- list(airway = c("https://bioconductor.org/packages/3.23/data/experiment/src/contrib/airway_1.32.0.tar.gz",
                         "https://bioconductor.org/packages/3.23/data/experiment/src/contrib/Archive/airway/airway_1.32.0.tar.gz"),
             seqc = c("https://bioconductor.org/packages/3.23/data/experiment/src/contrib/seqc_1.46.0.tar.gz",
                      "https://bioconductor.org/packages/3.23/data/experiment/src/contrib/Archive/seqc/seqc_1.46.0.tar.gz"))
bio <- do.call(rbind, lapply(names(arch), function(p) do.call(rbind, lapply(seq_along(arch[[p]]), function(j) {
    h <- k295Head(arch[[p]][[j]])
    data.frame(package = p, which = c("current", "archive")[[j]], http_code = h$code,
               served_bytes = h$length, stringsAsFactors = FALSE)
}))))
k295Write(do.call(rbind, live), file.path(out, "liveness.tsv"))
k295Write(bio, file.path(out, "bioconductor-urls.tsv"))
files <- c(Sys.glob(sprintf("%s/kit-1*/%s", K295_KIT, c("inputs.tsv", "prepare.R", "members-*.tsv"))),
           Sys.glob(sprintf("%s/kit-1*/tests/test-prepare.R", K295_KIT)),
           sprintf("%s/kit-%d/ticket-snapshot.md", K295_KIT, c(160:166, 168)))
k295Write(data.frame(file = files, sha256 = vapply(files, k295Sha256, ""), bytes = file.size(files)),
          file.path(out, "input-hashes.tsv"))
k295Write(data.frame(started = k295Now(), commit = system2("git", c("rev-parse", "HEAD"), stdout = TRUE)),
          file.path(out, "s0-meta.tsv"))
print(do.call(rbind, live)[, c("ticket", "role", "http_code", "size_agrees", "accept_ranges")], row.names = FALSE)
print(bio, row.names = FALSE)
