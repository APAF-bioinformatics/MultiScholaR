# KIT-167 phase 2: resolve the URLs of the inputs the validation's `draft-inputs.tsv` names (runner only, read only):
# the GEO supplementary file names of the four series, the INSDC genome GFF of each shipped reference's assembly (the
# folder name is not derivable), and the NCBI BLAST+ release folder with its checksum file. Writes <out>/resolved.tsv
# (kind, key, url, bytes) and prints one KIT167 line per row. No data are read.
# Usage: Rscript resolve-inputs.R <out dir>
arguments <- commandArgs(trailingOnly = TRUE)
out <- normalizePath(if (length(arguments)) arguments[[1L]] else "resolve-out", mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
options(timeout = 300)
read_text <- function(url) tryCatch(paste(readLines(url, warn = FALSE), collapse = "\n"), error = function(e) "")
listing <- function(folder) {
    text <- read_text(folder)
    files <- unique(sub("^href=\"(.*)\"$", "\\1", regmatches(text, gregexpr("href=\"[^\"?]+\"", text))[[1L]]))
    files <- files[!grepl("^/|^\\.\\.", files)]
    if (!length(files)) {
        lines <- strsplit(read_text(sub("^https://", "ftp://", folder)), "\n", fixed = TRUE)[[1L]]
        files <- sub("^.*[[:space:]]", "", trimws(lines[nzchar(trimws(lines))]))
    }
    files
}
size_of <- function(url) {
    h <- tryCatch(curlGetHeaders(url, redirect = TRUE), error = function(e) character())
    n <- grep("^content-length:", tolower(h), value = TRUE)
    if (length(n)) as.numeric(sub("^content-length: *", "", utils::tail(n, 1L))) else NA_real_
}
rows <- list()
add <- function(kind, key, url) {
    rows[[length(rows) + 1L]] <<- data.frame(kind = kind, key = key, url = url, bytes = size_of(url),
                                              stringsAsFactors = FALSE)
    cat(sprintf("KIT167 %s %s %s %s\n", kind, key, url, rows[[length(rows)]]$bytes))
}
for (series in c("GSE152966", "GSE152843", "GSE152835", "GSE152824")) {
    folder <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/suppl/", substr(series, 1, 6), series)
    for (f in listing(folder)) add("geo", series, paste0(folder, f))
}
assemblies <- c(UP000000625 = "GCA_000005845.2", UP000008816 = "GCA_000013425.1", UP000000265 = "GCA_000016305.1",
                UP000000750 = "GCA_000006785.2")
for (upid in names(assemblies)) {
    a <- assemblies[[upid]]
    d <- sub("^GC[AF]_([0-9]+)\\..*$", "\\1", a)
    base <- sprintf("https://ftp.ncbi.nlm.nih.gov/genomes/all/%s/%s/%s/%s/", substr(a, 1, 3), substr(d, 1, 3),
                    substr(d, 4, 6), substr(d, 7, 9))
    folder <- sub("/$", "", grep(paste0("^", a, "_"), listing(base), value = TRUE)[1L])
    add("genome_gff", upid, sprintf("%s%s/%s_genomic.gff.gz", base, folder, folder))
}
blast <- "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/"
for (f in grep("^[0-9]", listing(blast), value = TRUE)) cat(sprintf("KIT167 blast_release %s\n", f))
latest <- "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/"
for (f in grep("x64-linux\\.tar\\.gz", listing(latest), value = TRUE)) add("blast", "LATEST", paste0(latest, f))
utils::write.table(do.call(rbind, rows), file.path(out, "resolved.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
