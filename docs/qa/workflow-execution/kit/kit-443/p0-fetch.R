# KIT-443 P0 (R10-04, K443P-09; ledger VAL-1065, VAL-1078): the public sepsis metabolomics deposit and the data owner's records.
# Runs on a GitHub runner only (run-tests `scripts`). No MultiScholaR code is used; only curl, digest and jsonlite.
#   1. MetaboLights MTBLS1898: every file of the public study folder up to MAX_BYTES is fetched; source URL, bytes, sha256 and the
#      server's Last-Modified are recorded (p0-metabolights.tsv, laid out as the MANIFEST's fields). Larger files are listed with
#      their size only. The files themselves are NOT written to the output folder.
#   2. BPA CKAN (public, licence CC-BY-4.0-AU) for S. aureus BPH2900: every reply is saved with its sha256 (ckan/*.json), the records
#      are flattened to one row each (p0-ckan-records.tsv: scalar fields only), and the design table the driver reads
#      (p0-design-bph2900.tsv: omic type, sample number, medium, replicate) is derived from them with VAL-755 NOT applied here
#      (the driver applies it; the CKAN number is recorded as found).
#   3. The MAF sample columns are matched to the CKAN sample numbers (p0-maf-columns.tsv: column names and whether a CKAN record
#      has that number); no value of any file is written.
# Usage: Rscript p0-fetch.R <out_dir>
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else "p0-out"
dir.create(file.path(out_dir, "ckan"), showWarnings = FALSE, recursive = TRUE)
work <- tempfile("p0-"); dir.create(work)
MAX_BYTES <- 5e6
ts <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "Australia/Sydney")
sha <- function(path) digest::digest(file = path, algo = "sha256")
get_text <- function(url) rawToChar(curl::curl_fetch_memory(url)$content)

# 1. MetaboLights ------------------------------------------------------------------------------------------------------
base <- "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1898/"
index <- get_text(base)
hrefs <- unique(regmatches(index, gregexpr('href="[^"?/][^"]*"', index))[[1L]])
files <- utils::URLdecode(sub('^href="(.*)"$', "\\1", hrefs))
files <- files[!grepl("^(https?:|\\.\\.|/)", files)]
dirs <- files[grepl("/$", files)]
files <- files[!grepl("/$", files)]
cat(sprintf("sub-folders listed, not fetched: %s\n", paste(dirs, collapse = " ")))
cat(sprintf("MTBLS1898 folder lists %d entries: %s\n", length(files), paste(files, collapse = " | ")))
rows <- list()
for (f in files) {
    url <- paste0(base, utils::URLencode(f))
    head <- curl::curl_fetch_memory(url, handle = curl::new_handle(nobody = TRUE))
    h <- curl::parse_headers_list(head$headers)
    size <- suppressWarnings(as.numeric(h[["content-length"]])); if (length(size) != 1L) size <- NA_real_
    modified <- if (!is.null(h[["last-modified"]])) paste("Last-Modified", h[["last-modified"]]) else "not recorded"
    if (is.na(size) || size > MAX_BYTES) {
        rows[[length(rows) + 1L]] <- data.frame(file = f, source_url = url, bytes = size, sha256 = "not fetched (above 5 MB or size unknown)",
            published_at_source = modified, stringsAsFactors = FALSE)
        next
    }
    path <- file.path(work, f)
    curl::curl_download(url, path, quiet = TRUE)
    rows[[length(rows) + 1L]] <- data.frame(file = f, source_url = url, bytes = file.size(path), sha256 = sha(path),
        published_at_source = modified, stringsAsFactors = FALSE)
}
mtbls <- do.call(rbind, rows)
manifest <- data.frame(folder = "sepsis/MTBLS1898", file = mtbls$file, source_url = mtbls$source_url, accession = "MetaboLights MTBLS1898",
    bytes = mtbls$bytes, sha256 = mtbls$sha256, published_at_source = mtbls$published_at_source,
    match = "bytes and sha256 recomputed at runner fetch",
    licence = "EMBL-EBI Terms of Use; data owner Bioplatforms Australia, CC-BY-4.0-AU as the data owner's record states (no licence URL)",
    redistributable = "yes", ticket = "KIT-443 P0", date_retrieved = format(Sys.time(), "%Y-%m-%d", tz = "Australia/Sydney"),
    notes = "runner fetch, run-tests script p0-fetch.R; metabolomics of S. aureus BPH2900 (GC-MS and LC-MS MAF, s_, a_, i_ files)",
    stringsAsFactors = FALSE)
utils::write.table(manifest, file.path(out_dir, "p0-metabolights.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(mtbls[c("file", "bytes", "sha256")], row.names = FALSE)

# 2. BPA CKAN ------------------------------------------------------------------------------------------------------------
api <- "https://data.bioplatforms.com/api/3/action/package_search"
queries <- c(a = "q=BPH2900&fq=organization:bpa-sepsis", b = "q=BPH2900", c = "fq=strain_or_isolate:*BPH2900*")
records <- list(); used <- NA_character_; page <- 0L
for (name in names(queries)) {
    url <- sprintf("%s?%s&rows=100&start=0", api, queries[[name]])
    reply <- tryCatch(get_text(url), error = function(e) NULL)
    parsed <- if (!is.null(reply)) tryCatch(jsonlite::fromJSON(reply, simplifyVector = FALSE), error = function(e) NULL)
    cat(sprintf("CKAN query %s: %s\n", name, if (is.null(parsed)) "no valid reply" else sprintf("count %s", parsed$result$count)))
    if (!is.null(parsed) && isTRUE(parsed$success) && parsed$result$count > 0L) { used <- name; break }
}
if (is.na(used)) stop("no CKAN query returned a record for BPH2900")
total <- parsed$result$count
start <- 0L
repeat {
    url <- sprintf("%s?%s&rows=100&start=%d", api, queries[[used]], start)
    file <- file.path(out_dir, "ckan", sprintf("package_search_%s_%03d.json", used, start))
    reply <- if (start == 0L) reply else get_text(url)
    writeLines(reply, file, useBytes = TRUE)
    writeLines(sha(file), paste0(file, ".sha256"))
    cat(sprintf("saved %s (%d bytes) from %s sha256 %s\n", basename(file), file.size(file), url, sha(file)))
    results <- jsonlite::fromJSON(reply, simplifyVector = FALSE)$result$results
    records <- c(records, results)
    start <- start + 100L
    if (start >= total || !length(results)) break
}
cat(sprintf("CKAN: %d records of %d\n", length(records), total))
flatten <- function(r) {
    keep <- Filter(function(v) is.atomic(v) && length(v) == 1L && !is.null(v), r)
    as.data.frame(lapply(keep, as.character), stringsAsFactors = FALSE, check.names = FALSE)
}
flat <- lapply(records, flatten)
columns <- unique(unlist(lapply(flat, names)))
tbl <- do.call(rbind, lapply(flat, function(x) { x[setdiff(columns, names(x))] <- NA_character_; x[columns] }))
utils::write.table(tbl, file.path(out_dir, "p0-ckan-records.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("record fields: ", paste(columns, collapse = ", "), "\n")
pick <- function(pattern) { hit <- grep(pattern, columns, value = TRUE); if (length(hit)) hit[[1L]] else NA_character_ }
cols <- c(type = pick("^type$"), sample = pick("^(bpa_id|sample_id|bpa_sample_id)$"), medium = pick("growth_media"), replicate = pick("^replicate$"),
    strain = pick("strain_or_isolate"), licence = pick("^license_id$"), private = pick("^private$"), id = pick("^id$"))
cat("design columns picked: ", paste(names(cols), cols, sep = "=", collapse = "; "), "\n")
design <- data.frame(record_id = tbl[[cols[["id"]]]], type = tbl[[cols[["type"]]]],
    sample = if (is.na(cols[["sample"]])) NA_character_ else tbl[[cols[["sample"]]]],
    growth_media = if (is.na(cols[["medium"]])) NA_character_ else tbl[[cols[["medium"]]]],
    replicate = if (is.na(cols[["replicate"]])) NA_character_ else tbl[[cols[["replicate"]]]],
    strain = if (is.na(cols[["strain"]])) NA_character_ else tbl[[cols[["strain"]]]],
    license_id = if (is.na(cols[["licence"]])) NA_character_ else tbl[[cols[["licence"]]]],
    private = if (is.na(cols[["private"]])) NA_character_ else tbl[[cols[["private"]]]], stringsAsFactors = FALSE)
design <- design[order(design$type, design$growth_media, suppressWarnings(as.integer(design$replicate))), ]
utils::write.table(design, file.path(out_dir, "p0-design-bph2900.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
print(as.data.frame(base::table(design$type, design$growth_media, design$license_id, useNA = "ifany")), row.names = FALSE)

# 3. MAF sample columns against the CKAN sample numbers ----------------------------------------------------------------------
mafs <- grep("_maf\\.tsv$", mtbls$file, value = TRUE)
numbers <- na.omit(unique(design$sample))
out <- list()
for (m in mafs) {
    path <- file.path(work, m)
    if (!file.exists(path)) next
    header <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
    out[[m]] <- data.frame(maf = m, column = header, ckan_has_number = vapply(header, function(h) any(vapply(numbers, function(n) grepl(n, h, fixed = TRUE), NA)), NA),
        stringsAsFactors = FALSE)
}
if (length(out)) utils::write.table(do.call(rbind, out), file.path(out_dir, "p0-maf-columns.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("done %s\n", ts()))
