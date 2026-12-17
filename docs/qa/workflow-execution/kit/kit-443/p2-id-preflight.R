# KIT-443 P2 (K443D-18): names-only preflight of the RNA feature-id join, on a runner. Reads ONLY identifiers: the first column of the
# GEO count table (the other columns are skipped by the reader, never parsed) and the `locus_tag` values of the GFF3. Writes counts and
# a few example identifiers. Usage: Rscript p2-id-preflight.R <out_dir>
out_dir <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
GEO <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152835/suppl/"
src <- list(counts = c(paste0(GEO, "GSE152835_gene_counts.txt.gz"), "c19dc404431d415abf8b06edcb66a897a9128c528940b9174df06d6411013ad1"),
    gff = c(paste0(GEO, "GSE152835_GCF_900620235.1_BPH2900_genomic.gff.gz"), "46f5b166e1d3d572cda14fd4b268c9254a6c1f3eb461f99e05aa5e7f0df5920b"))
get <- function(name) {
    dest <- file.path(tempdir(), basename(src[[name]][[1L]]))
    for (try in 1:3) {
        for (i in 1:4) {
            r <- tryCatch(curl::curl_download(src[[name]][[1L]], dest, quiet = TRUE, handle = curl::new_handle(connecttimeout = 60, timeout = 600)), error = function(e) e)
            if (!inherits(r, "error")) break
            Sys.sleep(10 * i)
        }
        if (identical(digest::digest(file = dest, algo = "sha256"), src[[name]][[2L]])) return(dest)
        Sys.sleep(15 * try)
    }
    stop("sha256 of ", name, " differs from the pin")
}
counts <- get("counts"); gff <- get("gff")
header <- strsplit(readLines(gzfile(counts), n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
ids <- utils::read.delim(gzfile(counts), colClasses = c("character", rep("NULL", length(header) - 1L)), header = TRUE, check.names = FALSE, quote = "")[[1L]]
lines <- readLines(gzfile(gff), warn = FALSE)
lines <- lines[!startsWith(lines, "#") & nzchar(lines)]
fields <- strsplit(lines, "\t", fixed = TRUE)
type <- vapply(fields, function(f) if (length(f) >= 3L) f[[3L]] else NA_character_, "")
attrs <- vapply(fields, function(f) if (length(f) >= 9L) f[[9L]] else "", "")
tag <- ifelse(grepl("(^|;)locus_tag=", attrs), sub(".*(^|;)locus_tag=([^;]*).*", "\\2", attrs), NA_character_)
gene_tags <- unique(tag[type == "gene" & !is.na(tag)])
any_tags <- unique(tag[!is.na(tag)])
strip <- function(x) sub("^(gene|cds)-", "", x)
rows <- data.frame(measure = c("count_table_columns", "count_table_ids", "count_table_ids_unique", "gff_gene_locus_tags", "gff_any_feature_locus_tags",
    "ids_matching_gene_locus_tag_exact", "ids_matching_any_locus_tag_exact", "ids_matching_gene_locus_tag_after_prefix_strip"),
    value = c(length(header), length(ids), length(unique(ids)), length(gene_tags), length(any_tags), sum(ids %in% gene_tags), sum(ids %in% any_tags), sum(strip(ids) %in% strip(gene_tags))))
rows$share_of_ids <- round(rows$value / length(ids), 4)
rows$share_of_ids[1:5] <- NA
print(rows, row.names = FALSE)
utils::write.table(rows, file.path(out_dir, "preflight-ids.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("example count-table ids:", paste(head(ids, 3L), collapse = " | "), "\n")
cat("example gff gene locus tags:", paste(head(gene_tags, 3L), collapse = " | "), "\n")
share <- sum(ids %in% gene_tags) / length(ids)
cat(sprintf("RESULT %s: %.3f of the count-table ids match a GFF gene locus_tag exactly\n", if (share >= 0.5) "PASS" else "STOP", share))
quit(status = if (share >= 0.5) 0L else 1L)
