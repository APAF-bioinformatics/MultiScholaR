# Tester build 3: aggregate counts from the DA Parquet files the P2 driver wrote (read-only; prints and writes counts only).
# Usage: Rscript tb3-da-counts.R <p2-out dir> <out dir>
# significant = BH-adjusted p < 0.05 (no fold-change threshold; the "row i" rule of the sepsis parity record); the
# variant with |log2 fold change| > 1 ("row ii") is counted beside it. Direction: positive log2 fold change = higher in Sera
# (contrast Sera minus RPMI). tested = features with a non-missing adjusted p.
args <- commandArgs(trailingOnly = TRUE)
p2 <- args[[1L]]; out <- args[[2L]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sha <- function(path) digest::digest(file = path, algo = "sha256")
files <- list(
    list(omic = "transcriptomics", path = file.path(p2, "integration", "transcriptomics", "da_transcriptomics.parquet"),
        lfc = "log2fc", adj = "p_adjusted_bh", raw = "p_value", cmp = "comparison"),
    list(omic = "metabolomics GC-MS", path = file.path(p2, "integration-da", "metabolomics", "da_metabolomics_GC-MS.parquet"),
        lfc = "logFC", adj = "fdr_value_bh", raw = "raw_pvalue", cmp = "comparison"),
    list(omic = "metabolomics LC-MS", path = file.path(p2, "integration-da", "metabolomics", "da_metabolomics_LC-MS.parquet"),
        lfc = "logFC", adj = "fdr_value_bh", raw = "raw_pvalue", cmp = "comparison"))
rows <- lapply(files, function(f) {
    if (!file.exists(f$path)) { cat("MISSING", f$path, "\n"); return(NULL) }
    d <- as.data.frame(arrow::read_parquet(f$path))
    cat(f$omic, "columns:", paste(names(d), collapse = ","), " rows:", nrow(d), "\n")
    stopifnot(all(c(f$lfc, f$adj, f$cmp) %in% names(d)))
    do.call(rbind, lapply(split(d, as.character(d[[f$cmp]])), function(g) {
        a <- g[[f$adj]]; l <- g[[f$lfc]]; ok <- !is.na(a); s <- ok & a < 0.05
        s1 <- s & !is.na(l) & abs(l) > 1
        data.frame(omic = f$omic, comparison = as.character(g[[f$cmp]][1L]), rows = nrow(g), tested = sum(ok), significant = sum(s),
            higher_in_sera = sum(s & l > 0, na.rm = TRUE), lower_in_sera = sum(s & l < 0, na.rm = TRUE),
            significant_abs_lfc_gt_1 = sum(s1), higher_abs_lfc_gt_1 = sum(s1 & l > 0, na.rm = TRUE), lower_abs_lfc_gt_1 = sum(s1 & l < 0, na.rm = TRUE),
            parquet_sha256 = sha(f$path), stringsAsFactors = FALSE)
    }))
})
res <- do.call(rbind, rows)
print(res, row.names = FALSE)
utils::write.table(res, file.path(out, "da-counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
