# KIT-443 rehearsal instrument (VAL-1143): lists the metabolomics DA Parquet files the P2 driver wrote, with sha256, row count and
# column names only (no value, no identifier). Usage: Rscript rehearsal-metab-da.R <p2_out> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
dir.create(args[[2L]], showWarnings = FALSE, recursive = TRUE)
files <- list.files(file.path(args[[1L]], "integration-da", "metabolomics"), pattern = "[.]parquet$", full.names = TRUE)
rows <- lapply(files, function(f) {
    t <- arrow::read_parquet(f)
    data.frame(file = basename(f), sha256 = digest::digest(file = f, algo = "sha256"), rows = nrow(t), columns = paste(names(t), collapse = ","),
        types = paste(vapply(t, function(x) class(x)[[1L]], ""), collapse = ","), stringsAsFactors = FALSE)
})
res <- if (length(rows)) do.call(rbind, rows) else data.frame()
utils::write.table(res, file.path(args[[2L]], "metab-da-files.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
quit(status = if (nrow(res) == 2L && all(res$columns == "metabolite_id,logFC,raw_pvalue,fdr_value_bh,assay,comparison") && all(res$rows > 0L)) 0L else 1L)
