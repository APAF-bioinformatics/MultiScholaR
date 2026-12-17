# KIT-443 P2 (K443D-01, VAL-1095): the metabolite NAMES and annotation of the two deposited MTBLS1898 MAFs, to name the internal
# standards (GC 2, LC 3) before any value is read. Writes the four name/annotation columns only (no sample column, no retention time,
# no mass, no abundance): metabolite, metabolite_identification, database_identifier, chemical_formula. Runs on a runner (run-tests
# `scripts`). Usage: Rscript p2-maf-names.R <out_dir>
out_dir <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
base <- "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1898/"
pins <- c(`GC-MS` = "m_MTBLS1898_GC-MS___metabolite_profiling_v2_maf.tsv", `LC-MS` = "m_MTBLS1898_LC-MS_negative_hilic_metabolite_profiling_v2_maf.tsv")
sha <- c(`GC-MS` = "bba148f8a8fa6a0bb7176fab8a14eb798a11f9b1e13c2e3f8470e13a4fd2e708", `LC-MS` = "ebd7bec11b9deb2ddd4ebfb40ac220b92d0cf01e302acce050cdf013984aefe3")
keep <- c("metabolite", "metabolite_identification", "database_identifier", "chemical_formula")
for (assay in names(pins)) {
    path <- file.path(tempdir(), pins[[assay]])
    ok <- FALSE
    for (i in 1:4) {
        r <- tryCatch(curl::curl_download(paste0(base, pins[[assay]]), path, quiet = TRUE, handle = curl::new_handle(connecttimeout = 60, timeout = 300)), error = function(e) e)
        if (!inherits(r, "error")) { ok <- TRUE; break }
        Sys.sleep(10 * i)
    }
    if (!ok) stop("download failed: ", assay)
    got <- digest::digest(file = path, algo = "sha256")
    if (!identical(got, sha[[assay]])) stop("sha256 differs from the MANIFEST row for ", assay, ": ", got)
    t <- utils::read.delim(path, colClasses = "character", na.strings = character(), check.names = FALSE, quote = "", comment.char = "")
    cat(sprintf("%s: %d rows, %d columns; sha256 matches the MANIFEST row\n", assay, nrow(t), ncol(t)))
    cat(sprintf("  keep columns present: %s\n", paste(keep %in% names(t), collapse = " ")))
    out <- t[intersect(keep, names(t))]
    cat(sprintf("  metabolite: %d blank, %d duplicated\n", sum(!nzchar(out$metabolite)), sum(duplicated(out$metabolite))))
    utils::write.table(cbind(assay = assay, row = seq_len(nrow(out)), out), file.path(out_dir, sprintf("p2-maf-names-%s.tsv", sub("-", "", tolower(assay)))),
        sep = "\t", quote = FALSE, row.names = FALSE)
}
