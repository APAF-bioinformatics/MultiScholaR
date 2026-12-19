# Tester build 3 pack: re-emit the three sepsis input files the Figure 6 P2 run derived (KIT-443 P2, run 50160550823),
# byte for byte, so the pack carries them. No analysis, no package code: the downloads, their sha256 pins, the design
# reading and the two derivations are the P2 driver's own (docs/qa/workflow-execution/kit/kit-443/p2-driver.R, copied
# verbatim: read_design, real_counts, reshape_maf and their constants). Run from the package root:
#   Rscript docs/qa/workflow-execution/kit/kit-443/tb3-emit-inputs.R tb3-out
# Needs p2-checks.R, p0-design-bph2900.tsv and p2-internal-standards.tsv in the same folder (all at the P2 driver commit).
argv <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(script_dir, "p2-checks.R"))
DESIGN_PATH <- file.path(script_dir, "p0-design-bph2900.tsv")
DESIGN_SHA <- "4959e84fdb6015cd26bed0ba9c7945f5ad1c4ce4c4b5b07249eb51625bf561b4"
IS_LIST_PATH <- file.path(script_dir, "p2-internal-standards.tsv")
IS_LIST_SHA <- "7d25c7ae828d93862523f4b675f3704454ccf089f7c907e2c9c73e8e91ec2a7b"
out_dir <- argv[[1L]]; dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); out_dir <- normalizePath(out_dir)
work <- tempfile("tb3-"); dir.create(work)
sha <- function(path) digest::digest(file = path, algo = "sha256")
say <- function(...) cat(format(Sys.time(), "%H:%M:%S "), sprintf(...), "\n", sep = "")
opt <- list(strain = "BPH2900", type_rna = "transcriptomics-hiseq", type_gc = "metabolomics-gcms", type_lc = "metabolomics-lcms")
for (pin in list(list(DESIGN_PATH, DESIGN_SHA), list(IS_LIST_PATH, IS_LIST_SHA)))
    if (!identical(sha(pin[[1L]]), pin[[2L]])) stop("committed input differs from its pin: ", pin[[1L]])
GEO <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152835/suppl/"
COUNTS <- list(url = paste0(GEO, "GSE152835_gene_counts.txt.gz"), sha256 = "c19dc404431d415abf8b06edcb66a897a9128c528940b9174df06d6411013ad1")
MTBLS <- "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS1898/"
MAF <- list(
    `GC-MS` = list(url = paste0(MTBLS, "m_MTBLS1898_GC-MS___metabolite_profiling_v2_maf.tsv"), sha256 = "bba148f8a8fa6a0bb7176fab8a14eb798a11f9b1e13c2e3f8470e13a4fd2e708"),
    `LC-MS` = list(url = paste0(MTBLS, "m_MTBLS1898_LC-MS_negative_hilic_metabolite_profiling_v2_maf.tsv"), sha256 = "ebd7bec11b9deb2ddd4ebfb40ac220b92d0cf01e302acce050cdf013984aefe3"))
IS_EXPECTED <- c(`GC-MS` = 2L, `LC-MS` = 3L)
VAL755 <- c(`50480` = "5", `50481` = "6")
download_retry <- function(url, dest, tries = 4L) {
    for (i in seq_len(tries)) {
        res <- tryCatch(curl::curl_download(url, dest, quiet = TRUE, handle = curl::new_handle(connecttimeout = 60, timeout = 600)), error = function(e) e)
        if (!inherits(res, "error")) return(invisible(dest))
        say("download attempt %d of %d failed: %s", i, tries, conditionMessage(res)); Sys.sleep(10 * i)
    }
    stop(res)
}
fetch_verified <- function(src, dest) {
    for (try in 1:3) {
        download_retry(src$url, dest)
        if (identical(sha(dest), src$sha256)) break
        say("download of %s has sha256 %s, not the pin (try %d of 3)", basename(dest), sha(dest), try); Sys.sleep(15 * try)
    }
    if (!identical(sha(dest), src$sha256)) stop("sha256 of ", basename(dest), " differs from the pin")
    say("PASS source %s %s bytes sha256 %s", basename(dest), file.size(dest), sha(dest))
    dest
}
read_design <- function(path, type_pattern, val755 = FALSE) {
    d <- utils::read.delim(path, colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
    d <- d[grepl(type_pattern, d$type, ignore.case = TRUE) & d$strain == opt$strain, , drop = FALSE]
    d$run <- sub(".*?([0-9]{4,}).*", "\\1", d$sample, perl = TRUE)
    d$group <- p2_medium_of(d$growth_media)
    fix <- val755 & d$group == "Sera" & d$run %in% names(VAL755)
    d$replicate[fix] <- VAL755[d$run[fix]]
    d$rep <- p2_replicates(d$replicate)
    d$key <- paste0(d$group, "_", d$rep)
    d[order(d$group, d$rep), c("run", "group", "rep", "key"), drop = FALSE]
}
reshape_maf <- function(path, assay, runs, is_list, out_path) {
    t <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "", colClasses = "character", na.strings = character())
    header <- names(t)
    number <- ifelse(grepl("[0-9]{4,}", header), sub(".*?([0-9]{4,}).*", "\\1", header, perl = TRUE), NA_character_)
    samples <- which(number %in% runs)
    if (!setequal(number[samples], runs) || anyDuplicated(number[samples])) {
        stop(sprintf("%s: the MAF's columns do not hold exactly the strain's %d runs once each", assay, length(runs)))
    }
    if (!"metabolite" %in% header) stop(assay, ": the MAF has no `metabolite` column")
    if (anyNA(t$metabolite) || any(!nzchar(trimws(t$metabolite))) || anyDuplicated(t$metabolite)) stop(assay, ": `metabolite` is blank or not unique")
    listed <- is_list$metabolite[is_list$assay == assay]
    if (length(listed) != IS_EXPECTED[[assay]]) stop(sprintf("%s: the internal-standard list names %d, the frozen number is %d", assay, length(listed), IS_EXPECTED[[assay]]))
    if (!all(listed %in% t$metabolite)) stop(assay, ": a listed internal standard is not in the MAF: ", paste(setdiff(listed, t$metabolite), collapse = ", "))
    layout <- c("metabolite", "metabolite_identification", "database_identifier", "chemical_formula", "smiles", "inchi")
    out <- t[intersect(layout, header)]
    out$is_internal_standard <- t$metabolite %in% listed
    values <- t[samples]; names(values) <- number[samples]
    out <- cbind(out, values[order(match(names(values), runs))])
    utils::write.table(out, out_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    say("MAF %s reshaped: %d of %d columns kept (%d runs), %d internal standard(s) flagged of %d rows", assay, ncol(out), length(header), length(samples), sum(out$is_internal_standard), nrow(out))
    out_path
}
read_is_list <- function(path) utils::read.delim(path, colClasses = "character", na.strings = character(), check.names = FALSE, quote = "")
real_counts <- function(gz_path, out_path, design_rna) {
    t <- utils::read.delim(gzfile(gz_path), check.names = FALSE, stringsAsFactors = FALSE)
    run <- sub(".*?([0-9]{4,}).*", "\\1", names(t), perl = TRUE)
    use <- which(run %in% design_rna$run)
    if (length(use) != nrow(design_rna)) stop(sprintf("the count table has %d of the %d CKAN RNA samples", length(use), nrow(design_rna)))
    out <- data.frame(GeneID = as.character(t[[1L]]), GeneName = as.character(t[[1L]]), t[use], check.names = FALSE, stringsAsFactors = FALSE)
    names(out)[-(1:2)] <- run[use]
    utils::write.table(out, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
    out_path
}
# the three derivations, as p2-driver.R main() calls them in real mode
des_rna <- read_design(DESIGN_PATH, opt$type_rna, val755 = TRUE)
rna <- real_counts(fetch_verified(COUNTS, file.path(work, basename(COUNTS$url))), file.path(out_dir, "Staphylococcus_aureus_BPH2900_RNA-Seq_read_counts.tsv"), des_rna)
design_gc <- read_design(DESIGN_PATH, opt$type_gc); design_lc <- read_design(DESIGN_PATH, opt$type_lc)
is_list <- read_is_list(IS_LIST_PATH)
raw <- vapply(names(MAF), function(a) fetch_verified(MAF[[a]], file.path(work, basename(MAF[[a]]$url))), "")
gc <- reshape_maf(raw[["GC-MS"]], "GC-MS", design_gc$run, is_list, file.path(out_dir, "Staphylococcus_aureus_BPH2900_Metabolomics_GC-MS_quant.tsv"))
lc <- reshape_maf(raw[["LC-MS"]], "LC-MS", design_lc$run, is_list, file.path(out_dir, "Staphylococcus_aureus_BPH2900_Metabolomics_LC-MS_quant.tsv"))
files <- c(rna, gc, lc)
pins <- c(GC = "6225218f9f6dcd9420e94610ec235b6e78685e9a05a060dd9c6e1762592fccaa", LC = "9e88b87aead99b3dfd0e646c8daf8e0681272b79719afb2800ff1e4fc063088f")
res <- data.frame(file = basename(files), bytes = file.size(files), sha256 = vapply(files, sha, ""), p2_pin = c("none recorded", pins[["GC"]], pins[["LC"]]))
res$equals_p2_pin <- c(NA, res$sha256[2] == pins[["GC"]], res$sha256[3] == pins[["LC"]])
utils::write.table(res, file.path(out_dir, "tb3-derived-sha256.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
quit(status = if (isTRUE(all(res$equals_p2_pin[2:3]))) 0L else 1L)
