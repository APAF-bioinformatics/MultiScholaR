# KIT-436 I-01: the time of integrationCoregulationPairing() at a realistic size, on synthetic tables (no data set is read).
# 15,000 RNA genes and 5,000 protein groups (a tenth of the groups hold two genes, a tenth of the RNA genes have a locus tag
# that a protein carries). Five timed calls; the median is printed and written to <out>/pairing-timing.tsv.
# Usage (package root, after the package is installed or loadable): Rscript pairing-timing.R <out dir>
arguments <- commandArgs(trailingOnly = TRUE)
out <- if (length(arguments)) arguments[[1L]] else "out-kit436-timing"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = FALSE))
n_rna <- 15000L
n_protein <- 5000L
genes <- sprintf("GENE%05d", seq_len(n_rna))
rna <- data.frame(feature_id = sprintf("ENS%07d", seq_len(n_rna)), display_name = genes, SymbolX = genes, locus_tag = NA_character_,
    reference_accession_used = NA_character_, map_status = NA_character_, stringsAsFactors = FALSE)
at <- seq(1L, n_rna, by = 10L)
rna$locus_tag[at] <- sprintf("LT%05d", at)
protein <- data.frame(feature_id = sprintf("P%05d", seq_len(n_protein)), display_name = NA_character_, uniprot_accession = NA_character_,
    gene_names = paste(genes[seq_len(n_protein)], sprintf("SYN%05d", seq_len(n_protein))), group_gene_names = NA_character_,
    reference_accession_used = NA_character_, reference_gene = NA_character_, locus_tag = NA_character_, map_status = NA_character_,
    stringsAsFactors = FALSE)
protein$group_gene_names <- protein$gene_names
two <- seq(1L, n_protein, by = 10L)
protein$group_gene_names[two] <- paste(genes[two], genes[two + 1L], sep = ";")
protein$locus_tag[seq(5L, n_protein, by = 10L)] <- sprintf("LT%05d", seq(5L, n_protein, by = 10L))
result <- NULL
seconds <- numeric(5L)
for (i in seq_along(seconds)) {
    seconds[[i]] <- unname(system.time(result <- integrationCoregulationPairing(rna, protein, "SymbolX"))[["elapsed"]])
}
classes <- table(result$features$class)
cat(sprintf("pairing at %d RNA genes x %d protein groups: median %.2f s (runs: %s)\n", n_rna, n_protein, stats::median(seconds),
    paste(sprintf("%.2f", seconds), collapse = ", ")))
print(classes)
utils::write.table(data.frame(n_rna = n_rna, n_protein = n_protein, median_seconds = stats::median(seconds),
    runs = paste(sprintf("%.3f", seconds), collapse = ";"), pairs = nrow(result$pairs)), file.path(out, "pairing-timing.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
