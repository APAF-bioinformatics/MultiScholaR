# KIT-436 I-01: the time of integrationCoregulationPairing() at a realistic size, on synthetic tables (no data set is read).
# 15,000 RNA genes and 5,000 protein groups (a tenth of the groups hold two genes, a tenth of the RNA genes have a locus tag
# that a protein carries). The pairing is built once (timed), then five calls of integrationCoregulation(pairing =) are timed; the build time and the median call are printed and written to <out>/pairing-timing.tsv.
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
block <- function(id) list(status = "current", model = list(model = "m", formula = "~ 0 + group", treat_lfc = 0, treat_lfc_requested = 0,
    threshold = 0.05, significance_method = "bh", adjustment = "BH"),
    comparisons = list(list(id = id, name = "B_vs_A", expression = "groupB-groupA", weights = list(B = 1, A = -1),
        groups_n = list(A = 3L, B = 3L), tested = 0L)))
set.seed(436L)
da <- function(ids, id) data.frame(feature_id = ids, comparison = id, log2fc = stats::rnorm(length(ids)),
    p_value = stats::runif(length(ids)), p_adjusted_bh = stats::runif(length(ids)), stringsAsFactors = FALSE)
layers <- list(
    rna = list(omic = "transcriptomics", view = "transcriptomics", features = rna, da = da(rna$feature_id, "B_vs_A=groupB-groupA"),
        block = block("B_vs_A=groupB-groupA"), manifest_sha256 = strrep("a", 64), name_column = "SymbolX"),
    protein = list(omic = "proteomics", view = "proteomics", features = protein, da = da(protein$feature_id, "groupB-groupA"),
        block = block("groupB-groupA"), manifest_sha256 = strrep("b", 64), name_column = NULL))
build <- unname(system.time(pairing <- integrationCoregulationPairingOf(layers))[["elapsed"]])
seconds <- numeric(5L)
result <- NULL
for (i in seq_along(seconds)) {
    seconds[[i]] <- unname(system.time(result <- integrationCoregulation(layers, pairing = pairing))[["elapsed"]])
}
cat(sprintf("pairing build at %d RNA genes x %d protein groups: %.2f s\n", n_rna, n_protein, build))
cat(sprintf("call with the pairing supplied: median %.2f s (runs: %s)\n", stats::median(seconds), paste(sprintf("%.2f", seconds), collapse = ", ")))
print(table(pairing$features$class))
utils::write.table(data.frame(n_rna = n_rna, n_protein = n_protein, build_seconds = build, call_median_seconds = stats::median(seconds),
    call_runs = paste(sprintf("%.3f", seconds), collapse = ";"), pairs = nrow(pairing$pairs), tested_pairs = result$settings$tested_pairs),
    file.path(out, "pairing-timing.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
