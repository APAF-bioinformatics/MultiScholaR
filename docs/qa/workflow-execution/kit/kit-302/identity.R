# KIT-302 identity (section 9.2, Option X): the package's PSM roll-up against KIT-162's pinned script, run unmodified, on a
# synthetic input that is neutral for the script's R6 step. Synthetic data only; no public or benchmark file is read.
# Usage (package installed, data.table installed, branch kit-295 fetched; run from the package root):
#   Rscript docs/qa/workflow-execution/kit/kit-302/identity.R <out dir>
# Order of checks: (0) the script's sha256 and R6 step, (1) parsed reporter matrices, (2) step counts, (3) protein tables.
arguments <- commandArgs(trailingOnly = TRUE)
out <- if (length(arguments)) arguments[[1L]] else "."
dir.create(out, showWarnings = FALSE, recursive = TRUE)
PINNED_PATH <- "docs/qa/workflow-execution/kit/kit-162/prepare.R"
PINNED_SHA256 <- "57cab188782ebafe417d92adb765f3bf1028518f7a8572f7fd13cef963249007"
ns <- asNamespace("MultiScholaR")
results <- data.frame(check = character(), ok = logical(), detail = character(), stringsAsFactors = FALSE)
record <- function(check, ok, detail = "") {
  results[nrow(results) + 1L, ] <<- list(check, isTRUE(ok), detail)
  cat(sprintf("%s: %s %s\n", check, if (isTRUE(ok)) "OK" else "FAILED", detail))
}
finish <- function() {
  utils::write.table(results, file.path(out, "identity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  if (!all(results$ok)) quit(status = 1L)
}

# (0) the reference script, from origin/kit-295, hash checked before source().
reference_path <- file.path(out, "prepare.R")
writeLines(system2("git", c("show", paste0("origin/kit-295:", PINNED_PATH)), stdout = TRUE), reference_path)
sha <- digest::digest(file = reference_path, algo = "sha256")
record("reference_sha256", identical(sha, PINNED_SHA256), paste(PINNED_PATH, sha))
if (!identical(sha, PINNED_SHA256)) finish()
reference <- new.env(parent = globalenv())
sys.source(reference_path, envir = reference)

# The synthetic input: 5 mixtures x 3 runs x 10 TMT10 channels, 15 spectrum files, all 25 PSM columns, q in (0, 0.01],
# R6-neutral (Marked as contains "UPS" exactly when the accession ends in "ups"), reporter values with 3 decimals.
set.seed(302L)
channels <- reference$CHANNELS
levels_table <- reference$LEVELS
annotation <- do.call(rbind, lapply(1:5, function(m) do.call(rbind, lapply(1:3, function(t) {
  condition <- rep("Norm", length(channels))
  condition[2:9] <- as.character(rep(levels_table$condition, 2L))
  data.frame(Run = sprintf("Mixture%d_%d", m, t), Fraction = "1", TechRepMixture = as.character(t), Channel = channels,
    Condition = condition, Mixture = sprintf("Mixture%d", m), BioReplicate = paste0("Mixture", m, "_", channels),
    stringsAsFactors = FALSE)
}))))
annotation_path <- file.path(out, "annotation.csv")
utils::write.csv(annotation, annotation_path, row.names = FALSE, quote = FALSE)
accessions <- c(sprintf("P%05d", 1:60), sprintf("Q%05dups", 1:10))
make_rows <- function(file) {
  scan <- 1:220
  accession <- sample(accessions, length(scan), replace = TRUE)
  rows <- data.frame(scan = scan, accession = accession, n_proteins = 1L, ambiguity = "Unambiguous", stringsAsFactors = FALSE)
  rows$ambiguity[scan %% 31 == 0] <- "Rejected"
  rows$n_proteins[scan %% 29 == 0] <- 2L
  rows$accession[scan %% 29 == 0] <- paste(accession[scan %% 29 == 0], "P00001", sep = ";")
  same <- rows[scan %% 17 == 0 & rows$n_proteins == 1L, ]
  different <- rows[scan %% 23 == 0 & rows$n_proteins == 1L, ]
  different$accession <- ifelse(different$accession == "P00002", "P00003", "P00002")
  rows <- rbind(rows, same, different)
  rows <- rows[order(rows$scan, seq_len(nrow(rows))), ]
  values <- matrix(round(exp(rnorm(nrow(rows) * 10L, 9, 1.2)), 3), ncol = 10L)
  values[sample(length(values), 25L)] <- 0
  values[sample(length(values), 25L)] <- NA
  psm <- data.frame(
    Checked = "False", `PSM Ambiguity` = rows$ambiguity, `Annotated Sequence` = "PEPTIDEK", Modifications = "",
    `Marked as` = ifelse(grepl("ups$", rows$accession), "UPS Unique", ""), `# Proteins` = rows$n_proteins,
    `Master Protein Accessions` = rows$accession, `Protein Accessions` = rows$accession, Charge = 2L,
    `Isolation Interference [%]` = round(runif(nrow(rows), 0, 40), 1), `Average Reporter S/N` = round(runif(nrow(rows), 5, 80), 1),
    `First Scan` = rows$scan, `Spectrum File` = file, `Ions Score` = round(runif(nrow(rows), 10, 90), 2),
    `Percolator q-Value` = round(runif(nrow(rows), 1e-5, 0.01), 6), check.names = FALSE, stringsAsFactors = FALSE)
  for (j in 1:10) psm[[paste0("Abundance: ", channels[[j]])]] <- values[, j]
  psm
}
files <- as.vector(t(outer(1:5, 1:3, function(m, t) sprintf("Mixture%d_%d.raw", m, t))))
psm_table <- do.call(rbind, lapply(files, make_rows))
psm_path <- file.path(out, "synthetic_psms.txt")
utils::write.table(psm_table, psm_path, sep = "\t", quote = TRUE, na = "", row.names = FALSE)

# Reference side (the script, unmodified), in memory.
psms <- reference$readPsms(psm_path)
parsed_annotation <- reference$readAnnotation(annotation_path)
standard <- reference$standardisePsms(psms, parsed_annotation)
roll <- reference$rollupTmtPsms(psms, parsed_annotation, "R0")
r6 <- roll$steps[roll$steps$step == "R6", ]
record("r6_drops_zero_rows", nrow(r6) > 0L && all(r6$psms_in == r6$psms_out), paste(nrow(r6), "step rows"))

# Package side.
loaded <- ns$loadPdPsmTable(psm_path)
fetched <- loaded$fetch(loaded$structure$rn)
package_matrix <- as.matrix(ns$checkProtImportQuantityColumns(fetched, names(fetched), psm_path))
dimnames(package_matrix) <- NULL
reference_matrix <- unname(standard$reporters)
parse_equal <- identical(dim(package_matrix), dim(reference_matrix)) && identical(is.na(package_matrix), is.na(reference_matrix)) &&
  identical(package_matrix[!is.na(package_matrix)], reference_matrix[!is.na(reference_matrix)])
relative <- if (identical(dim(package_matrix), dim(reference_matrix))) {
  both <- !is.na(package_matrix) & !is.na(reference_matrix) & reference_matrix != 0
  max(abs(package_matrix[both] - reference_matrix[both]) / abs(reference_matrix[both]), 0)
} else NA_real_
record("parsed_reporter_matrices", parse_equal, sprintf("package reader against fread; largest relative difference %g", relative))
loaded$close()
mapping <- data.frame(spectrum_file = files, plex = paste0("m", sub("^Mixture([1-5])_.*$", "\\1", files)), stringsAsFactors = FALSE)
rolled <- ns$importProteomeDiscovererTMTData(psm_path, psm_rollup = list(q_threshold = 0.01, mapping = mapping))

# (2) step counts per plex.
package_counts <- rolled$psm_rollup$counts
step_rows <- roll$steps
reference_removed <- function(step, plex, nth = 1L) {
  rows <- step_rows[step_rows$step == step & step_rows$plex == plex, ]
  rows <- rows[seq(nth, nrow(rows), by = 1L), , drop = FALSE]
  sum(rows$psms_in) - sum(rows$psms_out)
}
all_ok <- TRUE
for (k in 1:5) {
  plex <- paste0("mixture", k)
  r5 <- step_rows[step_rows$step == "R5" & step_rows$plex == plex, ]
  half <- nrow(r5) / 2
  checks <- c(
    matches_in = sum(step_rows$psms_out[step_rows$step == "R1" & step_rows$plex == plex]),
    removed_r2_q_above = sum(step_rows$psms_in[step_rows$step == "R2" & step_rows$plex == plex]) -
      sum(step_rows$psms_out[step_rows$step == "R2" & step_rows$plex == plex]),
    removed_r3_rejected = reference_removed("R3", plex),
    removed_r4_shared = reference_removed("R4", plex),
    removed_r5_different_accessions = sum(r5$psms_in[seq_len(half)]) - sum(r5$psms_out[seq_len(half)]),
    removed_r5_same_accession = sum(r5$psms_in[half + seq_len(half)]) - sum(r5$psms_out[half + seq_len(half)]),
    removed_r7_interference = reference_removed("R7", plex),
    removed_r8_channel_missing = reference_removed("R8", plex)
  )
  mine <- vapply(names(checks), function(step) package_counts$n[package_counts$plex == paste0("b", k) & package_counts$step == step], numeric(1))
  if (!identical(unname(as.numeric(mine)), unname(as.numeric(checks)))) {
    all_ok <- FALSE
    cat("counts differ in", plex, "\n"); print(rbind(package = mine, reference = checks))
  }
}
record("step_counts_per_plex", all_ok, "R2 to R5, R7, R8")

# (3) the protein tables, each value vector and the accession vector hashed (writeBin bytes plus length).
hash_vector <- function(x) digest::digest(c(length(x), if (is.numeric(x)) writeBin(as.numeric(x), raw()) else charToRaw(paste(x, collapse = "\n"))), algo = "sha256")
tables_ok <- TRUE
for (k in 1:5) {
  reference_table <- roll$tables[[paste0("mixture", k)]]
  keys <- sort(unique(rolled$data$Protein.Ids[rolled$data$Batch == paste0("b", k)]), method = "radix")
  part <- rolled$data[rolled$data$Batch == paste0("b", k), ]
  matrix_k <- matrix(NA_real_, length(keys), length(channels), dimnames = list(keys, channels))
  matrix_k[cbind(match(part$Protein.Ids, keys), match(sub("^b[0-9]+_", "", part$Run), channels))] <- part$Abundance
  same_keys <- identical(hash_vector(keys), hash_vector(reference_table$Accession))
  same_values <- all(vapply(seq_along(channels), function(j) identical(hash_vector(matrix_k[, j]), hash_vector(reference_table[[j + 1L]])), logical(1)))
  if (!(same_keys && same_values)) {
    tables_ok <- FALSE
    reference_matrix_k <- as.matrix(reference_table[, -1L])
    cat("table differs in mixture", k, "largest relative difference",
      suppressWarnings(max(abs(matrix_k - reference_matrix_k) / abs(reference_matrix_k), na.rm = TRUE)), "\n")
  }
}
record("protein_tables_bit_identical", tables_ok, "hash of each writeBin vector and the accession vector, 5 plexes")
finish()
