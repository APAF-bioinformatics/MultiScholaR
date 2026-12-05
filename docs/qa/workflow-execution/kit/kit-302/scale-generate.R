# KIT-302 scale input (section 9.3): a synthetic PSM export of KIT-162's size (about 240 MB, 50 columns, tab-separated,
# quoted, 15 spectrum files) with a per-row serial in the column "Row Serial", which the roll-up does not read. Deterministic
# seed; never real data. Usage: Rscript scale-generate.R <out file> <target megabytes> [fasta out]
arguments <- commandArgs(trailingOnly = TRUE)
out <- arguments[[1L]]
target_bytes <- as.numeric(arguments[[2L]]) * 1024^2
fasta_out <- if (length(arguments) >= 3L) arguments[[3L]] else NULL
set.seed(30201L)
channels <- c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131")
accessions <- sprintf("P%05d", 1:8000)
spectrum_files <- as.vector(t(outer(1:5, 1:3, function(m, t) sprintf("Mixture%d_%d.raw", m, t))))
fillers <- sprintf("Filler %02d", 1:24)
chunk <- function(first_serial, n, rows_per_file) {
  serial <- first_serial + seq_len(n) - 1L
  file_index <- pmin((serial - 1L) %/% rows_per_file + 1L, length(spectrum_files))
  scan <- (serial - 1L) %% rows_per_file + 1L
  accession <- sample(accessions, n, replace = TRUE)
  rejected <- runif(n) < 0.03
  shared <- runif(n) < 0.04
  psm <- data.frame(
    Checked = "False", `PSM Ambiguity` = ifelse(rejected, "Rejected", "Unambiguous"),
    `Annotated Sequence` = sprintf("[K].PEPTIDE%05dK.[S]", sample.int(99999L, n, replace = TRUE)), Modifications = "",
    `Marked as` = "", `# Proteins` = ifelse(shared, 2L, 1L), `Master Protein Accessions` = accession,
    `Protein Accessions` = ifelse(shared, paste(accession, "P00001", sep = ";"), accession), Charge = 2L,
    `Isolation Interference [%]` = round(runif(n, 0, 60), 1), `Average Reporter S/N` = round(runif(n, 5, 90), 1),
    `First Scan` = scan, `Spectrum File` = spectrum_files[file_index], `Ions Score` = round(runif(n, 10, 90), 2),
    `Percolator q-Value` = round(runif(n, 1e-5, 0.01), 6), check.names = FALSE, stringsAsFactors = FALSE)
  for (j in 1:10) {
    values <- round(exp(rnorm(n, 9, 1.2)), 3)
    values[runif(n) < 0.02] <- 0
    psm[[paste0("Abundance: ", channels[[j]])]] <- values
  }
  psm[["Row Serial"]] <- serial
  for (name in fillers) psm[[name]] <- sprintf("v%010d", sample.int(.Machine$integer.max, n, replace = TRUE))
  psm
}
write_chunk <- function(data, path, append) {
  utils::write.table(data, path, sep = "\t", quote = TRUE, na = "", row.names = FALSE, col.names = !append, append = append)
}
# Calibrate bytes per row, then write exactly as many rows as the target needs.
calibration <- tempfile()
write_chunk(chunk(1L, 4000L, 4000L), calibration, FALSE)
bytes_per_row <- file.size(calibration) / 4000
total_rows <- as.integer(round(target_bytes / bytes_per_row))
rows_per_file <- as.integer(ceiling(total_rows / length(spectrum_files)))
unlink(out)
first <- 1L
chunk_rows <- 50000L
while (first <= total_rows) {
  n <- min(chunk_rows, total_rows - first + 1L)
  write_chunk(chunk(first, n, rows_per_file), out, append = first > 1L)
  first <- first + n
}
cat(sprintf("rows %d, columns %d, bytes %.0f\n", total_rows, 50L, file.size(out)))
if (!is.null(fasta_out)) {
  writeLines(unlist(lapply(accessions[1:200], function(a) c(sprintf(">sp|%s|PROT_HUMAN Synthetic protein OS=Homo sapiens OX=9606 GN=G%s", a, a),
    "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV"))), fasta_out)
}
