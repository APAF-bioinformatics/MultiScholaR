# KIT-302: builders for the planted PSM export, and the protein-level inputs of the S-2 digest comparison.
# Shared by tests/testthat/test-kit302-psm-import.R and docs/qa/workflow-execution/kit/kit-302/s2-digests.R.

KIT302_CHANNELS <- c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131")
KIT302_COLUMNS <- c(
  "Checked", "PSM Ambiguity", "Annotated Sequence", "Modifications", "Marked as", "# Proteins",
  "Master Protein Accessions", "Protein Accessions", "Charge", "Isolation Interference [%]",
  "Average Reporter S/N", "First Scan", "Spectrum File", "Ions Score", "Percolator q-Value",
  paste0("Abundance: ", KIT302_CHANNELS)
)

# One PSM row; channel j holds `base + j` unless `values` is given.
kit302Row <- function(scan, accession, file = "f1.raw", base = 1000, ambiguity = "Unambiguous", n_proteins = 1L,
                      q = 0.001, interference = 10, values = NULL) {
  values <- values %||% (base + seq_along(KIT302_CHANNELS))
  row <- data.frame(
    Checked = "False", `PSM Ambiguity` = ambiguity, `Annotated Sequence` = "PEPTIDEK", Modifications = "",
    `Marked as` = "", `# Proteins` = n_proteins, `Master Protein Accessions` = accession,
    `Protein Accessions` = accession, Charge = 2L, `Isolation Interference [%]` = interference,
    `Average Reporter S/N` = 20, `First Scan` = scan, `Spectrum File` = file, `Ions Score` = 30,
    `Percolator q-Value` = q, check.names = FALSE, stringsAsFactors = FALSE
  )
  for (j in seq_along(KIT302_CHANNELS)) row[[paste0("Abundance: ", KIT302_CHANNELS[[j]])]] <- values[[j]]
  row
}

# The planted export of KIT-302 section 9.1: two spectrum files (f1.raw, f2.raw), one case per rule.
kit302PlantedPsms <- function() {
  channel_zero <- 700 + seq_along(KIT302_CHANNELS)
  channel_zero[3] <- 0
  channel_missing <- 800 + seq_along(KIT302_CHANNELS)
  channel_missing[4] <- NA_real_
  rbind(
    kit302Row(1, "A", base = 1000, interference = 50),
    kit302Row(2, "A", base = 2000, interference = 60),
    kit302Row(3, "B", q = 0.5),
    kit302Row(4, "B", ambiguity = "Rejected"),
    kit302Row(5, "B;C", n_proteins = 2L),
    kit302Row(6, "A"),
    kit302Row(6, "B"),
    kit302Row(7, "B", base = 500),
    kit302Row(7, "B", base = 2000),
    kit302Row(8, "B", values = channel_zero),
    kit302Row(9, "B", values = channel_missing),
    kit302Row(10, "A", q = NA_real_),
    kit302Row(11, "B", base = 100, q = 0.01, interference = NA_real_),
    kit302Row(1, "A", file = "f2.raw", base = 300, interference = 20),
    kit302Row(2, "C", file = "f2.raw", base = 400, interference = 20),
    kit302Row(12, "", file = "f2.raw")
  )
}

kit302WritePsm <- function(data, path, quote = TRUE) {
  utils::write.table(data, path, sep = "\t", quote = quote, na = "", row.names = FALSE)
  path
}

kit302WriteZip <- function(members, zip_path) {
  directory <- tempfile("kit302-zip-")
  dir.create(directory)
  for (name in names(members)) file.copy(members[[name]], file.path(directory, name))
  zip::zipr(zip_path, file.path(directory, names(members)), mode = "cherry-pick")
  zip_path
}

# Counts of one step, for one plex label ("b1", ..., "total").
kit302Count <- function(rollup, plex, step) {
  counts <- rollup$counts
  counts$n[counts$plex == plex & counts$step == step]
}

# The protein-level inputs whose reader output must not change (S-2): name -> path.
kit302ProteinInputs <- function(root) {
  directory <- tempfile("kit302-protein-inputs-")
  dir.create(directory)
  write_tsv <- function(name, data, quote = FALSE) {
    path <- file.path(directory, name)
    utils::write.table(data, path, sep = "\t", row.names = FALSE, quote = quote)
    path
  }
  one <- write_tsv("one.tsv", data.frame(Accession = "P1", `Abundance: F1: 126, Sample_A` = 10,
    `Abundance: F2: 127N, Sample_B` = 11, check.names = FALSE))
  two <- write_tsv("two.tsv", data.frame(Accession = "P2", `Abundance: F3: 128C, Sample_C` = 12,
    `Abundance: F4: 129N, Sample_D` = 13, check.names = FALSE))
  readme <- file.path(directory, "readme.txt")
  writeLines("not a table", readme)
  quoted <- write_tsv("quoted.tsv", data.frame(Accession = c("P1", "P2"), Description = c("a", "b"),
    `Abundance: F1: 126, Sample_A` = c(10, 20), `Abundance: F2: 127N, Sample_B` = c(11, 21), check.names = FALSE), quote = TRUE)
  xlsx <- file.path(directory, "protein.xlsx")
  openxlsx::write.xlsx(data.frame(Accession = c("P1", "P2"), `Abundance: F1: 126, Sample_A` = c(10, 20),
    `Abundance: F2: 127N, Sample_B` = c(11, 21), check.names = FALSE), xlsx)
  dotted <- write_tsv("dotted.tsv", data.frame(Annotated.Sequence = c("PEP1K", "PEP2K"),
    Master.Protein.Accessions = c("P1", "P2"), Abundance.126 = c(10, 20), Abundance.127N = c(11, 21), check.names = FALSE))
  list(
    fixture_tmt = file.path(root, "tests", "testdata", "e2e", "prot_tmt", "pd_tmt_peptides.tsv"),
    fixture_tmt_pd = file.path(root, "tests", "testdata", "e2e", "prot_tmt_pd", "pd_tmt_peptides.tsv"),
    inline_single = one,
    zip_two_members = kit302WriteZip(list(one.tsv = one, two.tsv = two), file.path(directory, "two.zip")),
    zip_with_readme = kit302WriteZip(list(one.tsv = one, two.tsv = two, readme.txt = readme), file.path(directory, "readme.zip")),
    xlsx_protein = xlsx,
    quoted_header_tsv = quoted,
    dotted_peptide_tsv = dotted
  )
}

kit302ImportDigest <- function(path) {
  result <- suppressMessages(suppressWarnings(importProteomeDiscovererTMTData(path)))
  # UX round two (G1-08): a zip also reports which file became which batch, for the import page; the data are pinned.
  result$tmt_plexes <- NULL
  result$tmt_unused_plexes <- NULL
  digest::digest(result, algo = "sha256")
}
