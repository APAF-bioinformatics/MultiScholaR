# KIT-101 W3: the entry-point behaviour suite, proteomics. `mod_proteomics_server` under testServer from import to the
# summary on each committed proteomics fixture (helper-gui-entry.R), compared step by step with its frozen oracle
# (tests/testdata/gui-entry/<lane>.json). No skip: a lane that cannot run fails.

test_that("KIT-101 entry lane prot_dia: DIA-NN, the DIA route, with enrichment through the doubles", {
  guiEntryExpectLane("prot_dia")
})

test_that("KIT-101 entry lane prot_dia_limpa: DIA-NN, the DIA_LIMPA route", {
  guiEntryExpectLane("prot_dia_limpa")
})

test_that("KIT-101 entry lane prot_tmt: Proteome Discoverer TMT, the protein route", {
  guiEntryExpectLane("prot_tmt")
})

test_that("KIT-101 entry lane prot_lfq: MaxQuant LFQ, the protein route", {
  guiEntryExpectLane("prot_lfq")
})

test_that("KIT-101 entry lane prot_lfq_fragpipe: FragPipe LFQ, the protein route", {
  guiEntryExpectLane("prot_lfq_fragpipe")
})

# KIT-302 (VAL-606 D4): the reader-level lane of the PSM export. Not a GUI lane: the reader and the detection check run on a planted
# PSM file (a quoted header, the 25 PSM columns, backslash and drive-letter spectrum file names) and the counts and the table digest
# are the Linux values, so the Windows runner's installed R is compared with them. No record is written (oracle: `{"steps": {}}`).
test_that("KIT-101 entry lane kit302_psm_reader: the PSM export, read at reader level (counts and protein table digest)", {
  planted <- kit302PlantedPsms()
  planted[["Spectrum File"]] <- ifelse(planted[["Spectrum File"]] == "f1.raw", "C:\\Data\\run one\\f1.raw", "D:\\Data\\f2.raw")
  path <- kit302WritePsm(planted, tempfile(fileext = ".txt"))
  expect_identical(pdTableKind(path), "psm")
  expect_identical(detectProtImportPsmFile(path)$kind, "psm")
  rolled <- suppressMessages(suppressWarnings(importProteomeDiscovererTMTData(path, psm_rollup = list(q_threshold = 0.01))))
  expected <- list(
    matches_in = c(13, 3, 16), removed_r2_q_above = c(1, 0, 1), removed_r2_no_q = c(1, 0, 1), removed_r3_rejected = c(1, 0, 1),
    removed_r4_shared = c(1, 1, 2), removed_r5_different_accessions = c(2, 0, 2), removed_r5_same_accession = c(1, 0, 1),
    removed_r7_interference = c(0, 0, 0), removed_r8_channel_missing = c(2, 0, 2), matches_kept = c(4, 2, 6),
    proteins_out = c(2, 2, 3), matches_per_protein_median = c(2, 1, 1.5), matches_per_protein_min = c(2, 1, 1)
  )
  for (step in names(expected)) {
    for (i in 1:3) expect_equal(kit302Count(rolled$psm_rollup, c("b1", "b2", "total")[[i]], step), expected[[step]][[i]], info = step)
  }
  table_text <- paste(rolled$data$Protein.Ids, rolled$data$Run, sprintf("%.17g", rolled$data$Abundance), rolled$data$Batch, sep = "|",
    collapse = "\n")
  expect_identical(digest::digest(table_text, algo = "sha256", serialize = FALSE),
    "83f28f33282649859f3117e64502871cf28a66a2b65e110d05d36faef2c0272b")
})
