# KIT-302: Proteome Discoverer TMT import of a PSM-level export (detection, declared roll-up, counts, refusals) and the
# refusal of a repeated protein id in a protein table. The planted export is built by helper-kit302-psm.R.

quietImport <- function(...) suppressMessages(suppressWarnings(importProteomeDiscovererTMTData(...)))
kit302Options <- function(...) utils::modifyList(list(q_threshold = 0.01, interference_cut = NULL, mapping = NULL), list(...))

plantedFile <- function(quote = TRUE, ext = ".txt") {
  kit302WritePsm(kit302PlantedPsms(), tempfile(fileext = ext), quote = quote)
}

# --- OQ-6: what the design step does with a repeated protein id (confirming test, built directly) ----------------------
test_that("KIT-302 OQ-6: the design step's pivot returns list-columns for a protein on two rows (recorded behaviour)", {
  long <- data.frame(
    Protein.Ids = c("P1", "P1", "P2", "P2"), Run = c("126_S1", "126_S1", "126_S1", "127N_S2"),
    Abundance = c(1, 2, 3, 4)
  )
  wide <- suppressWarnings(tidyr::pivot_wider(long, id_cols = "Protein.Ids", names_from = "Run", values_from = "Abundance"))
  expect_true(is.list(wide[["126_S1"]]))
  # The design save then stops with an R error on the list-column; no list-column reaches the S4 table (K302I-10).
  expect_error(protDesignPlainLog2(wide, "Protein.Ids"))
})

test_that("KIT-302 OQ-6: a protein table with the same id on two rows of one file is refused with the count and an example", {
  path <- tempfile(fileext = ".tsv")
  utils::write.table(data.frame(Accession = c("P1", "P1", "P2", "P3", "P3"), `Abundance: F1: 126, S1` = 1:5,
    `Abundance: F2: 127N, S2` = 6:10, check.names = FALSE), path, sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(quietImport(path), class = "prot_import_repeated_protein")
  message <- tryCatch(quietImport(path), error = conditionMessage)
  expect_match(message, "lists 2 proteins on more than one row (for example P1 on 2 rows)", fixed = TRUE)
  expect_error(importProteomicsData("pd_tmt", path), class = "prot_import_repeated_protein")
})

test_that("KIT-302 OQ-6: a repeated id inside one zip member is refused with its class; a protein split across members is accepted", {
  directory <- tempfile("kit302-oq6-")
  dir.create(directory)
  repeated <- file.path(directory, "a.tsv")
  utils::write.table(data.frame(Accession = c("P1", "P1"), `Abundance: F1: 126, S1` = 1:2, check.names = FALSE),
    repeated, sep = "\t", row.names = FALSE, quote = FALSE)
  clean_one <- file.path(directory, "b.tsv")
  utils::write.table(data.frame(Accession = "P1", `Abundance: F1: 126, S1` = 1, check.names = FALSE),
    clean_one, sep = "\t", row.names = FALSE, quote = FALSE)
  clean_two <- file.path(directory, "c.tsv")
  utils::write.table(data.frame(Accession = "P1", `Abundance: F1: 126, S1` = 2, check.names = FALSE),
    clean_two, sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(importProteomicsData("pd_tmt", kit302WriteZip(list(a.tsv = repeated), tempfile(fileext = ".zip"))),
    class = "prot_import_repeated_protein")
  split <- quietImport(kit302WriteZip(list(b.tsv = clean_one, c.tsv = clean_two), tempfile(fileext = ".zip")))
  expect_identical(sort(unique(split$data$Batch)), c("b1", "b2"))
})

test_that("KIT-302 OQ-6: both fixtures (one row for each protein) still import", {
  root <- normalizePath(testthat::test_path("..", ".."))
  for (path in c(
    file.path(root, "tests", "testdata", "e2e", "prot_tmt", "pd_tmt_peptides.tsv"),
    file.path(root, "tests", "testdata", "e2e", "prot_tmt_pd", "pd_tmt_peptides.tsv")
  )) {
    expect_identical(quietImport(path)$data_type, "protein")
  }
})

# --- Detection and the ordered classification rule ---------------------------------------------------------------------
test_that("KIT-302 detection: the header of every kind is classified as the ordered rule says", {
  expect_identical(classifyPdTableHeader(KIT302_COLUMNS)$kind, "psm")
  expect_identical(classifyPdTableHeader(paste0("\"", KIT302_COLUMNS, "\""))$kind, "psm")
  expect_identical(classifyPdTableHeader(gsub(" ", ".", KIT302_COLUMNS, fixed = TRUE))$kind, "psm")
  expect_identical(classifyPdTableHeader(c("Accession", "Abundance: F1: 126, S1"))$kind, "protein")
  expect_identical(classifyPdTableHeader(c("Master.Protein.Accessions", "# Proteins", "Protein Accessions",
    "Abundance.126"))$kind, "protein")
  incomplete <- classifyPdTableHeader(setdiff(KIT302_COLUMNS, "PSM Ambiguity"))
  expect_identical(incomplete$kind, "psm_incomplete")
  expect_identical(incomplete$missing, "PSM Ambiguity")
  expect_identical(classifyPdTableHeader(c(KIT302_COLUMNS, "Accession"))$kind, "psm_ambiguous")
  expect_identical(classifyPdTableHeader(c(KIT302_COLUMNS, "Master Protein Accessions"))$kind, "psm")
})

test_that("KIT-302 detection: the 25 columns of the pinned reference script are a PSM export, in the reader and the GUI check", {
  expect_length(KIT302_COLUMNS, 25L)
  for (quote in c(TRUE, FALSE)) {
    path <- plantedFile(quote = quote)
    expect_identical(pdTableKind(path), "psm")
    detected <- detectProtImportPsmFile(path)
    expect_identical(detected$kind, "psm")
    expect_equal(detected$n_matches, 16)
    expect_equal(detected$n_plexes, 2)
  }
})

test_that("KIT-302 detection: the GUI check stores pd_tmt and the PSM state with format auto, quoted or not", {
  for (quote in c(TRUE, FALSE)) {
    local_data <- new.env()
    runProtImportFormatDetection(plantedFile(quote = quote), useShinyFiles = TRUE, localData = local_data)
    expect_identical(local_data$detected_format, "pd_tmt")
    expect_identical(local_data$psm_info$kind, "psm")
    expect_identical(resolveActiveProtImportFormat("auto", local_data$detected_format), "pd_tmt")
  }
})

test_that("KIT-302 detection: a protein export leaves the stored detection state as before", {
  path <- tempfile(fileext = ".tsv")
  utils::write.table(data.frame(Accession = "P1", `Abundance: F1: 126, S1` = 1, `Abundance: F2: 127N, S2` = 2,
    check.names = FALSE), path, sep = "\t", row.names = FALSE, quote = FALSE)
  with_psm_check <- new.env()
  without_psm_check <- new.env()
  runProtImportFormatDetection(path, useShinyFiles = TRUE, localData = with_psm_check)
  runProtImportFormatDetection(path, useShinyFiles = TRUE, localData = without_psm_check, detectPsm = function(...) NULL)
  expect_identical(mget(c("detected_format", "format_confidence"), envir = with_psm_check),
    mget(c("detected_format", "format_confidence"), envir = without_psm_check))
  expect_null(with_psm_check$psm_info)
  expect_identical(detectProteomicsFormat(c("Accession", "Abundance: F1: 126, S1"), "x.tsv")$format, "pd_tmt")
})

test_that("KIT-302 detection: a zip holding proteins.xlsx and psms.txt is classified from the xlsx only; txt-only zips are PSM", {
  protein_xlsx <- file.path(tempfile("kit302-z-"), "proteins.xlsx")
  dir.create(dirname(protein_xlsx))
  openxlsx::write.xlsx(data.frame(Accession = "P1", `Abundance: F1: 126, S1` = 1, check.names = FALSE), protein_xlsx)
  psm_txt <- plantedFile()
  mixed <- kit302WriteZip(list(proteins.xlsx = protein_xlsx, psms.txt = psm_txt), tempfile(fileext = ".zip"))
  expect_null(detectProtImportPsmFile(mixed))
  txt_only <- kit302WriteZip(list(psms.txt = psm_txt), tempfile(fileext = ".zip"))
  expect_identical(detectProtImportPsmFile(txt_only)$kind, "psm")
  rolled <- quietImport(txt_only, psm_rollup = kit302Options())
  expect_identical(rolled$column_mapping$batch_col, "Batch")
})

test_that("KIT-302 detection (K302I-01): a zip of .txt PSM members is detected as pd_tmt / psm through the GUI check", {
  zipped <- kit302WriteZip(list(`mix1_PSMs.txt` = plantedFile(), `mix2_PSMs.txt` = plantedFile()), tempfile(fileext = ".zip"))
  local_data <- new.env()
  runProtImportFormatDetection(zipped, useShinyFiles = TRUE, localData = local_data,
    logInfo = function(...) invisible(NULL), logError = function(...) invisible(NULL))
  expect_identical(local_data$detected_format, "pd_tmt")
  expect_identical(local_data$psm_info$kind, "psm")
  expect_equal(local_data$psm_info$n_matches, 32)
})

test_that("KIT-302 detection (K302I-01): a file whose header cannot be read clears the PSM state of the earlier file", {
  local_data <- new.env()
  runProtImportFormatDetection(plantedFile(), useShinyFiles = TRUE, localData = local_data)
  expect_false(is.null(local_data$psm_info))
  local_data$psm_rollup <- list(counts = data.frame())
  unreadable <- tempfile(fileext = ".zip")
  writeLines("not a zip", unreadable)
  runProtImportFormatDetection(unreadable, useShinyFiles = TRUE, localData = local_data,
    logInfo = function(...) invisible(NULL), logError = function(...) invisible(NULL))
  expect_null(local_data$psm_info)
  expect_null(local_data$psm_rollup)
  expect_identical(local_data$detected_format, "unknown")
})

test_that("KIT-302 detection (K302I-07): macOS archive entries are not members, and only the first line of a member is read", {
  directory <- tempfile("kit302-mac-")
  dir.create(file.path(directory, "__MACOSX"), recursive = TRUE)
  file.copy(plantedFile(), file.path(directory, "a_PSMs.txt"))
  writeLines("resource fork", file.path(directory, "__MACOSX", "._a_PSMs.txt"))
  zipped <- tempfile(fileext = ".zip")
  zip::zip(zipped, files = c("a_PSMs.txt", "__MACOSX/._a_PSMs.txt"), root = directory, mode = "mirror")
  expect_identical(selectPdZipMembers(c("a_PSMs.txt", "__MACOSX/._a_PSMs.txt", "._b.txt", "sub/._c.txt")), "a_PSMs.txt")
  expect_identical(detectProtImportPsmFile(zipped)$kind, "psm")
  expect_equal(detectProtImportPsmFile(zipped)$n_matches, 16)
})

# --- Refusals ---------------------------------------------------------------------------------------------------------
test_that("KIT-302 refusals: a PSM file with no roll-up options, an incomplete header, an Accession column, a mixed zip", {
  expect_error(quietImport(plantedFile()), class = "prot_import_psm_unconfirmed")
  expect_error(importProteomicsData("pd_tmt", plantedFile()), class = "prot_import_psm_unconfirmed")
  data <- kit302PlantedPsms()
  incomplete <- kit302WritePsm(data[, setdiff(names(data), "PSM Ambiguity")], tempfile(fileext = ".txt"))
  expect_error(quietImport(incomplete, psm_rollup = kit302Options()), class = "prot_import_psm_incomplete")
  expect_match(tryCatch(quietImport(incomplete, psm_rollup = kit302Options()), error = conditionMessage),
    "PSM Ambiguity", fixed = TRUE)
  data$Accession <- "P1"
  expect_error(quietImport(kit302WritePsm(data, tempfile(fileext = ".txt")), psm_rollup = kit302Options()),
    class = "prot_import_psm_ambiguous")
  protein <- tempfile(fileext = ".tsv")
  utils::write.table(data.frame(Accession = "P1", `Abundance: F1: 126, S1` = 1, check.names = FALSE), protein,
    sep = "\t", row.names = FALSE, quote = FALSE)
  mixed <- kit302WriteZip(list(a.tsv = protein, b.tsv = plantedFile(ext = ".tsv")), tempfile(fileext = ".zip"))
  expect_error(quietImport(mixed), "protein tables", class = "prot_import_psm_mixed")
})

test_that("KIT-302 refusals: psm_rollup with a protein file; q-Value without Percolator q-Value; neither q column", {
  protein <- tempfile(fileext = ".tsv")
  utils::write.table(data.frame(Accession = "P1", `Abundance: F1: 126, S1` = 1, check.names = FALSE), protein,
    sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(quietImport(protein, psm_rollup = kit302Options()), class = "prot_import_psm_rollup_unused")
  data <- kit302PlantedPsms()
  renamed <- data
  names(renamed)[names(renamed) == "Percolator q-Value"] <- "q-Value"
  expect_error(quietImport(kit302WritePsm(renamed, tempfile(fileext = ".txt")), psm_rollup = kit302Options()),
    "Percolator q-Value", class = "prot_import_psm_incomplete")
  neither <- quietImport(kit302WritePsm(data[, names(data) != "Percolator q-Value"], tempfile(fileext = ".txt")),
    psm_rollup = kit302Options())
  expect_false(neither$psm_rollup$options$q_column_present)
  expect_equal(kit302Count(neither$psm_rollup, "total", "removed_r2_q_above"), 0)
  expect_equal(kit302Count(neither$psm_rollup, "total", "removed_r2_no_q"), 0)
})

# --- The roll-up: every step's count equals the planted count ----------------------------------------------------------
test_that("KIT-302 roll-up: each step's counts equal the planted counts, per plex and in total", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options())
  rollup <- rolled$psm_rollup
  expected <- list(
    matches_in = c(13, 3, 16), removed_r2_q_above = c(1, 0, 1), removed_r2_no_q = c(1, 0, 1),
    removed_r3_rejected = c(1, 0, 1), removed_r4_shared = c(1, 1, 2), removed_r5_different_accessions = c(2, 0, 2),
    removed_r5_same_accession = c(1, 0, 1), removed_r7_interference = c(0, 0, 0), removed_r8_channel_missing = c(2, 0, 2),
    matches_kept = c(4, 2, 6), proteins_out = c(2, 2, 3), matches_per_protein_median = c(2, 1, 1.5),
    matches_per_protein_min = c(2, 1, 1)
  )
  for (step in names(expected)) {
    for (i in 1:3) {
      expect_equal(kit302Count(rollup, c("b1", "b2", "total")[[i]], step), expected[[step]][[i]], info = step)
    }
  }
  expect_equal(rollup$options$q_threshold, 0.01)
  expect_true(rollup$options$q_column_present)
})

test_that("KIT-302 roll-up: protein values are the sums of the kept matches in file order; q at the threshold is kept", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options())
  value <- function(protein, run) rolled$data$Abundance[rolled$data$Protein.Ids == protein & rolled$data$Run == run]
  for (j in seq_along(KIT302_CHANNELS)) {
    expect_identical(value("A", paste0("b1_", KIT302_CHANNELS[[j]])), 3000 + 2 * j)
    expect_identical(value("B", paste0("b1_", KIT302_CHANNELS[[j]])), 600 + 2 * j)
    expect_identical(value("A", paste0("b2_", KIT302_CHANNELS[[j]])), 300 + j)
    expect_identical(value("C", paste0("b2_", KIT302_CHANNELS[[j]])), 400 + j)
  }
  expect_equal(nrow(rolled$data), 40L)
})

test_that("KIT-302 roll-up: the long table and column mapping have a protein import's shape", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options())
  expect_identical(rolled$data_type, "protein")
  expect_identical(names(rolled$data), c("Protein.Ids", "Run", "Abundance", "Batch"))
  expect_identical(rolled$column_mapping,
    list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Abundance", batch_col = "Batch"))
  expect_true(all(grepl("^b[0-9]+_[0-9]+[NC]?$", rolled$data$Run)))
  summary <- describeProtImportData(rolled)
  expect_identical(summary$n_rows, 40L)
  expect_identical(summary$psm_rollup, rolled$psm_rollup)
})

test_that("KIT-302 roll-up: an isolation interference cut is inclusive and drops a match with no value", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options(interference_cut = 50))
  expect_equal(kit302Count(rolled$psm_rollup, "b1", "removed_r7_interference"), 2)
  expect_equal(kit302Count(rolled$psm_rollup, "b1", "matches_kept"), 2)
  expect_equal(rolled$psm_rollup$options$interference_cut, 50)
  value <- rolled$data$Abundance[rolled$data$Protein.Ids == "A" & rolled$data$Run == "b1_126"]
  expect_identical(value, 1001)
})

test_that("KIT-302 roll-up: a mapping table sums two spectrum files into one plex; scan numbers repeat across files", {
  mapping <- data.frame(spectrum_file = c("f1.raw", "f2.raw"), plex = c("x", "x"))
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options(mapping = mapping))
  expect_identical(unique(rolled$data$Batch), "b1")
  expect_equal(kit302Count(rolled$psm_rollup, "total", "matches_kept"), 6)
  expect_identical(rolled$data$Abundance[rolled$data$Protein.Ids == "A" & rolled$data$Run == "b1_126"], 3303)
})

test_that("KIT-302 roll-up: the mapping table's refusals name the spectrum file", {
  expect_error(quietImport(plantedFile(), psm_rollup = kit302Options(
    mapping = data.frame(spectrum_file = "f1.raw", plex = "x"))), "f2.raw", class = "prot_import_psm_mapping")
  expect_error(quietImport(plantedFile(), psm_rollup = kit302Options(
    mapping = data.frame(spectrum_file = c("f1.raw", "f2.raw", "other.raw"), plex = c("x", "x", "y")))),
    "other.raw", class = "prot_import_psm_mapping")
})

test_that("KIT-302 roll-up: zip members are one plex each; R5 keys by member, spectrum file and scan", {
  one <- kit302WritePsm(kit302PlantedPsms()[1:2, ], tempfile(fileext = ".txt"))
  two <- kit302WritePsm(kit302PlantedPsms()[1:2, ], tempfile(fileext = ".txt"))
  rolled <- quietImport(kit302WriteZip(list(a.txt = one, b.txt = two), tempfile(fileext = ".zip")),
    psm_rollup = kit302Options())
  expect_identical(sort(unique(rolled$data$Batch)), c("b1", "b2"))
  expect_equal(kit302Count(rolled$psm_rollup, "total", "matches_kept"), 4)
  expect_equal(kit302Count(rolled$psm_rollup, "total", "removed_r5_different_accessions"), 0)
})

test_that("KIT-302 roll-up: a PSM .xlsx below the cap is read and rolled up; a text-numeric cell goes through the KIT-102 check", {
  xlsx <- tempfile(fileext = ".xlsx")
  openxlsx::write.xlsx(kit302PlantedPsms(), xlsx)
  rolled <- quietImport(xlsx, psm_rollup = kit302Options())
  expect_equal(kit302Count(rolled$psm_rollup, "total", "matches_kept"), 6)
  text <- kit302PlantedPsms()
  text[["Abundance: 126"]] <- as.character(text[["Abundance: 126"]])
  text[["Abundance: 126"]][1] <- "not a number"
  expect_error(quietImport(kit302WritePsm(text, tempfile(fileext = ".txt")), psm_rollup = kit302Options()),
    class = "prot_import_non_numeric_quantity")
})

test_that("KIT-302 roll-up: rows reach R5 and the sum in file order (the later, larger match is not the one kept)", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options())
  # scan 7 lists the match with base 500 before the one with base 2000; the first is kept, so B is 500 + 100 + 2j.
  expect_identical(rolled$data$Abundance[rolled$data$Protein.Ids == "B" & rolled$data$Run == "b1_126"], 602)
})

test_that("KIT-302 K302I-13: one DuckDB connection serves the whole import, one table for each zip member", {
  opened <- 0L
  original <- openPdPsmConnection
  testthat::local_mocked_bindings(openPdPsmConnection = function(...) {
    opened <<- opened + 1L
    original(...)
  })
  one <- kit302WritePsm(kit302PlantedPsms()[1:2, ], tempfile(fileext = ".txt"))
  two <- kit302WritePsm(kit302PlantedPsms()[1:2, ], tempfile(fileext = ".txt"))
  three <- kit302WritePsm(kit302PlantedPsms()[14:15, ], tempfile(fileext = ".txt"))
  rolled <- quietImport(kit302WriteZip(list(a.txt = one, b.txt = two, c.txt = three), tempfile(fileext = ".zip")),
    psm_rollup = kit302Options())
  expect_identical(opened, 1L)
  expect_identical(sort(unique(rolled$data$Batch)), c("b1", "b2", "b3"))
  expect_equal(kit302Count(rolled$psm_rollup, "total", "matches_kept"), 6)
  opened <- 0L
  quietImport(plantedFile(), psm_rollup = kit302Options())
  expect_identical(opened, 1L)
  # A mapping table that joins plexes across members still reads each member's own matches.
  opened <- 0L
  mapped <- quietImport(kit302WriteZip(list(a.txt = one, b.txt = two), tempfile(fileext = ".zip")),
    psm_rollup = kit302Options(mapping = data.frame(spectrum_file = "f1.raw", plex = "x")))
  expect_identical(opened, 1L)
  expect_identical(unique(mapped$data$Batch), "b1")
  expect_equal(kit302Count(mapped$psm_rollup, "total", "matches_kept"), 4)
})

test_that("KIT-302 K302I-14: the q threshold is inclusive at 0.01 and at 0.05, and a match just above it is removed", {
  for (threshold in c(0.01, 0.05, 0.001, 0.1)) {
    rows <- rbind(
      kit302Row(1, "A", q = threshold),
      kit302Row(2, "B", q = threshold * (1 + 1e-6)),
      kit302Row(3, "C", q = threshold * (1 - 1e-6))
    )
    rolled <- quietImport(kit302WritePsm(rows, tempfile(fileext = ".txt")), psm_rollup = kit302Options(q_threshold = threshold))
    expect_equal(kit302Count(rolled$psm_rollup, "b1", "removed_r2_q_above"), 1, info = threshold)
    expect_equal(kit302Count(rolled$psm_rollup, "b1", "matches_kept"), 2, info = threshold)
    expect_setequal(unique(rolled$data$Protein.Ids), c("A", "C"))
  }
})

test_that("KIT-302 K302I-17: matches with no First Scan count as one spectrum under R5, and the removals are counted", {
  same <- rbind(kit302Row(NA, "A", base = 100), kit302Row(NA, "A", base = 200), kit302Row(3, "B"))
  rolled <- quietImport(kit302WritePsm(same, tempfile(fileext = ".txt")), psm_rollup = kit302Options())
  expect_equal(kit302Count(rolled$psm_rollup, "b1", "removed_r5_same_accession"), 1)
  expect_equal(kit302Count(rolled$psm_rollup, "b1", "matches_kept"), 2)
  different <- rbind(kit302Row(NA, "A"), kit302Row(NA, "B"), kit302Row(3, "B"))
  rolled <- quietImport(kit302WritePsm(different, tempfile(fileext = ".txt")), psm_rollup = kit302Options())
  expect_equal(kit302Count(rolled$psm_rollup, "b1", "removed_r5_different_accessions"), 2)
  expect_equal(kit302Count(rolled$psm_rollup, "b1", "matches_kept"), 1)
})

test_that("KIT-302 options: invalid roll-up options are refused with a class and plain words", {
  for (bad in list(kit302Options(q_threshold = 2), kit302Options(q_threshold = NA_real_),
    kit302Options(interference_cut = 40), kit302Options(q_treshold = 0.05))) {
    expect_error(quietImport(plantedFile(), psm_rollup = bad), class = "prot_import_psm_options")
  }
  message <- tryCatch(quietImport(plantedFile(), psm_rollup = kit302Options(q_threshold = NA_real_)),
    error = conditionMessage)
  expect_match(message, "confidence cut-off", ignore.case = TRUE)
  expect_error(quietImport(plantedFile(), psm_rollup = kit302Options(mapping = data.frame(file = "f1.raw", group = 1))),
    class = "prot_import_psm_mapping")
})

test_that("KIT-302 R4: a ';' accession with # Proteins 1 is dropped on its own, and an .xlsx above the cap is refused", {
  data <- rbind(kit302Row(1, "A"), kit302Row(2, "B;C", n_proteins = 1L), kit302Row(3, "B"))
  rolled <- quietImport(kit302WritePsm(data, tempfile(fileext = ".txt")), psm_rollup = kit302Options())
  expect_equal(kit302Count(rolled$psm_rollup, "total", "removed_r4_shared"), 1)
  expect_equal(kit302Count(rolled$psm_rollup, "total", "matches_kept"), 2)
  xlsx <- tempfile(fileext = ".xlsx")
  openxlsx::write.xlsx(kit302PlantedPsms(), xlsx)
  testthat::local_mocked_bindings(pdPsmXlsxMaxBytes = function() 10)
  expect_error(quietImport(xlsx, psm_rollup = kit302Options()), class = "prot_import_psm_xlsx_too_large")
  expect_match(tryCatch(quietImport(xlsx, psm_rollup = kit302Options()), error = conditionMessage),
    "tab-separated text", fixed = TRUE)
  expect_true(isTRUE(detectProtImportPsmFile(xlsx)$too_large))
  expect_match(as.character(buildProtImportFormatSpecificOptionsUi("pd_tmt", shiny::NS("m"),
    psmInfo = list(kind = "psm", n_matches = NA_real_, n_plexes = NA_real_, too_large = TRUE))), "tab-separated text",
    fixed = TRUE)
})

# --- GUI side --------------------------------------------------------------------------------------------------------
test_that("KIT-302 GUI: the options reach the reader through importProteomicsData and the GUI-side helper", {
  seen <- NULL
  readers <- list(pd_tmt = function(filepath, psm_rollup = NULL) {
    seen <<- list(filepath = filepath, psm_rollup = psm_rollup)
    list(data = data.frame(), data_type = "protein", column_mapping = list())
  })
  importProteomicsData("pd_tmt", "x.txt", options = list(psm_rollup = kit302Options()), readers = readers)
  expect_identical(seen$psm_rollup, kit302Options())
  importProteomicsData("pd_tmt", "x.txt", readers = readers)
  expect_null(seen$psm_rollup)
  importProtImportDataByFormat("pd_tmt", "x.txt", input = list(), importPdTmt = readers$pd_tmt, psmRollup = kit302Options())
  expect_identical(seen$psm_rollup, kit302Options())
})

test_that("KIT-302 GUI: the box's options are read from its inputs; the box shows only for a detected PSM file", {
  options <- readProtImportPsmRollupOptions(list(psm_q_threshold = 0.02, psm_interference = "30"))
  expect_equal(options$q_threshold, 0.02)
  expect_equal(options$interference_cut, 30)
  expect_null(options$mapping)
  expect_null(readProtImportPsmRollupOptions(list(psm_interference = "none"))$interference_cut)
  without <- buildProtImportFormatSpecificOptionsUi("pd_tmt", shiny::NS("m"))
  expect_match(as.character(without), "Proteome Discoverer protein table: no options to set.", fixed = TRUE)
  box <- as.character(buildProtImportFormatSpecificOptionsUi("pd_tmt", shiny::NS("m"),
    psmInfo = list(kind = "psm", n_matches = 412330, n_plexes = 3)))
  expect_match(box, "412,330 matches from 3 TMT experiments", fixed = TRUE)
  expect_match(box, "m-psm_confirm", fixed = TRUE)
  expect_match(box, "0.01", fixed = TRUE)
})

test_that("KIT-302 GUI: the Import button passes no options; only the box's confirm passes them; another file clears the box", {
  handlers <- list()
  capture <- function(eventExpr, handlerExpr, ...) {
    key <- paste(deparse(substitute(eventExpr)), collapse = "")
    handler_expr <- substitute(handlerExpr)
    frame <- parent.frame()
    handlers[[key]] <<- function() eval(handler_expr, frame)
    invisible(NULL)
  }
  seen <- new.env()
  seen$calls <- list()
  local_data <- new.env()
  local_data$psm_info <- list(kind = "psm", n_matches = 16, n_plexes = 2)
  input <- list(psm_q_threshold = 0.02, psm_interference = "50")
  register <- function(data) registerProtImportObservers(
    input = input, output = list(), session = list(), workflowData = list(), localData = data,
    experimentPaths = list(), useShinyFiles = TRUE, searchResultsPathReactive = function() "x.txt",
    fastaPathReactive = function() NULL, activeFormatReactive = function() "pd_tmt", observeEventFn = capture,
    startProcessingFn = function(...) NULL,
    runProcessingSafelyFn = function(runProcessing, ...) {
      seen$calls <- c(seen$calls, list(list(rollup = environment(runProcessing)$psmRollup)))
      invisible(NULL)
    },
    showNotificationFn = function(...) invisible(NULL),
    reqFn = function(x) if (!isTRUE(x)) stop("req")
  )
  register(local_data)
  handlers[["input$process_data"]]()
  expect_length(seen$calls, 0L)
  handlers[["input$psm_confirm"]]()
  expect_equal(seen$calls[[1L]]$rollup$q_threshold, 0.02)
  expect_equal(seen$calls[[1L]]$rollup$interference_cut, 50)
  # Another file: the detection clears the PSM state, and the confirm event then starts nothing.
  runProtImportFormatDetection("x.tsv", useShinyFiles = TRUE, localData = local_data,
    readHeaders = function(path) c("Accession", "Abundance: F1: 126, S1"), detectPsm = function(path) NULL)
  expect_null(local_data$psm_info)
  expect_error(handlers[["input$psm_confirm"]](), "req")
  expect_length(seen$calls, 1L)
  expect_true("psmRollup" %in% names(formals(readProtImportDataWithStatus)))
})

test_that("KIT-302 GUI (K302I-04): after an import the box shows the options that were used, with the counts", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options(q_threshold = 0.05, interference_cut = 30))
  box <- as.character(buildProtImportFormatSpecificOptionsUi("pd_tmt", shiny::NS("m"),
    psmInfo = list(kind = "psm", n_matches = 16, n_plexes = 2), psmRollup = rolled$psm_rollup))
  expect_match(box, 'value="0.05"', fixed = TRUE)
  expect_match(box, 'value="30" checked', fixed = TRUE)
  expect_match(box, "Confidence cut-off used: 0.05.", fixed = TRUE)
  expect_match(box, "Of 16 matches, ", fixed = TRUE)
})

test_that("KIT-302 GUI: the notice states every count of the roll-up, and says when the file has no q-value column", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options())
  notice <- formatProtImportPsmNotice(rolled$psm_rollup)
  expect_match(notice, "Of 16 matches, 6 were used.", fixed = TRUE)
  expect_match(notice, "1 with a q-value above the cut-off; 1 with no q-value; 1 marked as rejected", fixed = TRUE)
  expect_match(notice, "3 proteins in 2 experiments", fixed = TRUE)
  data <- kit302PlantedPsms()
  data[["Percolator q-Value"]] <- NULL
  rolled_without <- quietImport(kit302WritePsm(data, tempfile(fileext = ".txt")), psm_rollup = kit302Options())
  expect_match(formatProtImportPsmNotice(rolled_without$psm_rollup), "no q-value filter was applied", fixed = TRUE)
})

test_that("KIT-302 GUI (K302I-08): the Import button on a PSM file points to the box's button and starts nothing", {
  notices <- character()
  calls <- 0L
  handlers <- list()
  capture <- function(eventExpr, handlerExpr, ...) {
    handler_expr <- substitute(handlerExpr)
    frame <- parent.frame()
    handlers[[paste(deparse(substitute(eventExpr)), collapse = "")]] <<- function() eval(handler_expr, frame)
    invisible(NULL)
  }
  local_data <- new.env()
  local_data$psm_info <- list(kind = "psm", n_matches = 16, n_plexes = 2)
  registerProtImportObservers(
    input = list(), output = list(), session = list(), workflowData = list(), localData = local_data,
    experimentPaths = list(), useShinyFiles = TRUE, searchResultsPathReactive = function() "x.txt",
    fastaPathReactive = function() NULL, activeFormatReactive = function() "pd_tmt", observeEventFn = capture,
    startProcessingFn = function(...) NULL,
    runProcessingSafelyFn = function(...) calls <<- calls + 1L,
    showNotificationFn = function(ui, ...) notices <<- c(notices, ui),
    reqFn = function(x) if (!isTRUE(x)) stop("req")
  )
  handlers[["input$process_data"]]()
  expect_identical(calls, 0L)
  expect_match(notices, "Combine the matches and import", fixed = TRUE)
  expect_false(any(grepl("psm_rollup", notices, fixed = TRUE)))
})

test_that("KIT-302 GUI (K302I-11): the mapping table is read exactly as written", {
  path <- tempfile(fileext = ".tsv")
  writeLines(c("spectrum_file\tplex", " f1.raw \t01", "f2.raw\t02"), path)
  options <- readProtImportPsmRollupOptions(list(psm_mapping_standard = list(datapath = path)))
  expect_identical(options$mapping$spectrum_file, c(" f1.raw ", "f2.raw"))
  expect_identical(options$mapping$plex, c("01", "02"))
})

# --- The analysis record and the import summary ----------------------------------------------------------------------
test_that("KIT-302 record: describeProtImportData of a protein import has no psm_rollup field", {
  summary <- describeProtImportData(list(
    data = data.frame(Protein.Ids = "P1", Run = "r", Abundance = 1),
    column_mapping = list(protein_col = "Protein.Ids", run_col = "Run")
  ))
  expect_identical(names(summary), c("n_rows", "n_runs", "n_proteins", "n_peptides"))
})

test_that("KIT-302 record: the sheet of a record that carries the roll-up lists its counts", {
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options())
  record <- jsonlite::fromJSON(jsonlite::toJSON(list(psm_rollup = rolled$psm_rollup), auto_unbox = TRUE, digits = I(17),
    null = "null", na = "null"), simplifyVector = FALSE)
  tables <- workflowAnalysisRecordTables(utils::modifyList(list(software = list(), inputs = list(), design = list(),
    steps = list(), analyses = list(), external_resources = list()), record))
  expect_identical(names(tables$psm_rollup), c("plex", "step", "n"))
})

test_that("KIT-302 record (K302I-03): a record with a PSM import carries the roll-up as one field, writes and reads back; a protein import's record names are unchanged", {
  owner <- function(result) {
    root <- tempfile("kit302-record-")
    dir.create(root)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit302-record", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    recordDIAImportMetadata(manager, result$data, result, list(entity_id = "import-1"))
    manager
  }
  rolled <- quietImport(plantedFile(), psm_rollup = kit302Options(interference_cut = 50))
  psm_manager <- owner(rolled)
  withr::defer(closeDIAStateAdapter(psm_manager))
  psm_record <- buildWorkflowAnalysisRecord(psm_manager)
  expect_true("psm_rollup" %in% names(psm_record))
  expect_identical(psm_record$psm_rollup$counts, rolled$psm_rollup$counts)
  expect_equal(psm_record$psm_rollup$options$q_threshold, 0.01)
  path <- withr::local_tempfile(fileext = ".json")
  writeWorkflowAnalysisRecord(psm_manager, path)
  back <- jsonlite::read_json(path, simplifyVector = FALSE)
  expect_equal(back$psm_rollup$options$interference_cut, 50)
  expect_length(back$psm_rollup$counts, nrow(rolled$psm_rollup$counts))
  tables <- workflowAnalysisRecordTables(back)
  expect_identical(names(tables$psm_rollup), c("plex", "step", "n"))

  protein <- list(data = data.frame(Protein.Ids = c("P1", "P2"), Run = "b1_126", Abundance = c(1, 2), Batch = "b1"),
    data_type = "protein", column_mapping = list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Abundance"))
  protein_manager <- owner(protein)
  withr::defer(closeDIAStateAdapter(protein_manager))
  protein_record <- buildWorkflowAnalysisRecord(protein_manager)
  expect_identical(names(protein_record), setdiff(names(psm_record), "psm_rollup"))
})

test_that("KIT-409 record: a MaxQuant import records its import options (box off); a store without them writes no import_options key", {
  owner <- function(result) {
    root <- tempfile("kit409-record-")
    dir.create(root)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit409-record", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    recordDIAImportMetadata(manager, result$data, result, list(entity_id = "import-1"))
    manager
  }
  input_path <- withr::local_tempfile(fileext = ".txt")
  utils::write.table(data.frame(Protein.IDs = c("P1", "P2", "P3"), LFQ.intensity.WT_1 = c(10, 20, 30),
    Intensity.WT_1 = c(11, 21, 31), Potential.contaminant = c("", "+", ""), Reverse = c("", "", "+"), check.names = FALSE),
    input_path, sep = "\t", row.names = FALSE, quote = FALSE)
  result <- suppressWarnings(suppressMessages(importMaxQuantData(input_path, use_lfq = FALSE, filter_contaminants = FALSE)))
  manager <- owner(result)
  withr::defer(closeDIAStateAdapter(manager))
  record <- buildWorkflowAnalysisRecord(manager)
  expect_true("import_options" %in% names(record))
  expect_identical(record$import_options$format, "maxquant")
  expect_false(record$import_options$use_lfq)
  expect_identical(record$import_options$quantity_used, "intensity")
  expect_false(record$import_options$filter_contaminants)
  expect_length(record$import_options$flags_filtered, 0L)
  path <- withr::local_tempfile(fileext = ".json")
  writeWorkflowAnalysisRecord(manager, path)
  back <- jsonlite::read_json(path, simplifyVector = FALSE)
  expect_identical(back$import_options$quantity_used, "intensity")

  bare <- list(data = result$data, data_type = "protein", column_mapping = result$column_mapping)
  bare_manager <- owner(bare)
  withr::defer(closeDIAStateAdapter(bare_manager))
  expect_false("import_options" %in% names(buildWorkflowAnalysisRecord(bare_manager)))
})

# --- S-2: protein-level outputs do not change ------------------------------------------------------------------------
test_that("KIT-302 S-2: the reader's whole return for protein-level inputs equals the base tree's digests", {
  root <- normalizePath(testthat::test_path("..", ".."))
  expected <- utils::read.delim(file.path(root, "tests", "testdata", "kit302", "s2-digests.tsv"), stringsAsFactors = FALSE)
  inputs <- kit302ProteinInputs(root)
  expect_setequal(expected$input, names(inputs))
  for (name in names(inputs)) {
    expect_identical(kit302ImportDigest(inputs[[name]]), expected$sha256[expected$input == name], info = name)
  }
})

test_that("VAL-1184 D4: the organism set on the import screen is recorded in the analysis record; a store without one has no organism key", {
  root <- tempfile("val1184-organism-")
  dir.create(root)
  manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "val1184-organism", "DIA"), WorkflowState$new(audit_enabled = FALSE))
  withr::defer(closeDIAStateAdapter(manager))
  manager$.context$reference_states <- TRUE
  result <- list(data = data.frame(Protein.Ids = c("P1", "P2"), Run = "r1", Abundance = c(1, 2)), data_type = "protein",
    column_mapping = list(protein_col = "Protein.Ids", run_col = "Run", quantity_col = "Abundance"))
  recordDIAImportMetadata(manager, result$data, result, list(entity_id = "import-1"))
  expect_false("organism" %in% names(buildWorkflowAnalysisRecord(manager)))

  recordWorkflowOrganism(manager, 9606L, "Homo sapiens")

  record <- buildWorkflowAnalysisRecord(manager)
  expect_identical(record$organism$taxon_id, "9606")
  expect_identical(record$organism$organism_name, "Homo sapiens")
  path <- withr::local_tempfile(fileext = ".json")
  writeWorkflowAnalysisRecord(manager, path)
  back <- jsonlite::read_json(path, simplifyVector = FALSE)
  expect_identical(back$organism$organism_name, "Homo sapiens")
  expect_true(validateWorkflowAnalysisRecord(back)$valid)
})
