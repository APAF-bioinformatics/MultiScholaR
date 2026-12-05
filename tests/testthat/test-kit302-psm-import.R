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

test_that("KIT-302 options: invalid roll-up options are refused", {
  expect_error(quietImport(plantedFile(), psm_rollup = kit302Options(q_threshold = 2)))
  expect_error(quietImport(plantedFile(), psm_rollup = kit302Options(interference_cut = 40)))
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
  expect_match(as.character(without), "Format-specific options not available", fixed = TRUE)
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
    reqFn = function(x) if (!isTRUE(x)) stop("req")
  )
  register(local_data)
  handlers[["input$process_data"]]()
  expect_null(seen$calls[[1L]]$rollup)
  handlers[["input$psm_confirm"]]()
  expect_equal(seen$calls[[2L]]$rollup$q_threshold, 0.02)
  expect_equal(seen$calls[[2L]]$rollup$interference_cut, 50)
  # Another file: the detection clears the PSM state, and the confirm event then starts nothing.
  runProtImportFormatDetection("x.tsv", useShinyFiles = TRUE, localData = local_data,
    readHeaders = function(path) c("Accession", "Abundance: F1: 126, S1"), detectPsm = function(path) NULL)
  expect_null(local_data$psm_info)
  expect_error(handlers[["input$psm_confirm"]](), "req")
  expect_length(seen$calls, 2L)
  expect_true("psmRollup" %in% names(formals(readProtImportDataWithStatus)))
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
