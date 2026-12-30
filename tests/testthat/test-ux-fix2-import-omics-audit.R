library(testthat)

# Audit corrections to the omics import (made-up data only). B2: the decimal mark is decided over the whole file, a mark
# that could separate thousands refuses the file, and every saved value is the value written in the source file.

audit_samples <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")

# The written cells of a table: numbers as text with a point, `decimal` swaps the mark.
audit_table <- function(id = "Alignment ID", n = 8L, decimal = ".", whole = FALSE) {
  x <- stats::setNames(data.frame(sprintf("F%03d", seq_len(n)), paste("Compound", seq_len(n))), c(id, "Name"))
  value <- function(k) if (whole) as.character(100L + seq_len(n) * k) else sprintf("%.1f", 174028.5 + seq_len(n) * k / 10)
  for (i in seq_along(audit_samples)) x[[audit_samples[[i]]]] <- value(i)
  if (!whole) x$KO_1[2] <- "2.5"
  if (identical(decimal, ",")) for (s in audit_samples) x[[s]] <- sub(".", ",", x[[s]], fixed = TRUE)
  x
}

audit_write <- function(x, name, sep = "\t", quote = FALSE, dir = tempfile()) {
  dir.create(dir, showWarnings = FALSE)
  path <- file.path(dir, name)
  utils::write.table(x, path, sep = sep, row.names = FALSE, quote = quote)
  path
}

audit_preview <- function(omic, path) {
  import <- omicGuiConfig(omic)$import
  omicImportFeatureTablePreview(path, omicGuiConfig(omic))
}

# Import a previewed file and return the saved table as text, read from disk.
audit_saved <- function(omic, path) {
  config <- omicGuiConfig(omic)
  preview <- audit_preview(omic, path)
  source_dir <- tempfile("src")
  dir.create(source_dir)
  request <- list(assay1_name = "A", assay1_data = preview$assay_data, assay1_file = path,
    vendor_format = config$import$default_format, detected_format = preview$detected_format,
    id_col = preview$assay_data |> names() |> utils::head(1L), annotation_col = preview$updates$annotation$selected %||% "",
    sample_columns = preview$import_result$sample_columns, sanitize_names = FALSE,
    experiment_paths = list(source_dir = source_dir))
  importOmicsTables(request, config)
  utils::read.delim(file.path(source_dir, "data_cln_A.tab"), check.names = FALSE, colClasses = "character")
}

audit_omics <- list(lipidomics = "Alignment ID", metabolomics = "Alignment ID", lipidsearch = "LipidName")

test_that("B2: decimal commas are never read as thousands marks, with any separator, and every saved value is the file's", {
  for (omic in names(audit_omics)) {
    real <- if (omic == "lipidsearch") "lipidomics" else omic
    truth <- audit_table(audit_omics[[omic]])
    comma <- audit_table(audit_omics[[omic]], decimal = ",")
    paths <- list(tab = audit_write(comma, "comma.txt"), semicolon = audit_write(comma, "comma.csv", ";"),
      quoted = audit_write(comma, "quoted.csv", ",", quote = TRUE), point = audit_write(truth, "point.tsv"))
    for (case in names(paths)) {
      saved <- audit_saved(real, paths[[case]])
      for (s in audit_samples) {
        expect_identical(as.numeric(saved[[s]]), as.numeric(truth[[s]]), info = paste(omic, case, s))
      }
    }
  }
})

test_that("B2: the mark is decided over the whole file, not its first lines", {
  late <- audit_table(n = 400L, whole = TRUE)
  late$KO_2[390] <- "2,5"
  for (sep in c("\t", ";")) {
    saved <- audit_saved("metabolomics", audit_write(late, "late.txt", sep))
    expect_identical(as.numeric(saved$KO_2[390]), 2.5)
    expect_identical(as.numeric(saved$KO_2[1]), as.numeric(late$KO_2[1]))
  }
})

test_that("B2: mixed and ambiguous marks are refused with the column and the value", {
  bad <- function(column, rows, values, sep = "\t", quote = FALSE, omic = "metabolomics") {
    x <- audit_table(whole = TRUE)
    x[[column]][rows] <- values
    path <- audit_write(x, "bad.txt", sep, quote)
    error <- tryCatch(audit_preview(omic, path), error = function(e) e)
    expect_s3_class(error, "omics_import_unreadable")
    conditionMessage(error)
  }
  for (omic in c("metabolomics", "lipidomics")) {
    expect_match(bad("WT_1", 3, "1.100,5", omic = omic), "Column 'WT_1' holds \"1.100,5\"", fixed = TRUE)
    expect_match(bad("WT_1", 1:8, "1,234", omic = omic), "Column 'WT_1' holds \"1,234\"", fixed = TRUE)
  }
  expect_match(bad("KO_3", 2, "1,234", ",", TRUE), "Column 'KO_3' holds \"1,234\"", fixed = TRUE)
  expect_match(bad("WT_2", 4, "1.100", ";"), "holds \"1.100\"", fixed = TRUE)
  mixed <- audit_table(decimal = ",")
  mixed$Version <- "1.5"
  error <- tryCatch(audit_preview("metabolomics", audit_write(mixed, "version.csv", ";")), error = function(e) e)
  expect_match(conditionMessage(error), "Column 'Version' holds \"1.5\" and column 'KO_1' holds", fixed = TRUE)
})

test_that("B2: the second file of two is read by its own decimal mark, and refused on its own", {
  config <- omicGuiConfig("lipidomics")
  point <- audit_write(audit_table(), "pos.tsv")
  comma <- audit_write(audit_table(decimal = ","), "neg.txt")
  first <- audit_preview("lipidomics", point)
  source_dir <- tempfile("src")
  dir.create(source_dir)
  request <- list(assay1_name = "A", assay1_data = first$assay_data, assay1_file = point, assay2_file = comma,
    assay2_name = "B", vendor_format = "msdial", detected_format = first$detected_format, id_col = "Alignment ID",
    annotation_col = "Name", sample_columns = audit_samples, sanitize_names = FALSE,
    experiment_paths = list(source_dir = source_dir))
  importOmicsTables(request, config)
  second <- utils::read.delim(file.path(source_dir, "data_cln_B.tab"), check.names = FALSE)
  expect_identical(second$KO_1, as.numeric(audit_table()$KO_1))
  unsure <- audit_table(whole = TRUE)
  unsure$KO_1 <- "1,234"
  request$assay2_file <- audit_write(unsure, "unsure.txt")
  expect_error(importOmicsTables(request, config), "Column 'KO_1' holds \"1,234\"", fixed = TRUE)
})

test_that("B2: a count table's decimal commas are read as decimals and refused as fractions, ambiguous ones refused", {
  counts <- audit_table("GeneID", whole = TRUE)
  names(counts)[2] <- "GeneName"
  for (sep in c("\t", ";", ",")) {
    x <- counts
    x$KO_1[2] <- "2,5"
    preview <- previewTrxCountsImport(audit_write(x, "c.txt", sep, quote = sep == ","))
    expect_identical(preview$assay_data$KO_1[[2]], 2.5)
    x$KO_1 <- "1,000"
    expect_error(previewTrxCountsImport(audit_write(x, "c2.txt", sep, quote = sep == ",")), "holds \"1,000\"", fixed = TRUE)
  }
  # Names with commas are text and change nothing.
  counts$GeneName <- "protein kinase C, alpha 1,2"
  expect_identical(previewTrxCountsImport(audit_write(counts, "names.tsv"))$assay_data$KO_1[[2]], as.numeric(counts$KO_1[2]))
})

# The page's server, driven without a browser (the tick boxes and the file choosers are in the -app test file).
audit_server <- function(omic, code) {
  withr::local_options(multischolar.test_mode = TRUE)
  dir <- tempfile("srv")
  dir.create(file.path(dir, "source"), recursive = TRUE)
  workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
    processing_log = list(), data_tbl = NULL)
  shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
    experiment_paths = list(source_dir = file.path(dir, "source")), config = omicGuiConfig(omic)), {
    choose <- function(path) {
      session$setInputs(assay1_file_std = data.frame(name = basename(path), size = file.size(path), type = "text/plain",
        datapath = path))
    }
    columns <- function(annotation = "Name", handling = "missing") {
      values <- list(vendor_format = if (omic == "transcriptomics") "trx_counts" else "msdial", assay1_name = "A",
        annotation_col = annotation, sanitize_names = FALSE, is_pattern = "", exclude_norm = TRUE,
        negative_handling = handling, sample_cols_pattern = "")
      values[[if (omic == "metabolomics") "metabolite_id_col" else "lipid_id_col"]] <-
        if (omic == "transcriptomics") "GeneID" else "Alignment ID"
      do.call(session$setInputs, values)
    }
    mapping <- function() {
      path <- file.path(dir, "source", "column_mapping.json")
      if (file.exists(path)) jsonlite::read_json(path, simplifyVector = TRUE)
    }
    text <- function(name) paste(as.character(output[[name]]$html %||% output[[name]]), collapse = " ")
    code(session, choose, columns, mapping, text)
  })
}

test_that("Left-out number columns can be ticked and are then imported, in every omic", {
  skip_if_not(workflowOwnerCapable())
  for (omic in c("lipidomics", "metabolomics")) {
    x <- audit_table()
    x$Reference_1 <- x$KO_1
    path <- audit_write(x, "reference.tsv")
    audit_server(omic, function(session, choose, columns, mapping, text) {
      columns()
      choose(path)
      expect_match(text("sample_columns_display"), "Number columns left out because of their names", fixed = TRUE)
      session$setInputs(extra_tick = "Reference_1", process_import = 1L)
      expect_identical(mapping()$sample_columns, c(audit_samples, "Reference_1"), info = omic)
    })
  }
  counts <- audit_table("GeneID", whole = TRUE)
  counts$Start <- counts$KO_1
  path <- audit_write(counts, "start.tsv")
  audit_server("transcriptomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    session$setInputs(extra_tick = "Start", process_import = 1L)
    expect_identical(mapping()$sample_columns, c(audit_samples, "Start"))
  })
})

test_that("B1: nothing is imported when the boxes and the columns to import differ, or the file changed on disk", {
  skip_if_not(workflowOwnerCapable())
  path <- audit_write(audit_table(), "one.tsv")
  audit_server("metabolomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    # The boxes still show KO_1 unticked, as a page that was not redrawn would.
    session$setInputs(sample_tick = audit_samples[-1])
    choose(path)
    session$setInputs(process_import = 1L)
    expect_null(mapping())
    session$setInputs(sample_tick = audit_samples)
    other <- audit_table()
    other$KO_2 <- "7"
    utils::write.table(other, path, sep = "\t", row.names = FALSE, quote = FALSE)
    session$setInputs(process_import = 2L)
    expect_null(mapping())
    session$setInputs(process_import = 3L)
    expect_identical(mapping()$sample_columns, audit_samples)
  })
})

test_that("B3: (None) for the gene names is a choice the page receives", {
  skip_if_not(workflowOwnerCapable())
  counts <- audit_table("GeneID", whole = TRUE)
  counts$Name <- NULL
  path <- audit_write(counts, "counts.tsv")
  expect_identical(omicImportNameChoices(list(choices = c("(None)" = "", "GeneID"), selected = ""))$selected, "(none)")
  audit_server("transcriptomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    session$setInputs(annotation_col = "(none)")
    expect_match(text("validation_summary"), "No gene-name column is chosen", fixed = TRUE)
    session$setInputs(process_import = 1L)
    expect_identical(mapping()$sample_columns, audit_samples)
  })
})

test_that("B4: gene identifiers, positions and row numbers are not samples", {
  x <- audit_table("GeneID", whole = TRUE)
  x$EntrezID <- 7000L + seq_len(8)
  x$Start <- 100L * seq_len(8)
  x <- cbind(n = seq_len(8), x)
  path <- audit_write(x, "ids.tsv")
  expect_identical(previewTrxCountsImport(path)$import_result$sample_columns, audit_samples)
  lines <- readLines(path)
  lines[[1]] <- sub("^n\t", "\t", lines[[1]])
  writeLines(lines, path)
  preview <- previewTrxCountsImport(path)
  expect_identical(preview$import_result$sample_columns, audit_samples)
  expect_identical(preview$updates$id$selected, "GeneID")
})

test_that("M2: counts separated by spaces or |, with an empty first line, or all decimal commas, are read", {
  counts <- audit_table("GeneID", whole = TRUE)
  counts$Name <- paste0("g", seq_len(8))
  base <- readLines(audit_write(counts, "c.tsv"))
  dir <- tempfile()
  dir.create(dir)
  cases <- list(space = gsub("\t", " ", base), pipe = gsub("\t", "|", base), empty_first = c("", base))
  for (case in names(cases)) {
    path <- file.path(dir, paste0(case, ".txt"))
    writeLines(cases[[case]], path)
    preview <- previewTrxCountsImport(path)
    expect_identical(preview$import_result$sample_columns, audit_samples, info = case)
    expect_identical(preview$assay_data$KO_1, as.numeric(counts$KO_1), info = case)
  }
  all_commas <- counts
  for (s in audit_samples) all_commas[[s]] <- paste0(counts[[s]], ",0")
  path <- audit_write(all_commas, "all.txt")
  expect_identical(previewTrxCountsImport(path)$assay_data$KO_1, as.numeric(counts$KO_1))
})

test_that("M3: group columns shown by their headings and other writers' names are not samples", {
  msdial <- c("Alignment ID", "Average Rt(min)", "Average Mz", audit_samples, "KO", "WT", "KO", "WT")
  expect_identical(msdial[!omicsNonSampleColumns(make.unique(msdial, sep = "..."), "msdial")], audit_samples)
  xcms <- c("name", "mzmed", "npeaks", "KO", "WT", "peakidx", audit_samples)
  expect_identical(xcms[!omicsNonSampleColumns(xcms, "msdial")], audit_samples)
  other <- c("m.z", "Retention.Time", "row m/z", "Similarity", "Mean", "KO_1")
  expect_identical(other[!omicsNonSampleColumns(other, "msdial")], "KO_1")
  expect_identical(omicsStatisticColumns(list(c("", "\"Average\"", "\"Stdev\"", "1")), 4L), c(FALSE, TRUE, TRUE, FALSE))
  # By name: the card's arguments differ before and after the merge with the proteomics import lane.
  arguments <- list(detected_format = "xcms", format_confidence = 0.9, sample_columns = "KO_1",
    labels = omicGuiConfig("metabolomics")$import$format_labels)
  status <- paste(as.character(do.call(omicImportFormatStatus,
    arguments[intersect(names(arguments), names(formals(omicImportFormatStatus)))])), collapse = "")
  expect_match(status, "alert-warning", fixed = TRUE)
  expect_match(status, "has no reader of its own", fixed = TRUE)
})

test_that("M4: the card is red whenever Process would refuse, without internal codes", {
  skip_if_not(workflowOwnerCapable())
  counts <- audit_table("GeneID", whole = TRUE)
  counts$KO_1[[2]] <- "2.5"
  path <- audit_write(counts, "fraction.tsv")
  audit_server("transcriptomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    card <- text("validation_summary")
    expect_match(card, "Validation Failed", fixed = TRUE)
    expect_match(card, "non-whole", fixed = TRUE)
    expect_match(card, "Salmon, RSEM or kallisto", fixed = TRUE)
    expect_no_match(card, "trx_counts")
  })
  x <- audit_table(whole = TRUE)
  x$KO_1[[2]] <- "-5"
  path <- audit_write(x, "negative.tsv")
  for (omic in c("lipidomics", "metabolomics")) {
    audit_server(omic, function(session, choose, columns, mapping, text) {
      columns(handling = "refuse")
      choose(path)
      expect_match(text("validation_summary"), "Validation Failed", fixed = TRUE, info = omic)
      expect_match(text("validation_summary"), "negative value", fixed = TRUE, info = omic)
    })
  }
})

# Re-audit (N1-N6, thousands marks): made-up data only.

audit_lines <- function(..., dir = tempfile(), name = "table.tsv") {
  dir.create(dir, showWarnings = FALSE)
  path <- file.path(dir, name)
  writeLines(c(...), path)
  path
}

audit_notes <- function(preview) {
  omicImportNumberNoteLines(preview$import_result$number_notes, preview$import_result$sample_columns)
}

audit_position <- function(position = TRUE) {
  x <- data.frame(id = c("F1", "F2", "F3", "F4"), Name = paste("Compound", 1:4), KO_1 = c("1,234", "567", "890", "1,001"),
    KO_2 = c("656122", "90254", "173894", "275782"))
  names(x)[1] <- "Alignment ID"
  if (position) x$Position <- c("9,12", "9", "11", "9,12")
  x
}

test_that("N1: another column's decimal comma does not silently settle a column that could be thousands", {
  comma <- paste("Numbers are read with a decimal comma: 1,234 in column KO_1 is read as 1.234.",
    "Check that this is right.")
  for (omic in c("lipidomics", "metabolomics")) {
    preview <- audit_preview(omic, audit_write(audit_position(), "posn.txt"))
    expect_identical(preview$assay_data$KO_1[[1]], 1.234)
    expect_identical(audit_notes(preview), comma, info = omic)
  }
  # A column the app knows is not a sample settles nothing.
  known <- audit_position(FALSE)
  known[["Average Mz"]] <- c("255,23", "300,11", "412,5", "500,25")
  expect_error(audit_preview("metabolomics", audit_write(known, "known.txt")), "Column 'KO_1' holds \"1,234\"",
    fixed = TRUE)
  # An ordinary table with decimal commas asks nothing.
  plain <- audit_table(decimal = ",")
  plain$KO_2[1:2] <- c("0,123", "12,345")
  expect_identical(audit_notes(audit_preview("metabolomics", audit_write(plain, "plain.txt"))), character())
})

test_that("N1: points that could be thousands are named, and ordinary points are not", {
  x <- audit_table(n = 4L, whole = TRUE)
  x$KO_1 <- c("1.100", "567", "890", "25.000")
  line <- "Numbers are read with a decimal point: 1.100 in column KO_1 is read as 1.1. Check that this is right."
  for (case in list(list("t.tsv", "\t"), list("c.csv", ","))) {
    preview <- audit_preview("metabolomics", audit_write(x, case[[1]], case[[2]]))
    expect_identical(audit_notes(preview), line)
  }
  whole <- x
  whole$KO_1 <- c("1.000", "567", "890", "25.000")
  expect_identical(audit_notes(audit_preview("metabolomics", audit_write(whole, "w.tsv"))),
    sub("1.100 in column KO_1 is read as 1.1", "1.000 in column KO_1 is read as 1", line, fixed = TRUE))
  for (values in list(c("0.123", "0.456", "0.789", "0.250"), sprintf("%.1f", 174028.5 + 1:4),
      c("1.100", "567", "890", "2.5"))) {
    x$KO_1 <- values
    expect_identical(audit_notes(audit_preview("metabolomics", audit_write(x, "o.tsv"))), character())
  }
})

test_that("N2: gene identifiers that run 1 to n stay the gene ID, and only named row numbers give way", {
  id <- function(...) {
    x <- data.frame(..., KO_1 = c(6, 9, 4, 1), check.names = FALSE)
    previewTrxCountsImport(audit_write(x, "g.tsv"))
  }
  for (name in c("gene_id", "geneid", "entrez", "EntrezID", "Gene")) {
    x <- stats::setNames(data.frame(1:4, c(5, 8, 4, 1)), c(name, "S1"))
    preview <- id(x)
    expect_identical(preview$updates$id$selected, name)
    expect_identical(preview$import_result$sample_columns, c("S1", "KO_1"), info = name)
  }
  expect_identical(id(row = 1:4, symbol = c("a", "b", "c", "d"))$updates$id$selected, "symbol")
  expect_identical(id(index = 1:4, S1 = c(5, 8, 4, 1))$updates$id$selected, "index")
  expect_identical(id(index = 1:4, gene_id = c(70, 71, 72, 73))$updates$id$selected, "gene_id")
})

test_that("N3: an identifier column of lists never refuses a table with decimal points", {
  x <- audit_table()
  x$PubChem <- rep("5793,64689", 8)
  preview <- audit_preview("metabolomics", audit_write(x, "cid.txt"))
  expect_identical(preview$assay_data$PubChem[[1]], "5793,64689")
  expect_false("PubChem" %in% preview$import_result$sample_columns)
  names(x)[ncol(x)] <- "Codes"
  x$Codes <- rep("12,5", 8)
  expect_error(audit_preview("metabolomics", audit_write(x, "codes.txt")),
    "If column 'KO_1' or column 'Codes' is not a sample, remove it from the file.", fixed = TRUE)
})

test_that("N4: a count table with semicolons and points between thousands is refused", {
  path <- audit_lines("GeneID;S1;S2", "A;1.000;25.000", "B;2.000;3.500", name = "counts.csv")
  expect_error(previewTrxCountsImport(path), "Column 'S1' holds \"1.000\"", fixed = TRUE)
})

test_that("N5: left-out columns are checked before they can be ticked", {
  head <- "Alignment ID;Name;Reference_1;KO_1;KO_2"
  thousands <- audit_preview("metabolomics", audit_lines(head, "F1;a;1.100;5;6", "F2;b;2.200;7;8", name = "t.csv"))
  expect_identical(thousands$assay_data$Reference_1, c("1.100", "2.200"))
  commas <- audit_preview("metabolomics", audit_lines(head, "F1;a;12,5;5;6", "F2;b;3,25;7;8", name = "c.csv"))
  expect_identical(commas$assay_data$Reference_1, c(12.5, 3.25))
  expect_identical(commas$assay_data$KO_1, c(5, 7))
  both <- audit_preview("metabolomics", audit_lines(head, "F1;a;12,5;5,5;6", "F2;b;3,25;7;8", name = "b.csv"))
  expect_identical(both$assay_data$Reference_1, c(12.5, 3.25))
})

test_that("N6: numbers with a space or an apostrophe between thousands are named, not dropped without a word", {
  for (mark in c(" ", "\u00a0", "'")) {
    x <- audit_table(whole = TRUE)
    x$KO_1 <- paste0(1:8, mark, "234")
    preview <- audit_preview("metabolomics", audit_write(x, "s.tsv", quote = TRUE))
    expect_false("KO_1" %in% preview$import_result$sample_columns)
    expect_identical(audit_notes(preview), paste0("These columns were not read as numbers, because a space or an ",
      "apostrophe separates their thousands, for example \"1", mark, "234\": KO_1. Save the table without ",
      "thousands separators, then choose it again."))
  }
})

test_that("Thousands commas that nothing contradicts are read, with every 1,234 in the file", {
  x <- audit_table(n = 3L, whole = TRUE)
  x$KO_1 <- c("1,234,567", "2", "3")
  x$KO_2 <- c("1,234", "5", "6")
  x$WT_1 <- c("1,234.5", "0.5", "7")
  x$PubChem <- c("5793,64689", "1,23", "4")
  for (case in list(list("t.tsv", "\t", FALSE), list("c.csv", ",", TRUE), list("s.csv", ";", FALSE))) {
    preview <- audit_preview("metabolomics", audit_write(x, case[[1]], case[[2]], case[[3]]))
    expect_identical(preview$assay_data$KO_1, c(1234567, 2, 3), info = case[[1]])
    expect_identical(preview$assay_data$KO_2, c(1234, 5, 6))
    expect_identical(preview$assay_data$WT_1, c(1234.5, 0.5, 7))
    expect_identical(preview$assay_data$PubChem, x$PubChem)
    expect_identical(audit_notes(preview), paste("Commas are read as thousands marks: 1,234,567 in column KO_1 is read",
      "as 1234567. Check that this is right. The same applies to: KO_2, WT_1."))
  }
  counts <- previewTrxCountsImport(audit_lines("GeneID\tS1", "A\t1,234,567", "B\t1,234", name = "n.tsv"))
  expect_identical(counts$assay_data$S1, c(1234567, 1234))
  x$Position <- c("9,12", "9", "11")
  expect_error(audit_preview("metabolomics", audit_write(x, "bad.tsv")),
    "Column 'Position' holds \"9,12\" and column 'WT_1' holds \"1,234.5\"", fixed = TRUE)
})

test_that("A deleted file and an empty set of ticks are each said plainly at Process", {
  skip_if_not(workflowOwnerCapable())
  path <- audit_write(audit_table(), "gone.tsv")
  shown <- new.env()
  shown$text <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) {
    shown$text <- c(shown$text, paste(as.character(ui), collapse = " "))
    "id"
  }, .package = "shiny")
  audit_server("metabolomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    session$setInputs(sample_tick = character())
    expect_match(text("validation_summary"), "No sample column is ticked. Tick at least one sample column.",
      fixed = TRUE)
    session$setInputs(process_import = 1L)
    expect_true(any(grepl("No sample column is ticked. Tick at least one sample column.", shown$text, fixed = TRUE)))
    session$setInputs(sample_tick = audit_samples)
    unlink(path)
    session$setInputs(process_import = 2L)
    expect_true(any(grepl("is no longer on disk, so nothing was imported: gone.tsv", shown$text, fixed = TRUE)))
    expect_false(any(grepl("It has been read again", shown$text, fixed = TRUE)))
    expect_identical(trimws(text("read_error")), "")
    expect_null(mapping())
  })
})

test_that("N1: the page shows the line to check for the first and for the second file", {
  skip_if_not(workflowOwnerCapable())
  first <- audit_write(audit_position(), "posn.txt")
  second <- audit_write(audit_position(), "pair.txt")
  audit_server("metabolomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(first)
    line <- "Numbers are read with a decimal comma: 1,234 in column KO_1 is read as 1.234. Check that this is right."
    expect_match(text("validation_summary"), line, fixed = TRUE)
    session$setInputs(assay2_file_std = data.frame(name = "pair.txt", size = file.size(second), type = "text/plain",
      datapath = second), assay2_name = "B")
    expect_match(text("validation_summary"), paste0("pair.txt: ", line), fixed = TRUE)
  })
})

test_that("N2: a second gene-ID column of numbers is kept as the names when there is no column of names", {
  x <- audit_table("GeneID", whole = TRUE)
  x$Name <- 7000L + seq_len(8)
  names(x)[2] <- "EntrezID"
  preview <- previewTrxCountsImport(audit_write(x, "entrez.tsv"))
  expect_identical(preview$updates$annotation$selected, "EntrezID")
  expect_identical(preview$import_result$sample_columns, audit_samples)
})

# Third audit (F1 to F5): made-up data only.

test_that("F1: a list column never decides silently how the samples' commas are read", {
  path <- audit_lines("Alignment ID\tName\tFragments\tKO_1\tKO_2", "F1\ta\t184,104,125\t18,234\t17,120",
    "F2\tb\t184,104,130\t19,101\t20,300", name = "frag.txt")
  preview <- audit_preview("metabolomics", path)
  expect_identical(audit_notes(preview), paste("Commas are read as thousands marks: 184,104,125 in column Fragments",
    "is read as 184104125. Check that this is right. The same applies to: KO_1, KO_2."))
  marks <- preview$import_result$number_marks
  expect_identical(omicImportMarkRefusal(marks, c("Fragments", "KO_1", "KO_2")), character())
  expect_identical(omicImportMarkRefusal(marks, c("KO_1", "KO_2")), paste("Column 'KO_1' holds \"18,234\": it is not",
    "clear whether its mark is a decimal mark or separates thousands, because only columns that are not ticked as",
    "samples ('Fragments') showed which. Save the table with a point as the decimal mark and no thousands separators,",
    "then choose it again."))
  # The semicolon rule holds beside thousands commas.
  expect_error(audit_preview("metabolomics", audit_lines("Alignment ID;Name;Fragments;KO_1", "F1;a;184,104,125;1.100",
    "F2;b;184,104,130;25.000", name = "s.csv")), "Column 'KO_1' holds \"1.100\"", fixed = TRUE)
})

test_that("F1 on the page: without the list column ticked the table is not imported", {
  skip_if_not(workflowOwnerCapable())
  path <- audit_lines("Alignment ID\tName\tFragments\tKO_1\tKO_2", "F1\ta\t184,104,125\t18,234\t17,120",
    "F2\tb\t184,104,130\t19,101\t20,300", name = "frag.txt")
  audit_server("metabolomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    session$setInputs(sample_tick = c("KO_1", "KO_2"))
    expect_match(text("validation_summary"), "only columns that are not ticked as samples", fixed = TRUE)
    expect_match(text("validation_summary"), "alert-danger", fixed = TRUE)
    expect_no_match(text("validation_summary"), "Check that this is right", fixed = TRUE)
    session$setInputs(process_import = 1L)
    expect_null(mapping())
  })
})

# Whole numbers with a point between thousands, beside an ordinary point number.
audit_points <- function(sep) {
  x <- data.frame(`Alignment ID` = c("F1", "F2", "F3"), Name = c("a", "b", "c"), Version = c("1.5", "1.5", "2.0"),
    KO_1 = c("18.234", "19.101", "712"), KO_2 = c("17.120", "20.300", "21.001"), check.names = FALSE)
  audit_write(x, if (sep == ";") "points.csv" else "points.txt", sep)
}
audit_points_line <- paste("Numbers are read with a decimal point: 18.234 in column KO_1 is read as 18.234. Check that",
  "this is right. The same applies to: KO_2.")

test_that("G1: an ordinary point number elsewhere does not take the warning off the other columns", {
  for (sep in c("\t", ",", ";")) {
    notes <- audit_notes(audit_preview("metabolomics", audit_points(sep)))
    expect_true(audit_points_line %in% notes, info = sep)
  }
})

test_that("G1 on the page: the warning with Version ticked and unticked", {
  skip_if_not(workflowOwnerCapable())
  for (sep in c("\t", ";")) {
    path <- audit_points(sep)
    audit_server("metabolomics", function(session, choose, columns, mapping, text) {
      columns()
      choose(path)
      session$setInputs(sample_tick = c("Version", "KO_1", "KO_2"))
      expect_match(text("validation_summary"), audit_points_line, fixed = TRUE)
      expect_match(text("validation_summary"), "alert-success", fixed = TRUE)
      session$setInputs(sample_tick = c("KO_1", "KO_2"))
      if (sep == ";") {
        # Only the unticked column showed what the point means: stopped, and nothing is said to be read.
        expect_match(text("validation_summary"), "only columns that are not ticked as samples", fixed = TRUE)
        expect_no_match(text("validation_summary"), "Check that this is right", fixed = TRUE)
      } else {
        expect_match(text("validation_summary"), audit_points_line, fixed = TRUE)
        expect_match(text("validation_summary"), "alert-success", fixed = TRUE)
      }
    })
  }
})

# A table whose samples hold points between thousands, beside one other column.
audit_beside <- function(name, neighbour, ko_1, sep = "\t") {
  x <- data.frame(`Alignment ID` = c("F1", "F2", "F3"), Name = c("a", "b", "c"), check.names = FALSE)
  x[[name]] <- neighbour
  x$KO_1 <- ko_1
  x$KO_2 <- c("5", "6", "7")
  audit_write(x, if (sep == ";") "beside.csv" else "beside.txt", sep)
}

test_that("G1: no other column takes the warning off a column", {
  neighbours <- list(VIP = c("0.87", "0.5", "1.2"), ExactMass = c("180.0634", "1200.5", "99.1"),
    `m/z` = c("1200.5", "300.1", "87.05"), Version = c("0.9", "0.9", "1.0"), Height_x = c("15000.5", "2.5", "3"))
  # Decimals of its own, and whole numbers once read (25.000 and 3.000).
  for (values in list(c("18.234", "19.101", "712"), c("25.000", "3.000", "14.000"))) {
    for (name in names(neighbours)) {
      for (sep in c("\t", ",")) {
        preview <- audit_preview("metabolomics", audit_beside(name, neighbours[[name]], values, sep))
        notes <- preview$import_result$number_notes
        expect_true("KO_1" %in% notes$column, info = paste(name, values[[1L]], sep))
      }
    }
  }
})

test_that("G1: only the columns that could hold thousands are read a second time", {
  path <- audit_beside("VIP", c("0.87", "0.5", "1.2"), c("18.234", "19.101", "712"))
  layout <- omicsImportTextLayout(path)
  data <- as.data.frame(vroom::vroom(path, delim = "\t", show_col_types = FALSE))
  read <- list()
  testthat::local_mocked_bindings(vroom = function(file, ..., col_types = NULL) {
    read[[length(read) + 1L]] <<- col_types
    utils::read.delim(file, colClasses = "character", check.names = FALSE)[strsplit(col_types, "")[[1L]] == "c"]
  }, .package = "vroom")
  notes <- omicsImportPointNotes(data, path, "\t", layout)
  # VIP holds 0.87 and Alignment ID and Name are text already: KO_1 and KO_2 alone are read.
  expect_identical(read, list("---cc"))
  expect_identical(notes$column, "KO_1")
})

# A table whose left-out columns hold numbers that could be thousands.
audit_hand <- function() {
  x <- data.frame(`Alignment ID` = c("F1", "F2"), Name = c("a", "b"), RT = c("25.000", "3.000"),
    KO_1 = c("5", "7"), check.names = FALSE)
  audit_write(x, "hand.txt")
}
audit_pattern <- function() {
  x <- data.frame(`Alignment ID` = c("F1", "F2"), Name = c("a", "b"), Reference_1 = c("1.100", "2.200"),
    KO_1 = c("5,25", "7,5"), check.names = FALSE)
  audit_write(x, "pattern.txt")
}
audit_hand_line <- "Numbers are read with a decimal point: 25.000 in column RT is read as 25. Check that this is right."
audit_pattern_line <- paste("Numbers are read with a decimal point: 1.100 in column Reference_1 is read as 1.1. Check",
  "that this is right.")

test_that("N1: a left-out mass, score or time column that is ticked by hand is named", {
  result <- audit_preview("metabolomics", audit_hand())$import_result
  expect_identical(result$sample_columns, "KO_1")
  expect_identical(omicImportNumberNoteLines(result$number_notes, c("RT", "KO_1")), audit_hand_line)
  expect_identical(omicImportNumberNoteLines(result$number_notes, "KO_1"), character())
  # The same when the cells were looked through because of a comma elsewhere.
  path <- audit_lines("Alignment ID\tName\tScore\tKO_1", "F1\ta, b\t1.100\t5,5", "F2\tc\t2.200\t7", name = "s.txt")
  notes <- audit_preview("metabolomics", path)$import_result$number_notes
  expect_true("Score" %in% notes$column[notes$kind == "point"])
})

test_that("N2: beside decimal commas, a left-out column with points that a pattern picks is named", {
  preview <- audit_preview("metabolomics", audit_pattern())
  picked <- resolveOmicsImportSampleColumns(preview$assay_data, "custom", "Ref|KO", preview$import_result)
  expect_identical(picked, c("Reference_1", "KO_1"))
  expect_identical(omicImportNumberNoteLines(preview$import_result$number_notes, picked), audit_pattern_line)
  expect_identical(omicImportNumberNoteLines(preview$import_result$number_notes, "KO_1"), character())
})

# Made-up tables with known values: every way of writing a sample beside every kind of other column. A sample whose
# values differ from what is read must be refused, stopped or named.
audit_property <- function(tables) {
  set.seed(20261226)
  import <- omicGuiConfig("metabolomics")$import
  samples <- c("KO_1", "KO_2", "WT_1")
  rows <- 4L
  pick <- function(x) sample(x, rows, replace = TRUE)
  neighbours <- list(VIP = function() sprintf("%.2f", stats::runif(rows, 0.05, 0.99)),
    ExactMass = function() pick(c("180.0634", "1200.5", "99.1234", "455.29")),
    `m/z` = function() pick(c("1200.5", "300.125", "87.05")), RT = function() sprintf("%.3f", stats::runif(rows, 0.5, 30)),
    Version = function() pick(c("0.9", "0.8")), Release = function() pick(c("1.5", "2.0")),
    charge = function() pick(c("1", "2", "3")), Count = function() pick(as.character(0:12)),
    Fragments = function() pick(c("184,104,125", "99,100,101")), Position = function() pick(c("9,12", "11", "7")))
  writing <- function() {
    kind <- sample(c("thousands", "zero endings", "decimals", "whole", "comma decimals"), 1,
      prob = c(0.23, 0.23, 0.22, 0.22, 0.1))
    digits <- if (kind == "decimals") sample(0:4, 1) else if (kind == "comma decimals") sample(1:2, 1) else 0L
    top <- sample(c(30, 999, 9999, 30000, 2e6), 1)
    if (kind == "thousands") {
      truth <- round(stats::runif(rows, 1, top))
    } else if (kind == "zero endings") {
      truth <- 1000 * round(stats::runif(rows, 1, sample(c(30, 999, 2000), 1)))
    } else {
      truth <- round(stats::runif(rows, 1, top), digits)
    }
    written <- if (kind %in% c("thousands", "zero endings")) {
      formatC(truth, format = "f", digits = 0, big.mark = ".", decimal.mark = ",")
    } else {
      formatC(truth, format = "f", digits = digits, decimal.mark = if (kind == "comma decimals") "," else ".")
    }
    list(truth = truth, written = written)
  }
  silent <- character()
  right <- lined <- refused <- 0L
  dir <- tempfile()
  for (i in seq_len(tables)) {
    x <- data.frame(id = sprintf("F%d", seq_len(rows)), Name = letters[seq_len(rows)])
    names(x)[1] <- "Alignment ID"
    for (name in sample(names(neighbours), sample(0:3, 1))) x[[name]] <- neighbours[[name]]()
    truth <- list()
    # Columns the app leaves out by their names, which the user can tick or pick with a name pattern.
    left_out <- setdiff(c("RT", "Score", "mz", "Reference_1"), names(x))
    left_out <- left_out[stats::runif(length(left_out)) < 0.3]
    for (s in c(samples, left_out)) {
      one <- writing()
      truth[[s]] <- one$truth
      x[[s]] <- one$written
    }
    sep <- sample(c("\t", ",", ";"), 1)
    # A cell that holds the separator needs quotes.
    path <- audit_write(x, "p.txt", sep, sep == "," && any(grepl(",", unlist(x), fixed = TRUE)), dir)
    preview <- tryCatch(suppressWarnings(import$preview(path, import = import, format = "msdial")),
      omics_import_unreadable = function(e) NULL)
    if (is.null(preview)) {
      refused <- refused + 1L
      next
    }
    result <- preview$import_result
    data <- preview$assay_data
    # What is ticked at first, and a choice of the user's among the columns that can be ticked.
    offered <- union(result$sample_columns, names(data)[vapply(data, is.numeric, logical(1))])
    chosen <- offered[stats::runif(length(offered)) < 0.6]
    picked <- resolveOmicsImportSampleColumns(data, "custom", "KO|WT|Ref|RT|Score|mz", result)
    differs <- Filter(function(s) {
      read <- suppressWarnings(as.numeric(data[[s]]))
      # A left-out column kept as text that holds no number is refused at Process, not read wrongly.
      !isTRUE(all.equal(read, truth[[s]])) && (s %in% samples || !all(is.na(read)))
    }, c(samples, left_out))
    by_hand <- union(result$sample_columns, intersect(left_out, offered))
    for (ticked in list(result$sample_columns, chosen, by_hand, picked)) {
      stopped <- length(omicImportMarkRefusal(result$number_marks, ticked)) > 0L
      named <- c(result$number_notes$column[result$number_notes$column %in% ticked],
        result$text_sample_columns$column)
      unsaid <- setdiff(intersect(differs, ticked), named)
      if (length(unsaid) && !stopped) silent <- c(silent, sprintf("table %d: %s", i, paste(unsaid, collapse = " ")))
    }
    if (!length(intersect(differs, samples))) {
      right <- right + 1L
      if (any(samples %in% result$number_notes$column)) lined <- lined + 1L
    }
  }
  list(silent = silent, tables = tables, refused = refused, right = right, lined = lined)
}

test_that("G1: whatever stands beside a sample, a column read wrongly is refused, stopped or named", {
  found <- audit_property(as.integer(Sys.getenv("MULTISCHOLAR_PROPERTY_TABLES", "600")))
  expect_identical(found$silent, character())
  expect_gt(found$right, 0L)
})

test_that("F1: random tables with known values are never read wrongly without a message", {
  set.seed(20261225)
  import <- omicGuiConfig("metabolomics")$import
  samples <- c("KO_1", "KO_2", "WT_1")
  lists <- list(Fragments = c("184,104,125", "184,104,130", "184,125,300", "99,100,101"),
    Position = c("9,12", "9", "11", "7"), Version = c("1.5", "1.5", "2.0", "1.5"), Codes = c("5,7", "6", "8", "9"))
  silent <- character()
  dir <- tempfile()
  for (i in seq_len(600)) {
    mark <- sample(c(".", ",", "points"), 1)
    # "points": a point between thousands, and a comma for the decimals where there are any.
    points <- mark == "points"
    if (points) mark <- ","
    grouped <- points || (mark == "." && stats::runif(1) < 0.5)
    sep <- sample(c("\t", ",", ";"), 1)
    digits <- sample(0:3, 1)
    if (points && stats::runif(1) < 0.75) digits <- 0L
    top <- sample(c(999, 9999, 30000, 2e6, 30), 1)
    truth <- lapply(stats::setNames(samples, samples), function(s) round(stats::runif(4, 1, top), digits))
    x <- data.frame(id = sprintf("F%d", 1:4), Name = c("a", "b", "c", "d"))
    names(x)[1] <- "Alignment ID"
    for (name in names(lists)) if (stats::runif(1) < 0.25) x[[name]] <- lists[[name]]
    for (s in samples) {
      written <- formatC(truth[[s]], format = "f", digits = digits, decimal.mark = mark,
        big.mark = if (points) "." else if (grouped) "," else "")
      x[[s]] <- written
    }
    path <- audit_write(x, "r.txt", sep, sep == ",", dir)
    preview <- tryCatch(suppressWarnings(import$preview(path, import = import, format = "msdial")),
      omics_import_unreadable = function(e) NULL)
    if (is.null(preview)) next
    said <- c(audit_notes(preview), preview$import_result$text_sample_columns$column)
    read <- preview$import_result$sample_columns
    right <- vapply(samples, function(s) isTRUE(all.equal(preview$assay_data[[s]], truth[[s]])), logical(1))
    wrong <- c(samples[!right], setdiff(read, samples))
    unsaid <- wrong[!vapply(wrong, function(s) any(grepl(s, said, fixed = TRUE)), logical(1))]
    # A list or version column that is read as it is written is ticked as before and is not a misreading.
    unsaid <- unsaid[!vapply(unsaid, function(s) !s %in% samples && all(as.character(preview$assay_data[[s]]) ==
      x[[s]] | suppressWarnings(as.numeric(sub(",", ".", x[[s]], fixed = TRUE))) == preview$assay_data[[s]]),
      logical(1))]
    if (length(unsaid)) silent <- c(silent, sprintf("table %d: %s", i, paste(unsaid, collapse = " ")))
  }
  expect_identical(silent, character())
})

test_that("A comma that could be thousands beside a decimal point is refused for a true reason", {
  expect_error(audit_preview("metabolomics", audit_lines("Alignment ID\tName\tKO_1\tKO_2", "F1\ta\t100.5\t1,234",
    "F2\tb\t2.5\t7", name = "t.txt")), paste("a point is used as the decimal mark, and it is not clear whether the",
    "comma is a second decimal mark or separates thousands"), fixed = TRUE)
})

test_that("F2: ticks sent by an earlier drawing of the boxes are not heard", {
  skip_if_not(workflowOwnerCapable())
  usual <- audit_write(audit_table(), "usual.tsv")
  audit_server("metabolomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(usual)
    invisible(text("sample_columns_display"))
    session$setInputs(tick_drawing = "an earlier drawing", sample_tick = audit_samples[-1])
    session$setInputs(process_import = 1L)
    expect_identical(mapping()$sample_columns, audit_samples)
  })
})

test_that("F3: a first column that numbers the rows beside a gene-ID column is listed, not ticked", {
  for (name in c("X", "No", "n")) {
    x <- stats::setNames(data.frame(1:4, c("E1", "E2", "E3", "E4"), c(5, 8, 4, 1)), c(name, "GeneID", "KO_1"))
    preview <- previewTrxCountsImport(audit_write(x, "x.tsv"))
    expect_identical(preview$import_result$sample_columns, "KO_1", info = name)
  }
  x <- stats::setNames(data.frame(c("E1", "E2", "E3", "E4"), 1:4, c(5, 8, 4, 1)), c("GeneID", "n", "KO_1"))
  expect_identical(previewTrxCountsImport(audit_write(x, "y.tsv"))$import_result$sample_columns, c("n", "KO_1"))
})

test_that("F3 on the page: the numbering column is named and can be ticked", {
  skip_if_not(workflowOwnerCapable())
  x <- cbind(n = 1:8, audit_table("GeneID", whole = TRUE))
  path <- audit_write(x, "n.tsv")
  audit_server("transcriptomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    expect_match(text("validation_summary"), "Column n only numbers the rows, so it is not ticked as a sample.",
      fixed = TRUE)
    expect_match(text("sample_columns_display"), "value=\"n\"", fixed = TRUE)
    session$setInputs(extra_tick = "n")
    session$setInputs(process_import = 1L)
    expect_identical(mapping()$sample_columns, c("n", audit_samples))
  })
})

test_that("F4: a left-out column kept as text is named with the reason", {
  preview <- audit_preview("metabolomics", audit_lines("Alignment ID;Name;Reference_1;KO_1", "F1;a;1.100;5",
    "F2;b;2.200;7", name = "r.csv"))
  expect_identical(audit_notes(preview), paste("These columns cannot be ticked as samples, because in a file separated",
    "by semicolons it is not clear whether the point in \"1.100\" is a decimal mark or separates thousands:",
    "Reference_1. If one is a sample, save the table with a point as the decimal mark and no thousands separators,",
    "then choose it again."))
})

test_that("F5: the page says that it is reading the file, and takes the line away again", {
  skip_if_not(workflowOwnerCapable())
  path <- audit_write(audit_table(), "one.tsv")
  shown <- new.env()
  shown$code <- character()
  testthat::local_mocked_bindings(runjs = function(code) shown$code <- c(shown$code, code), .package = "shinyjs")
  audit_server("metabolomics", function(session, choose, columns, mapping, text) {
    columns()
    choose(path)
    reading <- grep("omics-reading", shown$code, value = TRUE, fixed = TRUE)
    expect_length(reading, 2L)
    expect_match(reading[[1L]], "Reading the file ...", fixed = TRUE)
    expect_match(reading[[2L]], "remove()", fixed = TRUE)
  })
})
