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
  expect_match(bad("KO_3", 2, "1,234,567"), "holds \"1,234,567\"", fixed = TRUE)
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
