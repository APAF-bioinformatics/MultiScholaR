# P-3: the lipidomics, metabolomics and transcriptomics imports read Excel workbooks (.xlsx) and refuse Parquet.
# Made-up data only.

xl3Samples <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")

xl3Table <- function(id = "Alignment ID", counts = FALSE) {
    table <- stats::setNames(data.frame(c("F1", "F2", "F3", "F4"),
        c("PC 34:1", "5'-AMP", "a \"quoted\" name", "Feature, four")), c(id, "Name"))
    for (i in seq_along(xl3Samples)) {
        table[[xl3Samples[[i]]]] <- if (counts) c(10, 2000, 100000, 7) + i else c(100.5, 0.1 + 0.2, 123456.789, NA) * i
    }
    table
}

xl3Tsv <- function(table, path) {
    utils::write.table(table, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
    path
}

xl3Xlsx <- function(sheets, path) {
    book <- openxlsx::createWorkbook()
    for (name in names(sheets)) {
        openxlsx::addWorksheet(book, name)
        if (!is.null(sheets[[name]])) openxlsx::writeData(book, name, sheets[[name]], keepNA = FALSE)
    }
    openxlsx::saveWorkbook(book, path)
    path
}

xl3Dir <- function(env = parent.frame()) withr::local_tempdir(.local_envir = env)

xl3Message <- function(expr) {
    conditionMessage(expect_error(expr, class = "omics_import_unreadable"))
}

xl3Import <- function(omic, path, dir) {
    withr::local_options(multischolar.test_mode = TRUE)
    dir.create(dir)
    workflow <- shiny::reactiveValues(tab_status = list(setup_import = "pending", design_matrix = "disabled"),
        processing_log = list(), data_tbl = NULL)
    seen <- new.env()
    shiny::testServer(mod_omic_import_server, args = list(id = "import", workflow_data = workflow,
        experiment_paths = list(source_dir = dir), config = omicGuiConfig(omic)), {
        trx <- omic == "transcriptomics"
        id <- if (trx) "GeneID" else "Alignment ID"
        values <- list(vendor_format = if (trx) "trx_counts" else "msdial", assay1_name = "LCMS_Pos",
            annotation_col = "Name", sanitize_names = FALSE, is_pattern = "", exclude_norm = TRUE,
            negative_handling = "missing", sample_cols_pattern = "")
        values[[if (omic == "metabolomics") "metabolite_id_col" else "lipid_id_col"]] <- id
        do.call(session$setInputs, values)
        session$setInputs(assay1_file_std = data.frame(name = basename(path), size = file.size(path), type = "",
            datapath = path))
        seen$error <- paste(as.character(output$read_error$html), collapse = " ")
        seen$card <- paste(as.character(output$validation_summary$html), collapse = " ")
        session$setInputs(process_import = 1)
        seen$data <- shiny::isolate(workflow$data_tbl)
        seen$log <- shiny::isolate(workflow$processing_log$setup_import)
    })
    seen$tables <- lapply(stats::setNames(nm = list.files(dir, "^data_cln|column_mapping|manifest")),
        function(file) readLines(file.path(dir, file)))
    seen$sources <- list.files(file.path(dir, "import_sources"))
    seen
}

test_that("P-3: the same table as .tsv and as .xlsx gives the same imported object in all three omics", {
    skip_if_not(workflowOwnerCapable())
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        dir <- xl3Dir()
        trx <- omic == "transcriptomics"
        table <- xl3Table(if (trx) "GeneID" else "Alignment ID", counts = trx)
        text <- xl3Import(omic, xl3Tsv(table, file.path(dir, "table.tsv")), file.path(dir, "from_text"))
        # An empty row and an empty column between the data change nothing.
        cells <- rbind(names(table), as.matrix(format(table, trim = TRUE, digits = 15)))
        spaced <- as.data.frame(table)
        spaced <- rbind(spaced[1:2, ], spaced[NA_integer_, ], spaced[3:4, ])
        spaced <- cbind(spaced[1:2], empty = NA, spaced[-(1:2)])
        names(spaced)[[3L]] <- ""
        book <- xl3Import(omic, xl3Xlsx(list(Data = spaced), file.path(dir, "table.xlsx")), file.path(dir, "from_book"))
        expect_false(is.null(text$data), info = omic)
        expect_identical(book$data, text$data, info = omic)
        expect_identical(book$tables, text$tables, info = omic)
        expect_identical(book$log$n_samples, 6L, info = omic)
        expect_identical(book$sources, "assay1_table.xlsx", info = omic)
        expect_identical(text$sources, "assay1_table.tsv", info = omic)
    }
})

test_that("P-3: the first sheet with data is read, and the card says which", {
    skip_if_not(workflowOwnerCapable())
    dir <- xl3Dir()
    other <- xl3Table()
    other$KO_1 <- other$KO_1 + 1
    path <- xl3Xlsx(list(Empty = NULL, Peaks = xl3Table(), Other = other), file.path(dir, "three.xlsx"))
    seen <- xl3Import("lipidomics", path, file.path(dir, "source"))
    expect_match(seen$card, "three.xlsx: Sheet 'Peaks' was read: the first sheet with data of the 3 sheets")
    expect_identical(seen$data$LCMS_Pos$KO_1, signif(xl3Table()$KO_1, 15))
    one <- xl3Xlsx(list(Peaks = xl3Table()), file.path(dir, "one.xlsx"))
    expect_null(omicsImportSheetNote(one))
})

test_that("P-3: numbers stored as text and decimal commas are read as in a text file", {
    dir <- xl3Dir()
    table <- xl3Table()
    for (sample in xl3Samples) table[[sample]] <- c("1,5", "2,25", "100,125", "7")
    text <- readOmicsImportTable(xl3Tsv(table, file.path(dir, "comma.tsv")))
    book <- readOmicsImportTable(xl3Xlsx(list(A = table), file.path(dir, "comma.xlsx")))
    expect_identical(book$decimal, ",")
    expect_identical(as.data.frame(book$data), as.data.frame(text$data))
    for (sample in xl3Samples) table[[sample]] <- c("1.5", "2.25", "100", "7")
    book <- readOmicsImportTable(xl3Xlsx(list(A = table), file.path(dir, "stored.xlsx")))
    expect_identical(book$data$KO_1, c(1.5, 2.25, 100, 7))
})

test_that("P-3: an MS-DIAL workbook keeps its lines above the column names", {
    dir <- xl3Dir()
    lines <- c("\t\tClass\tKO\tWT", "\t\tFile type\tSample\tSample", "Alignment ID\tName\tx\tKO_1\tWT_1",
        "0\tPC 34:1\t1\t10.5\t11", "1\tPC 36:2\t2\t12\t13.25")
    text <- file.path(dir, "msdial.tsv")
    writeLines(lines, text)
    cells <- as.data.frame(do.call(rbind, lapply(strsplit(lines, "\t"), function(x) x[1:5])))
    book <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(book, "A")
    for (row in seq_len(nrow(cells))) for (column in 1:5) {
        value <- cells[row, column]
        if (is.na(value) || !nzchar(value)) next
        number <- suppressWarnings(as.numeric(value))
        openxlsx::writeData(book, "A", if (is.na(number)) value else number, startRow = row, startCol = column)
    }
    openxlsx::saveWorkbook(book, file.path(dir, "msdial.xlsx"))
    expect_identical(as.data.frame(readOmicsImportTable(file.path(dir, "msdial.xlsx"))$data),
        as.data.frame(readOmicsImportTable(text)$data))
})

test_that("P-3: a date among gene names is refused and named; a column of dates is read", {
    dir <- xl3Dir()
    book <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(book, "A")
    openxlsx::writeData(book, "A", xl3Table("GeneID", counts = TRUE))
    openxlsx::writeData(book, "A", as.Date("2026-09-02"), startRow = 3, startCol = 2)
    openxlsx::writeData(book, "A", as.Date("2026-03-01"), startRow = 4, startCol = 1)
    path <- file.path(dir, "genes.xlsx")
    openxlsx::saveWorkbook(book, path)
    message <- xl3Message(previewTrxCountsImport(path))
    expect_match(message, "genes.xlsx: 2 cell(s) of sheet 'A' are dates among names or numbers", fixed = TRUE)
    expect_match(message, "B3 holds 2026-09-02, A4 holds 2026-03-01", fixed = TRUE)
    expect_match(message, "SEPT2 and MARCH1", fixed = TRUE)
    dated <- xl3Table("GeneID", counts = TRUE)
    dated$Measured <- as.Date("2026-01-05")
    read <- previewTrxCountsImport(xl3Xlsx(list(A = dated), file.path(dir, "dated.xlsx")))
    expect_identical(as.character(read$assay_data$Measured), rep("2026-01-05", 4L))
})

# Change the XML of a workbook's first sheet.
xl3Edit <- function(path, from, to) {
    dir <- tempfile("xl3-")
    utils::unzip(path, exdir = dir)
    sheet <- file.path(dir, "xl", "worksheets", "sheet1.xml")
    xml <- paste(readLines(sheet, warn = FALSE), collapse = "\n")
    expect_match(xml, from)
    writeLines(sub(from, to, xml), sheet)
    edited <- file.path(dirname(path), paste0("edited_", basename(path)))
    withr::with_dir(dir, zip::zip(edited, list.files(".", recursive = TRUE, all.files = TRUE)))
    edited
}

test_that("P-3: a formula with no stored value is refused; a stored one is read; Excel errors stay as their text", {
    dir <- xl3Dir()
    path <- xl3Xlsx(list(A = xl3Table("Alignment ID", counts = TRUE)), file.path(dir, "f.xlsx"))
    cell <- "<c r=\"C2\"[^>]*>.*?</c>"
    empty <- xl3Edit(path, cell, "<c r=\"C2\"><f>1+1</f></c>")
    message <- xl3Message(readOmicsImportTable(empty))
    expect_match(message, "1 cell(s) of sheet 'A' hold a formula with no stored value (C2)", fixed = TRUE)
    blank <- xl3Edit(xl3Xlsx(list(A = xl3Table("Alignment ID", counts = TRUE)), file.path(dir, "v.xlsx")), cell,
        "<c r=\"C2\" s=\"0\"><f>1+1</f><v></v></c>")
    expect_match(xl3Message(readOmicsImportTable(blank)), "formula with no stored value (C2)", fixed = TRUE)
    stored <- xl3Edit(xl3Xlsx(list(A = xl3Table("Alignment ID", counts = TRUE)), file.path(dir, "s.xlsx")), cell,
        "<c r=\"C2\"><f>5+6</f><v>11</v></c>")
    expect_identical(readOmicsImportTable(stored)$data$KO_1[[1L]], 11)
    error <- xl3Edit(xl3Xlsx(list(A = xl3Table("Alignment ID", counts = TRUE)), file.path(dir, "e.xlsx")), cell,
        "<c r=\"C2\" t=\"e\"><f>1/0</f><v>#DIV/0!</v></c>")
    table <- xl3Table("Alignment ID", counts = TRUE)
    table$KO_1 <- c("#DIV/0!", table$KO_1[-1L])
    expect_identical(as.data.frame(readOmicsImportTable(error)$data),
        as.data.frame(readOmicsImportTable(xl3Tsv(table, file.path(dir, "e.tsv")))$data))
})

test_that("P-3: a title above the column names is refused; a merged heading too", {
    dir <- xl3Dir()
    book <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(book, "A")
    openxlsx::writeData(book, "A", "My experiment")
    openxlsx::mergeCells(book, "A", cols = 1:8, rows = 1)
    openxlsx::writeData(book, "A", xl3Table("Feature ID"), startRow = 3)
    path <- file.path(dir, "title.xlsx")
    openxlsx::saveWorkbook(book, path)
    expect_match(xl3Message(readOmicsImportTable(path)),
        "title.xlsx: row 1 of sheet 'A' holds only one cell, so the column names are not in the first row.",
        fixed = TRUE)
    # Lines above an MS-DIAL header and empty rows above any header are passed over, as in a text file.
    msdial <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(msdial, "A")
    openxlsx::writeData(msdial, "A", "My experiment")
    openxlsx::writeData(msdial, "A", xl3Table(), startRow = 3)
    openxlsx::saveWorkbook(msdial, file.path(dir, "msdial_title.xlsx"))
    expect_identical(names(readOmicsImportTable(file.path(dir, "msdial_title.xlsx"))$data), names(xl3Table()))
    low <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(low, "A")
    openxlsx::writeData(low, "A", xl3Table("Feature ID"), startRow = 4, startCol = 3)
    openxlsx::saveWorkbook(low, file.path(dir, "low.xlsx"))
    expect_identical(names(readOmicsImportTable(file.path(dir, "low.xlsx"))$data), names(xl3Table("Feature ID")))
})

test_that("P-3: Parquet, .xls, a protected or damaged workbook, other archives and an empty workbook get a sentence", {
    dir <- xl3Dir()
    file <- function(name, bytes) {
        path <- file.path(dir, name)
        writeBin(as.raw(bytes), path)
        path
    }
    parquet <- file("t.parquet", c(80, 65, 82, 49, 21, 0, 250, 66))
    old <- file("old.xls", c(208, 207, 17, 224, 161, 177, 26, 225, 0, 0))
    good <- xl3Xlsx(list(A = xl3Table()), file.path(dir, "good.xlsx"))
    damaged <- file("damaged.xlsx", as.integer(readBin(good, "raw", n = 600L)))
    writeLines("x", file.path(dir, "note.txt"))
    archive <- file.path(dir, "archive.xlsx")
    withr::with_dir(dir, zip::zip(archive, "note.txt"))
    blank <- xl3Xlsx(list(A = NULL), file.path(dir, "blank.xlsx"))
    expected <- list(c(parquet, "t.parquet is a Parquet file, which cannot be read here."),
        c(old, "old.xls is an old Excel workbook (.xls) or is protected by a password"),
        c(damaged, "damaged.xlsx could not be opened as an Excel workbook"),
        c(archive, "archive.xlsx is not a text table, so it was not read."),
        c(blank, "blank.xlsx holds no data in any sheet."))
    for (case in expected) {
        for (omic in c("lipidomics", "metabolomics")) {
            expect_match(xl3Message(previewOmicsImport(case[[1L]], omicGuiConfig(omic)$import)), case[[2L]], fixed = TRUE)
        }
        expect_match(xl3Message(previewTrxCountsImport(case[[1L]])), case[[2L]], fixed = TRUE)
    }
})

test_that("P-3: the file choosers take .xlsx and no longer offer Parquet", {
    ui <- as.character(omicImportAssayPanel(shiny::NS("x"), omicGuiConfig("lipidomics")$import, "assay1", "Assay Name",
        "a", NULL, FALSE))
    expect_match(ui, ".xlsx", fixed = TRUE)
    expect_no_match(ui, "parquet", ignore.case = TRUE)
    server <- paste(deparse(body(omicImportFeatureTableServer)), collapse = " ")
    expect_no_match(server, "parquet")
})

# ---- The audit of 8dc7c871a ----

# A workbook of `sheets`, of which those named in `hidden` are hidden as Excel writes it.
xl3Hidden <- function(sheets, path, hidden, state = "hidden") {
    xl3Xlsx(sheets, path)
    book <- openxlsx::loadWorkbook(path)
    visibility <- openxlsx::sheetVisibility(book)
    visibility[match(hidden, names(sheets))] <- state
    openxlsx::sheetVisibility(book) <- visibility
    openxlsx::saveWorkbook(book, path, overwrite = TRUE)
    path
}

# The first sheet's XML rewritten with a namespace prefix on every element.
xl3Prefixed <- function(path) {
    dir <- tempfile("xl3-")
    utils::unzip(path, exdir = dir)
    sheet <- file.path(dir, "xl", "worksheets", "sheet1.xml")
    xml <- paste(readLines(sheet, warn = FALSE), collapse = "\n")
    xml <- gsub("<(/?)([A-Za-z])", "<\\1x:\\2", xml)
    xml <- sub("<x:worksheet ", paste0("<x:worksheet xmlns:x=\"http://schemas.openxmlformats.org/spreadsheetml/",
        "2006/main\" "), xml, fixed = TRUE)
    writeLines(xml, sheet)
    edited <- file.path(dirname(path), paste0("prefixed_", basename(path)))
    withr::with_dir(dir, zip::zip(edited, list.files(".", recursive = TRUE, all.files = TRUE)))
    edited
}

xl3Counts <- function(dir, name) xl3Xlsx(list(A = xl3Table("Alignment ID", counts = TRUE)), file.path(dir, name))

test_that("audit: hidden and very hidden sheets are skipped, and the page says a visible sheet was read", {
    dir <- xl3Dir()
    old <- xl3Table()
    old$KO_1 <- old$KO_1 + 1
    for (state in c("hidden", "veryHidden")) {
        path <- xl3Hidden(list(`Old results` = old, Data = xl3Table()), file.path(dir, paste0(state, ".xlsx")),
            "Old results", state)
        expect_identical(readOmicsImportTable(path)$data$KO_1, signif(xl3Table()$KO_1, 15), info = state)
        expect_match(omicsImportSheetNote(path)[[1L]],
            "Sheet 'Data' was read: the first visible sheet with data of the 2 sheets", fixed = TRUE, info = state)
    }
    all <- xl3Hidden(list(Notes = NULL, Data = xl3Table()), file.path(dir, "all.xlsx"), "Data")
    expect_match(xl3Message(readOmicsImportTable(all)),
        "Every sheet with data in all.xlsx is hidden, so none was read.", fixed = TRUE)
})

test_that("audit: running out of memory is said as that, and an unplaced error is not called damage", {
    dir <- xl3Dir()
    path <- xl3Counts(dir, "big.xlsx")
    for (error in c("cannot allocate vector of size 2.0 Gb", "std::bad_alloc")) {
        testthat::local_mocked_bindings(read_xlsx = function(...) stop(error), .package = "readxl")
        message <- xl3Message(readOmicsImportTable(path))
        expect_match(message, "big.xlsx is too large to read with the memory available.", fixed = TRUE, info = error)
        expect_match(message, "tab-delimited text", fixed = TRUE, info = error)
    }
    testthat::local_mocked_bindings(read_xlsx = function(...) stop("something odd"), .package = "readxl")
    message <- xl3Message(readOmicsImportTable(path))
    expect_match(message, "big.xlsx could not be read.", fixed = TRUE)
    expect_no_match(message, "damaged|memory|something odd")
})

test_that("audit: cells with a namespace prefix or single quotes are checked like the others", {
    dir <- xl3Dir()
    cell <- "<c r=\"C2\"[^>]*>.*?</c>"
    formula <- xl3Edit(xl3Counts(dir, "f.xlsx"), cell, "<c r=\"C2\"><f>1+1</f></c>")
    expect_match(xl3Message(readOmicsImportTable(xl3Prefixed(formula))), "formula with no stored value (C2)",
        fixed = TRUE)
    quoted <- xl3Edit(xl3Counts(dir, "q.xlsx"), cell, "<c r = 'C2'><f>1+1</f></c>")
    expect_match(xl3Message(readOmicsImportTable(quoted)), "formula with no stored value (C2)", fixed = TRUE)
    table <- xl3Table("Alignment ID", counts = TRUE)
    table$KO_1 <- c("#DIV/0!", table$KO_1[-1L])
    expected <- as.data.frame(readOmicsImportTable(xl3Tsv(table, file.path(dir, "e.tsv")))$data)
    error <- xl3Edit(xl3Counts(dir, "e.xlsx"), cell, "<c r=\"C2\" t=\"e\"><v>#DIV/0!</v></c>")
    expect_identical(as.data.frame(readOmicsImportTable(xl3Prefixed(error))$data), expected)
    single <- xl3Edit(xl3Counts(dir, "s.xlsx"), cell, "<c r='C2' t='e'><v>#DIV/0!</v></c>")
    expect_identical(as.data.frame(readOmicsImportTable(single)$data), expected)
})

test_that("audit: an error cell without an address is refused with a sentence", {
    dir <- xl3Dir()
    path <- xl3Edit(xl3Counts(dir, "a.xlsx"), "<c r=\"C2\"[^>]*>.*?</c>", "<c t=\"e\"><v>#N/A</v></c>")
    expect_match(xl3Message(readOmicsImportTable(path)),
        "a.xlsx: sheet 'A' holds Excel error values in cells that have no address", fixed = TRUE)
})

test_that("audit: a one-column first sheet is named, and the data sheet is to be put first", {
    dir <- xl3Dir()
    notes <- data.frame(`Read me` = c("Made-up data", "two lines"), check.names = FALSE)
    path <- xl3Xlsx(list(`Read me` = notes, Data = xl3Table()), file.path(dir, "readme.xlsx"))
    message <- xl3Message(readOmicsImportTable(path))
    expect_match(message, "readme.xlsx: sheet 'Read me', which was read, holds one single column", fixed = TRUE)
    expect_match(message, "Put the data sheet first in the workbook", fixed = TRUE)
})

test_that("audit: hidden rows are read and counted", {
    dir <- xl3Dir()
    one <- xl3Edit(xl3Counts(dir, "one.xlsx"), "<row r=\"3\"", "<row r=\"3\" hidden=\"1\"")
    expect_identical(nrow(readOmicsImportTable(one)$data), 4L)
    expect_identical(omicsImportSheetNote(one), "1 hidden row was read too.")
    two <- xl3Edit(xl3Edit(xl3Counts(dir, "two.xlsx"), "<row r=\"3\"", "<row r=\"3\" hidden=\"1\""),
        "<row r=\"4\"", "<row r=\"4\" hidden=\"true\"")
    expect_identical(omicsImportSheetNote(two), "2 hidden rows were read too.")
})

test_that("audit: the reading line warns that a large workbook takes longer than a text file", {
    said <- character()
    testthat::local_mocked_bindings(runjs = function(code) said <<- c(said, code), .package = "shinyjs")
    omicImportReading(TRUE)
    expect_match(said, "Reading the file ...", fixed = TRUE)
    expect_match(said, "A large Excel workbook can take a few minutes; a text file is much faster.", fixed = TRUE)
})
