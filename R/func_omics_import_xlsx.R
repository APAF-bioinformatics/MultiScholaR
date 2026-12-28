# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# Excel workbooks in the lipidomics, metabolomics and transcriptomics imports (P-3). A workbook's first sheet with data
# is written once as a tab-separated copy, which the text readers then read, so that a table gives the same imported
# object from either file. Nothing that would change a value without a word is read: it is refused, naming the cells.
# The user's own file is what the project copies and records.

#' The text copies written in this R session, by the content of the workbook.
#' @noRd
omicsImportWorkbookCache <- new.env(parent = emptyenv())

#' The text table to read for a chosen file.
#' @param path The file. A file that does not exist is left to the reader.
#' @return `path` for a text table; for an Excel workbook (.xlsx) the tab-separated copy of its first sheet with data.
#'   Otherwise an `omics_import_invalid` error, also classed `omics_import_unreadable`.
#' @noRd
omicsImportAsText <- function(path) {
    if (!file.exists(path)) return(path)
    magic <- as.integer(readBin(path, "raw", n = 8L))
    starts <- function(bytes) length(magic) >= length(bytes) && all(magic[seq_along(bytes)] == bytes)
    if (starts(c(80L, 75L, 3L, 4L))) return(omicsImportReadWorkbook(path)$text)
    name <- omicsImportPrintable(basename(path))
    if (starts(c(80L, 65L, 82L, 49L))) {
        omicsImportRefuse(paste("%s is a Parquet file, which cannot be read here. Save the table as an Excel workbook",
            "(.xlsx) or as tab-separated text and choose that file."), name)
    }
    # The same container holds an old .xls workbook and a password-protected .xlsx.
    if (starts(c(208L, 207L, 17L, 224L))) {
        omicsImportRefuse(paste("%s is an old Excel workbook (.xls) or is protected by a password, so it was not read.",
            "Open it in Excel, remove any password, save it as an Excel workbook (.xlsx) and choose that file."), name)
    }
    omicsImportCheckTextFile(path)
    path
}

#' The sentence that says which sheet of a workbook was read; NULL for a text file and a workbook with one sheet.
#' @param path The chosen file.
#' @noRd
omicsImportSheetNote <- function(path) {
    if (is.null(path) || !file.exists(path)) return(NULL)
    if (!identical(as.integer(readBin(path, "raw", n = 2L)), c(80L, 75L))) return(NULL)
    read <- tryCatch(omicsImportReadWorkbook(path), omics_import_unreadable = function(e) NULL)
    if (is.null(read) || read$sheets == 1L) return(NULL)
    sprintf(paste("Sheet '%s' was read: the first sheet with data of the %d sheets in the workbook. The other sheets",
        "were not read."), omicsImportPrintable(read$sheet, 80L), read$sheets)
}

#' @noRd
omicsImportRefuse <- function(message, ...) {
    omicsImportAbort(sprintf(message, ...), "omics_import_unreadable")
}

#' Read a workbook and write its first sheet with data as a tab-separated copy.
#' @return A list: `text` (the copy), `sheet` (its name) and `sheets` (the number of sheets).
#' @noRd
omicsImportReadWorkbook <- function(path) {
    key <- unname(tools::md5sum(path))
    done <- omicsImportWorkbookCache[[key]]
    if (!is.null(done) && file.exists(done$text)) return(done)
    name <- omicsImportPrintable(basename(path))
    damaged <- function(e = NULL) {
        omicsImportRefuse(paste("%s could not be opened as an Excel workbook: it may be damaged or incomplete.",
            "Open it in Excel, save it again as .xlsx and choose that file."), name)
    }
    parts <- tryCatch(utils::unzip(path, list = TRUE)$Name, error = damaged, warning = damaged)
    if (!"xl/workbook.xml" %in% parts) {
        omicsImportRefuse(paste("%s is not a text table, so it was not read. It is not an Excel workbook (.xlsx)",
            "either. Choose an .xlsx workbook or a tab-separated text file."), name)
    }
    sheets <- tryCatch(readxl::excel_sheets(path), error = damaged)
    failed <- FALSE
    for (index in seq_along(sheets)) {
        # Read from A1, so that a row and column here are the cell's own address.
        cells <- tryCatch(suppressWarnings(readxl::read_xlsx(path, sheet = index, col_names = FALSE,
            col_types = "list", trim_ws = FALSE, .name_repair = "minimal", progress = FALSE,
            range = readxl::cell_limits(c(1L, 1L), c(NA_integer_, NA_integer_)))),
            error = function(e) NULL)
        if (is.null(cells)) failed <- TRUE
        if (is.null(cells) || !nrow(cells)) next
        unreadable <- omicsImportSheetXmlCells(path, parts, index)
        table <- omicsImportSheetText(cells, unreadable$errors)
        if (!any(nzchar(table$text)) && !length(unreadable$formulas)) next
        sheet <- omicsImportPrintable(sheets[[index]], 80L)
        omicsImportCheckSheet(table, unreadable$formulas, name, sheet)
        text <- table$text
        text <- text[rowSums(text != "") > 0L, colSums(text != "") > 0L, drop = FALSE]
        lines <- do.call(paste, c(lapply(seq_len(ncol(text)), function(i) text[, i]), sep = "\t"))
        copy <- tempfile("workbook-", fileext = ".tsv")
        writeLines(enc2utf8(lines), copy, useBytes = TRUE)
        done <- list(text = copy, sheet = sheets[[index]], sheets = length(sheets))
        assign(key, done, envir = omicsImportWorkbookCache)
        logger::log_info(gsub("[{}]", "", sprintf("Excel workbook %s: sheet '%s' (%d of %d) read", name, sheet,
            index, length(sheets))))
        return(done)
    }
    if (failed) damaged()
    omicsImportRefuse("%s holds no data in any sheet.", name)
}

#' The cells of a sheet as the text a tab-separated file would hold.
#' @param cells The sheet read with `col_types = "list"`.
#' @param errors The cells that hold an Excel error (`row`, `column`, `value`).
#' @return A list of two matrices of the same shape: `text`, and `date` (whether the cell is a date to Excel).
#' @noRd
omicsImportSheetText <- function(cells, errors) {
    rows <- max(nrow(cells), errors$row)
    columns <- max(ncol(cells), errors$column)
    text <- matrix("", rows, columns)
    date <- matrix(FALSE, rows, columns)
    for (i in seq_len(ncol(cells))) {
        column <- cells[[i]]
        kind <- vapply(column, function(x) class(x)[[1L]], "")
        out <- character(length(column))
        out[kind == "character"] <- unlist(column[kind == "character"])
        # 15 significant digits: what Excel keeps and what `write.table` writes.
        number <- as.numeric(unlist(column[kind == "numeric"]))
        written <- sprintf("%.15g", number)
        whole <- number == round(number) & abs(number) < 2^53
        written[whole] <- sprintf("%.0f", number[whole])
        out[kind == "numeric"] <- written
        logicals <- as.logical(unlist(column[kind == "logical"]))
        out[kind == "logical"] <- ifelse(is.na(logicals), "", as.character(logicals))
        dates <- kind == "POSIXct"
        if (any(dates)) {
            seconds <- as.POSIXct(as.numeric(unlist(column[dates])), origin = "1970-01-01", tz = "UTC")
            out[dates] <- sub(" 00:00:00$", "", format(seconds, "%Y-%m-%d %H:%M:%S", tz = "UTC"))
        }
        text[seq_along(out), i] <- out
        date[which(dates), i] <- TRUE
    }
    if (nrow(errors)) text[cbind(errors$row, errors$column)] <- errors$value
    # A line break or tab inside a cell would break the table; a cell that starts with a quote is quoted.
    broken <- grep("[\t\r\n]", text)
    text[broken] <- gsub("[\t\r\n]+", " ", text[broken])
    quoted <- which(startsWith(text, "\""))
    text[quoted] <- paste0("\"", gsub("\"", "\"\"", text[quoted], fixed = TRUE), "\"")
    list(text = text, date = date)
}

#' Refuse what would be read wrongly without a word: formulas with no stored value, column names that are not in the
#' first row, and dates where names or numbers stand (Excel makes dates of gene names such as SEPT2 and MARCH1).
#' @noRd
omicsImportCheckSheet <- function(table, formulas, name, sheet) {
    listed <- function(x) paste0(paste(utils::head(x, 5L), collapse = ", "),
        if (length(x) > 5L) sprintf(" and %d more", length(x) - 5L) else "")
    if (length(formulas)) {
        omicsImportRefuse(paste("%s: %d cell(s) of sheet '%s' hold a formula with no stored value (%s), so they would",
            "be read as empty. Open the file in Excel, save it again and choose it, or paste the cells as values."),
            name, length(formulas), sheet, listed(formulas))
    }
    text <- table$text
    filled <- rowSums(text != "")
    # An MS-DIAL alignment table has lines above its column names (`omicsImportTextLayout()`).
    named <- which(apply(utils::head(text, 10L), 1L, function(row) {
        any(tolower(trimws(row)) %in% c("alignment id", "peak id"))
    }))
    header <- if (length(named)) named[[1L]] else which(filled > 0L)[[1L]]
    if (!length(named) && filled[[header]] == 1L && max(filled) >= 3L) {
        omicsImportRefuse(paste("%s: row %d of sheet '%s' holds only one cell, so the column names are not in the first",
            "row. Delete the rows above the column names, save the file and choose it."), name, header, sheet)
    }
    body <- seq_len(nrow(text)) > header
    value <- text != ""
    date <- table$date
    # A column of nothing but dates is a date column; a date among other entries, or as a column name, is refused.
    mixed <- colSums(value[body, , drop = FALSE] & !date[body, , drop = FALSE]) > 0L
    wrong <- date & (row(date) == header | (row(date) > header & mixed[col(date)]))
    if (any(wrong)) {
        at <- which(wrong, arr.ind = TRUE)
        at <- at[order(at[, 1L], at[, 2L]), , drop = FALSE]
        shown <- sprintf("%s%d holds %s", omicsImportColumnLetters(at[, 2L]), at[, 1L], text[at])
        omicsImportRefuse(paste("%s: %d cell(s) of sheet '%s' are dates among names or numbers (%s). Excel turns gene",
            "names such as SEPT2 and MARCH1 into dates. Type the right values in those cells, format them as Text,",
            "save the file and choose it."), name, nrow(at), sheet, listed(shown))
    }
    invisible(TRUE)
}

#' Excel's column letters for column numbers.
#' @noRd
omicsImportColumnLetters <- function(numbers) {
    vapply(numbers, function(number) {
        letters <- ""
        while (number > 0L) {
            letters <- paste0(LETTERS[[(number - 1L) %% 26L + 1L]], letters)
            number <- (number - 1L) %/% 26L
        }
        letters
    }, "")
}

#' What `readxl` reads as empty although the cell holds something: formulas with no stored value and Excel errors.
#' Read from the sheet's XML, a piece at a time.
#' @return A list: `formulas` (cell addresses) and `errors` (`row`, `column`, `value`).
#' @noRd
omicsImportSheetXmlCells <- function(path, parts, index, chunk = 4194304L) {
    formulas <- character()
    errors <- character()
    values <- character()
    part <- omicsImportSheetPart(path, index)
    if (!is.na(part) && part %in% parts) {
        connection <- unz(path, part, open = "rb")
        on.exit(close(connection))
        rest <- ""
        repeat {
            bytes <- readBin(connection, "raw", n = chunk)
            if (!length(bytes)) break
            piece <- paste0(rest, rawToChar(bytes))
            Encoding(piece) <- "bytes"
            ends <- gregexpr("</c>", piece, fixed = TRUE, useBytes = TRUE)[[1L]]
            cut <- if (ends[[1L]] < 0L) 0L else ends[[length(ends)]] + 3L
            whole <- substr(piece, 1L, cut)
            rest <- substr(piece, cut + 1L, nchar(piece, type = "bytes"))
            found <- function(pattern) {
                regmatches(whole, gregexpr(pattern, whole, perl = TRUE, useBytes = TRUE))[[1L]]
            }
            if (length(grepRaw("<f", charToRaw(whole), fixed = TRUE))) {
                formula <- "(?:<f(?: [^>]*)?/>|<f(?: [^>]*)?>[^<]*</f>)"
                formulas <- c(formulas, found(paste0("<c [^>]*>", formula, "</c>")),
                    found(paste0("<c (?![^>]* t=\"str\")[^>]*>", formula, "<v ?(?:/>|></v>)</c>")))
            }
            if (length(grepRaw("t=\"e\"", charToRaw(whole), fixed = TRUE))) {
                hits <- found("<c [^>]*t=\"e\"[^>]*>(?:(?!</c>).)*?<v>[^<]*</v>")
                errors <- c(errors, hits)
            }
        }
    }
    address <- function(x) sub("^<c [^>]*?r=\"([A-Z]+[0-9]+)\".*$", "\\1", x, useBytes = TRUE)
    cell <- address(errors)
    letters <- sub("[0-9]+$", "", cell)
    list(formulas = address(formulas), errors = data.frame(
        row = as.integer(sub("^[A-Z]+", "", cell)),
        column = vapply(letters, function(x) {
            Reduce(function(total, letter) total * 26L + match(letter, LETTERS), strsplit(x, "")[[1L]], 0L)
        }, numeric(1), USE.NAMES = FALSE),
        value = sub("^.*<v>([^<]*)</v>$", "\\1", errors, useBytes = TRUE)))
}

#' The part of the workbook that holds sheet number `index`, from the workbook's own list; NA when it is not found.
#' @noRd
omicsImportSheetPart <- function(path, index) {
    read <- function(part) {
        connection <- unz(path, part, open = "rb")
        on.exit(close(connection))
        paste(readLines(connection, warn = FALSE), collapse = " ")
    }
    tags <- function(text, tag) regmatches(text, gregexpr(paste0("<(?:[a-z]+:)?", tag, " [^>]*>"), text, perl = TRUE))[[1L]]
    attribute <- function(x, name) sub(paste0("^.* ", name, "=\"([^\"]*)\".*$"), "\\1", x)
    sheet <- tags(read("xl/workbook.xml"), "sheet")
    relations <- tags(read("xl/_rels/workbook.xml.rels"), "Relationship")
    if (index > length(sheet)) return(NA_character_)
    id <- attribute(sheet[[index]], "r:id")
    target <- attribute(relations[attribute(relations, "Id") == id], "Target")
    if (length(target) != 1L) return(NA_character_)
    if (startsWith(target, "/")) substring(target, 2L) else paste0("xl/", target)
}
