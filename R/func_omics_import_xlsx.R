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

#' What the page says about the workbook read: which sheet, when there are several, and how many hidden rows were read.
#' @param path The chosen file.
#' @return Sentences; NULL when there is nothing to say (a text file among them).
#' @noRd
omicsImportSheetNote <- function(path) {
    if (is.null(path) || !file.exists(path)) return(NULL)
    if (!identical(as.integer(readBin(path, "raw", n = 2L)), c(80L, 75L))) return(NULL)
    read <- tryCatch(omicsImportReadWorkbook(path), omics_import_unreadable = function(e) NULL)
    if (is.null(read)) return(NULL)
    c(if (read$sheets > 1L) {
        sprintf(paste("Sheet '%s' was read: the first %ssheet with data of the %d sheets in the workbook. The other",
            "sheets were not read."), omicsImportPrintable(read$sheet, 80L), if (read$hidden) "visible " else "",
            read$sheets)
    }, if (read$hidden_rows == 1L) {
        "1 hidden row was read too."
    } else if (read$hidden_rows > 1L) {
        sprintf("%d hidden rows were read too.", read$hidden_rows)
    })
}

#' @noRd
omicsImportRefuse <- function(message, ...) {
    omicsImportAbort(sprintf(message, ...), "omics_import_unreadable")
}

#' Read a workbook and write its first visible sheet with data as a tab-separated copy.
#' @return A list: `text` (the copy), `sheet` (its name), `sheets` (the number of sheets), `hidden` (whether any sheet
#'   is hidden) and `hidden_rows` (the hidden or filtered rows that were read).
#' @noRd
omicsImportReadWorkbook <- function(path) {
    key <- unname(tools::md5sum(path))
    done <- omicsImportWorkbookCache[[key]]
    if (!is.null(done) && file.exists(done$text)) return(done)
    name <- omicsImportPrintable(basename(path))
    done <- tryCatch(omicsImportCopySheet(path, name),
        error = function(e) {
            # The refusals of the workbook itself pass as they are.
            if (inherits(e, "omics_import_invalid")) stop(e)
            if (omicsImportOutOfMemory(e)) {
                omicsImportRefuse(paste("%s is too large to read with the memory available. Save the sheet as",
                    "tab-delimited text ('Text (Tab delimited)' in Excel) and choose that file."), name)
            }
            omicsImportRefuse(paste("%s could not be read. Open it in Excel and save it again as .xlsx, or save the",
                "sheet as tab-delimited text, and choose that file."), name)
        })
    assign(key, done, envir = omicsImportWorkbookCache)
    done
}

#' Whether an error says that memory ran out (R's own allocator, or `readxl`'s C++).
#' @noRd
omicsImportOutOfMemory <- function(error) {
    grepl("cannot allocate|memory exhausted|exhausted memory|vector memory|cons memory|bad_alloc|not enough memory",
        conditionMessage(error), ignore.case = TRUE)
}

#' The work of `omicsImportReadWorkbook()`, without its cache and its guard against other errors.
#' @noRd
omicsImportCopySheet <- function(path, name) {
    damaged <- function(e = NULL) {
        omicsImportRefuse(paste("%s could not be opened as an Excel workbook: it may be damaged or incomplete.",
            "Open it in Excel, save it again as .xlsx and choose that file."), name)
    }
    parts <- tryCatch(utils::unzip(path, list = TRUE)$Name, error = damaged, warning = damaged)
    if (!"xl/workbook.xml" %in% parts) {
        omicsImportRefuse(paste("%s is not a text table, so it was not read. It is not an Excel workbook (.xlsx)",
            "either. Choose an .xlsx workbook or a tab-separated text file."), name)
    }
    sheets <- readxl::excel_sheets(path)
    listed <- omicsImportSheetList(path)
    unchecked <- function(sheet) {
        omicsImportRefuse(paste("%s: sheet '%s' could not be checked for formulas and errors, so it was not read.",
            "Open the file in Excel, save it again as .xlsx and choose it."), name, sheet)
    }
    if (nrow(listed) != length(sheets)) unchecked(omicsImportPrintable(sheets[[1L]], 80L))
    # Read from A1, so that a row and column here are the cell's own address.
    read <- function(index) {
        suppressWarnings(readxl::read_xlsx(path, sheet = index, col_names = FALSE, col_types = "list",
            trim_ws = FALSE, .name_repair = "minimal", progress = FALSE,
            range = readxl::cell_limits(c(1L, 1L), c(NA_integer_, NA_integer_))))
    }
    for (index in which(listed$worksheet & !listed$hidden)) {
        cells <- read(index)
        sheet <- omicsImportPrintable(sheets[[index]], 80L)
        if (!listed$part[[index]] %in% parts) unchecked(sheet)
        unreadable <- omicsImportSheetXmlCells(path, listed$part[[index]])
        if (!unreadable$sheet_data) unchecked(sheet)
        if (anyNA(unreadable$errors$row)) {
            omicsImportRefuse(paste("%s: sheet '%s' holds Excel error values in cells that have no address, so they",
                "cannot be placed. Open the file in Excel, save it again and choose it."), name, sheet)
        }
        table <- omicsImportSheetText(cells, unreadable$errors)
        if (!any(nzchar(table$text)) && !length(unreadable$formulas)) next
        omicsImportCheckSheet(table, unreadable$formulas, name, sheet)
        kept <- which(rowSums(table$text != "") > 0L)
        text <- table$text[kept, colSums(table$text != "") > 0L, drop = FALSE]
        if (ncol(text) == 1L) omicsImportOneColumnSheet(name, sheet, length(sheets))
        lines <- do.call(paste, c(lapply(seq_len(ncol(text)), function(i) text[, i]), sep = "\t"))
        copy <- tempfile("workbook-", fileext = ".tsv")
        writeLines(enc2utf8(lines), copy, useBytes = TRUE)
        logger::log_info(gsub("[{}]", "", sprintf("Excel workbook %s: sheet '%s' (%d of %d) read", name, sheet,
            index, length(sheets))))
        # The first row kept is the column names (or, in an MS-DIAL table, the first line above them).
        return(list(text = copy, sheet = sheets[[index]], sheets = length(sheets), hidden = any(listed$hidden),
            hidden_rows = sum(unreadable$hidden_rows %in% kept[-1L])))
    }
    for (index in which(listed$worksheet & listed$hidden)) {
        if (nrow(read(index))) {
            omicsImportRefuse(paste("Every sheet with data in %s is hidden, so none was read. Unhide the data sheet",
                "in Excel, save the file and choose it."), name)
        }
    }
    omicsImportRefuse("%s holds no data in any sheet.", name)
}

#' Refuse a sheet of one column: often a sheet of notes standing before the data.
#' @noRd
omicsImportOneColumnSheet <- function(name, sheet, sheets) {
    if (sheets > 1L) {
        omicsImportRefuse(paste("%s: sheet '%s', which was read, holds one single column, so it is not the data table.",
            "Put the data sheet first in the workbook, save the file and choose it."), name, sheet)
    }
    omicsImportRefuse(paste("%s: sheet '%s' holds one single column, so its columns could not be told apart. Put each",
        "value in its own column, save the file and choose it."), name, sheet)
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
        where <- if (all(is.na(formulas))) "the cells have no address" else listed(formulas[!is.na(formulas)])
        omicsImportRefuse(paste("%s: %d cell(s) of sheet '%s' hold a formula with no stored value (%s), so they would",
            "be read as empty. Open the file in Excel, save it again and choose it, or paste the cells as values."),
            name, length(formulas), sheet, where)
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

#' A workbook's XML with one spelling: no namespace prefix on element names, attributes in double quotes with nothing
#' round the `=`, and no line breaks.
#' @noRd
omicsImportPlainXml <- function(x) {
    Encoding(x) <- "bytes"
    x <- gsub("[\t\r\n]+", " ", x, useBytes = TRUE)
    x <- gsub("<(/?)[A-Za-z_][A-Za-z0-9_.-]*:", "<\\1", x, perl = TRUE, useBytes = TRUE)
    if (any(grepl("='| =|= ", x, useBytes = TRUE))) {
        x <- gsub("(\\s[A-Za-z_][A-Za-z0-9_:.-]*) *= *(?:\"([^\"<>]*)\"|'([^'\"<>]*)')", "\\1=\"\\2\\3\"", x,
            perl = TRUE, useBytes = TRUE)
    }
    x
}

#' What `readxl` does not say about a sheet: formulas with no stored value and Excel errors, which it reads as empty,
#' and hidden rows. Read from the sheet's XML, a piece at a time.
#' @return A list: `sheet_data` (whether the sheet's cells were found), `formulas` (cell addresses, NA for a cell
#'   without one), `errors` (`row`, `column`, `value`) and `hidden_rows` (row numbers).
#' @noRd
omicsImportSheetXmlCells <- function(path, part, chunk = 4194304L) {
    formulas <- character()
    errors <- character()
    rows <- character()
    sheet_data <- FALSE
    connection <- unz(path, part, open = "rb")
    on.exit(close(connection))
    rest <- ""
    repeat {
        bytes <- readBin(connection, "raw", n = chunk)
        if (!length(bytes)) break
        piece <- omicsImportPlainXml(paste0(rest, rawToChar(bytes)))
        sheet_data <- sheet_data || grepl("<sheetData", piece, fixed = TRUE, useBytes = TRUE)
        ends <- gregexpr("</c>", piece, fixed = TRUE, useBytes = TRUE)[[1L]]
        cut <- if (ends[[1L]] < 0L) 0L else ends[[length(ends)]] + 3L
        whole <- substr(piece, 1L, cut)
        rest <- substr(piece, cut + 1L, nchar(piece, type = "bytes"))
        found <- function(pattern) {
            regmatches(whole, gregexpr(pattern, whole, perl = TRUE, useBytes = TRUE))[[1L]]
        }
        has <- function(x) grepl(x, whole, fixed = TRUE, useBytes = TRUE)
        if (has("hidden=")) rows <- c(rows, found("<row [^>]*hidden=\"(?:1|true)\"[^>]*>"))
        if (has("<f")) {
            formula <- "(?:<f(?: [^>]*)?/>|<f(?: [^>]*)?>[^<]*</f>)"
            formulas <- c(formulas, found(paste0("<c(?: [^>]*)?>", formula, "</c>")),
                found(paste0("<c(?![^>]* t=\"str\")(?: [^>]*)?>", formula, "<v ?(?:/>|></v>)</c>")))
        }
        if (has("t=\"e\"")) {
            errors <- c(errors, found("<c [^>]*t=\"e\"[^>]*(?<!/)>(?:(?!</c>).)*?<v(?: [^>]*)?>[^<]*</v>"))
        }
    }
    # The `r` attribute of each element that has one.
    reference <- function(x) {
        value <- sub("^<[a-z]+ (?:[^>]*? )?r=\"([A-Z]*[0-9]+)\".*$", "\\1", x, perl = TRUE, useBytes = TRUE)
        value[!grepl("^<[a-z]+ (?:[^>]*? )?r=\"[A-Z]*[0-9]+\"", x, perl = TRUE, useBytes = TRUE)] <- NA_character_
        value
    }
    cell <- reference(errors)
    letters <- sub("[0-9]+$", "", cell)
    list(sheet_data = sheet_data, formulas = reference(formulas), errors = data.frame(
        row = as.integer(sub("^[A-Z]+", "", cell)),
        column = vapply(letters, function(x) {
            if (is.na(x)) return(NA_real_)
            Reduce(function(total, letter) total * 26 + match(letter, LETTERS), strsplit(x, "")[[1L]], 0)
        }, numeric(1), USE.NAMES = FALSE),
        value = sub("^.*<v(?: [^>]*)?>([^<]*)</v>$", "\\1", errors, perl = TRUE, useBytes = TRUE)),
        hidden_rows = as.integer(reference(rows)))
}

#' The workbook's sheets in its own order: the part that holds each, whether it is a sheet of cells and whether it is
#' hidden.
#' @return A data frame: `part`, `worksheet`, `hidden`.
#' @noRd
omicsImportSheetList <- function(path) {
    read <- function(part) {
        connection <- unz(path, part, open = "rb")
        on.exit(close(connection))
        omicsImportPlainXml(paste(readLines(connection, warn = FALSE), collapse = " "))
    }
    tags <- function(text, tag) {
        regmatches(text, gregexpr(paste0("<", tag, " [^>]*>"), text, perl = TRUE, useBytes = TRUE))[[1L]]
    }
    attribute <- function(x, name) {
        pattern <- paste0("^.* ", name, "=\"([^\"]*)\".*$")
        value <- sub(pattern, "\\1", x, useBytes = TRUE)
        value[!grepl(pattern, x, useBytes = TRUE)] <- NA_character_
        value
    }
    sheet <- tags(read("xl/workbook.xml"), "sheet")
    relations <- tags(read("xl/_rels/workbook.xml.rels"), "Relationship")
    at <- match(attribute(sheet, "[A-Za-z0-9]+:id"), attribute(relations, "Id"))
    target <- attribute(relations, "Target")[at]
    data.frame(part = ifelse(startsWith(target, "/"), substring(target, 2L), paste0("xl/", target)),
        worksheet = grepl("/worksheet$", attribute(relations, "Type")[at]),
        hidden = attribute(sheet, "state") %in% c("hidden", "veryHidden"))
}
