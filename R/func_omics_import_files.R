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

# Reading a feature table or count table: what kind of file it is, how its columns are separated, where its column
# names stand. Shared by the lipidomics, metabolomics and transcriptomics imports (G2-07, G2-14, G2-18). Nothing of a
# file's content goes into a message.

#' Text that is safe to show and log: valid UTF-8 without control characters, cut at `max` characters. A byte string
#' that is not valid text ends the browser connection.
#' @noRd
omicsImportPrintable <- function(x, max = 1000L) {
    x <- iconv(as.character(x), "UTF-8", "UTF-8", sub = "?")
    x <- gsub("[\001-\010\013\014\016-\037]", "?", x)
    ifelse(nchar(x) > max, paste0(substr(x, 1L, max), "..."), x)
}

#' Refuse a file that is empty or not a text table (Excel, Parquet, other binary files), before it is read.
#' @param path The file. A file that does not exist is left to the reader.
#' @return TRUE, invisibly; otherwise an `omics_import_invalid` error, also classed `omics_import_unreadable`.
#' @noRd
omicsImportCheckTextFile <- function(path) {
    if (!file.exists(path)) return(invisible(TRUE))
    refuse <- function(message) omicsImportAbort(message, "omics_import_unreadable")
    empty <- "This file is empty."
    if (file.size(path) == 0) refuse(empty)
    bytes <- readBin(path, "raw", n = 65536L)
    codes <- as.integer(bytes)
    # A gzip file is read through by the readers, so it is not looked into here.
    if (length(codes) >= 2L && codes[[1L]] == 31L && codes[[2L]] == 139L) return(invisible(TRUE))
    starts <- function(magic) length(codes) >= length(magic) && all(codes[seq_along(magic)] == magic)
    control <- sum(codes %in% c(1:8, 14:25, 28:31))
    binary <- starts(c(80L, 75L, 3L, 4L)) || starts(c(80L, 65L, 82L, 49L)) || starts(c(208L, 207L, 17L, 224L)) ||
        starts(c(37L, 80L, 68L, 70L)) || any(codes == 0L) || (control > 5L && control > length(codes) / 1000)
    if (binary) {
        refuse(sprintf(paste("%s is not a text table, so it was not read. Excel and Parquet files cannot be read here.",
            "In Excel use Save As, then 'Text (Tab delimited)', and choose that file."),
            omicsImportPrintable(basename(path))))
    }
    if (all(codes %in% c(9L, 10L, 13L, 32L)) && length(codes) == file.size(path)) refuse(empty)
    invisible(TRUE)
}

#' What the whole file holds that decides how it is read, without keeping it in memory: bytes above ASCII, a comma
#' between two digits, a quote; and, when there are bytes above ASCII, whether it is UTF-8.
#' @noRd
omicsImportScanBytes <- function(path, chunk = 4194304L) {
    found <- list(high = FALSE, comma = FALSE, quote = FALSE)
    connection <- gzfile(path, "rb")
    tail <- raw()
    repeat {
        bytes <- readBin(connection, "raw", n = chunk)
        if (!length(bytes)) break
        if (!found$high) found$high <- any(bytes >= as.raw(128L))
        joined <- c(tail, bytes)
        if (!found$quote) found$quote <- length(grepRaw("\"", joined, fixed = TRUE)) > 0L
        # The pattern is searched only where there is a comma at all (the search itself is slow).
        if (!found$comma && length(grepRaw(",", joined, fixed = TRUE))) {
            found$comma <- length(grepRaw("[0-9],[0-9]", joined)) > 0L
        }
        tail <- utils::tail(bytes, 16L)
    }
    close(connection)
    found$utf8 <- TRUE
    if (found$high) {
        connection <- file(path, "r")
        repeat {
            lines <- readLines(connection, n = 100000L, warn = FALSE)
            if (!length(lines)) break
            if (!all(validUTF8(lines))) {
                found$utf8 <- FALSE
                break
            }
        }
        close(connection)
    }
    found
}

#' How a text table is laid out: the lines above the column names (an MS-DIAL alignment table has four), the
#' separator of the column names and the text encoding.
#' @param path The file.
#' @return A list: `skip`, `header` (the line of column names), `delim` (NULL when the line has no tab, semicolon or
#'   comma), `encoding`, `preamble` (the fields of each line above the names) and `scan` (`omicsImportScanBytes()`).
#' @noRd
omicsImportTextLayout <- function(path) {
    scan <- omicsImportScanBytes(path)
    # A file that is not UTF-8 is read as Latin-1 (accented letters in names saved by Excel).
    encoding <- if (scan$utf8) "UTF-8" else "latin1"
    lines <- readLines(path, n = 50L, warn = FALSE)
    if (!scan$utf8) lines <- iconv(lines, "latin1", "UTF-8")
    lines <- sub("^\ufeff", "", lines)
    first <- utils::head(lines, 10L)
    named <- vapply(strsplit(first, "[\t;,]"), function(fields) {
        any(tolower(trimws(gsub('"', "", fields))) %in% c("alignment id", "peak id"))
    }, logical(1))
    skip <- if (any(named)) which(named)[[1L]] - 1L else 0L
    # Empty lines before the column names are passed over by the reader.
    filled <- which(nzchar(trimws(lines)) & seq_along(lines) > skip)
    header <- if (length(filled)) lines[[filled[[1L]]]] else ""
    bare <- gsub('"[^"]*"', "", header)
    count <- function(mark) lengths(regmatches(bare, gregexpr(mark, bare, fixed = TRUE)))
    delim <- if (count("\t") > 0L) {
        "\t"
    } else if (count(";") > count(",")) {
        ";"
    } else if (count(",") > 0L) {
        ","
    } else if (count("|") > 0L) {
        "|"
    }
    list(skip = skip, header = header, delim = delim, encoding = encoding, scan = scan,
        preamble = strsplit(lines[seq_len(skip)], delim %||% "\t", fixed = TRUE))
}

#' The decimal mark of a table, decided over every cell of the file, never guessed. A comma or a point that could also
#' separate thousands refuses the file, and so does a file that uses both marks. Only number columns that can be
#' samples are looked at; a column is a number column when more than half of its filled cells are numbers written one
#' way or another. The table is then read with no thousands mark at all, so no number is ever read through one.
#' @param path The file. @param delim Its separator (NULL: `vroom` finds it). @param layout `omicsImportTextLayout()`.
#' @param columns The layout for `omicsNonSampleColumns()`.
#' @return `"."` or `","`; an `omics_import_unreadable` error naming a column and a value.
#' @noRd
omicsImportDecimalMark <- function(path, delim, layout, columns, grouped = FALSE) {
    scan <- layout$scan
    # With commas as the separator, a comma inside a cell needs quotes.
    needed <- (scan$comma && (!identical(delim, ",") || scan$quote)) || grouped || identical(delim, ";")
    if (!needed) return(".")
    table <- tryCatch(vroom::vroom(path, delim = delim, skip = layout$skip, altrep = FALSE, progress = FALSE,
        show_col_types = FALSE, col_types = vroom::cols(.default = vroom::col_character()),
        locale = vroom::locale(encoding = layout$encoding)),
        error = function(e) omicsImportAbort("The file could not be read as a table.", "omics_import_unreadable"))
    headers <- names(table)
    other <- omicsNonSampleColumns(headers, columns) | omicsStatisticColumns(layout$preamble, length(headers))
    forms <- c(both = "^[+-]?[0-9]{1,3}((\\.[0-9]{3})+,[0-9]+|(,[0-9]{3})+\\.[0-9]+)$",
        repeated = "^[+-]?[0-9]{1,3}((,[0-9]{3}){2,}|(\\.[0-9]{3}){2,})$",
        comma = "^[+-]?[0-9]*,[0-9]+([eE][+-]?[0-9]+)?$",
        dot = "^[+-]?([0-9]+\\.[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$")
    seen <- list()
    plain_comma <- FALSE
    plain_dot <- FALSE
    for (i in which(!other)) {
        cells <- trimws(table[[i]])
        cells <- cells[!is.na(cells) & nzchar(cells)]
        if (!length(cells)) next
        hits <- lapply(forms, grepl, x = cells)
        number <- Reduce(`|`, hits) | grepl("^[+-]?[0-9]+([eE][+-]?[0-9]+)?$", cells)
        if (sum(number) * 2L <= length(cells)) next
        for (form in names(forms)) {
            if (is.null(seen[[form]]) && any(hits[[form]])) {
                seen[[form]] <- list(column = headers[[i]], value = cells[hits[[form]]][[1L]])
            }
        }
        # A mark with anything but three digits after it (or nothing before it) cannot separate thousands.
        thousands <- "^[+-]?[1-9][0-9]{0,2}[.,][0-9]{3}$"
        plain_comma <- plain_comma || any(hits$comma & !grepl(thousands, cells))
        plain_dot <- plain_dot || any(hits$dot & !grepl(thousands, cells))
    }
    holds <- function(x) sprintf("column '%s' holds \"%s\"", omicsImportPrintable(x$column, 80L),
        omicsImportPrintable(x$value, 40L))
    refuse <- function(text) omicsImportAbort(paste(text, "Save the table with a point as the decimal mark and no",
        "thousands separators, then choose it again."), "omics_import_unreadable")
    sentence <- function(x) paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))
    unsure <- function(x) refuse(paste0(sentence(holds(x)), ": it is not clear which mark is the decimal mark and ",
        "which separates thousands, so the file was not read."))
    if (!is.null(seen$both)) unsure(seen$both)
    if (!is.null(seen$repeated)) unsure(seen$repeated)
    if (!is.null(seen$comma) && !is.null(seen$dot)) {
        refuse(sprintf(paste("%s and %s: the file uses both a point and a comma as the decimal mark, so it was",
            "not read."), sentence(holds(seen$dot)), holds(seen$comma)))
    }
    if (!is.null(seen$comma)) {
        if (!plain_comma) unsure(seen$comma)
        return(",")
    }
    # A semicolon file comes from a country that writes decimal commas, where 1.100 is one thousand one hundred.
    if (identical(delim, ";") && !is.null(seen$dot) && !plain_dot) unsure(seen$dot)
    "."
}

#' A number grouped by points, such as 1.234.567, is read as text: such a table is checked cell by cell, and refused
#' when the column can be a sample.
#' @noRd
omicsImportCheckGrouped <- function(data, path, delim, layout, columns) {
    grouped <- any(vapply(data, function(x) {
        is.character(x) && any(grepl("^[+-]?[0-9]{1,3}(\\.[0-9]{3}){2,}$", x, perl = TRUE))
    }, logical(1)))
    if (grouped) omicsImportDecimalMark(path, delim, layout, columns, grouped = TRUE)
    invisible(data)
}

#' The locale a table is read with: its encoding and decimal mark, and no thousands mark.
#' @noRd
omicsImportLocale <- function(encoding, decimal) {
    vroom::locale(encoding = encoding, decimal_mark = decimal, grouping_mark = "")
}

#' Refuse a table that was read as one column.
#' @noRd
omicsImportOneColumnAbort <- function() {
    omicsImportAbort(paste("This file was read as one single column, so its columns could not be told apart.",
        "Save it as tab-separated text ('Text (Tab delimited)' in Excel) and choose that file."),
        "omics_import_unreadable")
}

#' Read a lipid or metabolite feature table: the file check, the layout, then `vroom`, the cells read as missing
#' because they were text (KIT-417) and the sparse columns (KIT-410).
#' @param path The file.
#' @param skip_rows Lines above the column names; 0 lets the layout find an MS-DIAL header.
#' @param columns `msdial` or `lipidsearch`, for the column names that are never samples.
#' @return A list: `data`, `problems` (`omicsImportVroomProblems()`), `decimal` and `preamble`.
#' @noRd
readOmicsImportTable <- function(path, skip_rows = 0, columns = "msdial") {
    omicsImportCheckTextFile(path)
    layout <- omicsImportTextLayout(path)
    skip <- if (skip_rows > 0) skip_rows else layout$skip
    if (is.null(layout$delim) && skip_rows == 0) omicsImportOneColumnAbort()
    checked <- utils::modifyList(layout, list(skip = skip))
    decimal <- omicsImportDecimalMark(path, layout$delim %||% "\t", checked,
        if (identical(columns, "lipidsearch")) "lipidsearch" else "msdial")
    data <- tryCatch(
        vroom::vroom(path, delim = layout$delim %||% "\t", skip = skip, show_col_types = FALSE,
            locale = omicsImportLocale(layout$encoding, decimal)),
        error = function(e) {
            omicsImportAbort("The file could not be read as a table.", "omics_import_unreadable")
        })
    omicsImportCheckGrouped(data, path, layout$delim %||% "\t", checked,
        if (identical(columns, "lipidsearch")) "lipidsearch" else "msdial")
    problems <- omicsImportVroomProblems(data)
    data <- recoverSparseNumericColumns(data, path, skip, decimal = decimal)
    list(data = data, problems = problems, decimal = decimal, preamble = if (skip == layout$skip) layout$preamble else list())
}
