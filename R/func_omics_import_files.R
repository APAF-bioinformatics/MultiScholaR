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

#' How a text table is laid out: the lines above the column names (an MS-DIAL alignment table has four), the
#' separator of the column names, the text encoding and, with semicolons, the decimal mark.
#' @param path The file.
#' @return A list: `skip`, `header` (the line of column names), `delim` (NULL when the line is one column),
#'   `encoding`, `decimal` and `preamble` (the fields of each line above the names).
#' @noRd
omicsImportTextLayout <- function(path) {
    lines <- readLines(path, warn = FALSE)
    encoding <- "UTF-8"
    # A file that is not UTF-8 is read as Latin-1 (accented letters in names saved by Excel).
    if (!all(validUTF8(lines))) {
        encoding <- "latin1"
        lines <- iconv(lines, "latin1", "UTF-8")
    }
    lines <- sub("^\ufeff", "", lines)
    first <- utils::head(lines, 10L)
    named <- vapply(strsplit(first, "[\t;,]"), function(fields) {
        any(tolower(trimws(gsub('"', "", fields))) %in% c("alignment id", "peak id"))
    }, logical(1))
    skip <- if (any(named)) which(named)[[1L]] - 1L else 0L
    header <- if (length(lines) > skip) lines[[skip + 1L]] else ""
    bare <- gsub('"[^"]*"', "", header)
    count <- function(mark) lengths(regmatches(bare, gregexpr(mark, bare, fixed = TRUE)))
    delim <- if (count("\t") > 0L) {
        "\t"
    } else if (count(";") > count(",")) {
        ";"
    } else if (count(",") > 0L) {
        ","
    }
    decimal <- "."
    if (identical(delim, ";")) {
        cells <- gsub('"', "", unlist(strsplit(utils::head(lines[-seq_len(skip + 1L)], 200L), ";", fixed = TRUE)))
        if (any(grepl("^\\s*-?[0-9]+,[0-9]+([eE][+-]?[0-9]+)?\\s*$", cells)) &&
            !any(grepl("^\\s*-?[0-9]+\\.[0-9]+([eE][+-]?[0-9]+)?\\s*$", cells))) decimal <- ","
    }
    list(skip = skip, header = header, delim = delim, encoding = encoding, decimal = decimal,
        preamble = strsplit(lines[seq_len(skip)], delim %||% "\t", fixed = TRUE))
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
#' @return A list: `data`, `problems` (`omicsImportVroomProblems()`) and `preamble`.
#' @noRd
readOmicsImportTable <- function(path, skip_rows = 0) {
    omicsImportCheckTextFile(path)
    layout <- omicsImportTextLayout(path)
    skip <- if (skip_rows > 0) skip_rows else layout$skip
    if (is.null(layout$delim) && skip_rows == 0) omicsImportOneColumnAbort()
    data <- tryCatch(
        vroom::vroom(path, delim = layout$delim %||% "\t", skip = skip, show_col_types = FALSE,
            locale = vroom::locale(encoding = layout$encoding, decimal_mark = layout$decimal)),
        error = function(e) {
            omicsImportAbort("The file could not be read as a table.", "omics_import_unreadable")
        })
    problems <- omicsImportVroomProblems(data)
    data <- recoverSparseNumericColumns(data, path, skip, decimal = layout$decimal)
    list(data = data, problems = problems, preamble = if (skip == layout$skip) layout$preamble else list())
}
