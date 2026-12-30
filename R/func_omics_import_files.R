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
        refuse(sprintf(paste("%s is not a text table, so it was not read. Choose a tab-separated or comma-separated",
            "text file or an Excel workbook (.xlsx)."),
            omicsImportPrintable(basename(path))))
    }
    if (all(codes %in% c(9L, 10L, 13L, 32L)) && length(codes) == file.size(path)) refuse(empty)
    invisible(TRUE)
}

#' What the whole file holds that decides how it is read, without keeping it in memory: bytes above ASCII, a comma
#' between two digits, a quote; and, when there are bytes above ASCII, whether it is UTF-8.
#' @noRd
omicsImportScanBytes <- function(path, chunk = 4194304L) {
    found <- list(high = FALSE, comma = FALSE, quote = FALSE, undefined = FALSE)
    connection <- gzfile(path, "rb")
    tail <- raw()
    repeat {
        bytes <- readBin(connection, "raw", n = chunk)
        if (!length(bytes)) break
        if (!found$high) found$high <- any(bytes >= as.raw(128L))
        # The five bytes Windows-1252 gives no letter.
        if (!found$undefined && found$high) found$undefined <- any(bytes %in% as.raw(c(129L, 141L, 143L, 144L, 157L)))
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
    found$utf8_letters <- FALSE
    if (found$high) {
        connection <- file(path, "r")
        repeat {
            lines <- readLines(connection, n = 100000L, warn = FALSE)
            if (!length(lines)) break
            valid <- validUTF8(lines)
            if (!all(valid)) found$utf8 <- FALSE
            # UTF-8 letters (two bytes: accented Latin or Greek; three bytes starting E2: dashes, quotes, symbols
            # such as the euro, trade mark, subscripts and comparison signs) beside bytes that are not UTF-8.
            if (!found$utf8_letters) {
                found$utf8_letters <- any(grepl(
                    "[\xc2\xc3\xce\xcf][\x80-\xbf]|\xe2[\x80-\x8f][\x80-\xbf]", lines,
                    useBytes = TRUE, perl = TRUE))
            }
            if (!found$utf8 && found$utf8_letters) break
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
    if (!scan$utf8 && scan$utf8_letters) {
        omicsImportAbort(paste("This file mixes two text encodings (some letters are UTF-8 and some are not), so it was",
            "not read. Save it again as UTF-8 and choose it."), "omics_import_unreadable")
    }
    # A file that is not UTF-8 is read as Windows-1252 (accented letters, dashes and quotes in names saved by Excel),
    # or as Latin-1 when it holds a byte Windows-1252 gives no letter.
    encoding <- if (scan$utf8) "UTF-8" else if (scan$undefined) "latin1" else "windows-1252"
    lines <- readLines(path, n = 50L, warn = FALSE)
    if (!scan$utf8) lines <- iconv(lines, encoding, "UTF-8")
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

#' The decimal mark of a table, decided over every cell of the file, never guessed. Only number columns that can be
#' samples settle it; a column is a number column when more than half of its filled cells are numbers written one way or
#' another. A comma or a point that could also separate thousands refuses the file, and so does a file that uses both as
#' the decimal mark. Commas that can only separate thousands (1,234,567 or 1,234.5), with nothing in the file that says
#' otherwise, are read as thousands marks.
#' Columns left out by their names never refuse the file and never change how a sample column is read; their commas
#' decide the mark only when no sample column has a mark at all, so that they can still be ticked.
#' @param path The file. @param delim Its separator (NULL: `vroom` finds it). @param layout `omicsImportTextLayout()`.
#' @param columns The layout for `omicsNonSampleColumns()`. @param force Look even where nothing in the bytes asks to.
#' @return A list: `looked` (whether the cells were looked through); `mark` (`"."` or `","`); `grouped`, the positions of the columns whose commas separate thousands;
#'   `unread`, the positions of left-out columns to be kept as text; `notes` (`omicsImportNumberNotes()`), the columns
#'   the page asks the user to check; `marks`, where one column's numbers decide how another's are read: `by`, those
#'   columns, `columns` and `value`, the ones decided for. An `omics_import_unreadable` error naming a column and a value.
#' @noRd
omicsImportDecimalMark <- function(path, delim, layout, columns, force = FALSE) {
    result <- list(looked = FALSE, mark = ".", grouped = integer(), unread = integer(),
        notes = omicsImportNumberNotes())
    scan <- layout$scan
    # With commas as the separator, a comma inside a cell needs quotes.
    if (!(force || identical(delim, ";") || (scan$comma && (!identical(delim, ",") || scan$quote)))) return(result)
    table <- tryCatch(vroom::vroom(path, delim = delim, skip = layout$skip, altrep = FALSE, progress = FALSE,
        show_col_types = FALSE, col_types = vroom::cols(.default = vroom::col_character()),
        locale = vroom::locale(encoding = layout$encoding)),
        error = function(e) omicsImportAbort("The file could not be read as a table.", "omics_import_unreadable"))
    result$looked <- TRUE
    headers <- names(table)
    other <- omicsNonSampleColumns(headers, columns) | omicsStatisticColumns(layout$preamble, length(headers))
    if (columns == "msdial" && isStandardMafLayout(headers)) {
        other <- other | tolower(headers) %in% METABOLIGHTS_MAF_ANNOTATION_COLUMNS
    }
    found <- lapply(seq_along(headers), function(i) omicsImportColumnMarks(table[[i]], headers[[i]]))
    samples <- found[!other]
    first <- function(kind, among = samples) {
        for (column in among) if (!is.null(column$seen[[kind]])) return(column$seen[[kind]])
        NULL
    }
    holds <- function(x) sprintf("column '%s' holds \"%s\"", omicsImportPrintable(x$column, 80L),
        omicsImportPrintable(x$value, 40L))
    sentence <- function(x) paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))
    refuse <- function(text, named) omicsImportAbort(paste(text, sprintf(paste("If %s is not a sample, remove it from",
        "the file. Otherwise save the table with a point as the decimal mark and no thousands separators. Then choose",
        "the file again."), paste(sprintf("column '%s'", omicsImportPrintable(unique(named), 80L)),
        collapse = " or "))), "omics_import_unreadable")
    unsure <- function(x) refuse(paste0(sentence(holds(x)), ": it is not clear which mark is the decimal mark and ",
        "which separates thousands, so the file was not read."), x$column)
    both_marks <- function(x, y, what) refuse(sprintf("%s and %s: the file uses %s, so it was not read.",
        sentence(holds(x)), holds(y), what), c(x$column, y$column))
    # Points that separate thousands (1.234,5 or 1.234.567) are not read.
    for (kind in c("point_both", "point_repeated")) if (!is.null(first(kind))) unsure(first(kind))
    thousands <- first("comma_both") %||% first("comma_repeated")
    if (!is.null(thousands) && !is.null(first("plain_comma"))) {
        both_marks(first("plain_comma"), thousands, "a comma both as the decimal mark and between thousands")
    }
    comma <- if (is.null(thousands)) first("comma")
    dot <- first("dot")
    if (!is.null(comma) && !is.null(dot)) {
        if (!is.null(first("plain_comma"))) both_marks(dot, comma, "both a point and a comma as the decimal mark")
        refuse(sprintf(paste("%s and %s: a point is used as the decimal mark, and it is not clear whether the comma is",
            "a second decimal mark or separates thousands, so the file was not read."), sentence(holds(dot)),
            holds(comma)), c(dot$column, comma$column))
    }
    # A semicolon file comes from a country that writes decimal commas, where 1.100 is one thousand one hundred. A
    # number such as 1,234.5 shows that the point is the decimal mark.
    plain_dot <- !is.null(first("plain_dot")) || !is.null(first("comma_both"))
    if (identical(delim, ";") && !is.null(dot) && !plain_dot) unsure(dot)
    if (!is.null(comma)) {
        if (is.null(first("plain_comma"))) unsure(comma)
        result$mark <- ","
    } else if (is.null(thousands) && is.null(dot) && !is.null(first("plain_comma", found[other])) &&
        is.null(first("dot", found[other]))) {
        result$mark <- ","
    }
    has <- function(x, kinds) any(kinds %in% names(x$seen))
    # The columns whose own numbers say how the mark is meant, and those whose numbers could be read either way.
    marks <- function(shows, open) {
        by <- headers[vapply(found, shows, logical(1))]
        left <- which(vapply(found, open, logical(1)))
        if (length(by) && length(left)) {
            list(by = by, columns = headers[left],
                value = vapply(found[left], function(x) x$seen[[1L]]$value, character(1)))
        }
    }
    if (!is.null(thousands)) {
        grouped <- c("comma_both", "comma_repeated")
        result$grouped <- which(vapply(found, function(x) {
            !has(x, "plain_comma") && has(x, c("comma", grouped))
        }, logical(1)))
        result$marks <- marks(function(x) has(x, grouped) && !has(x, "plain_comma"),
            function(x) has(x, "comma") && !has(x, c("plain_comma", grouped)))
    } else if (identical(result$mark, ",")) {
        result$marks <- marks(function(x) has(x, "plain_comma"),
            function(x) has(x, "comma") && !has(x, "plain_comma"))
    } else if (identical(delim, ";")) {
        result$marks <- marks(function(x) has(x, c("plain_dot", "comma_both")),
            function(x) has(x, "dot") && !has(x, c("plain_dot", "comma_both")))
    }
    note <- function(kind, seen, among) {
        rows <- lapply(among, function(i) {
            value <- Reduce(function(a, b) a %||% b, lapply(seen, function(form) found[[i]]$seen[[form]]$value), NULL)
            if (!is.null(value)) omicsImportNumberNotes(kind, headers[[i]], value)
        })
        result$notes <<- do.call(rbind, c(list(result$notes), rows))
    }
    if (identical(delim, ";") && identical(result$mark, ".") && !plain_dot) {
        result$unread <- which(other & vapply(found, function(x) {
            has(x, "dot") && !has(x, "plain_dot")
        }, logical(1)))
        note("unread", "dot", result$unread)
    }
    # Every mark of these columns could also separate thousands: the page names them for the user to check.
    if (!is.null(thousands)) note("grouped", c("comma", "comma_repeated", "comma_both"), result$grouped)
    if (identical(result$mark, ",")) {
        note("comma", "comma", which(vapply(found, function(x) {
            has(x, "comma") && !has(x, "plain_comma")
        }, logical(1))))
    }
    # A point that could separate thousands was read as a decimal. Beside decimal commas only a left-out column can hold
    # one, and it can still be ticked or picked by a name pattern. The page shows the line for ticked columns only.
    points <- which(vapply(found, function(x) has(x, "dot") && !has(x, "plain_dot"), logical(1)))
    note("point", "dot", setdiff(if (identical(result$mark, ",")) intersect(points, which(other)) else points,
        result$unread))
    result
}

#' How the numbers of one text column are written: for each way found, the column and its first such value. Empty for a
#' column that is not a number column.
#' @noRd
omicsImportColumnMarks <- function(values, column) {
    # `vroom` has trimmed the cells already; a second pass over millions of them takes seconds.
    cells <- values[!is.na(values) & nzchar(values)]
    forms <- c(point_both = "^[+-]?[0-9]{1,3}(\\.[0-9]{3})+,[0-9]+$",
        comma_both = "^[+-]?[1-9][0-9]{0,2}(,[0-9]{3})+\\.[0-9]*$",
        point_repeated = "^[+-]?[0-9]{1,3}(\\.[0-9]{3}){2,}$",
        comma_repeated = "^[+-]?[1-9][0-9]{0,2}(,[0-9]{3}){2,}$",
        comma = "^[+-]?[0-9]*,[0-9]+([eE][+-]?[0-9]+)?$",
        dot = "^[+-]?([0-9]+\\.[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$")
    if (!length(cells)) return(list(seen = list()))
    # A form is searched only where its marks occur at all: the files can hold millions of cells.
    has <- c(point = any(grepl(".", cells, fixed = TRUE)), comma = any(grepl(",", cells, fixed = TRUE)))
    wanted <- list(point_both = c("point", "comma"), comma_both = c("point", "comma"), point_repeated = "point",
        comma_repeated = "comma", comma = "comma", dot = "point")
    hits <- Map(function(form, marks) {
        if (all(has[marks])) grepl(form, cells, perl = TRUE) else logical(length(cells))
    }, forms, wanted[names(forms)])
    number <- Reduce(`|`, hits) | grepl("^[+-]?[0-9]+([eE][+-]?[0-9]+)?$", cells, perl = TRUE)
    if (sum(number) * 2L <= length(cells)) return(list(seen = list()))
    # A mark with anything but three digits after it (or nothing before it) cannot separate thousands.
    shape <- grepl("^[+-]?[1-9][0-9]{0,2}[.,][0-9]{3}$", cells, perl = TRUE)
    hits$plain_comma <- hits$comma & !shape
    hits$plain_dot <- hits$dot & !shape
    seen <- lapply(Filter(any, hits), function(hit) list(column = column, value = cells[hit][[1L]]))
    list(seen = seen)
}

#' The columns the page asks the user to check: `kind` (`comma` or `point`: the mark could also separate thousands;
#' `grouped`: commas taken out as thousands marks; `unread`: a left-out column kept as text; `spaced`: a space or
#' apostrophe separates thousands), `column` and an example `value`.
#' @noRd
omicsImportNumberNotes <- function(kind = character(), column = character(), value = character()) {
    data.frame(kind = rep_len(kind, length(column)), column = column, value = value, stringsAsFactors = FALSE)
}

#' Number columns whose thousands are separated by a space, a no-break space or an apostrophe: they are read as text,
#' so they are named instead of dropped without a word.
#' @param data The table read. @param columns The layout for `omicsNonSampleColumns()`.
#' @noRd
omicsImportSpacedNumbers <- function(data, columns) {
    spaced <- "^[+-]?[0-9]{1,3}([ '\u00a0\u2009\u202f\u2019][0-9]{3})+([.,][0-9]+)?$"
    rows <- lapply(which(!omicsNonSampleColumns(names(data), columns)), function(i) {
        if (!is.character(data[[i]])) return(NULL)
        cells <- trimws(data[[i]])
        cells <- cells[!is.na(cells) & nzchar(cells)]
        marked <- grepl(spaced, cells)
        if (!any(marked)) return(NULL)
        number <- marked | grepl("^[+-]?[0-9]+([.,][0-9]+)?$", cells)
        if (sum(number) * 2L <= length(cells)) return(NULL)
        omicsImportNumberNotes("spaced", names(data)[[i]], cells[marked][[1L]])
    })
    do.call(rbind, c(list(omicsImportNumberNotes()), rows))
}

#' Read the columns whose commas separate thousands as numbers: they were read as text, their commas are taken out.
#' @noRd
omicsImportUngroup <- function(data, positions) {
    for (i in positions) {
        if (!is.character(data[[i]])) next
        cells <- gsub(",", "", trimws(data[[i]]), fixed = TRUE)
        filled <- !is.na(cells) & nzchar(cells)
        data[[i]] <- if (all(omicsImportNumberCells(cells[filled]))) suppressWarnings(as.numeric(cells)) else cells
    }
    data
}

#' Whether every number of a column could be a number with a point between thousands, read as a decimal: below 1000,
#' and either whole (25.000 is read as 25) or from 1 up with at most three decimals. One other number settles it.
#' @noRd
omicsImportCouldBeThousands <- function(values) {
    values <- values[is.finite(values)]
    # The size alone settles most columns of a large table.
    length(values) > 0L && max(abs(values)) < 1000 && all(abs(values * 1000 - round(values * 1000)) < 1e-6 &
        (values == round(values) | abs(values) >= 1))
}

#' The point notes of a table whose cells were not looked through (no comma in its numbers), decided column by column:
#' only a column's own numbers say whether it is looked at, and only its own cells whether it is named. Number columns
#' that could hold thousands are read again as text; columns read as text are looked at as they are.
#' @noRd
omicsImportPointNotes <- function(data, path, delim, layout) {
    headers <- names(data)
    cells <- vector("list", length(headers))
    text <- which(vapply(data, is.character, logical(1)))
    cells[text] <- lapply(text, function(i) data[[i]])
    again <- which(vapply(data, function(x) is.numeric(x) && omicsImportCouldBeThousands(x), logical(1)))
    # 25.000 and 3.000 are whole numbers once read, so the bytes are asked whether any number was written so.
    if (length(again) && omicsImportHasThreeDecimals(path)) {
        types <- rep("-", length(headers))
        types[again] <- "c"
        cells[again] <- as.list(vroom::vroom(path, delim = delim, skip = layout$skip, altrep = FALSE,
            progress = FALSE, show_col_types = FALSE, col_types = paste(types, collapse = ""),
            locale = vroom::locale(encoding = layout$encoding)))
    }
    rows <- lapply(which(!vapply(cells, is.null, logical(1))), function(i) {
        seen <- omicsImportColumnMarks(cells[[i]], headers[[i]])$seen
        if (!is.null(seen$dot) && is.null(seen$plain_dot)) {
            omicsImportNumberNotes("point", headers[[i]], seen$dot$value)
        }
    })
    do.call(rbind, c(list(omicsImportNumberNotes()), rows))
}

#' What is left to do with a table after it is read: refuse points that separate thousands (1.234.567 is read as text),
#' and collect the columns the page asks the user to check.
#' @param data The table. @param decimal `omicsImportDecimalMark()`.
#' @return The notes (`omicsImportNumberNotes()`).
#' @noRd
omicsImportCheckNumbers <- function(data, path, delim, layout, columns, decimal) {
    repeated <- any(vapply(data, function(x) {
        is.character(x) && any(grepl("^[+-]?[0-9]{1,3}(\\.[0-9]{3}){2,}$", x, perl = TRUE))
    }, logical(1)))
    notes <- if (repeated) {
        omicsImportDecimalMark(path, delim, layout, columns, force = TRUE)$notes
    } else if (decimal$looked) {
        decimal$notes
    } else {
        omicsImportPointNotes(data, path, delim, layout)
    }
    rbind(notes, omicsImportSpacedNumbers(data, columns))
}

#' Whether the file holds a digit, a point and three digits anywhere.
#' @noRd
omicsImportHasThreeDecimals <- function(path, chunk = 4194304L) {
    connection <- gzfile(path, "rb")
    on.exit(close(connection))
    tail <- raw()
    repeat {
        bytes <- readBin(connection, "raw", n = chunk)
        if (!length(bytes)) return(FALSE)
        joined <- c(tail, bytes)
        if (length(grepRaw(".", joined, fixed = TRUE)) && length(grepRaw("[0-9]\\.[0-9]{3}", joined))) return(TRUE)
        tail <- utils::tail(bytes, 16L)
    }
}

#' The column types of a read: guessed, except text for the columns named by position.
#' @noRd
omicsImportColumnTypes <- function(path, delim, skip, encoding, text) {
    if (!length(text)) return(NULL)
    types <- rep("?", ncol(vroom::vroom(path, delim = delim, skip = skip, n_max = 0L, show_col_types = FALSE,
        progress = FALSE, locale = vroom::locale(encoding = encoding))))
    types[text] <- "c"
    paste(types, collapse = "")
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

#' Identifiers and names are labels. Where the read made anything but text (numbers, TRUE/FALSE, dates, times) of such
#' a column, it is read again as the text written in the file, so that 1.10 and 1.1, or two long identifiers, stay two features. Cells read as missing
#' stay missing.
#' @param data The table read from `path`, or one that may no longer match it (then it is returned as it is).
#' @param columns The identifier and annotation columns; absent ones are ignored.
#' @param skip_rows As for `readOmicsImportTable()`.
#' @noRd
omicsImportIdsAsWritten <- function(data, path, columns, skip_rows = 0L) {
    columns <- intersect(as.character(unlist(columns)), names(data))
    typed <- columns[vapply(columns, function(x) !is.character(data[[x]]) && !is.factor(data[[x]]), logical(1))]
    if (!length(typed) || !omicsImportScalarString(path) || !file.exists(path)) return(data)
    path <- omicsImportAsText(path)
    layout <- omicsImportTextLayout(path)
    delim <- attr(data, "spec")$delim %||% layout$delim %||% "\t"
    read <- function(...) {
        vroom::vroom(path, delim = delim, skip = if (skip_rows > 0) skip_rows else layout$skip, altrep = FALSE,
            progress = FALSE, show_col_types = FALSE, col_types = vroom::cols(.default = vroom::col_character()),
            locale = vroom::locale(encoding = layout$encoding), ...)
    }
    positions <- match(typed, names(read(n_max = 0L)))
    if (anyNA(positions)) return(data)
    text <- read(col_select = dplyr::all_of(sort(positions)))
    if (nrow(text) != nrow(data)) return(data)
    for (i in seq_along(typed)) {
        written <- text[[match(positions[[i]], sort(positions))]]
        written[is.na(data[[typed[[i]]]])] <- NA_character_
        data[[typed[[i]]]] <- written
    }
    data
}

#' A reader's result with the columns it gave as text also kept as they were read: the page's preview works on the
#' table as read, and the columns finally chosen are converted when the table is checked and imported.
#' @noRd
omicsImportKeepAsRead <- function(result, read) {
    changed <- names(read)[!vapply(names(read), function(x) identical(read[[x]], result$data[[x]]), logical(1))]
    # An attribute, so that the readers' results have the same elements as before.
    if (length(changed)) attr(result, "ids_as_read") <- read[changed]
    result
}

#' Read a lipid or metabolite feature table: the file check, the layout, then `vroom`, the cells read as missing
#' because they were text (KIT-417) and the sparse columns (KIT-410).
#' @param path The file.
#' @param skip_rows Lines above the column names; 0 lets the layout find an MS-DIAL header.
#' @param columns `msdial` or `lipidsearch`, for the column names that are never samples.
#' @return A list: `data`, `problems` (`omicsImportVroomProblems()`), `decimal`, `preamble` and `number_notes`.
#' @noRd
readOmicsImportTable <- function(path, skip_rows = 0, columns = "msdial") {
    path <- omicsImportAsText(path)
    layout <- omicsImportTextLayout(path)
    skip <- if (skip_rows > 0) skip_rows else layout$skip
    if (is.null(layout$delim) && skip_rows == 0) omicsImportOneColumnAbort()
    checked <- utils::modifyList(layout, list(skip = skip))
    decimal <- omicsImportDecimalMark(path, layout$delim %||% "\t", checked,
        columns)
    data <- tryCatch(
        vroom::vroom(path, delim = layout$delim %||% "\t", skip = skip, show_col_types = FALSE,
            col_types = omicsImportColumnTypes(path, layout$delim %||% "\t", skip, layout$encoding,
                c(decimal$grouped, decimal$unread)),
            locale = omicsImportLocale(layout$encoding, decimal$mark)),
        error = function(e) {
            omicsImportAbort("The file could not be read as a table.", "omics_import_unreadable")
        })
    problems <- omicsImportVroomProblems(data)
    data <- recoverSparseNumericColumns(data, path, skip, decimal = decimal$mark)
    data <- omicsImportUngroup(data, decimal$grouped)
    list(data = data, problems = problems, decimal = decimal$mark, preamble = if (skip == layout$skip) layout$preamble else list(),
        number_notes = omicsImportCheckNumbers(data, path, layout$delim %||% "\t", checked, columns, decimal),
        number_marks = decimal$marks)
}
