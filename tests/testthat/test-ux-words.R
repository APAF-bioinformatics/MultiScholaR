# Words that a reader of the app cannot be expected to know must not stand in any text the app shows or writes
# (page texts, notices, progress texts, refusals, report and study_parameters sentences). Every text in the R code
# and in the reports' prose is read; a text that keeps such a word is listed, with the reason, in
# tests/testdata/ux-words-allowed.tsv.

uxWordsForbidden <- paste0("\\bS4\\b|[Rr]egex|\\[OK\\]|\\[WAITING\\]|\\b[Nn]ative\\b|[Pp]ointer|[Ll]egacy|",
    "[Hh]ydrat|[Cc]heckpoint|\\b[Cc]ommit(s|ted|ting)?\\b|\\b(VAL|KIT|PERF|CORE|TRX)-?[0-9]+|\\b[PGDSFT][0-9]?-[0-9]+\\b")

# Calls whose text goes to the console or the log, not to a page or a file a user reads.
uxWordsConsole <- c("message", "cat", "messageFn", "catFn", "reportMemoryDelta", "logInfo", "logInfoFn", "logErrorFn",
    "logWarnFn", "log_info", "log_warn", "log_debug", "log_error", "log_trace", "debugMessage")

# The checks of the saved-session store: they fire when a stored file, a worker's answer or an argument between parts of
# the app is not as written, and name the store's parts for a bug report. A refusal a user can meet in ordinary use (a
# running action, a missing package, a folder that cannot be written, a session file that cannot be read) is in plain words.
uxWordsStore <- "utils_workflow_(saved_|dia_|execution|operations)"

#' The string constants of one R file that hold a forbidden word, with the calls around each (innermost first).
uxWordsStrings <- function(file) {
    if (!any(grepl(uxWordsForbidden, readLines(file, warn = FALSE), perl = TRUE))) return(NULL)
    pd <- utils::getParseData(parse(file, keep.source = TRUE), includeText = TRUE)
    strings <- pd[pd$token == "STR_CONST" & grepl(uxWordsForbidden, pd$text, perl = TRUE), ]
    if (!nrow(strings)) return(NULL)
    up <- integer(max(pd$id))
    up[pd$id] <- pd$parent
    children <- split(seq_len(nrow(pd)), pd$parent)
    do.call(rbind, lapply(seq_len(nrow(strings)), function(i) {
        raw <- strings$text[i]
        if (startsWith(raw, "[")) raw <- utils::getParseText(pd, strings$id[i])
        value <- tryCatch(eval(parse(text = raw)), error = function(e) raw)
        value <- gsub("\\s+", " ", value)
        # a single word without a space is a name in the code, not a sentence
        if (!grepl(uxWordsForbidden, value, perl = TRUE) ||
            !(grepl(" ", trimws(value)) || grepl("\\[(OK|WAITING)\\]", value))) return(NULL)
        id <- strings$parent[i]
        calls <- character()
        while (id > 0 && length(calls) < 4L) {
            kids <- pd[children[[as.character(id)]], ]
            expressions <- kids$id[kids$token == "expr"]
            if (any(kids$token == "'('") && length(expressions)) {
                head <- pd[children[[as.character(expressions[1L])]], ]
                name <- head$text[head$token == "SYMBOL_FUNCTION_CALL"]
                if (length(name)) calls <- c(calls, name[1L])
            }
            id <- up[id]
        }
        data.frame(file = basename(file), line = strings$line1[i], calls = paste(calls, collapse = " "), text = value)
    }))
}

#' The prose of one report template (outside code chunks and comments) that holds a forbidden word.
uxWordsProse <- function(file) {
    lines <- readLines(file, warn = FALSE)
    chunk <- cumsum(startsWith(lines, "```")) %% 2L == 1L | startsWith(lines, "```")
    lines[chunk] <- ""
    text <- gsub("<!--.*?-->", "", paste(lines, collapse = "\n"), perl = TRUE)
    lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
    hit <- grep(uxWordsForbidden, lines, perl = TRUE)
    if (length(hit)) data.frame(file = basename(file), line = hit, calls = "", text = gsub("\\s+", " ", lines[hit]))
}

#' The strings of one report's R code chunks: what cat() writes there is part of the document.
uxWordsChunks <- function(file) {
    lines <- readLines(file, warn = FALSE)
    fence <- grepl("^\\s*```", lines)
    script <- tempfile(fileext = ".R")
    writeLines(ifelse(cumsum(fence) %% 2L == 1L & !fence, lines, ""), script)
    found <- uxWordsStrings(script)
    if (!is.null(found)) found$file <- basename(file)
    found
}

uxWordsFound <- function(root) {
    reports <- list.files(file.path(root, "inst", "reports"), "[.][Rr]md$", full.names = TRUE, recursive = TRUE)
    found <- do.call(rbind, c(
        lapply(list.files(file.path(root, "R"), "[.][Rr]$", full.names = TRUE), uxWordsStrings),
        lapply(reports, uxWordsProse), lapply(reports, uxWordsChunks)))
    calls <- strsplit(found$calls, " ", fixed = TRUE)
    console <- mapply(function(x, report) any(x %in% setdiff(uxWordsConsole, if (report) "cat")), calls,
        grepl("[.][Rr]md$", found$file))
    store <- vapply(calls, function(x) identical(x[1L], "cli_abort"), logical(1)) & grepl(uxWordsStore, found$file)
    found[!console & !store, ]
}

test_that("no text the app shows or writes holds an internal word, unless it is listed with its reason", {
    root <- testthat::test_path("..", "..")
    skip_if_not(dir.exists(file.path(root, "R")), "the package sources are not here")
    allowed <- utils::read.delim(testthat::test_path("..", "testdata", "ux-words-allowed.tsv"), quote = "",
        colClasses = "character")
    expect_true(all(nzchar(allowed$why)))
    found <- uxWordsFound(root)
    listed <- vapply(seq_len(nrow(found)), function(i) {
        any(allowed$file == found$file[i] & startsWith(found$text[i], allowed$start))
    }, logical(1))
    expect_identical(sprintf("%s:%d %s", found$file, found$line, found$text)[!listed], character())
})
