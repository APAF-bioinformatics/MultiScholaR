# KIT-167 B6: gate F7 (section 11, 6.5 "The per-seed rule without a harness change"). Read-only: the
# lifecycle's metrics.tsv must hold a per-unit row of E8a, E8c and E8b for the lifecycle seed's unit,
# each with its call and event counts in `status`. Exit non-zero names the missing row: an
# instrumentation fault that stops the ticket for the owner, not a result.
#
#   Rscript gate-f7.R <metrics.tsv> <lifecycle unit>

K167_F7_FIELDS <- list(e8a = c("calls", "wrong", "events"), e8c = c("n", "right"), e8b = c("n", "called"))

#' @return list(pass, missing, rows): `missing` names each metric without a row or without its counts
k167F7 <- function(path, lifecycle_unit, metrics = names(K167_F7_FIELDS)) {
    m <- if (file.exists(path)) {
        utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "",
                          stringsAsFactors = FALSE)
    } else {
        NULL
    }
    missing <- character()
    for (id in metrics) {
        r <- if (is.null(m)) NULL else m[m$metric == id & m$unit == lifecycle_unit, , drop = FALSE]
        ok <- !is.null(r) && nrow(r) >= 1L && any(vapply(r$status, function(s) {
            parts <- strsplit(strsplit(s, ";", fixed = TRUE)[[1L]], "=", fixed = TRUE)
            got <- vapply(parts, function(p) if (length(p) == 2L && grepl("^[0-9]+$", p[[2L]])) p[[1L]] else NA_character_, "")
            all(K167_F7_FIELDS[[id]] %in% got)
        }, logical(1)))
        if (!ok) missing <- c(missing, id)
    }
    list(pass = length(missing) == 0L, missing = missing)
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE)) >= 2L) {
    a <- commandArgs(trailingOnly = TRUE)
    r <- k167F7(a[[1L]], a[[2L]])
    if (r$pass) {
        cat("F7 pass: E8a, E8c and E8b rows with counts for unit", a[[2L]], "\n")
    } else {
        cat("F7 FAIL: missing", paste(r$missing, collapse = ", "), "for unit", a[[2L]], "\n")
    }
    quit(status = if (r$pass) 0L else 1L)
}
