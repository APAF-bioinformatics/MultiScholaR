# Test tooling: a digest of the content of every table in a folder (xlsx sheets, csv, tsv), one line per file.
folder <- commandArgs(TRUE)[[1L]]
for (f in sort(list.files(folder, pattern = "[.](xlsx|csv|tsv|tab)$", recursive = TRUE))) {
    path <- file.path(folder, f)
    value <- tryCatch(if (grepl("xlsx$", f)) lapply(openxlsx::getSheetNames(path), function(s) openxlsx::read.xlsx(path, sheet = s)) else
        readLines(path, warn = FALSE), error = function(e) paste("unreadable", conditionMessage(e)))
    size <- if (is.list(value)) paste(vapply(value, function(x) paste(dim(x), collapse = "x"), ""), collapse = ",") else length(value)
    cat("TABLE", f, "digest", digest::digest(value), "size", size, "\n")
}
