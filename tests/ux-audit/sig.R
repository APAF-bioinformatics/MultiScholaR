# audit: one line per file of a project: relative path, content digest with folders and times replaced, raw digest.
audSig <- function(folder) {
  files <- sort(list.files(folder, recursive = TRUE, all.files = TRUE, full.names = TRUE))
  norm <- normalizePath(folder); parent <- dirname(norm)
  clean <- function(x) {
    for (p in unique(c(norm, folder, parent))) x <- gsub(p, "<ROOT>", x, fixed = TRUE)
    x <- gsub("20[0-9]{2}-[0-9]{2}-[0-9]{2}([ T][0-9:.]+Z?)?( *(UTC|[A-Z]{3,4}))?", "<TIME>", x)
    x <- gsub("20[0-9]{6}[_T]?[0-9]{4,6}", "<TIME>", x); gsub("[0-9]{2}:[0-9]{2}:[0-9]{2}([.][0-9]+)?", "<TIME>", x)
  }
  one <- function(f) tryCatch(switch(tolower(tools::file_ext(f)),
    tsv = , csv = , tab = , txt = , ini = , json = digest::digest(clean(readLines(f, warn = FALSE)), "sha256"),
    xlsx = digest::digest(lapply(readxl::excel_sheets(f), function(s) lapply(suppressMessages(readxl::read_excel(f, s, col_types = "text", col_names = FALSE)), function(v) clean(as.character(v)))), "sha256"),
    "raw-only"), error = function(e) "unreadable")
  if (!length(files)) return(data.frame(file = character(), sig = character(), md5 = character()))
  data.frame(file = clean(substring(files, nchar(folder) + 2L)), sig = vapply(files, one, ""), md5 = unname(tools::md5sum(files)), row.names = NULL)
}
audDiff <- function(a, b, by = "md5") {
  x <- stats::setNames(a[[by]], a$file); y <- stats::setNames(b[[by]], b$file); both <- intersect(names(x), names(y))
  list(gone = setdiff(names(x), names(y)), new = setdiff(names(y), names(x)), changed = both[x[both] != y[both]])
}
