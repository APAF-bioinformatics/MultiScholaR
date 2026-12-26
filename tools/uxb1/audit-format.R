# Independent check: which design files count as the session's own. Made-up values only. One line per case.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = FALSE))
cat("AUDIT vroom", as.character(packageVersion("vroom")), "| has the new comparison:", exists("diaNativeComparedDesigns"), "\n")
folder <- tempfile("design"); dir.create(folder)
file <- file.path(folder, "design_matrix.tab")
writeLines("groupKO-groupWT", file.path(folder, "contrast_strings.tab"))
writeLines(c("Run\tx", "a\t1"), file.path(folder, "data_cln.tab"))
frame <- function(column, text) {
  n <- length(text)
  out <- data.frame(Run = sprintf("s%03d", seq_len(n)), group = rep_len(c("KO", "WT"), n), factor1 = rep_len(c("KO", "WT"), n),
    factor2 = NA, factor3 = NA, batch = NA, replicates = (seq_len(n) + 1L) %/% 2L, tech_reps = NA)
  out[[column]] <- text
  out$tech_rep_group <- paste(out$group, out$replicates, sep = "_")
  out
}
put <- function(design, quote = FALSE, eol = "\n") {
  con <- base::file(file, "wb"); on.exit(close(con))
  utils::write.table(design, con, sep = "\t", row.names = FALSE, quote = quote, eol = eol)
}
# as v0.9.2 reads a design folder, then stored in a session file and read again
old_read <- function() {
  table <- suppressWarnings(vroom::vroom(file, show_col_types = FALSE))
  table[] <- lapply(table, function(x) unserialize(serialize(x[seq_along(x)], NULL)))
  table$tech_rep_group <- paste(table$group, table$replicates, sep = "_")
  table
}
verdict <- function(view) {
  norecord <- tryCatch(diaNativeDesignDifference(view, folder), error = function(e) paste("ERROR", conditionMessage(e)))
  if (length(norecord)) paste("refused:", paste(norecord, collapse = " and ")) else "opens"
}
with_record <- function(view, recorded) {
  view$project_inputs <- recorded
  tryCatch({ assertDIASessionDesignCurrent(view, folder); "opens" }, error = function(e) paste("refused:",
    substr(conditionMessage(e), 1L, 60L)))
}
class_of <- function(x) paste(class(x), collapse = "/")
short <- function(x) paste(utils::head(ifelse(is.na(x), "<NA>", x), 6L), collapse = ",")

# 1. The file is untouched since v0.9.2 read it: every line has to say "opens".
many <- function(value, at, n = 150L) { x <- sprintf("%.1f", seq_len(n)); x[at] <- value; x }
untouched <- list(
  "1.0" = c("1.0", "2.0", "1.0", "2.0"), "0.50" = c("0.50", "1.25", "0.50", "1.25"),
  "100000" = c("100000", "250000", "100000", "250000"), "T/F" = c("T", "F", "T", "F"),
  "t true mixed" = c("T", "TRUE", "true", "False"), "01" = c("01", "02", "01", "02"),
  "0/1" = c("0", "1", "0", "1"), "number with an empty cell" = c("1.0", "", "2.0", "3.0"),
  "number with NA" = c("1.0", "NA", "2.0", "3.0"), "NaN" = c("1.0", "NaN", "2.0", "3.0"),
  "Inf" = c("1.0", "Inf", "2.0", "3.0"), "N/A" = c("1.0", "N/A", "2.0", "3.0"),
  "one word among numbers" = c("1.0", "low", "2.0", "3.0"), "minus" = c("-1.50", "+2.0", "-3", "4"),
  "thousands" = c("1,000", "2,500", "1,000", "2,500"), "decimal comma" = c("1,5", "2,5", "1,5", "2,5"),
  "percent" = c("5%", "10%", "5%", "10%"), "exponent" = c("1E5", "2e-3", "1E5", "2e-3"),
  "16 digits" = c("0.1234567890123456", "1.0000000000000002", "0.3", "0.1"),
  "18 digits" = c("123456789012345678", "123456789012345679", "3", "4"), "hex" = c("0x10", "0x20", "0x10", "0x20"),
  "spaces around" = c(" 1.0", "2.0 ", "1.0", "2.0"), "small" = c("0.00001", "0.00002", "0.00001", "0.00002"),
  "date" = c("2026-01-05", "2026-01-06", "2026-01-05", "2026-01-06"),
  "date with slashes" = c("2026/01/05", "2026/01/06", "2026/01/05", "2026/01/06"),
  "short date" = c("2026-1-5", "2026-1-6", "2026-1-5", "2026-1-6"),
  "day first" = c("05/01/2026", "06/01/2026", "05/01/2026", "06/01/2026"),
  "8 digits" = c("20260105", "20260106", "20260105", "20260106"),
  "date with an empty cell" = c("2026-01-05", "", "2026-01-05", "2026-01-06"),
  "time" = c("10:30", "14:15", "10:30", "14:15"), "time with seconds" = c("10:30:00", "14:15:30", "10:30:00", "14:15:30"),
  "time am/pm" = c("10:30 AM", "2:15 PM", "10:30 AM", "2:15 PM"), "ratio" = c("1:10", "1:20", "1:10", "1:20"),
  "date and time" = c("2026-01-05 10:30", "2026-01-06 14:15", "2026-01-05 10:30", "2026-01-06 14:15"),
  "date and time ISO" = c("2026-01-05T10:30:00Z", "2026-01-06T14:15:00Z", "2026-01-05T10:30:00Z", "2026-01-06T14:15:00Z"),
  "date and time, zone" = c("2026-01-05T10:30:00+11:00", "2026-01-06T14:15:00+11:00", "2026-01-05T10:30:00+11:00", "2026-01-06T14:15:00+11:00"),
  "date and time, midnight among them" = c("2026-01-05 00:00", "2026-01-06 14:15", "2026-01-05 00:00", "2026-01-06 14:15"),
  "date and time, fractions" = c("2026-01-05 10:30:00.25", "2026-01-06 14:15:00.5", "2026-01-05 10:30:00.25", "2026-01-06 14:15:00.5"),
  "letters" = c("Pr\u00e9", "\u00b5g", "Pr\u00e9", "\u00b5g"),
  "150 samples" = many("7.0", 7L), "150 samples, word in the last row" = many("low", 150L),
  "150 samples, word in row 117" = many("low", 117L), "150 samples, only the last has a value" = c(rep("", 149L), "3.0"),
  "150 samples, only row 73 has a value" = replace(rep("", 150L), 73L, "3.0"))
for (name in names(untouched)) for (column in c("x", "factor2", "batch")) {
  design <- frame(column, untouched[[name]])
  put(design)
  view <- list(design_matrix = old_read())
  read <- view$design_matrix[[column]]
  result <- verdict(view)
  # the rows written in another order (the Design page sorts, a spreadsheet can too)
  put(design[rev(seq_len(nrow(design))), ])
  turned <- verdict(view)
  put(design, quote = TRUE, eol = "\r\n")
  quoted <- verdict(view)
  if (column == "x" || !identical(result, "opens") || !identical(turned, "opens") || !identical(quoted, "opens")) {
    cat(sprintf("AUDIT untouched | %s | %s | %s | read as %s: %s | %s | rows turned round: %s | quotes, Windows line ends: %s\n",
      name, column, short(untouched[[name]]), class_of(read), short(as.character(read)), result, turned, quoted))
  }
}
# replicates written with a decimal, in every replicate-derived place
design <- frame("x", rep("a", 4L)); design$replicates <- sprintf("%.1f", design$replicates)
design$tech_rep_group <- paste(design$group, design$replicates, sep = "_"); put(design)
cat("AUDIT untouched | replicates 1.0 |", verdict(list(design_matrix = old_read())), "\n")

# 2. The file was changed after the session: what still counts as the same.
changed <- list(
  "replicate label 01" = list(c("1", "2", "1", "2"), c("01", "02", "01", "02")),
  "1 to 1.0 in every row" = list(c("1", "2", "1", "2"), c("1.0", "2.0", "1.0", "2.0")),
  "one of the 1 becomes 1.0" = list(c("1", "1", "2", "2"), c("1", "1.0", "2", "2")),
  "12 becomes 1,2" = list(c("12", "3", "12", "3"), c("1,2", "3", "1,2", "3")),
  "one of the 12 becomes 1,2" = list(c("12", "12", "3", "3"), c("12", "1,2", "3", "3")),
  "15 becomes 1,5" = list(c("15", "25", "15", "25"), c("1,5", "2,5", "1,5", "2,5")),
  "10 becomes 1E1" = list(c("10", "20", "10", "20"), c("1E1", "2E1", "1E1", "2E1")),
  "TRUE becomes 1" = list(c("TRUE", "FALSE", "TRUE", "FALSE"), c("1", "0", "1", "0")),
  "1 becomes TRUE" = list(c("1", "0", "1", "0"), c("TRUE", "FALSE", "TRUE", "FALSE")),
  "one TRUE becomes T" = list(c("TRUE", "TRUE", "FALSE", "FALSE"), c("TRUE", "T", "FALSE", "FALSE")),
  "17th digit" = list(c("12345678901234567", "2", "12345678901234567", "2"), c("12345678901234599", "2", "12345678901234567", "2")),
  "16th digit" = list(c("1234567890123451", "2", "1234567890123451", "2"), c("1234567890123452", "2", "1234567890123451", "2")),
  "15th digit" = list(c("123456789012341", "2", "123456789012341", "2"), c("123456789012342", "2", "123456789012341", "2")),
  "empty becomes NaN" = list(c("1", "", "2", "2"), c("1", "NaN", "2", "2")),
  "empty becomes N/A" = list(c("1", "", "2", "2"), c("1", "N/A", "2", "2")),
  "value becomes NA" = list(c("1", "1", "2", "2"), c("1", "NA", "2", "2")),
  "value becomes empty" = list(c("1", "1", "2", "2"), c("1", "", "2", "2")),
  "all empty become b1, b2" = list(rep("", 4L), c("b1", "b2", "b1", "b2")),
  "all empty become 1, 2" = list(rep("", 4L), c("1", "2", "1", "2")),
  "all empty become NaN" = list(rep("", 4L), rep("NaN", 4L)),
  "5 becomes 5%" = list(c("5", "10", "5", "10"), c("5%", "10%", "5%", "10%")),
  "1 becomes +1" = list(c("1", "2", "1", "2"), c("+1", "2", "1", "2")),
  "1 becomes 1D" = list(c("1", "2", "1", "2"), c("1D", "2D", "1D", "2D")),
  "1 becomes $1" = list(c("1", "2", "1", "2"), c("$1", "$2", "$1", "$2")),
  "16 becomes 0x10" = list(c("16", "32", "16", "32"), c("0x10", "0x20", "0x10", "0x20")),
  "1 becomes 2" = list(c("1", "2", "1", "2"), c("2", "2", "1", "2")),
  "0.5 becomes 0.51" = list(c("0.5", "1", "0.5", "1"), c("0.51", "1", "0.5", "1")),
  "labels exchanged" = list(c("1.0", "2.0", "1.0", "2.0"), c("2.0", "1.0", "1.0", "2.0")),
  "a day later" = list(c("2026-01-05", "2026-01-06", "2026-01-05", "2026-01-06"), c("2026-01-07", "2026-01-06", "2026-01-05", "2026-01-06")),
  "a minute later" = list(c("10:30", "14:15", "10:30", "14:15"), c("10:31", "14:15", "10:30", "14:15")),
  "time zone" = list(c("2026-01-05 10:30", "2026-01-06 14:15", "2026-01-05 10:30", "2026-01-06 14:15"), c("2026-01-05T10:30:00+11:00", "2026-01-06T14:15:00+11:00", "2026-01-05T10:30:00+11:00", "2026-01-06T14:15:00+11:00")),
  "150 samples, row 117 becomes a word" = list(many("7.0", 117L), many("low", 117L)),
  "150 samples, empty row 117 becomes a word" = list(many("", 117L), many("low", 117L)),
  "150 samples, all empty, row 73 becomes b2" = list(rep("", 150L), replace(rep("", 150L), 73L, "b2")),
  "150 samples, all empty, row 73 becomes 3" = list(rep("", 150L), replace(rep("", 150L), 73L, "3")),
  "150 samples, all empty, the last ten become b2" = list(rep("", 150L), replace(rep("", 150L), 141:150, "b2")))
for (name in names(changed)) for (column in c("factor2", "batch", "x")) {
  before <- frame(column, changed[[name]][[1L]]); after <- frame(column, changed[[name]][[2L]])
  put(before)
  imported <- list(design_matrix = old_read())
  typed <- list(design_matrix = before)
  now <- as.data.frame(readOmicsDesignTable(file, labels = TRUE))
  # held in memory, as a session file gives it back: the project's file is written again below
  now[] <- lapply(now, function(x) unserialize(serialize(x[seq_along(x)], NULL)))
  now <- list(design_matrix = now)
  recorded <- diaProjectInputFingerprint(folder)
  put(after)
  results <- c(imported = verdict(imported), typed = verdict(typed), record = with_record(now, recorded),
    record_typed = with_record(typed, recorded))
  levels <- function(x) length(unique(x[!is.na(x) & nzchar(x)]))
  cat(sprintf("AUDIT changed | %s | %s | v0.9.2 session, folder imported: %s | v0.9.2 session, design typed: %s | session of this version, imported: %s | typed: %s | labels in the file %d, in the session %d\n",
    name, column, results[[1L]], results[[2L]], results[[3L]], results[[4L]], levels(after[[column]]), levels(as.character(imported$design_matrix[[column]]))))
}
# 3. A file of another length: which differences are named.
full <- frame("x", c("1.0", "2.0", "1.0", "low")); put(full)
view <- list(design_matrix = old_read()); put(full[-4L, ])
cat("AUDIT length | the sample with the only word is gone |", verdict(view), "\n")
short_one <- frame("x", c("1.0", "2.0", "1.0")); put(short_one)
view <- list(design_matrix = old_read()); put(full)
cat("AUDIT length | a sample with a word was added |", verdict(view), "\n")
put(frame("x", c("1.0", "2.0", "1.0", "2.0")))
cat("AUDIT length | a sample with a number was added |", verdict(view), "\n")
cat("AUDIT done\n")
