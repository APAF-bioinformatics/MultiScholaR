# KIT-327: the frozen captures of test-omic-norm-module.R and test-trx-norm-module.R, dumped on the head by the files'
# own dump switches (MULTISCHOLAR_KIT105_W1_DUMP, MULTISCHOLAR_KIT110_W1_DUMP; the mechanism of KIT-224's norm-dump.R),
# and compared field by field with the values frozen in the files. Evidence code: no package code.
#
# Usage, from the package root of the head commit on a run-tests runner:
#   Rscript docs/qa/workflow-execution/kit/kit-327/norm-dump.R <out dir>
# Written: omic-norm.R and trx-norm.R (the dumps), their logs, fields.tsv (file, path, frozen, head, same), sides.tsv.
args <- commandArgs(TRUE)
files <- list(
  `omic-norm` = list(test = "test-omic-norm-module.R", switch = "MULTISCHOLAR_KIT105_W1_DUMP",
    markers = list(c("# OMIC_NORM_FROZEN_UI_START", "# OMIC_NORM_FROZEN_UI_END"), c("# OMIC_NORM_FROZEN_START", "# OMIC_NORM_FROZEN_END"))),
  `trx-norm` = list(test = "test-trx-norm-module.R", switch = "MULTISCHOLAR_KIT110_W1_DUMP",
    markers = list(c("# TRX_NORM_W1_FROZEN_START", "# TRX_NORM_W1_FROZEN_END"))))
if (length(args) && identical(args[[1L]], "--side")) {
  spec <- files[[args[[2L]]]]
  do.call(Sys.setenv, stats::setNames(list(args[[3L]]), spec$switch))
  suppressPackageStartupMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
  testthat::test_file(file.path("tests", "testthat", spec$test), reporter = "summary", stop_on_failure = FALSE)
  quit(status = 0L)
}
stopifnot(length(args) == 1L)
out <- args[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
rscript <- file.path(R.home("bin"), "Rscript")
status <- stats::setNames(rep(NA_integer_, length(files)), names(files))
for (name in names(files)) {
  dump <- file.path(out, paste0(name, ".R"))
  unlink(dump)
  status[[name]] <- system2(rscript, c(shQuote(script), "--side", name, shQuote(dump)),
    stdout = file.path(out, paste0(name, ".log")), stderr = file.path(out, paste0(name, ".log")))
}
utils::write.table(data.frame(file = names(status), exit = status, dumped = file.exists(file.path(out, paste0(names(status), ".R"))),
  commit = system2("git", c("rev-parse", "HEAD"), stdout = TRUE)), file.path(out, "sides.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
holders <- function() list2env(list(omicNormFrozen = list(), omicNormSlotsSeen = list(), trxNormW1Frozen = list()), parent = globalenv())
flatten <- function(x, prefix = "") {
  if (is.list(x)) {
    if (!length(x)) return(stats::setNames("list()", prefix))
    nm <- names(x)
    if (is.null(nm)) nm <- as.character(seq_along(x))
    do.call(c, unname(Map(function(v, n) flatten(v, if (nzchar(prefix)) paste(prefix, n, sep = "$") else n), x, nm)))
  } else stats::setNames(paste(c(if (!is.null(names(x))) paste(names(x), collapse = ","), format(x, digits = 17)), collapse = ","), prefix)
}
rows <- list()
for (name in names(files)) {
  spec <- files[[name]]
  dump <- file.path(out, paste0(name, ".R"))
  if (!file.exists(dump)) next
  head_env <- holders()
  sys.source(dump, envir = head_env)
  frozen_env <- holders()
  lines <- readLines(file.path("tests", "testthat", spec$test), warn = FALSE, encoding = "UTF-8")
  for (marker in spec$markers) {
    from <- which(lines == marker[[1L]])
    to <- which(lines == marker[[2L]])
    stopifnot(length(from) == 1L, length(to) == 1L, to > from)
    eval(parse(text = lines[(from + 1L):(to - 1L)], keep.source = FALSE), frozen_env)
  }
  h <- flatten(as.list(head_env)[setdiff(ls(head_env), "omicNormSlotsSeen")])
  f <- flatten(as.list(frozen_env)[setdiff(ls(frozen_env), "omicNormSlotsSeen")])
  paths <- union(names(f), names(h))
  table <- data.frame(file = spec$test, path = paths, frozen = unname(f[paths]), head = unname(h[paths]), stringsAsFactors = FALSE)
  table$same <- !is.na(table$frozen) & !is.na(table$head) & table$frozen == table$head
  rows[[name]] <- table
  cat(sprintf("KIT-327 %s: %d fields, %d differ\n", spec$test, nrow(table), sum(!table$same)))
}
all_rows <- do.call(rbind, rows)
all_rows$frozen <- substr(gsub("[\t\r\n]+", " ", all_rows$frozen), 1L, 4000L)
all_rows$head <- substr(gsub("[\t\r\n]+", " ", all_rows$head), 1L, 4000L)
utils::write.table(all_rows[!all_rows$same, , drop = FALSE], file.path(out, "fields-differ.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(data.frame(file = all_rows$file, path = all_rows$path, same = all_rows$same), file.path(out, "fields.tsv"), sep = "\t",
  quote = FALSE, row.names = FALSE)
