# KIT-406: the reader of the counted outputs (reader.R) on a folder of job artifacts.
# Rscript summary.R --in <folder holding k406-<job>/ artifact folders, or one job folder> --out <folder> [--a 200 --b 100 --c 100 --d 100]
# --runs "<id> <id>": the run ids in order; of each job only the last run's folder is read (superseded.tsv lists the others).
# The scale arguments are the expected numbers of units (a counted run: 200, 100, 100, 100); a lifecycle reading uses 2, 1, 1, 1.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(here, "rules.R"))
source(file.path(here, "reader.R"))
args <- commandArgs(TRUE); stopifnot(length(args) %% 2L == 0L)
a <- stats::setNames(as.list(args[seq(2L, length(args), 2L)]), sub("^--", "", args[seq(1L, length(args), 2L)]))
dirs <- unique(dirname(list.files(a$`in`, pattern = "^(units|checks)\\.tsv$", recursive = TRUE, full.names = TRUE)))
if (!length(dirs)) stop("KIT-406 reader: no job folder under ", a$`in`)
cat("R:", R.version.string, "\n")
runs <- if (is.null(a$runs)) NULL else strsplit(a$runs, " ", fixed = TRUE)[[1L]]
sel <- k406_select(dirs, runs); dirs <- sel$keep
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
utils::write.table(sel$superseded, file.path(a$out, "superseded.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("superseded folders (not read):", nrow(sel$superseded), "\n")
expect <- c(a = as.numeric(a$a %||% 200), b = as.numeric(a$b %||% 100), c = as.numeric(a$c %||% 100), d = as.numeric(a$d %||% 100))
res <- k406_read(dirs, expect)
k406_write(res, a$out)
cat("job folders read:", length(dirs), "\n")
print(res$decision[, c("rule", "clause", "test", "size", "estimate", "lo", "hi", "outcome")], right = FALSE)
print(res$terminal, right = FALSE)
