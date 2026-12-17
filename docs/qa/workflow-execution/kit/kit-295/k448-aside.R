# KIT-448 L2: keeps the two `p15-full@none` cells of one request apart without changing a run name (the run column is one of the 23 hashed columns).
# The DIA cell and the limpa cell both resolve to RUNNER_TEMP/val-private/cells/p15-full@none and share RUNNER_TEMP/val-private/job. After the limpa
# pair (counted.R, score-job.R) has run, this script moves `val-private` to `val-private-<tag>` (a rename: nothing is deleted, nothing is read), so the DIA
# pair starts on a fresh folder. Usage: Rscript k448-aside.R <out dir> <tag>
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1L]]; tag <- if (length(args) >= 2L) args[[2L]] else "first"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tmp <- Sys.getenv("RUNNER_TEMP", tempdir())
from <- file.path(tmp, "val-private"); to <- file.path(tmp, paste0("val-private-", tag))
stopifnot(dir.exists(from), !file.exists(to))
ok <- file.rename(from, to)
n <- length(list.files(to, recursive = TRUE))
writeLines(sprintf("moved=%s files=%d from_exists_after=%s to_exists=%s", ok, n, dir.exists(from), dir.exists(to)), file.path(out, "k448-aside.txt"))
if (!ok || dir.exists(from) || !dir.exists(to)) stop("the private folder was not moved aside", call. = FALSE)
cat("val-private moved to", basename(to), "\n")
