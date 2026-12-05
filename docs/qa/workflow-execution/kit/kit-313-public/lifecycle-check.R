# KIT-313 5.1: the lifecycle reading checks as a script after the scorer. Usage (package root):
#   Rscript docs/qa/workflow-execution/kit/kit-313-public/lifecycle-check.R <counted out dir> <score out dir> <unit> <out dir>
# Writes <out dir>/lifecycle-check.tsv (check, item, verdict, detail) and lifecycle-check-metrics.tsv (the legacy comparison per metric) and lifecycle-check-metrics-none.tsv (the none comparison per metric).
a <- commandArgs(trailingOnly = TRUE)
dir <- "docs/qa/workflow-execution/kit/kit-313-public"
source(file.path(dir, "lifecycle-check-lib.R"))
out <- a[[4L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
res <- k313LifecycleCheck(a[[1L]], a[[2L]], file.path(dir, "reference-091"), unit = a[[3L]])
utils::write.table(res, file.path(out, "lifecycle-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
m <- attr(res, "metrics")
if (!is.null(m)) utils::write.table(m, file.path(out, "lifecycle-check-metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
mn <- attr(res, "metrics_none")
if (!is.null(mn)) utils::write.table(mn, file.path(out, "lifecycle-check-metrics-none.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(sprintf("PASS %d FAIL %d", sum(res$verdict == "PASS"), sum(res$verdict == "FAIL")), file.path(out, "lifecycle-check-summary.txt"))
print(res[, c("check", "item", "verdict")], row.names = FALSE)
