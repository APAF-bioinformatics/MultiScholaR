# KIT-295: names-only read of the SEQC `taqman` object (public Bioconductor data, column names and classes only; no value). The first real call of
# the KIT-163 truth builder found that no column matches the assumed expression pattern. Usage: Rscript truth-163-check.R <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(".")
env <- msrval::valTicketEnv(file.path(root, K295_KIT, "kit-163", "prepare.R"))
data_dir <- k295FetchTicket(163L, roles = "seqc_tarball")
res <- tryCatch({
    tq <- env$readSeqcObjects(data_dir)$taqman
    tb <- as.data.frame(tq, stringsAsFactors = FALSE, check.names = FALSE)
    data.frame(position = seq_along(tb), name = names(tb), class = vapply(tb, function(x) class(x)[[1L]], ""), n_rows = nrow(tb), object_class = class(tq)[[1L]], stringsAsFactors = FALSE)
}, error = function(e) data.frame(position = NA, name = NA, class = NA, n_rows = NA, object_class = paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 200L))))
k295Write(res, file.path(out, "taqman-columns.tsv"))
lv <- tryCatch({ tq <- env$readSeqcObjects(data_dir)$taqman; det <- grep("detection$", names(tq), value = TRUE); data.frame(column = det[1L], level = levels(as.factor(tq[[det[1L]]])), stringsAsFactors = FALSE) }, error = function(e) data.frame(column = NA, level = conditionMessage(e)))
k295Write(lv, file.path(out, "taqman-detection-levels.tsv"))   # the labels of the detection factor (category names, no count)
print(res, row.names = FALSE)
