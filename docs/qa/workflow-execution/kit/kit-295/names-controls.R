# KIT-295 names-only diagnostic: where are the eleven T-L4 control names? For each, presence (never a value) in the preparation's Z168 table.
# Usage: Rscript names-controls.R <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(".")
env <- msrval::valTicketEnv(file.path(root, K295_KIT, "kit-166", "prepare.R"))
data_dir <- k295FetchTicket(166L)
utils::capture.output(prep <- env$prepareInputs(data_dir, file.path(k295Tmp(), "val-private", "names-166z"), sets = "Z"))
un <- prep$units[["Z168"]]
tab <- utils::read.delim(un$files[["assay1"]], check.names = FALSE, stringsAsFactors = FALSE, quote = "")
ids <- as.character(tab[[1L]])
sc <- env$suppliedControls(ids)
ctl <- c(as.character(sc$controls), as.character(unlist(sc$unmatched)))
norm <- function(s) gsub("[^a-z0-9]", "", tolower(s))
res <- data.frame(control = ctl, in_table_exact = ctl %in% ids, in_table_caseless = tolower(ctl) %in% tolower(ids),
                  in_table_normalised = norm(ctl) %in% norm(ids), stringsAsFactors = FALSE)
k295Write(res, file.path(out, "controls-in-table.tsv"))
k295Write(data.frame(table_rows = length(ids), matched_by_preparation = length(sc$controls), unmatched = length(unlist(sc$unmatched))), file.path(out, "controls-in-table-summary.tsv"))
print(res, row.names = FALSE)
