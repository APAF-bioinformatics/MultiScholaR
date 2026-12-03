# KIT-295: proof of the KIT-160 amounts reader against the deposited design sheet (the first real call of the truth builder found the layout mismatch).
# Counts and a pass/fail only. Usage: Rscript truth-160-check.R <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
root <- normalizePath(".")
env <- msrval::valTicketEnv(file.path(root, K295_KIT, "kit-160", "prepare.R"))
data_dir <- k295FetchTicket(160L, roles = "design_sheet")
res <- tryCatch({
    am <- env$readSheetAmounts(env$inputPath("design_sheet", data_dir))
    env$checkAmounts(am)
    env$checkLifecycleAmounts(am)
    data.frame(rows = nrow(am), mixes_matched = sum(am$mix %in% env$SHEET_MIXES), ratio_finite = sum(is.finite(am$ratio)), amounts_check = "ok", lifecycle_check = "ok", error = NA_character_)
}, error = function(e) data.frame(rows = NA, mixes_matched = NA, ratio_finite = NA, amounts_check = "error", lifecycle_check = "error", error = paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 200L))))
k295Write(res, file.path(out, "truth-160-check.tsv"))
print(res, row.names = FALSE)
