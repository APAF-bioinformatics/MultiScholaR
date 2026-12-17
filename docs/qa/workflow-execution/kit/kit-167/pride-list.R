# KIT-167 V4 retrieval step 1: runs pride-list.sh (8 API calls, no file fetched) and keeps its aggregate lines.
args <- commandArgs(TRUE)
out <- args[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sh <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "pride-list.sh")
sh <- normalizePath(sh, mustWork = TRUE)
old <- setwd(out)
res <- system2("bash", sh, stdout = TRUE, stderr = FALSE)
setwd(old)
writeLines(res, file.path(out, "list.txt"))
cat(res, sep = "\n")
