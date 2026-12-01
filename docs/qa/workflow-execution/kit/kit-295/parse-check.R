# KIT-295: parse every R file of the stage (the nine preparations, their tests, this folder's scripts)
# before anything runs. Writes parse-check.tsv; exits 1 when a file does not parse.
out <- "k295-parse"
dir.create(out, showWarnings = FALSE)
files <- c(Sys.glob("docs/qa/workflow-execution/kit/kit-1*/prepare.R"),
           Sys.glob("docs/qa/workflow-execution/kit/kit-1*/tests/test-prepare.R"),
           Sys.glob("docs/qa/workflow-execution/kit/kit-295/*.R"))
rows <- lapply(files, function(f) {
    got <- tryCatch({ parse(f, keep.source = FALSE); "ok" }, error = function(e) conditionMessage(e))
    data.frame(file = f, status = if (identical(got, "ok")) "ok" else "parse_error",
               message = if (identical(got, "ok")) "" else got, stringsAsFactors = FALSE)
})
res <- do.call(rbind, rows)
write.table(res, file.path(out, "parse-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res[, c("file", "status")], row.names = FALSE)
if (any(res$status != "ok")) quit(status = 1L)
