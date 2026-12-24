# Test tooling: the flags an exported session-state file records.
x <- readRDS(commandArgs(TRUE)[[1L]])
show <- function(value, name, depth) {
    if (name %in% c("workflow_args_saved", "files_copied", "report_generated", "report_path"))
        cat("STATE", name, "=", paste(format(value), collapse = " "), "\n")
    else if (is.list(value) && !is.data.frame(value) && depth < 3L)
        for (n in names(value)) show(value[[n]], n, depth + 1L)
}
show(x, "", 0L)
cat("STATE top-level:", paste(names(x), collapse = ","), "\n")
