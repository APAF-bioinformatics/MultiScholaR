# AUDIT PROBE (branches audit-designio-1225*, never merged). The corrected tests on deliberately broken versions.
root <- normalizePath("."); out <- file.path(tempdir(), "out"); for (d in c("rows", "failures")) dir.create(file.path(out, d), recursive = TRUE)
t <- function(name) file.path("tests/testthat", name)
helper <- t("helper-ux-fix2-record-line.R"); trx <- t("test-ux-fix2-record-line-prot-trx.R"); guard <- "R/utils_workflow_dia_products.R"
readers <- t(sprintf("test-ux-fix2-record-%s.R", c("property", "routes", "stored", "undo"))); names(readers) <- c("property", "routes", "stored", "undo")
split <- t(c("test-ux-fix2-record-line.R", "test-ux-fix2-record-line-diagnostics.R")); press <- t("test-ux-normrefuse-press-refused.R")
line <- "        if (workflowPressRefused(session)) return(invisible(NULL))"
guard_at <- function(to) function() {
  text <- readLines(guard); start <- grep("^installQcUndoGuard <- ", text); at <- which(text == line); at <- at[at > start][[1L]]
  text[[at]] <- to; writeLines(text, guard)
}
empty_helper <- function() writeLines("# no functions", helper)
no_borrowed <- function() { text <- readLines(trx); at <- grep("^borrowed <- lineBorrow", text); stopifnot(length(at) == 1L); text[[at]] <- sub("^borrowed <- ", "lent <- ", text[[at]]); writeLines(text, trx) }
# the readers read a file without functions, as after the first split
old_name <- function() for (f in readers) { text <- readLines(f); at <- grep("helper-ux-fix2-record-line.R", text, fixed = TRUE); stopifnot(length(at) == 1L)
  text[[at]] <- sub("helper-ux-fix2-record-line.R", "test-ux-fix2-record-line.R", text[[at]], fixed = TRUE); writeLines(text, f) }
cases <- c(
  list(list("Revert: refusal shown, but the question still opens", press, guard_at("        workflowPressRefused(session)")),
    list("Revert: refusal removed, the question opens", press, guard_at("")),
    list("Revert: refusal shown, then undone at once", press, guard_at("        if (workflowPressRefused(session)) return(run_undo())"))),
  lapply(c(readers, split), function(f) list("the helper holds no functions", f, empty_helper)),
  lapply(readers[c("property", "routes", "stored")], function(f) list("readers read a file without functions", f, old_name)),
  lapply(readers["routes"], function(f) list("borrowed is not defined", f, no_borrowed)),
  lapply(readers["undo"], function(f) list("borrowed is not defined", f, no_borrowed)))
files <- c(helper, trx, guard, readers, press); keep <- lapply(files, readLines)
for (case in unname(cases)) {
  for (i in seq_along(files)) writeLines(keep[[i]], files[[i]])
  case[[3L]]()
  changed <- files[!mapply(identical, lapply(files, readLines), keep)]
  stem <- sub("[.]R$", "", basename(case[[2L]])); unlink(file.path(out, c("rows", "failures"), paste0(stem, c(".tsv", ".txt"))))
  log <- system2("Rscript", c("--vanilla", "tools/uxb1/tc-run-file.R", root, case[[2L]], out), stdout = TRUE, stderr = TRUE)
  cat("AUDIT |", case[[1L]], "| changed:", length(changed), "|", tail(grep("^COUNTS", log, value = TRUE), 1L), "\n")
  failures <- file.path(out, "failures", paste0(stem, ".txt"))
  if (file.exists(failures)) cat(paste("    ", head(grep("^test:|^  |^kind", readLines(failures), value = TRUE), 12L)), sep = "\n")
  if (!any(grepl("^COUNTS", log))) cat(paste("    LOG", tail(log, 12L)), sep = "\n")
}
for (i in seq_along(files)) writeLines(keep[[i]], files[[i]])
