# AUDIT PROBE (branches audit-designio-1225*, never merged). Each line: the test file on a deliberately broken version.
root <- normalizePath("."); out <- file.path(tempdir(), "out"); for (d in c("rows", "failures")) dir.create(file.path(out, d), recursive = TRUE)
guard <- "R/utils_workflow_dia_products.R"; axis <- "R/func_metab_s4_qc_methods.R"; press <- "R/utils_workflow_omics_actions.R"
t_press <- "tests/testthat/test-ux-normrefuse-press-refused.R"; t_axis <- "tests/testthat/test-metab-01k-s4-plot-pearson-characterization.R"
line <- "        if (workflowPressRefused(session)) return(invisible(NULL))"
edit <- function(file, from, to, nth = 1L) {
  text <- readLines(file); at <- which(text == from)
  stopifnot(length(at) >= nth); text[[at[[nth]]]] <- to; writeLines(text, file)
}
guard_at <- function(to) function() {
  text <- readLines(guard); start <- grep("^installQcUndoGuard <- ", text); at <- which(text == line); at <- at[at > start][[1L]]
  text[[at]] <- to; writeLines(text, guard)
}
lower <- "            lower <- min(floor(min_cor * 100) / 100, 0.99)"
stricter <- function() { # the auditor's suggestion: a question counts as something done
  text <- readLines(t_press); at <- grep("^    readable <- utils::modifyList", text); stopifnot(length(at) == 1L)
  writeLines(append(text, "    testthat::local_mocked_bindings(showModal = function(...) touched$count <- touched$count + 1L, .package = \"shiny\")", at), t_press)
}
notice_only <- guard_at("        workflowPressRefused(session)")
cases <- list(
  list("press: unchanged code, new test", t_press, function() NULL),
  list("press: unchanged code, old test (base)", t_press, function() file.copy("tools/uxb1/tc-old-press.R", t_press, overwrite = TRUE)),
  list("press: refusal removed, the question opens", t_press, guard_at("")),
  list("press: refusal shown, but the question still opens", t_press, notice_only),
  list("press: no refusal, undone at once", t_press, guard_at("        return(run_undo())")),
  list("press: refusal shown, then undone at once", t_press, guard_at("        if (workflowPressRefused(session)) return(run_undo())")),
  list("press: refusal shown, but the current data are read", t_press,
    guard_at("        if (workflowPressRefused(session)) { try(workflowData$state_manager$getState(), silent = TRUE); return(invisible(NULL)) }")),
  list("press: refusal shown, but the history is read", t_press,
    guard_at("        if (workflowPressRefused(session)) { try(workflowData$state_manager$getHistory(), silent = TRUE); return(invisible(NULL)) }")),
  list("press: a running step never refuses", t_press, function() {
    text <- readLines(press); at <- grep("^workflowPressRefused <- function", text); writeLines(append(text, "    return(FALSE)", at), press) }),
  list("press: the check at the confirm button removed", t_press, function() {
    text <- readLines(guard); at <- grep("started while the question was open$", text); stopifnot(length(at) == 1L); text[[at]] <- ""; writeLines(text, guard) }),
  list("press: STRICTER test, unchanged code", t_press, stricter),
  list("press: STRICTER test, refusal shown but the question still opens", t_press, function() { stricter(); notice_only() }),
  list("axis: unchanged code, new test", t_axis, function() NULL),
  list("axis: unchanged code, old test (base)", t_axis, function() file.copy("tools/uxb1/tc-old-axis.R", t_axis, overwrite = TRUE)),
  list("axis: starts at 0", t_axis, function() edit(axis, lower, "            lower <- 0")),
  list("axis: the formula before G3-27", t_axis, function() edit(axis, lower, "            lower <- min(0, floor(min_cor * 10) / 10)")),
  list("axis: rounded down to tenths", t_axis, function() edit(axis, lower, "            lower <- min(floor(min_cor * 10) / 10, 0.99)")),
  list("axis: not rounded", t_axis, function() edit(axis, lower, "            lower <- min(min_cor, 0.99)")),
  list("axis: the caption is missing", t_axis, function() {
    text <- readLines(axis); at <- grep("labs(caption = sprintf(\"Lowest correlation", text, fixed = TRUE); stopifnot(length(at) == 1L)
    writeLines(text[-at], axis) }))
files <- c(guard, axis, press, t_press, t_axis); keep <- lapply(files, readLines)
for (case in cases) {
  for (i in seq_along(files)) writeLines(keep[[i]], files[[i]])
  invisible(case[[3L]]())
  changed <- files[!mapply(identical, lapply(files, readLines), keep)]
  stem <- sub("[.]R$", "", basename(case[[2L]])); unlink(file.path(out, c("rows", "failures"), paste0(stem, c(".tsv", ".txt"))))
  log <- system2("Rscript", c("--vanilla", "tools/uxb1/tc-run-file.R", root, case[[2L]], out), stdout = TRUE, stderr = TRUE)
  cat("AUDIT |", case[[1L]], "| changed:", paste(basename(changed), collapse = ", "), "|", tail(grep("^COUNTS", log, value = TRUE), 1L), "\n")
  failures <- file.path(out, "failures", paste0(stem, ".txt"))
  if (file.exists(failures)) cat(paste("    ", head(grep("^test:|^  |^kind", readLines(failures), value = TRUE), 26L)), sep = "\n")
  if (!any(grepl("^COUNTS", log))) cat(paste("    LOG", tail(log, 12L)), sep = "\n")
}
for (i in seq_along(files)) writeLines(keep[[i]], files[[i]])
