library(testthat)
source(testthat::test_path("audit-role-body.R"), local = TRUE)
keep <- new.env()
.main <- function(a, given, groups, applet) { .watch(a); .set_up(a, given, groups); r <- sort(setdiff(.boxes(a)$selected_runs$o, "")); .pick(a, "contrast_group1", groups[[2L]]); .pick(a, "contrast_group2", groups[[1L]]); .click(a, "add_contrast")
  .pick(a, "sample_role_runs", r[c(1L, length(r))], TRUE); .pick(a, "sample_role_type", "pooled"); .click(a, "set_sample_role"); .p(a, "SAID", .said(a)); .pick(a, "sample_role_runs", r[[2L]], TRUE); .pick(a, "sample_role_type", "qc"); .click(a, "set_sample_role"); .p(a, "SAID", .said(a)); keep$r <- r; keep$src <- a$source_dir }
test_that("ROLE applet saved", { .applet(); f <- file.path(keep$src, "design_matrix.tab"); cat("APPLET FILES", list.files(keep$src), "\n", file = stderr()); t <- utils::read.delim(f, colClasses = "character"); cat("APPLET SAVED ROLES |", paste0(t$Run, "=", t$sample_role), "\n", file = stderr())
  got <- stats::setNames(t$sample_role, t$Run)[keep$r]; expect_identical(unname(got), c("pooled", "qc", rep("sample", length(keep$r) - 3L), "pooled")); expect_identical(readRDS(file.path(keep$src, "design_matrix_results.rds"))$design_matrix$sample_role, t$sample_role) })
