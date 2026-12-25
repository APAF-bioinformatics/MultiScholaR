library(testthat)
# Audit probe (not for merge): the .rds load writes the design files after the new state is in place: what if they cannot be written?
for (e in parse(testthat::test_path("test-zz2-faults-rds.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
for (e in parse(testthat::test_path("test-ux-fix2-session-h2.R"))) if (is.call(e) && (identical(e[[1L]], as.name("<-")) || identical(e[[1L]], as.name("local")))) eval(e, environment())
zzWrite <- function(paths, file) { s <- readRDS(file); f <- file.path(paths$source_dir, c("design_matrix.tab", "contrast_strings.tab")); utils::write.table(s$design_matrix %||% s$current_s4_object@design_matrix, f[1], sep = "\t", row.names = FALSE, quote = FALSE); writeLines(s$contrasts_tbl$contrasts, f[2]); Sys.setFileTime(f, file.mtime(file) - 5); f }
for (omic in c("lipidomics", "metabolomics")) test_that(paste("design files", omic), {
  skip_if_not(workflowOwnerCapable()); case <- omicsSessionCase(omic)
  zzFault(case, "rds", "design files as saved, writable", function(paths, file) { f <- same(paths, file); zzWrite(paths, f); f })
  zzFault(case, "rds", "design files as saved, open in another program or read-only", function(paths, file) { f <- same(paths, file); Sys.chmod(zzWrite(paths, f), "0444"); f })
  zzFault(case, "rds", "other design files, read-only", function(paths, file) { f <- same(paths, file); w <- zzWrite(paths, f); for (x in w) write("other", x, append = TRUE); Sys.chmod(w, "0444"); f })
  zzFault(case, "rds", "the write of the design files fails", function(paths, file) { f <- same(paths, file); dir.create(file.path(paths$source_dir, "design_matrix.tab"), showWarnings = FALSE); f })
  expect_true(TRUE)
})
