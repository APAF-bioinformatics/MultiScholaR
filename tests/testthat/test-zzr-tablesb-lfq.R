library(testthat); source(testthat::test_path("zzr.R"), local = TRUE)
# the first rows of this table are a contaminant and a decoy, which the import drops: here the changed rows are kept ones
zrVary0 <- zrVary
zrVary <- function(src, kind, runs) { t <- utils::read.delim(src, check.names = FALSE, colClasses = "character", quote = "", na.strings = character()); out <- t[["Potential.contaminant"]] %in% "+" | t[["Reverse"]] %in% "+"; t <- t[order(out), ]; s <- file.path(tempfile("zrs"), basename(src)); dir.create(dirname(s)); utils::write.table(t, s, sep = "\t", quote = FALSE, row.names = FALSE); if (kind == "annot") { k <- setdiff(names(t), c("Potential.contaminant", "Reverse", grep("LFQ|ntensity", names(t), value = TRUE))); cat("   annotation column changed: ", utils::tail(k, 1), "\n"); t[1, utils::tail(k, 1)] <- "9"; o <- file.path(tempfile("zrv"), basename(src)); dir.create(dirname(o)); utils::write.table(t, o, sep = "\t", quote = FALSE, row.names = FALSE); return(o) }; zrVary0(s, kind, runs) }
environment(zrTables)$zrVary <- zrVary
test_that("ZZR-tablesb-lfq", zrTables(.uxn_prot("prot_lfq"), "tablfqb", c("name", "value", "rows", "annot")))
