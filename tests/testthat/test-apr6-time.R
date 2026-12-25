library(testthat)
# AUDIT PROBE, never merged: time and memory on made-up tables.
test_that("APR time of loading and saving", {
  script <- tempfile(fileext = ".R"); writeLines(r"---(# Time and memory of loading an old session and of saving a design: args: package path, rows (millions). made-up data
a <- commandArgs(TRUE); suppressMessages(pkgload::load_all(a[[1]], quiet = TRUE, export_all = TRUE, helpers = FALSE)); logger::log_threshold(logger::FATAL)
n <- as.integer(as.numeric(a[[2]]) * 1e6); set.seed(1)
mem <- function(k) { l <- readLines("/proc/self/status"); as.numeric(gsub("\\D", "", grep(k, l, value = TRUE))) / 1048576 }; reset <- function() { gc(full = TRUE); try(writeLines("5", "/proc/self/clear_refs"), silent = TRUE) }
runs <- sprintf("Sample_%03d", 1:100); prec <- ceiling(n / 100); pid <- paste0(vapply(seq_len(prec), function(i) paste(sample(LETTERS[1:20], 9, TRUE), collapse = ""), ""), sample(2:4, prec, TRUE)); prot <- sprintf("P%05d", sample(8000, prec, TRUE))
x <- data.frame(Run = rep(runs, each = prec)[seq_len(n)], Protein.Group = rep(prot, 100)[seq_len(n)], Protein.Ids = rep(prot, 100)[seq_len(n)], Protein.Names = paste0(rep(prot, 100)[seq_len(n)], "_HUMAN"), Genes = paste0("G", rep(prot, 100)[seq_len(n)]), Precursor.Id = rep(pid, 100)[seq_len(n)], Stripped.Sequence = rep(substr(pid, 1, 9), 100)[seq_len(n)], Precursor.Charge = 2L)
for (i in 1:16) x[[paste0("Quantity.", i)]] <- exp(rnorm(n, 12, 2)); for (i in 1:4) x[[paste0("Q.Value.", i)]] <- signif(runif(n) * 0.01, 6)
x$Quantity.1[5] <- 1e5
design <- data.frame(Run = runs, group = rep(c("KO", "WT"), 50), replicates = 1:100); root <- tempfile("st"); dir.create(root); manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "apr", "DIA"), WorkflowState$new(audit_enabled = FALSE)); manager$.context$reference_states <- TRUE; manager$setWorkflowType("DIA")
d <- tempfile("p"); dir.create(d); f <- file.path(d, "data_cln.tab"); utils::write.table(design, file.path(d, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); writeLines("groupKO-groupWT", file.path(d, "contrast_strings.tab"))
ref <- saveDIAOwnedValue(x, "data_cln", manager); rm(x)
tell <- function(what, code) { reset(); r0 <- mem("^VmRSS"); t <- system.time(r <- tryCatch(force(code), error = function(e) paste("ERROR", conditionMessage(e)))); cat(sprintf("%-78s %7.1f s; memory before %.2f, peak %.2f GiB%s\n", what, t[["elapsed"]], r0, mem("^VmHWM"), if (is.character(r) && any(grepl("ERROR", r))) paste(" ", r[1]) else "")); invisible(r) }
tell("the table written as staging writes it", { writeDIADesignTable(manager, ref, file.path(d, "other.tab")); file.rename(file.path(d, "other.tab"), f) }); cat("rows", n, "| file", round(file.size(f) / 1e9, 2), "GB\n")
view <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"))
if (exists("alignDIAEarlierSessionDesign")) tell("old session: check and design brought to the session's", { assertDIASessionDesignCurrent(view, d); alignDIAEarlierSessionDesign(view, d) })
if (exists("replaceOmicsDesignSet")) { save <- function(g) replaceOmicsDesignSet(d, function(s) { utils::write.table(design, file.path(s, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); g(file.path(s, "data_cln.tab")) })
 m <- tools::md5sum(f); tell("Save Design, nothing changed, project file written by staging", save(function(p) writeDIADesignTable(manager, ref, p))); cat("   file", if (identical(m, tools::md5sum(f))) "left alone" else "REWRITTEN", "\n")
 writeDIADesignTable(manager, ref, f); m <- tools::md5sum(f); tell("Save Design, nothing changed, project file written by this version", save(function(p) writeDIADesignTable(manager, ref, p))); cat("   file", if (identical(m, tools::md5sum(f))) "left alone" else "REWRITTEN", "; size", round(file.size(f) / 1e9, 2), "GB\n")
 y <- readLines(f, n = 2L); system2("sed", c("-i", shQuote("2s/^Sample_001/Sample_00X/"), f)); tell("Save Design, one sample name differs", save(function(p) writeDIADesignTable(manager, ref, p))) } else tell("Save Design's data table (staging writes it straight)", writeDIADesignTable(manager, ref, f))
)---", script); pkg <- normalizePath(testthat::test_path("..", ".."))
  for (n in c("1", "2")) { said <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, pkg, n), stdout = TRUE, stderr = TRUE, timeout = 2400)); cat(paste("APR", utils::tail(said, 9)), sep = "\n"); cat("APR", n, "million rows, exit status:", attr(said, "status"), "\n") }
  expect_true(TRUE)
})
