library(testthat)
# AUDIT PROBE, never merged: time and memory of the session comparison on made-up tables.
test_that("APR time of the comparison", {
  script <- tempfile(fileext = ".R"); writeLines(r"---(# Time and memory of the comparison: args: package path, rows (millions). made-up data; both paths.
a <- commandArgs(TRUE); suppressMessages(pkgload::load_all(a[[1]], quiet = TRUE, export_all = TRUE, helpers = FALSE)); logger::log_threshold(logger::FATAL)
n <- as.integer(as.numeric(a[[2]]) * 1e6); set.seed(1)
peak <- function() { l <- readLines("/proc/self/status"); as.numeric(gsub("\\D", "", grep("^VmHWM", l, value = TRUE))) / 1048576 }
rss <- function() { l <- readLines("/proc/self/status"); as.numeric(gsub("\\D", "", grep("^VmRSS", l, value = TRUE))) / 1048576 }
reset <- function() { gc(full = TRUE); try(writeLines("5", "/proc/self/clear_refs"), silent = TRUE) }
runs <- sprintf("Sample_%03d", 1:100); prec <- ceiling(n / 100)
pid <- paste0(vapply(seq_len(prec), function(i) paste(sample(LETTERS[1:20], 9, TRUE), collapse = ""), ""), sample(2:4, prec, TRUE)); prot <- sprintf("P%05d", sample(8000, prec, TRUE))
x <- data.frame(Run = rep(runs, each = prec)[seq_len(n)], Protein.Group = rep(prot, 100)[seq_len(n)], Protein.Ids = rep(prot, 100)[seq_len(n)], Protein.Names = paste0(rep(prot, 100)[seq_len(n)], "_HUMAN"), Genes = paste0("G", rep(prot, 100)[seq_len(n)]), Precursor.Id = rep(pid, 100)[seq_len(n)], Stripped.Sequence = rep(substr(pid, 1, 9), 100)[seq_len(n)], Precursor.Charge = 2L)
for (i in 1:16) x[[paste0("Quantity.", i)]] <- exp(rnorm(n, 12, 2))
for (i in 1:4) x[[paste0("Q.Value.", i)]] <- runif(n) * 0.01
design <- data.frame(Run = runs, group = rep(c("KO", "WT"), 50), replicates = 1:100)
root <- tempfile("st"); dir.create(root); manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "apr", "DIA"), WorkflowState$new(audit_enabled = FALSE)); manager$.context$reference_states <- TRUE; manager$setWorkflowType("DIA")
d <- tempfile("p"); dir.create(d); utils::write.table(design, file.path(d, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE); writeLines("groupKO-groupWT", file.path(d, "contrast_strings.tab"))
ref <- saveDIAOwnedValue(x, "data_cln", manager); rm(x); gc()
print(system.time(writeDIADesignTable(manager, ref, file.path(d, "data_cln.tab"))))
cat("data_cln.tab:", round(file.size(file.path(d, "data_cln.tab")) / 1e9, 2), "GB,", n, "rows, 28 columns\n")
view <- list(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"))
reset(); r0 <- rss(); t <- system.time(fp <- diaProjectInputFingerprint(d)); cat(sprintf("new session: digest %.1f s; memory before %.2f GiB, peak %.2f GiB\n", t[["elapsed"]], r0, peak()))
reset(); r0 <- rss(); t <- system.time(ok <- tryCatch({ assertDIASessionDesignCurrent(c(view, list(project_inputs = fp)), d, ref, manager); "accepted" }, error = function(e) conditionMessage(e))); cat(sprintf("new session check: %s, %.1f s; before %.2f, peak %.2f GiB\n", ok, t[["elapsed"]], r0, peak()))
reset(); r0 <- rss(); t <- system.time(ok <- tryCatch({ assertDIASessionDesignCurrent(view, d, ref, manager); "accepted" }, error = function(e) conditionMessage(e))); cat(sprintf("earlier session check: %s, %.1f s; before %.2f, peak %.2f GiB\n", ok, t[["elapsed"]], r0, peak()))
)---", script); pkg <- normalizePath(testthat::test_path("..", ".."))
  cat("APR machine memory:", grep("MemTotal", readLines("/proc/meminfo"), value = TRUE), "\n")
  for (n in c("1", "2.5", "5")) { cat("\nAPR million rows:", n, "\n"); said <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, pkg, n), stdout = TRUE, stderr = TRUE, timeout = 2400)); cat(paste("APR", utils::tail(said, 8)), sep = "\n"); cat("APR exit status:", attr(said, "status"), "\n") }
  expect_true(TRUE)
})
