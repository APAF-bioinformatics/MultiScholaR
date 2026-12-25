# Time and peak memory of Save Design's writing of the project files at 1 million rows.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
for (call in parse("tests/testthat/test-workflow-native-session.R")) {
  if (is.call(call) && identical(call[[1L]], as.name("<-"))) eval(call, globalenv())
}
status <- function(name) as.numeric(gsub("\\D", "", grep(paste0("^", name, ":"), readLines("/proc/self/status"),
  value = TRUE))) / 1024^2
timed <- function(label, expr) {
  invisible(gc())
  writeLines("5", "/proc/self/clear_refs")
  before <- status("VmRSS")
  seconds <- system.time(expr)[["elapsed"]]
  cat(sprintf("UXS rows %.0f %s | %.1f s | peak %.2f GiB, %.2f GiB above the start\n", rows, label, seconds,
    status("VmHWM"), status("VmHWM") - before))
}
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  for (rows in c(1e6, 1e6, 2e6)) stopifnot(system2("Rscript", c("--vanilla", "tools/uxb1/time-save.R",
    format(rows, scientific = FALSE))) == 0L)
  quit(status = 0L)
}
rows <- as.numeric(args[[1L]])
root <- tempfile("uxs-")
dir.create(file.path(root, "a"), recursive = TRUE)
paths <- makeDIANativeGuiPaths(file.path(root, "a"))
fixture <- makeDIANativeSessionFixture(paths$source_dir)
manager <- fixture$manager
convertDIANativeLegacyCheckpoints(manager)
design <- fixture$metadata$design_matrix
runs <- as.character(design$Run)
data <- data.frame(Run = rep_len(runs, rows), Precursor.Id = paste0("PEPTIDE", seq_len(rows)),
  Protein.Ids = paste0("P", seq_len(rows) %/% 10L), Genes = paste0("G", seq_len(rows) %/% 10L))
for (i in 1:24) data[[paste0("value", i)]] <- round(stats::runif(rows) * 1e4, 4)
reference <- saveDIATableComponent(manager$.context, data)
results <- list(design_matrix = design, data_reference = reference, contrasts_tbl = fixture$metadata$contrasts_tbl)
owner <- list2env(list(state_manager = manager, config_list = NULL))
folder <- paths$source_dir
save <- function() persistProtDesignBuilderArtifacts(results, owner, folder)
invisible(save())
timed("save over an earlier table", save())
cat("UXS file", round(file.size(file.path(folder, "data_cln.tab")) / 1e6), "MB\n")
if (exists("rememberOmicsDesignTableFile")) {
  timed("noting the table at import", rememberOmicsDesignTableFile(manager, folder, data))
  timed("save with nothing changed since the import", save())
  cat("UXS table left alone:", omicsDesignTableIsTheFile(manager, reference, folder), "\n")
} else timed("save with nothing changed since the import", save())
