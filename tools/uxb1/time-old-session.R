# Time and peak memory of opening a session without a record of the project's files, beside a large data table.
# Phase "make" writes the project and exports the session; phase "open" opens it in a fresh process.
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
for (call in parse("tests/testthat/test-workflow-native-session.R")) {
  if (is.call(call) && identical(call[[1L]], as.name("<-"))) eval(call, globalenv())
}
args <- commandArgs(trailingOnly = TRUE)
status <- function(name) as.numeric(gsub("\\D", "", grep(paste0("^", name, ":"), readLines("/proc/self/status"),
  value = TRUE))) / 1024^2

if (!length(args)) {
  for (rows in c(1e4, 1e6)) for (attempt in 1:3) {
    state <- tempfile("uxf-time-")
    dir.create(state)
    for (phase in c("make", "open")) stopifnot(system2("Rscript", c("--vanilla", "tools/uxb1/time-old-session.R",
      phase, state, format(rows, scientific = FALSE))) == 0L)
    unlink(state, recursive = TRUE)
  }
  quit(status = 0L)
}

phase <- args[[1L]]
state <- args[[2L]]
rows <- as.numeric(args[[3L]])
if (phase == "make") {
  paths <- makeDIANativeGuiPaths(file.path(state, "a"))
  fixture <- makeDIANativeSessionFixture(paths$source_dir)
  dir.create(file.path(state, "out"))
  manager <- fixture$manager
  manager$.context$session_format <- "native_v1"
  convertDIANativeLegacyCheckpoints(manager)
  manager$.context$experiment_paths <- paths
  design <- fixture$metadata$design_matrix
  runs <- as.character(design$Run)
  data <- data.frame(Run = rep_len(runs, rows), Precursor.Id = paste0("PEPTIDE", seq_len(rows)),
    Protein.Ids = paste0("P", seq_len(rows) %/% 10L), Genes = paste0("G", seq_len(rows) %/% 10L))
  for (i in 1:24) data[[paste0("value", i)]] <- round(stats::runif(rows) * 1e4, 4)
  utils::write.table(data, file.path(paths$source_dir, "data_cln.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  utils::write.table(design, file.path(paths$source_dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines(as.character(fixture$metadata$contrasts_tbl$contrasts), file.path(paths$source_dir, "contrast_strings.tab"))
  result <- runDIANativeSessionExport(manager, fixture$metadata, file.path(state, "out"),
    dependencies = resolveDIANativeDependencies(manager))
  saveRDS(list(archive = result$publication$archive_path, paths = paths), file.path(state, "made.rds"))
  closeDIAStateAdapter(manager)
} else {
  made <- readRDS(file.path(state, "made.rds"))
  data_file <- file.path(made$paths$source_dir, "data_cln.tab")
  invisible(gc())
  writeLines("5", "/proc/self/clear_refs")
  before <- status("VmRSS")
  seconds <- system.time({
    imported <- openDIANativeSession(made$archive, made$paths$source_dir)
    workflow <- list2env(list(state_manager = WorkflowState$new(audit_enabled = FALSE)), parent = emptyenv())
    opened <- system.time(view <- adoptDIANativeSession(imported, workflow, makeDIANativeFixtureSession(),
      made$paths$source_dir, made$paths))[["elapsed"]]
  })[["elapsed"]]
  cat("UXF data_cln.tab archived in the session:", "data_cln.tab" %in% basename(vapply(imported$dependencies, `[[`, character(1), "destination")), "\n")
  cat(sprintf("UXF rows %.0f file %.0f MB | open %.2f s (of which adopt %.2f s) | peak %.2f GiB, before %.2f GiB | record %s\n",
    rows, file.size(data_file) / 1e6, seconds, opened, status("VmHWM"), before, !is.null(view$project_inputs)))
}
