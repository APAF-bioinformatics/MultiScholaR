# Runner only: real MOFA2 on synthetic data. (1) The name tests. (2) The whole journey (import, confirm, train, save
# results, record, replay) with ASCII names and with accented and Greek names; saved tables and their hashes.
venv <- file.path(tempdir(), "mofa-venv")
st <- system(sprintf("python3 -m venv %s && %s/bin/pip install -q mofapy2==0.7.3 numpy==1.26.4 scipy==1.12.0 pandas==2.2.1 h5py==3.10.0 scikit-learn==1.4.0", venv, venv))
Sys.setenv(RETICULATE_PYTHON = file.path(venv, "bin", "python")); cat("venv", st, "\n")
root <- normalizePath(".")
suppressMessages({pkgload::load_all(root, quiet = TRUE, export_all = TRUE, helpers = FALSE); library(testthat)})
out <- file.path(root, "names-out"); dir.create(out, showWarnings = FALSE)
say <- function(...) cat(..., "\n", sep = "", file = file.path(out, "checks.txt"), append = TRUE)
if (file.exists("tests/testthat/test-integration-model-names.R")) {
  result <- as.data.frame(testthat::test_file("tests/testthat/test-integration-model-names.R", reporter = "summary",
    stop_on_failure = FALSE))
  say("name tests: ", sum(result$nb), " expectations, ", sum(result$failed), " failed, ", sum(result$error), " errors, ",
    sum(result$skipped), " skipped")
}
e <- new.env(parent = asNamespace("MultiScholaR"))
for (h in list.files("tests/testthat", "^helper.*\\.R$", full.names = TRUE)) try(sys.source(h, e), silent = TRUE)
s <- readLines("tests/testthat/test-integration-record.R")
p <- tempfile(); writeLines(s[seq_len(grep("^test_that\\(", s)[1L] - 1L)], p); sys.source(p, e)
e$intRecData <- function() file.path(root, "tests", "testdata", "integration")
accent <- function(project) for (omic in e$intRecOmics) {
  dir <- file.path(project$paths$integration_dir, omic)
  input <- readIntegrationInputWithMatrices(dir); read <- input$manifest
  manifest <- read[c("omic_type", "workflow", "matrix_role", "scale", "source_state", "sample_id_column", "group_column",
    "technical_replicate_column", "biological_sample_column")]
  samples <- input$samples
  for (column in unique(c(read$biological_sample_column, read$technical_replicate_column))) {
    if (!identical(column, read$sample_id_column)) samples[[column]] <- sub("KO", "Jos\u00e9", samples[[column]])
  }
  samples[[read$group_column]] <- sub("^KO$", "\u0394KO", samples[[read$group_column]])
  greek <- function(table) { table <- as.data.frame(table, optional = TRUE); table$feature_id[[1L]] <- paste0("\u03b2-", table$feature_id[[1L]]); table }
  writeIntegrationInput(dir, manifest, samples, lapply(input$views, function(v) greek(v$matrix)),
    lapply(input$views, function(v) greek(v$features)))
}
environment(accent) <- e
journey <- function(label, rename) tryCatch(local({
  project <- e$intRecProject(pairs = TRUE)
  if (rename) accent(project)
  j <- e$intRecJourney(project, renderFn = renderIntegrationReport, trainer = NULL)
  record <- project$paths$study_report_dir
  say(label, " files: ", paste(list.files(record), collapse = ", "))
  keep <- file.path(out, label); dir.create(keep)
  files <- list.files(project$root, "\\.(tsv|csv|json|txt|xlsx|docx)$", recursive = TRUE)
  files <- files[grepl("^(results|study)|/results/|study_report|integration_report", files) & !grepl("^integration/|\\.workflow", files)]
  for (f in files) { to <- file.path(keep, f); dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE); file.copy(file.path(project$root, f), to) }
  tables <- files[grepl("\\.(tsv|csv)$", files)]
  cat(sprintf("%s\t%s\t%s\n", label, tables, vapply(file.path(project$root, tables), function(f) digest::digest(file = f, algo = "sha256"), "")),
    sep = "", file = file.path(out, "hashes.tsv"), append = TRUE)
  words <- function(f) {
    path <- file.path(record, f)
    if (grepl("docx$", f)) return(paste(officer::docx_summary(officer::read_docx(path))$text, collapse = " "))
    if (grepl("xlsx$", f)) return(paste(unlist(lapply(openxlsx::getSheetNames(path), function(sh) unlist(openxlsx::read.xlsx(path, sheet = sh)))), collapse = " "))
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = " ")
  }
  for (f in setdiff(list.files(record), "model.hdf5")) {
    text <- words(f)
    say(label, " ", f, ": stand-in shown ", grepl("nonascii_", text, fixed = TRUE), ", Jos shown ", grepl("Jos\u00e9", text),
      ", beta shown ", grepl("\u03b2-", text), ", Delta shown ", grepl("\u0394KO", text))
  }
  if (rename) {
    hdf <- file.path(record, "model.hdf5")
    listed <- rhdf5::h5ls(hdf)
    held <- as.character(unlist(lapply(which(listed$group %in% c("/samples", "/features")), function(i) rhdf5::h5read(hdf, paste0(listed$group[[i]], "/", listed$name[[i]])))))
    map <- utils::read.delim(file.path(record, "model_names.tsv"), encoding = "UTF-8")
    say("model.hdf5 names: ", length(held), ", non-ASCII ", sum(grepl("[^\x01-\x7f]", held, useBytes = TRUE)),
      ", stand-ins ", sum(held %in% map$name_in_model_file), " of ", nrow(map), " in model_names.tsv")
  }
  store <- dirname(j$manager$.context$store$directory)
  closeWorkflowStateOwner(j$manager)
  replay <- suppressWarnings(replayIntegrationProject(store, file.path(project$root, "replay")))
  say(label, " replay: equal ", replay$comparison$equal, ", identical ", replay$comparison$identical, ", largest relative ",
    replay$comparison$largest_relative)
}), error = function(error) say(label, " ERROR: ", gsub("\\s+", " ", conditionMessage(error))))
journey("ascii", FALSE)
journey("accented", TRUE)
file.create(file.path(out, "done.txt"))
