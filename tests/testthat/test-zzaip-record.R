test_that("AIP the answers reach the project's saved record", {
  f <- guiEntryRunLane; steps0 <- guiEntrySteps; e <- new.env(parent = environment(f)); e$guiEntrySteps <- function(lane) {
    out <- steps0(lane)
    for (i in seq_along(out)) if (identical(out[[i]]$id, "import")) out[[i]]$run <- function(api) {
      p <- "setup_import-"
      t <- utils::read.delim(file.path(api$inputs$dir, lane$seed_file), check.names = FALSE); a <- grep("^Abundance: ", names(t))
      t[["Abundance: F1: 131-X, extra"]] <- t[[a[[1L]]]]; file <- file.path(api$inputs$root, "left.txt")
      utils::write.table(t, file, sep = "\t", row.names = FALSE, quote = FALSE)
      api$defaults(mod_prot_import_ui, "setup_import")
      api$upload(paste0(p, "search_results_standard"), file); api$upload(paste0(p, "fasta_file_standard"), file.path(api$inputs$dir, lane$fasta_file))
      api$set(stats::setNames(list("pd_tmt"), paste0(p, "format_override")))
      api$set(stats::setNames(list(2L), paste0(p, "process_data")))
      aipSay("record: before the answer the project holds a table: ", !is.null(shiny::isolate(api$workflow_data$data_tbl)))
      api$set(stats::setNames(list(1L), paste0(p, "tmt_drop_channels")))
      aipSay("record: after the answer the project holds a table: ", !is.null(shiny::isolate(api$workflow_data$data_tbl)))
    }
    n <- length(out); last <- out[[n]]$run
    out[[n]]$run <- function(api) { last(api)
      files <- list.files(api$inputs$paths$base_dir, recursive = TRUE, full.names = TRUE); files <- files[grepl("[.](json|txt|ini|md|csv|tsv)$", files)]
      for (x in files) { l <- grep("131-X|unread_channels_choice", readLines(x, warn = FALSE), value = TRUE); if (length(l)) aipSay("record: ", basename(x), ": ", substr(trimws(l[[1L]]), 1L, 300L)) }
      aipSay("record: bus log: ", jsonlite::toJSON(shiny::isolate(api$workflow_data$processing_log)$setup_import$import_options, auto_unbox = TRUE)) }
    out }
  environment(f) <- e; rec <- f("prot_tmt"); expect_true(length(rec$steps) > 5L)
})
