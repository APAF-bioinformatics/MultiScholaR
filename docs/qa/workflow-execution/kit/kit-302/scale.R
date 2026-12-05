# KIT-302 scale and memory (section 9.3): the application process itself, through the GUI-entry driver's server spec
# (`guiEntryServerSpec`, tests/testthat/helper-gui-entry.R), with this harness's own steps: upload, the box's count, the box's
# confirm, import. Neither helper-gui-entry.R nor the e2e manifest is edited.
# Reports the process's total peak (VmHWM) across detection and roll-up together, the increment over the application's
# baseline (VmRSS after start-up, before any import), and the wall time. After the measurement it reads the file again with
# 2 threads and asserts that the row-order key reproduces the serial order.
# Usage (package installed; run from the package root):
#   Rscript scale.R <case label> <PSM file> <fasta> <out dir> <expect: ok|fault> [check serial: yes|no]
arguments <- commandArgs(trailingOnly = TRUE)
case_label <- arguments[[1L]]
psm_file <- arguments[[2L]]
fasta_file <- arguments[[3L]]
out_dir <- arguments[[4L]]
expect <- arguments[[5L]]
check_serial <- length(arguments) >= 6L && identical(arguments[[6L]], "yes")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({
  library(testthat)
  library(MultiScholaR)
})
env <- new.env(parent = asNamespace("MultiScholaR"))
for (helper in c("helper-workflow-omics-residency.R", "helper-gui-entry.R")) {
  sys.source(file.path("tests", "testthat", helper), envir = env)
}
status <- function(key) {
  lines <- readLines("/proc/self/status")
  as.numeric(sub("^\\S+\\s+([0-9]+).*$", "\\1", grep(paste0("^", key, ":"), lines, value = TRUE))) / 1024^2
}
result <- new.env()
result$completed <- FALSE
result$detected <- FALSE
result$notes <- character()

drive <- function() {
  {
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true", http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
      HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = "")
    withr::local_options(warn = 1, MultiScholaR.ruv_design_panel = FALSE)
    root <- normalizePath(withr::local_tempdir(pattern = "kit302-sc-"))
    spec <- guiEntryServerSpec("proteomics")
    project_dirs <- suppressMessages(setupDirectories(base_dir = file.path(root, "project", "kit302_sc"), omic_types = "proteomics",
      label = NULL, force = TRUE, reuse_existing = TRUE))
    old_dirs <- get0("project_dirs", envir = globalenv(), inherits = FALSE)
    assign("project_dirs", project_dirs, envir = globalenv())
    withr::defer(if (is.null(old_dirs)) rm("project_dirs", envir = globalenv()) else assign("project_dirs", old_dirs, envir = globalenv()))
    log <- new.env(parent = emptyenv())
    log$updates <- list(); log$notes <- list(); log$modals <- integer(); log$choices <- list()
    guiEntryInstallBrowserDouble(log)
    shiny::testServer(spec$server, args = list(id = spec$id, project_dirs = project_dirs, omic_type = "proteomics",
      experiment_label = "kit302_sc"), {
      rootSession <- session$rootScope()
      prefix <- paste0(spec$id, "-")
      apply_updates <- function() {
        for (i in seq_len(50L)) {
          if (!length(log$updates)) return(invisible())
          pending <- log$updates; log$updates <- list()
          values <- stats::setNames(lapply(pending, `[[`, "value"), vapply(pending, `[[`, "", "id"))
          values <- values[!duplicated(names(values), fromLast = TRUE)]
          do.call(rootSession$setInputs, values)
        }
      }
      set <- function(values) {
        names(values) <- paste0(prefix, names(values))
        do.call(rootSession$setInputs, values)
        apply_updates()
      }
      upload <- function(id, path) {
        value <- data.frame(name = basename(path), size = file.size(path), type = "", datapath = path, stringsAsFactors = FALSE)
        do.call(rootSession$setInputs, stats::setNames(list(value), paste0(prefix, id)))
        apply_updates()
      }
      defaults <- function(ui_fn, id) {
        values <- omicsUiInputDefaults(ui_fn(id))
        if (length(values)) { names(values) <- paste0(prefix, names(values)); do.call(rootSession$setInputs, values); apply_updates() }
      }
      defaults(mod_prot_import_ui, "setup_import")
      set(list(`workflow_tabs` = "setup"))
      # The baseline: the application after start-up, before any import; the peak counter restarts here.
      writeLines("5", "/proc/self/clear_refs")
      baseline_rss <- status("VmRSS")
      baseline_hwm <- status("VmHWM")
      started <- Sys.time()
      upload("setup_import-search_results_standard", psm_file)
      upload("setup_import-fasta_file_standard", fasta_file)
      set(list(`setup_import-format_override` = "auto"))
      shiny::isolate(session$flushReact())
      box <- tryCatch(paste(as.character(rootSession$getOutput(paste0(prefix, "setup_import-format_specific_options"))),
        collapse = " "), error = function(e) "")
      result$box <- box
      result$detected <- grepl("psm_confirm", box, fixed = TRUE)
      result$box_counts <- regmatches(box, regexpr("We found [0-9,]+ matches from [0-9,]+ TMT experiments", box))
      result$after_detection_hwm <- status("VmHWM")
      if (result$detected) {
        set(list(`setup_import-psm_q_threshold` = 0.01, `setup_import-psm_interference` = "none",
          `setup_import-psm_confirm` = 1L))
      }
      result$notes <- vapply(log$notes, function(note) note$message, character(1))
      manager <- shiny::isolate(workflow_data$state_manager)
      metadata <- tryCatch(getDIAImportMetadata(manager), error = function(e) NULL)
      result$completed <- !is.null(metadata) && !is.null(metadata$import_summary$psm_rollup)
      result$rollup <- metadata$import_summary$psm_rollup
      result$seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
      result$hwm <- status("VmHWM")
      result$baseline_rss <- baseline_rss
      result$baseline_hwm <- baseline_hwm
      shiny::isolate(closeDIAStateAdapter(workflow_data$state_manager))
    })
  }
}
# The driver's helpers and the package's internals are found through `env`; the body runs inside a test (local doubles).
environment(drive) <- env
testthat::test_that(paste("KIT-302 scale case", case_label), drive())

# The order assertion, after the measurement: the row-order key against the serial written in the file, 2 or more threads.
order_ok <- NA
rows <- NA
if (check_serial && expect == "ok") {
  loaded <- MultiScholaR:::loadPdPsmTable(psm_file, extra_columns = "Row Serial")
  ordered <- loaded$extra_by_rn()
  serial <- as.numeric(ordered[["Row Serial"]])
  rows <- length(serial)
  order_ok <- identical(ordered$rn, seq_len(rows)) && all(diff(serial) > 0) && identical(serial, seq_len(rows) * 1)
  loaded$close()
}
completed_as_expected <- if (expect == "ok") isTRUE(result$completed) else !isTRUE(result$completed)
summary <- data.frame(
  case = case_label, expect = expect, detected_psm_box = result$detected, box_counts = paste(result$box_counts, collapse = ""),
  completed = result$completed, completed_as_expected = completed_as_expected,
  baseline_rss_gib = round(result$baseline_rss %||% NA_real_, 3), peak_total_gib = round(result$hwm %||% NA_real_, 3),
  peak_after_detection_gib = round(result$after_detection_hwm %||% NA_real_, 3),
  increment_gib = round((result$hwm %||% NA_real_) - (result$baseline_rss %||% NA_real_), 3),
  seconds = round(result$seconds %||% NA_real_, 1), order_key_ok = order_ok, rows_checked = rows,
  notice = paste(substr(result$notes, 1, 200), collapse = " | "), stringsAsFactors = FALSE)
utils::write.table(summary, file.path(out_dir, paste0("sc-", case_label, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
if (!is.null(result$rollup)) utils::write.table(result$rollup$counts, file.path(out_dir, paste0("sc-", case_label, "-counts.tsv")),
  sep = "\t", quote = FALSE, row.names = FALSE)
print(summary)
if (!completed_as_expected || (check_serial && expect == "ok" && !isTRUE(order_ok))) quit(status = 1L)
