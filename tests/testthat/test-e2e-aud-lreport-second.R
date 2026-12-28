source(testthat::test_path("aud-lreport-body.R"), local = TRUE)
test_that("AUD lipidomics: files and report after a second normalisation and a second differential run", {
  skip_if_no_e2e_browser()
  omic <- "lipidomics"; label <- "AUDL-second"
  family <- .audl_family(omic)
  root <- file.path(tempdir(), paste0("E2E-", label)); dir.create(root)
  paths <- family$paths(root, label)
  driver <- .uxn_start(omic, label, root)
  t <- .audl_tools(driver, omic)
  seen <- character()
  publish <- function(when) {
    e2e_switch_workflow_tab(driver, omic, "summary", timeout = 300000L)
    t$press("save-args")
    asked <- list()
    for (part in c("copy-publication", "generate-report")) {
      t$press(part)
      modal <- t$text_of(".modal-content")
      message("---- ", when, ", ", part, " asked: ", modal)
      if (grepl("Move these files and copy", modal, fixed = TRUE)) t$answer("set_aside_unmade")
      if (grepl("Go on without it", modal, fixed = TRUE)) t$answer("without_da_go")
      message("---- ", when, ", status: ", t$text_of("[id$='copy_status']"))
    }
    docx <- list.files(root, "[.]docx$", recursive = TRUE, full.names = TRUE)
    docx <- docx[grepl("report", basename(docx), fixed = TRUE) & !grepl("_backup_", docx, fixed = TRUE)]
    docx <- docx[order(file.mtime(docx))]
    message("---- ", when, ", reports: ", paste(basename(docx), collapse = " "))
    folder <- tempfile("docx"); utils::unzip(utils::tail(docx, 1L), exdir = folder)
    text <- paste(readLines(file.path(folder, "word", "document.xml"), warn = FALSE), collapse = "")
    text <- strsplit(gsub("<[^>]+>", "", gsub("</w:p>", "\n", text)), "\n")[[1L]]
    lines <- c(text, paste("SP", readLines(file.path(paths$source_dir, "study_parameters.txt"), warn = FALSE)))
    message("---- ", when, ", lines not in the report before:\n", paste(setdiff(lines, seen), collapse = "\n"))
    seen <<- lines
    # the copied tables are the analysed ones, value by value
    book <- list.files(paths$results_summary_dir, "^DA_results_lipidomics[.]xlsx$", recursive = TRUE, full.names = TRUE)
    book <- book[!grepl("_backup_", book, fixed = TRUE)]
    expect_length(book, 1L)
    sheets <- lapply(setdiff(openxlsx::getSheetNames(book), "DA_Results_Index"), function(x) openxlsx::read.xlsx(book, x))
    made <- list.files(paths$da_output_dir, "_long_annot[.]tsv$", recursive = TRUE, full.names = TRUE)
    message("---- ", when, ", analysed tables: ", paste(basename(made), collapse = " "), "; sheets: ", length(sheets))
    expect_length(sheets, length(made))
    for (file in made) {
      table <- utils::read.delim(file, check.names = FALSE)
      equal <- vapply(sheets, function(sheet) identical(dim(sheet), dim(table)) && all(mapply(function(a, b) {
        if (is.numeric(b) && is.numeric(a)) isTRUE(all.equal(a, b, tolerance = 1e-12)) else
          identical(ifelse(is.na(a), "", as.character(a)), ifelse(is.na(b), "", as.character(b)))
      }, sheet, table)), NA)
      message("---- ", when, ", ", basename(file), " equals a copied sheet: ", any(equal), " (", nrow(table), " x ", ncol(table), ")")
      if (!any(equal)) for (sheet in sheets) message(paste(utils::capture.output(print(all.equal(
        unname(as.list(sheet)), unname(as.list(table))))), collapse = "\n"))
      expect_true(any(equal))
    }
  }
  tryCatch(e2e_with_failure_artifacts(driver, label, {
    family$analyse(driver, family$seed, paths)
    publish("first")
    e2e_switch_workflow_tab(driver, omic, "norm", timeout = 300000L)
    again <- e2e_run_lipid_normalization_export
    environment(again) <- list2env(list(e2e_set_input_and_idle = function(driver, id, value, ...)
      e2e_set_input_and_idle(driver, id, if (endsWith(id, "norm_method")) "quantile" else value, ...)),
      parent = environment(again))
    again(driver, timeout = 600000L)
    t$settle()
    publish("second normalisation, no new analysis")
    e2e_switch_workflow_tab(driver, omic, "de", timeout = 300000L)
    e2e_set_input_and_idle(driver, e2e_input_id(omic, "da", "da_q_val_thresh"), 0.1, timeout = 240000L)
    e2e_click_da_run(driver, omic, timeout = 240000L)
    t$settle(); Sys.sleep(20); t$settle()
    message("---- second run: ", t$page("da_status"))
    publish("second analysis")
    expect_true(any(grepl("0.1", seen, fixed = TRUE)))
  }), finally = e2e_stop_driver(driver))
})
