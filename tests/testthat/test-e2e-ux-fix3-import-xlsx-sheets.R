library(testthat)

# P-3 in the real app: a workbook whose first sheet is one column of notes is refused by name; a workbook with a hidden
# first sheet and hidden rows is imported from its visible sheet, and the page says so. Made-up data only.

test_that("metabolomics: a sheet of notes is named; a hidden sheet is skipped and hidden rows are counted", {
  skip_if_no_e2e_browser()
  samples <- c("KO_1", "KO_2", "KO_3", "WT_1", "WT_2", "WT_3")
  values <- lapply(stats::setNames(seq_along(samples), samples), function(i) seq_len(30) * 100 + i)
  table <- data.frame(`Alignment ID` = seq_len(30), Name = paste("Metabolite", seq_len(30)), values,
    check.names = FALSE)
  dir <- file.path(tempdir(), paste0("xl3s-", Sys.getpid()))
  dir.create(dir, showWarnings = FALSE)
  notes <- file.path(dir, "notes_first.xlsx")
  openxlsx::write.xlsx(list(`Read me` = data.frame(`Read me` = c("Made-up data", "two lines"), check.names = FALSE),
    Data = table), notes)
  book <- openxlsx::createWorkbook()
  for (sheet in c("Old results", "Data")) {
    openxlsx::addWorksheet(book, sheet)
    openxlsx::writeData(book, sheet, if (sheet == "Data") table else table[1:5, ])
  }
  openxlsx::groupRows(book, "Data", rows = 3:5, hidden = TRUE)
  visibility <- openxlsx::sheetVisibility(book)
  visibility[[1L]] <- "hidden"
  openxlsx::sheetVisibility(book) <- visibility
  hidden <- file.path(dir, "hidden_first.xlsx")
  openxlsx::saveWorkbook(book, hidden)

  app <- .uxe_window("metabolomics", "XLSX-sheets")
  e2e_with_failure_artifacts(app$driver, "xlsx-sheets", {
    app$tab("import")
    choose <- function(path, shown) {
      e2e_upload_file(app$driver, app$input("import", "assay1_file_std"), path)
      Sys.sleep(5)
      e2e_wait_for_idle(app$driver, timeout = 300000L)
      app$text(app$input("import", shown))
    }
    refused <- choose(notes, "read_error")
    message("---- refused: ", refused)
    expect_match(refused, "sheet 'Read me', which was read, holds one single column", fixed = TRUE)
    expect_match(refused, "Put the data sheet first in the workbook", fixed = TRUE)
    card <- choose(hidden, "validation_summary")
    message("---- card: ", card)
    expect_match(card, "Validation Passed", fixed = TRUE)
    expect_match(card, "Sheet 'Data' was read: the first visible sheet with data of the 2 sheets", fixed = TRUE)
    expect_match(card, "3 hidden rows were read too.", fixed = TRUE)
    expect_match(card, "Metabolites: 30", fixed = TRUE)
    e2e_click_testid(app$driver, "metab-import-process", timeout = 300000L)
    e2e_answer_start_again(app$driver)
    e2e_wait_for_step_status(app$driver, "metabolomics", "setup_import", "complete", timeout = 300000L)
  })
})
