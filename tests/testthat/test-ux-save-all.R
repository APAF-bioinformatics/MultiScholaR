# "Save All" of the interactive volcano's table (Glimma), pressed in a plain headless Chrome. The page is a real Glimma
# widget in the frame the differential analysis tabs make. Without the repair's page script (v0.9-staging has no
# `daVolcanoPageDocument`) the page is put in the frame as it is.

test_that("Save All saves every row in the frame that opens no dialog", {
  skip_if_not_installed("chromote")
  skip_if_not_installed("Glimma")
  skip_if_not(rmarkdown::pandoc_available())
  genes <- 60L
  set.seed(1)
  counts <- matrix(stats::rpois(genes * 6L, 50), genes, dimnames = list(sprintf("g%02d", seq_len(genes)), paste0("s", 1:6)))
  widget <- Glimma::glimmaXY(x = stats::rnorm(genes), y = stats::runif(genes), counts = counts,
    groups = rep(c("a", "b"), each = 3L), transform.counts = "none", html = NULL)
  file <- tempfile(fileext = ".html")
  htmlwidgets::saveWidget(widget, file, selfcontained = TRUE)
  page <- paste(readLines(file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (exists("daVolcanoPageDocument")) page <- daVolcanoPageDocument(page)
  frame <- omicDaVolcanoPageFrame(shiny::tags$iframe(srcdoc = page, style = "width:1200px;height:820px;",
    title = "Interactive volcano b_vs_a=b-a"))
  parent <- tempfile(fileext = ".html")
  writeLines(paste0("<!doctype html><html><body>", as.character(frame), "</body></html>"), parent, useBytes = TRUE)
  browser <- chromote::ChromoteSession$new()
  withr::defer(browser$close())
  browser$Page$navigate(paste0("file://", parent))
  evaluate <- function(script) browser$Runtime$evaluate(script, returnByValue = TRUE)$result$value
  inside <- "document.querySelector('iframe').contentWindow"
  link <- paste0("Array.from(", inside, ".document.querySelectorAll('a')).find(a => a.innerText === 'Save All')")
  ready <- function() isTRUE(evaluate(paste0("!!(", inside, " && ", link, ")")))
  for (i in seq_len(100L)) {
    if (ready()) break
    Sys.sleep(0.2)
  }
  expect_true(ready())
  # what FileSaver would be handed
  evaluate(paste0(inside, ".saveAs = function(blob) { blob.text().then(t => window.savedRows = t.split('\\r\\n').length - 1) }"))
  evaluate(paste0(link, ".click()"))
  Sys.sleep(2)
  expect_identical(evaluate("window.savedRows || 0"), genes)
  # the frame still opens no dialog
  expect_false(grepl("allow-modals", as.character(frame), fixed = TRUE))
})
