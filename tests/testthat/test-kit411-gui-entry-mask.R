# KIT-411: the gui-entry mask learns plotly's ids (any length) from the payload, and a digest that differs from the oracle is explained
# at capture time. Test tooling only; the payload below has the shape of a plotly_build() JSON payload (cur_data, the visdat key, the attrs key).

kit411Payload <- function(id) {
  sprintf(paste0('{"x":{"visdat":{"%1$s":["function () ","plotlyVisDat"]},"cur_data":"%1$s","attrs":{"%1$s":{"x":[1,2],"type":"bar","inherit":true}},',
    '"layout":{"title":"t"},"dependencies":[{"name":"plotly-binding","version":"4.12.1","src":{"href":"plotly-binding-4.12.1"}}]},"evals":[],"jsHooks":[]}'), id)
}

test_that("KIT-411: a plotly id of any length is masked to the same text as a long id", {
  long <- guiEntryMask(kit411Payload("a1b2c3d4e5f6"))
  expect_identical(guiEntryMask(kit411Payload("1a2b3")), long)
  expect_identical(guiEntryMask(kit411Payload("ab12cd")), long)
  expect_false(grepl("1a2b3", guiEntryMask(kit411Payload("1a2b3")), fixed = TRUE))
})

test_that("KIT-411: every visdat key is learned, ggplotly layers included", {
  layers <- function(a, b) paste0('{"x":{"visdat":{"', a, '":["function (y) ","x"],"', b, '":["function (y) ","x"]},"cur_data":"', a,
    '","attrs":{"', a, '":{"type":"scatter"},"', b, '":{"type":"scatter"}}}}')
  expect_identical(guiEntryMask(layers("1a2b3", "4c5d6")), guiEntryMask(layers("a1b2c3d4e5f6", "f6e5d4c3b2a1")))
})

test_that("KIT-411 guards: normal text is byte-identical, other ids and names are not masked", {
  expected <- gsub("ID", "<HEX>", kit411Payload("ID"), fixed = TRUE)
  expect_identical(guiEntryMask(kit411Payload("a1b2c3d4e5f6")), expected)
  expect_identical(guiEntryMask('<div id="prot-design-save">'), '<div id="prot-design-save">')
  expect_identical(guiEntryMask("plotly-binding-4.12.1"), "plotly-binding-4.12.1")
  # a ten-plus run and a plain word keep their masking; a learned id inside a longer word is left alone
  text <- paste0(kit411Payload("ab12cd"), ' deadbeef01234 face xab12cdy')
  masked <- guiEntryMask(text)
  expect_true(grepl(" <HEX> face xab12cdy$", masked))
})

test_that("KIT-411: guiEntryCompareSteps explains a differing digest and stays silent for an equal one", {
  expect_true(is.function(get0("guiEntryCompareSteps")))
  skip_if_not(is.function(get0("guiEntryCompareSteps")))
  oracle <- list(s1 = list(outputs = list(plot = "<text> aaa", other = "<text> same")), s2 = list(outputs = list(plot = "<text> bbb")))
  steps <- list(s1 = list(outputs = list(plot = "<text> xxx", other = "<text> same")), s2 = list(outputs = list(plot = "<text> bbb")))
  masked <- paste0('{"cur":"<HEX>","k":"ab12cd","z":1}')
  kept <- list(s1 = list(plot = list(masked = masked, raw = "RAW1"), other = list(masked = "m", raw = "r")), s2 = list(plot = list(masked = "m2", raw = "r2")))

  withr::local_envvar(MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = NA)
  printed <- utils::capture.output(lines <- guiEntryCompareSteps(steps, oracle, kept, lane = "l1"))
  expect_length(lines, 1L)
  expect_identical(printed, lines)
  expect_match(lines, "lane=l1 step=s1 output=plot masked_length=", fixed = TRUE)
  expect_match(lines, "\"ab12cd\"", fixed = TRUE)
  expect_false(grepl("step=s2|output=other", lines))
  expect_length(guiEntryCompareSteps(steps, oracle, list(s2 = kept$s2), lane = "l1", print = FALSE), 0L)

  dir <- withr::local_tempdir()
  withr::local_envvar(MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = dir)
  lines <- guiEntryCompareSteps(steps, oracle, kept, lane = "l1", print = FALSE)
  expect_match(lines, paste0("written=", dir), fixed = TRUE)
  expect_identical(readLines(file.path(dir, "kit411-differs", "l1", "s1", "plot.masked.txt")), masked)
  expect_identical(readLines(file.path(dir, "kit411-differs", "l1", "s1", "plot.raw.txt")), "RAW1")
  expect_false(file.exists(file.path(dir, "kit411-differs", "l1", "s1", "other.masked.txt")))
})

test_that("KIT-411: at capture, RECORD_DIR gets every digested output's masked text and a differing one is kept", {
  expect_true(is.function(get0("guiEntryNoteDigested")))
  skip_if_not(is.function(get0("guiEntryNoteDigested")))
  state <- guiEntryCompareState
  old <- as.list(state)
  withr::defer({ rm(list = ls(state), envir = state); for (n in names(old)) assign(n, old[[n]], envir = state) })
  dir <- withr::local_tempdir()
  withr::local_envvar(MULTISCHOLAR_GUI_ENTRY_RECORD_DIR = dir)
  long <- paste0(kit411Payload("ab12cd"), strrep(" pad", 300))
  masked <- guiEntryMask(long)
  digest <- paste("<text>", digest::digest(masked, algo = "sha256", serialize = FALSE))
  state$active <- TRUE; state$lane <- "lane1"; state$step <- "s1"; state$kept <- list()
  state$oracle <- list(s1 = list(outputs = list(plot = digest, other = "<text> different")))
  expect_identical(guiEntryOutputValue(long, character(), "plot"), digest)
  expect_identical(guiEntryOutputValue(long, character(), "other"), digest)
  expect_true(file.exists(file.path(dir, "kit411-text", "lane1", "s1", "plot.masked.txt")))
  expect_true(file.exists(file.path(dir, "kit411-text", "lane1", "s1", "other.masked.txt")))
  expect_null(state$kept$s1$plot)
  expect_identical(state$kept$s1$other$raw, long)
  # no oracle (FREEZE=1 or no file): nothing is kept
  state$oracle <- NULL; state$kept <- list()
  guiEntryOutputValue(long, character(), "plot")
  expect_length(state$kept, 0L)
})
