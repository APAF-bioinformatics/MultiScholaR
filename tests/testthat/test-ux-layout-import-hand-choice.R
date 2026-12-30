# Made-up data only. A column chosen by hand in the recognised format's lists survives a later read, or one line says
# why not.
library(testthat)

# The browser's part is played here: after a read it reports the chosen name back; an emptied list reports nothing.
# (testServer also sees the server's own variables: the names here must differ from them.)
hand_case <- function(body) {
  directory <- withr::local_tempdir()
  write <- function(name, columns) {
    x <- as.data.frame(stats::setNames(lapply(columns, function(column) paste0(column, "_", 1:4)), columns),
      check.names = FALSE)
    for (s in c("KO_1", "KO_2", "WT_1", "WT_2")) x[[s]] <- c(10.5, 20.5, 30.5, 40.5)
    path <- file.path(directory, name)
    utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
    path
  }
  bad <- file.path(directory, "bad.tsv")
  set.seed(1224)
  writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad)
  files <- list(full = write("full.tsv", c("Alignment ID", "Metabolite name")),
    without = write("without.tsv", "Alignment ID"), unknown = write("unknown.tsv", c("Code", "Remark")),
    unknown2 = write("unknown2.tsv", c("Code", "Note")), bad = bad)
  config <- omicGuiConfig("metabolomics")
  column_id <- config$import$inputs[["id_col"]]
  asked <- NULL
  notes <- character()
  testthat::local_mocked_bindings(
    updateSelectInput = function(session, inputId, ..., choices = NULL, selected = NULL) {
      if (identical(inputId, column_id)) asked <<- list(choices = unlist(choices), selected = selected)
      invisible(NULL)
    },
    showNotification = function(ui, ...) {
      notes <<- c(notes, paste(as.character(ui), collapse = ""))
      invisible(NULL)
    }, .package = "shiny")
  module <- function(id, config) shiny::moduleServer(id, function(input, output, session) {
    omicImportFeatureTableServer(input, output, session, workflow_data = list(tab_status = list()),
      experiment_paths = list(), volumes = character(), config = config, complete = function(...) invisible(NULL))
  })
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
  suppressWarnings(suppressMessages(shiny::testServer(module, args = list(id = "card", config = config), {
    session$flushReact()
    choose <- function(value) do.call(session$setInputs, stats::setNames(list(value), column_id))
    read <- function(name) {
      asked <<- NULL
      session$setInputs(assay1_file_std = data.frame(name = paste0(name, ".tsv"), size = file.size(files[[name]]),
        type = "", datapath = files[[name]], stringsAsFactors = FALSE))
      shown <- if (is.null(asked$selected)) unname(asked$choices[1L]) else unname(as.character(unlist(asked$selected))[1L])
      if (length(shown) && !is.na(shown) && nzchar(shown)) choose(shown)
      shown
    }
    body(read, choose, function() notes)
  })))
}

test_that("metabolomics: a user who never chose a column is not told that one was chosen", {
  hand_case(function(read, choose, notes) {
    auto <- read("full")
    read("unknown")
    read("unknown2")
    expect_length(notes(), 0L)
    expect_identical(read("full"), auto)
    expect_length(notes(), 0L)
  })
})

test_that("metabolomics: a hand-chosen ID column stays over a later read, or a line says why not", {
  hand_case(function(read, choose, notes) {
    auto <- read("full")
    hand <- "Metabolite name"
    expect_false(identical(auto, hand))
    choose(hand)
    expect_identical(read("full"), hand)
    read("bad")
    expect_identical(read("full"), hand)
    expect_length(notes(), 0L)
    expect_identical(read("without"), auto)
    expect_length(notes(), 1L)
    expect_match(notes(), hand, fixed = TRUE)
    read("full")
    choose(hand)
    read("unknown")
    expect_length(notes(), 2L)
    # A file of no known format gets no selection from the app, so the list shows its first name.
    expect_match(notes()[2L], 'is now "Code"', fixed = TRUE)
  })
})
