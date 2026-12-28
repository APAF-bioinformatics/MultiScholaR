# Made-up data only. A column chosen by hand in the recognised format's lists survives a later read, or one line says
# why not.
library(testthat)

test_that("metabolomics: a hand-chosen ID column stays over a later read, or a line says it changed", {
  directory <- withr::local_tempdir()
  write <- function(name, columns) {
    x <- as.data.frame(stats::setNames(lapply(columns, function(column) paste0(column, "_", 1:4)), columns),
      check.names = FALSE)
    for (s in c("KO_1", "KO_2", "WT_1", "WT_2")) x[[s]] <- c(10.5, 20.5, 30.5, 40.5)
    path <- file.path(directory, name)
    utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
    path
  }
  full <- write("full.tsv", c("Alignment ID", "Metabolite name"))
  without <- write("without.tsv", "Alignment ID")
  bad <- file.path(directory, "bad.tsv")
  set.seed(1224)
  writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad)
  upload <- function(path) data.frame(name = basename(path), size = file.size(path), type = "", datapath = path,
    stringsAsFactors = FALSE)
  config <- omicGuiConfig("metabolomics")
  id <- config$import$inputs[["id_col"]]
  selected <- NULL
  notes <- character()
  testthat::local_mocked_bindings(
    updateSelectInput = function(session, inputId, ..., choices = NULL, selected = NULL) {
      if (identical(inputId, id)) selected <<- c(selected, list(list(choices = unlist(choices), selected = selected)))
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
  last <- function() {
    sent <- selected[[length(selected)]]
    unname(as.character(c(unlist(sent$selected), sent$choices))[1L])
  }
  read <- function(session, path) {
    session$setInputs(assay1_file_std = upload(path))
    last()
  }
  suppressWarnings(suppressMessages(shiny::testServer(module, args = list(id = "card", config = config), {
    session$flushReact()
    auto <- read(session, full)
    hand <- "Metabolite name"
    expect_false(identical(auto, hand))
    do.call(session$setInputs, stats::setNames(list(hand), id))
    expect_identical(read(session, full), hand)
    do.call(session$setInputs, stats::setNames(list(hand), id))
    session$setInputs(assay1_file_std = upload(bad))
    do.call(session$setInputs, stats::setNames(list(""), id))
    expect_identical(read(session, full), hand)
    expect_length(notes, 0L)
    expect_identical(read(session, without), auto)
    expect_length(notes, 1L)
    expect_match(notes, hand, fixed = TRUE)
  })))
})
