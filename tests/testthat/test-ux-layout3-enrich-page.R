# S-25 and VAL-1263 / S-13 on the Enrichment page: the cutoff starts from the differential analysis's; an empty organism box
# says the names were looked up for all species; a strain shows both numbers.
library(testthat)

test_that("S-25: the cutoff starts from the differential analysis, a typed value stays and a shown run keeps its own", {
  sent <- numeric()
  testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, value, ...) sent <<- c(sent, value),
    .package = "shiny")
  workflow <- shiny::reactiveValues()
  config <- omicGuiConfig("proteomics")$enrichment
  ran <- shiny::reactiveVal(NULL)
  stale <- shiny::reactiveVal(FALSE)
  shiny::testServer(function(input, output, session) {
    registerOmicEnrichCutoffStart(session, output, input, workflow, config, ran, stale)
  }, {
    note <- function() paste(output$da_threshold_note$html, collapse = "")
    session$setInputs(q_cutoff = 0.05)
    session$flushReact()
    expect_length(sent, 0L)
    workflow$da_ui_params <- list(q_value_threshold = 0.01)
    session$flushReact()
    expect_identical(sent, 0.01)
    session$setInputs(q_cutoff = 0.01)
    expect_match(note(), "Taken from the differential analysis.", fixed = TRUE)
    # the results shown are a run made with another value: the box keeps the run's
    ran(list(q_cutoff = 0.1))
    session$flushReact()
    expect_identical(sent, c(0.01, 0.1))
    session$setInputs(q_cutoff = 0.1)
    expect_match(note(), "Your differential analysis used 0.01.", fixed = TRUE)
    # that run out of date after another differential analysis: the box starts from the new one
    stale(TRUE)
    workflow$da_ui_params <- list(q_value_threshold = 0.02)
    session$flushReact()
    expect_identical(sent, c(0.01, 0.1, 0.02))
    session$setInputs(q_cutoff = 0.02)
    # typed by hand: nothing changes it any more
    session$setInputs(q_cutoff = 0.2)
    workflow$da_ui_params <- list(q_value_threshold = 0.03)
    session$flushReact()
    expect_identical(sent, c(0.01, 0.1, 0.02))
    expect_match(note(), "Your differential analysis used 0.03.", fixed = TRUE)
    # a loaded session starts over
    workflow$session_reloaded <- 1
    session$flushReact()
    expect_identical(sent, c(0.01, 0.1, 0.02, 0.03))
  })
})

test_that("S-25: a typed value stays when it equals the start value or the differential analysis's", {
  sent <- numeric()
  testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, value, ...) sent <<- c(sent, value),
    .package = "shiny")
  workflow <- shiny::reactiveValues()
  tab <- shiny::reactiveVal("a")
  shiny::testServer(function(input, output, session) {
    registerOmicEnrichCutoffStart(session, output, input, workflow, omicGuiConfig("proteomics")$enrichment,
      shiny::reactiveVal(NULL), shiny::reactiveVal(FALSE), tab)
  }, {
    note <- function() paste(output$da_threshold_note$html, collapse = "")
    session$setInputs(q_cutoff = 0.05)
    workflow$da_ui_params <- list(q_value_threshold = 0.01)
    session$flushReact()
    session$setInputs(q_cutoff = 0.01)
    session$setInputs(q_cutoff = 0.05) # typed back to the value the box started with
    tab("b")
    session$flushReact()
    expect_identical(sent, 0.01)
    # typed, and equal to the analysis's: the page did not fill it, and a later analysis leaves it
    session$setInputs(q_cutoff = 0.01)
    expect_false(grepl("Taken from", note(), fixed = TRUE))
    workflow$da_ui_params <- list(q_value_threshold = 0.02)
    session$flushReact()
    expect_identical(sent, 0.01)
  })
})

test_that("S-25: a load that replaces a typed cutoff says so in the load's own notice", {
  shown <- list()
  testthat::local_mocked_bindings(updateNumericInput = function(...) invisible(NULL),
    showNotification = function(ui, ..., id = NULL) shown[[length(shown) + 1L]] <<- list(text = ui, id = id),
    .package = "shiny")
  workflow <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) {
    registerOmicEnrichCutoffStart(session, output, input, workflow, omicGuiConfig("proteomics")$enrichment,
      shiny::reactiveVal(NULL), shiny::reactiveVal(FALSE))
  }, {
    session$setInputs(q_cutoff = 0.05)
    # nothing typed: the load's notice stays as it is
    showOmicSessionLoadedNotice(session, "Session loaded.", 10)
    workflow$session_reloaded <- 1
    session$flushReact()
    expect_length(shown, 1L)
    session$setInputs(q_cutoff = 0.2)
    showOmicSessionLoadedNotice(session, "Session loaded.", 10)
    workflow$session_reloaded <- 2
    session$flushReact()
    expect_length(shown, 3L)
    expect_identical(shown[[3L]]$id, shown[[2L]]$id)
    # an emptied box holds no typed value to name
    session$setInputs(q_cutoff = NA_real_)
    workflow$session_reloaded <- 3
    session$flushReact()
    expect_length(shown, 3L)
    expect_identical(shown[[3L]]$text, paste("Session loaded.", paste("The significance cutoff you had typed on the",
      "Enrichment page (0.2) was not kept: the box is back at its start value, 0.05."), sep = "\n\n"))
    # a session that holds a value: the box takes it, and it is named as the session's
    session$setInputs(q_cutoff = 0.2)
    showOmicSessionLoadedNotice(session, "Session loaded.", 10)
    workflow$da_ui_params <- list(q_value_threshold = 0.01)
    workflow$session_reloaded <- 4
    session$flushReact()
    expect_match(shown[[length(shown)]]$text, "replaced by the loaded session's: the box now shows 0.01.", fixed = TRUE)
  })
})

test_that("VAL-1263: a load that replaces or empties a typed organism number says so in the load's notice", {
  shown <- list()
  testthat::local_mocked_bindings(updateTextInput = function(...) invisible(NULL),
    showNotification = function(ui, ..., id = NULL) shown[[length(shown) + 1L]] <<- ui, .package = "shiny")
  workflow <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) {
    registerOmicEnrichBusObservers(session, workflow, list(taxon = list(prefill_from = "taxon_id")))
  }, {
    loads <- 0L
    load <- function(taxon) {
      showOmicSessionLoadedNotice(session, "Session loaded.", 10)
      shown <<- list()
      loads <<- loads + 1L
      workflow$taxon_id <- taxon
      workflow$session_reloaded <- loads
      session$flushReact()
    }
    session$setInputs(organism_taxid = "")
    load(9606) # an empty box: nothing to say
    expect_length(shown, 0L)
    session$setInputs(organism_taxid = "9606") # the page's own value comes back from the box
    load(10090) # not typed: nothing to say
    expect_length(shown, 0L)
    session$setInputs(organism_taxid = "10090")
    session$setInputs(organism_taxid = "4932") # typed
    load(4932) # the same number
    expect_length(shown, 0L)
    session$setInputs(organism_taxid = "562")
    load(9606)
    expect_identical(shown, list(paste("Session loaded.", paste("The organism number you had typed on the Enrichment page",
      "(562) was replaced by the loaded session's: the box now shows 9606."), sep = "\n\n")))
    session$setInputs(organism_taxid = "9606")
    session$setInputs(organism_taxid = "10116")
    load(NULL)
    expect_identical(shown, list(paste("Session loaded.", paste("The organism number you had typed on the Enrichment page",
      "(10116) was not kept: the loaded session holds none, so the box is empty."), sep = "\n\n")))
  })
})

test_that("VAL-1263 and S-13: the page says what an empty box means, and names both numbers of a strain", {
  testthat::local_mocked_bindings(omicEnrichSetRunEnabled = function(session, on) NULL)
  workflow <- shiny::reactiveValues()
  shiny::testServer(function(input, output, session) {
    runOmicEnrichServer(input, output, session, "x", workflow,
      list(source_dir = withr::local_tempdir(), pathway_dir = "/p"), omicGuiConfig("proteomics")$enrichment, NULL)
  }, {
    session$setInputs(organism_taxid = "", q_cutoff = 0.05)
    session$flushReact()
    expect_null(output$organism_note)
    workflow$uniprot_dat_cln <- data.frame(Entry = "P1", Organism..ID. = 9606L)
    session$flushReact()
    expect_match(paste(output$organism_note$html, collapse = ""), "looked up for all species", fixed = TRUE)
    session$setInputs(organism_taxid = "559292")
    session$flushReact()
    expect_null(output$organism_note)
    expect_match(output$analysis_method_display, "for Saccharomyces cerevisiae (taxonomy ID 4932, used for 559292)",
      fixed = TRUE)
  })
})
