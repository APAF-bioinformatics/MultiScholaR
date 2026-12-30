# Audit probe (not for merge): the load notice with a typed organism number and a typed cutoff.
say <- function(...) cat("\nZJ ", ..., "\n", sep = "")
test_that("the load notice", {
  shown <- list(); boxes <- character()
  testthat::local_mocked_bindings(updateTextInput = function(session, inputId, value, ...) { boxes <<- c(boxes, paste0("organism [", as.character(value), "]")); invisible(NULL) },
    updateNumericInput = function(session, inputId, value, ...) { boxes <<- c(boxes, paste0("cutoff [", value, "]")); invisible(NULL) },
    showNotification = function(ui, ..., id = NULL) { shown[[length(shown) + 1L]] <<- gsub("\n+", " | ", paste(as.character(ui), collapse = " ")); invisible("x") }, .package = "shiny")
  config <- omicGuiConfig("proteomics")$enrichment
  run <- function(name, taxon, number, cutoff, new, da = 0.01, flags = c("native_session_restored", "session_reloaded"), notice = "This session loaded.", before = NULL, times = 1L) {
    bus <- shiny::reactiveValues(taxon_id = NULL, processing_log = list(setup_import = list(timestamp = 1)))
    tryCatch(shiny::testServer(function(input, output, session) {
      registerOmicEnrichBusObservers(session, bus, config)
      registerOmicEnrichCutoffStart(session, output, input, bus, config, shiny::reactiveVal(NULL), shiny::reactiveVal(FALSE))
    }, {
      session$setInputs(organism_taxid = "", q_cutoff = 0.05); bus$taxon_id <- taxon; session$flushReact()
      session$setInputs(organism_taxid = if (protOrganismTaxonUnset(taxon)) "" else format(taxon, scientific = FALSE)); session$flushReact()
      if (!is.null(before)) showOmicSessionLoadedNotice(session, before, 10)
      if (!is.null(number)) session$setInputs(organism_taxid = number)
      if (!is.null(cutoff)) session$setInputs(q_cutoff = cutoff)
      session$flushReact(); shown <<- list(); boxes <<- character()
      for (k in seq_len(times)) {
        bus$taxon_id <- new; bus$da_ui_params <- list(q_value_threshold = da)
        for (f in flags) bus[[f]] <- Sys.time() + k
        if (!is.null(notice)) showOmicSessionLoadedNotice(session, notice, 10)
        session$flushReact()
      }
      say(name, ": ", length(shown), " notice(s); last: ", if (length(shown)) shown[[length(shown)]] else "none", " ## boxes: ", paste(boxes, collapse = " "))
    }), error = function(e) say("!! ", name, ": ", conditionMessage(e)))
  }
  run("both typed, another project", 9606, "562", 0.2, 10090)
  run("number typed, another project without one", 9606, "562", NULL, NULL)
  run("own session again, project 9606, typed 10090", 9606, "10090", NULL, 9606)
  run("own session again, project without a number, typed 9606", NA_real_, "9606", NULL, NA_real_)
  run("nothing typed, another project", 9606, NULL, NULL, 10090)
  run("nothing typed, project without a number to one with", NA_real_, NULL, NULL, 10090)
  run("typed the number the session holds", 9606, "10090", NULL, 10090)
  run("typed with blanks", 9606, " 10090 ", NULL, 10090)
  run("box emptied by hand", 9606, "", NULL, 9606)
  run("both typed, loaded twice before the boxes answer", 9606, "562", 0.2, 10090, times = 2L)
  run("opened by a route without this notice, after an earlier load", 9606, "562", NULL, 10090, flags = "native_session_restored", notice = NULL, before = "EARLIER session loaded.")
  run("opened by a route without this notice, no earlier load", 9606, "562", NULL, 10090, flags = "native_session_restored", notice = NULL)
  run("number 100000 of the project, nothing typed", 100000, NULL, NULL, 9606)
  expect_true(TRUE)
})
