# Audit probe (not for merge): what writes the Enrichment organism box, and when.
say <- function(...) cat("\nZI ", ..., "\n", sep = "")
test_that("the box follows the project", {
  wrote <- character()
  testthat::local_mocked_bindings(updateTextInput = function(session, inputId, value, ...) { wrote <<- c(wrote, paste0("[", as.character(value), "]")); invisible(NULL) }, .package = "shiny")
  config <- omicGuiConfig("proteomics")$enrichment
  run <- function(name, taxon, typed, step, stamp = 1) {
    bus <- shiny::reactiveValues(taxon_id = taxon, organism_name = "", processing_log = list(setup_import = list(timestamp = stamp)), tab_status = list())
    tryCatch(shiny::testServer(function(input, output, session) registerOmicEnrichBusObservers(session, bus, config), {
      session$setInputs(organism_taxid = if (protOrganismTaxonUnset(taxon)) "" else as.character(taxon)); session$flushReact()
      session$setInputs(organism_taxid = typed); session$flushReact(); wrote <<- character()
      step(bus); session$flushReact()
      say(name, ": typed ", typed, ", project ", format(taxon), " -> box written ", if (length(wrote)) paste(wrote, collapse = " ") else "never", "; kept for the Save: [", shiny::isolate(bus$taxon_id_entered), "]")
    }), error = function(e) say("!! ", name, ": ", conditionMessage(e)))
  }
  log <- function(bus, ...) shiny::isolate(bus$processing_log <- utils::modifyList(bus$processing_log, list(...)))
  for (none in list(NA_real_)) {
    run("other steps write their log", none, "9606", function(bus) { log(bus, quality_control = list(done = TRUE)); shiny::isolate(bus$tab_status <- list(design_matrix = "complete")) })
    run("the import's log is changed in place (same time)", none, "9606", function(bus) shiny::isolate(bus$processing_log$setup_import$organism <- "x"))
    run("a new import without a number", none, "9606", function(bus) shiny::isolate(bus$processing_log$setup_import <- list(timestamp = 2)))
    run("a failed import puts the old log back", none, "9606", function(bus) { old <- shiny::isolate(bus$processing_log); shiny::isolate(bus$processing_log$setup_import <- NULL); shiny::isolate(bus$processing_log <- old) })
    run("another project's folder without a number (Design import)", none, "9606", function(bus) { shiny::isolate(bus$taxon_id <- NA_integer_); shiny::isolate(bus$design_folder_foreign <- TRUE); signalOmicsDesignImported(NULL, bus) })
    run("a session without a number is loaded", none, "9606", function(bus) bus$session_reloaded <- Sys.time())
    run("a project without a number is opened", none, "9606", function(bus) { bus$taxon_id <- NULL; bus$native_session_restored <- Sys.time() })
  }
  run("the same project is loaded again, number held", 9606, "10090", function(bus) bus$session_reloaded <- Sys.time())
  run("a new import with the same number", 9606, "10090", function(bus) shiny::isolate(bus$processing_log$setup_import <- list(timestamp = 2)))
  run("other steps write their log, number held", 9606, "10090", function(bus) log(bus, quality_control = list(done = TRUE)))
  run("a project without a number after one with", 9606, "9606", function(bus) { bus$taxon_id <- NULL; bus$native_session_restored <- Sys.time() })
  run("a project with another number", 9606, "9606", function(bus) { bus$taxon_id <- 10090; bus$native_session_restored <- Sys.time() })
  expect_true(TRUE)
})
test_that("a lookup that failed: does Run ask again, and the source of a folder's number", {
  folder <- withr::local_tempdir()
  for (source in list("fasta", "user", "default", NULL)) {
    jsonlite::write_json(list(organism = Filter(Negate(is.null), list(taxon_id = "10090", organism_name = "Mus musculus", source = source))), file.path(folder, "analysis_record.json"), auto_unbox = TRUE)
    for (window in list(list(NA_integer_, ""), list(10090L, "Mus musculus"), list(NA_integer_, "my mouse"))) {
      got <- protDesignFolderOrganism(folder, window[[1]], window[[2]])
      bus <- list2env(list(prot_design_folder_organism = protDesignFolderSource(folder, window[[1]])))
      say("folder source ", format(source), ", window [", window[[1]], "] [", window[[2]], "] -> ", got$taxon_id, " ", got$organism_name, ", recorded source ", format(protDesignOrganismSource(bus, got$taxon_id, got$organism_name)))
    }
  }
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  asked <- 0L; quant <- data.frame(Protein.Ids = c("P04637", "P00533"), a = 1:2, stringsAsFactors = FALSE)
  setClass("ZziObject", representation(protein_quant_table = "data.frame", protein_id_column = "character"), where = globalenv()); withr::defer(removeClass("ZziObject", where = globalenv()))
  for (kind in c("no answer (empty table)", "an error")) {
    bus <- shiny::reactiveValues(); asked <- 0L; root <- withr::local_tempdir()
    look <- function(...) { asked <<- asked + 1L; if (kind == "an error") stop("lookup stopped"); utils::head(data.frame(Entry = "x"), 0L) }
    for (press in 1:2) out <- shiny::isolate(resolveProtEnrichUniprotAnnotations(bus, list(source_dir = root, results_dir = root), methods::new("ZziObject", protein_quant_table = quant, protein_id_column = "Protein.Ids"), 9606, getUniprotAnnotationsFn = look))
    say("lookup ends with ", kind, ": two presses of Run ask UniProt ", asked, " time(s)")
  }
  expect_true(TRUE)
})
