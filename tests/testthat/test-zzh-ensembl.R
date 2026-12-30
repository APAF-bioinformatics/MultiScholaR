# Audit probe (not for merge): Ensembl identifiers; the number typed at the import against the number typed later on the Enrichment page.
say <- function(...) cat("\nZH ", ..., "\n", sep = "")
test_that("a second Save with the number typed on the Enrichment page gives what an import with the number gives", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  accessions <- c("P04637", "P00533", "P02768", "P00549", "P01308"); ids <- sprintf("ENSP%011d", seq_along(accessions))
  told <- asked <- queries <- character()
  testthat::local_mocked_bindings(gconvert = function(query, organism, ...) { asked <<- c(asked, paste(length(query), "as", organism)); data.frame(input = query, target = accessions[match(query, ids)], stringsAsFactors = FALSE) }, .package = "gprofiler2")
  testthat::local_mocked_bindings(req_perform = function(req, ...) { q <- utils::URLdecode(httr2::url_parse(req$url)$query$query); queries <<- c(queries, sub(".*\\)", "...)", q)); known <- accessions[vapply(accessions, grepl, NA, x = q, fixed = TRUE)]
    httr2::response(200L, headers = list(`content-type` = "text/plain"), body = charToRaw(paste0("Entry\tGene Names\tGene Ontology IDs\n", paste0(known, "\tGENE", known, "\tGO:0005634\n", collapse = "")))) }, .package = "httr2")
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { told <<- c(told, paste(as.character(ui), collapse = " ")); invisible("x") }, showModal = function(...) invisible(NULL), removeModal = function(...) invisible(NULL), updateTextInput = function(session, inputId, value, ...) { cat("\nZH    box written: ", inputId, " = [", as.character(value), "]\n", sep = ""); invisible(NULL) }, .package = "shiny")
  for (type in c("LFQ", "TMT", "DIA", "DIA_LIMPA")) { made <- list()
    for (way in c("typed at the import", "typed later")) {
      root <- withr::local_tempdir(); paths <- goPropPaths(root); for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
      manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "zzh", type), WorkflowState$new(audit_enabled = FALSE)); manager$.context$reference_states <- TRUE; manager$setWorkflowType(type)
      table <- data.frame(Protein.Ids = c(ids, paste(ids[1:2], collapse = ";")), Run = "a", Intensity = 1, stringsAsFactors = FALSE)
      bus <- shiny::reactiveValues(state_manager = manager, taxon_id = if (way == "typed later") NA_real_ else 9606, organism_name = "", column_mapping = list(protein_col = "Protein.Ids"), tab_status = list())
      save <- function(session) tryCatch(suppressWarnings(utils::capture.output(withDIAStateScope(manager, function() shiny::isolate(completeProtDesignPostCheckpoint(bus, paths, session, successMessage = "saved"))))), error = function(e) say("   stopped: ", conditionMessage(e)))
      tryCatch(shiny::testServer(function(input, output, session) registerOmicEnrichBusObservers(session, bus, omicGuiConfig("proteomics")$enrichment), {
        withDIAStateScope(manager, function() shiny::isolate(setDIAOwnedPayload(bus, "data_cln", table)))
        session$setInputs(organism_taxid = ""); told <<- asked <<- queries <<- character()
        if (way == "typed later") { save(session); say(type, ", first Save without a number: conversion ", if (length(asked)) asked else "not asked", "; annotation rows ", NROW(shiny::isolate(bus$uniprot_dat_cln))); session$setInputs(organism_taxid = "9606"); session$flushReact(); told <<- asked <<- queries <<- character() }
        save(session)
      }), error = function(e) say("!! ", conditionMessage(e)))
      a <- shiny::isolate(bus$uniprot_dat_cln); made[[way]] <- a
      say(type, ", ", way, ": conversion ", if (length(asked)) paste(asked, collapse = "|") else "not asked", "; UniProt ", paste(queries, collapse = "|"), "; rows ", NROW(a), "; ids ", paste(utils::head(a$Original_Ensembl_ID, 2), collapse = ","), "; told: ", substr(gsub("\\s+", " ", paste(told, collapse = " // ")), 1, 200))
      closeDIAStateAdapter(manager)
    }
    plain <- lapply(made, function(a) lapply(as.list(a), function(v) { attributes(v) <- NULL; v })); at <- lapply(made, attributes)
    differ <- Filter(function(n) !identical(at[[1]][[n]], at[[2]][[n]]), union(names(at[[1]]), names(at[[2]])))
    say(type, ": every column and value the same: ", identical(plain[[1]], plain[[2]]), " (", length(plain[[1]]), " columns); attributes that differ: ", paste(vapply(differ, function(n) paste0(n, " (", paste(utils::head(format(at[[1]][[n]]), 2), collapse = ","), " / ", paste(utils::head(format(at[[2]][[n]]), 2), collapse = ","), ")"), ""), collapse = "; "))
  }
  expect_true(TRUE)
})
