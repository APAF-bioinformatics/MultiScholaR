# Audit probe (not for merge): Ensembl identifiers, an empty box at import, the number typed on the Enrichment page, Save again.
say <- function(...) cat("\nZH ", ..., "\n", sep = "")

test_that("the second Save finds the typed number, with the table held as the running application holds it", {
  withr::local_envvar(MULTISCHOLAR_TEST_MODE = "false")
  ids <- sprintf("ENSP%011d", 1:30); table <- data.frame(Protein.Ids = rep(ids, 2), Run = rep(c("a", "b"), each = 30L), Intensity = 1, stringsAsFactors = FALSE)
  told <- character(); converted <- character()
  testthat::local_mocked_bindings(convertEnsemblToUniprot = function(protein_ids, organism, ...) { converted <<- c(converted, paste(length(protein_ids), "ids as", organism)); stop("the probe stops here") }, .package = "MultiScholaR")
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { told <<- c(told, paste(as.character(ui), collapse = " ")); invisible("x") }, showModal = function(...) invisible(NULL), removeModal = function(...) invisible(NULL), .package = "shiny")
  for (type in c("LFQ", "DIA")) for (held in c("a plain table", "stored, as setDIAOwnedPayload does")) {
    root <- withr::local_tempdir(); paths <- goPropPaths(root); for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "zzh", type), WorkflowState$new(audit_enabled = FALSE)); manager$.context$reference_states <- TRUE; manager$setWorkflowType(type)
    told <- converted <- character()
    tryCatch(shiny::testServer(function(input, output, session) {}, {
      bus <- shiny::reactiveValues(state_manager = manager, taxon_id = NA_real_, taxon_id_entered = "9606", organism_name = "", column_mapping = list(protein_col = "Protein.Ids"), tab_status = list())
      withDIAStateScope(manager, function() shiny::isolate({
        if (startsWith(held, "stored")) setDIAOwnedPayload(bus, "data_cln", table) else bus$data_cln <- table
        say(type, ", ", held, ": a reference ", isSavedWorkflowReference(bus$data_cln), "; number the Save uses: ", protDesignLookupTaxon(bus))
        tryCatch(suppressWarnings(utils::capture.output(completeProtDesignPostCheckpoint(bus, paths, session, successMessage = "saved"))), error = function(e) say("   stopped: ", conditionMessage(e)))
      }))
      say("   conversion asked: ", if (length(converted)) converted else "no", "; told: ", substr(gsub("\\s+", " ", paste(told, collapse = " // ")), 1, 600))
    }), error = function(e) say("!! ", conditionMessage(e)))
    closeDIAStateAdapter(manager)
  }
  expect_true(TRUE)
})

test_that("how a running project holds the table after Save Design", {
  exprs <- parse(testthat::test_path("test-kit277-resave-carried-through.R"), keep.source = FALSE)
  for (e in exprs) if (!(is.call(e) && identical(e[[1L]], quote(test_that)))) eval(e, envir = environment())
  for (lane in c("prot_lfq", "prot_dia", "prot_tmt")) {
    out <- tryCatch(kit277Lane(lane, "design", function(api, probe) { held <- probe$bus("data_cln"); list(reference = isSavedWorkflowReference(held), class = class(held), names = names(held), column = probe$bus("column_mapping")$protein_col) }), error = function(e) conditionMessage(e))
    say(lane, " after the design was saved: ", if (is.list(out)) paste0("a reference ", out$reference, "; class ", paste(out$class, collapse = "/"), "; fields ", paste(utils::head(out$names, 8), collapse = ","), "; identifier column ", out$column) else out)
  }
  expect_true(TRUE)
})
