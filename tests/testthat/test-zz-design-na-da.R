# Probe (never merged): a design whose KO replicate numbers are all empty against the same design numbered, run to the
# DA table. Prints what each step holds; the only expectation is that the probe ran.

nada <- function(lane_id, empty) {
  if (empty) {
    save_design <- get("buildOmicsDesignSaveDesignMatrix", asNamespace("MultiScholaR"))
    validate <- get("validateOmicsDesignAlignment", asNamespace("MultiScholaR"))
    prot_save <- get("buildProtDesignSaveResultsPayload", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(
      # proteomics has its own save: the same emptied numbers go into it, and the real function does the rest
      buildProtDesignSaveResultsPayload = function(designMatrix, ...) {
        designMatrix$replicates[designMatrix$group %in% "KO"] <- NA
        prot_save(designMatrix, ...)
      },
      buildOmicsDesignSaveDesignMatrix = function(...) {
        d <- save_design(...)
        d$replicates[d$group %in% c("KO", "Sera")] <- NA
        d$tech_reps <- NULL
        d$tech_rep_group <- paste(d$group, d$replicates, sep = "_")
        d
      },
      validateOmicsDesignAlignment = function(...) {
        a <- list(...)
        a$requireReplicates <- FALSE
        do.call(validate, a)
      },
      omicsDesignSaveRefusal = function(...) NULL, .package = "MultiScholaR")
  }
  out <- new.env(parent = emptyenv())
  out$tables <- list()
  ids <- vapply(guiEntrySteps(guiEntryLane(lane_id)), `[[`, "", "id")
  before_da <- ids[[match("da", ids) - 1L]]
  res <- tryCatch(kit247Lane(lane_id, before_da, function(api, probe) {
    api$set(stats::setNames(list(probe$steps$da$tab), probe$tabs))
    probe$clear_notes()
    probe$steps$da$run(api)
    probe$flush()
    manager <- probe$manager()
    withDIAStateScope(manager, function() {
      for (state in as.character(unlist(manager$getHistory()))) {
        object <- tryCatch(manager$getState(state), error = function(e) NULL)
        if (!isS4(object)) next
        slot <- function(name) if (methods::.hasSlot(object, name)) methods::slot(object, name)
        table <- NULL
        for (name in c("protein_quant_table", "peptide_data", "lipid_data", "metabolite_data", "count_data", "count_table", "data")) {
          value <- slot(name)
          if (!is.null(value)) { table <- if (is.data.frame(value)) value else value[[1L]]; break }
        }
        design <- slot("design_matrix")
        out$tables[[state]] <- list(id = slot("technical_replicate_id"), design_rows = NROW(design),
          dim = dim(table), na_reps = sum(is.na(design$replicates)), digest = if (!is.null(table)) digest::digest(as.data.frame(table)))
      }
    })
    files <- list.files(dirname(probe$paths$source_dir), pattern = "[.](tsv|tab|csv)$", recursive = TRUE)
    root <- normalizePath(file.path(probe$paths$source_dir, "..", ".."))
    all <- list.files(root, pattern = "[.](tsv|csv)$", recursive = TRUE, full.names = TRUE)
    da <- all
    out$da <- stats::setNames(lapply(da, function(f) tryCatch(utils::read.delim(f, check.names = FALSE), error = function(e) NULL)),
      substring(da, nchar(root) + 2L))
    out$notes <- probe$notes()
    invisible()
  }), error = function(e) out$error <- conditionMessage(e))
  as.list(out)
}

test_that("probe: empty KO replicate numbers to the DA table", {
  for (lane_id in strsplit(Sys.getenv("NADA_LANES",
      "prot_dia,prot_dia_limpa,prot_tmt,prot_lfq,trx_screen,lipid_canonical,metab_lc"), ",")[[1L]]) {
    base <- nada(lane_id, FALSE)
    none <- nada(lane_id, TRUE)
    say <- function(...) cat("NADA ", lane_id, " ", ..., "\n", sep = "")
    say("errors: numbered=", base$error %||% "none", " | empty=", none$error %||% "none")
    for (state in union(names(base$tables), names(none$tables))) {
      a <- base$tables[[state]]
      b <- none$tables[[state]]
      say("state ", state, " tech_id=", paste(a$id, b$id, collapse = "/"), " numbered=", paste(a$dim, collapse = "x"), " rows ",
        a$design_rows %||% 0L, " empty=", paste(b$dim, collapse = "x"), " rows ", b$design_rows %||% 0L, " NA-numbers ", a$na_reps %||% 0L, "/", b$na_reps %||% 0L,
        " same=", identical(a$digest, b$digest))
    }
    say("DA files numbered=", length(base$da), " empty=", length(none$da))
    for (file in intersect(names(base$da), names(none$da))) {
      a <- base$da[[file]]
      b <- none$da[[file]]
      numeric <- intersect(names(a)[vapply(a, is.numeric, logical(1))], names(b))
      differ <- if (identical(dim(a), dim(b))) numeric[!vapply(numeric, function(n)
        isTRUE(all.equal(a[[n]], b[[n]])), logical(1))] else "dimensions"
      say("file ", basename(file), " ", paste(dim(a), collapse = "x"), " vs ", paste(dim(b), collapse = "x"),
        " differing columns: ", if (length(differ)) paste(utils::head(differ, 8), collapse = ",") else "none")
    }
    said <- grep("replicat|did not|could not|summed|averag|Error", none$notes, value = TRUE, ignore.case = TRUE)
    say("notes numbered: ", paste(utils::head(grep("Error|not |could", base$notes, value = TRUE), 3), collapse = " || "))
    say("notes (empty): ", paste(utils::head(said, 4), collapse = " || "))
  }
  expect_true(TRUE)
})
