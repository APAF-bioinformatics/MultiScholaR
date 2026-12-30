# The design builder's resets (all omics; owner decision P-4): "All changes" returns to the imported sample list,
# "Undo changes since the last save" is its own choice, and "Sample names only" resets the names alone.

#' The reset choices both builder pages offer (label = value).
#' @param formula Whether the formula can be edited (transcriptomics' cannot).
#' @noRd
omicsDesignResetChoices <- function(formula = TRUE) {
    choices <- c("All changes: back to the imported sample list" = "all",
        "Undo changes since the last save" = "last_save", "Sample names only" = "sample_names",
        "Removed samples only" = "removed_samples", "Group labels and all assignments" = "factors",
        "Comparisons only" = "contrasts", "Formula only" = "formula")
    if (formula) choices else choices[choices != "formula"]
}

#' The renames made so far (names: imported name, values: the name now) after another rename map (old -> new), applied
#' all at once as the design applies it.
#' @noRd
omicsDesignComposeRenames <- function(renames, renameMap) {
    renames <- renames %||% character(0)
    unrenamed <- setdiff(names(renameMap), renames)
    hit <- match(renames, names(renameMap))
    renames[!is.na(hit)] <- unname(renameMap)[hit[!is.na(hit)]]
    renames[unrenamed] <- unname(renameMap[unrenamed])
    renames[names(renames) != renames]
}

#' The record a saved design carries (B3, M3): which imported name each renamed sample has. It is kept on the bus beside
#' the design (`design_renames`), so that a later import does not lose it, and in the exported session and design folder.
#' @param mapping The column mapping of the tables the design was made on.
#' @param renames Named character vector, those tables' name -> saved name; NULL reads the mapping's `sample_renames`.
#' @return A list: `renames` (imported name -> saved name, possibly empty) and `from_original` (FALSE when the tables came
#'   from a design folder that records no names, so that the imported names are not known).
#' @noRd
omicsDesignRenameRecord <- function(mapping, renames = NULL) {
    record <- omicsDesignComposeRenames(unlist(mapping$folder_renames), unlist(renames %||% mapping$sample_renames))
    if (!length(record)) record <- stats::setNames(character(0), character(0))
    list(renames = record, from_original = !isTRUE(mapping$folder_unknown))
}

#' Whether a saved design can be matched to the tables of `mapping` for certain.
#' @noRd
omicsDesignRecordKnown <- function(record, mapping) {
    !is.null(record) && (isTRUE(record$from_original) || isTRUE(mapping$folder_unknown))
}

#' Whether, and how, a saved design may be laid on a table: its runs under the names the current tables use. The one
#' place that decides it, and it never goes by name alone: the design needs the rename record written with it (every
#' writer of the bus's `design_matrix` writes `design_renames` beside it). Without one, or with one that cannot be
#' matched to these tables, NULL.
#' @noRd
omicsDesignSavedOnTables <- function(design, record, mapping) {
    if (!is.data.frame(design)) return(design)
    if (!omicsDesignRecordKnown(record, mapping)) return(NULL)
    through <- function(names_now, map) {
        hit <- match(names_now, names(map))
        names_now[!is.na(hit)] <- unname(map)[hit[!is.na(hit)]]
        names_now
    }
    renames <- record$renames
    runs <- through(as.character(design$Run), stats::setNames(as.character(names(renames)), as.character(renames)))
    runs <- through(through(runs, unlist(mapping$folder_renames)), unlist(mapping$sample_renames))
    if (!identical(runs, as.character(design$Run))) design$Run <- runs
    design
}

#' The renames that give the current tables' samples the names the design was saved with.
#' @noRd
omicsDesignRestoreRenames <- function(record, mapping) {
    folder <- unlist(mapping$folder_renames)
    omicsDesignComposeRenames(stats::setNames(as.character(names(folder)), as.character(folder)), record$renames)
}

#' What "Undo changes since the last save" says when the saved names cannot be matched to the samples.
#' @param record The rename record; NULL when there is none.
#' @param unreadable TRUE when there is a record and it cannot be used.
#' @noRd
omicsDesignRestoreRefusal <- function(record = NULL, unreadable = isTRUE(record$unreadable)) {
    paste("The last save was not restored:", omicsDesignNoRecordText(unreadable), "Assign the groups again.")
}

#' @noRd
omicsDesignNoRecordText <- function(unreadable) {
    if (unreadable) return("the record of which sample each saved name belongs to cannot be read.")
    "this project does not record which sample each saved name belongs to."
}

#' The record of a long-table project that saved none (an earlier version), from the values: each saved name is the
#' imported sample that holds the same quantities. NULL unless every saved name matches exactly one sample.
#' @param imported,saved The imported and the saved long tables (or their references).
#' @param mapping The column mapping.
#' @noRd
omicsDesignRecordByValues <- function(imported, saved, mapping) {
    run <- mapping$run_col
    if (is.null(run) || is.null(imported) || is.null(saved)) return(NULL)
    imported <- as.data.frame(resolveDIAOwnedValue(imported))
    saved <- as.data.frame(resolveDIAOwnedValue(saved))
    quantity <- intersect(c(mapping$quantity_col, mapping$raw_quantity_col, "Precursor.Quantity",
        "Precursor.Normalised", "Abundance", "Intensity"), intersect(names(imported), names(saved)))
    if (!length(quantity) || !run %in% names(imported) || !run %in% names(saved)) return(NULL)
    # One digest per sample of its quantities above zero (zeros and missing values are not told apart).
    keys <- function(table) vapply(split(as.numeric(table[[quantity[[1L]]]]), as.character(table[[run]])), function(x) {
        x <- sort(x[is.finite(x) & x > 0])
        if (length(x)) digest::digest(x) else NA_character_
    }, "")
    before <- keys(imported)
    after <- keys(saved)
    hits <- lapply(after, function(key) names(before)[which(before == key)])
    if (!length(hits) || any(lengths(hits) != 1L) || anyDuplicated(unlist(hits))) return(NULL)
    renames <- stats::setNames(names(after), unlist(hits, use.names = FALSE))
    list(renames = renames[names(renames) != renames], from_original = !isTRUE(mapping$folder_unknown))
}

#' Why a design was not saved. It stays on screen until Save Design is pressed again or a design is saved.
#' @noRd
showOmicsDesignRefusal <- function(text, type = "error", stored = FALSE) {
  markOmicsDesignNote("design_save_refused", TRUE)
  omicsDesignKeepRefusal(structure(text, stored = stored))
  shiny::showNotification(text, id = "design_save_refused", type = type, duration = NULL)
}

#' @noRd
clearOmicsDesignRefusal <- function() {
  omicsDesignKeepRefusal(NULL)
  removeOmicsDesignNote("design_save_refused")
}

#' The refusal as the Design page's bar and card show it (`registerOmicsDesignProgress()`), or NULL. Each page keeps
#' its own, under its namespace. The attribute `stored` TRUE: the design was saved and a later step failed.
#' @noRd
omicsDesignKeepRefusal <- function(text) omicsDesignTellPage("omics_design_refusals", text)

#' That the project's design files hold less than the window (the sentence to show), or NULL once a write succeeded.
#' An edited entry does not answer it.
#' @noRd
omicsDesignKeepBehind <- function(text) omicsDesignTellPage("omics_design_behind", text)

#' The project's design files are behind the session (`why`: the sentence to show), or a write of them succeeded
#' (`why` NULL). Kept on the session's owner, which the report and the session export read, and on the Design page.
#' @noRd
noteOmicsDesignFiles <- function(manager, why = NULL) {
  if (inherits(manager, "DIAStateAdapter")) manager$.context$design_files_behind <- !is.null(why)
  omicsDesignKeepBehind(why)
  if (is.null(why)) removeOmicsDesignNote("design_files_behind")
  invisible(NULL)
}

#' @noRd
omicsDesignFilesAreBehind <- function(manager) {
  inherits(manager, "DIAStateAdapter") && isTRUE(manager$.context$design_files_behind)
}

#' The Design step's place in the step list.
#' @noRd
setOmicsDesignStepStatus <- function(workflowData, value) {
  status <- shiny::isolate(workflowData$tab_status)
  status$design_matrix <- value
  workflowData$tab_status <- status
  invisible(NULL)
}

#' What an import says when the project's design files could not be written (DRAFT wording).
#' @noRd
omicsDesignImportBehindText <- function(error) {
  why <- sub("^The design files in the project folder could not be updated: ", "", conditionMessage(error))
  sprintf(paste("The design is loaded, but this project's design files were not updated: %s.",
    "Press Save on the Design page to try again."), sub("[.]+$", "", why))
}

#' An import whose design files could not be written: logged, kept (`noteOmicsDesignFiles()`) and told until a later
#' write succeeds or the user closes the notice.
#' @param lead What the import did bring, said first; NULL for none.
#' @noRd
tellOmicsDesignImportBehind <- function(error, manager, lead = NULL) {
  logger::log_error(logger::skip_formatter(paste("Design files not written to the project:", conditionMessage(error))))
  text <- omicsDesignImportBehindText(error)
  noteOmicsDesignFiles(manager, text)
  if (!is.null(shiny::getDefaultReactiveDomain())) {
    shiny::showNotification(paste(c(lead, text), collapse = " "), id = "design_files_behind", type = "error",
      duration = NULL)
    markOmicsDesignNote("design_files_behind", TRUE)
  }
  invisible(NULL)
}

#' After a session load: an earlier notice was about the replaced analysis. A file exported while the project's design
#' files were behind says so, unless they hold its design now (DRAFT wording).
#' @noRd
sayOmicsSessionDesignBehind <- function(workflowData, sessionData, sourceDir) {
  noteOmicsDesignFiles(shiny::isolate(workflowData$state_manager))
  if (!isTRUE(sessionData$design_files_behind) || shiny::isolate(omicsDesignFilesHold(workflowData, sourceDir))) {
    return(invisible(NULL))
  }
  text <- paste("This session was exported while the project's design files were not updated with its design.",
    "Press Save on the Design page to update them.")
  noteOmicsDesignFiles(shiny::isolate(workflowData$state_manager), text)
  shiny::showNotification(text, id = "design_files_behind", type = "warning", duration = NULL)
  markOmicsDesignNote("design_files_behind", TRUE)
  invisible(NULL)
}

#' Hands `text` to what each Design page in this part of the session keeps under `slot`.
#' @noRd
omicsDesignTellPage <- function(slot, text) {
  domain <- shiny::getDefaultReactiveDomain()
  if (is.null(domain) || !is.environment(domain$userData)) return(invisible(NULL))
  stores <- domain$userData[[slot]]
  # A domain with no page registered, or with no namespace of its own, has no page to tell.
  if (!length(stores) || !is.function(domain$ns)) return(invisible(NULL))
  here <- domain$ns("")
  for (page in names(stores)) if (startsWith(here, sub("^page:", "", page))) stores[[page]](text)
  invisible(NULL)
}

#' Whether the Design page's standing notice `id` is on screen, kept with the application session.
#' @noRd
markOmicsDesignNote <- function(id, shown) {
  store <- shiny::getDefaultReactiveDomain()$userData
  if (is.environment(store)) store[[id]] <- shown
  invisible(NULL)
}

#' Take the standing notice `id` away, when it was shown.
#' @noRd
removeOmicsDesignNote <- function(id) {
  if (isTRUE(shiny::getDefaultReactiveDomain()$userData[[id]])) {
    shiny::removeNotification(id)
    markOmicsDesignNote(id, FALSE)
  }
  invisible(NULL)
}

#' A loaded wide-omics session's design for the Design page: the loaded state's own design table, put on the bus only
#' when the bus holds none, with the session's rename record; then the signal the page follows. The loaded results are
#' not changed.
#' @param record The session's `design_renames`; NULL (a session that carries none) counts as unknown: the design is
#'   then not laid on other data by name.
#' @noRd
showOmicDaLoadedDesign <- function(workflowData, formula = NULL, record = NULL) {
  # read outside the session's domain: no dependency is taken
  shiny::withReactiveDomain(NULL, shiny::isolate({
    manager <- workflowData$state_manager
    if (is.null(workflowData$design_matrix) && inherits(manager, "DIAStateAdapter")) {
      design <- readWorkflowHeadDesignForKeyCheck(manager)$design
      if (is.data.frame(design) && "group" %in% names(design)) {
        workflowData$design_renames <- record %||%
          list(renames = stats::setNames(character(0), character(0)), from_original = FALSE)
        workflowData$design_matrix <- design
      }
    }
    workflowData$design_session_loaded <- list(at = Sys.time(), formula = formula)
  }))
  invisible(NULL)
}

#' The design of a loaded session, for the Design page: the frame's `design_imported` signal, marked `restore`.
#' @noRd
signalOmicsDesignRestored <- function(signal, workflowData, formula = NULL) {
  design <- shiny::isolate(workflowData$design_matrix)
  if (!is.function(signal) || !is.data.frame(design)) return(invisible(NULL))
  signal(list(count = (shiny::isolate(signal())$count %||% 0L) + 1L, restore = TRUE, design_matrix = design,
    contrasts_tbl = shiny::isolate(workflowData$contrasts_tbl), formula = formula,
    group_order = shiny::isolate(omicsDesignRecordedGroupOrder(workflowData))))
  invisible(NULL)
}

#' Fill the builder from a loaded session's saved design: the same as "Undo changes since the last save". Proteomics
#' keeps the entries made on the imported data the page still reads (the window's own session). Lipidomics, metabolomics
#' and transcriptomics list the loaded design wherever the page differs from it (`load_replaces`). Where the data are
#' gone or were never there, the session's saved design is listed as it is.
#' @param loaded The signal's value.
#' @param imported The adapter's imported state, a function of no arguments.
#' @param updateFormula Function setting the formula box.
#' @noRd
restoreOmicsDesignFromSession <- function(loaded, imported, state, adapter, updateFormula,
    notify = shiny::showNotification) {
  design <- state$design_matrix()
  entered <- (is.data.frame(design) && any(!is.na(design$group) & design$group != "")) || length(state$factors()) ||
    NROW(state$contrasts()) || length(state$removed_samples()) || length(state$renames())
  saved <- state$saved_design()
  if (is.null(saved)) return(invisible(FALSE))
  # A column the save works out again; the page does not show it.
  saved$design_matrix$tech_rep_group <- NULL
  # Data imported before the session was loaded were replaced by it and can no longer be read: the page holds none.
  held <- tryCatch(adapter$read_data(state$data_cln), saved_entity_scope = function(e) {
    state$data_cln(NULL)
    if (is.function(state$sample_names)) state$sample_names(NULL)
    NULL
  })
  # Proteomics' long table is held by its reference, which is not read here: one of the replaced owner is gone too.
  if (isSavedWorkflowReference(held)) {
    manager <- getDIAActiveManager()
    if (!inherits(manager, "DIAStateAdapter") || !identical(held$owner, manager$.context$store$identity)) {
      state$data_cln(NULL)
      if (is.function(state$sample_names)) state$sample_names(NULL)
      held <- NULL
    }
  }
  # The page's data are gone (an `.rds` holds none): the next import is a new one, whatever it holds.
  if (is.null(held) && is.environment(state$shown_tables)) state$shown_tables$key <- NULL
  if (!is.null(held)) {
    # Entries made on these data are kept, unless the load replaced the analysis they belong to: then the page lists the
    # loaded design, with its own sample types and group order.
    if (entered && !isTRUE(adapter$load_replaces)) return(invisible(FALSE))
    saved$group_order <- loaded$group_order
    if (entered && is.function(state$snapshots)) state$snapshots(list())
    refused <- resetOmicsDesignBuilder("last_save", imported, saved, state, adapter, updateFormula)
    if (is.character(refused)) {
      notify(sub("The last save was not restored:", "The saved design was not filled in:", refused, fixed = TRUE),
        type = "warning", duration = NULL)
    }
    return(invisible(!is.character(refused)))
  }
  shown <- adoptOmicsDesignImport(list(design_matrix = saved$design_matrix), saved)
  state$design_matrix(shown$design_matrix)
  state$groups(shown$groups)
  state$factors(shown$factors)
  state$contrasts(shown$contrasts)
  # What was left out, renamed or could be undone belongs to the replaced analysis.
  if (is.function(state$removed_samples)) state$removed_samples(character(0))
  if (is.function(state$renames)) state$renames(character(0))
  if (is.function(state$snapshots)) state$snapshots(list())
  formula <- loaded$formula %||% saved$config_list[["deAnalysisParameters"]][["formula_string"]]
  if (length(formula) == 1L && nzchar(formula)) updateFormula(formula)
  invisible(TRUE)
}

#' Whether the builder holds entries that the last saved design does not: what a session load would lose.
#' @param saved The saved design (`omicsDesignSavedReader()`), or NULL.
#' @noRd
omicsDesignUnsavedEntries <- function(state, saved) {
  design <- state$design_matrix()
  if (!is.data.frame(design) || !"group" %in% names(design)) return(FALSE)
  removed <- state$removed_samples()
  contrasts <- state$contrasts()
  if (is.null(saved)) {
    return(any(!is.na(design$group) & design$group != "") || length(state$factors()) > 0L || NROW(contrasts) > 0L ||
      length(removed) > 0L || length(state$renames()) > 0L)
  }
  pairs <- function(x) if (NROW(x)) sort(paste(x$numerator, x$denominator)) else character()
  typed <- if (is.function(state$formula)) state$formula()
  formula <- saved$config_list[["deAnalysisParameters"]][["formula_string"]]
  plain <- function(x) gsub("[[:space:]]", "", x)
  # Both as the Save writes them: blank, empty and ungrouped samples are left out, and a sample without a type is an
  # ordinary one.
  as_saved <- function(table) {
    table <- settleOmicsSampleRoles(table)$design
    if (omicsDesignDeclaresRoles(table)) table[[OMICS_SAMPLE_ROLE_COLUMN]] <- omicsDesignSampleRoles(table)
    table[!is.na(table$group) & table$group != "", , drop = FALSE]
  }
  typed_roles <- function(table) sort(paste(table$Run, omicsDesignSampleRoles(table)))
  mine <- as_saved(design[!design$Run %in% removed, , drop = FALSE])
  theirs <- as_saved(saved$design_matrix)
  # A label added on the Factors tab that no sample carries yet is typed work too.
  used <- function(table) unlist(lapply(intersect(c("group", "factor1", "factor2", "factor3"), names(table)),
    function(column) as.character(table[[column]])))
  length(setdiff(state$factors(), c(used(design), used(saved$design_matrix)))) > 0L ||
    !omicsDesignSameTable(mine, theirs) || !identical(typed_roles(mine), typed_roles(theirs)) ||
    !identical(pairs(contrasts), pairs(buildOmicsDesignContrastState(saved$contrasts_tbl, saved$design_matrix$group))) ||
    length(typed) == 1L && nzchar(typed) && length(formula) == 1L && !identical(plain(typed), plain(formula))
}

#' Data imported while a design is held are not used by the later steps until a design is saved: said on every page, and
#' taken away when a design is saved. A notice only.
#' @noRd
showOmicsDesignDataPending <- function(workflowData, notify = shiny::showNotification) {
  design <- shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$design_matrix))
  if (is.null(design)) return(invisible(FALSE))
  markOmicsDesignNote("design_data_not_in_use", TRUE)
  # DRAFT wording for the owner.
  notify(paste("The newly imported data are not in use yet. Quality Control, normalisation and later steps still work on",
    "the data and groups of the last saved design. Save the design on the Design page to use the new data."),
    id = "design_data_not_in_use", type = "warning", duration = NULL, closeButton = FALSE)
  invisible(TRUE)
}

#' @noRd
clearOmicsDesignDataPending <- function() removeOmicsDesignNote("design_data_not_in_use")

#' B5: called before a proteomics import replaces the tables, while a design is held. What only the old tables can tell
#' is kept: the record of which sample each saved name belongs to (from the values; `from_original = FALSE`, so that
#' Undo refuses, when they do not tell), and the design and data the next save is compared with.
#' @noRd
rememberProtDesignBeforeImport <- function(workflowData) {
  shiny::isolate({
    design <- workflowData$design_matrix
    if (is.null(design)) return(invisible(NULL))
    if (is.null(workflowData$design_renames)) {
      record <- tryCatch(
        omicsDesignRecordByValues(workflowData$data_tbl, workflowData$data_cln, workflowData$column_mapping),
        error = function(e) {
          logger::log_warn(paste("The earlier sample names could not be matched:", conditionMessage(e)))
          NULL
        })
      workflowData$design_renames <- record %||%
        list(renames = stats::setNames(character(0), character(0)), from_original = FALSE)
    }
    manager <- workflowData$state_manager
    if (inherits(manager, "DIAStateAdapter") && is.null(manager$.context$kit247_design_compared) &&
        !is.null(workflowData$data_cln)) {
      rememberOmicsDesignCommit(manager, design, workflowData$data_cln, workflowData$config_list,
        workflowData$ruv_control_list)
    }
  })
  invisible(NULL)
}

#' The `manifest.json` entry of a design folder: the record, when the imported names are known.
#' @noRd
omicsDesignManifestRenames <- function(record) {
    if (!isTRUE(record$from_original)) return(list())
    list(sample_renames = as.list(record$renames))
}

#' The record a design folder holds: NULL for none; with `unreadable` for one that cannot be used (it counts as none).
#' @noRd
omicsDesignFolderRenames <- function(importPath) {
    if (!length(importPath)) return(NULL)
    path <- file.path(importPath, "manifest.json")
    if (!file.exists(path)) return(NULL)
    none <- stats::setNames(character(0), character(0))
    unreadable <- list(renames = none, from_original = FALSE, unreadable = TRUE)
    manifest <- tryCatch(jsonlite::read_json(path), error = function(e) NULL)
    if (is.null(manifest)) return(unreadable)
    if (!"sample_renames" %in% names(manifest)) return(NULL)
    renames <- manifest$sample_renames
    if (is.list(renames) && !length(renames)) return(list(renames = none, from_original = TRUE))
    one_name <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    if (!is.list(renames) || is.null(names(renames)) || !all(nzchar(names(renames))) ||
            !all(vapply(renames, one_name, NA)) || anyDuplicated(names(renames)) || anyDuplicated(unlist(renames))) {
        return(unreadable)
    }
    list(renames = stats::setNames(as.character(unlist(renames)), names(renames)), from_original = TRUE)
}

#' The mapping and record of tables read from a design folder: they carry the saved names, and the record says which
#' imported sample each of those is.
#' @param samples The samples the folder's tables hold; a record naming another is not used (it counts as unreadable).
#' @return A list: `mapping`, `record`.
#' @noRd
omicsDesignFolderMapping <- function(mapping, importPath, samples = NULL) {
    mapping[c("sample_renames", "folder_renames", "folder_unknown")] <- NULL
    record <- omicsDesignFolderRenames(importPath)
    if (length(samples) && !all(record$renames %in% samples)) {
        logger::log_warn("manifest.json names samples that the folder's data do not hold; its rename record is not used.")
        record <- list(renames = stats::setNames(character(0), character(0)), from_original = FALSE, unreadable = TRUE)
    }
    if (is.null(record) || isTRUE(record$unreadable)) {
        mapping$folder_unknown <- TRUE
        record <- record %||% list(renames = stats::setNames(character(0), character(0)), from_original = FALSE)
    } else if (length(record$renames)) mapping$folder_renames <- as.list(record$renames)
    list(mapping = mapping, record = record)
}

#' The folder's names in the mapping and its record on the bus, as `readOmicsDesignImport()` gives the wide omics.
#' @noRd
adoptProtDesignFolderRecord <- function(workflowData, importPath) {
  mapping <- shiny::isolate(workflowData$column_mapping)
  data <- shiny::isolate(workflowData$data_cln)
  samples <- if (!is.null(data) && length(mapping$run_col)) {
    unique(as.character(shiny::isolate(resolveDIAOwnedValue(data, workflowData$state_manager))[[mapping$run_col]]))
  }
  folder <- omicsDesignFolderMapping(mapping, importPath, samples)
  workflowData$column_mapping <- folder$mapping
  workflowData$design_renames <- folder$record
  invisible(NULL)
}

#' A folder whose design and data are the ones held: the Design page still takes the folder's names, table and design.
#' @noRd
adoptProtDesignUnchangedFolder <- function(workflowData, importPath, groupOrder, designImported, sourceDir = NULL) {
  adoptProtDesignFolderRecord(workflowData, importPath)
  adoptProtDesignImportedTable(workflowData, omicsDesignOwnFolder(importPath, sourceDir))
  signalOmicsDesignImported(designImported, workflowData, groupOrder)
}

#' Whether the imported folder is the project's own.
#' @noRd
omicsDesignOwnFolder <- function(importPath, sourceDir) {
  length(importPath) == 1L && length(sourceDir) == 1L &&
    identical(normalizePath(importPath, mustWork = FALSE), normalizePath(sourceDir, mustWork = FALSE))
}

#' Take the rename record out of a design folder's `manifest.json`, leaving its other entries.
#' @noRd
dropOmicsDesignFolderRenames <- function(folder) {
    path <- file.path(folder, "manifest.json")
    if (!file.exists(path)) return(invisible(NULL))
    manifest <- jsonlite::read_json(path)
    if (!"sample_renames" %in% names(manifest)) return(invisible(NULL))
    manifest$sample_renames <- NULL
    jsonlite::write_json(manifest, path, auto_unbox = TRUE, pretty = TRUE)
    invisible(NULL)
}

#' Why a rename cannot use these new names: a column of the data that is not a sample already has one. NULL when fine.
#' @noRd
omicsDesignColumnNameRefusal <- function(designMatrix, renameMap, columns) {
    # Upper and lower case count as the same name: the analysis cannot tell such columns apart.
    others <- tolower(setdiff(columns, as.character(designMatrix$Run)))
    taken <- unname(renameMap)[tolower(unname(renameMap)) %in% others]
    if (!length(taken)) return(NULL)
    # DRAFT wording for the owner.
    sprintf("This rename was not applied. %s is the name of another column in your data: choose another name.",
        paste(taken, collapse = ", "))
}

#' Rename runs in the design, the tables and the tracked names through temporary names, so that a swap cannot merge
#' two samples.
#' @param renameMap Named character vector, old name -> new name.
#' @param rename The adapter's rename.
#' @return A list: `designMatrix`, `assayList`, `sampleNames`.
#' @noRd
omicsDesignRenameAll <- function(designMatrix, data, sampleNames, renameMap, rename) {
    if (!length(renameMap)) return(list(designMatrix = designMatrix, assayList = data, sampleNames = sampleNames))
    temporary <- paste0("__rename_", seq_along(renameMap), "__")
    first <- rename(designMatrix, data, sampleNames, stats::setNames(temporary, names(renameMap)))
    rename(first$designMatrix, first$assayList, first$sampleNames, stats::setNames(unname(renameMap), temporary))
}

#' The batch column of an imported long table, filled into the initial design as at the builder's start.
#' @noRd
protDesignPrefillBatch <- function(state) {
    source <- state$sample_metadata %||% state$data_cln
    if (!"Batch" %in% names(source)) return(state)
    state$design_matrix <- state$design_matrix |>
        dplyr::left_join(dplyr::distinct(source, Run, Batch), by = "Run") |>
        dplyr::mutate(batch = dplyr::coalesce(as.character(batch), as.character(Batch))) |>
        dplyr::select(-Batch)
    state
}

#' The design as the session last saved it (`design_matrix`, `contrasts_tbl`, `config_list`), or NULL. The design tab
#' registers the reader in `session$userData`; without it the builder's existing design is used.
#' @noRd
omicsDesignSavedReader <- function(session, omicType, existingDesignMatrix = NULL, existingContrasts = NULL,
                                   configList = NULL) {
    reader <- session$userData[[paste0("omics_design_saved_", omicType)]]
    saved <- if (is.function(reader)) reader() else shiny::isolate(list(
        design_matrix = omicsDesignExistingValue(existingDesignMatrix),
        contrasts_tbl = omicsDesignExistingValue(existingContrasts),
        config_list = if (is.function(configList)) configList()))
    if (!is.data.frame(saved$design_matrix) || !"group" %in% names(saved$design_matrix)) return(NULL)
    saved
}

#' Whether two design tables hold the same values in the columns both have.
#' @noRd
omicsDesignSameTable <- function(x, y) {
    x <- omicsDesignCanonicalTable(x)
    y <- omicsDesignCanonicalTable(y)
    shared <- intersect(names(x), names(y))
    identical(x[shared], y[shared])
}

#' Reset the builder by scope. "all", "factors", "contrasts" and "formula" take their values from the imported state,
#' "sample_names" gives every renamed sample its imported name and changes nothing else, "removed_samples" lists the
#' removed samples again, and "last_save" restores the design last saved (the imported state when nothing is saved).
#' @param scope The reset scope.
#' @param imported The imported state (the adapter's `imported()`), a function of no arguments.
#' @param saved The saved design (`omicsDesignSavedReader()`), or NULL.
#' @param state The builder's reactive values.
#' @param adapter The builder's data adapter.
#' @param updateFormula Function setting the formula box.
#' @noRd
resetOmicsDesignBuilder <- function(scope, imported, saved, state, adapter, updateFormula) {
    if (scope == "removed_samples") {
        state$removed_samples(character(0))
        return(invisible(NULL))
    }
    renames <- state$renames() %||% character(0)
    if (scope == "sample_names") {
        # With no rename there is nothing to give back: stats::setNames(NULL, character(0)) is an error.
        # DRAFT wording for the owner.
        if (!length(renames)) return(structure(paste("Nothing was reset: no sample has been renamed, so every",
            "sample already has its imported name."), class = "omics_design_nothing_reset"))
        inverse <- stats::setNames(names(renames), renames)
        renamed <- omicsDesignRenameAll(state$design_matrix(), adapter$read_data(state$data_cln),
            state$sample_names(), inverse, adapter$rename)
        state$design_matrix(renamed$designMatrix)
        state$data_cln(renamed$assayList)
        if (!is.null(renamed$sampleNames)) state$sample_names(renamed$sampleNames)
        removed <- state$removed_samples()
        hit <- removed %in% names(inverse)
        removed[hit] <- unname(inverse[removed[hit]])
        state$removed_samples(removed)
        state$renames(character(0))
        return(invisible(NULL))
    }
    initial <- imported()
    if (scope == "last_save" && is.null(saved)) scope <- "all"
    if (scope != "last_save") {
        adapter$reset(scope, initial, state, updateFormula)
        if (scope == "all") state$renames(character(0))
        return(invisible(NULL))
    }
    snapshot <- Filter(function(snapshot) omicsDesignSameTable(snapshot$saved, saved$design_matrix),
        state$snapshots())
    snapshot <- if (length(snapshot)) snapshot[[length(snapshot)]]
    renames <- if (is.null(snapshot)) initial$renames %||% character(0) else snapshot$renames
    # B3: without a design saved in this builder, the names come from the saved design's record, never from the names
    # themselves. A reader without a `record` entry is a builder used without the design tab.
    if (is.null(snapshot) && "record" %in% names(saved)) {
        runs <- as.character(initial$design_matrix$Run)
        record <- saved$record %||%
            omicsDesignRecordByValues(initial$data_reference %||% initial$data_cln, saved$data, saved$mapping)
        if (!omicsDesignRecordKnown(record, saved$mapping)) return(omicsDesignRestoreRefusal(record))
        renames <- omicsDesignRestoreRenames(record, saved$mapping)
        renames <- renames[names(renames) %in% runs]
        after <- runs
        after[match(names(renames), runs)] <- unname(renames)
        if (anyDuplicated(after)) return(omicsDesignRestoreRefusal(unreadable = TRUE))
    }
    # The tables: the imported ones under the names the save used.
    state$data_cln(initial$data_reference %||% initial$data_cln)
    renamed <- omicsDesignRenameAll(initial$design_matrix,
        if (length(renames)) adapter$read_data(state$data_cln), initial$sample_names, renames, adapter$rename)
    if (length(renames)) state$data_cln(renamed$assayList)
    if (!is.null(renamed$sampleNames)) state$sample_names(renamed$sampleNames)
    if (is.null(snapshot)) {
        start <- initial
        start$design_matrix <- renamed$designMatrix
        start["sample_names"] <- list(renamed$sampleNames)
        start["data_cln"] <- list(if (!is.null(renamed$sampleNames)) adapter$read_data(state$data_cln))
        adopted <- adoptOmicsDesignImport(start, saved)
        snapshot <- adopted
        snapshot$removed_samples <- setdiff(as.character(adopted$design_matrix$Run),
            as.character(saved$design_matrix$Run))
    }
    state$design_matrix(snapshot$design_matrix)
    state$removed_samples(snapshot$removed_samples)
    state$groups(snapshot$groups)
    state$factors(snapshot$factors)
    state$contrasts(buildOmicsDesignContrastState(saved$contrasts_tbl, saved$design_matrix$group))
    state$renames(renames)
    updateFormula(saved$config_list[["deAnalysisParameters"]][["formula_string"]] %||% initial$formula)
    invisible(NULL)
}

#' An initial state seeded from an existing design, on the data's own samples (all omics): a sample of the data that the
#' design does not hold is listed without a group, never silently left out, and a row of the design that is not in the
#' data is left out and named (`left_out`).
#' @param state The initial state (`design_matrix`, `data_cln`, `sample_names`).
#' @noRd
omicsDesignListImportedSamples <- function(state) {
    if (is.null(state)) return(NULL)
    runs <- intersect(state$sample_names, unlist(lapply(state$data_cln, names)))
    design <- state$design_matrix
    design$Run <- as.character(design$Run)
    absent <- setdiff(runs, design$Run)
    state$left_out <- setdiff(design$Run, runs)
    if (!length(absent) && !length(state$left_out)) return(state)
    design <- design[design$Run %in% runs, , drop = FALSE]
    if (length(absent)) design <- dplyr::bind_rows(design, tibble::tibble(Run = absent))
    state$design_matrix <- design
    state
}

#' The column mapping with the sample columns under the names a design saved them as. The imported tables keep their
#' names; `sample_renames` records imported name -> saved name, so that the saved mapping, a reopened builder and a later
#' save agree.
#' @param mapping The column mapping (`sample_columns`, and `sample_renames` from an earlier save).
#' @param renames Named character vector, imported name -> new name; empty gives the imported names.
#' @noRd
omicsDesignRenamedMapping <- function(mapping, renames) {
    if (is.null(mapping)) return(NULL)
    columns <- as.character(mapping$sample_columns)
    recorded <- unlist(mapping$sample_renames)
    hit <- match(columns, recorded)
    columns[!is.na(hit)] <- names(recorded)[hit[!is.na(hit)]]
    hit <- match(columns, names(renames))
    columns[!is.na(hit)] <- unname(renames)[hit[!is.na(hit)]]
    if (length(mapping$sample_columns)) mapping$sample_columns <- columns
    mapping$sample_renames <- if (length(renames)) as.list(renames)
    mapping
}

#' The renames a saved design recorded that apply to these tables: those whose imported names are all columns of the
#' tables (a design folder's own tables already carry the new names).
#' @noRd
omicsDesignRecordedRenames <- function(tables, mapping) {
    renames <- unlist(mapping$sample_renames)
    if (!length(renames) || !all(names(renames) %in% unlist(lapply(tables, names)))) return(character(0))
    renames
}

#' A refused save's text: what was not done, then why (DRAFT wording for the owner).
#' @noRd
omicsDesignRefusedText <- function(reason) {
    # The technical code of a refusal stays in the log.
    reason <- gsub(" \\((trx_design)_[a-z_]+\\)", "", reason)
    if (startsWith(reason, "The design was not saved")) return(reason)
    paste("The design was not saved.", reason)
}

#' The one message after a design is saved: what was saved and what to do next (DRAFT wording for the owner).
#' @param design The saved design table (`group` per sample).
#' @param contrasts The saved comparisons (`friendly_names`), or NULL.
#' @noRd
omicsDesignSavedMessage <- function(design, contrasts) {
    if (NROW(contrasts) == 0L) {
        return(paste("Design saved without comparisons. The differential analysis needs at least one:",
            "add it under 3 Comparisons and save again."))
    }
    groups <- as.character(design$group)
    groups <- groups[!is.na(groups) & nzchar(groups)]
    counts <- table(groups)
    names <- contrasts$friendly_names %||% contrasts$contrasts
    comparisons <- gsub("_vs_", " vs ", as.character(names), fixed = TRUE)
    sprintf("Design matrix and comparisons saved successfully! %d samples in %d group%s (%s), %d comparison%s (%s). %s",
        length(groups), length(counts), if (length(counts) == 1L) "" else "s",
        paste(names(counts), as.integer(counts), collapse = ", "), length(comparisons),
        if (length(comparisons) == 1L) "" else "s", paste(comparisons, collapse = ", "),
        "Next: open the Quality control tab.")
}

#' Comparisons naming a group no sample is in any more (G3-23), as the text to show, named by `contrast_name`. Only for
#' a `~ 0 + group` formula, where a comparison's terms are groups.
#' @noRd
omicsDesignStaleContrasts <- function(design, removedSamples, contrasts, formulaString) {
    if (!NROW(contrasts) || !omicsDesignContrastsUseGroupPrefix(formulaString, design)) {
        return(character(0))
    }
    groups <- as.character(design$group[!design$Run %in% removedSamples])
    texts <- vapply(seq_len(nrow(contrasts)), function(i) {
        sides <- c(contrasts$numerator[[i]], contrasts$denominator[[i]])
        if (!nzchar(sides[[2L]])) return(NA_character_)
        empty <- setdiff(sides, groups)
        if (!length(empty)) return(NA_character_)
        # DRAFT wording for the owner.
        sprintf("%s minus %s: no sample is in group %s any more. Remove this comparison or assign samples to %s.",
            sides[[1L]], sides[[2L]], paste(empty, collapse = " or "), paste(empty, collapse = " and "))
    }, "")
    stats::setNames(texts, contrasts$contrast_name)[!is.na(texts)]
}

#' One line of the defined comparisons: the comparison, what is wrong with it if anything, and its Remove button.
#' @noRd
omicsDesignContrastLine <- function(line, name, stale, inputId) {
    shiny::p(shiny::tags$code(line),
        shiny::tags$button(type = "button", class = "btn btn-default btn-xs", "Remove",
            onclick = sprintf("Shiny.setInputValue(%s, %s, {priority: 'event'})",
                jsonlite::toJSON(inputId, auto_unbox = TRUE), jsonlite::toJSON(name, auto_unbox = TRUE))),
        if (!is.na(stale)) shiny::tags$span(class = "text-danger", shiny::tags$br(), stale))
}
