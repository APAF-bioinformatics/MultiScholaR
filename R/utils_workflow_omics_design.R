# KIT-103 W2: the design commit and the design import of lipid, metab and trx (kit-103 scoping C8,
# C10). `commitOmicsDesign()` takes a builder result to the bus, the seven artifacts, the design
# object, the owner binding, the provenance and the saved state; `checkOmicsDesignImportFiles()`,
# `readOmicsDesignImport()` and `commitOmicsDesignImport()` take an exported design directory to the
# same. Each runs today's steps in today's order, configured by the omic's GUI configuration
# (`omicGuiConfig()$design`), and signals a classed condition with today's message. The GUI keeps
# the modal, the notifications, the QC trigger and the tab status (KIT-102's split). Moved from the
# lipid builder commit and import shell (mod_lipid_design_builder_helpers.R,
# mod_lipid_design_import_helpers.R) and metab's commit and import chain (mod_metab_design.R,
# mod_metab_design_import_helpers.R) as at 70af7bb4; the `DEBUG66` console messages are not kept
# (KIT-103 D5).

#' Refuse a design with today's message, before anything is written (`omics_design_refused`).
#' @noRd
omicsDesignRefuse <- function(message) {
    rlang::abort(message, class = "omics_design_refused")
}

# ------------------------------------------------------------------------------------------------
# KIT-359: what a saved design folder records beyond the tables: the supplied RUV control list and the order of the groups.
# ------------------------------------------------------------------------------------------------

OMICS_DESIGN_CONTROL_LIST_FILE <- "ruv_control_list.txt"

#' KIT-359. Record the supplied RUV control list in the design folder, one identifier per line. An empty list removes an
#' earlier file, so a reopened folder never brings back a list the user has cleared. A result without a list field leaves
#' the folder as it is.
#' @param sourceDir The design folder.
#' @param results A design save's result (`ruv_control_list`).
#' @return The file's path, invisibly (NULL when the result carries no list field).
#' @noRd
writeOmicsDesignControlList <- function(sourceDir, results) {
    if (!"ruv_control_list" %in% names(results)) return(invisible(NULL))
    path <- file.path(sourceDir, OMICS_DESIGN_CONTROL_LIST_FILE)
    ids <- omicsDesignControlIds(results$ruv_control_list)
    if (length(ids)) writeLines(ids, path) else if (file.exists(path)) unlink(path.expand(path), expand = FALSE)
    invisible(path)
}

#' KIT-359. The supplied RUV control list a design folder records. A folder without the file (saved before the list was
#' recorded, or saved without a list) gives NULL; a file that cannot be read or holds no identifiers is refused in plain
#' words (`omics_design_refused`), never skipped: the analysis would otherwise run with other controls.
#' @param folder The design folder.
#' @return The identifiers, or NULL.
#' @noRd
readOmicsDesignControlList <- function(folder) {
    path <- file.path(folder, OMICS_DESIGN_CONTROL_LIST_FILE)
    if (!file.exists(path)) return(NULL)
    ids <- tryCatch(omicsDesignControlIds(readLines(path, warn = FALSE)), error = function(e) {
        logger::log_warn(paste("Could not read the RUV control list", path, "-", conditionMessage(e)))
        NULL
    })
    if (is.null(ids)) {
        omicsDesignRefuse(sprintf(paste("This design folder has a supplied list of RUV control features (%s), but the file",
            "cannot be read or is empty, so the design was not opened. Repair the file, or delete it to open the design",
            "without the list."), OMICS_DESIGN_CONTROL_LIST_FILE))
    }
    ids
}

#' KIT-359 (D11). The group order a design save records: the order the user added the groups (`group_order`, or
#' transcriptomics' `group_levels`), as the manifest's additive `group_levels` entry. An empty list when none is known.
#' @noRd
omicsDesignGroupOrderEntry <- function(results) {
    order <- results$group_order %||% results$group_levels
    if (length(order)) list(group_levels = as.list(as.character(order))) else list()
}

#' KIT-359 (D11). The group order a design folder's manifest records, or NULL (a folder saved before it was recorded, or
#' no manifest).
#' @noRd
readOmicsDesignGroupOrder <- function(folder) {
    path <- file.path(folder, "manifest.json")
    if (!file.exists(path)) return(NULL)
    manifest <- tryCatch(jsonlite::read_json(path, simplifyVector = TRUE), error = function(e) {
        logger::log_warn(paste("Could not read the group order from", path, "-", conditionMessage(e)))
        NULL
    })
    if (!is.list(manifest)) return(NULL)
    order <- manifest$group_levels
    if (length(order)) as.character(unlist(order)) else NULL
}

#' VAL-1254: the group order recorded in the open project's session folder (the last design save's, or the one a loaded
#' session put back), or NULL.
#' @noRd
omicsDesignRecordedGroupOrder <- function(workflow_data) {
    folder <- tryCatch(shiny::isolate(workflow_data$state_manager)$.context$experiment_paths$source_dir,
        error = function(e) NULL)
    if (length(folder)) readOmicsDesignGroupOrder(folder)
}

#' KIT-359 (D11, DRAFT wording for the owner). The group order a reopened or imported design uses: the recorded order when
#' it names exactly the groups of the design file, else the order the groups first appear in the file (never sorted), and
#' the sentence telling the user which one was used.
#' @param designMatrix The design table (`group`).
#' @param recorded The recorded order, or NULL.
#' @param used Whether the omic's plots and tables follow the order (transcriptomics only). When FALSE the note is a
#'   record of the order and does not say it was used (K359-4).
#' @return A list: `levels`, `source` (`recorded`, `first_appearance` or `mismatch`) and `note`.
#' @noRd
omicsDesignGroupOrder <- function(designMatrix, recorded = NULL, used = TRUE) {
    assigned <- !is.na(designMatrix$group) & designMatrix$group != ""
    inFile <- unique(as.character(designMatrix$group[assigned]))
    source <- if (is.null(recorded)) {
        "first_appearance"
    } else if (!anyDuplicated(recorded) && setequal(recorded, inFile)) {
        "recorded"
    } else {
        "mismatch"
    }
    levels <- if (identical(source, "recorded")) recorded else inFile
    listed <- paste(levels, collapse = ", ")
    note <- if (!isTRUE(used)) {
        switch(source,
            recorded = sprintf(paste("This design was saved with the groups added in this order: %s. Plots and tables for",
                "this kind of data list the groups alphabetically."), listed),
            first_appearance = paste("This design does not record the order in which the groups were added. Plots and",
                "tables for this kind of data list the groups alphabetically."),
            mismatch = paste("The group order saved with this design does not match the groups in the design file (the",
                "file may have been edited). Plots and tables for this kind of data list the groups alphabetically."))
    } else switch(source,
        recorded = sprintf("The groups are in the order you added them when this design was saved: %s.", listed),
        first_appearance = sprintf(paste("This design does not record the order in which the groups were added, so the groups",
            "are in the order they first appear in the design file: %s."), listed),
        mismatch = sprintf(paste("The group order saved with this design does not match the groups in the design file (the",
            "file may have been edited), so the groups are in the order they first appear in the design file: %s."), listed))
    list(levels = levels, source = source, note = note)
}

# ------------------------------------------------------------------------------------------------
# C8: the commit.
# ------------------------------------------------------------------------------------------------

#' `contrast_strings.tab` as the saved design has it. A design saved without comparisons removes an
#' earlier save's file, which reopening the project would otherwise read back.
#' @return The written path, or `NULL` without comparisons.
#' @noRd
writeOmicsDesignContrastsFile <- function(sourceDir, contrasts_tbl) {
    path <- file.path(sourceDir, "contrast_strings.tab")
    if (is.null(contrasts_tbl) || nrow(contrasts_tbl) == 0L) {
        unlink(path.expand(path), expand = FALSE)
        return(NULL)
    }
    logger::log_info(paste("Writing contrasts to:", path))
    writeLines(contrasts_tbl$contrasts, path)
    path
}

#' VAL-1259: only true quantities are numbers. A column vroom typed as a date, a time or both is a label: it is read
#' again as the file writes it (the session store does not hold date and time columns).
#' @param table The table as read from `path`.
#' @noRd
omicsTemporalColumnsAsText <- function(table, path) {
    temporal <- names(table)[vapply(table, inherits, logical(1), what = c("Date", "POSIXt", "difftime"))]
    if (!length(temporal)) return(table)
    text <- vroom::vroom(path, col_select = dplyr::all_of(temporal), col_types = vroom::cols(.default = "c"),
        altrep = FALSE, show_col_types = FALSE, progress = FALSE)
    table[temporal] <- text[temporal]
    table
}

#' What a Save writes, kept before its first write: the bus fields and the project's design files, set aside in a folder
#' inside the project's script folder. A data table is hard linked, not copied (the writers never write into an existing
#' data table), so it takes no space and nothing when the Save does not write it. A Save that fails before the session
#' holds the design puts both back. Files that cannot be set aside refuse the Save.
#' @return A list of two functions: `restore()`, FALSE when a file could not be put back (the set-aside folder is then
#'   kept and its name is the attribute `folder`), and `drop()` (removes the set-aside folder).
#' @noRd
keepOmicsDesignSave <- function(workflowData, sourceDir) {
    fields <- c("design_matrix", "data_cln", "contrasts_tbl", "config_list", "column_mapping", "design_renames",
        "ruv_control_list")
    read <- function(field) shiny::withReactiveDomain(NULL, shiny::isolate(workflowData[[field]]))
    values <- lapply(stats::setNames(nm = fields), read)
    folder <- length(sourceDir) == 1L && is.character(sourceDir) && dir.exists(sourceDir)
    written <- function() {
        if (!folder) return(character(0))
        files <- list.files(sourceDir, pattern = "^(design_matrix[.]tab|contrast_strings[.]tab|data_cln.*[.]tab)$")
        union(files, Filter(function(name) file.exists(file.path(sourceDir, name)), c("assay_manifest.txt",
            "column_mapping.json", "manifest.json", "config.ini", OMICS_DESIGN_CONTROL_LIST_FILE)))
    }
    before <- written()
    copies <- if (length(before)) tempfile("design-kept-", tmpdir = sourceDir)
    if (length(before)) {
        set <- dir.create(copies, showWarnings = FALSE) && all(vapply(before, function(name) {
            from <- file.path(sourceDir, name)
            to <- file.path(copies, name)
            if (grepl("^data_cln.*[.]tab$", name) && suppressWarnings(file.link(from, to))) return(TRUE)
            suppressWarnings(file.copy(from, to)) && identical(file.size(from), file.size(to))
        }, logical(1)))
        if (!set) {
            unlink(path.expand(as.character(copies)), recursive = TRUE, expand = FALSE)
            omicsDesignRefuse(omicsDesignNotSetAsideText(sourceDir))
        }
    }
    keepCopies <- FALSE
    list(restore = function() {
        for (field in fields) if (!identical(read(field), values[[field]])) {
            workflowData[[field]] <- values[[field]]
        }
        if (!folder) return(TRUE)
        added <- file.path(sourceDir, setdiff(written(), before))
        unlink(path.expand(added), expand = FALSE)
        back <- vapply(before, function(name) {
            kept <- file.path(copies, name)
            target <- file.path(sourceDir, name)
            # a rename, never a copy over the file: the set-aside data table can be the very file that is still there
            same <- function() identical(unname(tools::md5sum(kept)), unname(tools::md5sum(target)))
            (file.exists(target) && !dir.exists(target) && same()) || suppressWarnings(file.rename(kept, target))
        }, logical(1))
        if (all(back) && !any(file.exists(added))) return(TRUE)
        keepCopies <<- TRUE
        logger::log_error(paste("Design files could not be put back:", paste(c(before[!back], basename(added)[file.exists(added)]),
            collapse = ", "), "; the earlier files are in", copies))
        structure(FALSE, folder = basename(copies %||% ""))
    }, drop = function() if (!keepCopies) unlink(path.expand(as.character(copies)), recursive = TRUE, expand = FALSE))
}

#' Why a Save is refused when the earlier design files cannot be set aside. DRAFT wording for the owner.
#' @noRd
omicsDesignNotSetAsideText <- function(sourceDir) {
    if (file.access(sourceDir, 2L) != 0L) {
        return("The project folder is read-only: allow writing to it, then save the design again.")
    }
    paste("The earlier design files could not be set aside in the project folder, most likely because the disk is full:",
        "free some space, then save the design again.")
}

#' A failed Save whose earlier files could not be put back. DRAFT wording for the owner.
#' @noRd
omicsDesignFilesMismatchText <- function(folder) {
    paste0("Error saving design matrix results: the design files in the project folder could not be put back and no ",
        "longer match the design in use. Save the design again.",
        if (nzchar(folder)) paste0(" The earlier files are kept in the folder '", folder, "' inside the project's script folder."))
}

#' C8. The design's artifacts in the source directory, in today's order: `design_matrix.tab`,
#' `contrast_strings.tab` (with contrasts), one `data_cln_<assay>.tab` per assay,
#' `assay_manifest.txt`, `column_mapping.json` (with a mapping), `manifest.json` and `config.ini`
#' (with a configuration; a failed write is a warning, as today).
#' @param results A builder result (`design_matrix`, `data_cln` as tables, `contrasts_tbl`).
#' @return The written paths, by artifact.
#' @noRd
writeOmicsDesignArtifacts <- function(sourceDir, results, columnMapping, configList) {
    keep <- if (!"ruv_control_list" %in% names(results)) OMICS_DESIGN_CONTROL_LIST_FILE
    paths <- replaceOmicsDesignSet(sourceDir, function(folder) {
        writeOmicsDesignSetFiles(folder, results, columnMapping, configList)
    }, keep = keep, keepEarlier = isTRUE(results$imported))
    rapply(paths, function(path) file.path(sourceDir, basename(path)), how = "replace")
}

#' The files of `writeOmicsDesignArtifacts()`, written into `sourceDir` (the set's temporary folder).
#' @noRd
writeOmicsDesignSetFiles <- function(sourceDir, results, columnMapping, configList) {
    paths <- list(design_matrix = file.path(sourceDir, "design_matrix.tab"))
    logger::log_info(paste("Writing design matrix to:", paths$design_matrix))
    utils::write.table(results$design_matrix, file = paths$design_matrix, sep = "\t", row.names = FALSE,
        quote = FALSE)
    # A design saved without comparisons leaves no comparisons file.
    paths$contrasts <- writeOmicsDesignContrastsFile(sourceDir, results$contrasts_tbl)
    assayNames <- names(results$data_cln)
    paths$assays <- character()
    for (assayName in assayNames) {
        assayPath <- file.path(sourceDir, paste0("data_cln_", assayName, ".tab"))
        logger::log_info(paste("Writing assay data to:", assayPath))
        # a new file, never into the earlier one: `keepOmicsDesignSave()` holds that one by a hard link
        unlink(path.expand(assayPath), expand = FALSE)
        utils::write.table(results$data_cln[[assayName]], file = assayPath, sep = "\t", row.names = FALSE,
            quote = FALSE)
        paths$assays <- c(paths$assays, assayPath)
    }
    paths$assay_manifest <- file.path(sourceDir, "assay_manifest.txt")
    writeLines(assayNames, paths$assay_manifest)
    logger::log_info(sprintf("Saved assay manifest with %d assays: %s", length(assayNames),
        paste(assayNames, collapse = ", ")))
    record <- omicsDesignRenameRecord(columnMapping)
    if (!is.null(columnMapping)) {
        paths$column_mapping <- file.path(sourceDir, "column_mapping.json")
        # The folder's tables carry the new names; the renames belong to the session, whose imported tables do not.
        columnMapping[c("sample_renames", "folder_renames", "folder_unknown")] <- NULL
        jsonlite::write_json(columnMapping, paths$column_mapping, auto_unbox = TRUE)
    }
    paths$manifest <- file.path(sourceDir, "manifest.json")
    jsonlite::write_json(c(list(data_path = "assay_manifest.txt", design_matrix_path = "design_matrix.tab",
        contrast_strings_path = "contrast_strings.tab", column_mapping_path = "column_mapping.json"),
        omicsDesignGroupOrderEntry(results), omicsDesignOmicEntry(results), omicsDesignManifestRenames(record)), paths$manifest,
        auto_unbox = TRUE, pretty = TRUE)
    # KIT-359: the supplied RUV control list is recorded with the design.
    writeOmicsDesignControlList(sourceDir, results)
    if (!is.null(configList)) {
        configPath <- file.path(sourceDir, "config.ini")
        tryCatch({
            writeOmicConfigIni(configList, configPath)
            stampOmicsDaFormulaTime(configPath)
            paths$config <- configPath
        }, error = function(e) {
            logger::log_warn(paste("Could not save config.ini:", e$message))
        })
    }
    paths
}

#' The names of the files that together are a saved design (`config.ini`, which also holds the project's settings, is
#' handled beside them).
#' @noRd
omicsDesignSetNames <- function(folder) {
    list.files(folder, pattern = paste0("^(design_matrix[.]tab|contrast_strings[.]tab|data_cln(_.*)?[.]tab|",
        "assay_manifest[.]txt|column_mapping[.]json|manifest[.]json|", OMICS_DESIGN_CONTROL_LIST_FILE, ")$"))
}

#' The saved design in `sourceDir` is one set of files: it is replaced whole or left whole. `write(folder)` writes the new
#' set into a temporary folder; only then are the files moved over the earlier ones, and if one cannot be replaced (open
#' in another program, a full disk) the earlier set is put back.
#' @param keep Names of earlier files the new set keeps as they are.
#' @param keepEarlier Whether an earlier set that differs from the new one is also copied to `earlier_design_<time>`.
#' @param copied Names of files `write()` copies from another folder as they are (checked by their size there).
#' @return What `write()` returned.
#' @noRd
replaceOmicsDesignSet <- function(sourceDir, write, keep = character(), keepEarlier = FALSE, copied = character()) {
    recoverOmicsDesignSet(sourceDir)
    work <- tempfile("design-write-", tmpdir = sourceDir)
    staged <- file.path(work, "new")
    before <- file.path(work, "before")
    keepWork <- FALSE
    on.exit(if (!keepWork) unlink(path.expand(as.character(work)), recursive = TRUE, expand = FALSE))
    failed <- function(name, advice = NULL) {
        advice <- advice %||% if (file.access(sourceDir, 2L) != 0L)
            "The project folder is read-only: allow writing to it, then try again." else
            "Close it if it is open in another program (for example Excel), then try again."
        rlang::abort(sprintf(paste("The design files in the project folder could not be updated: %s could not be written.",
            "%s The earlier design files were left as they were."), name, advice), class = "omics_design_set_not_written")
    }
    if (!dir.create(staged, recursive = TRUE, showWarnings = FALSE) || !dir.create(before)) failed("the folder")
    config <- if (file.exists(file.path(sourceDir, "config.ini"))) "config.ini"
    old <- c(omicsDesignSetNames(sourceDir), config)
    for (name in old) if (!file.copy(file.path(sourceDir, name), file.path(before, name))) failed(name)
    for (name in intersect(keep, old)) file.copy(file.path(before, name), file.path(staged, name))
    value <- write(staged)
    new <- list.files(staged)
    # A full disk can cut a file short without an error: every file of the set ends with a whole line.
    for (name in setdiff(new, c(keep, copied))) {
        if (!omicsDesignFileComplete(file.path(staged, name))) failed(name,
            "It was cut short, most likely because the disk is full: free some space, then try again.")
    }
    removed <- setdiff(old, c(new, "config.ini"))
    # Compared only where an earlier set is to be kept aside.
    differs <- if (isTRUE(keepEarlier)) vapply(setdiff(old, "config.ini"), function(name) {
        !name %in% new || !omicsDesignSameFile(file.path(before, name), file.path(staged, name))
    }, logical(1))
    # A file the new set keeps as it is stays where it is.
    moved <- setdiff(new, intersect(keep, old))
    # Written before the first file moves and removed after the last: a move cut off by closing the app is undone later.
    writeLines(setdiff(new, old), file.path(work, "moving"))
    tryCatch({
        for (name in moved) if (!suppressWarnings(file.rename(file.path(staged, name), file.path(sourceDir, name)))) failed(name)
        for (name in removed) if (unlink(path.expand(as.character(file.path(sourceDir, name))), expand = FALSE) != 0L || file.exists(file.path(sourceDir, name))) failed(name)
    }, error = function(error) {
        unlink(path.expand(as.character(file.path(sourceDir, setdiff(new, old)))), expand = FALSE)
        restored <- vapply(old, function(name) suppressWarnings(file.copy(file.path(before, name),
            file.path(sourceDir, name), overwrite = TRUE)), logical(1))
        # A file that could not be put back and does not already hold the earlier content leaves the folder mixed.
        mixed <- old[!restored & !vapply(old, function(name) identical(unname(tools::md5sum(file.path(before, name))),
            unname(tools::md5sum(file.path(sourceDir, name)))), logical(1))]
        if (length(mixed)) {
            keepWork <<- TRUE
            unlink(path.expand(as.character(file.path(work, "moving"))), expand = FALSE)
            rlang::abort(sprintf(paste("The design files in the project folder could not be updated, and %s could not be",
                "put back. The earlier files are kept in the folder '%s' inside the project's script folder: copy them",
                "back before you continue."), paste(mixed, collapse = ", "), file.path(basename(work), "before")),
                class = "omics_design_set_not_written")
        }
        stop(error)
    })
    # This save is whole and newer than any cut-off one that could not be undone: none of those is undone later.
    unlink(path.expand(as.character(file.path(list.files(sourceDir, pattern = "^design-write-", full.names = TRUE), "moving"))), expand = FALSE)
    if (isTRUE(keepEarlier) && any(differs)) keepOmicsEarlierDesign(sourceDir, before)
    value
}

#' Whether a written file of a design set is whole: it is not empty and ends with a line end.
#' @noRd
omicsDesignFileComplete <- function(file) {
    size <- file.size(file)
    if (is.na(size) || size == 0) return(FALSE)
    connection <- base::file(file, "rb")
    on.exit(close(connection))
    seek(connection, size - 1)
    identical(readBin(connection, "raw", 1L), charToRaw("\n"))
}

#' Whether two files of a design set hold the same design: empty and `NA` table cells are one, an empty JSON entry is
#' none, and the recorded omic is not part of the design.
#' @noRd
omicsDesignSameFile <- function(a, b) {
    if (identical(unname(tools::md5sum(a)), unname(tools::md5sum(b)))) return(TRUE)
    # the data table is not parsed: it can hold millions of rows
    if (identical(basename(a), "data_cln.tab")) return(FALSE)
    read <- function(file) {
        if (grepl("[.]json$", file)) {
            value <- jsonlite::read_json(file, simplifyVector = TRUE)
            value$omic_type <- NULL
            value <- Filter(function(entry) length(entry) > 0L, value)
            value[order(names(value))]
        } else {
            utils::read.delim(file, check.names = FALSE, colClasses = "character", quote = "",
                na.strings = c("", "NA"))
        }
    }
    if (!grepl("[.](json|tab)$", a)) return(FALSE)
    isTRUE(tryCatch(identical(read(a), read(b)), error = function(e) FALSE))
}

#' What a table's values are, one digest per column, taken one column at a time.
#' @param columns The table's column names.
#' @param column `column(name)` gives that column's values.
#' @noRd
omicsDesignTableMark <- function(columns, column) {
    vapply(stats::setNames(nm = columns), function(name) {
        value <- column(name)
        digest::digest(if (is.numeric(value)) as.numeric(value) else as.vector(value), algo = "xxhash64")
    }, character(1))
}

#' Remember, for this session, which values the project's `data_cln.tab` was read with.
#' @param table The table as it was read from that file (or from the file it is a byte copy of).
#' @noRd
rememberOmicsDesignTableFile <- function(manager, sourceDir, table) {
    file <- if (length(sourceDir) == 1L) file.path(sourceDir, "data_cln.tab")
    if (!inherits(manager, "DIAStateAdapter") || !is.data.frame(table) || !isTRUE(file.exists(file))) return(invisible(NULL))
    manager$.context$design_table_file <- list(path = normalizePath(file, winslash = "/"),
        info = file.info(file)[c("size", "mtime")],
        mark = omicsDesignTableMark(names(table), function(name) table[[name]]))
    invisible(NULL)
}

#' TRUE when the table a design save holds is the one the project's `data_cln.tab` was read with and neither has
#' changed since: the save then leaves the file alone. The file is not read.
#' @noRd
omicsDesignTableIsTheFile <- function(manager, reference, sourceDir) {
    held <- if (inherits(manager, "DIAStateAdapter")) manager$.context$design_table_file
    file <- file.path(sourceDir, "data_cln.tab")
    if (is.null(held) || !file.exists(file) || !identical(held$path, normalizePath(file, winslash = "/")) ||
            !identical(held$info, file.info(file)[c("size", "mtime")])) {
        return(FALSE)
    }
    scope <- newWorkflowTableReadScope(manager$.context$store, reference, reader = "arrow", metadata_only = TRUE)
    on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
    columns <- scope$metadata$columns
    if (!identical(columns, names(held$mark))) return(FALSE)
    for (name in columns) {
        values <- list()
        streamWorkflowTableRows(scope, name, function(data, offset, row_names) {
            values[[length(values) + 1L]] <<- data[[name]]
        })
        now <- omicsDesignTableMark(name, function(unused) do.call(c, values))
        if (!identical(now[[1L]], held$mark[[name]])) return(FALSE)
    }
    TRUE
}

#' A design save that was cut off while its files were being moved (the app was closed) is undone: the earlier files
#' are put back. Returns TRUE when the earlier files were put back; FALSE otherwise, with the attribute `unfinished`
#' (the sentence to show) when a cut-off save was found and there were none, or not all could be put back.
#' @noRd
recoverOmicsDesignSet <- function(sourceDir) {
    if (length(sourceDir) != 1L || !dir.exists(sourceDir)) return(invisible(FALSE))
    works <- list.files(sourceDir, pattern = "^design-write-", full.names = TRUE)
    works <- works[file.exists(file.path(works, "moving"))]
    restored <- FALSE
    unfinished <- NULL
    for (work in works) {
        unlink(path.expand(as.character(file.path(sourceDir, readLines(file.path(work, "moving"), warn = FALSE)))), expand = FALSE)
        earlier <- list.files(file.path(work, "before"), full.names = TRUE)
        copied <- file.copy(earlier, sourceDir, overwrite = TRUE)
        if (!all(copied)) {
            unfinished <- sprintf(paste("Not all earlier design files could be put back (%s). They are kept in the",
                "project folder's '%s'."), paste(basename(earlier)[!copied], collapse = ", "),
                file.path(basename(work), "before"))
            next
        }
        unlink(path.expand(as.character(work)), recursive = TRUE, expand = FALSE)
        if (length(earlier)) restored <- TRUE else unfinished <- "There were no earlier design files to put back."
    }
    if (!is.null(unfinished)) return(invisible(structure(FALSE, unfinished = unfinished)))
    invisible(restored)
}

#' The earlier design set, kept in the project folder; a failure to copy is said.
#' @noRd
keepOmicsEarlierDesign <- function(sourceDir, before) {
    stamp <- paste0("earlier_design_", format(Sys.time(), "%Y%m%d-%H%M%S"))
    aside <- make.unique(c(list.files(sourceDir), stamp), sep = "-")
    aside <- file.path(sourceDir, aside[[length(aside)]])
    if (!dir.create(aside) || !all(file.copy(list.files(before, full.names = TRUE), aside))) {
        logger::log_warn(paste("The earlier design files could not all be copied to", aside))
        if (!is.null(shiny::getDefaultReactiveDomain())) {
            shiny::showNotification(paste("A copy of the design files that were in the project folder could not be made",
                "(check the free disk space). The new files were saved."), type = "warning", duration = NULL)
        }
        return(invisible(NULL))
    }
    logger::log_info(paste("The earlier design files are kept in", aside))
    if (!is.null(shiny::getDefaultReactiveDomain())) {
        shiny::showNotification(sprintf("The design files that were in the project folder are kept in its folder '%s'.",
            basename(aside)), type = "message", duration = 15)
    }
    invisible(aside)
}

#' The design set an import leaves in the project: the imported design and comparisons with the data of the imported
#' folder, its column mapping, group order, control list and formula. The reports and the publication copy read it, and
#' the project's folder can be opened with "Import Existing Design". A folder imported from the project's own directory
#' already holds it. When it cannot be written whole, the earlier set stays and the user is told.
#' @param designFile The imported folder's design file.
#' @param columnMapping Written when the folder has none (lipidomics, metabolomics, transcriptomics).
#' @param configList Its model formula goes into `config.ini`; NULL leaves the file as it is.
#' @param controlList The session's RUV control list, written when the folder records none.
#' @param workflowType Proteomics' workflow type, which opening the folder needs in `config.ini`.
#' @param manager The session owner, which records whether the project's files are behind the session.
#' @param lead What is said before the files could not be written (`tellOmicsDesignImportBehind()`).
#' @return Whether the project's folder holds the imported design.
#' @noRd
writeOmicsImportedDesignFiles <- function(sourceDir, designFile, designMatrix, contrasts, columnMapping = NULL,
                                          configList = NULL, controlList = NULL, workflowType = NULL,
                                          manager = NULL, lead = NULL) {
    if (is.null(sourceDir) || !dir.exists(sourceDir) || !is.character(designFile)) return(invisible(FALSE))
    from <- dirname(designFile)
    if (identical(normalizePath(from, mustWork = FALSE), normalizePath(sourceDir, mustWork = FALSE))) {
        # The session holds the design by now: a file that cannot be written is said, not thrown.
        return(invisible(tryCatch({
            updateOmicsOwnDesignFolder(sourceDir, configList, contrasts)
            noteOmicsDesignFiles(manager)
            TRUE
        }, error = function(error) {
            tellOmicsDesignImportBehind(error, manager, lead)
            FALSE
        })))
    }
    manifest <- file.path(from, "assay_manifest.txt")
    data <- if (file.exists(manifest)) {
        c("assay_manifest.txt", "column_mapping.json", paste0("data_cln_", readLines(manifest, warn = FALSE), ".tab"))
    } else "data_cln.tab"
    wanted <- c(data, "manifest.json", OMICS_DESIGN_CONTROL_LIST_FILE)
    tryCatch({
        replaceOmicsDesignSet(sourceDir, function(folder) {
            for (name in wanted[file.exists(file.path(from, wanted))]) {
                # a copy cut short (a full disk) is shorter than its source
                if (!file.copy(file.path(from, name), file.path(folder, name)) ||
                        !identical(file.size(file.path(folder, name)), file.size(file.path(from, name)))) {
                    stop("could not copy ", name)
                }
            }
            utils::write.table(as.data.frame(designMatrix), file.path(folder, "design_matrix.tab"), sep = "\t",
                row.names = FALSE, quote = FALSE)
            writeOmicsDesignContrastsFile(folder, contrasts)
            if (!is.null(columnMapping) && "assay_manifest.txt" %in% data && !file.exists(file.path(folder, "column_mapping.json"))) {
                jsonlite::write_json(columnMapping, file.path(folder, "column_mapping.json"), auto_unbox = TRUE)
            }
            if (length(controlList) && !file.exists(file.path(folder, OMICS_DESIGN_CONTROL_LIST_FILE))) {
                writeOmicsDesignControlList(folder, list(ruv_control_list = controlList))
            }
            writeOmicsImportedConfig(sourceDir, folder, configList, workflowType)
        }, keepEarlier = TRUE, copied = wanted)
        noteOmicsDesignFiles(manager)
        invisible(TRUE)
    }, error = function(error) {
        tellOmicsDesignImportBehind(error, manager, lead)
        invisible(FALSE)
    })
}

#' The model formula written to `config.ini`, or an error: the writer itself only warns.
#' @noRd
requireOmicsDaFormulaIni <- function(sourceDir, configList) {
    if (omicsDesignScalarString(configList[["deAnalysisParameters"]][["formula_string"]]) &&
            !isTRUE(writeOmicsDaFormulaIni(sourceDir, configList, create = TRUE))) {
        stop("config.ini could not be written")
    }
    invisible(NULL)
}

#' The project's own comparisons file in an older version's form (a `contrasts` first line, `name=expression`) is
#' written bare, so later readers count and name its comparisons rightly. A saved session records that file's lines, and
#' rewriting them would make the session look like another design's: with a session in the folder the file is left, and
#' this is said (DRAFT wording).
#' @noRd
writeOmicsBareContrastsFile <- function(sourceDir, contrasts) {
    path <- file.path(sourceDir, "contrast_strings.tab")
    if (!file.exists(path)) return(invisible(NULL))
    lines <- readLines(path, warn = FALSE)
    lines <- trimws(lines[nzchar(trimws(lines))])
    if (!length(lines) || (lines[[1L]] != "contrasts" && !any(grepl("=", lines, fixed = TRUE)))) {
        return(invisible(NULL))
    }
    if (length(list.files(sourceDir, pattern = "filtered_session"))) {
        shiny::showNotification(paste("The project's contrast_strings.tab is kept as it was written, with names in",
            "front of the comparisons, because the project holds a saved session made with that file. A report made",
            "without an analysis record may count its lines wrongly."), type = "warning", duration = NULL)
        return(invisible(NULL))
    }
    writeOmicsDesignContrastsFile(sourceDir, contrasts)
    invisible(NULL)
}

#' A design folder that is the project's own: its formula recorded and, for a design without comparisons, the earlier
#' comparisons file removed. An error when either did not happen.
#' @noRd
updateOmicsOwnDesignFolder <- function(sourceDir, configList, contrasts) {
    if (!is.null(configList)) requireOmicsDaFormulaIni(sourceDir, configList)
    if (!NROW(contrasts)) {
        writeOmicsDesignContrastsFile(sourceDir, contrasts)
        if (file.exists(file.path(sourceDir, "contrast_strings.tab"))) stop("contrast_strings.tab could not be removed")
    } else {
        writeOmicsBareContrastsFile(sourceDir, contrasts)
    }
    invisible(NULL)
}

#' The copy of the imported files and the import summary that an import over a saved design keeps aside, put into the
#' project with the design they belong to.
#' @param pending The folder they wait in, or NULL.
#' @return A function that puts the project's earlier files back.
#' @noRd
promoteOmicsPendingImport <- function(pending, sourceDir) {
    if (!length(pending) || !dir.exists(pending)) return(function() invisible(NULL))
    files <- list.files(pending, recursive = TRUE)
    targets <- file.path(sourceDir, files)
    backups <- vapply(targets, function(target) {
        if (!file.exists(target)) return(NA_character_)
        backup <- tempfile("import-earlier-")
        if (!file.copy(target, backup)) stop("could not keep ", basename(target))
        backup
    }, character(1))
    undo <- function() {
        for (i in seq_along(targets)) {
            if (is.na(backups[[i]])) unlink(path.expand(targets[[i]]), expand = FALSE) else
                file.copy(backups[[i]], targets[[i]], overwrite = TRUE)
        }
        invisible(NULL)
    }
    for (i in seq_along(files)) {
        dir.create(dirname(targets[[i]]), recursive = TRUE, showWarnings = FALSE)
        if (!file.copy(file.path(pending, files[[i]]), targets[[i]], overwrite = TRUE)) {
            undo()
            stop("could not copy ", files[[i]])
        }
    }
    undo
}

#' The files kept aside by an import are dropped: saved with their design, or the session now holds other data.
#' @noRd
dropOmicsPendingImport <- function(workflowData) {
    read <- function(field) shiny::withReactiveDomain(NULL, shiny::isolate(workflowData[[field]]))
    pending <- read("processing_log")$setup_import$artifacts$pending
    if (length(pending)) unlink(path.expand(pending), recursive = TRUE, expand = FALSE)
    invisible(NULL)
}

#' What is said of a design file that could not be written.
#' @noRd
omicsDesignNotWrittenText <- function(error) {
    if (inherits(error, "omics_design_set_not_written")) conditionMessage(error) else
        "The design files in the project folder could not be updated and were left as they were."
}

#' A design file that could not be written: logged, and told to the user in plain words.
#' @noRd
notifyOmicsDesignNotWritten <- function(error, before = NULL, after = NULL) {
    logger::log_error(logger::skip_formatter(paste("Design files not written to the project:", conditionMessage(error))))
    if (!is.null(shiny::getDefaultReactiveDomain())) {
        text <- omicsDesignNotWrittenText(error)
        shiny::showNotification(paste(c(before, text, after), collapse = " "), type = "error", duration = NULL)
    }
    invisible(NULL)
}

#' The project's `config.ini` with the imported formula (and proteomics' workflow type), written into `folder`.
#' @noRd
writeOmicsImportedConfig <- function(sourceDir, folder, configList, workflowType = NULL) {
    if (is.null(configList)) return(invisible(NULL))
    path <- file.path(folder, "config.ini")
    current <- file.path(sourceDir, "config.ini")
    if (file.exists(current) && !file.copy(current, path)) stop("could not copy config.ini")
    requireOmicsDaFormulaIni(folder, configList)
    if (length(workflowType) == 1L && file.exists(path)) {
        lines <- readLines(path, warn = FALSE)
        entry <- paste("workflow_type =", workflowType)
        at <- grep("^\\s*workflow_type\\s*=", lines)
        section <- grep("^\\s*\\[globalParameters\\]", lines)
        lines <- if (length(at)) replace(lines, at, entry) else if (length(section))
            append(lines, entry, after = section[[1L]]) else c(lines, "[globalParameters]", entry)
        writeLines(lines, path)
    }
    invisible(NULL)
}

#' The wide omics' imported design written to the project (`writeOmicsImportedDesignFiles()`); the design table gets
#' the technical-replicate key a save records.
#' @noRd
writeOmicsImportedDesign <- function(workflowData, imported, sourceDir, config, designMatrix = NULL, ...) {
    designMatrix <- designMatrix %||% dplyr::mutate(imported$design_matrix, tech_rep_group = paste(group, replicates, sep = "_"))
    writeOmicsImportedDesignFiles(sourceDir, imported$design_file, designMatrix, imported$contrasts_tbl,
        columnMapping = imported$column_mapping,
        configList = if (!identical(config$shell$omic_type, "transcriptomics")) imported$config_list,
        manager = shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$state_manager)),
        controlList = shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$ruv_control_list)), ...)
}

#' C8. Commit a builder result, in the contract's order: the source directory, the omic's preflight
#' (`design$validate(results, columnMapping)`), the bus (design, owner binding at import, the held
#' tables, contrasts, configuration), the artifacts, the object (`design$build_object`), the owner
#' binding at design, the provenance (`design$record_provenance`) and the saved state. The QC
#' trigger, the tab status, the modal and the notifications stay in the GUI.
#' @param workflowData The workflow bus (its `column_mapping`, `data_format` and `state_manager`).
#' @param results The builder's result; its `data_cln` may be a held reference (KIT-075).
#' @param sourceDir The source directory (`experiment_paths$source_dir`).
#' @param config The omic's GUI configuration.
#' @return The object and the written paths, invisibly. A refusal (a missing source directory, a
#'   failed preflight) is `omics_design_refused`, signalled before the bus is written; a failure
#'   after it is `omics_design_save_failed`, with the original message.
#' @noRd
commitOmicsDesign <- function(workflowData, results, sourceDir, config) {
    design <- config$design
    route <- config$shell$routes[[1L]]
    logger::log_info(sprintf("Received results from %s design builder. Saving to workflow and disk.",
        design$label_lower))
    # KIT-075: the builder's result carries the tables' reference; they are read for this action.
    held <- results$data_cln
    results$data_cln <- resolveWorkflowOwnedValue(held, workflowData$state_manager)
    results$omic_type <- config$shell$omic_type
    if (is.null(sourceDir) || !dir.exists(sourceDir)) {
        omicsDesignRefuse("Could not find source directory to save files.")
    }
    columnMapping <- workflowData$column_mapping
    # G2-12: the mapping names the sample columns as the design saves them.
    if (!is.null(results$sample_renames)) {
        columnMapping <- omicsDesignRenamedMapping(columnMapping, unlist(results$sample_renames))
    }
    preflight <- design$validate(results, columnMapping)
    if (!isTRUE(preflight$valid)) {
        omicsDesignRefuse(paste(sprintf("Invalid %s design:", design$label_lower),
            paste(preflight$errors, collapse = "; ")))
    }
    # A failure from here on puts the bus and the files back as they were: the earlier design stays in use.
    kept <- keepOmicsDesignSave(workflowData, sourceDir)
    on.exit(kept$drop(), add = TRUE)
    earlierImport <- function() invisible(NULL)
    tryCatch({
        workflowData$design_renames <- omicsDesignRenameRecord(columnMapping)
        workflowData$design_matrix <- results$design_matrix
        if (!is.null(results$sample_renames)) workflowData$column_mapping <- columnMapping
        # KIT-312 (section C): the supplied RUV control list is a design-tab field (a result without one leaves the bus's).
        if ("ruv_control_list" %in% names(results)) workflowData$ruv_control_list <- omicsDesignControlIds(results$ruv_control_list)
        bindWorkflowOmicsOwnerAtImport(workflowData, route, workflowData$data_format)
        setWorkflowOmicsBusTables(workflowData, "data_cln", held)
        workflowData$contrasts_tbl <- results$contrasts_tbl
        # KIT-030: contrasts_tbl and config_list live on workflow_data only (no global copies).
        workflowData$config_list <- results$config_list
        paths <- writeOmicsDesignArtifacts(sourceDir, results, columnMapping, workflowData$config_list)
        earlierImport <- promoteOmicsPendingImport(workflowData$processing_log$setup_import$artifacts$pending, sourceDir)
        object <- design$build_object(results, columnMapping)
        # KIT-070: the session owner is bound to the omic's route here (the import wrote files only).
        bindWorkflowOwnerTypeAtDesign(workflowData, route, workflowData$data_format)
        # KIT-031/032: the design step's provenance (`design_builder`) and the workflow's inputs.
        if (isTRUE(design$design_import$record_design_file) && !is.null(results$design_file)) {
            design$record_provenance(workflowData$state_manager, object, source_dir = sourceDir, design_file = results$design_file)
        } else {
            design$record_provenance(workflowData$state_manager, object, source_dir = sourceDir)
        }
        workflowData$state_manager$saveState(state_name = design$state_name, s4_data_object = object,
            config_object = results$config_list, description = design$state_description)
        replaceOmicsDesignFormula(workflowData)
        dropOmicsPendingImport(workflowData)
        noteOmicsDesignFiles(workflowData$state_manager)
        logger::log_info(sprintf("Design save complete. Files saved to: %s", sourceDir))
        invisible(list(object = object, paths = paths))
    }, error = function(error) {
        earlierImport()
        back <- kept$restore()
        rlang::abort(conditionMessage(error), class = "omics_design_save_failed", original = error,
            files_not_restored = if (!isTRUE(back)) attr(back, "folder"))
    })
}

# ------------------------------------------------------------------------------------------------
# C10: the design import.
# ------------------------------------------------------------------------------------------------

#' The files of an exported design directory.
#' @noRd
omicsDesignImportFiles <- function(importPath) {
    list(design = file.path(importPath, "design_matrix.tab"),
        contrasts = file.path(importPath, "contrast_strings.tab"),
        manifest = file.path(importPath, "assay_manifest.txt"),
        column_mapping = file.path(importPath, "column_mapping.json"),
        config = file.path(importPath, "config.ini"))
}

#' C10. Whether an exported design directory has its design and assay manifest, with today's
#' message when not. The GUI shows the message; lipid closes the import modal first, metab after
#' the check (P-11 keeps both).
#' @return A list: `ok`, and `message` when not, else `files`.
#' @noRd
checkOmicsDesignImportFiles <- function(importPath) {
    files <- omicsDesignImportFiles(importPath)
    # KIT-350: a folder with design files and no assay manifest is a design to apply to the data imported in this session.
    if (!length(omicsDesignImportCandidates(importPath))) {
        return(list(ok = FALSE, message = omicsDesignImportText("no_design")))
    }
    if (file.exists(files$manifest) && !file.exists(files$design)) {
        return(list(ok = FALSE, message = omicsDesignImportText("saved_design_name")))
    }
    if (!file.exists(files$manifest)) {
        return(list(ok = FALSE, design_only = TRUE, message = omicsDesignImportText("no_data")))
    }
    list(ok = TRUE, files = files)
}

#' KIT-350 (DRAFT wording for the owner). The texts of the design-only import, shared by every omic.
#' @noRd
omicsDesignImportText <- function(which) {
    switch(which,
        no_design = paste("The selected folder has no design file. It needs design_matrix.tab, or another file whose",
            "name starts with 'design' and ends in '.tab'."),
        no_data = paste("This folder has a design file but no saved analysis data, and no data has been imported in",
            "this session. Import your data first (Import tab), then import the design file again."),
        saved_design_name = paste("This folder holds saved analysis data and a design file that is not called",
            "design_matrix.tab. To restore the folder as it was saved, rename the design file to design_matrix.tab."))
}

#' KIT-350. The design files in a folder: every file named design*.tab (the choice is the user's when there is more than
#' one, or the one is not design_matrix.tab).
#' @noRd
omicsDesignImportCandidates <- function(importPath) {
    sort(list.files(importPath, pattern = "^design.*\\.tab$", ignore.case = TRUE))
}

#' KIT-350. The design file of a design-only import: `chosen` (a file name in the folder), else design_matrix.tab when it
#' is the only candidate; otherwise the user has to choose (`needs_choice`). Never a silent guess.
#' @return A list: `ok`; with `ok = FALSE` the `message`; else `file` or `needs_choice` with the `candidates`.
#' @noRd
omicsDesignImportPickFile <- function(importPath, chosen = NULL) {
    candidates <- omicsDesignImportCandidates(importPath)
    if (!length(candidates)) return(list(ok = FALSE, message = omicsDesignImportText("no_design")))
    if (!is.null(chosen)) {
        if (!length(chosen) == 1L || !chosen %in% candidates) {
            return(list(ok = FALSE, message = sprintf("The design file '%s' is not in the selected folder.", paste(chosen, collapse = ", "))))
        }
        return(list(ok = TRUE, file = file.path(importPath, chosen), candidates = candidates))
    }
    if (identical(candidates, "design_matrix.tab")) {
        return(list(ok = TRUE, file = file.path(importPath, candidates), candidates = candidates))
    }
    list(ok = TRUE, needs_choice = TRUE, candidates = candidates)
}

#' KIT-350. The runs in one list that are not in the other, by side.
#' @noRd
omicsDesignRunDifferences <- function(designRuns, dataRuns) {
    designRuns <- unique(as.character(designRuns))
    dataRuns <- unique(as.character(dataRuns))
    list(not_in_data = setdiff(designRuns, dataRuns), not_in_design = setdiff(dataRuns, designRuns))
}

#' KIT-350 (DRAFT wording). The text refusing a design file whose runs are not the data's runs, or NULL when they are the
#' same set. Up to 10 names are listed per side.
#' @param designRuns The design file's `Run` values.
#' @param dataRuns The imported data's sample names.
#' @noRd
omicsDesignRunMismatch <- function(designRuns, dataRuns) {
    differences <- omicsDesignRunDifferences(designRuns, dataRuns)
    if (!length(differences$not_in_data) && !length(differences$not_in_design)) return(NULL)
    omicsDesignRunMismatchText(differences)
}

omicsDesignRunMismatchText <- function(differences) {
    listed <- function(names) {
        shown <- paste(utils::head(names, 10L), collapse = ", ")
        if (length(names) > 10L) paste0(shown, ", and ", length(names) - 10L, " more") else shown
    }
    parts <- c(
        if (length(differences$not_in_data)) sprintf("In the design file but not in your data (%d): %s.",
            length(differences$not_in_data), listed(differences$not_in_data)),
        if (length(differences$not_in_design)) sprintf("In your data but not in the design file (%d): %s.",
            length(differences$not_in_design), listed(differences$not_in_design)))
    paste(c("The samples in the design file are not the samples of your imported data, so the design was not used.",
        parts, "The 'Run' column of the design file must list exactly the samples of your data.",
        "You can also enter the design on the Design page."), collapse = " ")
}

#' KIT-350. The design's runs as the imported data names them. The import's own sample-name cleaning
#' (`janitor::make_clean_names`, the "Sanitize Sample Names" option, on by default) lower-cases names and replaces
#' characters, so a design written with the file's original names is matched after the same cleaning when it does not
#' match as written. Each name is cleaned on its own (no de-duplication), and names that become the same are refused:
#' the import's de-duplication depends on the data's order, so such samples cannot be told apart.
#' @return A list: `runs` (the design's runs, cleaned when that was needed) and `refusal` (NULL, or the text refusing
#'   it; when cleaning was tried the comparison with fewer differences is the one reported).
#' @noRd
omicsDesignAlignRuns <- function(designRuns, dataRuns) {
    designRuns <- as.character(designRuns)
    raw <- omicsDesignRunDifferences(designRuns, dataRuns)
    if (!length(raw$not_in_data) && !length(raw$not_in_design)) return(list(runs = designRuns, refusal = NULL))
    cleaned <- vapply(designRuns, janitor::make_clean_names, character(1), USE.NAMES = FALSE)
    cleanedDifferences <- omicsDesignRunDifferences(cleaned, dataRuns)
    if (!anyDuplicated(designRuns) && !anyDuplicated(cleaned) && !length(cleanedDifferences$not_in_data) &&
        !length(cleanedDifferences$not_in_design)) {
        return(list(runs = cleaned, refusal = NULL))
    }
    if (anyDuplicated(designRuns) || anyDuplicated(cleaned)) {
        clash <- unique(designRuns[duplicated(cleaned) | duplicated(cleaned, fromLast = TRUE)])
        if (!anyDuplicated(designRuns) && length(clash)) {
            return(list(runs = designRuns, refusal = paste("The sample names in the design file become the same after the",
                "import's name cleaning (lower case, characters replaced), so they cannot be matched to your data:",
                paste(utils::head(clash, 10L), collapse = ", "), "- rename them in the design file.")))
        }
    }
    size <- function(differences) length(differences$not_in_data) + length(differences$not_in_design)
    list(runs = designRuns, refusal = omicsDesignRunMismatchText(if (size(cleanedDifferences) < size(raw)) cleanedDifferences else raw))
}

#' KIT-350. The imported data of this session as a design-only import takes it, by omic: proteomics' runs and its table
#' as the design builder starts from it (`protDesignSessionData`); the wide omics' assay tables and column mapping from
#' the bus. NULL when no data is imported.
#' @return A list: `runs`, `data` (proteomics: the cleaned table or its reference; wide: the assay list) and, for the
#'   wide omics, `column_mapping`.
#' @noRd
omicsDesignSessionData <- function(workflowData, config) {
    if (identical(config$design$commit, "prot_hook")) {
        session <- protDesignSessionData(workflowData)
        if (is.null(session)) return(NULL)
        return(list(runs = session$runs, data = session$data))
    }
    assayList <- shiny::isolate(getWorkflowOmicsBusTables(workflowData, "data_tbl"))
    if (is.null(assayList) || length(assayList) == 0L) return(NULL)
    columnMapping <- shiny::isolate(workflowData$column_mapping)
    renames <- omicsDesignRecordedRenames(assayList, columnMapping)
    if (length(renames)) assayList <- renameOmicsDesignAssayColumns(assayList, renames)
    list(runs = omicsDesignSampleColumns(assayList, columnMapping, config), data = assayList,
        column_mapping = columnMapping)
}

#' KIT-350. A design file and its contrasts as the design builder's save result: the file's design (its runs as the data
#' names them), refused in plain words when it cannot be applied (the runs, then the checks the wide-omics import
#' applies: unique runs, a group and a replicate number for every run), then the builder's own payload (the assigned
#' runs, `tech_rep_group`, the technical-replicate rules, the data trimmed to the design) with the session's
#' configuration. Nothing is written or changed.
#' @param workflowData The workflow bus.
#' @param config The omic's GUI configuration.
#' @param designFile,contrastFile The files (the contrasts file may be absent).
#' @return The builder's result (`design_matrix`, `data_cln` or `data_reference`, `contrasts_tbl`, `config_list`). A
#'   refusal is `omics_design_refused`.
#' @noRd
buildOmicsDesignOnlyResults <- function(workflowData, config, designFile, contrastFile) {
    design <- config$design
    prot <- identical(design$commit, "prot_hook")
    session <- omicsDesignSessionData(workflowData, config)
    if (is.null(session)) omicsDesignRefuse(omicsDesignImportText("no_data"))
    designMatrix <- readOmicsDesignFile(designFile,
        readOmicsDesignTable(designFile, labels = !identical(config$shell$omic_type, "transcriptomics")))
    if (!"Run" %in% names(designMatrix)) {
        omicsDesignRefuse("The design file needs a 'Run' column (the sample names) and a 'group' column.")
    }
    aligned <- omicsDesignAlignRuns(designMatrix$Run, session$runs)
    if (!is.null(aligned$refusal)) omicsDesignRefuse(aligned$refusal)
    designMatrix$Run <- aligned$runs
    # The builder's and the wide-omics import's design checks (unique runs, a group and a replicate number for each);
    # proteomics' table is one long table, so the check sees its runs as one assay's sample columns.
    rules <- omicsDesignRules(if (prot) "lipidomics" else config$shell$omic_type)
    if (prot) rules$label <- "Proteomics"
    assays <- if (prot) list(data = stats::setNames(as.data.frame(as.list(rep(0, length(session$runs)))), session$runs)) else session$data
    mapping <- if (prot) list(sample_columns = session$runs) else session$column_mapping
    # The columns chosen at import are the samples; a numeric annotation column (m.z, retention time) is not one.
    if (!prot && length(mapping$sample_columns)) {
        unchosen <- replace(mapping, "sample_columns", list(NULL))
        assays <- lapply(assays, function(table) {
            others <- setdiff(omicsDesignSampleColumnsForAssay(table, unchosen, rules), mapping$sample_columns)
            as.data.frame(table)[!names(table) %in% others]
        })
    }
    checked <- validateOmicsDesignAlignment(designMatrix, assays, rules, columnMapping = mapping)
    if (!isTRUE(checked$valid)) {
        omicsDesignRefuse(paste("The design file cannot be used:", paste(checked$errors, collapse = "; ")))
    }
    configList <- shiny::isolate(workflowData$config_list)
    # The formula the design folder records, when it records one, is the imported design's; else the session's.
    if (!identical(config$shell$omic_type, "transcriptomics")) {
        configList <- setOmicsDesignFormula(configList, readOmicsDesignFolderFormula(dirname(designFile)))
    }
    formulaString <- resolveOmicsDesignFormula(configList)
    results <- if (prot) {
        manager <- shiny::isolate(workflowData$state_manager)
        payload <- function() buildProtDesignSaveResultsPayload(designMatrix, character(0), session$data, NULL, configList,
            formulaString, suggestRoles = FALSE)
        built <- if (inherits(manager, "DIAStateAdapter")) withDIAStateScope(manager, payload) else payload()
        if (is.list(built) && inherits(manager, "DIAStateAdapter")) {
            built$data_reference <- withDIAStateScope(manager, function() saveDIAOwnedValue(built$data_cln, "design-assigned"))
            built["data_cln"] <- list(NULL)
        }
        built
    } else {
        buildOmicsDesignSavePayload(designMatrix, character(0), session$data, session$column_mapping, NULL, configList,
            formulaString, idKey = design$id_mapping_key, unmarkedWithoutColumn = FALSE, suggestRoles = FALSE)
    }
    if (is.null(results)) omicsDesignRefuse("No samples have been assigned to groups in the design file.")
    if (is.character(results)) omicsDesignRefuse(results)
    # The owner's OD-2 (as the resume import and proteomics): a design file without a tech_reps column declares technical
    # replicates by a shared replicate number. The imported design's group order, for transcriptomics, is the file's.
    # KIT-359 (D11): the group order the folder records when it fits the file, else first appearance, and the sentence
    # telling the user which was used; and the supplied RUV control list the folder records (none: the bus's stays).
    folder <- dirname(designFile)
    groupOrder <- omicsDesignGroupOrder(results$design_matrix, readOmicsDesignGroupOrder(folder),
        used = !prot && is.function(design$group_levels))
    results$group_order <- groupOrder$levels
    results$imported <- TRUE
    results$group_order_note <- paste(c(groupOrder$note, omicsImportedSampleRoleNote(results$design_matrix, config$shell$omic_type)), collapse = " ")
    # K359-3: a folder that records no list carries the bus's, so the project folder written at commit matches the session.
    recordedList <- readOmicsDesignControlList(folder)
    results$ruv_control_list <- recordedList %||% shiny::isolate(workflowData$ruv_control_list) %||% character()
    if (!prot) {
        results <- omicsDesignImportedLevels(design, results, NULL, groupOrder$levels)
        results$design_file <- designFile  # R1-06: the provenance names the imported file
    }
    read <- if (prot) readProtDesignImportedContrasts else readOmicsDesignImportContrasts
    results$contrasts_tbl <- read(contrastFile, results$design_matrix$group)
    results$comparison_note <- attr(results$contrasts_tbl, "import_note")
    attr(results$contrasts_tbl, "import_note") <- NULL
    results
}

#' KIT-350 (R1-01). An imported design carries what the builder records on a save when the omic keeps the declared group
#' levels (transcriptomics): the groups in the order they first appear in the file, and no excluded runs. Without this the
#' object is refused ("at least two distinct declared groups are needed"). DRAFT rule for the owner: level order of an
#' imported design is first appearance; contrasts are explicit, so results do not depend on it, plots do.
#' KIT-354. A folder the builder saved after removing runs: the saved mapping still lists the removed runs, but the saved
#' tables no longer have their columns. Those runs are the excluded ones. A mapped sample column that is neither in the
#' design nor missing from the tables stays out of this set, so it is still refused as unknown.
#' @param design The omic's `config$design`.
#' @param results A builder-shaped result (`design_matrix`, ...).
#' @param columnMapping The saved column mapping of a reopened folder; NULL for a design file applied to session data.
#' @param recordedOrder The group order the folder records (KIT-359), or NULL.
#' @return `results`, with `group_levels` and `excluded_runs` set when the omic records them.
#' @noRd
omicsDesignImportedLevels <- function(design, results, columnMapping = NULL, recordedOrder = NULL) {
    if (isTRUE(design$record_excluded_runs) && is.function(design$group_levels)) {
        # KIT-359 (D11): the recorded order when the folder has one that fits the file, else first appearance.
        results$group_levels <- omicsDesignGroupOrder(results$design_matrix, recordedOrder)$levels
        tableColumns <- unique(unlist(lapply(results$data_cln, names), use.names = FALSE))
        removed <- setdiff(as.character(columnMapping$sample_columns), c(as.character(results$design_matrix$Run), tableColumns))
        results$excluded_runs <- if (is.null(results$data_cln)) character() else removed
    }
    results
}

#' The column mapping of an import without `column_mapping.json`, inferred as today from the first
#' assay: the first id candidate present (else the first column), the first annotation candidate
#' present (else NULL), the design's runs among the columns, no internal-standard pattern.
#' @noRd
inferOmicsDesignImportMapping <- function(assayList, designMatrix, config) {
    columns <- names(assayList[[1]])
    candidates <- config$design$design_import$id_candidates
    first <- function(values) {
        for (candidate in values) if (candidate %in% columns) return(candidate)
        NULL
    }
    idColumn <- first(candidates$id) %||% columns[1]
    annotationColumn <- first(candidates$annotation)
    sampleColumns <- intersect(designMatrix$Run, columns)
    logger::log_info(sprintf("Inferred column mapping: id=%s, annotation=%s, %d samples", idColumn,
        annotationColumn, length(sampleColumns)))
    stats::setNames(list(idColumn, annotationColumn, sampleColumns, NA_character_),
        c(config$design$id_mapping_key, "annotation_col", "sample_columns", "is_pattern"))
}

#' The comparisons an import's `contrast_strings.tab` holds, as bare expressions. Older versions of the app wrote
#' `name=expression` lines, some under a `contrasts` first line: the line is skipped, the expression is used and the
#' name dropped, so the app gives its own name as for every comparison. A file of bare expressions is returned as it is.
#' @param lines The file's lines.
#' @param groups The design's group names, or NULL; a named line must name only these.
#' @return A list: `lines` (the expressions) and `note` (what to tell the user, or NULL; DRAFT wording).
#' @noRd
omicsImportedContrastLines <- function(lines, groups = NULL) {
    lines <- lines[nzchar(trimws(lines))]
    header <- length(lines) > 0L && identical(trimws(lines[[1L]]), "contrasts")
    if (header) lines <- lines[-1L]
    named <- grepl("=", lines, fixed = TRUE)
    if (!header && !any(named)) return(list(lines = lines, note = NULL))
    names_given <- rep(NA_character_, length(lines))
    for (i in which(named)) {
        parts <- trimws(strsplit(paste0(lines[[i]], " "), "=", fixed = TRUE)[[1L]])
        terms <- if (length(parts) == 2L && all(nzchar(parts))) {
            tryCatch(all.vars(str2lang(parts[[2L]])), error = function(e) character())
        } else character()
        if (!length(terms) || !all(startsWith(terms, "group")) ||
            (!is.null(groups) && !all(sub("^group", "", terms) %in% as.character(groups)))) {
            omicsDesignRefuse(sprintf(paste("The comparisons were not imported and nothing was changed: the line '%s'",
                "in contrast_strings.tab cannot be read. Write only the comparison, such as groupKO-groupWT."),
                lines[[i]]))
        }
        names_given[[i]] <- parts[[1L]]
        # Spaces around the minus would give the table another name than the one the notice says.
        lines[[i]] <- gsub("\\s*-\\s*", "-", parts[[2L]])
    }
    key <- gsub("\\s+", "", lines)
    appName <- vapply(lines, omicsDesignFriendlyContrastName, character(1), USE.NAMES = FALSE)
    two <- "^group([^-+*/()=]+)-group([^-+*/()=]+)$"
    renamed <- which(!is.na(names_given) & names_given != appName)
    notes <- vapply(renamed, function(i) {
        sides <- regmatches(key[[i]], regexec(two, key[[i]]))[[1L]][-1L]
        sprintf("The file names this comparison '%s'. The app calls it '%s'%s.", names_given[[i]], appName[[i]],
            if (length(sides) == 2L) sprintf(" (%s compared with %s)", sides[[1L]], sides[[2L]]) else "")
    }, character(1))
    repeated <- unique(key[duplicated(key)])
    if (length(repeated)) {
        notes <- c(notes, sprintf("The file gives %s more than once; it is listed once.", paste(repeated, collapse = ", ")))
    }
    list(lines = lines[!duplicated(key)], note = if (length(notes)) paste(unique(notes), collapse = " "))
}

#' The contrasts of an import's `contrast_strings.tab` (today's import rule): the friendly name
#' strips the `group` prefixes and writes `-` as `_vs_` (P-09 keeps it apart from the builder's).
#' @noRd
readOmicsDesignImportContrasts <- function(path, groups = NULL) {
    if (!file.exists(path)) {
        logger::log_info("No contrast_strings.tab found.")
        return(NULL)
    }
    read <- omicsImportedContrastLines(readLines(path), groups)
    contrastStrings <- read$lines
    if (length(contrastStrings) == 0) return(NULL)
    cleanStrings <- gsub("-group", "-", gsub("^group", "", contrastStrings))
    # KIT-118 (P-09): a dot in a group name is `_`, as the builder writes it.
    friendlyNames <- gsub(".", "_", gsub("-", "_vs_", cleanStrings), fixed = TRUE)
    structure(data.frame(contrasts = contrastStrings, friendly_names = friendlyNames,
        full_format = paste0(friendlyNames, "=", contrastStrings), stringsAsFactors = FALSE), import_note = read$note)
}

#' One table of an exported design (vroom, as today's imports), without vroom's live parser pointer
#' (the `problems` attribute): the session owner refuses to hold a process pointer (KIT-075), which
#' made today's imports fail with "payload contains a nonportable resource" (KIT-103 W2 finding).
#' The values are vroom's; the column types are vroom's guess, except `Run`, which is always read as text (VAL-1184 D1).
#' @noRd
readOmicsDesignTable <- function(path, labels = FALSE) {
    # VAL-1184 D1: the run names ("Run", where the table has that column) are labels, never numbers. With `labels` (a
    # design file) the batch, group and factor columns are read as text too (`omicsDesignColTypes()`).
    types <- if (labels) omicsDesignColTypes() else
        vroom::cols(Run = vroom::col_character(), .default = vroom::col_guess())
    table <- suppressWarnings(
        # altrep = FALSE: Save writes over this file, and a lazy read would then read the new bytes.
        vroom::vroom(path, col_types = types, show_col_types = FALSE, altrep = FALSE),
        classes = "vroom_mismatched_column_name"
    )
    # KIT-410: a saved column that is NA in the rows first sampled is read again, so its later values are kept.
    table <- recoverSparseNumericColumns(table, path, what = "Column")
    table <- omicsTemporalColumnsAsText(table, path)
    attr(table, "problems") <- NULL
    table
}

#' C10. Read an exported design directory, as today's lipid and metab imports: the configuration
#' (the directory's `config.ini`, else the source directory's, else empty), the design, the assays
#' the manifest names, the column mapping (`column_mapping.json`, else inferred with the omic's id
#' key and candidates) and the contrasts. Reads only; nothing is written.
#' @param importPath The exported design directory.
#' @param config The omic's GUI configuration.
#' @param sourceDir The source directory (its `config.ini` is the fallback).
#' @return A list: `config_list`, `design_matrix` (in file order), `assay_names`, `assay_list`,
#'   `column_mapping`, `contrasts_tbl`, `design_file`, and (KIT-359) `ruv_control_list` and `group_order` as the
#'   folder records them (NULL when it records none). A missing or empty input signals
#'   `omics_design_import_failed` with today's message.
#' @noRd
readOmicsDesignImport <- function(importPath, config, sourceDir = NULL) {
    files <- omicsDesignImportFiles(importPath)
    fail <- function(message) rlang::abort(message, class = "omics_design_import_failed")
    configList <- if (file.exists(files$config)) {
        logger::log_info("Loading config.ini from import directory.")
        readOmicsDesignFile(files$config, readConfigFile(file = files$config))
    } else if (file.exists(file.path(sourceDir, "config.ini"))) {
        logger::log_info("Loaded config.ini from source_dir.")
        readConfigFile(file = file.path(sourceDir, "config.ini"))
    } else {
        logger::log_warn("No config.ini found. Using empty config.")
        list()
    }
    designMatrix <- readOmicsDesignFile(files$design,
        readOmicsDesignTable(files$design, labels = !identical(config$shell$omic_type, "transcriptomics")))
    assayNames <- readOmicsDesignFile(files$manifest, readLines(files$manifest))
    assayNames <- assayNames[nzchar(assayNames)]
    if (length(assayNames) == 0) fail("assay_manifest.txt is empty. No assays to load.")
    assayList <- list()
    for (assayName in assayNames) {
        assayFile <- file.path(importPath, paste0("data_cln_", assayName, ".tab"))
        if (!file.exists(assayFile)) fail(sprintf("Assay data file not found: %s", assayFile))
        assayList[[assayName]] <- readOmicsDesignFile(assayFile, readOmicsDesignTable(assayFile))
    }
    mappingNote <- NULL
    columnMapping <- if (file.exists(files$column_mapping)) {
        # A column the import did not name is written `{}` (or `null`), which reads back as an empty list: no value.
        saved <- Filter(function(value) length(value) > 0L, readOmicsDesignFile(files$column_mapping,
            jsonlite::read_json(files$column_mapping, simplifyVector = TRUE)))
        if (is.null(saved[[config$design$id_mapping_key]])) {
            fail(paste("The column_mapping.json in this folder does not name the ID column, so its saved data cannot",
                "be read. Import your data files again on Setup & Import, or choose another folder."))
        }
        saved
    } else {
        logger::log_warn("column_mapping.json not found. Inferring from data structure.")
        inferred <- inferOmicsDesignImportMapping(assayList, designMatrix, config)
        mappingNote <- checkInferredOmicsDesignMapping(inferred, assayList, config$design$id_mapping_key)
        inferred
    }
    # The saved tables hold identifiers as written; reading them must not turn them into numbers again.
    for (assayName in assayNames) {
        assayList[[assayName]] <- omicsImportIdsAsWritten(assayList[[assayName]],
            file.path(importPath, paste0("data_cln_", assayName, ".tab")),
            c(columnMapping[[config$import$id_mapping_key]], columnMapping$annotation_col))
    }
    # A folder's tables already carry the names its design was saved with: a rename record in it is not applied again.
    folder <- omicsDesignFolderMapping(columnMapping, importPath,
        c(unlist(lapply(assayList, names), use.names = FALSE), unlist(columnMapping$sample_columns, use.names = FALSE)))
    columnMapping <- folder$mapping
    record <- folder$record
    imported <- list(design_renames = record, config_list = configList, design_matrix = designMatrix, assay_names = assayNames,
        assay_list = assayList, column_mapping = columnMapping,
        contrasts_tbl = readOmicsDesignFile(files$contrasts,
            readOmicsDesignImportContrasts(files$contrasts, designMatrix$group)),
        design_file = files$design, ruv_control_list = readOmicsDesignControlList(importPath),
        group_order = readOmicsDesignGroupOrder(importPath))
    imported$mapping_note <- mappingNote
    imported$comparison_note <- attr(imported$contrasts_tbl, "import_note")
    attr(imported$contrasts_tbl, "import_note") <- NULL
    imported
}

#' C10. Commit an imported design, as today's imports: the omic's preflight when
#' `design_import$preflight` (lipid, and metab since P-11; with `design_import$preflight_contrasts`,
#' lipid, its normalised contrasts replace the file's), the bus
#' (configuration, mapping, design, contrasts, owner binding at import, the tables as `data_tbl`
#' and `data_cln`, the design's `tech_rep_group`), the object, the owner binding at design, the
#' provenance (with the imported design file when `design_import$record_design_file`, lipid; else
#' the owner's source directory, metab), the saved state and the QC baseline
#' (`design_import$qc_baseline`; a failure is a warning). The QC trigger, the tab status and the
#' notifications stay in the GUI.
#' @param imported What `readOmicsDesignImport()` returned.
#' @param sourceDir The source directory (`experiment_paths$source_dir`).
#' @return The object, the counts for the success text (`n_assays`, `n_samples`) and the sentence naming the group order
#'   used (`group_order_note`, KIT-359). A failed
#'   preflight is `omics_design_refused` ("Invalid <omic> design import: ..."), before the bus.
#' @noRd
commitOmicsDesignImport <- function(workflowData, imported, sourceDir, config) {
    design <- config$design
    importConfig <- design$design_import
    route <- config$shell$routes[[1L]]
    contrasts <- imported$contrasts_tbl
    # VAL-1253: the blank and empty samples a file's sample_role column names leave the design and the tables, before
    # the checks, so that their rows need no group or replicate number.
    settled <- settleOmicsSampleRoles(imported$design_matrix, declare = FALSE)
    if (length(settled$removed)) {
        imported$design_matrix <- settled$design
        imported$assay_list <- lapply(imported$assay_list, function(table)
            table[, !names(table) %in% names(settled$removed), drop = FALSE])
    }
    imported$config_list <- recordOmicsRemovedSamples(imported$config_list, settled$removed,
        kept = imported$design_matrix$Run)
    # A comparison against a group that has no ordinary sample is left out before the check, which would not know a
    # group made of blank samples only.
    contrasts <- omicsOfferedContrasts(contrasts, imported$design_matrix, settled$left_out)
    if (isTRUE(importConfig$preflight)) {
        # KIT-354: the runs the builder removed before it saved are not unknown count columns.
        saved <- omicsDesignImportedLevels(design, list(design_matrix = imported$design_matrix,
            data_cln = imported$assay_list), imported$column_mapping, imported$group_order)
        preflight <- design$validate(list(design_matrix = imported$design_matrix, data_cln = imported$assay_list,
            contrasts_tbl = contrasts, config_list = imported$config_list, excluded_runs = saved$excluded_runs),
            imported$column_mapping)
        if (!isTRUE(preflight$valid)) {
            omicsDesignRefuse(sprintf("Invalid %s design import: %s", design$label_lower,
                paste(preflight$errors, collapse = "; ")))
        }
        normalised <- preflight$contrast_validation$contrasts_tbl
        if (isTRUE(importConfig$preflight_contrasts) && !is.null(normalised) && nrow(normalised) > 0L) contrasts <- normalised
    }
    # KIT-222 (owner's OD-2): a design file carrying technical-replicate marks is refused when a replicate number is
    # shared by an unmarked run or a key holds runs of two marking actions, before the bus.
    keyed <- as.data.frame(imported$design_matrix)
    if (all(c("group", "replicates") %in% names(keyed))) {
        keyed <- keyed[!is.na(keyed$group) & keyed$group != "", , drop = FALSE]
        keyed$tech_rep_group <- paste(keyed$group, keyed$replicates, sep = "_")
        refusal <- omicsDesignSaveRefusal(keyed, unmarkedWithoutColumn = FALSE)
        if (!is.null(refusal)) omicsDesignRefuse(sprintf("Invalid %s design import: %s", design$label_lower, refusal))
    }
    # The object is built before the bus is written: a folder that cannot be read whole leaves the page as it was.
    absent <- setdiff(c("group", "replicates"), names(imported$design_matrix))
    if (length(absent)) omicsDesignRefuse(sprintf(paste("Invalid %s design import: the design file has no column",
        "named %s. Add it, or save the design again in MultiScholaR and import that folder."), design$label_lower,
        paste(absent, collapse = " or ")))
    designMatrix <- imported$design_matrix |>
        dplyr::mutate(tech_rep_group = paste(group, replicates, sep = "_"))
    object <- buildImportedOmicsDesignObject(function() design$build_object(omicsDesignImportedLevels(design,
        list(data_cln = imported$assay_list, design_matrix = designMatrix, config_list = imported$config_list),
        imported$column_mapping, imported$group_order), imported$column_mapping), design$label_lower)
    # A failure before the session holds the design puts the bus back, as a Save's does.
    kept <- keepOmicsDesignSave(workflowData, NULL)
    earlierTables <- shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$data_tbl))
    held <- FALSE
    on.exit(if (!held) {
        kept$restore()
        workflowData$data_tbl <- earlierTables
    }, add = TRUE)
    workflowData$config_list <- imported$config_list
    workflowData$column_mapping <- imported$column_mapping
    contrasts <- omicsOfferedContrasts(contrasts, imported$design_matrix, settled$left_out)
    workflowData$design_renames <- imported$design_renames %||% omicsDesignRenameRecord(imported$column_mapping)
    workflowData$design_matrix <- imported$design_matrix
    workflowData$contrasts_tbl <- contrasts
    # A loaded session's control list goes before the folder's own is set.
    dropSessionControlList(workflowData)
    # KIT-359: the supplied RUV control list the folder records (a folder that records none leaves the bus's).
    if (!is.null(imported$ruv_control_list)) workflowData$ruv_control_list <- imported$ruv_control_list
    # KIT-075: the owner is bound before the tables are held by reference.
    bindWorkflowOmicsOwnerAtImport(workflowData, route, workflowData$data_format)
    setWorkflowOmicsBusTables(workflowData, "data_tbl", imported$assay_list)
    setWorkflowOmicsBusTables(workflowData, "data_cln", imported$assay_list)
    workflowData$design_matrix <- designMatrix
    # KIT-070: the session owner is bound to the omic's route here.
    bindWorkflowOwnerTypeAtDesign(workflowData, route, workflowData$data_format)
    manager <- workflowData$state_manager
    # the imported file is this design's input; the project's copy of it is recorded once it is written
    projectDir <- if (isTRUE(importConfig$record_design_file)) sourceDir else manager$.context$experiment_paths$source_dir
    design$record_provenance(manager, object, source_dir = projectDir, design_file = imported$design_file)
    manager$saveState(state_name = design$state_name, s4_data_object = object,
        config_object = workflowData$config_list, description = importConfig$state_description)
    held <- TRUE
    dropOmicsPendingImport(workflowData)
    written <- writeOmicsImportedDesign(workflowData, imported, sourceDir, config, workflowData$design_matrix)
    behind <- omicsDesignFilesAreBehind(manager)
    projectFile <- if (length(projectDir) == 1L) file.path(projectDir, "design_matrix.tab")
    if (isTRUE(written) && !isTRUE(importConfig$record_design_file) && length(projectFile) && file.exists(projectFile)) {
        recordWorkflowInputs(manager, c(design_file = projectFile))
    }
    replaceOmicsDesignFormula(workflowData)
    tryCatch({
        importConfig$qc_baseline(theObject = object, step_name = "1_Raw_Data", omics_type = design$label_lower,
            return_grid = FALSE, overwrite = TRUE)
        logger::log_info("Initialized QC progress tracking with raw data baseline")
    }, error = function(e) {
        logger::log_warn(paste("Could not initialize QC progress:", e$message))
    })
    logger::log_info(sprintf("Design import complete: '%s'", design$state_name))
    invisible(list(object = object, files_behind = behind, n_assays = length(imported$assay_list),
        n_samples = nrow(imported$design_matrix),
        group_order_note = paste(c(omicsDesignGroupOrder(imported$design_matrix, imported$group_order,
            used = is.function(design$group_levels))$note, omicsImportedSampleRoleNote(imported$design_matrix, config$shell$omic_type),
            if (length(settled$removed)) paste(omicsSampleRoleText(settled$removed, saved = TRUE,
                omic = config$shell$omic_type), collapse = " ")),
            collapse = " ")))
}

# ------------------------------------------------------------------------------------------------
# KIT-247 (VAL-239, the owner's OD-1 (D)): a design saved again over later steps.
# ------------------------------------------------------------------------------------------------

#' KIT-247. A design table in a canonical form, so that two saves of one design compare equal: every column as text,
#' the columns in name order, the rows in run order, and `tech_rep_group` recomputed from `group` and `replicates` as
#' the save computes it (`buildProtDesignStateCheckpoint`, `commitOmicsDesignImport`). Every column is kept: RUV's
#' grouping, the correlation filter and the DA formula can use any of them (factors, batch).
#' @param design A design table, or NULL.
#' @return A data frame, or NULL.
#' @noRd
omicsDesignCanonicalTable <- function(design) {
    if (is.null(design)) return(NULL)
    design <- as.data.frame(design, stringsAsFactors = FALSE)
    if (all(c("group", "replicates") %in% names(design))) {
        design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
    }
    design[] <- lapply(design, omicsDesignCanonicalText)
    design <- design[, sort(names(design)), drop = FALSE]
    key <- if ("Run" %in% names(design)) "Run" else names(design)[[1L]]
    design <- design[order(design[[key]]), , drop = FALSE]
    rownames(design) <- NULL
    design
}

#' KIT-247. A column as text, an empty or blank value read as missing (a design file read back gives NA where the saved
#' design held ""). Kept from the VAL-288 commit at the withdrawal (VAL-331): without it an unchanged proteomics re-import
#' is judged changed (R1''' and R1'''b, F288b).
#' @noRd
omicsDesignCanonicalText <- function(column) {
    column <- as.character(column)
    column[!is.na(column) & !nzchar(trimws(column))] <- NA_character_
    column
}

#' KIT-247. Whether two of a design save's data inputs (a table, a list of tables, or saved references to them) hold
#' the same tables: the same saved entity, or the same content once read.
#' @noRd
omicsDesignSameData <- function(a, b, manager) {
    if (is.null(a) || is.null(b)) return(is.null(a) && is.null(b))
    if (isSavedWorkflowReference(a) && isSavedWorkflowReference(b) && identical(a$entity_id, b$entity_id)) return(TRUE)
    canonical <- function(value) {
        value <- resolveWorkflowOwnedValue(value, manager)
        tables <- if (is.data.frame(value)) list(value) else value
        lapply(tables, function(table) {
            if (!is.data.frame(table)) return(table)
            table <- as.data.frame(table, stringsAsFactors = FALSE)
            # As text: a table read back from an exported file and the saved one agree when their values do.
            table[] <- lapply(table, omicsDesignCanonicalText)
            rownames(table) <- NULL
            table
        })
    }
    identical(digest::digest(canonical(a), algo = "sha256"), digest::digest(canonical(b), algo = "sha256"))
}

#' KIT-312 (section C). The supplied RUV control list of the design tab as the bus keeps it: the distinct identifiers in
#' entry order (one per line when given as text), or NULL when there are none (absent = empty).
#' @param value Text, a character vector or NULL.
#' @return A character vector, or NULL.
#' @noRd
omicsDesignControlIds <- function(value) {
    ids <- omicNormParseControlList(value)
    if (length(ids)) ids
}

#' KIT-312 (section C). The control list in the form two saves are compared in: sorted, distinct, absent = empty.
#' @noRd
omicsDesignCanonicalControlList <- function(value) sort(unique(omicsDesignControlIds(value) %||% character()))

#' KIT-247 (OD-1 (D); Re-check 1 R1-02, the coordinator's ruling): a pure comparison, made by the GUI frames before the
#' bus is hydrated, of a design save's result with the design the session holds. The state's side is read from the bus
#' as the last design commit left it (its design table and data input): the transcriptomics design state holds its
#' technical replicates summed into units (`trxDesignObject`), so its stored design is not comparable run by run.
#' @param manager The session owner.
#' @param results The save's result: `design_matrix` and `data` (the table, list or reference the commit reads).
#' @param stateName The omic's design state.
#' @param current The bus before hydration: `design_matrix` and `data`.
#' @return `"first"` (no design state in the active history: the first save, or no session owner), `"unchanged"` (the
#'   whole design table and the data equal: only the comparisons or the formula may differ) or `"changed"`.
#' @noRd
compareOmicsDesignResult <- function(manager, results, stateName, current) {
    if (!inherits(manager, "DIAStateAdapter") || !isTRUE(stateName %in% diaStateHistory(manager))) return("first")
    # A re-save is a design saved over an earlier saved design: with none on the bus there is nothing to compare
    # (correction pass after R2 45612382879; coordinator's ruling).
    if (is.null(current$design_matrix)) return("first")
    if (!identical(omicsDesignCanonicalTable(results$design_matrix), omicsDesignCanonicalTable(current$design_matrix))) {
        return("changed")
    }
    if (!isTRUE(omicsDesignSameData(results$data, current$data, manager))) return("changed")
    # KIT-312 (section C): the supplied RUV control list is part of the design (absent = empty; a save that carries no
    # list field, an import, leaves the bus's list as it is).
    if ("ruv_control_list" %in% names(results) && !identical(omicsDesignCanonicalControlList(results$ruv_control_list),
        omicsDesignCanonicalControlList(current$ruv_control_list))) return("changed")
    "unchanged"
}

#' KIT-247 (VAL-277, AUDIT-KIT-247-impl I02): the design and data the last SUCCESSFUL design commit left, recorded on
#' the session owner, so that a save that failed after replacing the bus cannot make the next save of the same design
#' look unchanged.
#' @noRd
rememberOmicsDesignCommit <- function(manager, design, data, config = NULL, controlList = NULL) {
    clearOmicsDesignDataPending()
    clearOmicsDesignRefusal()
    # KIT-277 (C03): the record also holds the saved formula, so that a later save of the same design is compared with it.
    # KIT-312 (section C): and the supplied RUV control list.
    if (inherits(manager, "DIAStateAdapter")) {
        manager$.context$kit247_design_compared <- list(design_matrix = design, data = data, ruv_control_list = controlList,
            formula = if (!is.null(config)) resolveOmicsDesignFormula(config))
    }
    invisible(NULL)
}

#' KIT-277 (C03). After a limited Save: the remembered record keeps its design and data and takes the saved formula.
#' @noRd
rememberOmicsDesignFormula <- function(manager, formulaString) {
    if (inherits(manager, "DIAStateAdapter")) {
        remembered <- manager$.context$kit247_design_compared
        if (!is.null(remembered)) {
            remembered$formula <- formulaString
            manager$.context$kit247_design_compared <- remembered
        }
    }
    invisible(NULL)
}

#' The model formula a design folder's `config.ini` records, or NULL (no folder, file or formula).
#' @noRd
readOmicsDesignFolderFormula <- function(folder) {
    path <- if (length(folder) == 1L) file.path(folder, "config.ini")
    if (is.null(path) || !file.exists(path)) return(NULL)
    formula <- tryCatch(ini::read.ini(path)$deAnalysisParameters$formula_string, error = function(error) {
        logger::log_warn(sprintf("The formula in %s could not be read: %s", path, conditionMessage(error)))
        NULL
    })
    if (omicsDesignScalarString(formula)) trimws(formula)
}

#' A configuration with `formula` as its model formula; unchanged when `formula` is NULL.
#' @noRd
setOmicsDesignFormula <- function(configList, formula) {
    if (!is.null(formula)) configList[["deAnalysisParameters"]][["formula_string"]] <- formula
    configList
}

#' Replace a text file with `lines`, or leave it as it is: they are written beside it, read back, and renamed over it,
#' so that a full disk cannot leave a cut file. An error when the file was not replaced.
#' @noRd
replaceOmicsTextFile <- function(path, lines) {
    if (file.exists(path) && file.access(path, 2L) != 0L) stop("the file is read-only")
    # A name shorter than config.ini, so that a path at Windows' limit still takes it.
    beside <- file.path(dirname(path), "cfg.tmp")
    on.exit(unlink(path.expand(beside), expand = FALSE))
    writeLines(lines, beside)
    if (!identical(readLines(beside, warn = FALSE), lines) || !omicsDesignFileComplete(beside)) stop("the file was cut short")
    if (file.exists(path)) Sys.chmod(beside, file.mode(path), use_umask = FALSE)
    if (!suppressWarnings(file.rename(beside, path))) stop("the file could not be replaced")
    invisible(NULL)
}

#' Write the configuration's model formula into the project's `config.ini`: only the formula line changes. With
#' `create` (a design import: a new project may have no file yet) a missing file is written from the configuration.
#' A failed write is a warning.
#' @noRd
writeOmicsDaFormulaIni <- function(sourceDir, configList, create = FALSE) {
    formula <- configList[["deAnalysisParameters"]][["formula_string"]]
    if (!omicsDesignScalarString(formula) || length(sourceDir) != 1L || !dir.exists(sourceDir)) return(invisible(FALSE))
    path <- file.path(sourceDir, "config.ini")
    if (!file.exists(path) && !create) return(invisible(FALSE))
    tryCatch({
        if (!file.exists(path)) {
            written <- tempfile("config-")
            ini::write.ini(configList, written)
            replaceOmicsTextFile(path, stampOmicsDaFormulaLines(readLines(written, warn = FALSE)))
            unlink(path.expand(written), expand = FALSE)
        } else if (!identical(readOmicsDesignFolderFormula(sourceDir), trimws(formula))) {
            lines <- readLines(path, warn = FALSE)
            entry <- paste("formula_string =", formula)
            at <- grep("^\\s*formula_string\\s*=", lines)
            section <- grep("^\\s*\\[deAnalysisParameters\\]", lines)
            lines <- if (length(at)) replace(lines, at, entry) else if (length(section))
                append(lines, entry, after = section[[1L]]) else c(lines, "[deAnalysisParameters]", entry)
            replaceOmicsTextFile(path, stampOmicsDaFormulaLines(lines))
        } else {
            stampOmicsDaFormulaTime(path)
        }
        invisible(TRUE)
    }, error = function(error) {
        logger::log_warn(paste("Could not record the model formula in config.ini:", conditionMessage(error)))
        # With `create` the caller is a Save or an import, which says its own.
        if (!create && !is.null(shiny::getDefaultReactiveDomain())) {
            shiny::showNotification(paste("The model formula could not be written to config.ini in the project folder, so",
                "the earlier config.ini is unchanged. Check that the disk is not full, the folder is not read-only and the",
                "file is not open in another program, then run the analysis again."), type = "warning", duration = NULL)
        }
        invisible(FALSE)
    })
}

#' After a differential analysis ran: the formula fitted becomes the configuration's and the project's `config.ini`'s,
#' so that an edit made on the analysis page is what every record file names, what the Design page shows and what a
#' reopened folder or session takes.
#' @param workflowData The bus.
#' @param sourceDir The source directory, or NULL.
#' @param formula The formula fitted.
#' @noRd
recordFittedDaFormula <- function(workflowData, sourceDir, formula) {
    if (!omicsDesignScalarString(formula)) return(invisible(NULL))
    configList <- setOmicsDesignFormula(shiny::isolate(workflowData$config_list), formula)
    workflowData$config_list <- configList
    # Nothing is written when the file already holds this formula and when it was saved: a saved session opens only
    # beside the same file. A file of an earlier version records no time; it gets one here (a saved session still opens
    # beside it, `diaNativeFormulaOnlyChange`), or a later load would take the older formula the session holds.
    if (!identical(readOmicsDesignFolderFormula(sourceDir), trimws(formula)) ||
            is.null(readOmicsDaFormulaTime(sourceDir))) writeOmicsDaFormulaIni(sourceDir, configList)
    rememberOmicsDesignFormula(shiny::isolate(workflowData$state_manager), formula)
    invisible(NULL)
}

#' Record in `config.ini` when its model formula was saved, as a comment line (the ini readers skip it). The time is
#' kept in the file's content because a file's own date changes when a project is copied, unzipped or synchronised.
#' A failed write is a warning.
#' @noRd
stampOmicsDaFormulaTime <- function(path, time = Sys.time()) {
    tryCatch({
        lines <- readLines(path, warn = FALSE)
        stamped <- stampOmicsDaFormulaLines(lines, time)
        if (!identical(stamped, lines)) replaceOmicsTextFile(path, stamped)
    }, error = function(error) logger::log_warn(paste("Could not record when the model formula was saved:",
        conditionMessage(error))))
    invisible(path)
}

#' config.ini's lines with the time the formula was saved under the formula line; unchanged without one. Written with the
#' formula in one replacement of the file.
#' @noRd
stampOmicsDaFormulaLines <- function(lines, time = Sys.time()) {
    kept <- grep("^; formula saved:", lines, value = TRUE, invert = TRUE)
    at <- grep("^\\s*formula_string\\s*=", kept)
    if (!length(at)) return(lines)
    append(kept, paste("; formula saved:", format(time, "%Y-%m-%dT%H:%M:%OS3%z")), after = at[[1L]])
}

#' When the formula of a project's `config.ini` was saved, or NULL when the file records none.
#' @noRd
readOmicsDaFormulaTime <- function(sourceDir) {
    path <- if (length(sourceDir) == 1L) file.path(sourceDir, "config.ini")
    if (is.null(path) || !file.exists(path)) return(NULL)
    line <- grep("^; formula saved:", readLines(path, warn = FALSE), value = TRUE)
    if (!length(line)) return(NULL)
    time <- as.POSIXct(trimws(sub("^; formula saved:", "", line[[1L]])), format = "%Y-%m-%dT%H:%M:%OS%z")
    if (is.na(time)) NULL else time
}

#' The formula of a reopened session. The session file and the project's `config.ini` each hold one. When they are the
#' same, or only one holds a formula, that is it; when they differ, the one recorded as saved later (the session's
#' `export_timestamp`, the file's "formula saved" line); when nothing recorded decides, neither: the user chooses.
#' @param saved The session file's formula, or NULL.
#' @param savedTime The session file's `export_timestamp`, or NULL.
#' @param sourceDir The project's source directory, or NULL.
#' @return `list(formula, choice)`: the formula, or NULL with `choice = list(session =, project =)`.
#' @noRd
reopenedDaFormula <- function(saved, savedTime, sourceDir) {
    taken <- function(formula) list(formula = formula, choice = NULL)
    recorded <- readOmicsDesignFolderFormula(sourceDir)
    if (is.null(recorded)) return(taken(saved))
    if (!omicsDesignScalarString(saved)) return(taken(recorded))
    if (identical(gsub("\\s", "", recorded), gsub("\\s", "", saved))) return(taken(saved))
    recordedTime <- readOmicsDaFormulaTime(sourceDir)
    if (inherits(savedTime, "POSIXt") && length(savedTime) == 1L && !is.na(savedTime) && !is.null(recordedTime)) {
        return(taken(if (recordedTime > savedTime) recorded else saved))
    }
    list(formula = NULL, choice = list(session = saved, project = recorded))
}

#' The formula of a reopened proteomics session: the one last analysed or last saved, whichever is later. A project file
#' rewritten from the Summary tab could hold the first export's configuration under a new time, so the formula the data
#' itself records (`daAnalysisUI`, set by a run and by a formula-only design save) decides where the other records show
#' it is the later one: `config.ini` agrees with it; or the file was rewritten from the Summary tab (`da_ui_params`); or
#' `config.ini` records no save time (a project of an earlier version, which did not record a run there).
#' @param session_data The session file's values.
#' @param args The arguments of the session's data (`object@args`, or the saved state's metadata).
#' @param sourceDir The project's source directory, or NULL.
#' @return `list(formula, choice, session)`: as `reopenedDaFormula()`, and the session file's own formula.
#' @noRd
reopenedProtDaFormula <- function(session_data, args, sourceDir) {
    ran <- args$daAnalysisUI$formula_string
    object <- ran %||% args$deAnalysisParameters$formula_string
    held <- session_data$config_list$deAnalysisParameters$formula_string
    recorded <- readOmicsDesignFolderFormula(sourceDir)
    same <- function(a, b) omicsDesignScalarString(a) && omicsDesignScalarString(b) &&
        identical(gsub("\\s", "", a), gsub("\\s", "", b))
    taken <- function(formula) list(formula = formula, choice = NULL, session = formula)
    if (same(object, recorded)) return(taken(object))
    stamped <- !is.null(readOmicsDaFormulaTime(sourceDir))
    preferRan <- !is.null(ran) && (!is.null(session_data$da_ui_params) ||
        (!stamped && (is.null(recorded) || same(recorded, held))))
    if (preferRan && !stamped && same(recorded, held)) return(taken(ran))
    saved <- if (preferRan) ran else held %||% object
    if (is.null(saved) && is.null(recorded)) return(list(formula = NULL, choice = NULL, session = NULL))
    c(reopenedDaFormula(saved, session_data$export_timestamp, sourceDir), list(session = saved))
}

#' The sentence that says where a loaded session's formula came from, when another record holds a different one; NULL
#' when they agree. "Saved later" is said only where both times are recorded. DRAFT wording.
#' @param formula The formula taken. @param session The session file's. @param object The one the session's data holds.
#' @param sourceDir The project's source directory. @param savedTime The session's `export_timestamp`.
#' @noRd
omicsDaFormulaRestoreNote <- function(formula, session, object, sourceDir, savedTime) {
    same <- function(a, b) omicsDesignScalarString(a) && omicsDesignScalarString(b) &&
        identical(gsub("\\s", "", a), gsub("\\s", "", b))
    recorded <- readOmicsDesignFolderFormula(sourceDir)
    project <- omicsDesignScalarString(recorded) && !same(recorded, formula)
    data <- omicsDesignScalarString(object) && !same(object, formula)
    if (!project && !data) return(NULL)
    recordedTime <- readOmicsDaFormulaTime(sourceDir)
    later <- !is.null(recordedTime) && inherits(savedTime, "POSIXt") && length(savedTime) == 1L && !is.na(savedTime) &&
        recordedTime > savedTime
    from <- if (same(formula, session)) "the saved session" else if (same(formula, recorded))
        paste0("the project's config.ini", if (later) ", saved later than the session") else "the saved session"
    others <- c(if (project) sprintf("the project's config.ini holds %s", recorded),
        if (data && !(project && same(object, recorded))) sprintf("the session's data also holds %s", object))
    sprintf("Model formula restored from %s: %s (%s, which is not used).", from, formula,
        paste(others, collapse = " and "))
}

#' Ask which of two model formulas to use: the dialog stays until one is chosen.
#' @param input,session The module's.
#' @param choice `list(session =, project =)`.
#' @param apply Called with the chosen formula.
#' @noRd
askOmicsDaFormula <- function(input, session, choice, apply) {
    for (observer in session$userData$daFormulaChoice[[session$ns("")]]) observer$destroy()
    pick <- function(id, formula) shiny::observeEvent(input[[id]], {
        shiny::removeModal()
        apply(formula)
    }, ignoreInit = TRUE, once = TRUE)
    session$userData$daFormulaChoice[[session$ns("")]] <- list(pick("formula_from_session", choice$session),
        pick("formula_from_project", choice$project))
    shiny::showModal(shiny::modalDialog(title = "Which model formula?",
        shiny::p(paste("The saved session and the project's configuration file (config.ini) hold different model",
            "formulas, and the files do not record which was saved later. Choose the one to use; you can still edit",
            "it before you run the analysis.")),
        shiny::p(shiny::strong("Saved session: "), shiny::code(choice$session)),
        shiny::p(shiny::strong("Project configuration: "), shiny::code(choice$project)),
        footer = shiny::tagList(
            shiny::actionButton(session$ns("formula_from_session"), "Use the session's formula"),
            shiny::actionButton(session$ns("formula_from_project"), "Use the project's formula")),
        easyClose = FALSE))
}

#' KIT-277. The model formula a design save would change: the saved configuration's formula against the remembered
#' record's (else the bus's), spaces removed.
#' @param manager,workflowData The session owner and the bus, before the save hydrates the bus.
#' @param config The save's configuration.
#' @return `c(from =, to =)`, or NULL when the formula is the same.
#' @noRd
omicsDesignFormulaChange <- function(manager, workflowData, config) {
    from <- omicsDesignCompared(manager, workflowData)$formula %||% resolveOmicsDesignFormula(workflowData$config_list)
    to <- resolveOmicsDesignFormula(config)
    if (identical(gsub("[[:space:]]", "", from), gsub("[[:space:]]", "", to))) return(NULL)
    c(from = from, to = to)
}

#' KIT-247 (VAL-277). What a design save is compared with: the last successful commit's record, else the bus (a session
#' opened from a file, before any commit in it).
#' @noRd
omicsDesignCompared <- function(manager, workflowData) {
    remembered <- if (inherits(manager, "DIAStateAdapter")) manager$.context$kit247_design_compared
    if (!is.null(remembered)) return(remembered)
    list(design_matrix = workflowData$design_matrix, data = workflowData$data_cln, ruv_control_list = workflowData$ruv_control_list)
}

#' KIT-247. The states of the active history after the design state.
#' @noRd
omicsDesignLaterStates <- function(manager, stateName) {
    if (!inherits(manager, "DIAStateAdapter")) return(character())
    history <- diaStateHistory(manager)
    at <- match(stateName, history)
    if (is.na(at)) character() else history[-seq_len(at)]
}

#' KIT-247 (OD-1 (D)). After a changed design was committed: the active history is cut at the design state, as a
#' Quality Control Revert to the design would (`selectWorkflowStateReference`; no state record is deleted).
#' @return TRUE when states were set aside.
#' @noRd
cutOmicsDesignHistory <- function(manager, stateName) {
    if (!length(omicsDesignLaterStates(manager, stateName))) return(FALSE)
    selectWorkflowStateReference(manager, stateName)
    TRUE
}

#' KIT-247 (OD-4 (a), VAL-239): the omic's earlier integration input: its folder (`removeIntegrationInput`, as a
#' refused Summary Save removes it, VAL-148) and the top-level file the Summary's Save writes beside it
#' (`<omic>_<label>_final_s4.RDS`; transcriptomics `transcriptomics_normalized_data.tsv`).
#' @param integrationDir The project's integration directory.
#'   Without the folder's manifest such a top-level file (version 0.4.1.2 wrote a finished table and none) is never
#'   deleted: it is set aside as `earlier_<name>` (`workflowSummarySetOlderAside`), for every route that removes.
#' @param omicType The omic.
#' @return The removed paths, invisibly; the new paths of files set aside as the attribute `set_aside`.
#' @noRd
removeOmicIntegrationInput <- function(integrationDir, omicType) {
    if (is.null(integrationDir) || !dir.exists(integrationDir)) return(invisible(character()))
    folder <- file.path(integrationDir, omicType)
    older <- workflowSummaryOlderInput(integrationDir, omicType) # asked before the folder goes
    listed <- file.exists(file.path(folder, INTEGRATION_INPUT_MANIFEST))
    removed <- if (dir.exists(folder)) folder else character()
    if (length(older)) {
        # before the folder goes: a rename that fails leaves everything where it was
        aside <- workflowSummarySetOlderAside(older)
        removeIntegrationInput(folder)
        logger::log_info(workflowSummaryOlderInputText(aside, TRUE))
        return(invisible(structure(removed, set_aside = aside)))
    }
    removeIntegrationInput(folder)
    files <- list.files(integrationDir, pattern = paste0("^", omicType, "_"), full.names = TRUE)
    files <- files[!dir.exists(files)]
    # without a manifest nothing beside the folder is deleted, also not this version's own file without an input
    if (!listed) files <- files[!workflowSummaryNoInput(files)]
    if (length(files) && !all(file.remove(files))) {
        abortIntegrationInput(sprintf("the earlier integration input %s could not be removed", paste(basename(files), collapse = ", ")))
    }
    invisible(c(removed, files))
}

#' KIT-247 (OD-1 (D), items 2 and 5). After the later states were set aside: Quality Control pending, every later tab
#' disabled, the omic's earlier integration input removed, and one notice (DRAFT wording, VAL-41).
#' @param workflowData The workflow bus.
#' @param omicType The omic.
#' @param experimentPaths The project paths (`integration_dir`, `base_dir`).
#' @param notify `shiny::showNotification`'s contract.
#' @param removedStates The states that left the history, where only part of the Quality Control was set aside; NULL
#'   after a design save, which sets all of it aside.
#' @noRd
completeOmicsDesignCut <- function(workflowData, omicType, experimentPaths, notify = shiny::showNotification,
                                   cutText = omicsDesignCutText, removedStates = NULL) {
    status <- workflowData$tab_status
    names_status <- names(status)
    at <- match("quality_control", names_status)
    if (!is.na(at)) {
        status$quality_control <- "pending"
        for (name in names_status[seq_along(names_status) > at]) status[[name]] <- "disabled"
        workflowData$tab_status <- status
        # G3-01: the pages let go of the figures, results and report made with the previous design.
        clearUndoneStepResults(workflowData, head = "", undone = character(), after = names_status[seq_along(names_status) >= at],
            qc = omicQcStateTabs(removedStates, omicType))
    }
    integrationDir <- experimentPaths$integration_dir %||%
        if (!is.null(experimentPaths$base_dir)) file.path(experimentPaths$base_dir, "integration")
    input <- tryCatch(removeOmicIntegrationInput(integrationDir, omicType), error = function(e) {
        notify(cli::ansi_strip(conditionMessage(e)), type = "warning", duration = NULL)
        character()
    })
    aside <- attr(input, "set_aside")
    notify(paste(c(cutText(length(input) > 0L), if (length(aside)) workflowSummaryOlderInputText(aside, TRUE)),
        collapse = " "), type = "warning", duration = NULL)
    invisible(TRUE)
}

#' KIT-247. The texts (DRAFT wording, VAL-41; `docs/qa/workflow-execution/kit/kit-247/wording.md`).
#' @noRd
omicsDesignCutText <- function(removed = FALSE) {
    paste0("The design was saved again. The Quality Control, normalisation and later results made with the previous ",
        "design are set aside: apply Quality Control again, then run the normalisation and the later steps.",
        if (isTRUE(removed)) " The earlier integration input of this omic was removed." else "")
}

#' @noRd
omicsDesignResaveUnconfirmedText <- function() {
    paste0("The design was not saved: it differs from the saved design and later results (Quality Control, ",
        "normalisation and after) exist, and there is no application session to ask whether to set them aside. ",
        "Revert the Quality Control to the design state first, or save the design in the application, which asks.")
}

#' @noRd
omicsDesignResaveConfirmText <- function() {
    paste0("This design changes the samples, groups, technical replicates, factors or batch. Saving it sets aside the ",
        "Quality Control, normalisation and later results made with the previous design; you will apply them again.")
}

#' @noRd
omicsDesignUnchangedText <- function(contrastsChanged) {
    if (isTRUE(contrastsChanged)) {
        "Comparisons saved. Quality Control and normalisation are kept; run the differential analysis again for the new comparisons."
    } else {
        "Design saved; nothing changed."
    }
}

#' KIT-247. Whether a save's comparisons differ from the bus's.
#' @noRd
omicsDesignContrastsChanged <- function(new, old) {
    canonical <- function(x) if (is.null(x) || !nrow(as.data.frame(x))) NULL else {
        x <- as.data.frame(x, stringsAsFactors = FALSE)
        x[] <- lapply(x, as.character)
        rownames(x) <- NULL
        x
    }
    !identical(canonical(new), canonical(old))
}

#' KIT-247 (OD-1 (D)). A design save that changes nothing the steps after it read: the comparisons, the configuration
#' and (by the caller) the design files are updated; nothing is committed; the DA tab goes back to pending when the
#' comparisons changed (a prompt only: KIT-212's check compares tables, so the Summary still presents the earlier
#' analysis until the DA is run again); the pending design provenance, if any, is cleared.
#' @param daStatusKey The DA tab's status name (`differential_expression`, `differential_analysis`).
#' @noRd
applyOmicsDesignUnchanged <- function(workflowData, results, daStatusKey, notify = shiny::showNotification,
                                      quiet = FALSE) {
    clearOmicsDesignDataPending()
    clearOmicsDesignRefusal()
    changed <- omicsDesignContrastsChanged(results$contrasts_tbl, workflowData$contrasts_tbl)
    # What a finished analysis tested, for the step list and the next line (`omicSavedFacts()`). A save that also carries a
    # formula (`quiet`) does leave the analysis to be run again.
    if (changed && !quiet && identical(shiny::isolate(workflowData$tab_status)[[daStatusKey]], "complete")) {
        workflowData$comparisons_tested <- shiny::isolate(workflowData$contrasts_tbl)
    } else if (quiet) {
        workflowData$comparisons_tested <- NULL
    }
    workflowData$contrasts_tbl <- results$contrasts_tbl
    workflowData$config_list <- results$config_list
    manager <- workflowData$state_manager
    if (inherits(manager, "DIAStateAdapter")) manager$.context$pending_provenance <- NULL
    status <- workflowData$tab_status
    if (changed && !is.null(status[[daStatusKey]]) && !identical(status[[daStatusKey]], "disabled")) {
        status[[daStatusKey]] <- "pending"
        workflowData$tab_status <- status
    }
    # KIT-277 (C04): a save that carries a limited change through says what it did, not that nothing changed.
    if (!isTRUE(quiet)) notify(omicsDesignUnchangedText(changed), type = "message")
    invisible(changed)
}

#' KIT-247 (OD-1 (D)). The GUI frames' gate before a design save hydrates the bus. With states after the design state:
#' `"unchanged"` runs `unchanged()`; `"changed"` asks first (Save runs `commit(cut = TRUE)`; Cancel changes nothing).
#' `"first"`, or nothing after the design state, runs `commit(cut = FALSE)` as before.
#' @param session The design tab's session (the confirmation's button is `confirm_design_resave` in its namespace).
#' @param verdict `compareOmicsDesignResult()`'s value.
#' @param later Whether the active history holds states after the design state.
#' @return The verdict, invisibly.
#' @noRd
runOmicsDesignResaveGate <- function(session, verdict, later, commit, unchanged,
                                     showModal = shiny::showModal, limited = character()) {
    # A first save, or a save with nothing after the design state, is committed as before (G1, G2).
    if (!isTRUE(later) || !verdict %in% c("unchanged", "changed")) {
        commit(cut = FALSE)
        return(invisible(verdict))
    }
    if (identical(verdict, "unchanged") && !length(limited)) {
        unchanged()
        return(invisible(verdict))
    }
    # KIT-277: a save whose design and data are unchanged but which changes the model formula, the organism or the FASTA
    # file after Accession Cleanup asks once; Save runs `unchanged()`, which carries the change through; Cancel changes
    # nothing.
    if (identical(verdict, "unchanged")) {
        if (is.null(session) || !is.function(session$ns)) {
            rlang::abort(omicsDesignLimitedUnconfirmedText(),
                class = c("omics_design_resave_unconfirmed", "omics_design_refused"))
        }
        registerOmicsDesignResaveConfirmation(session)
        assign(omicsDesignResaveKey(session), function() unchanged(), envir = session$userData)
        showModal(shiny::modalDialog(title = "Save the changed settings?",
            shiny::p(omicsDesignLimitedText(limited)),
            footer = shiny::tagList(shiny::actionButton(session$ns("cancel_design_resave"), "Cancel", class = "msr-cancel"),
                shiny::actionButton(session$ns("confirm_design_resave"), "Save", class = "btn-warning")),
            easyClose = FALSE))
        return(invisible("limited"))
    }
    # No session to ask (a scripted call): a changed design over later results cannot be confirmed, so it is refused and
    # nothing is committed (coordinator's ruling; ticket r1.4 section 19).
    if (is.null(session) || !is.function(session$ns)) {
        rlang::abort(omicsDesignResaveUnconfirmedText(), class = c("omics_design_resave_unconfirmed", "omics_design_refused"))
    }
    registerOmicsDesignResaveConfirmation(session)
    assign(omicsDesignResaveKey(session), function() commit(cut = TRUE), envir = session$userData)
    showModal(shiny::modalDialog(title = "Save the changed design?",
        shiny::p(omicsDesignResaveConfirmText()),
        footer = shiny::tagList(shiny::actionButton(session$ns("cancel_design_resave"), "Cancel", class = "msr-cancel"),
            shiny::actionButton(session$ns("confirm_design_resave"), "Save", class = "btn-warning")),
        easyClose = FALSE))
    invisible(verdict)
}

#' KIT-247. The pending save's key in the session's user data (the design tab's namespace: one per omic).
#' @noRd
omicsDesignResaveKey <- function(session) paste0("kit247_design_resave_", session$ns(""))

#' KIT-247. The confirmation's observer, registered once per design tab session.
#' @noRd
registerOmicsDesignResaveConfirmation <- function(session) {
    key <- omicsDesignResaveKey(session)
    flag <- paste0(key, "_observer")
    if (isTRUE(get0(flag, envir = session$userData, inherits = FALSE))) return(invisible(NULL))
    assign(flag, TRUE, envir = session$userData)
    shiny::observeEvent(session$input$confirm_design_resave, {
        # The question stays open, so that it can be confirmed when the step has finished.
        if (workflowPressRefused(session)) return(invisible(NULL))
        pending <- get0(key, envir = session$userData, inherits = FALSE)
        assign(key, NULL, envir = session$userData)
        shiny::removeModal()
        # KIT-351 (D1): an error in the confirmed save is shown and logged; it does not end the session.
        if (is.function(pending)) runOmicsDesignGuardedSave(pending)
    }, ignoreInit = TRUE)
    # G3-03: a cancelled save says so.
    shiny::observeEvent(session$input$cancel_design_resave, {
        assign(key, NULL, envir = session$userData)
        shiny::removeModal()
        shiny::showNotification(omicsDesignRefusedText("Your earlier save is unchanged."), type = "warning")
    }, ignoreInit = TRUE)
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# KIT-277 (VAL-331, VAL-345, VAL-353): a design saved again with only the model formula, the organism or the FASTA file
# changed asks first, and Save carries the change through to every consumer. All texts are DRAFTS (VAL-41).
# ------------------------------------------------------------------------------------------------

#' KIT-277. The sentence of each kind of limited change, in the order formula, organism, FASTA.
#' @param limited A named list: `formula = c(from, to)`, `organism = c(from, to)` (labels), `fasta = list(from, to, steps)`.
#' @noRd
omicsDesignLimitedText <- function(limited) {
    kinds <- intersect(c("formula", "organism", "fasta"), names(limited))
    what <- vapply(kinds, function(kind) switch(kind,
        formula = sprintf("the model formula (from `%s` to `%s`)", limited$formula[["from"]], limited$formula[["to"]]),
        organism = sprintf("the organism (from %s to %s)", limited$organism[["from"]], limited$organism[["to"]]),
        fasta = sprintf("the FASTA file (from `%s` to `%s`)", limited$fasta$from, limited$fasta$to)), "")
    effects <- vapply(kinds, function(kind) switch(kind,
        formula = paste("Saving the formula keeps Quality Control and normalisation, replaces the formula on the",
            "Differential analysis tab (a formula typed there is replaced) and sets the differential analysis back:",
            "Copy and the Report wait until you run it again."),
        organism = paste("Saving the organism keeps Quality Control and normalisation, sets the differential analysis",
            "and enrichment back and removes this omic's earlier integration input. The protein annotation for the new",
            "organism is fetched when you next run the differential analysis or enrichment."),
        fasta = paste0(if (isTRUE(limited$fasta$added)) {
            # KIT-449 (K449P-05): DRAFT, the project had no FASTA file.
            "Accession Cleanup ran without a FASTA file, so Accession Cleanup and every later step are set aside: "
        } else "Accession Cleanup used the earlier file, so Accession Cleanup and every later step are set aside: ",
            paste(limited$fasta$steps, collapse = ", "), ". Saving sets them aside and removes this omic's ",
            "earlier integration input; you apply them again.")), "")
    paste("This save changes", paste(what, collapse = ", "), "only.", paste(effects, collapse = " "))
}

#' @noRd
omicsDesignLimitedUnconfirmedText <- function() {
    paste0("The settings were not saved: the model formula, the organism or the FASTA file differs from the saved ",
        "design and later results exist, and there is no application session to ask whether to set them aside. ",
        "Save the design in the application, which asks.")
}

#' KIT-277. The notice of a limited Save, one sentence per kind.
#' @noRd
omicsDesignLimitedNotice <- function(kind, omicType = NULL, detail = NULL) {
    switch(kind,
        formula = if (identical(omicType, "transcriptomics")) {
            paste("Formula saved. The transcriptomics differential analysis models the groups and the RUV factors from",
                "the design, so this formula does not change it.")
        } else {
            "Formula saved. Quality Control and normalisation are kept; run the differential analysis again."
        },
        organism = "Organism saved. Run the differential analysis, then enrichment, again.",
        fasta_used = sprintf(paste("FASTA file saved (from `%s` to `%s`). Accession Cleanup will use it."),
            detail$from, detail$to),
        fasta_cut = sprintf(paste("FASTA file saved (from `%s` to `%s`). The history went back to the step before",
            "Accession Cleanup; apply Accession Cleanup and the later steps again."), detail$from, detail$to))
}

#' KIT-277 (4.5). One set-back for every consumer: the head's DA reference and enrichment marker are cleared and the head
#' is published once (the earlier entities stay in the store); the DA and enrichment tabs go to pending and the state
#' trigger runs the tabs' observers. `design_formula` records, for lipidomics and metabolomics, the formula the DA tab's
#' box takes until the next DA run (R01).
#' @param workflowData The bus.
#' @param daStatusKey,enrichmentStatusKey The tabs' status names (`enrichment` NULL when the omic has none).
#' @param designFormula NULL, or the formula to record on the head.
#' @noRd
setOmicsDaBack <- function(workflowData, daStatusKey, enrichmentStatusKey = NULL, designFormula = NULL) {
    manager <- workflowData$state_manager
    if (inherits(manager, "DIAStateAdapter")) {
        withWorkflowStateScope(manager, function() {
            snapshot <- manager$.context$snapshot
            snapshot$da_results <- NULL
            snapshot$enrichment_results <- NULL
            if (!is.null(designFormula)) snapshot$design_formula <- designFormula
            publishWorkflowStateHead(manager$.context, snapshot)
        })
    }
    status <- workflowData$tab_status
    for (key in c(daStatusKey, enrichmentStatusKey)) {
        if (!is.null(status[[key]]) && !identical(status[[key]], "disabled")) status[[key]] <- "pending"
    }
    workflowData$tab_status <- status
    workflowData$state_update_trigger <- Sys.time()
    invisible(NULL)
}

#' A formula-only change is checked against the design before it is asked about or written, as a changed design is.
#' @return TRUE when the formula cannot be used; the user has been told why.
#' @noRd
refuseOmicsDesignFormula <- function(design, configList, label) {
    errors <- omicsDesignFormulaErrors(design, configList, label)
    if (!length(errors)) return(FALSE)
    message <- paste("The design was not saved:", joinDaReasons(errors))
    logger::log_error(gsub("[{}]", "", message))
    shiny::showNotification(message, type = "error", duration = 15)
    TRUE
}

#' KIT-277 (4.1). On Save, a formula-only change carried through: proteomics records the formula on the head's settings
#' (the DA tab reads them whenever it is opened); lipidomics and metabolomics send the DA tab's box a bus event and keep
#' the formula on the head until the next DA run; transcriptomics does nothing the DA reads (a notice says so). The DA is
#' set back for every consumer except transcriptomics. The remembered record takes the formula (C03).
#' @return The notice's text.
#' @noRd
carryOmicsDesignFormula <- function(workflowData, omicType, formulaString, daStatusKey) {
    manager <- workflowData$state_manager
    if (!identical(omicType, "transcriptomics")) {
        if (identical(omicType, "proteomics")) {
            commitDIADesignFormula(manager, formulaString)
            setOmicsDaBack(workflowData, daStatusKey, "enrichment_analysis")
        } else {
            setOmicsDaBack(workflowData, daStatusKey, designFormula = formulaString)
        }
        countOmicsDesignFormula(workflowData, formulaString)
    }
    rememberOmicsDesignFormula(manager, formulaString)
    omicsDesignLimitedNotice("formula", omicType)
}

#' Tell the analysis pages that a formula was saved or imported, also when it is the one they already showed.
#' @noRd
countOmicsDesignFormula <- function(workflowData, formula) {
    # Outside the session's domain: the read takes no dependency and needs nothing of the session.
    saved <- shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$design_formula_saved))
    workflowData$design_formula_saved <- list(formula = formula, counter = (saved$counter %||% 0L) + 1L)
    invisible(NULL)
}

#' A design saved or imported anew: the formula it wrote to the configuration is the one the analysis pages take. A formula
#' an earlier formula-only save left on the head no longer applies.
#' @noRd
replaceOmicsDesignFormula <- function(workflowData) {
    manager <- workflowData$state_manager
    if (inherits(manager, "DIAStateAdapter") && !is.null(manager$.context$snapshot$design_formula)) {
        withWorkflowStateScope(manager, function() {
            snapshot <- manager$.context$snapshot
            snapshot$design_formula <- NULL
            publishWorkflowStateHead(manager$.context, snapshot)
        })
    }
    config <- shiny::withReactiveDomain(NULL, shiny::isolate(workflowData$config_list))
    countOmicsDesignFormula(workflowData, config[["deAnalysisParameters"]][["formula_string"]])
}

#' KIT-277 (R01). The formula a design Save placed for a DA tab whose box is its own (lipidomics, metabolomics): the head's
#' `design_formula`, only while the store holds no DA (a DA run ends it; after it the box is the user's).
#' @noRd
omicDaDesignFormula <- function(workflowData) {
    manager <- workflowData$state_manager
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    snapshot <- manager$.context$snapshot
    if (!is.null(snapshot$da_results)) return(NULL)
    snapshot$design_formula
}

#' KIT-277 (R01). One observer per DA tab: it writes the box with the formula once per Save (the bus event's counter, or
#' a changed configuration formula: a first design save or an import), and when the tab's server starts (a project reopened
#' before the DA was run); never as a standing rule, so a formula typed on the tab is not overwritten by a later head change.
#' @param session The DA tab's session.
#' @param workflowData The bus.
#' @param shown Optional function giving what the box holds: a formula it already holds is not written again.
#' @noRd
registerOmicDaDesignFormula <- function(session, workflowData, shown = NULL) {
    applied <- shiny::reactiveVal(NULL)
    shiny::observe({
        counter <- workflowData$design_formula_saved$counter
        configured <- workflowData$config_list[["deAnalysisParameters"]][["formula_string"]]
        formula <- shiny::isolate(omicDaDesignFormula(workflowData)) %||% configured
        key <- paste(counter %||% 0L, formula)
        if (is.null(formula) || identical(shiny::isolate(applied()), key)) return(invisible(NULL))
        applied(key)
        if (!is.null(shown) && identical(shiny::isolate(shown()), formula)) return(invisible(NULL))
        shiny::updateTextAreaInput(session, "formula_string", value = formula)
    })
    invisible(NULL)
}

#' KIT-277. The shared omic design's `unchanged()`: the comparisons and configuration written as KIT-247 does, and, when the
#' formula changed, the formula carried through (a failure is shown as a design save error) with its own notice.
#' @param results `contrasts_tbl` and `config_list`.
#' @param config The omic's GUI configuration.
#' @param formula `omicsDesignFormulaChange()`'s value.
#' @noRd
runOmicsDesignUnchangedSave <- function(workflowData, results, config, formula = NULL,
                                        notify = shiny::showNotification) {
    daKey <- config$da$status_key %||% "differential_analysis"
    carried <- TRUE
    applyOmicsDesignUnchanged(workflowData, results, daKey, notify, quiet = !is.null(formula))
    if (!is.null(formula)) {
        tryCatch(notify(carryOmicsDesignFormula(workflowData, config$shell$omic_type, formula[["to"]], daKey),
            type = "message"), error = function(e) {
                msg <- paste("Error saving design matrix results:", conditionMessage(e))
                logger::log_error(msg)
                notify(msg, type = "error", duration = 15)
                carried <<- FALSE
            })
    }
    invisible(carried)
}

#' An import whose design and data are the ones held takes over its comparisons and formula, tells the Design page of
#' them, and only then writes the design files: files that cannot be written (one open in another program) leave the
#' imported comparisons and formula in use all the same, so the message says that, and nothing says they were saved.
#' @param contrasts,formula The imported comparisons; `omicsDesignFormulaChange()`'s value.
#' @param apply Function of `notify`: takes them over (`runOmicsDesignUnchangedSave()`); FALSE when the formula could
#'   not be carried.
#' @param tell Function of the `kept` value of `signalOmicsDesignImported()`.
#' @param write Function of the text said first (`writeOmicsImportedDesignFiles()`'s `lead`); FALSE when the files
#'   could not be written. Not called when the formula could not be carried.
#' @noRd
finishOmicsImportUnchanged <- function(workflowData, contrasts, formula, omicType, apply, tell, write) {
    previous <- workflowData$contrasts_tbl
    previousFormula <- resolveOmicsDesignFormula(workflowData$config_list)
    changed <- omicsDesignContrastsChanged(contrasts, previous)
    held <- list()
    carried <- isTRUE(apply(function(...) held[[length(held) + 1L]] <<- list(...)))
    if (changed || !is.null(formula)) {
        tell(list(comparisons = changed, previous = previous, previousFormula = previousFormula,
            formula = if (!is.null(formula) && carried) formula[["to"]]))
    }
    # DRAFT wording for the owner.
    what <- c(if (changed) "comparisons", if (!is.null(formula) && !identical(omicType, "transcriptomics")) "model formula")
    said <- if (length(what)) sprintf("The imported %s %s in use. Run the differential analysis again for %s.",
        paste(what, collapse = " and "), if (identical(what, "model formula")) "is" else "are",
        if (identical(what, "model formula")) "it" else "them")
    manager <- shiny::isolate(workflowData$state_manager)
    wasBehind <- omicsDesignFilesAreBehind(manager)
    written <- !carried || !isFALSE(tryCatch(write(said), error = function(e) {
        tellOmicsDesignImportBehind(e, manager, said)
        FALSE
    }))
    if (!written) setOmicsDesignStepStatus(workflowData, "pending") else
        if (wasBehind && carried) setOmicsDesignStepStatus(workflowData, "complete")
    for (note in held) if (written || identical(note$type, "error")) do.call(shiny::showNotification, note)
    invisible(carried)
}

#' Write a project's config.ini. A section the file holds and `config` does not have is kept, so that a setting that was
#' not loaded is not lost from the project.
#' @param config The configuration, a named list of sections.
#' @param path The file.
#' @noRd
writeOmicConfigIni <- function(config, path) {
    if (file.exists(path)) {
        saved <- tryCatch(ini::read.ini(path), error = function(e) list())
        # The removed blank and empty samples are the session's own record: the file never brings them back.
        saved$sampleRoles <- NULL
        # A section or a single setting the session does not hold is kept as the file has it.
        for (section in intersect(names(saved), names(config))) {
            if (is.list(config[[section]])) {
                config[[section]] <- c(config[[section]], saved[[section]][setdiff(names(saved[[section]]), names(config[[section]]))])
            }
        }
        config <- c(config, saved[setdiff(names(saved), names(config))])
    }
    ini::write.ini(config, path)
}
