# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# KIT-102 W5: the feature-table source panel of the import frame (mod_omic_import.R), shared by
# lipidomics, metabolomics and transcriptomics. It renders and serves each omic's import from
# `config$import`: every DOM id, test id, label, choice, default, help text, notification and message
# is the omic's today (the lipid panel's layout, which metab takes). The computation is the core's
# (`previewOmicsImport()`, `importOmicsTables()`, utils_workflow_omics_import.R); the panel keeps the
# notifications, the logger lines and the commit to the bus, then calls the frame's completion
# helper. Recorded divergence from conventions/R-shiny.md: the wellPanel layout, the import's
# fileInput fallback in test mode and the in-process import are kept (the byte-identical contract;
# decision D4), under the existing-code scope rule of conventions/R.md.

# ------------------------------------------------------------------------------------------------
# The preview.
# ------------------------------------------------------------------------------------------------

#' The input as shinyFiles reads it, with the dialog's folder path flattened to one character vector.
#' KIT-342 (T12): the dialog showed the path as R list text and a typed path gave "Folder does not exist",
#' which fits a path that reaches shinyFiles as a nested list; unlisting it gives the vector it expects.
#' @noRd
omicImportFlatModalInput <- function(input) {
    structure(list(source = input), class = "omicImportFlatModalInput")
}

#' @export
#' @noRd
`[[.omicImportFlatModalInput` <- function(x, i, ...) {
    value <- .subset2(x, "source")[[i]]
    if (is.list(value) && !is.null(value$path)) value$path <- as.character(unlist(value$path, use.names = FALSE))
    value
}

#' The preview of a first assay file, by the configuration's preview (`config$import$preview`).
#' @param path The assay file.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @return The preview (`previewOmicsImport()`'s shape).
#' @noRd
omicImportFeatureTablePreview <- function(path, config) {
    config$import$preview(path, import = config$import)
}

#' Whether the import offers native file pickers: shinyFiles is installed and the app is not in
#' test mode (shinytest2 uploads through `fileInput`).
#' @noRd
omicImportUsesShinyFiles <- function() {
    requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()
}

#' A `fileInput` value's first upload path; NULL when there is none.
#' @noRd
omicImportStandardFilePath <- function(file_input) {
    if (is.null(file_input) || is.null(file_input$datapath) || length(file_input$datapath) == 0L) {
        return(NULL)
    }
    path <- as.character(file_input$datapath[1])
    if (!nzchar(path)) NULL else path
}

# ------------------------------------------------------------------------------------------------
# The UI.
# ------------------------------------------------------------------------------------------------

#' A tag with the configured test id `key`, when the omic has one.
#' @noRd
omicImportTestid <- function(tag, import, key) {
    id <- unname(import$testids[key])
    if (is.na(id)) tag else testid(tag, id)
}

#' The feature-table panel's UI (the frame's `ui(ns, config)`): the file import and column mapping
#' columns, a rule and the process footer.
#' @param ns The frame's namespace function.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @noRd
omicImportFeatureTableUi <- function(ns, config) {
    import <- config$import
    shiny::tagList(
        shiny::fluidRow(
            shiny::column(6, omicImportFileSection(ns, import, omicImportUsesShinyFiles())),
            shiny::column(6, omicImportMappingSection(ns, import))
        ),
        shiny::hr(),
        shiny::fluidRow(shiny::column(
            12,
            omicImportTestid(
                shiny::actionButton(ns("process_import"), "Process Imported Data", class = "btn-success",
                    width = "100%", icon = shiny::icon("check")),
                import, "process"
            ),
            shiny::br(),
            shiny::br(),
            shiny::uiOutput(ns("import_status"))
        ))
    )
}

#' One assay's name and file inputs in a light well panel.
#' @param slot `assay1` or `assay2`.
#' @noRd
omicImportAssayPanel <- function(ns, import, slot, label, value, placeholder, use_shiny_files) {
    name_input <- omicImportTestid(
        shiny::textInput(ns(paste0(slot, "_name")), label, value = value, placeholder = placeholder),
        import, paste0(slot, "_name")
    )
    file_input <- if (use_shiny_files) {
        shiny::tagList(
            shinyFiles::shinyFilesButton(id = ns(paste0(slot, "_file")), label = "Select File",
                title = "Choose Data File", multiple = FALSE, icon = shiny::icon("file")),
            shiny::br(),
            shiny::verbatimTextOutput(outputId = ns(paste0(slot, "_path")), placeholder = TRUE),
            chooserPathInput(ns, paste0(slot, "_typed")) # KIT-380 (DRAFT)
        )
    } else {
        shiny::fileInput(inputId = ns(paste0(slot, "_file_std")), label = NULL,
            accept = c(".tsv", ".tab", ".txt", ".csv", ".xlsx", ".parquet"))
    }
    file_testid <- unname(import$testids[paste0(slot, "_file")])
    if (!is.na(file_testid)) file_input <- shiny::div("data-testid" = file_testid, file_input)
    shiny::wellPanel(
        style = "background-color: #f8f9fa;",
        shiny::fluidRow(shiny::column(4, name_input), shiny::column(8, file_input))
    )
}

#' Steps 1 and 2: the format choice and the assay files.
#' @noRd
omicImportFileSection <- function(ns, import, use_shiny_files) {
    shiny::tagList(
        shiny::h4(import$format_heading),
        omicImportTestid(
            shiny::radioButtons(ns("vendor_format"), NULL, choices = import$formats,
                selected = import$default_format, inline = TRUE),
            import, "vendor_format"
        ),
        shiny::hr(),
        shiny::h4("Step 2: Import Data Files"),
        shiny::p(import$help),
        omicImportAssayPanel(ns, import, "assay1", "Assay Name", import$assay_name, NULL,
            use_shiny_files),
        if (isTRUE(import$second_assay)) {
            omicImportAssayPanel(ns, import, "assay2", "Assay Name (Optional)", "", "e.g., LCMS_Neg",
                use_shiny_files)
        }
    )
}

#' A `conditionalPanel` shown for the custom format (`custom = TRUE`) or the others.
#' @noRd
omicImportFormatPanel <- function(ns, custom, ...) {
    shiny::conditionalPanel(
        condition = paste0("input['", ns("vendor_format"), "'] ", if (custom) "==" else "!=", " 'custom'"),
        ...
    )
}

#' One column choice (a select, or for the custom format a text input) beside its status output.
#' @noRd
omicImportColumnRow <- function(input, status) {
    shiny::fluidRow(shiny::column(6, input), shiny::column(6, status))
}

#' The omic's extra mapping inputs, in its order (`config$import$aux_inputs`).
#' @noRd
omicImportAuxInputs <- function(ns, import) {
    inputs <- list(
        exclude_norm = shiny::tagList(
            shiny::checkboxInput(ns("exclude_norm"), "Exclude Vendor-Normalized Columns", value = TRUE),
            shiny::helpText("Excludes columns ending in _Norm, _Normalized, etc.")
        ),
        sanitize_names = shiny::tagList(
            omicImportTestid(
                shiny::checkboxInput(ns("sanitize_names"), "Sanitize Sample Names", value = TRUE),
                import, "sanitize_names"
            ),
            # M11 (owner 2026-12-09; draft wording): the default stays on.
            shiny::helpText(paste("Sample names are tidied so the analysis can use them: letters become lower case, spaces and",
                "punctuation become _, and names that start with a number get an x in front (50913 becomes x50913).",
                "Untick to keep names exactly as imported."))
        ),
        is_pattern = shiny::tagList(
            omicImportTestid(
                shiny::textInput(ns("is_pattern"), "Internal Standard Pattern (advanced)", value = "",
                    placeholder = "e.g., ^IS_|_d[0-9]+$|ISTD"),
                import, "is_pattern"
            ),
            # KIT-260 (OD-2 (b)): what a match does, where it is matched, and that the match is case-sensitive.
            shiny::helpText(omicGuiItsdTexts()[["import_help"]])
        ),
        # KIT-326 (VAL-754): what happens to a negative intensity. DRAFT wording for the owner.
        negative_handling = shiny::tagList(
            shiny::radioButtons(ns("negative_handling"), "Negative intensities",
                choices = c("Set them to missing and list the features" = "missing",
                    "Refuse the import and list the features" = "refuse"),
                selected = "missing"),
            shiny::helpText(paste("An intensity below zero cannot be a measurement. By default the value is treated as",
                "not detected (missing) and the notice names the features and the number of values; the other choice",
                "stops the import so the file can be corrected."))
        )
    )
    unname(inputs[import$aux_inputs])
}

#' Steps 3 and 4: the column mapping, the detected sample columns and the validation.
#' @noRd
omicImportMappingSection <- function(ns, import) {
    ids <- import$inputs
    outputs <- import$outputs
    shiny::tagList(
        shiny::h4("Step 3: Column Mapping"),
        shiny::p("Configure column mappings for your data. Dropdowns are auto-populated based on detected format."),
        shiny::conditionalPanel(
            condition = paste0("output['", ns("file_loaded"), "']"),
            shiny::wellPanel(
                omicImportFormatPanel(ns, FALSE, shiny::uiOutput(ns("format_detection_status")), shiny::hr()),
                omicImportFormatPanel(ns, TRUE,
                    shiny::div(class = "alert alert-info", shiny::icon("edit"), shiny::strong(" Custom Format"),
                        shiny::br(), "Type the exact column names from your file below."),
                    shiny::hr()),
                omicImportFormatPanel(ns, FALSE, omicImportColumnRow(
                    omicImportTestid(shiny::selectInput(ns(ids[["id_col"]]), import$id_label, choices = NULL),
                        import, "id_col"),
                    shiny::uiOutput(ns(outputs[["id_status"]])))),
                omicImportFormatPanel(ns, TRUE, omicImportColumnRow(
                    shiny::textInput(ns(ids[["id_col_custom"]]), import$id_custom_label, value = "",
                        placeholder = import$id_custom_placeholder),
                    shiny::uiOutput(ns(outputs[["id_status_custom"]])))),
                omicImportFormatPanel(ns, FALSE, omicImportColumnRow(
                    omicImportTestid(shiny::selectInput(ns("annotation_col"), import$annotation_label,
                        choices = NULL), import, "annotation_col"),
                    shiny::uiOutput(ns("annotation_status")))),
                omicImportFormatPanel(ns, TRUE, omicImportColumnRow(
                    shiny::textInput(ns("annotation_col_custom"), "Annotation Column (optional)", value = "",
                        placeholder = import$annotation_custom_placeholder),
                    shiny::uiOutput(ns("annotation_status_custom")))),
                omicImportFormatPanel(ns, TRUE,
                    shiny::textInput(ns("sample_cols_pattern"), "Sample Column Pattern (advanced)", value = "",
                        placeholder = "e.g., ^Sample_|_Rep[0-9]+$"),
                    shiny::helpText("Leave blank to auto-detect numeric columns as samples")),
                omicImportAuxInputs(ns, import),
                shiny::hr(),
                shiny::h5("Detected Sample Columns"),
                shiny::verbatimTextOutput(ns("sample_columns_display")),
                omicImportFormatPanel(ns, TRUE, shiny::hr(), shiny::h5("Available Columns in File"),
                    shiny::verbatimTextOutput(ns("available_columns_display")))
            ),
            shiny::hr(),
            shiny::h4("Step 4: Validation"),
            shiny::uiOutput(ns("validation_summary"))
        ),
        shiny::conditionalPanel(
            condition = paste0("!output['", ns("file_loaded"), "']"),
            shiny::div(class = "alert alert-info", shiny::icon("info-circle"),
                " Import a data file to configure column mappings.")
        )
    )
}

# ------------------------------------------------------------------------------------------------
# The displays.
# ------------------------------------------------------------------------------------------------

#' The format card: green when the reader found what it needs, red otherwise. No score is shown.
#' @param labels `config$import$format_labels`; a format without one is "Unknown".
#' @param sample_columns The sample columns the reader found.
#' @noRd
omicImportFormatStatus <- function(detected_format, labels, sample_columns) {
    # KIT-342 (M10): an unrecognised file is a notice, not a red failure beside "Validation Passed"; DRAFT wording.
    if (!(detected_format %in% names(labels))) {
        return(shiny::tags$div(class = "alert alert-warning",
            "File format not recognised automatically; columns are matched using the format you selected."))
    }
    label <- labels[[detected_format]]
    if (!length(sample_columns)) {
        return(shiny::tags$div(class = "alert alert-danger", sprintf(
            "This file looks like a %s table, but no sample columns were found. Check that it holds one column of numbers per sample.",
            label)))
    }
    shiny::tags$div(class = "alert alert-success",
        sprintf("This file looks like a %s table (its column names match).", label))
}

#' The count table's card: what will be read with the chosen columns.
#' @param data The count table.
#' @param id_col,name_col The chosen gene ID and gene name columns.
#' @noRd
omicImportCountsStatus <- function(data, id_col, name_col) {
    samples <- setdiff(names(data), c(id_col, name_col))
    text <- samples[!vapply(data[samples], is.numeric, logical(1))]
    if (!length(samples)) {
        return(shiny::tags$div(class = "alert alert-danger",
            "No sample columns are left. A count table needs a gene ID column, a gene name column and one column of counts per sample."))
    }
    if (length(text)) {
        return(shiny::tags$div(class = "alert alert-danger", sprintf(
            "These sample columns hold text, so they cannot be read as counts: %s. Check the gene ID and gene name columns below, or choose another file.",
            paste(text, collapse = ", "))))
    }
    shiny::tags$div(class = "alert alert-success", sprintf(
        "Read as: %s genes, %s samples. Gene ID column: %s. Gene name column: %s. Check that these are right.",
        format(nrow(data), big.mark = ","), format(length(samples), big.mark = ","), id_col, name_col))
}

#' A column choice's status: empty (optional, or a prompt), not found, or found with its message.
#' @param modes One of `config$import$status_modes`: `success` (`unique_ids`, `found_unique_ids`,
#'   `ok`, `found`), optional `empty` (`optional`, `prompt`) and `case` (`insensitive`).
#' @noRd
omicImportColumnStatus <- function(assay_data, column, modes) {
    status <- function(icon, color, text) {
        shiny::tags$span(shiny::icon(icon, style = sprintf("color: %s;", color)), text)
    }
    if (is.null(column) || !nzchar(column)) {
        if (modes["empty"] %in% "prompt") return(status("question-circle", "gray", " Enter column name"))
        return(status("minus-circle", "gray", " Optional"))
    }
    headers <- names(assay_data)
    actual <- if (modes["case"] %in% "insensitive") {
        headers[match(tolower(column), tolower(headers))]
    } else {
        headers[match(column, headers)]
    }
    if (length(actual) == 0L || is.na(actual)) return(status("times-circle", "red", " Column not found"))
    switch(modes[["success"]],
        unique_ids = status("check-circle", "green", sprintf(" %d unique IDs", length(unique(assay_data[[actual]])))),
        found_unique_ids = status("check-circle", "green",
            sprintf(" Found: %d unique IDs", length(unique(assay_data[[actual]])))),
        ok = status("check-circle", "green", " OK"),
        found = status("check-circle", "green", " Found"))
}

#' Column names as one line, the first `max_columns` and a count of the rest.
#' @noRd
omicImportColumnPreviewText <- function(columns, max_columns = Inf) {
    if (length(columns) > max_columns) {
        return(paste(paste(utils::head(columns, max_columns), collapse = ", "),
            sprintf("... and %d more", length(columns) - max_columns)))
    }
    paste(columns, collapse = ", ")
}

#' KIT-417 (DRAFT wording). The card's lines for a reader's result: the columns left out of the samples (shown only when
#' the sample columns are the reader's and the column is not among them; at most 10 lines, then one "and N more") and the
#' sample cells read as missing (shown for columns that are samples).
#' @param import_result A reader's result.
#' @param samples The sample columns in use.
#' @param from_reader Whether the sample columns are the reader's.
#' @param prefix The file's name for the second file's lines.
#' @return A character vector; empty when nothing is reported.
#' @noRd
omicImportTextColumnLines <- function(import_result, samples, from_reader, prefix = "") {
    left_out <- import_result$text_sample_columns
    lines <- character()
    if (isTRUE(from_reader) && NROW(left_out)) {
        lines <- omicsImportTextSampleCardLines(left_out[!left_out$column %in% samples, , drop = FALSE])
    }
    read_missing <- import_result$text_cells_read_as_missing
    if (NROW(read_missing)) {
        read_missing <- read_missing[read_missing$column %in% samples, , drop = FALSE]
        shown <- utils::head(read_missing, 10L)
        lines <- c(lines, omicsImportTextMissingLines(shown, prefix), if (nrow(read_missing) > nrow(shown)) {
            sprintf("and %d more sample(s) had cells read as missing because they were not numbers.",
                nrow(read_missing) - nrow(shown))
        })
    }
    lines
}

#' The first assay's mapping validation, passed (with the omic's feature count and any warnings) or
#' failed (with its errors).
#' @noRd
omicImportValidationSummary <- function(validation, import, second = NULL) {
    if (validation$valid) {
        # KIT-342 (M10): the second assay is checked too and named; DRAFT wording. With one assay the lines are as before.
        counts <- shiny::tags$li(sprintf("%s: %d", import$validation_noun, validation$summary[[import$count_key]]))
        if (!is.null(second)) {
            counts <- lapply(list(second$first, second), function(one) shiny::tags$li(sprintf("%s, %s: %d%s",
                one$name, tolower(import$validation_noun), one$validation$summary[[import$count_key]],
                if (identical(one$name, second$name)) " (preview check)" else "")))
        }
        return(shiny::tagList(
            shiny::tags$div(class = "alert alert-success", shiny::icon("check-circle"),
                shiny::tags$strong(" Validation Passed")),
            shiny::tags$ul(
                counts,
                shiny::tags$li(sprintf("Samples: %d", validation$summary$n_samples)),
                # KIT-342 (T24): the figure counts empty and zero cells (func_*_import_detection.R), not only missing ones.
                shiny::tags$li(sprintf("Missing or zero values: %.1f%%", validation$summary$pct_missing))
            ),
            if (length(validation$warnings) > 0) {
                shiny::tags$div(class = "alert alert-warning", shiny::icon("exclamation-triangle"), " Warnings:",
                    shiny::tags$ul(lapply(validation$warnings, shiny::tags$li)))
            }
        ))
    }
    shiny::tags$div(class = "alert alert-danger", shiny::icon("times-circle"),
        shiny::tags$strong(" Validation Failed"), shiny::tags$ul(lapply(validation$errors, shiny::tags$li)))
}

# KIT-385 (DRAFT): the line under the finished-import boxes (all omics); the owner sets the final wording.
OMIC_IMPORT_NEXT_STEP_TEXT <- paste(
    "After the import, the next step is the Design Matrix tab.",
    "You import the data once; each later step has its own button."
)

#' The completed import's line: format, assays and samples; NULL before the import completes.
#' @noRd
omicImportStatusDisplay <- function(workflow_data, labels = NULL) {
    if (!identical(workflow_data$tab_status$setup_import, "complete")) return(NULL)
    log_info <- workflow_data$processing_log$setup_import
    shiny::tags$div(
        class = "alert alert-success",
        shiny::icon("check-circle"),
        shiny::tags$strong(" Import Complete"),
        shiny::tags$br(),
        # KIT-342 (T34): the format's own label ("Count table"), not its internal code; DRAFT wording from the label.
        sprintf("Format: %s | Assays: %d | Samples: %d",
            if (log_info$detected_format %in% names(labels)) labels[[log_info$detected_format]] else toupper(log_info$detected_format),
            log_info$n_assays, log_info$n_samples),
        shiny::tags$br(),
        OMIC_IMPORT_NEXT_STEP_TEXT
    )
}

# ------------------------------------------------------------------------------------------------
# The processing and the commit.
# ------------------------------------------------------------------------------------------------

#' Process an import: the working notification, the core import (`config$import$process`), the
#' sanitising notice, the commit to the bus, then the frame's completion helper. A refusal or a
#' reader error is logged and shown as `Error: <message>`; nothing is committed.
#' @param workflow_data The workflow bus.
#' @param request The core's request (`importOmicsTables()`).
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @param complete The frame's completion helper (`complete(notify = TRUE)`).
#' @return `list(status = "success", payload)` or `list(status = "error", error)`, invisibly.
#' @noRd
processOmicImportFeatureTable <- function(workflow_data, request, config, complete,
                                          showNotification = shiny::showNotification,
                                          removeNotification = shiny::removeNotification,
                                          logError = logger::log_error, logInfo = logger::log_info,
                                          beforeCommit = function() invisible(NULL)) {
    working <- config$import$notification_id
    showNotification("Processing imported data...", id = working, duration = NULL)
    tryCatch({
        payload <- config$import$process(request, config)
        if (isTRUE(payload$sanitized)) {
            logInfo(sprintf("Sanitized %d sample column names.", length(payload$sample_columns)))
            showNotification("Sample names sanitized for R compatibility.", type = "message")
        }
        if (length(payload$zeros_as_missing)) {
            zero_notice <- sprintf("Assay '%s': %d zero value(s) read as missing (not detected).",
                names(payload$zeros_as_missing), payload$zeros_as_missing)
            logInfo(paste(zero_notice, collapse = " "))
            showNotification(paste(zero_notice, collapse = " "), type = "warning", duration = 10)
        }
        # KIT-326 (VAL-754): the negative values set to missing, with the features named (draft wording for the owner).
        if (length(payload$negative_as_missing)) {
            negative_notice <- sprintf("Assay '%s': %d negative value(s) set to missing in %d feature(s): %s.",
                names(payload$negative_as_missing$cells), payload$negative_as_missing$cells,
                lengths(payload$negative_as_missing$features),
                vapply(payload$negative_as_missing$features, omicsImportNegativeFeatureText, ""))
            logInfo(paste(negative_notice, collapse = " "))
            showNotification(paste(negative_notice, collapse = " "), type = "warning", duration = 20)
        }
        # Audit M2: the earlier analysis is set aside only now that the new file has passed every check.
        beforeCommit()
        commitOmicImportFeatureTable(workflow_data, payload, config, logInfo)
        removeNotification(working)
        complete()
        invisible(list(status = "success", payload = payload))
    }, error = function(error) {
        logError(paste("Error processing import:", conditionMessage(error)))
        removeNotification(working)
        showNotification(paste("Error:", conditionMessage(error)), type = "error", duration = 10)
        invisible(list(status = "error", error = error))
    })
}

#' The import's commit (KIT-075): the owner bound to the omic's route, the tables held by reference,
#' the format, data type and column mapping, the owner's workflow type, and the processing log.
#' @noRd
commitOmicImportFeatureTable <- function(workflow_data, payload, config, logInfo = logger::log_info) {
    shell <- config$shell
    workflow_type <- shell$routes[[1L]]
    bindWorkflowOmicsOwnerAtImport(workflow_data, workflow_type, payload$data_format)
    setWorkflowOmicsBusTables(workflow_data, "data_tbl", payload$assays)
    workflow_data$data_format <- payload$data_format
    workflow_data$data_type <- shell$bus$data_type
    workflow_data$column_mapping <- payload$column_mapping
    if (!is.null(workflow_data$state_manager)) {
        workflow_data$state_manager$setWorkflowType(workflow_type)
        logInfo(sprintf("Workflow type set to: %s", workflow_type))
    }
    workflow_data$processing_log$setup_import <- payload$processing_log
    workflow_data$import_stamp <- basename(tempfile("import-")) # G1-36: a new import is work that was not exported
    logInfo(sprintf("%s import complete: %d assays, %d total %s", shell$label, length(payload$assays),
        sum(vapply(payload$assays, nrow, integer(1))), tolower(config$import$validation_noun)))
    invisible(workflow_data)
}

# ------------------------------------------------------------------------------------------------
# The server.
# ------------------------------------------------------------------------------------------------

#' The feature-table panel's server (the frame's `server(...)`, inside its moduleServer): the file
#' inputs and the preview, the column choices, the outputs and the process observer.
#' @param input,output,session The frame's.
#' @param workflow_data The workflow bus.
#' @param experiment_paths The experiment's project paths (the artifacts' `source_dir`).
#' @param volumes shinyFiles volumes; NULL for the system's.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @param complete The frame's completion helper.
#' @noRd
omicImportFeatureTableServer <- function(input, output, session, workflow_data, experiment_paths, volumes,
                                         config, complete) {
    import <- config$import
    ids <- import$inputs
    outputs <- import$outputs
    local_data <- shiny::reactiveValues(assay1_file = NULL, assay1_data = NULL, assay1_import_result = NULL,
        assay2_file = NULL, assay2_data = NULL, assay2_import_result = NULL, detected_format = NULL, format_confidence = NULL, all_headers = NULL,
        preview_error = NULL)
    slots <- if (isTRUE(import$second_assay)) c("assay1", "assay2") else "assay1"

    load_preview <- function() {
        shiny::req(local_data$assay1_file)
        tryCatch({
            preview <- omicImportFeatureTablePreview(local_data$assay1_file, config)
            local_data$all_headers <- preview$headers
            local_data$detected_format <- preview$detected_format
            local_data$format_confidence <- preview$format_confidence
            local_data$assay1_import_result <- preview$import_result
            local_data$assay1_data <- preview$assay_data
            shiny::updateSelectInput(session, ids[["id_col"]], choices = preview$updates$id$choices,
                selected = preview$updates$id$selected)
            shiny::updateSelectInput(session, "annotation_col", choices = preview$updates$annotation$choices,
                selected = preview$updates$annotation$selected)
            if (!is.null(preview$updates$is_pattern)) {
                shiny::updateTextInput(session, "is_pattern", value = preview$updates$is_pattern)
            }
            local_data$preview_error <- NULL
            logger::log_info(sprintf("Imported assay 1: %d rows, %d columns, format: %s",
                nrow(preview$assay_data), ncol(preview$assay_data), preview$detected_format))
        }, error = function(error) {
            # A file that cannot be read leaves nothing of the file chosen before it to be imported in its place.
            local_data$all_headers <- local_data$detected_format <- local_data$format_confidence <- NULL
            local_data$assay1_import_result <- local_data$assay1_data <- NULL
            local_data$preview_error <- conditionMessage(error)
            message <- paste("Error importing data:", conditionMessage(error))
            logger::log_error(message)
            shiny::showNotification(message, type = "error")
        })
    }
    # KIT-342 (M10): the second assay is read for the check only; the import itself reads the file as before.
    load_second_preview <- function() {
        tryCatch({
            preview <- omicImportFeatureTablePreview(local_data$assay2_file, config)
            local_data$assay2_data <- preview$assay_data
            local_data$assay2_import_result <- preview$import_result
        }, error = function(error) {
            local_data$assay2_data <- NULL
            logger::log_warn(paste("Could not read assay 2 for the check:", conditionMessage(error)))
        })
    }
    select_file <- function(slot, path) {
        # KIT-342 (T33): the file list's root "/" gave "//home/..."; a Windows path is left as it is.
        if (identical(.Platform$OS.type, "unix")) path <- sub("^/{2,}", "/", path)
        local_data[[paste0(slot, "_file")]] <- path
        output[[paste0(slot, "_path")]] <- shiny::renderText(path)
        # KIT-380: the path box shows the chosen file, whichever way it was chosen.
        if (omicImportUsesShinyFiles()) shiny::updateTextInput(session, paste0(slot, "_typed"), value = path)
        if (identical(slot, "assay1")) load_preview() else load_second_preview()
    }

    if (omicImportUsesShinyFiles()) {
        # KIT-380: the user's home folder leads the default places.
        if (is.null(volumes)) volumes <- chooserVolumesWithHome(logTimedDriveListing("omicImportFeatureTable", shinyFiles::getVolumes()()))
        for (slot in slots) local({
            slot <- slot
            file_id <- paste0(slot, "_file")
            # KIT-380: a typed or pasted path goes through the same setter a Browse selection does.
            registerChooserTypedPath(input, session, paste0(slot, "_typed"), "file",
                c("tsv", "tab", "txt", "csv", "xlsx", "parquet"),
                current = function() local_data[[paste0(slot, "_file")]],
                accept = function(path) select_file(slot, path))
            shinyFiles::shinyFileChoose(omicImportFlatModalInput(input), file_id, roots = volumes, session = session,
                filetypes = c("tsv", "tab", "txt", "csv", "xlsx", "parquet"))
            shiny::observeEvent(input[[file_id]], {
                chosen <- input[[file_id]]
                if (is.null(chosen) || is.integer(chosen)) return()
                tryCatch({
                    files <- shinyFiles::parseFilePaths(volumes, chosen)
                    if (nrow(files) > 0) select_file(slot, as.character(files$datapath[1]))
                }, error = function(error) {
                    logger::log_error(paste("Error parsing file path:", conditionMessage(error)))
                })
            })
        })
    } else {
        for (slot in slots) local({
            slot <- slot
            shiny::observeEvent(input[[paste0(slot, "_file_std")]], {
                path <- omicImportStandardFilePath(input[[paste0(slot, "_file_std")]])
                if (!is.null(path)) select_file(slot, path)
            })
        })
    }

    id_col <- shiny::reactive(resolveOmicsImportColumn(names(local_data$assay1_data), input$vendor_format,
        input[[ids[["id_col"]]]], input[[ids[["id_col_custom"]]]]))
    annotation_col <- shiny::reactive(resolveOmicsImportColumn(names(local_data$assay1_data),
        input$vendor_format, input$annotation_col, input$annotation_col_custom))
    sample_columns <- shiny::reactive({
        shiny::req(local_data$assay1_data)
        resolveOmicsImportSampleColumns(local_data$assay1_data, input$vendor_format, input$sample_cols_pattern,
            local_data$assay1_import_result, if (isTRUE(input$exclude_norm)) OMICS_IMPORT_NORMALISED_COLUMNS)
    })

    # KIT-417: whether the first file's sample columns are the reader's (not a custom pattern that selected columns).
    samples_from_reader <- shiny::reactive({
        shiny::req(local_data$assay1_data)
        !(identical(input$vendor_format, "custom") && isTRUE(nzchar(input$sample_cols_pattern)) &&
            any(grepl(input$sample_cols_pattern, names(local_data$assay1_data), ignore.case = TRUE)))
    })

    output$file_loaded <- shiny::reactive(!is.null(local_data$assay1_data))
    shiny::outputOptions(output, "file_loaded", suspendWhenHidden = FALSE)
    output$format_detection_status <- shiny::renderUI({
        shiny::req(local_data$detected_format)
        if (identical(local_data$detected_format, "trx_counts")) {
            shiny::req(local_data$assay1_data, input[[ids[["id_col"]]]])
            return(omicImportCountsStatus(local_data$assay1_data, input[[ids[["id_col"]]]], input$annotation_col))
        }
        omicImportFormatStatus(local_data$detected_format, import$format_labels,
            local_data$assay1_import_result$sample_columns)
    })
    output[[outputs[["id_status"]]]] <- shiny::renderUI({
        shiny::req(local_data$assay1_data)
        shiny::req(input[[ids[["id_col"]]]])
        omicImportColumnStatus(local_data$assay1_data, input[[ids[["id_col"]]]], import$status_modes$id)
    })
    output$annotation_status <- shiny::renderUI({
        shiny::req(local_data$assay1_data)
        omicImportColumnStatus(local_data$assay1_data, input$annotation_col, import$status_modes$annotation)
    })
    output$sample_columns_display <- shiny::renderText({
        shiny::req(local_data$assay1_import_result)
        omicImportColumnPreviewText(local_data$assay1_import_result$sample_columns, max_columns = 10)
    })
    output$available_columns_display <- shiny::renderText({
        shiny::req(local_data$all_headers)
        omicImportColumnPreviewText(local_data$all_headers)
    })
    output[[outputs[["id_status_custom"]]]] <- shiny::renderUI({
        shiny::req(local_data$assay1_data)
        omicImportColumnStatus(local_data$assay1_data, input[[ids[["id_col_custom"]]]],
            import$status_modes$id_custom)
    })
    output$annotation_status_custom <- shiny::renderUI({
        shiny::req(local_data$assay1_data)
        omicImportColumnStatus(local_data$assay1_data, input$annotation_col_custom,
            import$status_modes$annotation_custom)
    })
    output$validation_summary <- shiny::renderUI({
        shiny::req(local_data$assay1_data)
        shiny::req(id_col())
        first <- import$validate_mapping(local_data$assay1_data, id_col(), sample_columns())
        second <- NULL
        second_notice_source <- NULL
        if (isTRUE(import$second_assay) && !is.null(local_data$assay2_data) && isTRUE(nzchar(input$assay2_name))) {
            second_samples <- resolveOmicsImportSampleColumns(local_data$assay2_data, input$vendor_format,
                input$sample_cols_pattern, local_data$assay2_import_result,
                if (isTRUE(input$exclude_norm)) OMICS_IMPORT_NORMALISED_COLUMNS)
            second_notice_source <- list(result = local_data$assay2_import_result, samples = second_samples)
            second <- list(name = input$assay2_name,
                validation = import$validate_mapping(local_data$assay2_data, id_col(), second_samples),
                first = list(name = input$assay1_name, validation = first))
            # KIT-342 (F4): the check reads assay 2 through the preview with assay 1's ID column, not through the
            # import's reader; a problem there is a warning that does not turn the card red. DRAFT wording.
            if (!isTRUE(second$validation$valid)) {
                first$warnings <- c(first$warnings, paste0("Preview check of ", second$name, ": ",
                    paste(second$validation$errors, collapse = "; "), " The import itself is not blocked."))
                second <- NULL
            }
        }
        # KIT-417 (VAL-943, VAL-944; DRAFT wording): the columns a vendor reader left out of the samples, and the sample cells
        # read as missing, go to the card's warnings, or to its errors when the card is red.
        notice <- omicImportTextColumnLines(local_data$assay1_import_result, sample_columns(), samples_from_reader())
        if (!is.null(second_notice_source)) {
            notice <- c(notice, omicImportTextColumnLines(second_notice_source$result, second_notice_source$samples, FALSE,
                paste0(basename(local_data$assay2_file), ": ")))
        }
        if (length(notice)) {
            if (isTRUE(first$valid)) first$warnings <- c(first$warnings, notice) else first$errors <- c(first$errors, notice)
        }
        omicImportValidationSummary(first, import, second)
    })
    output$import_status <- shiny::renderUI(omicImportStatusDisplay(workflow_data, import$format_labels))

    askBeforeImport <- installReimportGuard(input, session, workflow_data, config) # G1-07
    shiny::observeEvent(input$process_import, {
        if (is.null(local_data$assay1_data) && !is.null(local_data$preview_error)) {
            shiny::showNotification(paste0("Nothing was imported: the chosen file could not be read (",
                sub("[[:space:].]*(\n.*)?$", "", cli::ansi_strip(iconv(local_data$preview_error, "UTF-8", "UTF-8", sub = "?"))), "). Choose another file."),
                type = "error", duration = NULL)
            return(invisible(NULL))
        }
        shiny::req(local_data$assay1_data)
        shiny::req(id_col())
        request <- list(assay1_name = input$assay1_name, assay1_data = local_data$assay1_data,
            assay1_file = local_data$assay1_file, assay2_file = local_data$assay2_file,
            assay2_name = input$assay2_name, vendor_format = input$vendor_format,
            detected_format = local_data$detected_format, id_col = id_col(), annotation_col = annotation_col(),
            sample_columns = sample_columns(), sanitize_names = input$sanitize_names, is_pattern = input$is_pattern,
            experiment_paths = experiment_paths, negative_handling = input$negative_handling,
            is_flag_col = local_data$assay1_import_result$is_flag_col,
            text_sample_columns = local_data$assay1_import_result$text_sample_columns,
            text_cells_read_as_missing = local_data$assay1_import_result$text_cells_read_as_missing)
        askBeforeImport(function(restart) processOmicImportFeatureTable(workflow_data, request, config, complete,
            beforeCommit = restart))
    })
    invisible(NULL)
}
