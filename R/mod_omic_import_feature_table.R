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
omicImportFeatureTablePreview <- function(path, config, format = NULL) {
    config$import$preview(path, import = config$import, format = format)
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

#' The value of the "(None)" choice of a column list: the browser cannot send an empty one.
#' @noRd
OMICS_IMPORT_NO_COLUMN <- "(none)"

#' A preview's name-column choices with "(None)" as `OMICS_IMPORT_NO_COLUMN`.
#' @noRd
omicImportNameChoices <- function(annotation) {
    choices <- annotation$choices
    selected <- annotation$selected
    none <- !is.null(names(choices)) & choices == ""
    if (any(none)) {
        choices[none] <- OMICS_IMPORT_NO_COLUMN
        if (!length(selected) || is.na(selected[[1L]]) || !nzchar(selected[[1L]])) selected <- OMICS_IMPORT_NO_COLUMN
    }
    list(choices = choices, selected = selected)
}

#' What a chosen file holds, to tell a corrected file under the same name from the one already read.
#' @noRd
omicImportFileSignature <- function(path) {
    if (is.null(path) || !file.exists(path)) return(NULL)
    paste(file.size(path), unname(tools::md5sum(path)))
}

#' A refusal as the page shows it: valid text, without the internal class name in brackets.
#' @noRd
omicImportShownMessage <- function(message) {
    omicsImportPrintable(gsub(" \\(trx_[a-z_]+\\)", "", message), 2000L)
}

#' A tag with the configured test id `key`, when the omic has one.
#' @noRd
omicImportTestid <- function(tag, import, key) {
    id <- unname(import$testids[key])
    if (is.na(id)) tag else testid(tag, id)
}

#' The feature-table panel's UI (the frame's `ui(ns, config)`): the action bar, the file import and column mapping
#' in one column, the result card beside it.
#' @param ns The frame's namespace function.
#' @param config An omic GUI configuration (`omicGuiConfig()`).
#' @noRd
omicImportFeatureTableUi <- function(ns, config) {
    import <- config$import
    process <- omicImportTestid(
        # Off from the start: the page is inserted after the server starts, so a message could not turn it off.
        shiny::actionButton(ns("process_import"), "Process Imported Data", class = "btn-success",
            icon = shiny::icon("check"), disabled = TRUE),
        import, "process"
    )
    shiny::tagList(
        omicActionBarUi(ns, main = process),
        shiny::fluidRow(
            shiny::column(7,
                omicImportFileHelp(config$shell$omic_type, ns("file_help")),
                omicImportFileSection(ns, import, omicImportUsesShinyFiles()),
                omicImportMappingSection(ns, import)),
            shiny::column(5, omicImportCardUi(ns, shiny::uiOutput(ns("import_status"))))
        )
    )
}

#' Which table the omic's import reads.
#' @param omic `lipidomics`, `metabolomics` or `transcriptomics`.
#' @noRd
omicImportFileHelp <- function(omic, id = NULL) {
    # P-3: what the reader reads, for all three omics. DRAFT WORDING FOR THE OWNER.
    file_types <- paste("The table can be an Excel workbook (.xlsx) or a text file separated by tabs, commas or",
        "semicolons. In a workbook, the first visible sheet with data is read. Parquet and old .xls files cannot be read.")
    if (identical(omic, "transcriptomics")) {
        return(omicImportFileHelpUi(id = id, paste("Use raw read counts (whole numbers), for example from featureCounts,",
            "HTSeq or STAR. Give one table with one row per gene, a column with the gene ID and one column of counts per",
            "sample, with the column names in the first row, not the separate output file of each sample. TPM, FPKM, CPM",
            "and log values cannot be used."), file_types))
    }
    one <- if (identical(omic, "lipidomics")) "lipid" else "metabolite"
    omicImportFileHelpUi(id = id,
        sprintf(paste("Your table needs one row per %s and one column per sample, column names in the first row, one",
            "column with a unique ID for each %s, and peak areas or heights that are not log-transformed."), one, one),
        file_types,
        paste("Import one or two files. Each file is one assay, for example positive and negative mode, or LC and GC.",
            "Both files must use the same sample column names and the same ID column name."))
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
                title = if (slot == "assay1") "Choose the data file" else "Choose the second data file", multiple = FALSE, icon = shiny::icon("file")),
            shiny::br(),
            shiny::verbatimTextOutput(outputId = ns(paste0(slot, "_path")), placeholder = TRUE),
            chooserPathInput(ns, paste0(slot, "_typed")), # KIT-380 (DRAFT)
            shiny::helpText("Files shown: .tsv, .tab, .txt, .csv, .xlsx.")
        )
    } else {
        shiny::tagList(
            shiny::fileInput(inputId = ns(paste0(slot, "_file_std")), label = NULL,
                accept = c(".tsv", ".tab", ".txt", ".csv", ".xlsx")),
            # Emptied on click, so that picking the same file name again reads the file again.
            shiny::tags$script(shiny::HTML(sprintf("$(document).on('click', '#%s', function() { this.value = ''; });",
                ns(paste0(slot, "_file_std"))))))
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
        omicImportAssayPanel(ns, import, "assay1", "Name for this table (used in file names)", import$assay_name, NULL,
            use_shiny_files),
        shiny::helpText("This name appears in all tables, figures and the report."),
        if (isTRUE(import$second_assay)) {
            shiny::tagList(
                omicImportAssayPanel(ns, import, "assay2",
                    "Name for this second file (needed when you add one, for example LCMS_Neg)", "",
                    "e.g., LCMS_Neg", use_shiny_files),
                # The usual link colour is too faint to read in the dark theme.
                shiny::tags$style("body.dark-mode .omics-remove-second a { color: #7fc4ff; }"),
                shiny::div(class = "omics-remove-second", shiny::uiOutput(ns("assay2_remove"))))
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
            shiny::checkboxInput(ns("exclude_norm"), "Exclude Vendor-Normalised Columns", value = TRUE),
            shiny::helpText("Excludes columns ending in _Norm, _Normalized, etc.")
        ),
        sanitize_names = shiny::tagList(
            omicImportTestid(
                shiny::checkboxInput(ns("sanitize_names"), "Simplify sample names (recommended)", value = TRUE),
                import, "sanitize_names"
            ),
            # M11 (owner 2026-12-09; draft wording): the default stays on.
            shiny::helpText(paste("Sample names are tidied so the analysis can use them: letters become lower case, spaces and",
                "punctuation become _, and names that start with a number get an x in front (50913 becomes x50913).",
                "Untick to keep names exactly as imported. A design file you import later must use the same names."))
        ),
        is_pattern = shiny::tagList(
            omicImportTestid(
                shiny::textInput(ns("is_pattern"), "Internal Standard Pattern (advanced)", value = "",
                    placeholder = "e.g., ^IS_|_d[0-9]+$|ISTD"),
                import, "is_pattern"
            ),
            shiny::helpText(paste("Finds internal standards by name. A starting pattern is filled in for the formats the",
                "app knows.")),
            shiny::uiOutput(ns("is_matches")),
            # KIT-260 (OD-2 (b)): what a match does, where it is matched, and that the match is case-sensitive.
            shiny::tags$details(shiny::tags$summary("How the pattern is used"),
                shiny::helpText(omicGuiItsdTexts()[["import_help"]]))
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
        # G1-02: why a chosen file was not read; it stays until another file is chosen.
        shiny::uiOutput(ns("read_error")),
        shiny::conditionalPanel(
            condition = paste0("output['", ns("file_loaded"), "']"),
            shiny::wellPanel(
                omicImportFormatPanel(ns, FALSE, shiny::uiOutput(ns("format_detection_status")), shiny::hr()),
                omicImportFormatPanel(ns, TRUE,
                    shiny::div(class = "alert alert-info", shiny::icon("edit"), shiny::strong(" Custom Format"),
                        shiny::br(), "Choose the columns from your file below."),
                    shiny::hr()),
                omicImportFormatPanel(ns, FALSE, omicImportColumnRow(
                    omicImportTestid(shiny::selectInput(ns(ids[["id_col"]]), import$id_label, choices = NULL),
                        import, "id_col"),
                    shiny::uiOutput(ns(outputs[["id_status"]])))),
                omicImportFormatPanel(ns, TRUE, omicImportColumnRow(
                    shiny::selectInput(ns(ids[["id_col_custom"]]), import$id_custom_label,
                        choices = c("Choose a column" = "")),
                    shiny::uiOutput(ns(outputs[["id_status_custom"]])))),
                omicImportFormatPanel(ns, FALSE, omicImportColumnRow(
                    omicImportTestid(shiny::selectInput(ns("annotation_col"), import$annotation_label,
                        choices = NULL), import, "annotation_col"),
                    shiny::uiOutput(ns("annotation_status")))),
                omicImportFormatPanel(ns, TRUE, omicImportColumnRow(
                    shiny::selectInput(ns("annotation_col_custom"), "Annotation Column (optional)",
                        choices = c("No annotation column" = "")),
                    shiny::uiOutput(ns("annotation_status_custom")))),
                omicImportFormatPanel(ns, TRUE,
                    shiny::textInput(ns("sample_cols_pattern"), "Sample Column Pattern (advanced)", value = "",
                        placeholder = "e.g., ^Sample_|_Rep[0-9]+$"),
                    shiny::helpText("Leave blank to auto-detect numeric columns as samples")),
                omicImportAuxInputs(ns, import),
                shiny::hr(),
                shiny::h5("Detected Sample Columns"),
                shiny::uiOutput(ns("sample_columns_display")),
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
        return(shiny::tags$div(class = "alert alert-warning", paste("This file's format was not recognised. Every column",
            "with numbers is taken as a sample, except the columns the app knows. Check the list below and untick",
            "columns such as m/z and retention time.")))
    }
    # These formats have no reader of their own yet: the list below needs checking. DRAFT wording.
    if (detected_format %in% c("progenesis", "xcms", "compound_discoverer")) {
        return(shiny::tags$div(class = "alert alert-warning", sprintf(paste("Detected format: %s. The app has no reader",
            "of its own for this format: every column with numbers is taken as a sample, except the columns the app",
            "knows. Check the list below and untick columns that are not samples, such as group counts or group",
            "averages."), labels[[detected_format]])))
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
#' @param samples The columns that Process imports as samples.
#' @noRd
omicImportCountsStatus <- function(data, id_col, name_col,
                                   samples = {
                                       others <- setdiff(names(data), c(id_col, name_col))
                                       others[!omicsCountNonSample(data, others)]
                                   }) {
    text <- samples[!vapply(data[samples], is.numeric, logical(1))]
    if (!length(samples)) {
        return(shiny::tags$div(class = "alert alert-danger",
            "No sample columns are left. A count table needs a gene ID column, a gene name column and one column of counts per sample."))
    }
    if (length(text)) {
        return(shiny::tags$div(class = "alert alert-danger", sprintf(
            paste("These sample columns hold text, so they cannot be read as counts: %s. Untick a column that is not a",
                "sample under the detected sample columns, or check the gene ID and gene name columns below."),
            paste(text, collapse = ", "))))
    }
    read <- sprintf("Read as: %s genes, %s samples. Gene ID column: %s.", format(nrow(data), big.mark = ","),
        format(length(samples), big.mark = ","), id_col)
    names_line <- if (!identical(name_col, OMICS_IMPORT_NO_COLUMN) && isTRUE(nzchar(name_col))) {
        sprintf("Gene name column: %s. Check that these are right.", name_col)
    } else if (!nzchar(proposeTrxGeneNameColumn(data, id_col))) {
        paste("No gene name column was found, so the gene IDs are used as names. If the table has one, choose it",
            "below.")
    } else {
        "No gene name column is chosen, so the gene IDs are used as names."
    }
    shiny::tags$div(class = "alert alert-success", paste(read, names_line))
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
    lines <- c(lines, omicImportNumberNoteLines(import_result$number_notes, samples, prefix))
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

#' The card's lines about how numbers are written: how the sample columns' commas or points that could also separate
#' thousands were read, numbers with a space or apostrophe between thousands, and left-out columns kept as text.
#' @param notes `omicsImportNumberNotes()`, or NULL. @param samples The sample columns in use.
#' @noRd
omicImportNumberNoteLines <- function(notes, samples, prefix = "") {
    if (!NROW(notes)) return(character())
    check <- function(kind, lead, read) {
        note <- notes[notes$kind == kind & notes$column %in% samples, , drop = FALSE]
        if (!nrow(note)) return(character())
        line <- sprintf("%s%s: %s in column %s is read as %s. Check that this is right.", prefix, lead,
            note$value[[1L]], note$column[[1L]], read(note$value[[1L]]))
        if (nrow(note) == 1L) return(line)
        paste0(line, " The same applies to: ", paste(note$column[-1L], collapse = ", "), ".")
    }
    spaced <- notes[notes$kind == "spaced", , drop = FALSE]
    unread <- notes[notes$kind == "unread", , drop = FALSE]
    c(check("grouped", "Commas are read as thousands marks", function(x) gsub(",", "", x, fixed = TRUE)),
        check("comma", "Numbers are read with a decimal comma", function(x) sub(",", ".", x, fixed = TRUE)),
        check("point", "Numbers are read with a decimal point", function(x) format(as.numeric(x), digits = 15L)),
        if (nrow(spaced)) {
            sprintf(paste("%sThese columns were not read as numbers, because a space or an apostrophe separates",
                "their thousands, for example \"%s\": %s. Save the table without thousands separators, then choose",
                "it again."), prefix, spaced$value[[1L]], paste(spaced$column, collapse = ", "))
        },
        if (nrow(unread)) {
            sprintf(paste("%sThese columns cannot be ticked as samples, because in a file separated by semicolons it",
                "is not clear whether the point in \"%s\" is a decimal mark or separates thousands: %s. If one is a",
                "sample, save the table with a point as the decimal mark and no thousands separators, then choose it",
                "again."), prefix, unread$value[[1L]], paste(unread$column, collapse = ", "))
        })
}

#' Why the table cannot be imported with these ticks: a mark that could be read either way was decided only by columns
#' that are not ticked as samples. `character()` when a ticked column decides it, or nothing has to be decided.
#' @param marks A reader's `number_marks`, or NULL.
#' @noRd
omicImportMarkRefusal <- function(marks, samples, prefix = "") {
    open <- which(marks$columns %in% samples)
    if (!length(open) || any(marks$by %in% samples)) return(character())
    named <- function(x) paste(sprintf("'%s'", omicsImportPrintable(x, 80L)), collapse = ", ")
    sprintf(paste("%sColumn %s holds \"%s\": it is not clear whether its mark is a decimal mark or separates",
        "thousands, because only columns that are not ticked as samples (%s) showed which. Save the table with a point",
        "as the decimal mark and no thousands separators, then choose it again."), prefix,
        named(marks$columns[[open[[1L]]]]), omicsImportPrintable(marks$value[[open[[1L]]]], 40L),
        named(utils::head(marks$by, 3L)))
}

#' The first assay's mapping validation, passed (with the omic's feature count and any warnings) or
#' failed (with its errors).
#' @noRd
omicImportValidationSummary <- function(validation, import, second = NULL) {
    if (validation$valid) {
        # KIT-342 (M10): the second assay is checked too and named; DRAFT wording. With one assay the lines are as before.
        counts <- shiny::tags$li(sprintf("%s: %d", import$validation_noun, validation$summary[[import$count_key]]))
        if (!is.null(second)) {
            counts <- lapply(list(second$first, second), function(one) shiny::tags$li(sprintf("%s, %s: %d",
                one$name, tolower(import$validation_noun), one$validation$summary[[import$count_key]])))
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

# The same sentence on the card and at Process (DRAFT).
OMIC_IMPORT_NO_SAMPLE_TEXT <- "No sample column is ticked. Tick at least one sample column."

# KIT-385 (DRAFT): the line under the finished-import boxes (all omics); the owner sets the final wording.
OMIC_IMPORT_NEXT_STEP_TEXT <- paste(
    "After the import, the next step is the Design tab.",
    "You import the data once; each later step has its own button."
)

#' The completed import's box: the imported files, format, assays and samples; NULL before the import completes.
#' @param files The imported files' names, when this session imported them.
#' @param pending Whether another file or selection has been chosen since (G3-13).
#' @param loaded Whether that file could be read.
#' @noRd
omicImportStatusDisplay <- function(workflow_data, labels = NULL, files = NULL, pending = FALSE, loaded = TRUE,
                                    changed = FALSE) {
    if (!identical(workflow_data$tab_status$setup_import, "complete")) return(NULL)
    # Changed settings: the card says the result is the earlier one; no box sends the user on.
    if (isTRUE(changed) && !isTRUE(pending)) return(NULL)
    log_info <- workflow_data$processing_log$setup_import
    if (is.null(log_info$n_samples)) return(NULL)
    samples <- sprintf("%d sample%s", log_info$n_samples, if (log_info$n_samples == 1L) "" else "s")
    named <- if (length(files)) omicsImportPrintable(paste(files, collapse = " and "))
    if (isTRUE(pending)) {
        return(shiny::tags$div(
            class = "alert alert-warning",
            sprintf("Imported so far: %s (%s). The file choice now on this page is not imported%s", named %||% "the earlier file",
                samples, if (isTRUE(loaded)) " yet. Press Process Imported Data." else ".")))
    }
    shiny::tags$div(
        class = "alert alert-success",
        shiny::icon("check-circle"),
        shiny::tags$strong(" Import Complete"),
        shiny::tags$br(),
        if (!is.null(named)) shiny::tagList(sprintf("Imported: %s", named), shiny::tags$br()),
        # KIT-342 (T34): the format's own label ("Count table"), not its internal code; DRAFT wording from the label.
        sprintf("Format: %s | Assays: %d | Samples: %d",
            if (log_info$detected_format %in% names(labels)) labels[[log_info$detected_format]] else toupper(log_info$detected_format),
            log_info$n_assays, log_info$n_samples),
        shiny::tags$br(),
        OMIC_IMPORT_NEXT_STEP_TEXT
    )
}

#' The red box of a file that could not be read (G1-02; draft wording for the owner).
#' @param slot `assay1` or `assay2`. @param file The file's name. @param reason A refusal of the app's own, or NULL.
#' @noRd
omicImportReadErrorText <- function(slot, file, reason = NULL) {
    file <- omicsImportPrintable(file)
    text <- if (identical(slot, "assay2")) {
        sprintf("Assay 2 was not read: %s. Choose another file, or remove it to import the first file only.", file)
    } else if (is.null(reason)) {
        sprintf(paste("This file was not read: %s. Nothing has been imported from it. Choose another file, or save this",
            "one again as tab-separated text (.tsv or .txt)."), file)
    } else {
        sprintf("This file was not read: %s. Nothing has been imported from it.", file)
    }
    c(text, reason)
}

#' The first assay's sample names that the second file lacks, and the second's that the first lacks, as the card's
#' errors and warnings (G2-17): the import uses the first file's sample names for both.
#' @noRd
omicImportSampleNameLines <- function(samples, second_data, second_samples, file1, file2) {
    missing <- setdiff(samples, names(second_data))
    extra <- setdiff(second_samples, samples)
    listed <- function(x) paste(x, collapse = ", ")
    list(
        errors = if (length(missing)) sprintf(paste("These samples are in %s but not in %s: %s. Rename the sample columns",
            "so that both files match, then load the file again. The import will stop until this is corrected."),
            file1, file2, listed(missing)) else character(),
        warnings = if (length(extra)) sprintf("These columns are in %s but not in %s and will not be imported as samples: %s.",
            file2, file1, listed(extra)) else character())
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
            showNotification("Sample names sanitised for R compatibility.", type = "message")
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
        showOmicsDesignDataPending(workflow_data, showNotification)
        removeNotification(working)
        complete()
        endSessionFilledOptions(workflow_data) # only a completed import: a failed one leaves the loaded options
        invisible(list(status = "success", payload = payload))
    }, error = function(error) {
        # G2-07: cell values in a message are made safe to show.
        message <- omicImportShownMessage(conditionMessage(error))
        logError(gsub("[{}]", "", paste("Error processing import:", message)))
        removeNotification(working)
        showNotification(paste("Error:", message), type = "error", duration = 10)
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

#' The internal standards each imported table holds: the rows the table itself marks (KIT-326), else the rows that
#' match the import's pattern in the annotation column, or in the ID column without one. NULL without either.
#' @return A named integer vector per assay, with the attribute `by` (`flag` or `pattern`).
#' @noRd
omicImportStandardCounts <- function(assays, mapping, config) {
    if (length(mapping$is_flag_ids)) {
        counts <- vapply(mapping$is_flag_ids, length, integer(1))
        return(structure(counts, by = "flag"))
    }
    pattern <- mapping$is_pattern
    if (!omicsImportScalarString(pattern)) return(NULL)
    column <- mapping$annotation_col %||% mapping[[1L]]
    counts <- vapply(assays, function(assay) {
        if (!column %in% names(assay)) return(0L)
        hit <- tryCatch(stringr::str_detect(as.character(assay[[column]]), pattern), error = function(error) NA)
        sum(hit, na.rm = TRUE)
    }, integer(1))
    structure(counts, by = "pattern")
}

#' What only the import itself can say, held for the card: the internal standards, the values missing or zero in
#' each table, and the notices that vanish from the corner of the screen.
#' @noRd
omicImportReadRecord <- function(payload, config, stamp) {
    samples <- payload$column_mapping$sample_columns
    zero_only <- identical(config$shell$omic_type, "transcriptomics")
    share <- vapply(payload$assays, function(assay) {
        values <- as.matrix(as.data.frame(assay)[, intersect(samples, names(assay)), drop = FALSE])
        if (!length(values) || !is.numeric(values)) return(NA_real_)
        100 * mean(if (zero_only) values %in% 0 else is.na(values) | values == 0)
    }, numeric(1))
    notes <- c(
        if (length(payload$zeros_as_missing)) sprintf("%s: %d zero value(s) read as missing (not detected).",
            names(payload$zeros_as_missing), payload$zeros_as_missing),
        if (length(payload$negative_as_missing)) sprintf("%s: %d negative value(s) set to missing.",
            names(payload$negative_as_missing$cells), payload$negative_as_missing$cells),
        if (isTRUE(payload$sanitized)) "Sample names were simplified at import.")
    list(stamp = stamp, standards = omicImportStandardCounts(payload$assays, payload$column_mapping, config),
        share = share[!is.na(share)], notes = notes)
}

#' What the card says was read from the imported file or files.
#' @param read `omicImportReadRecord()` of this session's import; NULL after a session load.
#' @noRd
omicImportFeatureTableFacts <- function(workflow_data, config, read = NULL) {
    mapping <- workflow_data$column_mapping
    if (is.null(mapping)) return(NULL)
    log <- workflow_data$processing_log$setup_import
    labels <- config$import$format_labels
    format <- log$detected_format
    features <- log[[config$import$count_key]]
    if (!identical(read$stamp, workflow_data$import_stamp)) read <- NULL
    standards <- read$standards
    share <- read$share
    transcriptomics <- identical(config$shell$omic_type, "transcriptomics")
    omicImportFactsUi(stats::setNames(list(
        if (length(format)) if (format %in% names(labels)) labels[[format]] else "Other table",
        if (length(features)) sprintf("%s: %s", names(features), format(features, big.mark = ",", trim = TRUE)),
        mapping[[1L]],
        mapping$annotation_col,
        omicImportSamplesFact(mapping$sample_columns),
        if (length(standards)) {
            sprintf("%s: %d %s", names(standards), standards,
                if (identical(attr(standards, "by"), "flag")) "rows marked by the table itself" else "rows match the pattern")
        },
        if (length(share)) sprintf("%s: %.1f %%%s", names(share), share,
            if (transcriptomics) " (normal for RNA-seq)" else ""),
        read$notes
    ), c("Format", paste(config$import$validation_noun, "per table"), "ID column", "Name column", "Samples",
        "Internal standards", if (transcriptomics) "Zero counts" else "Missing or zero values", "Notes")))
}

# ------------------------------------------------------------------------------------------------
# The server.
# ------------------------------------------------------------------------------------------------

#' Show or take away "Reading the file ..." while a file is read. It is drawn by the page's own script, so it is up
#' before the server starts reading.
#' @noRd
omicImportReading <- function(on) {
    shinyjs::runjs(if (on) {
        paste0("$('body').append('<div class=\\'omics-reading alert alert-info\\' style=\\'position: fixed; ",
            "right: 20px; bottom: 20px; z-index: 2000; max-width: 24em;\\'>Reading the file ... A large Excel ",
            "workbook can take a few minutes; a text file is much faster.</div>');")
    } else {
        "$('.omics-reading').remove();"
    })
}

#' Fills a text box from the file only while the box is as the page left it: what was typed by hand stays. Decided in
#' the browser, which also has what is typed while the file is read.
#' @noRd
omicImportFillText <- function(id, value) {
    shinyjs::runjs(sprintf(paste0(
        "(function(e, v){if(!e || e.value !== (e.dataset.filled || '')) return; e.value = v; e.dataset.filled = v;",
        " $(e).trigger('change');})(document.getElementById(%s), %s);"),
        jsonlite::toJSON(id, auto_unbox = TRUE), jsonlite::toJSON(value, auto_unbox = TRUE)))
}

#' Locks column lists while a file is read: a column chosen then would be put back without a word when the read's
#' names and choices arrive. Each list opens again with that update.
#' @noRd
omicImportLockLists <- function(ids) {
    shinyjs::runjs(sprintf(paste0(
        "%s.forEach(function(id){var e=document.getElementById(id); if(!e || !e.selectize) return;",
        " e.selectize.disable(); $(e).one('shiny:updateinput', function(){e.selectize.enable();});});"),
        jsonlite::toJSON(ids)))
}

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
        assay1_shown = NULL, assay2_shown = NULL, assay1_error = NULL, assay2_error = NULL, unticked = character(),
        imported_files = NULL, ticked_extra = character(), reads = 0L, choice = 0L,
        imported_choice = NULL, assay1_signature = NULL, assay2_signature = NULL, refused = NULL, read_facts = NULL,
        imported_settings = NULL)
    slots <- if (isTRUE(import$second_assay)) c("assay1", "assay2") else "assay1"

    # G1-02: nothing of an earlier file stays when a file cannot be read.
    clear_first <- function() {
        for (name in c("assay1_file", "assay1_data", "assay1_import_result", "detected_format", "format_confidence",
            "all_headers")) local_data[[name]] <- NULL
        shiny::updateSelectInput(session, ids[["id_col"]], choices = character(), selected = character())
        shiny::updateSelectInput(session, "annotation_col", choices = character(), selected = character())
        omicImportFillText(session$ns("is_pattern"), "")
        custom_choices(character())
    }
    # The custom format's two column lists hold the file's column names; a column already chosen stays chosen.
    custom_choices <- function(headers) {
        keep <- function(id) {
            chosen <- shiny::isolate(input[[id]])
            if (length(chosen) == 1L && chosen %in% headers) chosen else ""
        }
        shiny::updateSelectInput(session, ids[["id_col_custom"]], choices = c("Choose a column" = "", headers),
            selected = keep(ids[["id_col_custom"]]))
        shiny::updateSelectInput(session, "annotation_col_custom", choices = c("No annotation column" = "", headers),
            selected = keep("annotation_col_custom"))
    }
    # The recognised format's lists: a column the user chose by hand stays chosen while the file read has it. A choice
    # is the user's when the browser reports a value no read sent (`sent`: those not yet reported back); an emptied
    # list reports nothing, so the value the server holds is never compared with what was last sent.
    sent <- list()
    hand <- list()
    lapply(c(ids[["id_col"]], "annotation_col"), function(id) shiny::observeEvent(input[[id]], {
        chosen <- input[[id]]
        if (length(chosen) != 1L || !nzchar(chosen)) return()
        echo <- match(chosen, sent[[id]])
        hand[[id]] <<- if (is.na(echo)) chosen
        sent[[id]] <<- if (is.na(echo)) character() else sent[[id]][-seq_len(echo)]
    }))
    list_choice <- function(id, label, choices, selected) {
        offered <- as.character(unlist(choices, use.names = FALSE))
        # What the browser will show: with no `selected` the first name, with an empty one nothing.
        detected <- if (is.null(selected)) offered[1L] else as.character(unlist(selected, use.names = FALSE))[1L]
        named <- !is.na(detected) && nzchar(detected)
        kept <- hand[[id]]
        if (!is.null(kept)) {
            if (kept %in% offered) return(kept)
            hand[[id]] <<- NULL
            shown <- function(x) if (identical(x, OMICS_IMPORT_NO_COLUMN)) "no column" else sprintf('"%s"', x)
            gone <- sprintf("this file has no column %s, which you had chosen.", shown(kept))
            shiny::showNotification(if (named) sprintf("%s is now %s: %s", label, shown(detected), gone) else
                sprintf("%s: %s Choose one from the list.", label, gone), type = "warning", duration = 30)
        }
        if (named) sent[[id]] <<- c(sent[[id]], detected)
        selected
    }
    # G2-07: the app's own refusals are shown; a reader's raw text goes neither into the page nor into the log.
    read_failed <- function(slot, path, error) {
        name <- local_data[[paste0(slot, "_shown")]]
        reason <- if (inherits(error, "omics_import_unreadable")) {
            gsub(basename(path), omicsImportPrintable(name), conditionMessage(error), fixed = TRUE)
        }
        local_data[[paste0(slot, "_error")]] <- omicImportReadErrorText(slot, name, reason)
        logger::log_error(gsub("[{}]", "", sprintf("A file was not read (%s): %s", paste(slot, class(error)[[1L]]),
            omicsImportPrintable(name))))
    }
    load_preview <- function() {
        on.exit(omicImportReading(FALSE), add = TRUE)
        omicImportReading(TRUE)
        shiny::req(local_data$assay1_file)
        # Both reading paths send every list anew: the new names, or none after a file that was not read.
        lists <- c(ids[["id_col"]], "annotation_col")
        omicImportLockLists(session$ns(c(lists, ids[["id_col_custom"]], "annotation_col_custom")))
        path <- local_data$assay1_file
        local_data$assay1_error <- NULL
        local_data$unticked <- character()
        local_data$ticked_extra <- character()
        local_data$reads <- shiny::isolate(local_data$reads) + 1L
        local_data$assay1_signature <- omicImportFileSignature(path)
        tryCatch({
            preview <- omicImportFeatureTablePreview(path, config, shiny::isolate(input$vendor_format))
            local_data$all_headers <- preview$headers
            custom_choices(preview$headers)
            local_data$detected_format <- preview$detected_format
            local_data$format_confidence <- preview$format_confidence
            local_data$assay1_import_result <- preview$import_result
            local_data$assay1_data <- preview$assay_data
            shiny::updateSelectInput(session, ids[["id_col"]], choices = preview$updates$id$choices,
                selected = list_choice(ids[["id_col"]], import$id_label, preview$updates$id$choices,
                    preview$updates$id$selected))
            names_choice <- omicImportNameChoices(preview$updates$annotation)
            shiny::updateSelectInput(session, "annotation_col", choices = names_choice$choices,
                selected = list_choice("annotation_col", import$annotation_label, names_choice$choices,
                    names_choice$selected))
            if (!is.null(preview$updates$is_pattern)) {
                omicImportFillText(session$ns("is_pattern"), preview$updates$is_pattern)
            }
            logger::log_info(sprintf("Imported assay 1: %d rows, %d columns, format: %s",
                nrow(preview$assay_data), ncol(preview$assay_data), preview$detected_format))
        }, error = function(error) {
            read_failed("assay1", path, error)
            clear_first()
        })
    }
    # KIT-342 (M10): the second assay is read for the check only; the import itself reads the file as before.
    load_second_preview <- function() {
        on.exit(omicImportReading(FALSE), add = TRUE)
        omicImportReading(TRUE)
        path <- local_data$assay2_file
        local_data$assay2_error <- NULL
        local_data$assay2_data <- NULL
        local_data$assay2_import_result <- NULL
        local_data$assay2_signature <- omicImportFileSignature(path)
        tryCatch({
            preview <- omicImportFeatureTablePreview(path, config, shiny::isolate(input$vendor_format))
            local_data$assay2_data <- preview$assay_data
            local_data$assay2_import_result <- preview$import_result
        }, error = function(error) read_failed("assay2", path, error))
    }
    # G1-11: a second file without a name is named after the file.
    name_second <- function() {
        name <- gsub("[^A-Za-z0-9_-]+", "_", tools::file_path_sans_ext(local_data$assay2_shown))
        omicImportFillText(session$ns("assay2_name"), name)
    }
    select_file <- function(slot, path, shown = basename(path)) {
        # KIT-342 (T33): the file list's root "/" gave "//home/..."; a Windows path is left as it is.
        if (identical(.Platform$OS.type, "unix")) path <- sub("^/{2,}", "/", path)
        local_data[[paste0(slot, "_file")]] <- path
        local_data[[paste0(slot, "_shown")]] <- shown
        local_data$choice <- shiny::isolate(local_data$choice) + 1L
        local_data$refused <- NULL
        omicImportCloseFileHelp(session)
        output[[paste0(slot, "_path")]] <- shiny::renderText(omicsImportPrintable(path))
        # KIT-380: the path box shows the chosen file, whichever way it was chosen.
        if (omicImportUsesShinyFiles()) shiny::updateTextInput(session, paste0(slot, "_typed"), value = path)
        if (identical(slot, "assay1")) {
            load_preview()
        } else {
            name_second()
            load_second_preview()
        }
    }
    for (slot in slots) output[[paste0(slot, "_path")]] <- shiny::renderText("No file chosen yet")
    # The desktop window's choice is emptied after it is taken, so that picking the same file again is a new choice.
    forget_choice <- function(slot) {
        if (omicImportUsesShinyFiles()) {
            shinyjs::runjs(sprintf("Shiny.setInputValue('%s', null);", session$ns(paste0(slot, "_file"))))
        }
    }
    unchanged <- function(slot) {
        path <- local_data[[paste0(slot, "_file")]]
        is.null(path) || identical(omicImportFileSignature(path), local_data[[paste0(slot, "_signature")]])
    }
    # The page empties a file input whose upload failed: the file chosen before must not stay as this slot's file.
    drop_file <- function(slot) {
        if (is.null(local_data[[paste0(slot, "_file")]])) return()
        if (identical(slot, "assay1")) {
            clear_first()
        } else {
            for (name in c("assay2_file", "assay2_data", "assay2_import_result", "assay2_error")) local_data[[name]] <- NULL
        }
        local_data[[paste0(slot, "_shown")]] <- NULL
        local_data$choice <- shiny::isolate(local_data$choice) + 1L
        output[[paste0(slot, "_path")]] <- shiny::renderText("No file chosen yet")
    }
    remove_second <- function() {
        for (name in c("assay2_file", "assay2_shown", "assay2_data", "assay2_import_result", "assay2_error")) {
            local_data[[name]] <- NULL
        }
        local_data$choice <- shiny::isolate(local_data$choice) + 1L
        forget_choice("assay2")
        output$assay2_path <- shiny::renderText("No file chosen yet")
        # The next second file names the box again.
        shinyjs::runjs(sprintf("var e=document.getElementById('%s'); if(e) delete e.dataset.filled;",
            session$ns("assay2_name")))
        shiny::updateTextInput(session, "assay2_name", value = "")
        if (omicImportUsesShinyFiles()) shiny::updateTextInput(session, "assay2_typed", value = "") else shinyjs::reset("assay2_file_std")
    }
    shiny::observeEvent(input$remove_assay2, remove_second())
    output$assay2_remove <- shiny::renderUI({
        shiny::req(local_data$assay2_file)
        shiny::actionLink(session$ns("remove_assay2"), "Remove second file")
    })
    # G1-03: a format that was not recognised is read with the chosen format's reader, so a new choice reads it again.
    shiny::observeEvent(input$vendor_format, {
        if (identical(local_data$detected_format, "unknown")) load_preview()
    }, ignoreInit = TRUE)

    if (omicImportUsesShinyFiles()) {
        # KIT-380: the user's home folder leads the default places.
        if (is.null(volumes)) volumes <- chooserVolumesWithHome(logTimedDriveListing("omicImportFeatureTable", shinyFiles::getVolumes()()))
        for (slot in slots) local({
            slot <- slot
            file_id <- paste0(slot, "_file")
            # KIT-380: a typed or pasted path goes through the same setter a Browse selection does.
            registerChooserTypedPath(input, session, paste0(slot, "_typed"), "file",
                c("tsv", "tab", "txt", "csv", "xlsx"),
                current = function() if (unchanged(slot)) local_data[[paste0(slot, "_file")]],
                accept = function(path) {
                    select_file(slot, path)
                    forget_choice(slot)
                })
            shinyFiles::shinyFileChoose(omicImportFlatModalInput(input), file_id, roots = volumes, session = session,
                filetypes = c("tsv", "tab", "txt", "csv", "xlsx"))
            shiny::observeEvent(input[[file_id]], {
                chosen <- input[[file_id]]
                if (is.null(chosen) || is.integer(chosen)) return()
                tryCatch({
                    files <- shinyFiles::parseFilePaths(volumes, chosen)
                    if (nrow(files) > 0) {
                        select_file(slot, as.character(files$datapath[1]))
                        forget_choice(slot)
                    }
                }, error = function(error) {
                    logger::log_error(gsub("[{}]", "", paste("Error parsing file path:", omicsImportPrintable(conditionMessage(error)))))
                })
            })
        })
    } else {
        for (slot in slots) local({
            slot <- slot
            shiny::observeEvent(input[[paste0(slot, "_file_std")]], {
                chosen <- input[[paste0(slot, "_file_std")]]
                path <- omicImportStandardFilePath(chosen)
                if (!is.null(path)) return(select_file(slot, path, as.character(chosen$name[1] %||% basename(path))))
                drop_file(slot)
            }, ignoreNULL = FALSE, ignoreInit = TRUE)
        })
    }

    id_col <- shiny::reactive(resolveOmicsImportColumn(names(local_data$assay1_data), input$vendor_format,
        input[[ids[["id_col"]]]], input[[ids[["id_col_custom"]]]]))
    selected_names <- shiny::reactive(if (identical(input$annotation_col, OMICS_IMPORT_NO_COLUMN)) "" else input$annotation_col)
    annotation_col <- shiny::reactive(resolveOmicsImportColumn(names(local_data$assay1_data),
        input$vendor_format, selected_names(), input$annotation_col_custom))
    # The columns that would be imported as samples, before the user's unticking. For a count table: every column but
    # the id, the name and the known non-sample columns, as chosen now.
    counts <- identical(config$shell$omic_type, "transcriptomics")
    candidate_columns <- shiny::reactive({
        shiny::req(local_data$assay1_data)
        if (counts) {
            others <- setdiff(names(local_data$assay1_data), c(id_col(), annotation_col()))
            return(others[!omicsCountNonSample(local_data$assay1_data, others)])
        }
        # The chosen ID and name columns are never samples.
        setdiff(resolveOmicsImportSampleColumns(local_data$assay1_data, input$vendor_format, input$sample_cols_pattern,
            local_data$assay1_import_result, if (isTRUE(input$exclude_norm)) OMICS_IMPORT_NORMALISED_COLUMNS),
            c(id_col(), annotation_col()))
    })
    # Number columns left out by their names: listed unticked, so that a sample called like one can be ticked.
    left_out_columns <- shiny::reactive({
        shiny::req(local_data$assay1_data)
        table <- local_data$assay1_data
        numbers <- names(table)[vapply(table, is.numeric, logical(1))]
        setdiff(numbers, c(candidate_columns(), id_col(), annotation_col()))
    })
    sample_columns <- shiny::reactive({
        chosen <- setdiff(candidate_columns(), local_data$unticked)
        added <- intersect(left_out_columns(), local_data$ticked_extra)
        if (length(added)) intersect(names(local_data$assay1_data), c(chosen, added)) else chosen
    })
    # The boxes are drawn again whenever the table or a column choice changes, and the page's answer to an earlier
    # drawing can arrive after that: the answer carries the drawing it comes from, and it speaks only for the columns
    # that drawing offered.
    drawing <- new.env(parent = emptyenv())
    current_drawing <- function() {
        sent <- shiny::isolate(input$tick_drawing)
        is.null(sent) || identical(as.character(sent), drawing$id)
    }
    shiny::observeEvent(input$sample_tick, {
        if (!current_drawing()) return()
        offered <- drawing$columns %||% shiny::isolate(candidate_columns())
        local_data$unticked <- union(setdiff(local_data$unticked, offered), setdiff(offered, input$sample_tick))
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
    shiny::observeEvent(input$extra_tick, {
        if (!current_drawing()) return()
        offered <- drawing$extra %||% shiny::isolate(left_out_columns())
        local_data$ticked_extra <- union(setdiff(local_data$ticked_extra, offered), as.character(input$extra_tick))
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
    # What the boxes on the page say, when they have been drawn.
    boxes_differ <- function() {
        sent <- names(input)
        current_drawing() && (("sample_tick" %in% sent && !setequal(as.character(input$sample_tick),
            setdiff(candidate_columns(), local_data$unticked))) ||
            ("extra_tick" %in% sent && length(left_out_columns()) > 0L &&
                !setequal(as.character(input$extra_tick), intersect(left_out_columns(), local_data$ticked_extra))))
    }

    # KIT-417: whether the first file's sample columns are the reader's (not a custom pattern that selected columns).
    samples_from_reader <- shiny::reactive({
        shiny::req(local_data$assay1_data)
        !(identical(input$vendor_format, "custom") && isTRUE(nzchar(input$sample_cols_pattern)) &&
            isTRUE(tryCatch(any(grepl(input$sample_cols_pattern, names(local_data$assay1_data), ignore.case = TRUE)),
                error = function(e) FALSE, warning = function(w) FALSE)))
    })

    output$file_loaded <- shiny::reactive(!is.null(local_data$assay1_data))
    shiny::outputOptions(output, "file_loaded", suspendWhenHidden = FALSE)
    output$format_detection_status <- shiny::renderUI({
        shiny::req(local_data$detected_format)
        if (identical(local_data$detected_format, "trx_counts")) {
            shiny::req(local_data$assay1_data, input[[ids[["id_col"]]]])
            return(omicImportCountsStatus(local_data$assay1_data, input[[ids[["id_col"]]]], input$annotation_col,
                sample_columns()))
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
        omicImportColumnStatus(local_data$assay1_data, selected_names(), import$status_modes$annotation)
    })
    output$sample_columns_display <- shiny::renderUI({
        shiny::req(local_data$assay1_data)
        candidates <- candidate_columns()
        selected <- setdiff(candidates, shiny::isolate(local_data$unticked))
        added <- left_out_columns()
        others <- setdiff(names(local_data$assay1_data), c(candidates, added))
        pattern <- if (identical(input$vendor_format, "custom")) input$sample_cols_pattern
        unmatched <- isTRUE(nzchar(pattern)) && !any(tryCatch(
            grepl(pattern, names(local_data$assay1_data), ignore.case = TRUE), error = function(e) FALSE))
        drawing$columns <- candidates
        drawing$extra <- added
        # Named after what is drawn, so the same page is the same text.
        drawing$id <- substr(rlang::hash(list(local_data$reads, candidates, added)), 1L, 12L)
        shiny::tagList(
            # Sent with the boxes' own values, so the server knows which drawing they come from.
            shiny::div(style = "display: none;",
                shiny::textInput(session$ns("tick_drawing"), NULL, value = drawing$id)),
            if (unmatched) shiny::div(class = "alert alert-warning", "No column name matches this pattern."),
            shiny::p(shiny::textOutput(session$ns("sample_count"), inline = TRUE)),
            # `data-read` makes the boxes be drawn again after every read, also when the list itself is the same.
            shiny::div(style = "max-height: 220px; overflow-y: auto;", "data-read" = local_data$reads,
                shiny::checkboxGroupInput(session$ns("sample_tick"), NULL, choices = candidates, selected = selected),
                if (length(added)) shiny::tagList(
                    shiny::p("Number columns left out because of their names. Tick one that is a sample:"),
                    shiny::checkboxGroupInput(session$ns("extra_tick"), NULL, choices = added,
                        selected = intersect(added, shiny::isolate(local_data$ticked_extra))))),
            if (length(others)) shiny::p(sprintf("Not used as samples: %s.", omicsImportPrintable(
                paste(others, collapse = ", "), 4000L))))
    })
    output$sample_count <- shiny::renderText({
        n <- length(sample_columns())
        sprintf("%d sample column%s will be imported. Untick any column that is not a sample, for example group averages.",
            n, if (n == 1L) "" else "s")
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
    output$read_error <- shiny::renderUI({
        boxes <- Filter(Negate(is.null), list(local_data$assay1_error, local_data$assay2_error))
        lapply(boxes, function(lines) shiny::div(class = "alert alert-danger", lapply(lines, shiny::p)))
    })
    # A column that is not a ticked sample never decides how the samples' numbers are read.
    mark_refusals <- function() {
        c(omicImportMarkRefusal(local_data$assay1_import_result$number_marks, sample_columns()),
            if (!is.null(local_data$assay2_data)) {
                omicImportMarkRefusal(local_data$assay2_import_result$number_marks, sample_columns(),
                    paste0(local_data$assay2_shown, ": "))
            })
    }
    checked <- shiny::reactive({
        shiny::req(local_data$assay1_data)
        shiny::req(id_col())
        # As Process will hold them: identifiers as written.
        as_written <- function(table, path) omicsImportIdsAsWritten(table, path, c(id_col(), annotation_col()))
        first <- import$validate_mapping(as_written(local_data$assay1_data, local_data$assay1_file), id_col(),
            sample_columns())
        second <- NULL
        second_notice_source <- NULL
        errors <- character()
        warnings <- character()
        if (counts) {
            name <- annotation_col()
            if (is.null(name) || !nzchar(name)) {
                warnings <- "No gene-name column is chosen. Your gene IDs will be used as names."
            } else if (!identical(name, id_col()) && name %in% names(local_data$assay1_data) &&
                !tolower(name) %in% OMICS_GENE_ID_NAMES &&
                !trxColumnHoldsText(local_data$assay1_data[[name]]) &&
                # An entirely empty column is not numbers.
                any(nzchar(trimws(stats::na.omit(local_data$assay1_data[[name]])))) &&
                all(omicsImportNumberCells(stats::na.omit(local_data$assay1_data[[name]])))) {
                # A column left out of the samples by its name has to be ticked too.
                warnings <- sprintf(paste("%s holds numbers and looks like a sample. Choose the column with gene names.",
                    "If it is a sample, choose \"(None)\" as the gene name column%s."), omicsImportPrintable(name),
                    if (omicsNonSampleColumns(name, "counts")) {
                        " and tick it under \"Number columns left out because of their names\""
                    } else "")
            }
        }
        # G2-17: the second file is checked as the import checks it.
        if (isTRUE(import$second_assay) && !is.null(local_data$assay2_file)) {
            if (!isTRUE(nzchar(input$assay2_name))) errors <- OMICS_IMPORT_SECOND_UNNAMED
            if (!is.null(local_data$assay2_error)) errors <- c(errors, local_data$assay2_error[[1L]])
        }
        if (isTRUE(import$second_assay) && !is.null(local_data$assay2_data) && isTRUE(nzchar(input$assay2_name))) {
            second_samples <- setdiff(resolveOmicsImportSampleColumns(local_data$assay2_data, input$vendor_format,
                input$sample_cols_pattern, local_data$assay2_import_result,
                if (isTRUE(input$exclude_norm)) OMICS_IMPORT_NORMALISED_COLUMNS), c(id_col(), annotation_col()))
            second_notice_source <- list(result = local_data$assay2_import_result, samples = second_samples)
            names_check <- omicImportSampleNameLines(sample_columns(), local_data$assay2_data, second_samples,
                omicsImportPrintable(local_data$assay1_shown), omicsImportPrintable(local_data$assay2_shown))
            # With names missing, the box above says why; the second file is checked once they match.
            validation <- if (!length(names_check$errors)) {
                import$validate_mapping(as_written(local_data$assay2_data, local_data$assay2_file), id_col(),
                    sample_columns())
            }
            errors <- c(errors, names_check$errors,
                if (!is.null(validation) && !isTRUE(validation$valid)) paste0(input$assay2_name, ": ", validation$errors))
            warnings <- c(warnings, names_check$warnings)
            if (isTRUE(validation$valid)) {
                second <- list(name = input$assay2_name, validation = validation,
                    first = list(name = input$assay1_name, validation = first))
            }
        }
        # KIT-417 (VAL-943, VAL-944; DRAFT wording): the columns a vendor reader left out of the samples, and the sample cells
        # read as missing, go to the card's warnings, or to its errors when the card is red.
        refused <- mark_refusals()
        # A stopped import does not also say how a number "is read": nothing is.
        stated <- function(result) {
            if (length(refused)) {
                result$number_notes <- result$number_notes[result$number_notes$kind %in% c("spaced", "unread"), ]
            }
            result
        }
        notice <- omicImportTextColumnLines(stated(local_data$assay1_import_result), sample_columns(),
            samples_from_reader())
        if (!is.null(second_notice_source)) {
            notice <- c(notice, omicImportTextColumnLines(stated(second_notice_source$result), second_notice_source$samples, FALSE,
                paste0(local_data$assay2_shown, ": ")))
        }
        # Which sheet of a workbook the table comes from.
        for (slot in slots) {
            sheet <- omicsImportSheetNote(local_data[[paste0(slot, "_file")]])
            if (length(sheet)) notice <- c(notice, paste0(local_data[[paste0(slot, "_shown")]], ": ", sheet))
        }
        # The import's own check, without writing anything: the card is red whenever Process would refuse.
        if (isTRUE(first$valid) && !length(errors) && !is.null(input$assay1_name)) {
            request <- import_request(list())
            request$assay2_data <- local_data$assay2_data
            errors <- tryCatch({
                suppressMessages(suppressWarnings(import$process(request, config)))
                character()
            }, error = function(e) omicImportShownMessage(conditionMessage(e)))
        }
        if (!length(sample_columns())) first$errors <- OMIC_IMPORT_NO_SAMPLE_TEXT
        first$errors <- c(first$errors, errors)
        first$valid <- isTRUE(first$valid) && !length(errors)
        first$warnings <- c(first$warnings, warnings)
        ordinal <- if (counts) setdiff(omicsOrdinalColumn(local_data$assay1_data), c(sample_columns(), id_col()))
        if (length(ordinal)) {
            first$warnings <- c(first$warnings, sprintf(
                "Column %s only numbers the rows, so it is not ticked as a sample. Tick it if it is one.",
                omicsImportPrintable(ordinal)))
        }
        if (length(refused)) {
            first$errors <- c(first$errors, refused)
            first$valid <- FALSE
        }
        if (length(notice)) {
            notice <- omicsImportPrintable(notice)
            if (first$valid) first$warnings <- c(first$warnings, notice) else first$errors <- c(first$errors, notice)
        }
        list(valid = isTRUE(first$valid), first = first, second = second)
    })
    output$validation_summary <- shiny::renderUI({
        result <- checked()
        omicImportValidationSummary(result$first, import, result$second)
    })
    # FALSE only where the page shows "Validation Failed"; a check that has not run says nothing.
    invalid <- function() isFALSE(tryCatch(checked()$valid, error = function(error) NULL))
    # Data opened from a session is not what this window's import read. Where the session brought its own record, the
    # card describes that; where it did not, the record still there is the earlier import's and is not shown.
    import_owner <- shiny::reactiveVal(NULL)
    import_time <- shiny::reactiveVal(NULL)
    earlier_record <- function() {
        !is.null(import_time()) && !identical(workflow_data$state_manager, import_owner()) &&
            identical(workflow_data$processing_log$setup_import$timestamp, import_time())
    }
    opened <- function() {
        if (identical(workflow_data$state_manager, import_owner())) return()
        for (name in c("read_facts", "imported_files", "imported_choice", "imported_settings")) local_data[[name]] <- NULL
    }
    shiny::observeEvent(workflow_data$native_session_restored, opened())
    shiny::observeEvent(workflow_data$session_reloaded, opened())
    output$import_status <- shiny::renderUI(if (!earlier_record()) omicImportStatusDisplay(workflow_data, import$format_labels,
        local_data$imported_files,
        !is.null(local_data$imported_choice) && local_data$choice != local_data$imported_choice,
        !is.null(local_data$assay1_data) && is.null(local_data$assay2_error) && !invalid() && !length(refusal()),
        isTRUE(workflow_data$page_states$setup_import_changed)))
    # G1-02: Process stays off until a table is loaded; the sentence in the bar says why.
    process_reason <- function() {
        busy <- workflowDaBusyText(workflowSessionRunningStep(session))
        if (!is.null(busy)) return(busy)
        if (is.null(local_data$assay1_data)) return(local_data$assay1_error[[1L]] %||% "Choose a data file first.")
        if (!isTRUE(nzchar(id_col()))) return(if (identical(input$vendor_format, "custom")) "Type or choose the ID column first." else
            "Choose the ID column first.")
        if (!length(sample_columns())) return(OMIC_IMPORT_NO_SAMPLE_TEXT)
        if (invalid()) "Correct what 'Validation Failed' lists on this page first."
    }
    process_off <- registerOmicAction(session, "process_import", process_reason, "Process Imported Data", output)
    pending <- shiny::reactive(!is.null(local_data$imported_choice) && local_data$choice != local_data$imported_choice)
    imported <- shiny::reactive(identical(workflow_data$tab_status$setup_import, "complete"))
    settings <- function() {
        list(id_col(), annotation_col(), sample_columns(), input$vendor_format, isTRUE(input$sanitize_names),
            input$is_pattern, input$negative_handling, input$assay1_name, input$assay2_name)
    }
    changed <- shiny::reactive(imported() && (pending() || (!is.null(local_data$imported_settings) &&
        !is.null(local_data$assay1_data) && !identical(local_data$imported_settings, settings()))))
    counted <- function() {
        if (earlier_record()) return(NULL)
        log <- workflow_data$processing_log$setup_import
        features <- log[[import$count_key]]
        if (!length(features)) return(NULL)
        number <- format(features, big.mark = ",", trim = TRUE)
        if (length(features) > 1L) number <- paste(sprintf("%s: %s", names(features), number), collapse = " and ")
        sprintf("%s %s in %d sample%s", number, tolower(import$validation_noun),
            log$n_samples, if (log$n_samples == 1L) "" else "s")
    }
    refusal <- function() local_data$refused %||% local_data$assay1_error[[1L]]
    registerOmicImportPage(output, workflow_data, shiny::reactive(list(
        state = omicImportPageState(FALSE, refusal(), imported() && !changed(), process_off()),
        changed = changed(), button = "Process Imported Data", chosen = !is.null(local_data$assay1_data),
        done_text = "The result is below.")))
    output$card_head <- shiny::renderUI({
        if (length(refusal())) return(omicImportCardHead("Not done", refusal()))
        if (changed()) return(omicImportCardHead("Out of date", "The result below is of the earlier import."))
        if (imported()) return(omicImportCardHead(paste(c("Import done", counted()), collapse = ": ")))
        omicImportCardHead("No result yet", "Choose your file, check the columns, then press Process Imported Data.")
    })
    output$card_facts <- shiny::renderUI({
        if (!identical(workflow_data$tab_status$setup_import, "complete") || earlier_record()) return(NULL)
        omicImportFeatureTableFacts(workflow_data, config, local_data$read_facts)
    })
    output$is_matches <- shiny::renderUI({
        shiny::req(local_data$assay1_data)
        tables <- stats::setNames(list(local_data$assay1_data), input$assay1_name %||% "First file")
        if (!is.null(local_data$assay2_data)) tables[[input$assay2_name %||% "Second file"]] <- local_data$assay2_data
        name <- annotation_col()
        counts <- omicImportStandardCounts(tables, list(id_col(),
            annotation_col = if (length(name) == 1L && nzchar(name)) name, is_pattern = input$is_pattern), config)
        if (length(counts)) shiny::helpText(paste(sprintf("%s: %d rows match the pattern.", names(counts), counts),
            collapse = " "))
    })

    import_request <- function(paths) {
        list(assay1_name = input$assay1_name, assay1_data = local_data$assay1_data,
            assay1_file = local_data$assay1_file, assay2_file = local_data$assay2_file,
            assay2_name = input$assay2_name, vendor_format = input$vendor_format,
            detected_format = local_data$detected_format, id_col = id_col(), annotation_col = annotation_col(),
            sample_columns = sample_columns(), sanitize_names = input$sanitize_names, is_pattern = input$is_pattern,
            experiment_paths = paths, negative_handling = input$negative_handling,
            excluded_columns = local_data$unticked, included_columns = local_data$ticked_extra,
            is_flag_col = local_data$assay1_import_result$is_flag_col,
            text_sample_columns = local_data$assay1_import_result$text_sample_columns,
            text_cells_read_as_missing = local_data$assay1_import_result$text_cells_read_as_missing)
    }
    askBeforeImport <- installReimportGuard(input, session, workflow_data, config, # G1-07, G1-41
        resultsDir = experiment_paths$results_dir)
    shiny::observeEvent(input$process_import, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        stop_with <- function(text) {
            local_data$refused <- text
            shiny::showNotification(text, type = "error", duration = NULL)
        }
        # Process never does nothing without saying why.
        if (is.null(local_data$assay1_data)) return(stop_with("Choose a file first."))
        if (!isTRUE(nzchar(id_col()))) return(stop_with(if (identical(input$vendor_format, "custom")) "Type or choose the ID column first." else
            "Choose the ID column first."))
        # A file changed on disk since it was read is read again first, and nothing is imported yet.
        changed <- Filter(Negate(unchanged), slots)
        # A file that is gone cannot be read again: the page keeps what it has and nothing is imported.
        gone <- Filter(function(slot) !file.exists(local_data[[paste0(slot, "_file")]]), changed)
        if (length(gone)) {
            return(stop_with(sprintf(paste("A chosen file is no longer on disk, so nothing was imported: %s. Choose",
                "the file again, then press Process Imported Data."), paste(vapply(gone, function(slot) {
                omicsImportPrintable(local_data[[paste0(slot, "_shown")]])
            }, character(1)), collapse = " and "))))
        }
        if (length(changed)) {
            for (slot in changed) {
                select_file(slot, local_data[[paste0(slot, "_file")]], local_data[[paste0(slot, "_shown")]])
            }
            return(stop_with(paste("A chosen file has changed on disk since it was read. It has been read again:",
                "check the columns, then press Process Imported Data.")))
        }
        if (!length(sample_columns())) return(stop_with(OMIC_IMPORT_NO_SAMPLE_TEXT))
        if (!is.null(local_data$assay2_data)) {
            names_check <- omicImportSampleNameLines(sample_columns(), local_data$assay2_data, character(),
                omicsImportPrintable(local_data$assay1_shown), omicsImportPrintable(local_data$assay2_shown))
            if (length(names_check$errors)) return(stop_with(names_check$errors[[1L]]))
        }
        refused <- mark_refusals()
        if (length(refused)) return(stop_with(refused[[1L]]))
        if (boxes_differ()) {
            local_data$reads <- local_data$reads + 1L
            return(stop_with(paste("The ticked boxes did not match the columns to be imported, so nothing was imported.",
                "Check the boxes, then press Process Imported Data again.")))
        }
        local_data$refused <- NULL
        askBeforeImport(function(restart) {
            outcome <- processOmicImportFeatureTable(workflow_data, import_request(experiment_paths), config, complete,
                beforeCommit = restart)
            if (identical(outcome$status, "error")) {
                local_data$refused <- paste(omicImportShownMessage(conditionMessage(outcome$error)),
                    "Nothing was changed.")
            }
            if (identical(outcome$status, "success")) {
                import_owner(shiny::isolate(workflow_data$state_manager))
                import_time(shiny::isolate(workflow_data$processing_log$setup_import$timestamp))
                local_data$imported_settings <- shiny::isolate(settings())
                local_data$read_facts <- omicImportReadRecord(outcome$payload, config,
                    shiny::isolate(workflow_data$import_stamp))
                local_data$imported_choice <- local_data$choice
                local_data$imported_files <- c(local_data$assay1_shown, local_data$assay2_shown)
            }
        })
    })
    invisible(NULL)
}
