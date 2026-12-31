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

# KIT-103 W4: the shared design builder (kit-103 design 4.5), one module for every omic. The UI is
# the lipid builder's (mod_lipid_design_builder_ui.R at 616e1147), its 38 ids unchanged, with the
# omic's texts from `config$design`; the server is the lipid builder's decomposition as one module
# (mod_lipid_design_builder_{server,state_helpers,action_helpers,display_helpers,helpers}.R at
# 616e1147), its observers and outputs created in the same order, over the design core
# (func_omics_design_shared.R: C3 initial state, C4 edits, C5 payload). The data reach it through
# the configured adapter (`config$design$data_adapter`): `wide_assay_list` (lipid, metab, trx) or,
# from KIT-103 W6, `dia_long` (proteomics: its DIA references, initial state, owner sync, renames,
# texts and save kept by name; its builder UI stays its own plugin). testServer masking (KIT-102
# W4): the module function keeps its reactive named `design_matrix` (MCI-027 reads it) and holds no
# other local name that a test's own variables would meet; the configuration is read outside it.
# The `DEBUG66` console messages are not kept (KIT-103 D5). Recorded divergence from
# conventions/R-shiny.md: the fluidPage/wellPanel layout is kept (the byte-identical contract),
# under the existing-code scope rule of conventions/R.md.

# ------------------------------------------------------------------------------------------------
# The UI.
# ------------------------------------------------------------------------------------------------

#' The shared design builder's UI: the rename, removal, factor, metadata, technical-replicate,
#' contrast, formula and settings tabs, the information panel and the design table.
#' @param id Module id (the design tab's `builder`).
#' @param config An omic GUI configuration (`omicGuiConfig()`); its `design$multi_assay_note` and
#'   `design$matrix_heading` are the omic's texts.
#' @param save_button FALSE where the page holds Save Design in its action bar.
#' @noRd
mod_omic_design_builder_ui <- function(id, config, save_button = TRUE) {
    ns <- shiny::NS(id)
    design <- config$design
    shiny::fluidPage(
        if (save_button) shiny::h2("Design"), # G6-08: titlePanel also renamed the page, and every table export with it
        shiny::p(integrationGuiTexts()[["design_pairing_note"]]),
        shiny::fluidRow(
            shiny::column(4,
                shiny::wellPanel(omicsDesignBuilderTabs(ns, design$tech_rep_note, design$fixed_model_text,
                    residual_line = save_button)),
                shiny::wellPanel(
                    shiny::h4("Information & Assignments"),
                    shiny::helpText(shiny::HTML(design$multi_assay_note)),
                    shiny::hr(),
                    omicsDesignGroupsHelp("samples"),
                    shiny::helpText(shiny::HTML(
                        "<b>Technical Replicates:</b> Repeated measurements of the same biological sample.")),
                    shiny::helpText(shiny::HTML(
                        "<b>Comparisons:</b> Statistical comparisons between groups for differential analysis.")),
                    shiny::hr(),
                    shiny::h5("Available Factors"),
                    shiny::uiOutput(ns("available_factors_display")),
                    shiny::hr(),
                    shiny::h5("Defined comparisons"),
                    shiny::uiOutput(ns("defined_contrasts_display")))),
            shiny::column(8,
                omicsSampleRolePanel(ns),
                shiny::wellPanel(
                    shiny::h4("Your design"),
                    DT::DTOutput(ns("data_table"))),
                if (save_button) omicsDesignSaveButton(ns, style = "float: right;"))))
}

#' KIT-314 (VAL-559, VAL-560 F). The optional batch, plate or plex entry of the Assign Metadata tab, for the
#' samples selected above it; shared by the shared builder and the proteomics builder. DRAFT wording for the owner.
#' @noRd
omicsDesignBatchControls <- function(ns) {
    shiny::tagList(
        shiny::hr(),
        shiny::textInput(ns("batch_value"), "Batch, plate or plex (optional):"),
        shiny::helpText("Give the selected samples the batch, plate or plex they were run in. Either every sample has one",
            "or none does. Assign with the box empty to remove it from the selected samples."),
        shiny::helpText("To adjust the test for it, choose 'Use the batch you entered in the model' on the",
            "Normalisation tab."),
        shiny::actionButton(ns("assign_batch"), "Assign batch"),
        omicsDesignAnswerUi(ns("assign_batch")))
}

#' G3-05: the texts both builder pages show (the shared builder and the proteomics builder).
#' @noRd
omicsDesignRenameHelp <- function() {
    shiny::helpText(shiny::HTML(
        "Select how to shorten the selected sample names using underscores as delimiters.",
        "<br><b>Keep Text BEFORE First Underscore:</b> Retains only the part before the very first '_'. Example: 'SampleA_T1_Rep1' &rarr; 'SampleA'.",
        "<br><b>Keep Text AFTER Last Underscore:</b> Retains only the part after the very last '_'. Example: 'SampleA_T1_Rep1' &rarr; 'Rep1'.",
        "<br><b>Extract by Position:</b> Names are split at each underscore into parts ",
        "1, 2, 3 and so on; the new name keeps the parts from 'First part to keep' to ",
        "'Last part to keep'.",
        "<br>Example: 'SampleA_T1_Rep1' with first part 2 and last part 3 &rarr; 'T1_Rep1'; ",
        "with first part 2 and last part 2 &rarr; 'T1'.",
        "<br>Each sample needs its own name: a rename that gives two samples the same ",
        "name is refused."))
}

#' @param noun What the omic's page calls a sample ("runs" for proteomics).
#' @noRd
omicsDesignGroupsHelp <- function(noun) {
    shiny::helpText(shiny::HTML(sprintf(paste0(
        "<b>Groups:</b> A group is a set of %1$s treated alike in the analysis, for ",
        "example KO and WT. In the 'Group labels' tab, type each label your samples can have ",
        "(for example KO and WT). For a design with two kinds of condition (for example ",
        "genotype and treatment), add the labels of both (KO, WT, Treated, Untreated). ",
        "Then, in the 'Assign groups' tab, select %1$s and choose their labels in ",
        "Group label, Second factor and Third factor (up to three). The group is the chosen labels ",
        "joined by '_', for example KO_Treated. %2$s left without a group cannot be saved."),
        noun, paste0(toupper(substr(noun, 1L, 1L)), substring(noun, 2L)))))
}

#' @noRd
omicsDesignFormulaHelp <- function() {
    shiny::helpText("Default: '~ 0 + group' gives each group its own average, so any two groups can be compared. A comparison is written as one group minus another, for example groupA - groupB.")
}

#' The browser's part of a refresh of the builder's dropdowns. A choice the user has just made can still be on its way
#' to the server when a refresh is sent, so the server cannot say which value to keep: a refresh sends the choices and no
#' value, and the browser keeps what the box holds now where that is still offered (and empties it where it is not). A
#' message with a value (a deliberate clear) is applied as sent, except after a press: the clear leaves when the server has
#' finished the press, so `omicsDesignPressUsed()` names first what the press used, and only that is taken out of the box.
#' The starting replicate number is drawn again with every change of the samples and then shows 1. One typed for samples
#' chosen before the clear arrives stays: the clear changes the box, not what the user chose.
#' @param ... The builder's UI.
#' @noRd
omicsDesignKeepChoices <- function(...) {
    shiny::div(class = "msr-keep-choices", shiny::tags$script(shiny::HTML(
        "if (!window.msrKeepChoices) { window.msrKeepChoices = true;
        $(document).on('shiny:updateinput', '.msr-keep-choices select, .msr-keep-choices input[type=text]', function(event) {
            var message = event.message, used = this.msrUsed;
            if (!message || (message.value === undefined ? message.options === undefined : !used)) return;
            if (message.value !== undefined) delete this.msrUsed;
            if (this.tagName !== 'SELECT') {
                if (used.indexOf(this.value) < 0) event.preventDefault();
                return;
            }
            var offered = message.options === undefined ? null :
                $('<select>').append(message.options).find('option').map(function() { return this.value; }).get();
            var kept = [].concat(event.binding.getValue(this) || []).filter(function(value) {
                return value !== '' && (!offered || offered.indexOf(value) >= 0) &&
                    (message.value === undefined || used.indexOf(value) < 0); });
            if (used && this.msrNumber && this.msrNumber.runs === held(this)) this.msrNumber.runs = kept.join('\\n');
            message.value = this.multiple ? kept : (kept[0] || '');
        });
        var held = function(box) { return [].concat(box.selectize ? box.selectize.getValue() : $(box).val() || []).join('\\n'); };
        var samples = function(id) { return document.getElementById(id.replace(/[^-]*$/, 'selected_runs')) || {}; };
        $(document).on('input', '.msr-keep-choices input[id$=replicate_start]', function() {
            var box = samples(this.id);
            box.msrNumber = { value: this.value, runs: held(box) };
        });
        $(document).on('change', '.msr-keep-choices select[id$=selected_runs]', function() {
            if (this.msrNumber && this.msrNumber.runs !== held(this)) delete this.msrNumber;
        });
        $(document).on('click', '[id$=assign_metadata], [id$=confirm_reset]', function() { delete samples(this.id).msrNumber; });
        $(document).on('shiny:value', '.msr-keep-choices [id$=replicate_inputs]', function(event) {
            var number = samples(this.id).msrNumber;
            if (number && event.value && event.value.html)
                event.value.html = event.value.html.replace(/value=\"[^\"]*\"/, 'value=\"' + number.value + '\"');
        });
        Shiny.addCustomMessageHandler('msr-press-used', function(message) {
            var box = document.getElementById(message.id);
            if (box) box.msrUsed = message.used;
        }); }")), ...)
}

#' Before a press empties boxes of the builder: what the press used. A choice made since the press then stays
#' (`omicsDesignKeepChoices()`). Not called for an import, which empties the boxes whatever they hold.
#' @param used The values by box, a named list (NULL for a box that held nothing).
#' @noRd
omicsDesignPressUsed <- function(session, used) {
    for (inputId in names(used)) {
        session$sendCustomMessage("msr-press-used", list(id = session$ns(inputId), used = as.list(as.character(used[[inputId]]))))
    }
}

#' Where a press that lacks something is answered.
#' @noRd
omicsDesignAnswerUi <- function(id, done = FALSE) {
    shiny::tags$div(class = "omic-design-answer", `aria-live` = "polite",
        shiny::textOutput(paste0(id, "_why"), inline = TRUE),
        if (done) shiny::textOutput(paste0(id, "_done"), inline = TRUE))
}

#' The comparisons tab, shared with the proteomics builder. `tag` gives a control its test id.
#' @noRd
omicsDesignComparisonControls <- function(ns, tag = function(control, id) control) {
    shiny::tagList(
        shiny::h4("Comparisons"),
        tag(shiny::selectInput(ns("contrast_group1"), "Compare:", choices = c("")), "contrast-group1"),
        tag(shiny::selectInput(ns("contrast_group2"), "against (reference):", choices = c("")), "contrast-group2"),
        shiny::uiOutput(ns("contrast_direction")),
        shiny::tags$details(shiny::tags$summary("How a comparison is written in the files"),
            shiny::verbatimTextOutput(ns("contrast_factors_info"))),
        tag(shiny::actionButton(ns("add_contrast"), "Add Contrast"), "add-contrast"),
        shiny::hr(),
        shiny::actionButton(ns("add_every_pair"), "Add every pair"),
        omicsDesignAnswerUi(ns("add_every_pair")),
        shiny::uiOutput(ns("reference_choice")),
        shiny::actionButton(ns("add_against_reference"), "Compare every group with this one"),
        omicsDesignAnswerUi(ns("add_against_reference")))
}

#' What technical replicates are not (DRAFT).
#' @noRd
omicsDesignPairsText <- function() {
    paste("Samples from one patient before and after treatment are not technical replicates. Pairs are not modelled.",
        "To allow for them, enter the pair as the batch (Assign groups tab) and use the batch in the model; this costs",
        "one degree of freedom for each pair after the first.")
}

#' Adds comparisons to the list: each row of `pairs` (compare, reference) that is not there in either direction.
#' @noRd
omicsDesignAddComparisons <- function(contrasts, pairs) {
    for (row in seq_len(NROW(pairs))) {
        a <- pairs[row, 1L]
        b <- pairs[row, 2L]
        if (!paste0(b, ".vs.", a) %in% contrasts$contrast_name) contrasts <- appendOmicsDesignContrast(contrasts, a, b)
    }
    contrasts
}

#' The pairs of `groups` as (compare, reference): the group added first is the reference. With `reference`, every other
#' group against it.
#' @noRd
omicsDesignPairs <- function(groups, reference = NULL) {
    if (length(groups) < 2L) return(matrix(character(), 0L, 2L))
    if (!is.null(reference)) return(cbind(setdiff(groups, reference), reference))
    pairs <- utils::combn(groups, 2L)
    cbind(pairs[2L, ], pairs[1L, ])
}

#' `groups` in the order their labels were added: the whole group name, else its parts joined by "_", one factor after
#' the other. A group that matches no label keeps its place behind those that do.
#' @noRd
omicsDesignOrderGroups <- function(groups, labels) {
    if (length(groups) < 2L || !length(labels)) return(groups)
    whole <- match(groups, labels)
    parts <- strsplit(groups, "_", fixed = TRUE)
    keys <- lapply(seq_len(max(lengths(parts))), function(i) match(vapply(parts, `[`, "", i), labels))
    groups[do.call(order, c(list(whole), keys))]
}

#' Whether the replicate numbers in the table differ from the numbers that end the sample names.
#' @noRd
omicsDesignReplicateNamesDiffer <- function(design) {
    if (!is.data.frame(design) || !all(c("group", "replicates", "Run") %in% names(design))) return(FALSE)
    held <- design[!is.na(design$group) & design$group != "", , drop = FALSE]
    any(vapply(split(held, held$group), function(rows) {
        named <- omicsDesignReplicateNumbersFromNames(rows$Run)
        !is.null(named) && !identical(as.integer(named), as.integer(rows$replicates))
    }, logical(1)))
}

#' The buttons of the builder's tabs (a press that lacks something is answered beside the button), the line on the direction of
#' a comparison, the two buttons that add several comparisons, and the note on replicate numbers.
#' @noRd
registerOmicsDesignGuidance <- function(input, output, session, state) {
    filled <- function(value) length(value) > 0L && any(nzchar(trimws(as.character(value))))
    # in the order the labels were added, so that the control entered first is the reference
    comparable <- shiny::reactive(omicsDesignOrderGroups(omicsComparableGroups(state$groups() %||% character(),
        state$design_matrix(), state$removed_samples()), state$factors()))
    needs <- function(button, ready, why) {
        said <- shiny::reactiveVal("")
        shiny::observeEvent(input[[button]], said(if (ready()) "" else why), priority = 10)
        # `ready()` is read only while a refusal is on show
        shiny::observe(if (nzchar(said()) && isTRUE(ready())) said(""))
        output[[paste0(button, "_why")]] <- shiny::renderText(said())
    }
    needs("rename_sample", function() filled(input$sample_to_rename) && filled(input$new_sample_name),
        "Nothing was renamed: choose a sample and enter its new name.")
    needs("bulk_rename", function() filled(input$samples_to_transform), "Nothing was renamed: choose at least one sample.")
    needs("add_factor", function() filled(input$new_factor), "No label was added: enter a label first.")
    needs("assign_metadata", function() filled(input$selected_runs) && filled(input$factor1_select),
        "Nothing was assigned: choose at least one sample and a group label, then press Assign.")
    needs("assign_batch", function() filled(input$selected_runs), "No batch was assigned: choose at least one sample.")
    needs("assign_tech_reps", function() filled(input$tech_rep_samples),
        "Nothing was assigned: choose the samples first.")
    needs("remove_samples", function() filled(input$samples_to_remove),
        "Nothing was removed: choose at least one sample.")
    # what the last Assign did, beside the button, for as long as those samples have that group (DRAFT wording)
    shiny::observeEvent(input$assign_metadata, if (is.function(state$assigned)) state$assigned(NULL), priority = 10)
    output$assign_metadata_done <- shiny::renderText({
        done <- if (is.function(state$assigned)) state$assigned()
        if (is.null(done)) return("")
        design <- state$design_matrix()
        held <- design$group[match(done$runs, design$Run)]
        if (!length(held) || anyNA(held) || any(held != done$group)) return("")
        sprintf("Assigned %d %s to group %s.", length(held), if (length(held) == 1L) "sample" else "samples",
            done$group)
    })
    needs("add_every_pair", function() length(comparable()) >= 2L,
        "No comparison was added: give samples to at least two groups first.")
    needs("add_against_reference", function() length(comparable()) >= 2L,
        "No comparison was added: give samples to at least two groups first.")
    output$reference_choice <- shiny::renderUI(shiny::selectInput(session$ns("reference_group"),
        "Compare every group with:", choices = comparable()))
    shiny::observeEvent(input$add_every_pair, {
        state$contrasts(omicsDesignAddComparisons(state$contrasts(), omicsDesignPairs(comparable())))
    })
    shiny::observeEvent(input$add_against_reference, {
        shiny::req(input$reference_group %in% comparable())
        state$contrasts(omicsDesignAddComparisons(state$contrasts(),
            omicsDesignPairs(comparable(), input$reference_group)))
    })
    output$contrast_direction <- shiny::renderUI({
        first <- input$contrast_group1
        second <- input$contrast_group2
        shiny::tagList(
            if (filled(first) && filled(second) && !identical(first, second)) shiny::p(sprintf(
                "%s compared with %s. A positive log2 fold change means higher in %s.", first, second, first)),
            if (length(comparable()) >= 3L) shiny::helpText(
                "To follow change over time, compare each time point with the first one."))
    })
    output$replicate_name_note <- shiny::renderUI({
        if (omicsDesignReplicateNamesDiffer(state$design_matrix())) shiny::helpText(paste("Some replicate numbers differ",
            "from the numbers at the end of your sample names. To use those, tick 'Take the replicate numbers from the",
            "sample names' and assign again."))
    })
    invisible(NULL)
}

#' The builder's tabset (`main_tabs`).
#' @noRd
omicsDesignBuilderTabs <- function(ns, tech_rep_note = NULL, fixed_model_text = NULL, residual_line = TRUE) {
    # opens on the first part that is needed; renaming and removing samples are optional
    omicsDesignKeepChoices(shiny::tabsetPanel(id = ns("main_tabs"), selected = "Factors",
        shiny::tabPanel("1 Group labels", value = "Factors",
            shiny::h4("Add New Group Label"),
            shiny::textInput(ns("new_factor"), "New group label (for example KO, WT, Control):"),
            shiny::actionButton(ns("add_factor"), "Add group label"),
            omicsDesignAnswerUi(ns("add_factor"))),
        shiny::tabPanel("2 Assign groups", value = "Assign Metadata",
            shiny::h4("Assign groups"),
            shiny::selectizeInput(ns("selected_runs"), "Select Samples:", choices = NULL, multiple = TRUE),
            shiny::selectInput(ns("factor1_select"), "Group label (required):", choices = c("")),
            shiny::selectInput(ns("factor2_select"), "Second factor (optional):", choices = c("")),
            shiny::selectInput(ns("factor3_select"), "Third factor (optional):", choices = c("")),
            shiny::uiOutput(ns("replicate_inputs")),
            omicsDesignReplicateNameControl(ns),
            shiny::uiOutput(ns("replicate_name_note")),
            shiny::actionButton(ns("assign_metadata"), "Assign"),
            omicsDesignAnswerUi(ns("assign_metadata"), done = TRUE),
            omicsDesignBatchControls(ns)),
        shiny::tabPanel("3 Comparisons", value = "Contrasts",
            omicsDesignComparisonControls(ns)),
        shiny::tabPanel("Rename Samples",
            shiny::h4("Individual Rename"),
            shiny::fluidRow(
                shiny::column(6, shiny::selectizeInput(ns("sample_to_rename"), "Select Sample:", choices = NULL)),
                shiny::column(6, shiny::textInput(ns("new_sample_name"), "New Name:"))),
            shiny::actionButton(ns("rename_sample"), "Rename"),
            omicsDesignAnswerUi(ns("rename_sample")),
            shiny::hr(),
            shiny::h4("Bulk Rename"),
            shiny::selectizeInput(ns("samples_to_transform"), "Select Samples:", choices = NULL, multiple = TRUE),
            shiny::radioButtons(ns("transform_mode"), "Transformation Mode:", choices = c(
                "Keep Text BEFORE First Underscore" = "before_underscore",
                "Keep Text AFTER Last Underscore" = "after_underscore",
                "Extract by Position" = "range")),
            omicsDesignRenameHelp(),
            shiny::conditionalPanel(condition = paste0("input['", ns("transform_mode"), "'] == 'range'"),
                shiny::numericInput(ns("range_start"), "First part to keep:", 1, min = 1),
                shiny::numericInput(ns("range_end"), "Last part to keep:", 1, min = 1),
                shiny::h5("Preview (First Selected Sample):"),
                shiny::verbatimTextOutput(ns("range_preview"))),
            shiny::actionButton(ns("bulk_rename"), "Apply Transformation"),
            omicsDesignAnswerUi(ns("bulk_rename"))),
        shiny::tabPanel("Remove Samples",
            shiny::h4("Remove Samples from Analysis"),
            shiny::helpText(shiny::HTML("Select samples you want to exclude from the analysis. ",
                "Removed samples will not appear in the design matrix or be included in downstream analysis. ",
                "You can restore removed samples using the 'Settings' tab reset functionality. ",
                "A removed sample is also listed again after a new import.")),
            shiny::selectizeInput(ns("samples_to_remove"), "Select Samples to Remove:", choices = NULL,
                multiple = TRUE),
            shiny::actionButton(ns("remove_samples"), "Remove Selected Samples", class = "btn-danger",
                icon = shiny::icon("trash")),
            omicsDesignAnswerUi(ns("remove_samples")),
            shiny::hr(),
            shiny::h5("Currently Removed Samples"),
            shiny::verbatimTextOutput(ns("removed_samples_display"))),
        shiny::tabPanel("Technical Replicates",
            shiny::h4("Assign Technical Replicates"),
            shiny::helpText(shiny::HTML("Select samples that are technical replicates of each other. ",
                "These samples will be grouped under the same biological replicate number.")),
            # KIT-401 (DRAFT): the omic's own paragraph, where it has one (transcriptomics).
            if (!is.null(tech_rep_note)) shiny::helpText(shiny::HTML(tech_rep_note)),
            shiny::selectizeInput(ns("tech_rep_samples"), "Select Technical Replicates:", choices = NULL,
                multiple = TRUE),
            shiny::radioButtons(ns("tech_rep_assignment_mode"), "Assignment Mode:", choices = c(
                "Use lowest replicate number" = "lowest",
                "Use first selected sample's replicate" = "first",
                "Specify replicate number" = "manual")),
            shiny::conditionalPanel(condition = paste0("input['", ns("tech_rep_assignment_mode"), "'] == 'manual'"),
                shiny::numericInput(ns("manual_replicate_number"), "Replicate Number:", value = 1, min = 1)),
            shiny::actionButton(ns("assign_tech_reps"), "Assign Technical Replicates"),
            omicsDesignAnswerUi(ns("assign_tech_reps")),
            shiny::helpText(omicsDesignPairsText()),
            shiny::hr(),
            shiny::h5("Current Technical Replicate Assignments"),
            shiny::verbatimTextOutput(ns("tech_rep_summary"))),
        shiny::tabPanel("Formula",
            shiny::h4("Model Formula"),
            # G1-05 (S-7): an omic with a fixed model (transcriptomics) shows it read-only.
            if (!is.null(fixed_model_text)) shiny::tagList(shiny::helpText(fixed_model_text),
                shiny::tags$code("~ 0 + group")) else shiny::tagList(
            shiny::textInput(ns("formula_string"), "Formula:", value = "~ 0 + group"),
            omicsDesignFormulaHelp(),
            # KIT-331 (VAL-810): the residual degrees of freedom of the formula as typed, before any unwanted-variation factor
            if (residual_line) shiny::uiOutput(ns("residual_df_line")))),
        shiny::tabPanel("Settings",
            shiny::h4("Session Management"),
            shiny::p("Reset options allow you to revert changes made during this session."),
            shiny::div(style = "margin-top: 15px;",
                shiny::selectInput(ns("reset_scope"), "What to reset:", choices = omicsDesignResetChoices(
                    formula = is.null(fixed_model_text)), selected = "all")),
            shiny::div(style = "margin-top: 15px;",
                shiny::actionButton(ns("reset_changes"), "Reset", class = "btn-warning",
                    icon = shiny::icon("rotate-left"), width = "100%")),
            shiny::hr(),
            shiny::h4("Information"),
            shiny::verbatimTextOutput(ns("session_info")))))
}

# ------------------------------------------------------------------------------------------------
# The data adapter.
# ------------------------------------------------------------------------------------------------

#' The builder's data calls by the configured adapter: `wide_assay_list` (lipid, metab, trx) or
#' `dia_long` (proteomics, `omicsDesignDiaLongAdapter()`).
#' @return A list of functions:
#'   - `holders(currentOwner)`: the saved result's and the working tables' holders (`result`,
#'     `data_cln`, each with a `reactiveVal`'s get/set contract);
#'   - `initial_state(dataTbl, configList, columnMapping, existingDesignMatrix, existingContrasts,
#'     currentOwner)`: the initial state's reactive;
#'   - `on_start(input, session, dataTbl, initialState, state)`: the observer that loads the initial
#'     state into the builder's values and sample inputs;
#'   - `scope(operation)`: runs an edit or the save in the data owner's scope;
#'   - `read_data(holder)`: the working tables as the edits and the save take them;
#'   - `rename(designMatrix, data, sampleNames, renameMap)`, `assign_metadata(...)` and
#'     `tech_reps(...)` (C4's signatures);
#'   - `reset_modal(resetScope, ns)`, `reset(scope, initialState, state, updateFormula)`, and
#'     `imported(initialState, dataTbl, configList, columnMapping)`: the state as imported, which the resets use;
#'   - `save(designMatrix, removedSamples, data, colMap, contrastData, configList, formulaString)`:
#'     the payload, or NULL when no run is assigned;
#'   - `keep_result(value, owner)`: the payload as the result holder keeps it.
#' @noRd
omicsDesignBuilderAdapter <- function(config) {
    switch(config$design$data_adapter,
        wide_assay_list = omicsDesignWideAdapter(config),
        dia_long = omicsDesignDiaLongAdapter(),
        cli::cli_abort("the {.val {config$design$data_adapter}} design adapter is unknown.",
            class = "omic_gui_config_invalid"))
}

#' `wide_assay_list` (lipid, metab, trx): the core's initial state, edits and payload over a list
#' of wide assay tables, held by reference in the owner when there is one (KIT-075).
#' @noRd
omicsDesignWideAdapter <- function(config) {
    list(
        holders = function(currentOwner) {
            list(result = shiny::reactiveVal(NULL), data_cln = omicsBuilderTableVal("design_builder_data_cln", currentOwner))
        },
        initial_state = function(dataTbl, configList, columnMapping, existingDesignMatrix, existingContrasts,
                                 currentOwner, existingGroupOrder = NULL) {
            shiny::reactive({
                shiny::req(dataTbl())
                shiny::req(configList())
                tables <- dataTbl()
                mapping <- columnMapping()
                # The tables keep the imported names; an earlier save's renames are applied to them here.
                renames <- omicsDesignRecordedRenames(tables, mapping)
                if (length(renames)) tables <- renameOmicsDesignAssayColumns(tables, renames)
                state <- buildOmicsDesignInitialState(tables, configList(), mapping, config,
                    existingDesignMatrix = existingDesignMatrix, existingContrasts = existingContrasts,
                    existingGroupOrder = existingGroupOrder)
                state <- omicsDesignListImportedSamples(state)
                state$renames <- renames
                # KIT-075: a reactive keeps its value; it keeps the tables' reference.
                state$data_cln <- saveWorkflowOwnedValue(state$data_cln, "design_builder_initial_data_cln", currentOwner())
                state
            })
        },
        on_start = registerOmicsDesignInitialState,
        scope = function(operation) operation(),
        read_data = function(holder) holder(),
        rename = applyOmicsDesignSampleRenameMap,
        assign_metadata = applyOmicsDesignMetadataAssignment,
        tech_reps = applyOmicsDesignTechRepAssignment,
        reset_modal = protDesignResetModal,
        reset_toast = protDesignResetToast,
        rename_refusal = protDesignRenameRefusal,
        other_columns = function(tables) unique(unlist(lapply(tables, names))),
        load_replaces = TRUE, # every session load of these omics replaces the analysis the page was filled for
        reset = applyOmicsDesignResetState,
        imported = function(initialState, dataTbl, configList, columnMapping) {
            tables <- dataTbl()
            renames <- omicsDesignRecordedRenames(tables, columnMapping())
            mapping <- if (length(renames)) omicsDesignRenamedMapping(columnMapping(), character(0)) else columnMapping()
            state <- buildOmicsDesignInitialState(tables, configList(), mapping, config)
            state$renames <- renames
            state$formula <- config$design$formula_default
            state
        },
        save = function(designMatrix, removedSamples, dataCln, colMap, contrastData, configList, formulaString) {
            # KIT-358: a run left without a group is refused (lipidomics, metabolomics), never silently left out.
            # KIT-358 re-audit R1: a rename onto a removed run's name must not let both rows drop out of the save.
            if (!isTRUE(config$design$record_excluded_runs) && anyDuplicated(designMatrix$Run)) {
                # DRAFT wording for the owner.
                return(sprintf("Two samples have the same name: %s. Rename one of them before saving.",
                    paste(unique(designMatrix$Run[duplicated(designMatrix$Run)]), collapse = ", ")))
            }
            unassigned <- if (!isTRUE(config$design$record_excluded_runs)) omicsDesignUnassignedRuns(designMatrix, removedSamples)
            if (length(unassigned)) return(omicsDesignUnassignedText(unassigned))
            buildOmicsDesignSavePayload(designMatrix, removedSamples, dataCln, colMap, contrastData, configList,
                formulaString, idKey = config$design$id_mapping_key)
        },
        keep_result = function(value, owner) {
            # KIT-075: the returned result carries the tables' reference.
            value$data_cln <- saveWorkflowOwnedValue(value$data_cln, "design_builder_result_data_cln", owner)
            value
        })
}

#' `dia_long` (proteomics; the DIA adaptor's design entries): the long peptide or protein table
#' held as a DIA reference and read only by the owner's transforms (KIT-075/082). Today's
#' proteomics builder pieces, names kept: the saved holders (`createProtDesignBuilderState`), the
#' two initial-state paths (`createProtDesignInitialStateReactive`: a DIA reference through
#' `buildDIAReferenceDesignState`, a plain table through `buildProtDesignInitialState`), the owner
#' replacement and restore (`registerProtDesignInitialStateSyncObserver`) with the checkpoint's
#' design reader, the renames (`applyProtDesign*RenameUpdate*`), the integer replicate numbers and
#' the technical-replicate and reset texts, and the save's DIA handling
#' (`runProtDesignSaveResultsObserverShell`). The edits and the save run in the owner's scope.
#' @noRd
omicsDesignDiaLongAdapter <- function() {
    list(
        holders = function(currentOwner) {
            builder <- createProtDesignBuilderState()
            list(result = builder$resultRv, data_cln = builder$dataClnReactive)
        },
        initial_state = function(dataTbl, configList, columnMapping, existingDesignMatrix, existingContrasts,
                                 currentOwner, existingGroupOrder = NULL) {
            createProtDesignInitialStateReactive(dataTbl, configList, columnMapping)
        },
        on_start = function(input, session, dataTbl, initialState, state) {
            registerProtDesignInitialStateSyncObserver(input, session, initialState, dataTbl,
                designMatrix = state$design_matrix, dataClnReactive = state$data_cln, groups = state$groups,
                factors = state$factors, contrasts = state$contrasts, removedSamples = state$removed_samples,
                resultRv = state$result, resetAllTick = state$reset_all_tick, keptOrdinary = state$kept_ordinary,
                onRebuild = function() {
                    state$renames(character(0))
                    state$snapshots(list())
                })
            registerProtDesignCheckpointReader(input, session, state)
        },
        scope = function(operation) withDIAStateScope(getDIAActiveManager(), operation),
        read_data = getDIAReactiveReference,
        rename = function(designMatrix, dataCln, sampleNames, renameMap) {
            renamed <- applyProtDesignBulkRenameUpdates(designMatrix, dataCln, names(renameMap), unname(renameMap))
            list(designMatrix = renamed$designMatrix, assayList = renamed$dataCln, sampleNames = sampleNames)
        },
        rename_refusal = protDesignRenameRefusal,
        # The long table's column names are taken too: a sample of that name stops the save.
        other_columns = function(tables) {
            if (!isSavedWorkflowReference(tables)) return(names(tables))
            scope <- newWorkflowTableReadScope(getDIAActiveManager()$.context$store, tables, reader = "arrow",
                metadata_only = TRUE)
            on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
            scope$metadata$columns
        },
        reset_toast = protDesignResetToast,
        announce = TRUE,
        assign_metadata = applyProtDesignMetadataAssignment,
        tech_reps = applyProtDesignTechRepAssignment,
        reset_modal = protDesignResetModal,
        reset = function(scope, initialState, state, updateFormula) {
            applyProtDesignResetState(scope, initialState, state$design_matrix, state$design_matrix, state$data_cln,
                state$removed_samples(), state$removed_samples, state$factors, state$groups,
                state$contrasts, updateFormula)
        },
        imported = function(initialState, dataTbl, configList, columnMapping) {
            state <- protDesignPrefillBatch(initialState())
            state$formula <- omicGuiConfig("proteomics")$design$formula_default
            state
        },
        save = function(designMatrix, removedSamples, dataCln, colMap, contrastData, configList, formulaString) {
            # The builder shows the texts and keeps the result.
            runProtDesignSaveResultsObserverShell(designMatrix, removedSamples, dataCln, contrastData, configList,
                formulaString, resultSetter = function(value) invisible(NULL),
                showNotification = function(...) invisible(NULL))
        },
        keep_result = function(value, owner) value)
}

# ------------------------------------------------------------------------------------------------
# The display formatters.
# ------------------------------------------------------------------------------------------------

#' The technical replicate assignments, by group and biological replicate.
#' @noRd
formatOmicsDesignTechRepSummary <- function(designMatrix) {
    techRepGroups <- designMatrix |>
        dplyr::filter(!is.na(tech_reps)) |>
        dplyr::group_by(group, replicates) |>
        dplyr::summarise(samples = paste(Run, collapse = ", "), techRepNumbers = paste(tech_reps, collapse = ", "),
            .groups = "drop")
    if (nrow(techRepGroups) == 0) return("No technical replicates assigned yet.")
    outputText <- techRepGroups |>
        dplyr::mutate(formatted = sprintf(
            "Group: %s, Biological Replicate: %s\n  Samples: %s\n  Technical Replicates: %s",
            group, replicates, samples, techRepNumbers)) |>
        dplyr::pull(formatted)
    paste(outputText, collapse = "\n\n")
}

#' The removed runs, natural-sorted.
#' @noRd
formatOmicsDesignRemovedSamples <- function(removedSamples) {
    if (length(removedSamples) == 0) return("No samples have been removed.")
    paste0("Removed ", length(removedSamples), " sample(s):\n", paste(gtools::mixedsort(removedSamples), collapse = "\n"))
}

#' The contrast note: the omic's text for a `~ 0 + group` formula, else its as-is text. A NULL
#' formula is an error, as today (the output shows it until the formula input arrives).
#' @noRd
formatOmicsDesignContrastFactorsInfo <- function(formulaString, builderTexts, design = NULL) {
    stopifnot(length(formulaString) == 1L)
    if (omicsDesignContrastsUseGroupPrefix(formulaString, design)) {
        builderTexts[["contrast_group_prefix"]]
    } else {
        builderTexts[["contrast_as_is"]]
    }
}

#' The range rename's preview of the first selected sample.
#' @noRd
formatOmicsDesignRangePreview <- function(samplesToTransform, rangeStart, rangeEnd) {
    firstSample <- samplesToTransform[1]
    tryCatch({
        previewResult <- extract_experiment(firstSample, mode = "range", start = rangeStart, end = rangeEnd)
        paste0("\"", firstSample, "\" -> \"", previewResult, "\"")
    }, error = function(error) {
        paste("Error:", error$message)
    })
}

# ------------------------------------------------------------------------------------------------
# The reset.
# ------------------------------------------------------------------------------------------------

#' Revert the builder's state, by scope, to the initial state.
#' @param state The builder's reactive values (`design_matrix`, `data_cln`, `sample_names`,
#'   `removed_samples`, `factors`, `groups`, `contrasts`).
#' @noRd
applyOmicsDesignResetState <- function(scope, initialState, state, updateFormula) {
    if (scope == "all" || scope == "sample_names") {
        state$design_matrix(initialState$design_matrix)
        state$data_cln(initialState$data_cln)
        state$sample_names(initialState$sample_names)
    }
    if (scope == "all" || scope == "removed_samples") state$removed_samples(character(0))
    if (scope == "all" || scope == "factors") {
        state$factors(initialState$factors)
        currentMatrix <- state$design_matrix()
        currentMatrix$factor1 <- NA_character_
        currentMatrix$factor2 <- NA_character_
        currentMatrix$factor3 <- NA_character_
        currentMatrix$group <- NA_character_
        currentMatrix$tech_reps <- NA_integer_
        state$design_matrix(currentMatrix)
        state$groups(initialState$groups)
    }
    if (scope == "all" || scope == "contrasts") state$contrasts(initialState$contrasts)
    if (scope == "all" || scope == "formula") updateFormula(initialState$formula)
    invisible(NULL)
}

# ------------------------------------------------------------------------------------------------
# The server.
# ------------------------------------------------------------------------------------------------

#' The shared design builder's server.
#' @param id Module id.
#' @param data_tbl A function (or reactive) returning the assay tables, read per use (KIT-075). For
#'   `dia_long`, the table's provider with its `dia_reference` attribute (`registerProtDesignBuilderModule`),
#'   the standalone applet's included (its own owner since GUI audit R9, P-15); otherwise a plain reactive.
#' @param config_list,column_mapping Reactives of the workflow configuration and column mapping.
#' @param existing_design_matrix,existing_contrasts Optional reactives of an existing design (an
#'   imported one) and its contrasts: a design with an assigned group is the initial state
#'   (`wide_assay_list` only).
#' @param state_owner Optional function returning the session's state owner; the builder then holds
#'   its tables by reference (KIT-075). Without it they stay plain values. (`dia_long` reads the
#'   session's DIA owner itself.)
#' @param config An omic GUI configuration (`omicGuiConfig()`): the run order, the id key, the texts,
#'   the level order and excluded runs (`record_excluded_runs`, `group_levels`).
#' @param design_imported Optional reactiveVal owned by the design tab's frame (KIT-368). A committed import of a design
#'   (`signalOmicsDesignImported()`) sets it, and the builder then adopts that design: its table, groups, factors (in
#'   the order of the recorded group order) and contrasts. A builder Save never sets it.
#' @param existing_group_order Optional function returning the group order recorded with the existing design (VAL-1254;
#'   `wide_assay_list` only); the initial state's groups and factors follow it.
#' @return A reactiveVal holding the saved result (`design_matrix`, `data_cln` held by reference,
#'   `contrasts_tbl`, `config_list`; with `group_levels` and `excluded_runs` when configured). For
#'   `dia_long`, proteomics' saved holder, whose result names the table by `data_reference` under a
#'   DIA owner.
#' @noRd
mod_omic_design_builder_server <- function(id, data_tbl, config_list, column_mapping, existing_design_matrix = NULL,
                                           existing_contrasts = NULL, state_owner = NULL, config, design_imported = NULL,
                                           existing_group_order = NULL) {
    adapter <- omicsDesignBuilderAdapter(config)
    builder_texts <- config$design$builder_texts
    replicate_testid <- unname(config$design$testids["replicate_start"])
    record_excluded_runs <- isTRUE(config$design$record_excluded_runs)
    group_levels <- config$design$group_levels
    fixed_formula <- if (!is.null(config$design$fixed_model_text)) config$design$formula_default
    shiny::moduleServer(id, function(input, output, session) {
        # G1-05 (S-7): with a fixed model the formula is the omic's, whatever the configuration or a saved design holds.
        formula_typed <- function() fixed_formula %||% input$formula_string
        # KIT-075: the builder's table lists are held by reference in the owner (plain without one).
        currentOwner <- function() if (is.function(state_owner)) state_owner()

        # The final result's and the working tables' holders (the adapter's).
        holders <- adapter$holders(currentOwner)
        result_rv <- holders$result

        initial_state <- adapter$initial_state(data_tbl, config_list, column_mapping, existing_design_matrix,
            existing_contrasts, currentOwner, existingGroupOrder = existing_group_order)

        # Reactive values for the current, mutable state (MCI-027 reads `design_matrix` by name).
        design_matrix <- shiny::reactiveVal()
        data_cln_reactive <- holders$data_cln
        sample_names_reactive <- shiny::reactiveVal()
        groups <- shiny::reactiveVal()
        factors <- shiny::reactiveVal()
        contrasts <- shiny::reactiveVal()
        removed_samples <- shiny::reactiveVal(character(0))
        # Bumped by a confirmed reset of everything: the initial state is rebuilt then, never on the Reset click.
        reset_all_tick <- shiny::reactiveVal(0L)
        # The sample renames made so far (imported name -> name now) and the designs saved from this builder.
        renames <- shiny::reactiveVal(character(0))
        snapshots <- shiny::reactiveVal(list())
        saved_design <- function() omicsDesignSavedReader(session, config$shell$omic_type, existing_design_matrix,
            existing_contrasts, config_list)

        # A session load asks first where the page holds entries that are not saved.
        builder_state <- list(design_matrix = design_matrix, removed_samples = removed_samples, factors = factors,
            contrasts = contrasts, renames = renames, formula = formula_typed)
        session$userData[[paste0("omics_design_unsaved_", config$shell$omic_type)]] <- function() {
            shiny::isolate(omicsDesignUnsavedEntries(builder_state, saved_design()))
        }
        # What the page's step list and Save Design read (registerOmicsDesignProgress()), reactively.
        session$userData[[paste0("omics_design_progress_", config$shell$omic_type)]] <- function() {
            list(design = design_matrix(), removed = removed_samples(), factors = factors(), contrasts = contrasts(),
                renames = renames(), formula = formula_typed(),
                formula_box = if (is.null(fixed_formula)) input$formula_string, omic = config$shell$omic_type)
        }

        registerOmicsDesignBuilderObservers(input, output, session, data_tbl, initial_state, column_mapping,
            config_list, list(design_matrix = design_matrix, data_cln = data_cln_reactive,
                sample_names = sample_names_reactive, groups = groups, factors = factors, contrasts = contrasts,
                removed_samples = removed_samples, result = result_rv, reset_all_tick = reset_all_tick,
                renames = renames, snapshots = snapshots, saved_design = saved_design,
                formula = formula_typed,
                assigned = shiny::reactiveVal(NULL), # what the last Assign did, for the line beside its button
                selections_reset = shiny::reactiveVal(FALSE), # KIT-368 (R5): an import empties every selection box
                kept_ordinary = new.env(parent = emptyenv()), # VAL-1253: samples said to be ordinary
                shown_tables = new.env(parent = emptyenv()), # what the page was last filled for
                omic_type = config$shell$omic_type), # KIT-331: the design-tab line's noun and transcriptomics exclusion
            adapter, builder_texts, replicate_testid, function(value) {
                # The level order the user entered and the runs the user removed (trx).
                if (record_excluded_runs) {
                    value$group_levels <- group_levels(value$design_matrix, factors())
                    # VAL-1253: a blank or empty sample left the design at this save, so its count column is excluded too.
                    value$excluded_runs <- union(removed_samples(),
                        names(settleOmicsSampleRoles(design_matrix(), removed_samples())$removed))
                }
                # KIT-359 (D11): every omic's folder records the order the groups were added.
                value$group_order <- trxDesignGroupLevels(value$design_matrix, factors())
                result_rv(adapter$keep_result(value, currentOwner()))
            }, design_imported)

        result_rv
    })
}

#' KIT-351. The one text a failed design save shows (DRAFT; the owner sets the final wording). The technical detail is
#' in the R log (`logOmicsDesignSaveError`).
#' @noRd
omicsDesignSaveFailureText <- function(cond = NULL) {
    # A design file that could not be written, or a table listing a protein ID twice, says which, and what to do.
    for (at in list(cond, cond$original)) {
        if (inherits(at, c("omics_design_set_not_written", "prot_import_repeated_id"))) return(conditionMessage(at))
    }
    paste("Error saving design matrix results: the design was not saved, and any design saved before is still in use.",
        "The details are in the log. Try saving again; if it fails again, restart the app.")
}

#' A step after a stored design failed: the design is saved. DRAFT wording for the owner.
#' @noRd
omicsDesignAfterSaveFailureText <- function() {
    paste("The design was saved, but a step after saving failed. The details are in the log. If the next step does",
        "not work, restart the app.")
}

#' KIT-351. The technical detail of a failed design save, for the R log only: the message, the condition's class and
#' call, and (when the caller captured it) the innermost frames. Braces are removed (logger interpolates them).
#' @param e The condition.
#' @param frames Optional character vector of frames.
#' @noRd
logOmicsDesignSaveError <- function(e, frames = NULL) {
    call <- paste(deparse(conditionCall(e), nlines = 1L), collapse = " ")
    text <- paste0("Error saving design matrix results: ", conditionMessage(e), " [class: ",
        paste(class(e), collapse = ", "), "] [call: ", call, "]")
    if (length(frames)) text <- paste(c(text, "Traceback (innermost last):", frames), collapse = "\n")
    logger::log_error(gsub("[{}]", "", text))
    invisible(NULL)
}

#' KIT-351 (D1, D2). Runs a save step so that an error cannot end the session: the error is logged with its class,
#' call and innermost frames, any open modal removed and a plain notification shown. A silent condition (`req()`,
#' `validate()`) passes through, and outside a session (a scripted call) the original error is raised again.
#' @param operation The save step, a function of no arguments.
#' @noRd
runOmicsDesignGuardedSave <- function(operation) {
    frames <- NULL
    tryCatch(
        withCallingHandlers(operation(), error = function(e) {
            if (inherits(e, c("shiny.silent.error", "validation"))) return(invisible(NULL))
            calls <- utils::tail(sys.calls(), 12L)
            frames <<- vapply(calls, function(call) substr(paste(deparse(call, nlines = 1L), collapse = " "), 1L, 110L), "")
        }),
        error = function(e) {
            if (inherits(e, c("shiny.silent.error", "validation")) || is.null(shiny::getDefaultReactiveDomain())) stop(e)
            logOmicsDesignSaveError(e, frames)
            shiny::removeModal()
            shiny::showNotification(omicsDesignSaveFailureText(), type = "error", duration = 15)
            omicsDesignKeepRefusal(omicsDesignSaveFailureText())
            invisible(NULL)
        })
}

#' Runs a reset or a rename so that an error cannot end the session: the design is put back as it was before the press,
#' the error is logged and a plain notification shown. A silent condition (`req()`, `validate()`) passes through, and
#' outside a session the error is raised again.
#' @param state The builder's reactive values.
#' @param adapter The builder's data adapter (its `scope` and `read_data`).
#' @param action "reset" or "rename".
#' @param operation The edit, a function of no arguments.
#' @param formula An environment in which the edit sets `sent` when it writes the formula box; NULL for one that never does.
#' @noRd
runOmicsDesignGuardedEdit <- function(state, adapter, action, operation, formula = NULL) {
    fields <- intersect(c("design_matrix", "data_cln", "sample_names", "groups", "factors", "contrasts",
        "removed_samples", "renames", "snapshots", "reset_all_tick"), names(state))
    # The table as the builder holds it (proteomics: the saved reference, never read into memory here).
    held <- function() shiny::isolate(lapply(stats::setNames(fields, fields), function(name) {
        if (identical(name, "data_cln")) adapter$read_data(state$data_cln) else state[[name]]()
    }))
    # The formula box is an input of the page, not part of the state (transcriptomics has none to type in). It is put
    # back only when this edit wrote it: otherwise the box, and what is typed in it meanwhile, is left alone.
    domain <- shiny::getDefaultReactiveDomain()
    typed <- shiny::isolate(domain$input$formula_string)
    if (!is.null(formula)) formula$sent <- FALSE
    before <- NULL
    tryCatch({
        before <- adapter$scope(held)
        operation()
    }, error = function(e) {
        if (inherits(e, c("shiny.silent.error", "validation")) || is.null(shiny::getDefaultReactiveDomain())) stop(e)
        logger::log_error(gsub("[{}]", "", paste0("Design page ", action, " failed: ", conditionMessage(e))))
        no_data <- adapter$scope(function() {
            if (is.null(before)) return(FALSE)
            now <- held()
            for (name in fields) if (!identical(now[[name]], before[[name]])) state[[name]](before[[name]])
            is.null(before[["data_cln"]])
        })
        if (isTRUE(formula$sent) && !is.null(typed)) shiny::updateTextInput(domain, "formula_string", value = typed)
        shiny::removeModal()
        # DRAFT wording for the owner.
        shiny::showNotification(if (no_data) paste("Nothing was changed. This session holds no imported data. Import",
            "the data on the Import tab first.") else sprintf(paste("The %s did not finish, so the design is as",
            "it was before. Try again; if it fails again, restart the app. The details are in the log."), action),
            type = "error", duration = NULL)
        invisible(NULL)
    })
}

#' The builder's observers and outputs, created in today's order: the initial state, the sample
#' and factor dropdowns, the design table, the summaries, the adjacent outputs, the rename,
#' metadata, technical-replicate, contrast and removal edits, the reset and the save.
#' @param state The builder's reactive values (as `applyOmicsDesignResetState`) and the result's
#'   holder (`result`).
#' @param setResult The function taking the saved payload.
#' @noRd
registerOmicsDesignBuilderObservers <- function(input, output, session, dataTbl, initialState, columnMapping,
                                                configList, state, adapter, builderTexts, replicateTestid,
                                                setResult, designImported = NULL) {
    adapter$on_start(input, session, dataTbl, initialState, state)
    registerOmicsDesignFormulaSync(session, configList)
    registerOmicsDesignImportAdoption(session, initialState, state, adapter, designImported,
        function() adapter$imported(initialState, dataTbl, configList, columnMapping))
    proxyDataTable <- DT::dataTableProxy("data_table")
    registerOmicsDesignSelectionInputs(input, session, state)
    registerOmicsSampleRoleObservers(input, output, session, state)
    registerOmicsDesignOutputs(input, output, session, proxyDataTable, state, builderTexts, replicateTestid)
    registerOmicsDesignEdits(input, session, state, adapter)
    registerOmicsDesignGuidance(input, output, session, state)
    shiny::observeEvent(input$reset_changes, {
        shiny::showModal(adapter$reset_modal(input$reset_scope, session$ns))
    })
    formulaBox <- new.env(parent = emptyenv())
    shiny::observeEvent(input$confirm_reset, runOmicsDesignGuardedEdit(state, adapter, "reset", formula = formulaBox,
            operation = function() {
        scope <- input$reset_scope
        # These scopes start again from the imported data, which a reopened session does not hold.
        if (scope %in% c("all", "last_save", "sample_names") &&
                adapter$scope(function() is.null(adapter$read_data(state$data_cln)))) {
            shiny::removeModal()
            # DRAFT wording for the owner.
            shiny::showNotification(paste("Nothing was reset. This session holds no imported data. Import the data on",
                "the Import tab first."), type = "error", duration = NULL)
            return(invisible(NULL))
        }
        refused <- adapter$scope(function() resetOmicsDesignBuilder(scope,
            function() adapter$imported(initialState, dataTbl, configList, columnMapping), state$saved_design(), state,
            adapter, function(value) {
                formulaBox$sent <- TRUE
                shiny::updateTextInput(session, "formula_string", value = value)
            }))
        # VAL-1253: back to the imported sample list, the answers on sample types are asked again.
        if (identical(scope, "all") && !is.character(refused) && is.environment(state$kept_ordinary)) {
            state$kept_ordinary$runs <- character()
        }
        shiny::removeModal()
        if (inherits(refused, "omics_design_nothing_reset")) {
            shiny::showNotification(unclass(refused), type = "message", duration = 15)
        } else if (is.character(refused)) {
            shiny::showNotification(refused, type = "error", duration = NULL)
        } else shiny::showNotification(adapter$reset_toast(scope), type = "message")
    }))
    # KIT-351: the guard is outermost, so an error entering or leaving the owner's scope is caught too.
    save <- function() runOmicsDesignGuardedSave(function() adapter$scope(function() {
        clearOmicsDesignRefusal()
        if (is.null(adapter$read_data(state$data_cln))) {
            # DRAFT wording for the owner.
            showOmicsDesignRefusal(omicsDesignRefusedText(paste("Nothing was changed.",
                "This session holds no imported data. Import the data on the Import tab first, then make your changes and save the design: changes made here now",
                "are not kept through the import.")))
            return(NULL)
        }
        # KIT-314: a batch entered for some samples only is refused, naming the samples without one.
        unbatched <- omicsDesignBatchMissingRuns(state$design_matrix(), state$removed_samples())
        if (length(unbatched) > 0) {
            showOmicsDesignRefusal(omicsDesignRefusedText(omicsDesignBatchMissingText(unbatched)))
            return(NULL)
        }
        # G3-23: a comparison of a group that has no sample left is not saved.
        stale <- omicsDesignStaleContrasts(state$design_matrix(), state$removed_samples(), state$contrasts(),
            state$formula())
        if (length(stale)) {
            showOmicsDesignRefusal(omicsDesignRefusedText(paste(stale, collapse = " ")))
            return(NULL)
        }
        finalResult <- adapter$save(state$design_matrix(), state$removed_samples(), adapter$read_data(state$data_cln),
            columnMapping(), state$contrasts(), configList(), state$formula())
        if (is.null(finalResult)) {
            showOmicsDesignRefusal(omicsDesignRefusedText(builderTexts[["no_assignment"]]), "warning")
            return(NULL)
        }
        # KIT-128 (audit K128-2): the shared save refuses replicate numbers shared without the technical-replicate action.
        if (is.character(finalResult)) {
            showOmicsDesignRefusal(omicsDesignRefusedText(finalResult))
            return(NULL)
        }
        # An empty formula would be written empty while the comparisons and the analysis page assume another one.
        if (!is.null(input$formula_string) && !nzchar(trimws(input$formula_string))) {
            showOmicsDesignRefusal(paste("The design was not saved: the model formula is empty. Enter one, for example",
                "~ 0 + group, and save again."))
            return(NULL)
        }
        # G2-12: the renamed sample columns are saved with the design (wide tables; the long table is renamed itself).
        if (length(state$renames()) || length(columnMapping()$sample_renames)) {
            finalResult$sample_renames <- state$renames()
        }
        setResult(finalResult)
        state$snapshots(c(state$snapshots(), list(list(saved = finalResult$design_matrix,
            design_matrix = state$design_matrix(), removed_samples = state$removed_samples(),
            groups = state$groups(), factors = state$factors(), renames = state$renames()))))
        # a formula the save is about to refuse gets the refusal alone, not this message first
        refused <- tryCatch(length(omicsDesignFormulaErrors(finalResult$design_matrix, finalResult$config_list, "")) > 0L,
            error = function(e) FALSE)
        # G3-03: the wide omics say "saved" once, after the commit; proteomics' text here announces the work to come.
        if (!refused && identical(adapter$announce, TRUE)) {
            shiny::showNotification(builderTexts[["save_success"]], type = "message", duration = 5)
        }
    }))
    # VAL-1253: nothing is removed or left out on a name alone, so Save asks first where a name suggests a type.
    shiny::observeEvent(input$save_results, {
        if (workflowPressRefused(session)) return(invisible(NULL))
        design <- state$design_matrix()
        suggested <- omicsSuggestedSampleRoles(design, state$removed_samples())
        if (!length(suggested)) return(save())
        shiny::showModal(omicsSampleRoleQuestion(session$ns, design, suggested, state$contrasts(), state$removed_samples(), state$omic_type))
    })
    answer <- function(keep) {
        # The answer saves the design: refused while a step runs, with the question left open.
        if (workflowPressRefused(session)) return(invisible(NULL))
        design <- state$design_matrix()
        suggested <- omicsSuggestedSampleRoles(design, state$removed_samples())
        shiny::removeModal()
        if (length(suggested)) state$design_matrix(omicsAnswerSampleRoles(design, suggested, keep))
        omicsRememberOrdinary(state, names(suggested)[keep | suggested == "solvent"])
        save()
    }
    shiny::observeEvent(input$sample_roles_use, answer(keep = FALSE))
    shiny::observeEvent(input$sample_roles_keep, answer(keep = TRUE))
    invisible(NULL)
}

#' The formula box follows the configuration's formula when that changes (a formula fitted after an edit on the analysis
#' page, or an import), so that saving the design again does not bring back the earlier one.
#' @noRd
registerOmicsDesignFormulaSync <- function(session, configList) {
    shown <- new.env(parent = emptyenv())
    shiny::observe({
        formula <- configList()[["deAnalysisParameters"]][["formula_string"]]
        if (!omicsDesignScalarString(formula) || identical(formula, shown$formula)) return(invisible(NULL))
        shown$formula <- formula
        shiny::updateTextInput(session, "formula_string", value = formula)
    })
    invisible(NULL)
}

#' The initial state: the reactive values and the sample inputs, on the data and on each reset.
#' @noRd
registerOmicsDesignInitialState <- function(input, session, dataTbl, initialState, state) {
    # `key`: the tables and the sample columns the builder was last filled for, and the reset count then
    shown <- if (is.environment(state$shown_tables)) state$shown_tables else new.env(parent = emptyenv())
    initializationObserver <- shiny::observe({
        initial <- initialState()
        shiny::req(initial)
        # The same table imported again keeps what is entered and not saved; a changed one starts the page again.
        # Proteomics' own observer does this for its reference.
        # The table holds every column of the file: which of them are samples is chosen at the import (compared under
        # their imported names).
        samples <- as.character(initial$sample_names)
        renamed <- match(samples, initial$renames)
        samples[!is.na(renamed)] <- names(initial$renames)[renamed[!is.na(renamed)]]
        now <- list(dataTbl(), samples, if (is.function(state$reset_all_tick)) state$reset_all_tick())
        design <- state$design_matrix()
        entered <- is.data.frame(design) && any(!is.na(design$group) & design$group != "") || length(state$factors()) ||
            NROW(state$contrasts()) || length(state$removed_samples()) || length(state$renames())
        if (entered && identical(now, shown$key)) {
            # The working tables are taken from the new import, under the names the page gives the samples.
            renames <- state$renames()
            state$data_cln(if (length(renames)) renameOmicsDesignAssayColumns(now[[1L]], renames) else initial$data_cln)
            if (is.null(state$sample_names())) state$sample_names(initial$sample_names)
            return(invisible(NULL))
        }
        shown$key <- now
        # VAL-1253: other data may carry the same sample names, so their answers are asked again.
        if (is.environment(state$kept_ordinary)) state$kept_ordinary$runs <- character()
        state$design_matrix(initial$design_matrix)
        state$data_cln(initial$data_cln)
        state$sample_names(initial$sample_names)
        state$groups(initial$groups)
        state$factors(initial$factors)
        state$contrasts(initial$contrasts)
        state$removed_samples(character(0))
        # New data: a new list of renames and saved designs.
        state$renames(initial$renames %||% character(0))
        state$snapshots(list())
        if (length(initial$left_out)) {
            # DRAFT wording for the owner.
            shiny::showNotification(sprintf("The saved design names samples that are not in your data: %s. %s",
                paste(utils::head(initial$left_out, 10L), collapse = ", "), "They are not listed."),
                type = "warning", duration = NULL)
        }
        sortedRuns <- initial$design_matrix$Run
        for (inputId in c("sample_to_rename", "selected_runs", "samples_to_transform", "tech_rep_samples",
            "samples_to_remove")) {
            shiny::updateSelectizeInput(session, inputId, choices = sortedRuns, selected = "")
        }
        shiny::updateTextInput(session, "formula_string", value = initial$formula)
    })
    shiny::bindEvent(initializationObserver, dataTbl(), if (is.function(state$reset_all_tick)) state$reset_all_tick())
    invisible(NULL)
}

#' KIT-368. Sets the design tab's import signal after a committed import of a design: the design the session now holds
#' and the group order the import used, with a count that changes every time. Only the import routes call it (the
#' design-only import and the two resume imports); a builder Save never does, so the builder is re-seeded by an import
#' alone. The signal is a reactiveVal owned by the design frame and is not kept on the workflow bus.
#' @param signal The frame's reactiveVal, or NULL (nothing is signalled).
#' @param workflowData The workflow bus, read for the committed design and contrasts.
#' @param groupOrder The group order the import used (the recorded one or first appearance), or NULL.
#' @param kept For a folder whose design and data are the ones held: `comparisons` (they changed), `previous` (the
#'   comparisons held before) and `formula` (the new formula, or NULL). The builder then keeps the rest of its page.
#' @noRd
signalOmicsDesignImported <- function(signal, workflowData, groupOrder = NULL, kept = NULL) {
    # G1-07: the Setup summary describes the file imported before, not the other project's data that now replace it.
    # A plain environment (no application session) is read as it is: `isolate()` needs a Shiny session.
    read <- function(field) if (shiny::is.reactivevalues(workflowData)) shiny::isolate(workflowData[[field]]) else workflowData[[field]]
    if (isTRUE(read("design_folder_foreign"))) {
        log <- read("processing_log")
        log$setup_import <- NULL
        workflowData$processing_log <- log
        workflowData$design_folder_foreign <- FALSE
    }
    if (!is.function(signal)) return(invisible(NULL))
    signal(list(count = (shiny::isolate(signal())$count %||% 0L) + 1L,
        design_matrix = shiny::isolate(workflowData$design_matrix),
        contrasts_tbl = shiny::isolate(workflowData$contrasts_tbl), group_order = groupOrder, kept = kept))
    invisible(NULL)
}

#' KIT-368. The factor list that gives a recorded group order: the factor values of the groups, walked in that order
#' (`factor1`, `factor2`, `factor3`), then the other values the list already held. `trxDesignGroupLevels()` orders the groups
#' by the positions of their factor values, so this is the list that reproduces the order. When it does not (a design
#' edited outside the app), the list as it was is kept.
#' @param design The design table.
#' @param groupOrder The recorded group order, or NULL.
#' @param factors The factor list when no order is recorded (first appearance).
#' @noRd
omicsDesignFactorsForOrder <- function(design, groupOrder, factors) {
    if (!length(groupOrder)) return(factors)
    walked <- character(0)
    for (group in groupOrder) {
        first <- design[match(group, design$group), , drop = FALSE]
        for (column in intersect(c("factor1", "factor2", "factor3"), names(first))) {
            value <- as.character(first[[column]])
            if (!is.na(value) && nzchar(value)) walked <- c(walked, value)
        }
    }
    derived <- unique(c(walked, factors))
    if (identical(trxDesignGroupLevels(design, derived), as.character(groupOrder))) derived else factors
}

#' KIT-368. The builder's state after an import: the committed design on the data's runs (the builder lists only runs of
#' the data; a run of the data that the design does not hold is unassigned, a run of the design that the data does not
#' hold is left out and named), the groups and factors in the recorded group order, and the contrasts.
#' @param initial The builder's initial state (`sample_names`, else the table's `Run`).
#' @param adopted The import signal's value (`design_matrix`, `contrasts_tbl`, `group_order`).
#' @return A list: `design_matrix`, `groups`, `factors`, `contrasts` and `left_out` (runs of the design not in the data).
#' @noRd
adoptOmicsDesignImport <- function(initial, adopted) {
    dataRuns <- as.character(initial$sample_names %||% initial$design_matrix$Run)
    # The runs are the data tables' own columns: a folder saved after runs were removed still names them in the column
    # mapping, but the saved tables no longer hold them (KIT-358).
    if (!is.null(initial$sample_names) && is.list(initial$data_cln) && !is.data.frame(initial$data_cln)) {
        dataRuns <- dataRuns[dataRuns %in% unlist(lapply(initial$data_cln, names))]
    }
    design <- adopted$design_matrix
    design$Run <- as.character(design$Run)
    leftOut <- setdiff(design$Run, dataRuns)
    design <- design[design$Run %in% dataRuns, , drop = FALSE]
    # Worked out again at every save; the page does not list it.
    design$tech_rep_group <- NULL
    absent <- setdiff(dataRuns, design$Run)
    if (length(absent)) design <- dplyr::bind_rows(design, tibble::tibble(Run = absent))
    for (column in setdiff(c("group", "factor1", "factor2", "factor3", "batch"), names(design))) {
        design[[column]] <- NA_character_
    }
    for (column in setdiff(c("replicates", "tech_reps"), names(design))) design[[column]] <- NA_integer_
    assigned <- function(values) values[!is.na(values) & values != ""]
    groups <- unique(as.character(assigned(design$group)))
    factors <- character(0)
    for (column in c("factor1", "factor2", "factor3")) {
        factors <- c(factors, unique(as.character(assigned(design[[column]]))))
    }
    # G2-30: a design with groups but no factor labels offers its group names as labels.
    if (!length(factors)) factors <- groups
    groupOrder <- as.character(adopted$group_order)
    list(design_matrix = design, groups = c(intersect(groupOrder, groups), setdiff(groups, groupOrder)),
        factors = omicsDesignFactorsForOrder(design, groupOrder, unique(factors)),
        contrasts = buildOmicsDesignContrastState(adopted$contrasts_tbl, groups), left_out = leftOut)
}

#' KIT-368. The builder follows a committed import of a design (the frame's `design_imported` signal): its table, groups,
#' factors, contrasts and formula are the imported design's, the sample selections are reset as the initial state resets
#' them, and runs of the file that are not in the data are named. A Reset still returns to the initial state. This runs
#' after the initial-state observer (lower priority), so when an import also replaces the data (the resume route) both
#' give the same table and the group order wins.
#' @noRd
registerOmicsDesignImportAdoption <- function(session, initialState, state, adapter, designImported, imported = NULL) {
    if (!is.function(designImported)) return(invisible(NULL))
    shiny::observeEvent(designImported(), {
        adopted <- designImported()
        shiny::req(is.list(adopted), is.data.frame(adopted$design_matrix))
        # I368-12 (as KIT-351): an error here is logged and shown in one plain line; it does not end the session.
        if (isTRUE(adopted$restore)) {
            tryCatch(adapter$scope(function() restoreOmicsDesignFromSession(adopted, imported, state, adapter,
                function(value) shiny::updateTextInput(session, "formula_string", value = value))),
                error = function(e) {
                    if (inherits(e, "shiny.silent.error")) stop(e)
                    logOmicsDesignSaveError(e)
                    # DRAFT wording for the owner.
                    shiny::showNotification("The saved design could not be shown on the Design page.", type = "error",
                        duration = 15)
                })
            return(invisible(NULL))
        }
        couldNotShow <- function(e) {
            if (inherits(e, "shiny.silent.error")) stop(e)
            logOmicsDesignSaveError(e)
            # DRAFT wording for the owner.
            shiny::showNotification(paste("The design was imported, but the builder could not show it.",
                "Use Reset to show it."), type = "error", duration = 15)
        }
        if (!is.null(adopted$kept)) {
            tryCatch(adapter$scope(function() adoptOmicsDesignComparisons(session, adopted, state)),
                error = couldNotShow)
            return(invisible(NULL))
        }
        tryCatch(adapter$scope(function() {
            initial <- initialState()
            shiny::req(initial)
            # As the seed and Reset set them: the design is on the data's own run names, so the data and the sample
            # names are the initial ones (a rename made in the builder before the import is undone).
            state$data_cln(initial$data_reference %||% initial$data_cln)
            # The renames go with the tables: those of an earlier save, not the unsaved ones just undone.
            state$renames(initial$renames %||% character(0))
            if (!is.null(initial$sample_names)) {
                state$sample_names(initial$sample_names)
                # The wide omics keep their tables as a saved reference: the runs are read from the tables themselves
                # (I368-10). Proteomics' long table is not read.
                initial$data_cln <- adapter$read_data(state$data_cln)
            }
            seeded <- adoptOmicsDesignImport(initial, adopted)
            # The selection observer runs in this flush when the table changes (and only then): it must not put the old
            # selections back.
            if (!identical(seeded$design_matrix, shiny::isolate(state$design_matrix())) ||
                length(shiny::isolate(state$removed_samples()))) state$selections_reset(TRUE)
            omicsRememberImported(state, seeded$design_matrix)
            state$design_matrix(seeded$design_matrix)
            state$groups(seeded$groups)
            state$factors(seeded$factors)
            state$contrasts(seeded$contrasts)
            state$removed_samples(character(0))
            for (inputId in c("sample_to_rename", "selected_runs", "samples_to_transform", "tech_rep_samples",
                "samples_to_remove")) {
                shiny::updateSelectizeInput(session, inputId, choices = seeded$design_matrix$Run, selected = "")
            }
            shiny::updateTextInput(session, "formula_string", value = initial$formula)
            if (length(seeded$left_out)) {
                # DRAFT wording for the owner.
                shiny::showNotification(sprintf("%d %s in the design file %s not in your data and %s left out: %s.",
                    length(seeded$left_out), if (length(seeded$left_out) == 1L) "run" else "runs",
                    if (length(seeded$left_out) == 1L) "is" else "are",
                    if (length(seeded$left_out) == 1L) "was" else "were",
                    paste(utils::head(seeded$left_out, 10L), collapse = ", ")), type = "warning", duration = 15)
            }
        }), error = couldNotShow)
    }, ignoreInit = TRUE, priority = -1)
    invisible(NULL)
}

#' An import of a folder whose design and data are the ones held: the builder takes the imported comparisons (when they
#' changed) and formula, and keeps what is entered and not saved on the rest of the page. Comparisons entered or removed
#' and not saved, and a formula typed and not saved, give way to the imported ones, and one line says so.
#' @param adopted The import signal's value; `kept` as `finishOmicsImportUnchanged()` gives it.
#' @noRd
adoptOmicsDesignComparisons <- function(session, adopted, state) {
    kept <- adopted$kept
    replaced <- character()
    if (isTRUE(kept$comparisons)) {
        groups <- unique(stats::na.omit(as.character(adopted$design_matrix$group)))
        pairs <- function(x) if (NROW(x)) sort(paste(x$numerator, x$denominator)) else character()
        held <- pairs(shiny::isolate(state$contrasts()))
        imported <- buildOmicsDesignContrastState(adopted$contrasts_tbl, groups)
        if (!identical(held, pairs(buildOmicsDesignContrastState(kept$previous, groups))) &&
                !identical(held, pairs(imported))) {
            replaced <- "comparisons"
        }
        state$contrasts(imported)
    }
    if (length(kept$formula)) {
        bare <- function(x) gsub("[[:space:]]", "", x)
        typed <- shiny::isolate(session$input$formula_string)
        if (length(typed) && length(kept$previousFormula) &&
                !bare(typed) %in% bare(c(kept$previousFormula, kept$formula))) {
            replaced <- c(replaced, "model formula")
        }
        shiny::updateTextInput(session, "formula_string", value = kept$formula)
    }
    if (length(replaced)) {
        # DRAFT wording for the owner.
        shiny::showNotification(if (identical(replaced, "model formula"))
            "The model formula you had not saved was replaced by the imported one." else
            sprintf("%s you had not saved were replaced by the imported ones.",
                if (length(replaced) == 2L) "The comparisons and model formula" else "Comparisons"),
            type = "warning", duration = 15)
    }
    invisible(NULL)
}

#' The sample selections (the runs not removed, natural-sorted) and the factor and group dropdowns. A box is sent new
#' choices only when they changed; the browser keeps its selection where it is still offered
#' (`omicsDesignKeepChoices()`), and only an import empties it from here.
#' @noRd
registerOmicsDesignSelectionInputs <- function(input, session, state) {
    sent <- new.env(parent = emptyenv())
    refresh <- function(update, inputId, choices, clear, empty) {
        if (!clear && identical(sent[[inputId]], choices)) return(invisible(NULL))
        sent[[inputId]] <- choices
        update(session, inputId, choices = choices, selected = if (clear) empty)
    }
    # TRUE once for a flag an import raised.
    raised <- function(flag) {
        set <- isTRUE(shiny::isolate(flag()))
        if (set) flag(FALSE)
        set
    }
    shiny::observe({
        currentDesignMatrix <- state$design_matrix()
        shiny::req(currentDesignMatrix)
        allRuns <- gtools::mixedsort(currentDesignMatrix$Run)
        availableRuns <- allRuns[!allRuns %in% state$removed_samples()]
        # KIT-368: every box, after an import.
        adopted <- raised(state$selections_reset)
        for (inputId in c("sample_to_rename", "selected_runs", "samples_to_transform", "tech_rep_samples",
            "samples_to_remove")) {
            refresh(shiny::updateSelectizeInput, inputId, availableRuns, adopted,
                if (identical(inputId, "sample_to_rename")) "" else character(0))
        }
    })
    shiny::observe({
        currentFactors <- state$factors()
        currentGroups <- state$groups()
        for (inputId in c("factor1_select", "factor2_select", "factor3_select", "contrast_group1",
            "contrast_group2")) {
            factorBox <- startsWith(inputId, "factor")
            # VAL-1253: a group of pooled or QC samples only is not offered for a comparison.
            choices <- c("", if (factorBox) currentFactors else
                omicsComparableGroups(currentGroups, state$design_matrix(), state$removed_samples()))
            refresh(shiny::updateSelectInput, inputId, choices, FALSE)
        }
    })
    invisible(NULL)
}

#' The text of the Information box.
#' @noRd
formatOmicsDesignSessionInfo <- function(activeDesignMatrix, factors, contrasts) {
    paste0(
        "Total samples: ", nrow(activeDesignMatrix), "\n",
        "Assigned samples: ", sum(!is.na(activeDesignMatrix[["group"]])), "\n",
        "Available factors: ", if (length(factors)) paste(factors, collapse = ", ") else "none", "\n",
        "Comparisons: ", if (is.data.frame(contrasts)) nrow(contrasts) else 0L
    )
}

#' The design table's column heads on screen.
#' @noRd
omicsDesignColumnHeads <- function(columns) {
    heads <- c(Run = "Sample", group = "Group", factor1 = "Factor 1", factor2 = "Factor 2", factor3 = "Factor 3",
        replicates = "Biological replicate", tech_reps = "Technical replicate", batch = "Batch",
        sample_role = "Sample type")
    found <- columns %in% names(heads)
    columns[found] <- unname(heads[columns[found]])
    columns
}

#' The columns without any entry, hidden on screen (never in the file). Targets count the row numbers as column 0.
#' @noRd
omicsDesignHiddenColumns <- function(table) {
    empty <- which(vapply(table, function(x) all(is.na(x) | !nzchar(as.character(x))), logical(1)))
    if (length(empty)) list(list(visible = FALSE, targets = unname(empty))) else list()
}

#' The builder's outputs: the design table (rendered, then replaced in place), the technical
#' replicate, removal and contrast-note texts, the factor and contrast lists, the range preview and
#' the replicate-start input.
#' @noRd
registerOmicsDesignOutputs <- function(input, output, session, proxyDataTable, state, builderTexts, replicateTestid) {
    activeTable <- function(designMatrix) designMatrix |> dplyr::filter(!Run %in% state$removed_samples())
    output$data_table <- DT::renderDT({
        currentDesignMatrix <- state$design_matrix()
        shiny::req(currentDesignMatrix)
        shown <- activeTable(currentDesignMatrix)
        DT::datatable(shown, selection = "none", colnames = omicsDesignColumnHeads(names(shown)),
            options = list(pageLength = 25, scrollX = TRUE, columnDefs = omicsDesignHiddenColumns(shown)))
    })
    shiny::observe({
        shiny::req(proxyDataTable)
        currentDesignMatrix <- state$design_matrix()
        shiny::req(currentDesignMatrix)
        DT::replaceData(proxyDataTable, activeTable(currentDesignMatrix), resetPaging = FALSE)
    })
    output$tech_rep_summary <- shiny::renderText({
        currentDesignMatrix <- state$design_matrix()
        shiny::req(currentDesignMatrix)
        formatOmicsDesignTechRepSummary(currentDesignMatrix)
    })
    output$removed_samples_display <- shiny::renderText({
        formatOmicsDesignRemovedSamples(state$removed_samples())
    })
    # The "Information" box, as the first design applet showed it (commit 3fbf24194): the table's size, the assigned samples,
    # the factors and the contrasts. The samples are those of the table shown (removed runs are not counted).
    output$session_info <- shiny::renderText({
        currentDesignMatrix <- state$design_matrix()
        shiny::req(currentDesignMatrix)
        formatOmicsDesignSessionInfo(activeTable(currentDesignMatrix), state$factors(), state$contrasts())
    })
    output$contrast_factors_info <- shiny::renderText({
        formatOmicsDesignContrastFactorsInfo(state$formula(), builderTexts, state$design_matrix())
    })
    # KIT-331 (VAL-810): the residual degrees of freedom of the formula as typed and the design table, before any
    # unwanted-variation factors; not transcriptomics (its tab does not use the formula). A draft wording (VAL-816).
    output$residual_df_line <- shiny::renderUI({
        omic <- state$omic_type %||% ""
        design <- state$design_matrix()
        # a value from the start: an output that never had one keeps Shiny's busy circle
        if (identical(omic, "transcriptomics") || !is.data.frame(design) || !nzchar(input$formula_string %||% ""))
            return(NULL)
        # before two groups have samples there is no model to count; DRAFT wording for the owner
        if (length(unique(design$group[!is.na(design$group) & design$group != ""])) < 2L) return(shiny::p(
            "Samples left over for the differential model: counted once at least two groups have samples."))
        daPlannedResidualDfTags(design, input$formula_string, omicsDesignControlListFeatures(omic),
            lead = omicGuiRuvTexts("features")[["da_df_planned_lead"]])
    })
    output$available_factors_display <- shiny::renderUI({
        currentFactors <- state$factors()
        shiny::p(if (length(currentFactors) == 0) {
            "No factors defined yet (use the 'Group labels' tab)."
        } else {
            paste(currentFactors, collapse = ", ")
        })
    })
    output$defined_contrasts_display <- shiny::renderUI({
        contrastData <- state$contrasts()
        if (is.null(contrastData) || nrow(contrastData) == 0) return(shiny::p("No comparisons defined yet."))
        contrastLines <- buildOmicsDesignSaveContrastsTable(contrastData, state$formula(),
            state$design_matrix())$full_format
        stale <- omicsDesignStaleContrasts(state$design_matrix(), state$removed_samples(), contrastData, state$formula())
        shiny::tagList(lapply(seq_along(contrastLines), function(i) {
            name <- contrastData$contrast_name[[i]]
            omicsDesignContrastLine(contrastLines[[i]], name, unname(stale[name]), session$ns("remove_contrast"))
        }))
    })
    output$range_preview <- shiny::renderText({
        currentSamplesToTransform <- input$samples_to_transform
        currentRangeStart <- input$range_start
        currentRangeEnd <- input$range_end
        shiny::req(currentSamplesToTransform)
        shiny::req(currentRangeStart, currentRangeEnd)
        formatOmicsDesignRangePreview(currentSamplesToTransform, currentRangeStart, currentRangeEnd)
    })
    output$replicate_inputs <- shiny::renderUI({
        currentSelectedRuns <- input$selected_runs
        shiny::req(currentSelectedRuns)
        replicateInput <- shiny::numericInput(session$ns("replicate_start"),
            paste("Starting replicate number for", length(currentSelectedRuns), builderTexts[["replicate_suffix"]]),
            value = 1, min = 1)
        if (is.na(replicateTestid)) replicateInput else testid(replicateInput, replicateTestid)
    })
    invisible(NULL)
}

#' The design edits: the single and bulk rename, the factor, the metadata assignment, the
#' technical replicates, the contrast and the run removal.
#' @noRd
registerOmicsDesignEdits <- function(input, session, state, adapter) {
    applyRename <- function(renameMap) {
        # A18, G2-19: a rename that would give two samples one name, or leave one empty, is refused.
        renameMap <- stats::setNames(trimws(unname(renameMap)), names(renameMap))
        refusal <- if (is.function(adapter$rename_refusal)) adapter$rename_refusal(state$design_matrix(), renameMap)
        # A wide table's sample names are its column names: the other columns' names are taken.
        if (is.null(refusal) && !is.null(adapter$other_columns)) {
            refusal <- omicsDesignColumnNameRefusal(state$design_matrix(), renameMap,
                adapter$other_columns(adapter$read_data(state$data_cln)))
        }
        if (!is.null(refusal)) {
            shiny::showNotification(refusal, type = "error", duration = NULL)
            return(invisible(NULL))
        }
        renamed <- adapter$rename(state$design_matrix(), adapter$read_data(state$data_cln), state$sample_names(),
            renameMap)
        state$design_matrix(omicsRenameRemembered(state, renamed$designMatrix, renameMap))
        state$data_cln(renamed$assayList)
        state$sample_names(renamed$sampleNames)
        state$renames(omicsDesignComposeRenames(state$renames(), renameMap))
    }
    shiny::observeEvent(input$rename_sample, runOmicsDesignGuardedEdit(state, adapter, "rename", function() {
        adapter$scope(function() {
            shiny::req(input$sample_to_rename, input$new_sample_name)
            applyRename(stats::setNames(input$new_sample_name, input$sample_to_rename))
            omicsDesignPressUsed(session, list(new_sample_name = input$new_sample_name))
            shiny::updateTextInput(session, "new_sample_name", value = "")
        })
    }))
    shiny::observeEvent(input$bulk_rename, runOmicsDesignGuardedEdit(state, adapter, "rename", function() {
        adapter$scope(function() {
            shiny::req(input$samples_to_transform)
            applyRename(buildOmicsDesignBulkRenameMap(input$samples_to_transform, input$transform_mode,
                input$range_start, input$range_end))
        })
    }))
    shiny::observeEvent(input$add_factor, {
        shiny::req(input$new_factor)
        state$factors(appendOmicsDesignFactorName(state$factors(), input$new_factor))
        omicsDesignPressUsed(session, list(new_factor = input$new_factor))
        shiny::updateTextInput(session, "new_factor", value = "")
    })
    assignedAt <- -Inf
    shiny::observeEvent(input$assign_metadata, {
        if (!shiny::isTruthy(input$selected_runs) || !shiny::isTruthy(input$factor1_select)) {
            # The second click of a double press finds the boxes the first one emptied: nothing is said then.
            # DRAFT wording for the owner.
            if (proc.time()[["elapsed"]] - assignedAt > 1) shiny::showNotification(paste("Nothing was assigned: choose one",
                "or more samples and a label in Factor 1, then press \"Assign\"."), type = "warning",
                id = session$ns("assign_nothing_chosen"))
            return(invisible(NULL))
        }
        fromNames <- isTRUE(input$replicate_from_names)
        # KIT-337: numbers taken from the names are never guessed; names without them are refused with the reason.
        if (fromNames && is.null(omicsDesignReplicateNumbersFromNames(input$selected_runs))) {
            shiny::showNotification(omicsDesignReplicateNamesRefusalText(), type = "error")
            return(invisible(NULL))
        }
        # An untyped box (NULL) keeps the earlier behaviour; an emptied or unusable one is refused, nothing changed.
        start <- input$replicate_start
        if (!fromNames && !is.null(start) && !omicsDesignUsableReplicateNumber(start)) {
            # DRAFT wording for the owner.
            shiny::showNotification("Starting replicate number must be a whole number of 1 or more, so nothing was assigned.",
                type = "error")
            return(invisible(NULL))
        }
        updatedDesignMatrix <- adapter$assign_metadata(state$design_matrix(), input$selected_runs,
            input$factor1_select, input$factor2_select, input$factor3_select, input$replicate_start, fromNames)
        # KIT-392, KIT-445 item 7: a successful Assign empties the sample box and the three factor boxes of what it used;
        # a refused Assign returned above and keeps it.
        factorBoxes <- c("factor1_select", "factor2_select", "factor3_select")
        omicsDesignPressUsed(session, lapply(stats::setNames(nm = c("selected_runs", factorBoxes)),
            function(inputId) input[[inputId]]))
        state$design_matrix(updatedDesignMatrix)
        shiny::updateSelectizeInput(session, "selected_runs", selected = character(0))
        for (inputId in factorBoxes) shiny::updateSelectInput(session, inputId, selected = "")
        state$groups(listOmicsDesignAssignedGroups(updatedDesignMatrix))
        assignedAt <<- proc.time()[["elapsed"]]
        # KIT-337 (VAL-826): a warning only, never a refusal; no number changes.
        if (!fromNames) {
            gapWarning <- omicsDesignReplicateGapWarning(input$selected_runs, updatedDesignMatrix$replicates[
                match(input$selected_runs, updatedDesignMatrix$Run)])
            if (!is.null(gapWarning)) shiny::showNotification(gapWarning, type = "warning", duration = NULL)
        }
        if (is.function(state$assigned)) {
            rows <- which(updatedDesignMatrix$Run %in% input$selected_runs)
            state$assigned(list(runs = updatedDesignMatrix$Run[rows], group = updatedDesignMatrix$group[rows][1L]))
        }
    })
    shiny::observeEvent(input$assign_batch, {
        shiny::req(input$selected_runs)
        batchValue <- trimws(input$batch_value %||% "")
        state$design_matrix(applyOmicsDesignBatchAssignment(state$design_matrix(), input$selected_runs, batchValue))
        shiny::showNotification(paste(if (nzchar(batchValue)) "Batch assigned to" else "Batch removed from",
            length(input$selected_runs), "sample(s)."), type = "message")
    })
    shiny::observeEvent(input$assign_tech_reps, {
        shiny::req(input$tech_rep_samples)
        assignment <- adapter$tech_reps(state$design_matrix(), input$tech_rep_samples,
            input$tech_rep_assignment_mode, input$manual_replicate_number)
        if (isTRUE(assignment$ok)) {
            # KIT-256 (VAL-249): the selection is emptied after a successful Assign; a refused one keeps it.
            omicsDesignPressUsed(session, list(tech_rep_samples = input$tech_rep_samples))
            state$design_matrix(assignment$designMatrix)
            shiny::updateSelectizeInput(session, "tech_rep_samples", selected = character(0))
        }
        shiny::showNotification(assignment$message, type = assignment$type)
    })
    shiny::observeEvent(input$add_contrast, {
        refusal <- omicsDesignContrastRefusal(state$contrasts(), input$contrast_group1, input$contrast_group2)
        if (!is.null(refusal)) {
            shiny::showNotification(refusal, type = "warning", duration = 10)
            return(invisible(NULL))
        }
        state$contrasts(appendOmicsDesignContrast(state$contrasts(), input$contrast_group1, input$contrast_group2))
    })
    shiny::observeEvent(input$remove_contrast, {
        current <- state$contrasts()
        state$contrasts(current[current$contrast_name != input$remove_contrast, , drop = FALSE])
    })
    shiny::observeEvent(input$remove_samples, {
        shiny::req(input$samples_to_remove)
        samplesToRemove <- input$samples_to_remove
        design <- state$design_matrix()
        kept <- function(removed) design[!design$Run %in% removed, , drop = FALSE]
        single <- if (is.data.frame(design)) daOneSampleRemovalNotice(kept(state$removed_samples()),
            kept(c(state$removed_samples(), samplesToRemove)))
        if (length(single)) shiny::showNotification(single, type = "warning", duration = 15)
        state$removed_samples(appendOmicsDesignRemovedSamples(state$removed_samples(), samplesToRemove))
        omicsDesignPressUsed(session, list(samples_to_remove = samplesToRemove))
        shiny::updateSelectizeInput(session, "samples_to_remove", selected = "")
        shiny::showNotification(paste("Removed", length(samplesToRemove), "sample(s) from analysis."), type = "message")
    })
    invisible(NULL)
}
