#' Proteomics Design Matrix Builder Module
#'
#' A Shiny module for building a proteomics design matrix inside the
#' MultiScholaR application.
#'
#' @name designMatrixBuilderModule
NULL

#' Design Matrix Builder UI Module
#'
#' @param id Module ID.
#' @return A fluidPage containing the UI for the design matrix builder.
#' 
#' @note **ARCHITECTURAL EXCEPTION**: This module is designed as a standalone component
#' callable from R Markdown workflows, not integrated into the main Shiny app workflow.
#' Therefore, it returns `fluidPage()` instead of `tagList()`, and uses reactive expressions
#' instead of `workflow_data` for state management. This is an intentional deviation from
#' the standard Golem module pattern.
#' 
#' @rdname designMatrixBuilderModule
#' @export
mod_prot_design_builder_ui <- function(id) {
    ns <- shiny::NS(id)
    # The UI is extensive, so it is defined here. It is based on the
    # createDesignMatrixUi function from the original shiny_applets.R file.
    shiny::fluidPage(
        shiny::h2("Design Matrix Builder"), # G6-08: titlePanel also renamed the page, and every table export with it
        shiny::p(integrationGuiTexts()[["design_pairing_note"]]),

        # Main layout
        shiny::fluidRow(
            # Management tools and Info panel on the left
            shiny::column(
                4,
                shiny::wellPanel(
                    shiny::tabsetPanel(
                        id = ns("main_tabs"),
                        # Sample renaming tab
                        shiny::tabPanel(
                            "Rename Samples",
                            shiny::h4("Individual Rename"),
                            shiny::fluidRow(
                                shiny::column(6, shiny::selectizeInput(ns("sample_to_rename"), "Select Sample:",
                                    choices = NULL # Will be populated by server
                                )),
                                shiny::column(6, shiny::textInput(ns("new_sample_name"), "New Name:"))
                            ),
                            shiny::actionButton(ns("rename_sample"), "Rename"),
                            shiny::hr(),
                            shiny::h4("Bulk Rename"),
                            shiny::selectizeInput(ns("samples_to_transform"), "Select Samples:",
                                choices = NULL, # Will be populated by server
                                multiple = TRUE
                            ),
                            shiny::radioButtons(ns("transform_mode"), "Transformation Mode:",
                                choices = c(
                                    "Keep Text BEFORE First Underscore" = "before_underscore",
                                    "Keep Text AFTER Last Underscore" = "after_underscore",
                                    "Extract by Position" = "range"
                                )
                            ),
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
                                "name is refused."
                            )),
                            shiny::conditionalPanel(
                                condition = paste0("input['", ns("transform_mode"), "'] == 'range'"),
                                shiny::numericInput(ns("range_start"), "First part to keep:", 1, min = 1),
                                shiny::numericInput(ns("range_end"), "Last part to keep:", 1, min = 1),
                                shiny::h5("Preview (First Selected Sample):"),
                                shiny::verbatimTextOutput(ns("range_preview"))
                            ),
                            shiny::actionButton(ns("bulk_rename"), "Apply Transformation")
                        ),

                        # Remove samples tab
                        shiny::tabPanel(
                            "Remove Samples",
                            shiny::h4("Remove Samples from Analysis"),
                            shiny::helpText(shiny::HTML(
                                "Select samples you want to exclude from the analysis. ",
                                "Removed samples will not appear in the design matrix or be included in downstream analysis. ",
                                "You can restore removed samples using the 'Settings' tab reset functionality."
                            )),
                            shiny::selectizeInput(ns("samples_to_remove"), "Select Samples to Remove:",
                                choices = NULL, # Will be populated by server
                                multiple = TRUE
                            ),
                            shiny::actionButton(ns("remove_samples"), "Remove Selected Samples",
                                class = "btn-danger",
                                icon = shiny::icon("trash")
                            ),
                            shiny::hr(),
                            shiny::h5("Currently Removed Samples"),
                            shiny::verbatimTextOutput(ns("removed_samples_display"))
                        ),

                        # Factor management tab
                        shiny::tabPanel(
                            "Factors",
                            shiny::h4("Add New Group Label"),
                            testid(
                                shiny::textInput(ns("new_factor"), "New group label (for example KO, WT, Control):"),
                                "prot-design-new-factor"
                            ),
                            testid(
                                shiny::actionButton(ns("add_factor"), "Add group label"),
                                "prot-design-add-factor"
                            )
                        ),

                        # Metadata assignment tab
                        shiny::tabPanel(
                            "Assign Metadata",
                            shiny::h4("Assign Metadata"),
                            testid(shiny::selectizeInput(ns("selected_runs"), "Select Runs:",
                                choices = NULL, # Will be populated by server
                                multiple = TRUE
                            ), "prot-design-selected-runs"),
                            testid(shiny::selectInput(ns("factor1_select"), "Select Factor 1:", choices = c("")), "prot-design-factor1"),
                            testid(shiny::selectInput(ns("factor2_select"), "Select Factor 2:", choices = c("")), "prot-design-factor2"),
                            testid(shiny::selectInput(ns("factor3_select"), "Select Factor 3:", choices = c("")), "prot-design-factor3"),
                            shiny::uiOutput(ns("replicate_inputs")),
                            omicsDesignReplicateNameControl(ns),
                            testid(
                                shiny::actionButton(ns("assign_metadata"), "Assign"),
                                "prot-design-assign-metadata"
                            ),
                            omicsDesignBatchControls(ns)
                        ),

                        # Technical replicates tab
                        shiny::tabPanel(
                            "Technical Replicates",
                            shiny::h4("Assign Technical Replicates"),
                            shiny::helpText(shiny::HTML(
                                "Select samples that are technical replicates of each other. ",
                                "These samples will be grouped under the same biological replicate number ",
                                "and assigned distinct technical replicate numbers.<br><br>",
                                "<b>Example:</b> If you select samples 3A, 3B, 3C with replicate numbers 3, 4, 5, ",
                                "they will all be assigned replicate number 3, with tech_reps 1, 2, 3 respectively."
                            )),
                            shiny::selectizeInput(ns("tech_rep_samples"), "Select Technical Replicates:",
                                choices = NULL, # Will be populated by server
                                multiple = TRUE
                            ),
                            shiny::radioButtons(ns("tech_rep_assignment_mode"), "Assignment Mode:",
                                choices = c(
                                    "Use lowest replicate number" = "lowest",
                                    "Use first selected sample's replicate" = "first",
                                    "Specify replicate number" = "manual"
                                )
                            ),
                            shiny::conditionalPanel(
                                condition = paste0("input['", ns("tech_rep_assignment_mode"), "'] == 'manual'"),
                                shiny::numericInput(ns("manual_replicate_number"), "Replicate Number:", 
                                    value = 1, min = 1)
                            ),
                            shiny::actionButton(ns("assign_tech_reps"), "Assign Technical Replicates", 
                                class = "btn-primary"),
                            shiny::hr(),
                            shiny::h5("Current Technical Replicate Assignments"),
                            shiny::verbatimTextOutput(ns("tech_rep_summary"))
                        ),

                        # Contrast tab
                        shiny::tabPanel(
                            "Contrasts",
                            shiny::h4("Define Contrasts"),
                            testid(shiny::selectInput(ns("contrast_group1"), "Group 1:", choices = c("")), "prot-design-contrast-group1"),
                            testid(shiny::selectInput(ns("contrast_group2"), "Group 2:", choices = c("")), "prot-design-contrast-group2"),
                            shiny::verbatimTextOutput(ns("contrast_factors_info")),
                            testid(
                                shiny::actionButton(ns("add_contrast"), "Add Contrast"),
                                "prot-design-add-contrast"
                            )
                        ),

                        # Formula tab
                        shiny::tabPanel(
                            "Formula",
                            shiny::h4("Model Formula"),
                            shiny::textInput(ns("formula_string"), "Formula:",
                                value = "" # Will be populated by server
                            ),
                            # KIT-331 (VAL-810): the residual degrees of freedom of the formula as typed
                            shiny::uiOutput(ns("residual_df_line"))
                        ),

                        # Settings tab for global operations
                        shiny::tabPanel(
                            "Settings",
                            shiny::h4("Session Management"),
                            shiny::p("Reset options allow you to revert changes made during this session."),
                            shiny::div(
                                style = "margin-top: 15px;",
                                shiny::selectInput(ns("reset_scope"), "Reset Scope:",
                                    choices = c(
                                        "All Changes" = "all",
                                        "Sample Names Only" = "sample_names",
                                        "Removed Samples Only" = "removed_samples",
                                        "Group labels and all assignments" = "factors",
                                        "Contrasts Only" = "contrasts",
                                        "Formula Only" = "formula"
                                    ),
                                    selected = "all"
                                )
                            ),
                            shiny::div(
                                style = "margin-top: 15px;",
                                shiny::actionButton(ns("reset_changes"), "Reset to Initial State",
                                    class = "btn-warning",
                                    icon = shiny::icon("rotate-left"),
                                    width = "100%"
                                )
                            ),
                            shiny::hr(),
                            shiny::h4("Information"),
                            shiny::verbatimTextOutput(ns("session_info"))
                        )
                    )
                ),

                # Information & Assignments Panel
                shiny::wellPanel(
                    shiny::h4("Information & Assignments"),
                    shiny::helpText(shiny::HTML(
                        "<b>Groups:</b> A group is a set of runs treated alike in the analysis, for ",
                        "example KO and WT. In the 'Factors' tab, type each label your samples can have ",
                        "(for example KO and WT). For a design with two kinds of condition (for example ",
                        "genotype and treatment), add the labels of both (KO, WT, Treated, Untreated). ",
                        "Then, in the 'Assign Metadata' tab, select runs and choose their labels in ",
                        "Factor 1, Factor 2 and Factor 3 (up to three). The group is the chosen labels ",
                        "joined by '_', for example KO_Treated. Runs left without a group cannot be saved."
                    )),
                    shiny::helpText(shiny::HTML(
                        "<b>Technical Replicates:</b> These are repeated measurements of the same biological sample ",
                        "(e.g., multiple injections or runs of the same sample). Use the 'Technical Replicates' tab to group ",
                        "samples that are technical replicates. They will share the same biological replicate number but have ",
                        "distinct technical replicate numbers."
                    )),
                    # G3-10: what the replicates are used for depends on the route.
                    shiny::uiOutput(ns("technical_use_note")),
                    shiny::helpText(shiny::HTML(
                        "<b>Contrasts:</b> These define the specific statistical comparisons you want to make ",
                        "between the groups you've defined (e.g., 'TreatmentA vs Control', 'Timepoint2 vs Timepoint1'). ",
                        "Contrasts are essential for differential expression/abundance analysis, allowing the statistical model ",
                        "to test specific hypotheses about differences between your experimental groups. Define them in the 'Contrasts' tab ",
                        "after assigning metadata and creating groups."
                    )),
                    shiny::hr(),
                    shiny::h5("Available Factors (Defined in 'Factors' Tab)"),
                    shiny::uiOutput(ns("available_factors_display")),
                    shiny::hr(),
                    shiny::h5("Defined Contrasts"),
                    shiny::uiOutput(ns("defined_contrasts_display"))
                )
            ),

            # Design matrix display on the right
            shiny::column(
                8,
                omicsSampleRolePanel(ns),
                shiny::wellPanel(
                    shiny::h4("Current Design Matrix (All Runs) - Proteomics"),
                    DT::DTOutput(ns("data_table"))
                ),
                # The save button is now the primary action for the module to return data.
                # The parent module will handle closing/hiding this UI.
                testid(shiny::actionButton(ns("save_results"), "Save Design",
                    class = "btn-primary",
                    icon = shiny::icon("save"),
                    style = "float: right;"
                ), "prot-design-save")
            )
        )
    )
}
