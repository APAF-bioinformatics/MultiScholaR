# The design page as at c088293f2: two alert blocks (audit probe, not for merge).
mod_omic_design_ui <- function(id, config) {
    validateOmicGuiConfig(config)
    ns <- shiny::NS(id)
    design <- config$design
    shiny::tagList(
        # Proteomics' commit hook reports its UniProt step's progress to this handler (KIT-103 W6).
        if (identical(design$commit, "prot_hook")) protDesignUniprotProgressScript(),
        shiny::fluidRow(shiny::column(12, shiny::wellPanel(
        shiny::fluidRow(
            shiny::column(8, shiny::h3("Design Matrix Builder")),
            if (!is.null(design$design_import)) shiny::column(4, omicsDesignTestid(
                shiny::actionButton(ns("show_import_modal"), "Import Existing Design", icon = shiny::icon("folder-open"),
                    class = "btn-info pull-right"), design, "import_existing"))),
        shiny::p(design$help),
        if (isTRUE(design$multi_assay_banner)) shiny::div(class = "alert alert-info", style = "margin-top: 10px;",
            shiny::icon("info-circle"), shiny::tags$strong(" Multi-Assay Workflow: "),
            "Design applies uniformly across all assay modes (LCMS_Pos, LCMS_Neg, GCMS, etc.). ",
            "Sample assignments and contrasts are shared."),
        shiny::conditionalPanel(condition = paste0("output['", ns("data_available"), "']"),
            omicsDesignControlListUi(ns, config),
            omicsDesignBuilderSlotUi(ns, config),
            shiny::hr(),
            shiny::h3("Saved Results Preview"),
            shiny::p(design$preview_text),
            shiny::conditionalPanel(condition = paste0("output['", ns("design_matrix_exists"), "']"),
                shiny::wellPanel(
                    shiny::h4("Current Design Matrix"),
                    DT::DTOutput(ns("design_matrix_preview")),
                    shiny::br(),
                    shiny::h4("Defined Contrasts"),
                    DT::DTOutput(ns("contrasts_preview")),
                    if (isTRUE(design$preview_assays)) shiny::tagList(shiny::br(), shiny::h4("Assays Included"),
                        shiny::verbatimTextOutput(ns("assays_preview")))))),
        shiny::conditionalPanel(condition = paste0("!output['", ns("data_available"), "'] && !output['", ns("rds_loaded"), "']"),
            shiny::div(class = "alert alert-info", shiny::icon("info-circle"), design$no_data_text)),
        shiny::conditionalPanel(condition = paste0("!output['", ns("data_available"), "'] && output['", ns("rds_loaded"), "']"),
            shiny::div(class = "alert alert-info", shiny::icon("info-circle"), omicsDesignRdsLoadedText()))))))
}
