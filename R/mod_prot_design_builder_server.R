#' Design Matrix Builder Server Module
#' Design Matrix Builder Server Module
#'
#' @param id Module ID.
#' @param data_tbl A reactive expression that returns the data table.
#' @param config_list A reactive expression that returns the main configuration list.
#' @param column_mapping A reactive expression that returns the column mapping list.
#' @param design_imported Optional reactiveVal set by the design tab after a committed import of a design; the
#'   builder then adopts that design. NULL (the default) leaves the builder as it was.
#'
#' @note **ARCHITECTURAL EXCEPTION**: This module uses reactive expressions instead of
#' `workflow_data` because it is designed as a standalone component callable from
#' R Markdown workflows. This is an intentional deviation from the standard Golem
#' module pattern.
#' 
#' @rdname designMatrixBuilderModule
#' @export
mod_prot_design_builder_server <- function(id, data_tbl, config_list, column_mapping, design_imported = NULL) {
    # KIT-103 W6: back-reference #5, a wrapper over the shared builder server with the proteomics
    # configuration (the `dia_long` adapter). The standalone applet reaches it as the design tab does, through
    # `registerProtDesignBuilderModule` on its own owner (GUI audit R9, P-15).
    # G3-10: without a route (the standalone applet) the sentence true of every route; the design tab replaces it.
    shiny::moduleServer(id, function(input, output, session) {
        output$technical_use_note <- shiny::renderUI(shiny::helpText(protDesignTechnicalUseText(NULL)))
    })
    mod_omic_design_builder_server(id, data_tbl, config_list, column_mapping,
        config = omicGuiConfig("proteomics"), design_imported = design_imported)
}

#' What the technical replicates are used for on a route (G3-10): only DIA (iq) fills in missing values from them.
#' @noRd
protDesignTechnicalUseText <- function(route) {
    paste0("Used ", if (identical(route, "DIA")) "for missing value imputation, " else "",
        "by the statistical test, which then knows that these runs come from one sample, and by RUV-III.")
}

