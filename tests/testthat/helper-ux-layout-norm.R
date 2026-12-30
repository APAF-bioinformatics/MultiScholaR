# The Normalisation page's server alone, for its tests.

#' The page's server alone, on plain reactive values; what it shows, hides and fills is recorded.
normLayoutServer <- function(omic, norm_data, bus, rec) {
    function(input, output, session) {
        # As the omic's reset handler, registered before the page: where the press does something, the table goes.
        shiny::observeEvent(input$reset_normalization, if (isTRUE(rec$resets)) norm_data$normalization_complete <- FALSE)
        registerOmicNormPage(input, output, session, bus, norm_data, omic, omicGuiConfig(omic)$norm,
            toggle = function(id, condition) rec$on[[id]] <- condition,
            show = function(id, condition) rec$shown[[id]] <- condition,
            mark = function(id, class, condition) if (endsWith(id, "-slot")) rec$filled[[sub("-slot$", "", id)]] <- condition)
    }
}

normLayoutRecord <- function() {
    rec <- new.env()
    rec$on <- rec$shown <- rec$filled <- list()
    rec
}
