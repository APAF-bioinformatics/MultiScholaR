# How long one change of width keeps the app busy, in a real browser (run-tests script): ComplexHeatmap's own drawing,
# title on one line ("before"), and the app's ("after"), long titles; 24 samples, row names, clustering.
library(shinytest2)
Sys.setenv(NOT_CRAN = "true")

redrawApp <- function(rows, mode, title) {
    force(rows)
    force(mode)
    force(title)
    shiny::shinyApp(
        shiny::fluidPage(shiny::plotOutput("heatmap_plot", height = "600px", width = "1000px")),
        function(input, output, session) {
            output$heatmap_plot <- shiny::renderPlot({
                set.seed(1L)
                heatmap <- ComplexHeatmap::Heatmap(matrix(stats::rnorm(rows * 24L), rows,
                    dimnames = list(paste0("protein", seq_len(rows)), paste0("s", 1:24))), column_title = title)
                if (mode == "after") get("omicsDrawHeatmap", asNamespace("MultiScholaR"))(heatmap) else
                    ComplexHeatmap::draw(heatmap, merge_legend = TRUE, padding = grid::unit(c(2, 2, 2, 8), "mm"))
            })
        })
}

# The darkest value of the picture on the page: 1 is an empty white picture.
darkest <- function(app) {
    source <- app$get_js("document.querySelector('#heatmap_plot img').src")
    path <- tempfile(fileext = ".png")
    writeBin(base64enc::base64decode(sub("^[^,]*,", "", source)), path)
    round(min(png::readPNG(path)[, , 1:3]), 2)
}

title <- paste("Top differentially abundant proteins:", "Sera_heat_inactivated_donor_serum_vs_RPMI_glucose_limited")
cases <- expand.grid(rows = c(500L, 3000L, 10000L), mode = c("before", "after"), stringsAsFactors = FALSE)

# Waits for the picture of this width: the app's process loads the package while it starts and can be busy when the
# page looks idle, so idleness alone says nothing about the picture.
picture <- function(app, width) {
    app$wait_for_js(sprintf(paste0("(function() { var i = document.querySelector('#heatmap_plot img');",
        " return i !== null && i.complete && i.naturalWidth === %d; })()"), width), timeout = 300000)
}

failed <- 0L
for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    label <- sprintf("%s rows=%d title=long", case$mode, case$rows)
    app <- NULL
    tryCatch({
        app <- AppDriver$new(redrawApp(case$rows, case$mode, title), width = 1400, height = 900,
            load_timeout = 300000, timeout = 300000)
        picture(app, 1000L)
        app$wait_for_idle(duration = 1000, timeout = 300000)
        for (width in c(950L, 500L, 1000L)) {
            started <- Sys.time()
            app$run_js(sprintf("document.getElementById('heatmap_plot').style.width = '%dpx';", width))
            picture(app, width)
            seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
            app$wait_for_idle(duration = 1000, timeout = 300000)
            cat(sprintf("RESIZE %s to=%d seconds=%.1f darkest=%.2f\n", label, width, seconds, darkest(app)))
        }
    }, error = function(error) {
        failed <<- failed + 1L
        cat(sprintf("FAILED %s: %s\n", label, conditionMessage(error)))
        if (!is.null(app)) {
            try(cat(substr(app$get_js("document.getElementById('heatmap_plot').outerHTML"), 1, 500), "\n"))
            try(print(utils::tail(as.data.frame(app$get_logs())[, c("location", "message")], 30)))
        }
    })
    if (!is.null(app)) try(app$stop())
}
if (failed > 0L) quit(status = 1L)
