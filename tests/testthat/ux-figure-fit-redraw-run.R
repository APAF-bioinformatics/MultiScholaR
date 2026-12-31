# How long one change of width keeps the app busy, in a real browser (run-tests script): renderPlot as it was before the
# heat map could be drawn anew ("before"), and the app's heat map output ("after"); 24 samples, row names, clustering.
library(shinytest2)
Sys.setenv(NOT_CRAN = "true")

redrawApp <- function(rows, mode, title) {
    force(rows)
    force(mode)
    force(title)
    shiny::shinyApp(
        shiny::fluidPage(shiny::plotOutput("heatmap_plot", height = "600px", width = "1000px")),
        function(input, output, session) {
            heatmap <- shiny::reactive({
                if (rows == 0L) return(function() {
                    graphics::plot(1, 1, type = "n", axes = FALSE, main = "No significant genes found")
                })
                set.seed(1L)
                ComplexHeatmap::Heatmap(matrix(stats::rnorm(rows * 24L), rows,
                    dimnames = list(paste0("protein", seq_len(rows)), paste0("s", 1:24))), column_title = title)
            })
            if (mode == "rejected") {
                # 1ea9f382: the message drawn inside the reactive, the output run again at every change of size
                drawn <- shiny::reactive({
                    picture <- heatmap()
                    picture()
                })
                output$heatmap_plot <- shiny::renderPlot(drawn(), execOnResize = TRUE)
            } else if (mode == "after") {
                get("omicDaRenderHeatmap", asNamespace("MultiScholaR"))(output, heatmap, function() "a heat map")
            } else {
                output$heatmap_plot <- shiny::renderPlot({
                    picture <- heatmap()
                    if (is.function(picture)) picture() else
                        get("omicsDrawHeatmap", asNamespace("MultiScholaR"))(picture)
                })
            }
        })
}

# The darkest value of the picture on the page: 1 is an empty white picture.
darkest <- function(app) {
    source <- app$get_js("document.querySelector('#heatmap_plot img').src")
    path <- tempfile(fileext = ".png")
    writeBin(base64enc::base64decode(sub("^[^,]*,", "", source)), path)
    round(min(png::readPNG(path)[, , 1:3]), 2)
}

titles <- c(short = "Top proteins: groupTreatment - groupControl",
    long = paste("Top differentially abundant proteins:", "Sera_heat_inactivated_donor_serum_vs_RPMI_glucose_limited"))
cases <- rbind(expand.grid(rows = c(500L, 3000L, 10000L), title = names(titles), mode = c("before", "after"),
    stringsAsFactors = FALSE), data.frame(rows = 0L, title = "short", mode = c("rejected", "after")))
# MULTISCHOLAR_REDRAW_CASES=message: only the message in place of a heat map
if (identical(Sys.getenv("MULTISCHOLAR_REDRAW_CASES"), "message")) cases <- cases[cases$rows == 0L, ]
# Waits for the picture of this width: the app's process loads the package while it starts and can be busy when the
# page looks idle, so idleness alone says nothing about the picture.
picture <- function(app, width) {
    app$wait_for_js(sprintf(paste0("(function() { var i = document.querySelector('#heatmap_plot img');",
        " return i !== null && i.complete && i.naturalWidth === %d; })()"), width), timeout = 300000)
}

failed <- 0L
for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    label <- sprintf("%s rows=%d title=%s", case$mode, case$rows, case$title)
    app <- NULL
    tryCatch({
        app <- AppDriver$new(redrawApp(case$rows, case$mode, titles[[case$title]]), width = 1400, height = 900,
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
