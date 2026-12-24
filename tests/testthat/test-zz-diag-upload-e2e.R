library(testthat)

test_that("diag: what the page sends when Load follows a file choice", {
  skip_if_no_e2e_browser()
  big <- tempfile(fileext = ".msdia.tar")
  writeBin(raw(3e7), big)
  app <- shiny::shinyApp(
    ui = shiny::fluidPage(shiny::tags$head(shiny::tags$script(shiny::HTML(MultiScholaR:::sessionUploadWatchScript()))),
      shiny::fileInput("da-session_archive_standard", "x"), shiny::actionButton("go", "Load"), shiny::verbatimTextOutput("log")),
    server = function(input, output, session) {
      seen <- shiny::reactiveVal(character())
      add <- function(x) seen(c(shiny::isolate(seen()), x))
      shiny::observeEvent(input[["da-session_archive_standard_chosen"]], add("chosen"))
      shiny::observeEvent(input[["da-session_archive_standard"]], add("arrived"))
      shiny::observeEvent(input$go, add("clicked"))
      output$log <- shiny::renderText(paste(seen(), collapse = ","))
    })
  driver <- shinytest2::AppDriver$new(app, load_timeout = 60000, timeout = 60000)
  on.exit(driver$stop())
  driver$upload_file(`da-session_archive_standard` = big, wait_ = FALSE)
  Sys.sleep(8)
  cat("\nafter upload:", driver$get_text("#log"), "\n")
  driver$get_js("$(document.getElementById('da-session_archive_standard')).trigger('change'); document.getElementById('go').click(); true")
  for (i in 1:8) {
    cat("t", i, ":", driver$get_text("#log"), "\n")
    Sys.sleep(1)
  }
  print(driver$get_logs())
  succeed()
})
