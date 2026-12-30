# Audit: the browser check of the column box on the installed package. Synthetic data. Not to be merged.
library(testthat); library(MultiScholaR)
cat("package from", find.package("MultiScholaR"), "\n")
test_that("in a browser the '0 removed' sentence follows the column box", {
  app <- function() shiny::shinyApp(shiny::fluidPage(MultiScholaR::mod_prot_qc_peptide_replicate_ui("a-b-c"), shiny::actionButton("fill", "fill")),
    function(input, output, session) shiny::observeEvent(input$fill, shiny::updateSelectInput(session, "a-b-c-replicate_group_column",
      choices = c("group", "replicates", "batch", "Run"), selected = "group")))
  driver <- shinytest2::AppDriver$new(app_dir = app, name = "audit-qc-small", timeout = 30000L, load_timeout = 90000L)
  on.exit(driver$stop(), add = TRUE)
  shown <- function() isTRUE(unlist(driver$get_js("Array.from(document.querySelectorAll('p')).some(function(e){return e.offsetParent!==null && e.innerText.indexOf(\"'0 removed' is expected\")>-1;})")))
  driver$run_js("document.getElementById('fill').click()"); Sys.sleep(2)
  seen <- c(start = shown())
  for (column in c("replicates", "group", "batch", "Run", "replicates")) {
    do.call(driver$set_inputs, c(stats::setNames(list(column), "a-b-c-replicate_group_column"), wait_ = FALSE)); Sys.sleep(1.5)
    seen <- c(seen, stats::setNames(shown(), column))
  }
  cat("AUDIT sentence shown:", paste(names(seen), seen, collapse = ", "), "\n")
  expect_identical(unname(seen[c(1, 2, 3, 6)]), c(TRUE, FALSE, TRUE, FALSE))
})
