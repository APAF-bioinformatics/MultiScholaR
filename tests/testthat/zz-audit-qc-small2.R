# Audit (not to be merged): the '0 removed' sentence in a browser, and which boxes the MaxQuant refusal names. Made-up data.
library(testthat); library(MultiScholaR)
app <- function() shiny::shinyApp(shiny::fluidPage(MultiScholaR::mod_prot_qc_peptide_replicate_ui("a-b-c"), shiny::actionButton("fill", "fill")),
  function(input, output, session) shiny::observeEvent(input$fill, shiny::updateSelectInput(session, "a-b-c-replicate_group_column",
    choices = c("group", "replicates", "batch", "Run"), selected = "group")))
driver <- shinytest2::AppDriver$new(app_dir = app, name = "audit-qc-small2", timeout = 30000L, load_timeout = 90000L)
shown <- function() isTRUE(unlist(driver$get_js("Array.from(document.querySelectorAll('p')).some(function(e){return e.offsetParent!==null && e.innerText.indexOf(\"'0 removed' is expected\")>-1;})")))
Sys.sleep(1); seen <- c(start = shown())
driver$run_js("document.getElementById('fill').click()"); Sys.sleep(2)
for (column in c("replicates", "group", "batch", "Run", "group", "replicates")) {
  do.call(driver$set_inputs, c(stats::setNames(list(column), "a-b-c-replicate_group_column"), wait_ = FALSE)); Sys.sleep(1.5)
  seen <- c(seen, stats::setNames(shown(), column))
}
driver$stop()
cat("AUDIT sentence shown:", paste(names(seen), seen, collapse = ", "), "\n")
said <- function(contaminant = "", site = "", reverse = "", contaminants_on = TRUE, site_on = TRUE, n = 3L, old = FALSE) {
  path <- tempfile(fileext = ".txt")
  table <- data.frame(`Protein IDs` = paste0("P0", seq_len(n)), `LFQ intensity A1` = 1.5, `LFQ intensity B1` = 2.5,
    `Potential contaminant` = contaminant, `Reverse` = reverse, `Only identified by site` = site, check.names = FALSE)
  if (old) names(table)[4L] <- "Contaminant"
  utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  tryCatch({ x <- suppressWarnings(suppressMessages(importMaxQuantData(path, filter_contaminants = contaminants_on, filter_identified_by_site = site_on)))
    paste("imported", nrow(x$data), "rows") }, error = conditionMessage)
}
show <- function(title, ...) cat("AUDIT ", title, ": ", said(...), "\n", sep = "")
show("all contaminants, by-site box on, nothing by site", "+")
show("all contaminants, by-site box off", "+", site_on = FALSE)
show("all decoys only", reverse = "+")
show("all by site only, both boxes on", site = "+")
show("all by site only, contaminant box off", site = "+", contaminants_on = FALSE)
show("two contaminants, one by site", c("+", "+", ""), c("", "", "+"))
show("two contaminants (one also by site), one by site", c("+", "+", ""), c("+", "", "+"))
show("every row in both columns", "+", "+")
show("  the same after unticking the named box", "+", "+", contaminants_on = FALSE)
show("contaminant and decoy", c("+", "", ""), "", c("", "+", "+"))
show("old column name", "+", old = TRUE)
show("one row kept", c("+", "+", ""))
