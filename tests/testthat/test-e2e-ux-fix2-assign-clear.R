library(testthat)

# The Design page of each omic (its own builder UI and server, in a small app): a press empties the boxes it used when the
# server has finished it, and what the user chose in between stays. The order is forced, not timed: the choice is made at
# the moment the browser is about to apply the server's clear.

.uxac_app <- function(omic, second = NULL) {
  runs <- paste0("S", 1:8)
  package <- normalizePath(testthat::test_path("..", ".."))
  long <- identical(omic, "proteomics")
  table <- if (long) data.frame(Run = rep(runs, each = 2L), Protein.Group = rep(c("P1", "P2"), 8L),
    Precursor.Normalised = seq_len(16L)) else list(assay = cbind(data.frame(ID = c("F1", "F2"), Class = c("A", "B")),
      as.data.frame(matrix(1:16, nrow = 2L, dimnames = list(NULL, runs)))))
  id_col <- if (identical(omic, "metabolomics")) "metabolite_id_col" else "lipid_id_col"
  mapping <- if (long) list(run_col = "Run", protein_col = "Protein.Group", quantity_col = "Precursor.Normalised") else
    c(stats::setNames(list("ID"), id_col), list(annotation_col = "Class", sample_columns = runs))
  inner <- function(name) getFromNamespace(name, "MultiScholaR")
  ui <- shiny::fluidPage(if (long) inner("mod_prot_design_builder_ui")("b") else
    inner("mod_omic_design_builder_ui")("b", inner("omicGuiConfig")(omic)), shiny::textInput("again", "again"),
    if (!is.null(second)) inner("mod_omic_design_builder_ui")("c", inner("omicGuiConfig")(second)))
  server <- function(input, output, session) {
    pkgload::load_all(package, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE, quiet = TRUE)
    data <- shiny::reactiveVal(table)
    settings <- shiny::reactiveVal(list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
    if (long) mod <- inner("mod_prot_design_builder_server")("b", data, settings, shiny::reactiveVal(mapping)) else
      inner("mod_omic_design_builder_server")("b", data, settings, shiny::reactiveVal(mapping),
        config = inner("omicGuiConfig")(omic))
    if (!is.null(second)) inner("mod_omic_design_builder_server")("c", data, settings, shiny::reactiveVal(mapping),
      config = inner("omicGuiConfig")(second))
    # other data with the same samples
    shiny::observeEvent(input$again, {
      new <- table
      if (long) new$Precursor.Normalised <- new$Precursor.Normalised + 1 else new[[1L]]$S1 <- c(90L, 91L)
      data(new)
    }, ignoreInit = TRUE)
  }
  shiny::shinyApp(ui, server)
}

.uxac_open <- function(omic, second = NULL, env = parent.frame()) {
  skip_if_no_e2e_browser()
  app <- shinytest2::AppDriver$new(.uxac_app(omic, second), name = paste0("uxac-", omic), load_timeout = 180000L, timeout = 60000L)
  withr::defer(app$stop(), envir = env)
  js <- function(...) app$get_js(sprintf(...))
  id <- function(x) paste0("b-", x)
  still <- function() { Sys.sleep(0.7); app$wait_for_idle(duration = 700) }
  value <- function(x) paste(unlist(js("(function(){var e=document.getElementById('%s'); return e ? (e.selectize ? [].concat(e.selectize.getValue()) : e.value) : 'absent';})()",
    id(x))), collapse = ",")
  pick <- function(x, ...) app$run_js(sprintf("document.getElementById('%s').selectize.setValue(%s);", id(x),
    jsonlite::toJSON(c(...), auto_unbox = length(c(...)) == 1L)))
  type <- function(x, text) app$run_js(sprintf(
    "(function(){var e=document.getElementById('%s'); e.value='%s'; $(e).trigger('input').trigger('change');})()", id(x), text))
  click <- function(x) app$run_js(sprintf("document.getElementById('%s').click();", id(x)))
  tab <- function(x) app$run_js(sprintf("$('#b-main_tabs a[data-value=\"%s\"]').tab('show');", x))
  # `what` runs when the server's next update of `box` has arrived and is not yet applied.
  meanwhile <- function(box, what) app$run_js(sprintf(
    "$(document.getElementById('%s')).one('shiny:updateinput', function(){ %s });", id(box), what))
  add <- function(box, run) sprintf("document.getElementById('%s').selectize.addItem('%s');", id(box), run)
  said <- function() gsub("[[:space:]]+", " ", js("Array.from(document.querySelectorAll('.shiny-notification')).map(function(e){return e.innerText;}).join(' | ')"))
  table <- function() e2e_design_table(app, id("data_table"))
  rows <- function() { t <- table(); paste0(t$Run, "=", t$group, t$replicates, collapse = " ") }
  # the server loads the package first
  e2e_read_until(function() js("(function(){var e=document.getElementById('b-selected_runs'); return e && e.selectize ? Object.keys(e.selectize.options).length : 0;})()"),
    function(n) isTRUE(n >= 8), 180000L)
  still()
  tab("Factors")
  for (group in c("Ctrl", "Trt")) { type("new_factor", group); click("add_factor"); still() }
  tab("Assign Metadata")
  list(app = app, js = js, id = id, still = still, value = value, pick = pick, type = type, click = click, tab = tab,
    meanwhile = meanwhile, add = add, said = said, rows = rows)
}

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) test_that(paste("UXAC:", omic, "keeps what is chosen before a press has emptied its boxes"), {
  page <- .uxac_open(omic)
  see <- function(label, got, want) {
    cat("UXAC", omic, label, "|", got, "\n")
    expect_identical(got, want, info = paste(omic, label))
  }
  boxes <- function() paste(vapply(c("selected_runs", "factor1_select", "factor2_select", "replicate_start"), page$value, ""), collapse = " | ")

  # nothing chosen, then samples without a label: said once, nothing assigned
  page$click("assign_metadata"); page$still()
  nothing <- "Nothing was assigned: choose one or more samples and a label in Factor 1"
  expect_match(page$said(), nothing, fixed = TRUE, info = omic)
  page$app$run_js("Shiny.notifications.remove('b-assign_nothing_chosen');")
  page$pick("selected_runs", "S1", "S2"); page$still()
  page$click("assign_metadata"); page$still()
  expect_match(page$said(), nothing, fixed = TRUE, info = omic)
  see("samples are kept where no label was chosen", page$value("selected_runs"), "S1,S2")
  page$app$run_js("Shiny.notifications.remove('b-assign_nothing_chosen');")

  # the next group is chosen across the clear: one sample, the label and the number before it
  page$pick("factor1_select", "Ctrl"); page$type("replicate_start", 5); page$still()
  page$meanwhile("selected_runs", paste0(page$add("selected_runs", "S3"),
    "(function(){var e=document.getElementById('b-replicate_start'); e.value='7'; $(e).trigger('input').trigger('change');})();"))
  page$meanwhile("factor1_select", "this.selectize.setValue('Trt');")
  page$click("assign_metadata"); page$still()
  see("across the clear", boxes(), "S3 | Trt |  | 7")
  # the server holds the number the page shows: assigned as it stands, the following sample chosen across the clear and
  # one more after it (the number then starts at 1, as after every change of the samples)
  page$meanwhile("selected_runs", page$add("selected_runs", "S4"))
  page$meanwhile("factor1_select", "this.selectize.setValue('Ctrl');")
  page$click("assign_metadata"); page$still()
  see("the first next group in the table", sub(" S4.*", "", page$rows()), "S1=Ctrl5 S2=Ctrl6 S3=Trt7")
  page$app$run_js(page$add("selected_runs", "S6")); page$still()
  see("one sample before and one after the clear", boxes(), "S4,S6 | Ctrl |  | 1")
  page$click("assign_metadata"); page$still()
  see("both in the table", gsub(" S5=[^ ]*| S7.*", "", page$rows()), "S1=Ctrl5 S2=Ctrl6 S3=Trt7 S4=Ctrl1 S6=Ctrl2")
  see("nothing chosen since: all emptied", boxes(), " |  |  | absent")

  # a calm press: the next number starts at 1 again, also where one was typed for another sample and not used
  page$pick("selected_runs", "S7"); page$still()
  see("the next number", page$value("replicate_start"), "1")
  page$type("replicate_start", 5); page$still()
  page$pick("selected_runs", "S5"); page$still()
  see("the number for another sample", page$value("replicate_start"), "1")
  page$type("replicate_start", 5); page$still()
  page$app$run_js("document.getElementById('b-selected_runs').selectize.clear();"); page$still()
  page$pick("selected_runs", "S5"); page$still()
  see("the number for a sample chosen again", page$value("replicate_start"), "1")

  # a double press acts once and says nothing
  page$pick("factor1_select", "Ctrl"); page$still()
  page$app$run_js("var b=document.getElementById('b-assign_metadata'); b.click(); setTimeout(function(){b.click();}, 150);")
  page$still()
  see("double press", sub(" S6.*", "", sub(".* S5", "S5", page$rows())), "S5=Ctrl1")
  expect_false(grepl("Nothing was assigned", page$said()), info = omic)

  # the other presses that empty a box
  page$tab("Factors")
  page$type("new_factor", "AA"); page$still()
  page$meanwhile("new_factor", "this.value='BB'; $(this).trigger('change');")
  page$click("add_factor"); page$still()
  see("the next label", page$value("new_factor"), "BB")
  page$click("add_factor"); page$still()
  see("the label box is emptied", page$value("new_factor"), "")

  page$tab("Technical Replicates")
  page$pick("tech_rep_samples", "S1", "S2"); page$still()
  page$meanwhile("tech_rep_samples", page$add("tech_rep_samples", "S3"))
  page$click("assign_tech_reps"); page$still()
  see("technical replicates", page$value("tech_rep_samples"), "S3")

  page$pick("sample_role_runs", "S6"); page$still()
  page$meanwhile("sample_role_runs", page$add("sample_role_runs", "S7"))
  page$click("set_sample_role"); page$still()
  see("sample type", page$value("sample_role_runs"), "S7")

  page$tab("Remove Samples")
  page$pick("samples_to_remove", "S8"); page$still()
  page$meanwhile("samples_to_remove", page$add("samples_to_remove", "S7"))
  page$click("remove_samples"); page$still()
  see("removal", page$value("samples_to_remove"), "S7")
  expect_false(grepl("S8", page$rows()), info = omic)

  # Reset empties no box: what was chosen stays, also what is chosen meanwhile. An import empties them, also of that.
  page$tab("Assign Metadata") # the number is drawn only while this tab is open
  page$pick("selected_runs", "S1"); page$still()
  page$type("replicate_start", 5); page$still()
  see("a number typed before Reset", page$value("replicate_start"), "5")
  page$app$set_inputs("b-reset_scope" = "all", wait_ = FALSE)
  page$click("reset_changes"); page$still()
  page$meanwhile("selected_runs", page$add("selected_runs", "S2"))
  page$click("confirm_reset"); page$still()
  see("after Reset", paste(page$value("selected_runs"), page$value("samples_to_remove"), sep = " | "), "S1,S2 | S7")
  expect_match(page$rows(), "S8", info = omic)
  see("the number after Reset", page$value("replicate_start"), "1")
  page$pick("selected_runs", "S1"); page$still()
  page$type("replicate_start", 5); page$still()
  see("a number typed before an import", page$value("replicate_start"), "5")
  page$meanwhile("selected_runs", page$add("selected_runs", "S3"))
  page$app$set_inputs(again = "x", wait_ = FALSE); page$still()
  see("after an import", page$value("selected_runs"), "")
  page$pick("selected_runs", "S1"); page$still()
  see("the number after an import", page$value("replicate_start"), "1")
})

test_that("UXAC: a replicate number typed on one omic's page does not appear on another's", {
  page <- .uxac_open("lipidomics", "transcriptomics")
  page$pick("selected_runs", "S1"); page$still()
  page$type("replicate_start", 5); page$still()
  page$app$run_js("$('#c-main_tabs a[data-value=\"Assign Metadata\"]').tab('show');"); page$still()
  page$app$run_js("document.getElementById('c-selected_runs').selectize.setValue(['S2']);"); page$still()
  other <- page$js("(document.getElementById('c-replicate_start')||{}).value")
  cat("UXAC two omics | typed:", page$value("replicate_start"), "| the other page:", other, "\n")
  expect_identical(page$value("replicate_start"), "5")
  expect_identical(other, "1")
})
