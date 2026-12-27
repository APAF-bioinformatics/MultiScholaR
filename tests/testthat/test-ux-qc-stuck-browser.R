# Quality Control opened before the design is saved (lipidomics, metabolomics, transcriptomics): the page says to
# complete the Design Matrix step, and it must give way to the tabs once the design is saved. The real shell with a
# real state owner, bound but empty at first as after the import, which gets its data from a button, as the design's
# Save does: the owner stays the same object.

qcStuckAppDir <- function(omic, prefix, object) {
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  tests <- normalizePath(testthat::test_path("."), mustWork = TRUE)
  dir <- tempfile("qc-stuck-app-")
  dir.create(dir)
  writeLines(c(
    sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
    sprintf("for (file in c('helper-workflow-omics-owner.R', 'helper-module-ci-%s-qc.R')) sys.source(file.path(%s, file), globalenv())",
      prefix, deparse(tests)),
    sprintf("omic <- %s", deparse(omic)),
    "config <- omicGuiConfig(omic)",
    "ui <- shiny::fluidPage(shiny::actionButton('design', 'Save Design'), mod_omic_qc_ui('qc', config))",
    "server <- function(input, output, session) {",
    "  # The owner is built on a plain environment: its stand-in session cannot write into reactive values.",
    "  plain <- list2env(omicWorkflowInitialBus(config$shell), parent = emptyenv())",
    "  omicsTestOwner(workflow = plain, omic_type = omic, env = globalenv())",
    "  bus <- do.call(shiny::reactiveValues, as.list(plain))",
    "  trigger <- shiny::reactiveVal(NULL)",
    "  shiny::observeEvent(input$design, {",
    sprintf("    bus$state_manager$saveState('%s_raw_data_s4', %s(), list(), 'design')", prefix, object),
    "    bus$state_update_trigger <- Sys.time()",
    "    trigger(TRUE)",
    "  })",
    "  mod_omic_qc_server('qc', bus, list(), omic, 'qc-stuck', trigger, config = config)",
    "}",
    "shiny::shinyApp(ui, server)"), file.path(dir, "app.R"))
  dir
}

for (case in list(c("lipidomics", "lipid", "module_ci_lipid_qc_object"), c("metabolomics", "metab", "module_ci_metab_qc_object"))) {
  local({
    omic <- case[[1L]]
    prefix <- case[[2L]]
    object <- case[[3L]]
    test_that(paste("Quality Control opened before the design shows its tabs once the design is saved:", omic), {
      skip_if_no_e2e_browser()
      skip_on_cran()
      testthat::skip_if_not(workflowOwnerCapable())
      app <- shinytest2::AppDriver$new(app_dir = qcStuckAppDir(omic, prefix, object), name = paste0("qc-stuck-", prefix),
        load_timeout = 300000L, timeout = 90000L)
      withr::defer(app$stop())
      # A wait that times out is told with what the app printed.
      withr::defer(if (!done) print(app$get_logs()), priority = "first")
      done <- FALSE
      message_shown <- "document.body.innerText.indexOf(\"complete the 'Design Matrix' step first\") !== -1"
      app$wait_for_js(message_shown, timeout = 60000L)
      expect_identical(app$get_js("document.querySelectorAll('[id$=dynamic_qc_tabs] a[data-toggle=tab], [id$=dynamic_qc_tabs] a[data-bs-toggle=tab]').length"), 0L)
      app$run_js("document.getElementById('design').click(); true")
      app$wait_for_js("document.querySelectorAll('[id$=dynamic_qc_tabs] a[data-toggle=tab], [id$=dynamic_qc_tabs] a[data-bs-toggle=tab]').length > 0",
        timeout = 60000L)
      expect_false(app$get_js(message_shown))
      done <- TRUE
    })
  })
}
