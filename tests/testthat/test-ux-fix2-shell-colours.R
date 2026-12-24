# UX audit, round two, lane "shell": the colours of two result pages that the omics' own journeys do not reach. The
# integration pages are the real modules in the real app, on the stored reference model (MOFA2 is not installed); the
# metabolomics journey has the RUV design panel on and the intensity filter applied.

uxf4AppDir <- function() {
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  tests <- normalizePath(testthat::test_path("."), mustWork = TRUE)
  dir <- tempfile("uxf4-app-")
  dir.create(dir)
  writeLines(c(
    "options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE, multischolar.test_mode = TRUE)",
    sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
    sprintf("tests <- %s", deparse(tests)),
    "for (file in c('helper-integration-input.R', 'helper-kit436-coregulation.R', 'test-integration-results.R')) {",
    "  for (e in parse(file.path(tests, file))) if (is.call(e) && identical(e[[1L]], as.name('<-'))) eval(e, globalenv())",
    "}",
    sprintf("assign('intResData', function() %s, envir = globalenv())", deparse(file.path(dirname(tests), "testdata", "integration"))),
    "paths <- intResProject(.local_envir = globalenv())",
    "fixture <- intResModel(paths, .local_envir = globalenv())",
    "imported <- k436CoregulationImport(tempfile('uxf4-store-'), env = new.env())",
    "newBus <- function(manager) {",
    "  bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
    "  shiny::isolate({ bus$state_manager <- manager; bus$integration_import <- list(imported = TRUE) })",
    "  bus",
    "}",
    "ui <- function(request) app_ui(request)",
    "server <- function(input, output, session) {",
    "  shiny::insertUI('.content-wrapper section.content', 'beforeEnd', immediate = TRUE, ui = shiny::tags$div(id = 'uxf4',",
    "    shiny::tabsetPanel(id = 'uxf4_tabs',",
    "      shiny::tabPanel('results', mod_integration_results_ui('res')),",
    "      shiny::tabPanel('coregulation', mod_integration_coregulation_ui('co')),",
    "      shiny::tabPanel('model', mod_integration_model_ui('model')))))",
    "  bus <- newBus(fixture$manager)",
    "  shiny::isolate(bus$integration_model <- fixture$model)",
    "  mod_integration_results_server('res', bus, paths)",
    "  mod_integration_coregulation_server('co', newBus(imported$manager), list())",
    "  mod_integration_model_server('model', bus, paths)",
    "}",
    "shiny::shinyApp(ui, server)"), file.path(dir, "app.R"))
  dir
}

test_that("contrast on the integration result, co-regulation and model pages, both themes", {
  skip_if_no_e2e_browser()
  testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
  app <- shinytest2::AppDriver$new(app_dir = uxf4AppDir(), name = "uxf4-integration", load_timeout = 300000L,
    timeout = 90000L, width = 1440L, height = 1100L)
  withr::defer(app$stop())
  app$wait_for_js("!!document.querySelector('#uxf4 .alert-secondary')", timeout = 120000L)
  app$run_js("document.querySelectorAll('.content-wrapper .tab-pane[id^=shiny-tab-]').forEach(function(p) { p.style.display = 'none'; });")
  problems <- character()
  for (page in c("results", "coregulation", "model")) {
    app$run_js(sprintf("document.querySelector('#uxf4_tabs a[data-value=\"%s\"]').click();", page))
    Sys.sleep(5)
    for (theme in c("dark", "light")) {
      app$run_js(sprintf("if (document.body.classList.contains('dark-mode') !== %s) toggleDarkMode();", tolower(theme == "dark")))
      Sys.sleep(1)
      bad <- uxfScanColours(app, paste("integration", page), theme)
      if (nzchar(bad)) problems <- c(problems, paste(theme, page, bad))
    }
    message("UXF4 text ", page, " | ", gsub("\\s+", " ", app$get_js("document.querySelector('#uxf4 .tab-content > .active').innerText.slice(0, 1500)")))
  }
  expect_identical(problems, character())
})

test_that("contrast on every tab of a metabolomics analysis with the RUV design panel and the intensity filter", {
  skip_if_no_e2e_browser()
  spec <- environment(e2e_new_app_driver)
  original <- get("e2e_launch_spec", envir = spec)
  withr::defer(assign("e2e_launch_spec", original, envir = spec))
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  assign("e2e_launch_spec", envir = spec, function(launch_surface = "run_app") {
    launch <- function() {
      setwd(app_root)
      options(multischolar.test_mode = TRUE, MultiScholaR.ruv_design_panel = TRUE)
      pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
      run_app(test_mode = TRUE)
    }
    environment(launch) <- list2env(list(app_root = root), parent = globalenv())
    launch
  })
  lane <- read_e2e_manifest()[["metab_lc"]]
  project_root <- withr::local_tempdir()
  driver <- e2e_new_app_driver("ux-fix2-shell-colours-ruv", launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L)
  withr::defer(driver$stop())
  norm <- function(input) e2e_input_id("metabolomics", "norm", input)
  e2e_wait_for_selector(driver, "tile-metabolomics", timeout = 60000L)
  e2e_select_omics(driver, "metabolomics", assert_digest = TRUE, timeout = 60000L)
  e2e_complete_project_setup(driver, "UXF4-ruv", project_root, timeout = 60000L)
  e2e_wait_for_selector(driver, "metab-tab-import", timeout = 60000L)
  e2e_upload_lane_inputs(driver, lane)
  e2e_click_process_import(driver, "metabolomics")
  e2e_wait_for_step_status(driver, "metabolomics", "setup_import", "complete", timeout = 120000L)
  e2e_complete_metab_design_from_manifest(driver, lane, timeout = 180000L)
  e2e_wait_for_step_status(driver, "metabolomics", "design_matrix", "complete", timeout = 180000L)
  e2e_switch_workflow_tab(driver, "metabolomics", "qc", timeout = 60000L)
  e2e_wait_for_selector(driver, "metab-tab-qc", timeout = 60000L)
  uxfShow(driver, "metabolomics")
  click <- function(ending) driver$run_js(sprintf(paste0("(function() { var b = Array.from(document.querySelectorAll(",
    "'#shiny-tab-metabolomics_tab [id$=\"%s\"]')).find(function(e) { return e.offsetParent !== null; }); if (b) b.click(); })()"), ending))
  driver$run_js(paste0("(function() { var a = Array.from(document.querySelectorAll('#shiny-tab-metabolomics_tab a[data-toggle=tab]'))",
    ".find(function(x) { return /Intensity/.test(x.textContent) && x.offsetParent !== null; }); if (a) a.click(); })()"))
  Sys.sleep(3)
  uxfShow(driver, "metabolomics")
  click("-apply_filter")
  driver$wait_for_js("!!document.querySelector('#shiny-tab-metabolomics_tab table.table-striped')", timeout = 120000L)
  seen <- character()
  both <- function(where) {
    for (theme in c("dark", "light")) {
      driver$run_js(sprintf("if (document.body.classList.contains('dark-mode') !== %s) toggleDarkMode();", tolower(theme == "dark")))
      Sys.sleep(1)
      bad <- uxfScanColours(driver, where, theme)
      if (nzchar(bad)) seen <<- c(seen, paste(theme, where, bad))
    }
  }
  Sys.sleep(3)
  both("metabolomics intensity table")
  e2e_run_metab_qc_finalize(driver, timeout = 120000L)
  e2e_wait_for_step_status(driver, "metabolomics", "quality_control", "complete", timeout = 120000L)
  e2e_switch_workflow_tab(driver, "metabolomics", "norm", timeout = 60000L)
  e2e_wait_for_selector(driver, "metab-tab-norm", timeout = 60000L)
  uxfShow(driver, "metabolomics")
  e2e_set_input_and_idle(driver, norm("apply_itsd"), FALSE, timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("norm_method"), "median", timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("ruv_design"), "groups_all_features", timeout = 60000L)
  # A typed number of factors: on this small lane the estimate may be none, and then there is no table.
  e2e_set_input_and_idle(driver, norm("ruv_k_rule"), "user", timeout = 60000L)
  e2e_set_input_and_idle(driver, norm("ruv_k_user"), 1L, timeout = 60000L)
  e2e_click_testid(driver, "metab-norm-run", timeout = 60000L)
  # The table is drawn only once its tab is shown (a hidden output is not computed), so the tab is opened first.
  open_table_tab <- paste0("(function() { var t = document.querySelector('[id$=\"ruv_design_association_table\"]'); if (!t) return; ",
    "var chain = []; for (var e = t; e; e = e.parentElement) if (e.classList.contains('tab-pane') && e.id) chain.unshift(e.id); ",
    "chain.forEach(function(id) { var a = document.querySelector('a[href=\"#' + id + '\"]'); if (a) a.click(); }); })()")
  Sys.sleep(120) # the run; the step is complete only after the correlation step, which is not needed here
  driver$run_js(open_table_tab)
  drawn <- tryCatch({
    driver$wait_for_js("!!document.querySelector('[id$=\"ruv_design_association_table\"] table')", timeout = 120000L)
    TRUE
  }, error = function(error) FALSE)
  message("UXF4 ruv association table drawn: ", drawn)
  expect_true(drawn)
  Sys.sleep(5)
  uxfShow(driver, "metabolomics")
  message("UXF4 ruv table shown: ", driver$get_js(
    "(function() { var t = document.querySelector('[id$=\"ruv_design_association_table\"] table'); return !!t && t.getClientRects().length > 0; })()"))
  both("metabolomics RUV table")
  result <- uxf3Scan(driver, "metabolomics")
  message("UXF4 ruv table | ", gsub("\\s+", " ", driver$get_js(
    "(function() { var t = document.querySelector('[id$=\"ruv_design_association_table\"] table'); return t ? t.textContent.slice(0, 300) : 'none'; })()")))
  expect_identical(c(seen, result$problems), character())
})
