# Audit probe, not for merge: the RUV panel's own page code and observers, on every route, in a browser, with a busy app.
probe_app <- function(root) {
  force(root)
  function() {
    setwd(root)
    options(MultiScholaR.ruv_design_panel = TRUE, shiny.testmode = TRUE)
    pkgload::load_all(root, export_all = TRUE, helpers = FALSE, attach_testthat = FALSE)
    routes <- list(lfq = c("proteomics", "LFQ"), dia = c("proteomics", "DIA"), limpa = c("proteomics", "DIA_LIMPA"),
      tmt = c("proteomics", "TMT"), rna = c("transcriptomics", ""), lipid = c("lipidomics", ""), metab = c("metabolomics", ""))
    panel_ui <- function(id, omic) omicNormRuvDesignSection(shiny::NS(id), omicGuiConfig(omic)$norm)
    panel_server <- function(id, omic, route) shiny::moduleServer(id, function(input, output, session) {
      design <- omicGuiConfig(omic)$norm$ruv_design
      manager <- new.env()
      if (nzchar(route)) manager$workflow_type <- route
      bus <- shiny::reactiveValues(state_manager = manager, state_update_trigger = NULL, new_data_at = NULL, ruv_control_list = NULL)
      norm_data <- shiny::reactiveValues(ruv_restore = NULL, session_filled = NULL)
      registerOmicNormRuvDesign(input, session, bus, design, NULL, norm_data)
      shiny::observeEvent(input$trigger, bus$state_update_trigger <- input$trigger)
      shiny::observeEvent(input$reroute, { manager$workflow_type <- input$reroute; bus$state_update_trigger <- Sys.time() })
      shiny::observeEvent(input$restore, norm_data$ruv_restore <- list(values = as.list(input$restore), at = Sys.time()))
      shiny::observeEvent(input$newdata, bus$new_data_at <- Sys.time())
      shiny::observeEvent(input$busy, Sys.sleep(3))
      shiny::observeEvent(input$go, {
        table <- omicNormRuvRunTable(omic, manager$workflow_type)
        choice <- tryCatch(omicNormRuvDesignChoice(input, table, omic), error = function(e) list(refused = conditionMessage(e)))
        output$ran <- shiny::renderText(paste(choice$ruv_design, choice$ruv_k_rule, choice$ruv_k, choice$ruv_k_seed, choice$refused, sep = "|"))
      })
      output$offered <- shiny::renderText({
        table <- omicNormRuvMarkTable(design$tables[[omicNormRuvTableName(design, manager)]], technical = FALSE)
        paste(vapply(table$options, function(o) paste0(o$id, "=", paste(setdiff(o$k_rules, names(table$k_rules_not_offered)), collapse = ","),
          "=", if (is.null(o$k_rule)) "" else o[["k_rule"]], "=", !is.null(o$unavailable_now) || identical(o$status, "unavailable")), ""), collapse = ";")
      })
      shiny::outputOptions(output, "offered", suspendWhenHidden = FALSE)
    })
    ui <- shiny::fluidPage(lapply(names(routes), function(id) shiny::tags$div(panel_ui(id, routes[[id]][[1]]),
      shiny::textOutput(shiny::NS(id)("ran")), shiny::textOutput(shiny::NS(id)("offered")))),
      shiny::tags$script("$(function(){document.querySelectorAll('details').forEach(function(d){d.open=true;});});"))
    server <- function(input, output, session) for (id in names(routes)) panel_server(id, routes[[id]][[1]], routes[[id]][[2]])
    shiny::shinyApp(ui, server)
  }
}

skip_if_no_e2e_browser()
root <- normalizePath(testthat::test_path("..", ".."))
driver <- shinytest2::AppDriver$new(probe_app(root), name = "audit-ruv-rule", load_timeout = 180000, timeout = 60000)
withr::defer(driver$stop(), teardown_env())
routes <- c("lfq", "dia", "limpa", "tmt", "rna", "lipid", "metab")
say <- function(...) cat("PROBE", ..., "\n")
send <- function(id, name, value) driver$run_js(sprintf("Shiny.setInputValue('%s-%s', %s, {priority:'event'});", id, name,
  jsonlite::toJSON(value, auto_unbox = TRUE, null = "null")))
settle <- function(s = 1.5) { Sys.sleep(s); driver$wait_for_idle(timeout = 60000) }
click <- function(id, input, value) sprintf("document.querySelector('input[name=\"%s-%s\"][value=\"%s\"]').click();", id, input, value)
page <- function(id, input) driver$get_js(sprintf("(function(){var e=document.querySelector('input[name=\"%s-%s\"]:checked');return e?e.value:'';})()", id, input))
app <- function(id, input) { x <- driver$get_value(input = paste0(id, "-", input)); if (is.null(x)) "" else x }
rules <- function(id) driver$get_js(sprintf("Array.from(document.querySelectorAll('input[name=\"%s-ruv_k_rule\"]')).map(function(e){return e.value;}).join(',')", id))
note <- function(id) driver$get_js(sprintf("(function(e){return e && e.offsetParent !== null ? e.textContent : '';})(document.getElementById('%s-ruv_k_rule_note'))", id))
state <- function(id) c(pd = page(id, "ruv_design"), ad = app(id, "ruv_design"), pr = page(id, "ruv_k_rule"), ar = app(id, "ruv_k_rule"))
offered <- function(id) {
  parts <- strsplit(strsplit(driver$get_value(output = paste0(id, "-offered")), ";")[[1]], "=")
  stats::setNames(lapply(parts, function(p) list(rules = p[[2]], default = p[[3]], closed = p[[4]])), vapply(parts, `[[`, "", 1))
}
for (id in routes) send(id, "trigger", 1)
settle(4)

for (id in routes) local({
  shipped <- c(limpa = "groups_all_features")[id]
  if (is.na(shipped)) shipped <- "none"
  test_that(paste(id, "opens on the shipped default"), {
    s <- state(id); say(id, "start", s, rules(id))
    expect_identical(s[["pd"]], unname(shipped)); expect_identical(s[["ad"]], unname(shipped)); expect_identical(s[["pr"]], s[["ar"]])
  })
  open <- Filter(function(o) nzchar(o$rules) && identical(o$closed, "FALSE"), offered(id))
  test_that(paste(id, "each design: the page offers the rules the server's table has, with its default"), {
    for (design in names(open)) {
      driver$run_js(paste0(click(id, "ruv_design", design), "true")); settle()
      s <- state(id); say(id, "design", design, s, rules(id), "server:", open[[design]]$rules)
      expect_identical(rules(id), open[[design]]$rules, info = design)
      expect_identical(s[["pr"]], open[[design]]$default, info = design)
      expect_identical(s[["ar"]], s[["pr"]], info = design)
    }
  })
  test_that(paste(id, "busy app: design, rule, number and the press at once; the run takes what the page shows"), {
    for (design in setdiff(names(open), "supplied_controls")) {
      driver$run_js(paste0(click(id, "ruv_design", "none"), "true")); settle()
      driver$run_js(paste0(sprintf("Shiny.setInputValue('%s-busy', Math.random(), {priority:'event'});", id), "true"))
      Sys.sleep(0.5)
      driver$run_js(paste0(click(id, "ruv_design", design), "true")); Sys.sleep(0.3)
      driver$run_js(paste0(click(id, "ruv_k_rule", "user"), sprintf("$('[id=\"%s-ruv_k_user\"]').val(2).trigger('change');", id),
        sprintf("Shiny.setInputValue('%s-go', Math.random(), {priority:'event'});", id), "true"))
      settle(5)
      s <- state(id); ran <- driver$get_value(output = paste0(id, "-ran")); say(id, "busy", design, s, ran)
      expect_identical(unname(s), c(design, design, "user", "user"), info = design)
      expect_match(ran, paste0("^", design, "\\|user\\|2\\|"), info = design)
    }
  })
  test_that(paste(id, "a saved design and rule are both restored, from another design and on the same one"), {
    driver$run_js(paste0(click(id, "ruv_design", "none"), "true")); settle()
    send(id, "restore", list(ruv_k_rule = "sweep_bounded", ruv_k_user = 3, ruv_design = "first_pass_nulls")); settle(3)
    s <- state(id); say(id, "restore1", s, "note:", note(id))
    expect_identical(unname(s), rep(c("first_pass_nulls", "sweep_bounded"), each = 2))
    expect_identical(note(id), "")
    send(id, "restore", list(ruv_design = "first_pass_nulls", ruv_k_rule = "user", ruv_k_user = 2)); settle(3)
    s <- state(id); say(id, "restore2", s, app(id, "ruv_k_user"))
    expect_identical(unname(s), rep(c("first_pass_nulls", "user"), each = 2))
    send(id, "newdata", 1); settle(3)
    s <- state(id); say(id, "newdata", s, rules(id), "note:", note(id))
    expect_identical(s[["pd"]], unname(shipped)); expect_identical(s[["pr"]], s[["ar"]])
  })
  test_that(paste(id, "RECORD: the note's sentence, also after a design change that had already put the rule back"), {
    driver$run_js(paste0(click(id, "ruv_design", "first_pass_nulls"), "true")); settle()
    driver$run_js(paste0(click(id, "ruv_k_rule", "sweep_bounded"), "true")); settle()
    driver$run_js(paste0(click(id, "ruv_design", "groups_all_features"), "true")); settle()
    say(id, "note-direct", state(id), "note:", note(id))
    driver$run_js(paste0(click(id, "ruv_design", "first_pass_nulls"), "true")); settle()
    driver$run_js(paste0(click(id, "ruv_k_rule", "sweep_bounded"), "true")); settle()
    driver$run_js(paste0(click(id, "ruv_design", "none"), "true")); settle()
    driver$run_js(paste0(click(id, "ruv_design", "first_pass_nulls"), "true")); settle()
    say(id, "back-to-first", state(id), "note:", note(id))
    driver$run_js(paste0(click(id, "ruv_design", "groups_all_features"), "true")); settle()
    say(id, "note-stale", state(id), "note:", note(id))
    succeed()
  })
})

test_that("RECORD: a route change with a choice made", {
  driver$run_js(paste0(click("lfq", "ruv_design", "first_pass_nulls"), "true")); settle()
  driver$run_js(paste0(click("lfq", "ruv_k_rule", "sweep_bounded"), "true")); settle()
  send("lfq", "trigger", 2); settle(2); say("same-route state change", state("lfq"))
  send("lfq", "reroute", "DIA_LIMPA"); settle(3)
  say("rerouted", state("lfq"), rules("lfq"), "note:", note("lfq"))
  driver$run_js(paste0(click("lfq", "ruv_design", "technical_replicates"), "true")); settle(3)
  say("closed design pressed", state("lfq"), rules("lfq"), "note:", note("lfq"))
  expect_identical(page("lfq", "ruv_k_rule"), app("lfq", "ruv_k_rule"))
})

test_that("RECORD: keyboard and accessibility tree", {
  s <- driver$get_chromote_session()
  key <- function(name, code) { for (type in c("rawKeyDown", "keyUp")) s$Input$dispatchKeyEvent(type = type, key = name, code = name,
    windowsVirtualKeyCode = code); settle(1) }
  focus <- function() driver$get_js("document.activeElement.name + '=' + document.activeElement.value")
  driver$run_js(paste0(click("rna", "ruv_design", "groups_all_features"), "true")); settle()
  driver$run_js("document.querySelector('input[name=\"rna-ruv_design\"]:checked').focus();true")
  say("focus", focus())
  for (i in 1:3) { key("ArrowDown", 40); say("arrow", i, focus(), state("rna"), rules("rna")) }
  driver$run_js("document.querySelector('input[name=\"rna-ruv_k_rule\"]:checked').focus();true")
  key("ArrowDown", 40); say("rule arrow", focus(), state("rna"))
  expect_identical(page("rna", "ruv_k_rule"), app("rna", "ruv_k_rule"))
  driver$run_js("window.liveLog=[];var n=document.getElementById('rna-ruv_k_rule_note');if(n){new MutationObserver(function(m){m.forEach(function(x){window.liveLog.push(x.type+':'+n.style.display+':'+n.textContent);});}).observe(n,{childList:true,attributes:true});}true")
  driver$run_js(paste0(click("rna", "ruv_design", "first_pass_nulls"), "true")); settle()
  driver$run_js(paste0(click("rna", "ruv_k_rule", "sweep_bounded"), "true")); settle()
  driver$run_js(paste0(click("rna", "ruv_design", "groups_all_features"), "true")); settle()
  say("live", driver$get_js("JSON.stringify(window.liveLog)"))
  say("html", driver$get_js("document.getElementById('rna-ruv_k_rule').outerHTML"))
  tree <- s$Accessibility$getFullAXTree()$nodes
  for (n in tree) if (isTRUE(n$role$value %in% c("radio", "radiogroup", "status")) && grepl("number|Separation|offered|factors", paste(n$name$value, "")))
    say("ax", n$role$value, n$name$value)
})
