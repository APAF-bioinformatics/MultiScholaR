# Audit tooling, never merged: the hold in awkward moments, with the script before and after the change.
Sys.setenv(NOT_CRAN = "true"); pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE); source("tools/audit-pg/old.R")
say <- function(...) cat("GD", ..., "\n")
appdir <- function(script) { dir <- tempfile("pg"); dir.create(dir); writeLines(c(
  sprintf("script <- %s", paste(deparse(script), collapse = "\n")), "n <- new.env()",
  "ui <- shiny::fluidPage(shiny::tags$head(shiny::tags$script(shiny::HTML(script))),",
  "  lapply(c('apply_slow','apply_short','apply_next','apply_error','apply_stop'), function(i) shiny::actionButton(i, i)), shiny::uiOutput('again'),",
  "  shiny::checkboxInput('poll', 'poll'), shiny::checkboxInput('poll2', 'poll2'), shiny::textOutput('tick'), shiny::textOutput('tick2'), shiny::textOutput('made'))",
  "server <- function(input, output, session) {", "  c0 <- shiny::reactiveValues(slow=0, short=0, nxt=0, err=0, redraw=0)", "  drawn <- shiny::reactiveVal(0)",
  "  output$tick <- shiny::renderText({ if (isTRUE(input$poll)) shiny::invalidateLater(50); format(Sys.time(), '%OS3') })",
  "  output$tick2 <- shiny::renderText({ if (isTRUE(input$poll2)) { shiny::invalidateLater(700); Sys.sleep(0.3) }; format(Sys.time(), '%OS3') })",
  "  shiny::observeEvent(input$apply_slow, { Sys.sleep(2); c0$slow <- c0$slow + 1 })", "  shiny::observeEvent(input$apply_short, { Sys.sleep(0.1); c0$short <- c0$short + 1 })",
  "  shiny::observeEvent(input$apply_next, { Sys.sleep(1); c0$nxt <- c0$nxt + 1 })", "  shiny::observeEvent(input$apply_error, { c0$err <- c0$err + 1; tryCatch(stop('x'), error = function(e) shiny::showNotification('failed')) })",
  "  shiny::observeEvent(input$apply_stop, session$close())",
  "  output$again <- shiny::renderUI({ drawn(); shiny::actionButton('apply_redraw', 'redraw') })", "  shiny::observeEvent(input$apply_redraw, { c0$redraw <- c0$redraw + 1; drawn(drawn() + 1); later::later(function() NULL, 1) })",
  "  output$made <- shiny::renderText(jsonlite::toJSON(shiny::reactiveValuesToList(c0), auto_unbox = TRUE))", "}", "shiny::shinyApp(ui, server)"), file.path(dir, "app.R")); dir }
for (which in c("new", "old")) {
  d <- shinytest2::AppDriver$new(appdir(if (which == "new") pressGuardScript() else oldPressGuardScript()), name = which, load_timeout = 60000)
  js <- function(x) d$get_js(x); made <- function() jsonlite::fromJSON(js("document.getElementById('made').textContent"))
  rest <- function(s = 1) { Sys.sleep(s); for (i in 1:200) { if (!isTRUE(js("!!document.querySelector('.msr-pressed')||document.documentElement.classList.contains('shiny-busy')"))) { Sys.sleep(0.7); if (!isTRUE(js("!!document.querySelector('.msr-pressed')"))) return(TRUE) }; Sys.sleep(0.2) }; FALSE }
  d$run_js("window.clicks=[];window.p=function(id){var b=document.getElementById(id),was=window.dv||0;var s=b.classList.contains('msr-pressed')?'dimmed':'normal';b.click();window.clicks.push(id+' '+s+' '+((window.dv||0)>was?'delivered':'lost'))};document.addEventListener('click',function(){window.dv=(window.dv||0)+1},true);true")
  clicks <- function() { x <- unlist(js("window.clicks")); d$run_js("window.clicks=[];true"); x }
  Sys.sleep(1)
  trial <- function(label, id, key, gap, reps) { got <- integer(); lost <- 0; for (i in seq_len(reps)) { rest(); a <- made()[[key]]; clicks(); Sys.sleep(stats::runif(1, 0, 0.7)); d$run_js(sprintf("p('%s');setTimeout(function(){p('%s')},%d);true", id, id, gap)); Sys.sleep(gap / 1000 + 0.5); rest(2.5); got <- c(got, made()[[key]] - a); lost <- lost + sum(grepl("normal lost", clicks())) }; say(which, label, "| actions per pair:", paste(names(table(got)), table(got), sep = "x", collapse = " "), "| normal-looking clicks lost:", lost, "| free:", rest()) }
  for (g in c(150L, 300L, 700L)) trial(sprintf("2 s step, quiet page, second click after %d ms", g), "apply_slow", "slow", g, 8)
  for (g in c(150L, 600L)) trial(sprintf("0.1 s step, quiet page, second click after %d ms", g), "apply_short", "short", g, 8)
  d$run_js("document.getElementById('poll').click();true"); Sys.sleep(1)
  for (g in c(150L, 700L)) trial(sprintf("2 s step, page redrawn every 50 ms, second click after %d ms", g), "apply_slow", "slow", g, 25)
  d$run_js("document.getElementById('poll').click();document.getElementById('poll2').click();true"); Sys.sleep(1)
  for (g in c(150L, 700L)) trial(sprintf("2 s step, a 0.3 s display every second, second click after %d ms", g), "apply_slow", "slow", g, 25)
  d$run_js("document.getElementById('poll2').click();true"); rest()
  trial("button drawn again by its own step, second click after 150 ms", "apply_redraw", "redraw", 150L, 5)
  trial("step that fails, second click after 150 ms", "apply_error", "err", 150L, 5)
  # pressed while another step runs, then a third step at once
  a <- made(); clicks(); d$run_js("p('apply_slow');window.t0=Date.now();window.hold=0;window.w=setInterval(function(){if(document.getElementById('apply_short').classList.contains('msr-pressed'))window.hold=Date.now()-t0},50);setTimeout(function(){p('apply_short')},800);setTimeout(function(){p('apply_next')},2150);setTimeout(function(){p('apply_short')},2600);true"); Sys.sleep(5); rest(); b <- made()
  say(which, "short pressed at 0.8 s in a 2 s step, next pressed at 2.15 s, short again at 2.6 s | short dimmed until", js("window.hold"), "ms | made slow/short/next:", b$slow - a$slow, b$short - a$short, b$nxt - a$nxt, "|", paste(clicks(), collapse = "; "))
  k <- d$get_chromote_session()$Input; focus <- function(id) d$run_js(sprintf("document.getElementById('%s').focus();true", id))
  space <- function() { k$dispatchKeyEvent(type = "keyDown", key = " ", code = "Space", windowsVirtualKeyCode = 32L, text = " "); k$dispatchKeyEvent(type = "keyUp", key = " ", code = "Space", windowsVirtualKeyCode = 32L) }
  a <- made()$slow; focus("apply_slow"); space(); Sys.sleep(0.15); space(); rest(3); say(which, "Space twice, 150 ms | actions", made()$slow - a)
  box <- js("(function(){var r=document.getElementById('apply_slow').getBoundingClientRect();return [r.left+r.width/2,r.top+r.height/2]})()"); tap <- function() { k$dispatchTouchEvent(type = "touchStart", touchPoints = list(list(x = box[[1]], y = box[[2]]))); k$dispatchTouchEvent(type = "touchEnd", touchPoints = list()) }
  a <- made()$slow; t <- tryCatch({ d$get_chromote_session()$Emulation$setTouchEmulationEnabled(enabled = TRUE); tap(); Sys.sleep(0.15); tap(); "" }, error = function(e) conditionMessage(e)); rest(3); say(which, "touch twice, 150 ms | actions", made()$slow - a, t)
  a <- made()$short; focus("apply_short"); for (i in 1:40) { k$dispatchKeyEvent(type = "keyDown", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L, text = "\r", autoRepeat = i > 1); Sys.sleep(0.04) }; k$dispatchKeyEvent(type = "keyUp", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L); rest(3); say(which, "Enter held about 1.6 s on a 0.1 s step | actions", made()$short - a)
  d$run_js("p('apply_slow');p('apply_stop');true"); Sys.sleep(6); say(which, "connection closed | overlay:", js("!!document.getElementById('shiny-disconnected-overlay')"), "| dimmed:", js("document.querySelectorAll('.msr-pressed').length")); d$run_js("document.getElementById('apply_slow').click();true"); Sys.sleep(3); say(which, "pressed after the loss, 3 s later | dimmed:", js("document.querySelectorAll('.msr-pressed').length"))
  try(d$stop())
}
say("COMPLETE")
