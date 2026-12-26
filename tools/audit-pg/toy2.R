# Audit tooling, never merged: the guard and the real msr-step messages on a small app, in awkward orders.
Sys.setenv(NOT_CRAN = "true"); pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
dir <- tempfile("toy"); dir.create(dir); saveRDS(list(a = desktopShellScript(), b = pressGuardScript()), file.path(dir, "s.rds"))
writeLines(c("s <- readRDS('s.rds')",
 "ui <- shiny::fluidPage(shiny::tags$head(shiny::tags$script(shiny::HTML(s$a)), shiny::tags$script(shiny::HTML(s$b))), lapply(c('apply_a','apply_b','apply_flash','apply_late','apply_none'), function(i) shiny::actionButton(i, i)), shiny::actionButton('x_cancel','Cancel'), shiny::textOutput('tick'), shiny::textOutput('n'))",
 "server <- function(input, output, session) { n <- shiny::reactiveValues(a=0,b=0,flash=0,late=0,none=0,cancel=0); k <- 0; m <- function(id, on) session$sendCustomMessage('msr-step', list(id = id, running = on)); live <- new.env()",
 " step <- function(name, secs) { k <<- k + 1; id <- paste0(name, k); live[[name]] <- id; m(id, TRUE); later::later(function() m(id, FALSE), secs) }",
 " output$tick <- shiny::renderText({ shiny::invalidateLater(50); format(Sys.time(), '%OS3') })",
 " shiny::observeEvent(input$apply_a, { n$a <- n$a + 1; step('a', 4) }); shiny::observeEvent(input$apply_b, { n$b <- n$b + 1; step('b', 8) })",
 " shiny::observeEvent(input$apply_flash, { n$flash <- n$flash + 1; m('f', TRUE); m('f', FALSE) })",
 " shiny::observeEvent(input$apply_late, { n$late <- n$late + 1; later::later(function() shiny::withReactiveDomain(session, step('late', 3)), 1) })",
 " shiny::observeEvent(input$apply_none, { n$none <- n$none + 1 }); shiny::observeEvent(input$x_cancel, { n$cancel <- n$cancel + 1; if (!is.null(live$b)) m(live$b, FALSE) })",
 " output$n <- shiny::renderText(jsonlite::toJSON(shiny::reactiveValuesToList(n), auto_unbox = TRUE)) }", "shiny::shinyApp(ui, server)"), file.path(dir, "app.R"))
say <- function(...) cat("TOY", ..., "\n")
d <- shinytest2::AppDriver$new(dir, load_timeout = 60000, wait = FALSE); Sys.sleep(8)
arm <- function() d$run_js("window.ev=[];window.t0=Date.now();window.p=function(i){document.getElementById(i).click()};new MutationObserver(function(a){a.forEach(function(r){var b=r.target,h=b.classList.contains('msr-pressed');if(h!==!!b.h){b.h=h;ev.push((Date.now()-t0)+(h?' held ':' free ')+b.id)}})}).observe(document.body,{subtree:true,attributes:true,attributeFilter:['class']});true")
arm(); Sys.sleep(1)
go <- function(label, js, wait) { a <- d$get_js("document.getElementById('n').textContent"); d$run_js(sprintf("ev=[];t0=Date.now();%s;true", js)); Sys.sleep(wait); say(label, "|", a, "->", d$get_js("document.getElementById('n').textContent"), "|", paste(unlist(d$get_js("ev")), collapse = "; "), "| held at the end:", d$get_js("document.querySelectorAll('.msr-pressed').length")) }
rep <- function(id, ts) paste0("p('", id, "');[", paste(ts, collapse = ","), "].forEach(function(t){setTimeout(function(){p('", id, "')},t)})")
go("4 s step, 6 presses", rep("apply_a", c(200, 700, 1500, 2500, 3500)), 8)
for (i in 1:5) go("start and end in one go", "p('apply_flash')", 3)
go("start said 1 s after the press, second press at 2 s", rep("apply_late", 2000), 8)
go("no step", "p('apply_none')", 3)
go("a at 0, b (8 s) at 2 s", "p('apply_a');setTimeout(function(){p('apply_b')},2000)", 13)
go("b at 0, a (4 s) at 1 s", "p('apply_b');setTimeout(function(){p('apply_a')},1000)", 12)
go("b at 0, Cancel at 1.5 s and 2.2 s", "p('apply_b');setTimeout(function(){p('x_cancel')},1500);setTimeout(function(){p('x_cancel')},2200)", 6)
go("stale entry before the press", "msrDesktop.running.old=true;p('apply_a');setTimeout(function(){p('apply_a')},1500)", 8)
go("stale entry left after the press (an end message lost)", "p('apply_none');setTimeout(function(){msrDesktop.running.lost=true},100)", 8)
d$run_js("delete msrDesktop.running.lost;delete msrDesktop.running.old;true"); Sys.sleep(2)
go("no running list", "window.keep=msrDesktop.running;delete msrDesktop.running;p('apply_none')", 4)
go("no msrDesktop", "window.md=msrDesktop;window.msrDesktop=undefined;p('apply_none')", 4); d$run_js("window.msrDesktop=md;md.running={};true")
go("connection lost during b", "p('apply_b');setTimeout(function(){Shiny.shinyapp.$socket.close()},1500)", 5)
d$run_js("window.location.reload();true"); Sys.sleep(5); arm(); go("after a reload", rep("apply_a", 1500), 8)
say("COMPLETE")
