# Audit: when is the co-regulation grid drawn, does it move, and does an early click survive? (diagnosis, not a repeat of the test)
suppressMessages({pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = FALSE); library(testthat)})
Sys.setenv(TESTTHAT = "true"); dir.create("audit-out", showWarnings = FALSE); root <- normalizePath("."); setwd("tests/testthat")
e <- new.env(parent = asNamespace("MultiScholaR"))
for (h in list.files(".", "^helper.*\\.R$")) try(sys.source(h, e), silent = TRUE)
s <- readLines("test-kit438-coregulation-browser.R"); p <- tempfile(); writeLines(s[seq_len(grep("^test_that\\(", s)[1L] - 1L)], p); sys.source(p, e)
rec <- paste0("window.auLog=[];$(document).on('shiny:value shiny:recalculating',function(ev){if(ev.type=='shiny:value'||ev.target.id=='co-grid')window.auLog.push([Math.round(performance.now()),ev.type,ev.target.id]);});",
  "window.auTop=null;setInterval(function(){var g=document.getElementById('co-grid');if(!g)return;var t=Math.round(g.getBoundingClientRect().top+window.scrollY);if(t!==window.auTop){window.auTop=t;window.auLog.push([Math.round(performance.now()),'gridtop',t]);}},10);")
ready <- "(function(){var el=document.getElementById('co-grid');if(!el)return false;var gd=el._fullLayout?el:el.querySelector('.js-plotly-plot');return !!(gd&&gd._fullLayout&&gd._fullLayout.xaxis3&&gd.data&&gd.data.length>0);})()"
for (mode in rep(c("test", "slow", "idle"), 4)) try({
  dir <- e$k438AppDir(tempfile("st")); f <- file.path(dir, "app.R"); a <- readLines(f)
  dir.create(sub('.*Import\\("([^"]+)".*', "\\1", grep("CoregulationImport", a, value = TRUE)), showWarnings = FALSE)
  a <- sub("ui <- shiny::fluidPage\\(", paste0("ui <- shiny::fluidPage(shiny::tags$script(shiny::HTML(", gsub("\\\\", "\\\\\\\\", deparse1(rec)), ")),"), a); writeLines(a, f)
  app <- shinytest2::AppDriver$new(app_dir = dir, load_timeout = 240000L, timeout = 60000L, width = 1440L, height = 1100L, wait = FALSE)
  ch <- app$get_chromote_session(); if (mode == "slow") ch$Emulation$setCPUThrottlingRate(rate = 8)
  app$wait_for_js(ready, timeout = 120000L); if (mode == "idle") { app$wait_for_idle(1500, timeout = 60000); Sys.sleep(2) }
  pos <- e$k438Pixel(app, 3L, 1, 0.5)
  app$run_js("window.auLog.push([Math.round(performance.now()),'position','taken']);['mousedown'].forEach(function(n){document.addEventListener(n,function(){window.auLog.push([Math.round(performance.now()),n,'']);},true);});")
  e$k438Click(app, pos); Sys.sleep(8)
  txt <- app$get_js("document.querySelector('[data-testid=\"integration-coregulation-details\"]').innerText")
  hit <- grepl(e$k436ProteinId(8L), txt); now <- e$k438Pixel(app, 3L, 1, 0.5)
  cat("CLICK", mode, "| details filled:", hit, "| glyph moved by", round(now - pos, 1), "px\n"); log <- app$get_js("window.auLog")
  cat(paste0("  ", vapply(log, function(x) paste(unlist(x), collapse = " "), "")[vapply(log, function(x) unlist(x)[[2]] != "shiny:value" || unlist(x)[[3]] %in% c("co-grid", "co-summary", "co-details", "co-status", "co-filter_note"), NA)]), sep = "\n")
  if (!hit) { e$k438Click(app, now); Sys.sleep(5); cat("  second click fills it:", grepl(e$k436ProteinId(8L), app$get_js("document.querySelector('[data-testid=\"integration-coregulation-details\"]').innerText")), "\n") }
  app$stop() })
file.create(file.path(root, "audit-out", "done.txt"))
