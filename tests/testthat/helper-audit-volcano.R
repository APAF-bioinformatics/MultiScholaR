# Drives one Glimma page in a browser: every control the user has; prints facts, asserts little.
aud_volcano <- function(session, window, label, dir) {
  js <- function(script, wait = FALSE) session$Runtime$evaluate(script, returnByValue = TRUE, awaitPromise = wait)$result$value
  say <- function(...) message("AUV ", label, " | ", ...)
  w <- function(script) js(sprintf("(function(){ var w=%s, d=w.document, S=%s; %s })()", window$expr, window$scope, script))
  until <- Sys.time() + 180
  ready <- "return !!(S(d) && Array.from(S(d).querySelectorAll('a')).find(a=>/^Save All/.test(a.textContent)));"
  while (!isTRUE(tryCatch(w(ready), error = function(e) FALSE))) {
    if (Sys.time() > until) { say("NOT READY"); return(invisible(NULL)) }
    Sys.sleep(1)
  }
  Sys.sleep(3)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  session$Browser$setDownloadBehavior(behavior = "allow", downloadPath = dir)
  answered <- isTRUE(window$app) && isTRUE(window$answers)
  # the question: recorded; where the build does not answer it itself, the user's OK is given
  w(sprintf("w.__asked=[]; var old=w.confirm; w.confirm=function(t){ var r=%s; w.__asked.push(t+' => '+r); return r; }; return 1;",
    if (answered) "old.call(w,t)" else "true"))
  get <- function(what, press) {
    before <- list.files(dir)
    press()
    end <- Sys.time() + 25
    repeat {
      new <- grep("crdownload$|[.]tmp$|^[.]", setdiff(list.files(dir), before), value = TRUE, invert = TRUE)
      if (length(new) || Sys.time() > end) break
      Sys.sleep(0.5)
    }
    Sys.sleep(1)
    if (!length(new)) { say(what, ": NO FILE"); return(NULL) }
    file <- file.path(dir, new[[1L]])
    target <- file.path(dir, paste0(length(list.files(dir)), "-", gsub("[^A-Za-z0-9]", "", what), "__", new[[1L]]))
    file.rename(file, target)
    target
  }
  press <- function(text) function() w(sprintf(
    "var a=Array.from(S(d).querySelectorAll('a')).find(a=>a.textContent.trim().indexOf(%s)===0); if(a) a.click(); return !!a;",
    jsonlite::toJSON(text, auto_unbox = TRUE)))
  table <- function(what, text) {
    f <- get(what, press(text))
    if (is.null(f)) return(NULL)
    x <- utils::read.csv(f, check.names = FALSE)
    say(what, ": file ", sub("^.*__", "", f), " rows ", nrow(x), " cols ", ncol(x), " [", paste(names(x), collapse = ","), "] md5 ",
      unname(tools::md5sum(f)))
    unname(tools::md5sum(f))
  }
  dt <- "var t=w.$(S(d).querySelector('.dataTables_scrollBody table')||S(d).querySelector('table.dataTable')).DataTable();"
  say("sandbox: ", w("var f=w.frameElement; return f ? String(f.getAttribute('sandbox')) : 'no frame';"))
  say("rows in table ", w(paste(dt, "return t.rows().count();")))
  first <- table("Save All, nothing selected", "Save All")
  first_id <- w(paste(dt, "return String(t.row(0).data()[Object.keys(t.row(0).data()).includes('gene') ? 'gene' : t.settings()[0].aoColumns[0].data]);"))
  say("search '", first_id, "' shows ", w(sprintf(paste(
    "var i=S(d).querySelector('.dataTables_filter input'); i.value=%s; i.dispatchEvent(new w.Event('input',{bubbles:true}));",
    "i.dispatchEvent(new w.KeyboardEvent('keyup',{bubbles:true}));", dt, "return t.rows({search:'applied'}).count();"),
    jsonlite::toJSON(first_id, auto_unbox = TRUE))))
  Sys.sleep(1)
  w("S(d).querySelector('.dataTables_scrollBody tbody tr, table.dataTable tbody tr').querySelector('td').click(); return 1;")
  Sys.sleep(2)
  shown <- "return S(d).querySelector('.geneDisplay').textContent+' ; expression: '+(S(d).querySelector('.expressionContainer')||{textContent:'(none)'}).textContent.slice(0,120);"
  say("table row pressed, chosen: ", w(shown))
  table("Save, one selected", "Save (")
  second <- table("Save All, one selected", "Save All")
  say("Save All same with and without selection: ", identical(first, second))
  w("S(d).querySelector('.clearSubset').click(); return 1;")
  Sys.sleep(1)
  # a real mouse over and on a point
  w("S(d).scrollIntoView ? S(d).scrollIntoView() : 0; return 1;")
  Sys.sleep(1)
  at <- w(paste("var r=w.frameElement ? w.frameElement.getBoundingClientRect() : {left:0,top:0};",
    "var p=Array.from(S(d).querySelectorAll('.xyContainer path, .xyContainerSingle path')).filter(e=>e.__data__&&e.__data__.datum&&e.__data__.datum.gene!==undefined);",
    "if(!p.length) return 'none'; var best=p.reduce((a,b)=>a.__data__.y<b.__data__.y?a:b); var q=best.getBoundingClientRect();",
    "return [r.left+q.left+q.width/2, r.top+q.top+q.height/2, p.length].join(',');"))
  say("point at ", at)
  if (!is.null(at) && !identical(at, "none")) {
    xy <- as.numeric(strsplit(at, ",")[[1L]])
    for (shift in c(-6, 0)) { session$Input$dispatchMouseEvent(type = "mouseMoved", x = xy[1] + shift, y = xy[2]); Sys.sleep(0.7) }
    say("hover: ", w("var e=d.getElementById('vg-tooltip-element'); return e ? e.className+' '+e.innerText.replace(/\\s+/g,' ').slice(0,200) : 'NO TOOLTIP';"))
    session$Input$dispatchMouseEvent(type = "mousePressed", x = xy[1], y = xy[2], button = "left", clickCount = 1)
    session$Input$dispatchMouseEvent(type = "mouseReleased", x = xy[1], y = xy[2], button = "left", clickCount = 1)
    Sys.sleep(2)
    say("point pressed, chosen: ", w(shown), " ; table shows ", w(paste(dt, "return t.rows({search:'applied'}).count();")))
    table("Save, point selected", "Save (")
  }
  for (plot in c("Summary plot (PNG)", "Summary plot (SVG)", "Expression plot (PNG)", "Expression plot (SVG)")) {
    f <- get(plot, press(plot))
    if (!is.null(f)) say(plot, ": file ", sub("^.*__", "", f), " bytes ", file.size(f), " head ",
      gsub("[^ -~]", ".", rawToChar(replace(b <- readBin(f, "raw", 12), b == 0, as.raw(46)))))
  }
  say("asked: ", w("return w.__asked.join(' || ');"))
  say("other question passes through as: ", if (answered && is.null(w("return w.frameElement ? 1 : null;"))) "not tried in page" else
    if (answered) w("return String(w.confirm('Delete everything?'));") else "n/a")
  say("application inside the frame: ", w("return !!d.querySelector('.shiny-bound-input');"))
  invisible(first)
}
aud_frame <- function(selector, app = TRUE, answers = TRUE) list(app = app, answers = answers,
  expr = sprintf("document.querySelector('%s').contentWindow", selector), scope = "(function(d){return d.body;})")
aud_page <- function(selector = NULL, app = FALSE, answers = FALSE) list(app = app, answers = answers, expr = "window",
  scope = if (is.null(selector)) "(function(d){return d.body;})" else sprintf("(function(d){return d.querySelector('%s');})", selector))
# in the running application: the page made with the analysis, the page built at another threshold, the saved file
aud_app_volcano <- function(driver, root, label, more = FALSE) {
  da <- function(input) e2e_input_id("proteomics", "da", input)
  e2e_switch_workflow_tab(driver, "proteomics", "differential_expression")
  e2e_set_input_and_idle(driver, da("da_results_tabs"), "Volcano Plot", timeout = 240000L)
  e2e_set_input_and_idle(driver, da("volcano_interactive"), TRUE, timeout = 240000L)
  session <- driver$get_chromote_session()
  box <- paste0("#", da("volcano_glimma"))
  Sys.sleep(5)
  e2e_wait_for_idle(driver, timeout = 240000L)
  answers <- "glimmaSaveAnswered" %in% all.names(body(diaDaVolcanoGlimmaView)) ||
    any(grepl("glimmaSaveAnswered", deparse(body(diaDaVolcanoGlimmaView)), fixed = TRUE))
  message("AUV ", label, " | build answers: ", answers, " ; frames ", session$Runtime$evaluate(
    sprintf("document.querySelectorAll('%s iframe').length", box), returnByValue = TRUE)$result$value)
  aud_volcano(session, aud_frame(paste(box, "iframe"), answers = answers), paste(label, "frame"), file.path(root, "aud", gsub("\\W", "", label)))
  if (!more) return(invisible(NULL))
  html <- list.files(root, "[.]html$", recursive = TRUE, full.names = TRUE)
  html <- grep("Interactive_Volcano", html, value = TRUE)
  message("AUV ", label, " | saved pages: ", paste(basename(html), collapse = " "))
  if (length(html)) {
    alone <- chromote::ChromoteSession$new()
    alone$Page$navigate(paste0("file://", utils::URLencode(html[[1L]])))
    try(aud_volcano(alone, aud_page(), paste(label, "saved file"), file.path(root, "aud", paste0(gsub("\\W", "", label), "file"))))
    alone$close()
  }
  e2e_set_input_and_idle(driver, da("da_q_val_thresh"), 0.2, timeout = 240000L)
  Sys.sleep(20)
  e2e_wait_for_idle(driver, timeout = 240000L)
  message("AUV ", label, " | at 0.2 frames ", session$Runtime$evaluate(sprintf("document.querySelectorAll('%s iframe').length", box),
    returnByValue = TRUE)$result$value)
  try(aud_volcano(session, aud_page(box, app = TRUE, answers = answers), paste(label, "in page"),
    file.path(root, "aud", paste0(gsub("\\W", "", label), "page"))))
  e2e_set_input_and_idle(driver, da("da_q_val_thresh"), 0.05, timeout = 240000L)
}
aud_journey <- function(lane_id) {
  text <- readLines(testthat::test_path("helper-e2e-ux-reopen.R"), warn = FALSE)
  one <- which(grepl('if (route == "copied") copy()', text, fixed = TRUE))
  two <- which(grepl('note("analysis status after the load", got$da_status)', text, fixed = TRUE))
  stopifnot(length(one) == 1L, length(two) == 1L)
  text[[one]] <- paste0("    aud_app_volcano(driver, root, paste(lane_id, 'after analysis'), TRUE)\n", text[[one]])
  text[[two]] <- paste0(text[[two]], "\n    if (grepl('Analysis Complete', got$da_status, fixed = TRUE)) aud_app_volcano(driver, root, paste(lane_id, 'after load')) else message('AUV ', lane_id, ' no results after load')\n    return(got)")
  env <- new.env(parent = globalenv())
  env <- new.env(parent = environment(.uxr_journey))
  eval(parse(text = text), env)
  env$.uxr_journey(lane_id, character(0), character(0), "copied", TRUE, case_id = paste0("AUDVOL-", lane_id))
  testthat::expect_true(TRUE)
}
