# Per page of the running app (test tooling only): accessibility scan (axe-core), Tab-key walk and downloads.

# axe-core is fetched at run time and checked against this hash; it is not vendored and not a package dependency.
uxAxeVersion <- "4.10.2"
uxAxeSha256 <- "b511cd9dec01c76f4b2ad1723b66b6db37d4c2eb4ed199076e1829d9ee7b75e3"

uxAxeSource <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      file <- tempfile(fileext = ".js")
      utils::download.file(sprintf("https://cdn.jsdelivr.net/npm/axe-core@%s/axe.min.js", uxAxeVersion), file, quiet = TRUE, mode = "wb")
      actual <- digest::digest(file = file, algo = "sha256")
      if (!identical(actual, uxAxeSha256)) stop("axe-core hash mismatch: ", actual)
      cached <<- paste(readLines(file, warn = FALSE), collapse = "\n")
    }
    cached
  }
})

uxAxe <- function(driver) {
  session <- driver$get_chromote_session()
  present <- isTRUE(driver$get_js("!!window.axe"))
  if (!present) session$Runtime$evaluate(expression = uxAxeSource(), timeout_ = 60)
  result <- session$Runtime$evaluate(
    expression = paste0("axe.run(document, {resultTypes:['violations','incomplete']}).then(function(r){return JSON.stringify({",
      "violations: r.violations.map(function(v){return {id:v.id, impact:v.impact, help:v.help, n:v.nodes.length,",
      "nodes:v.nodes.slice(0,8).map(function(n){return {target:n.target.join(' '), summary:n.failureSummary, html:n.html.slice(0,200)};})};}),",
      "incomplete: r.incomplete.map(function(v){return {id:v.id, impact:v.impact, n:v.nodes.length};}), passes: r.passes.length});})"),
    awaitPromise = TRUE, returnByValue = TRUE, timeout_ = 120)
  jsonlite::fromJSON(result$result$value, simplifyVector = FALSE)
}

uxFocusBaselineJs <- paste0("(function(){var s=Array.from(document.querySelectorAll('a[href],button,input,select,textarea,[tabindex],summary,iframe,[onclick],.omic-selection-box,.selectize-input input'));",
  "document.activeElement&&document.activeElement.blur();window.scrollTo(0,0);var n=0,clickOnly=[];",
  "s.forEach(function(e){var c=getComputedStyle(e);e.__uxStyle=[c.outlineStyle,c.outlineWidth,c.boxShadow,c.borderColor,c.backgroundColor,c.textDecorationLine].join('|');",
  "if(!e.checkVisibility||!e.checkVisibility({checkVisibilityCSS:true})){return;}if(e.disabled){return;}",
  "if(e.tabIndex>=0){n++;}else if(e.hasAttribute('onclick')||e.matches('.omic-selection-box')){clickOnly.push(e.id||(e.innerText||'').trim().slice(0,60));}});",
  "window.__uxSeen=new Map();return JSON.stringify({tabbable:n, click_only_not_tabbable:clickOnly});})()")

uxFocusJs <- paste0("(function(){var e=document.activeElement;if(!e||e===document.body){return JSON.stringify({body:true});}",
  "var c=getComputedStyle(e);var now=[c.outlineStyle,c.outlineWidth,c.boxShadow,c.borderColor,c.backgroundColor,c.textDecorationLine].join('|');",
  "var box=e.closest('.selectize-input, .btn-file, .form-group');var bc=box?getComputedStyle(box):null;",
  "if(!window.__uxSeen.has(e)){window.__uxSeen.set(e,window.__uxSeen.size);}var r=e.getBoundingClientRect();",
  "var outlined=c.outlineStyle!=='none'&&parseFloat(c.outlineWidth)>0;",
  "return JSON.stringify({n:window.__uxSeen.get(e),tag:e.tagName.toLowerCase(),id:e.id||null,type:e.type||null,",
  "label:(e.getAttribute('aria-label')||(e.labels&&e.labels[0]&&e.labels[0].innerText)||e.innerText||e.title||'').trim().slice(0,80),",
  "visible_focus: outlined || (e.__uxStyle!==undefined && e.__uxStyle!==now), outline:c.outlineStyle+' '+c.outlineWidth,",
  "on_screen: r.width>1&&r.height>1, x:Math.round(r.left), y:Math.round(r.top+window.scrollY)});})()")

uxTabKey <- function(session) {
  session$Input$dispatchKeyEvent(type = "rawKeyDown", key = "Tab", code = "Tab", windowsVirtualKeyCode = 9, nativeVirtualKeyCode = 9)
  session$Input$dispatchKeyEvent(type = "keyUp", key = "Tab", code = "Tab", windowsVirtualKeyCode = 9, nativeVirtualKeyCode = 9)
}

#' Tab from the top of the page: the order, whether focus is visible, and whether it gets stuck.
uxTabWalk <- function(driver, max_presses = 250L) {
  session <- driver$get_chromote_session()
  base <- jsonlite::fromJSON(driver$get_js(uxFocusBaselineJs), simplifyVector = FALSE)
  order <- list()
  repeats <- 0L
  last <- -1L
  end <- "press limit reached"
  stop_at <- Sys.time() + 40
  for (i in seq_len(max_presses)) {
    if (Sys.time() > stop_at) { end <- "stopped after 40 s"; break }
    uxTabKey(session)
    at <- jsonlite::fromJSON(driver$get_js(uxFocusJs), simplifyVector = FALSE)
    if (isTRUE(at$body)) {
      if (length(order)) { end <- "focus left the page"; break }
      next
    }
    if (identical(at$n, last)) {
      repeats <- repeats + 1L
      if (repeats >= 3L) { end <- paste("trap: focus stays on", at$tag, at$id %||% at$label); break }
      next
    }
    repeats <- 0L
    last <- at$n
    if (at$n < length(order)) {
      end <- if (at$n == 0L) "returned to the first element" else paste0("cycle back to element ", at$n + 1L, " of ", length(order))
      break
    }
    order[[length(order) + 1L]] <- at
  }
  list(tabbable = base$tabbable, visited = length(order), end = end,
    no_visible_focus = sum(vapply(order, function(o) !isTRUE(o$visible_focus), logical(1))),
    click_only_not_tabbable = base$click_only_not_tabbable, order = order)
}

# Whether a saved file opens, by its extension.
uxOpens <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (!file.exists(path) || file.size(path) == 0) return("no: empty or missing")
  magic <- function(n) readBin(path, "raw", n)
  tryCatch({
    switch(ext,
      xlsx = paste("yes:", length(openxlsx::getSheetNames(path)), "sheets"),
      docx = , zip = paste("yes:", nrow(utils::unzip(path, list = TRUE)), "entries"),
      csv = paste("yes:", nrow(utils::read.csv(path, check.names = FALSE)), "rows"),
      tsv = , tab = paste("yes:", nrow(utils::read.delim(path, check.names = FALSE, quote = "")), "rows"),
      rds = { readRDS(path); "yes" },
      json = { jsonlite::fromJSON(path, simplifyVector = FALSE); "yes" },
      png = if (identical(magic(4L), as.raw(c(0x89, 0x50, 0x4e, 0x47)))) "yes: PNG header" else "no: not a PNG",
      pdf = if (identical(rawToChar(magic(4L)), "%PDF")) "yes: PDF header" else "no: not a PDF",
      parquet = paste("yes:", nrow(arrow::read_parquet(path)), "rows"),
      html = , txt = , md = , svg = , r = , rmd = , fasta = , log = { readLines(path, n = 5L, warn = FALSE); "yes: text" },
      paste("not checked: ." , ext))
  }, error = function(e) paste("no:", conditionMessage(e)))
}

.uxDownloaded <- new.env(parent = emptyenv())

# Save every download link on the current page.
uxDownloads <- function(driver, state, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  links <- Filter(function(b) identical(b$kind, "download"), state$buttons)
  for (link in links) {
    key <- link$id %||% link$label
    if (!is.null(.uxDownloaded[[key]])) next
    record <- list(id = link$id, label = link$label, page = uxPageTitle(state), enabled = link$enabled)
    if (is.null(link$id)) {
      record$result <- "no id: not saved"
    } else {
      got <- tryCatch(uxBounded(driver$get_download(link$id), 60), error = function(e) e)
      if (inherits(got, "error")) {
        record$result <- paste("failed:", substr(conditionMessage(got), 1L, 400L))
      } else {
        folder <- file.path(dir, sprintf("%02d", length(ls(.uxDownloaded)) + 1L))
        dir.create(folder, showWarnings = FALSE)
        saved <- file.path(folder, basename(got))
        file.copy(got, saved)
        record$result <- "saved"
        record$name <- basename(got)
        record$bytes <- file.size(saved)
        record$opens <- uxOpens(saved)
      }
    }
    .uxDownloaded[[key]] <- record
  }
  jsonlite::write_json(unname(mget(ls(.uxDownloaded), envir = .uxDownloaded)), file.path(dir, "downloads.json"),
    auto_unbox = TRUE, null = "null", pretty = TRUE)
}

# Every file under the project folder: what the app's export and save buttons wrote.
uxProjectFiles <- function(root, out) {
  files <- list.files(root, recursive = TRUE, full.names = TRUE)
  rows <- lapply(files, function(f) list(file = substring(f, nchar(root) + 2L), bytes = file.size(f),
    opens = if (file.size(f) < 5e7) uxOpens(f) else "not checked: large"))
  jsonlite::write_json(rows, out, auto_unbox = TRUE, pretty = TRUE)
}

# The pass over every page after a journey: capture any page not yet seen, scan it, walk it by keyboard, save downloads.
uxPagePass <- function(driver, dir, deadline = Sys.time() + 3600) {
  records <- list()
  scanned <- character()
  pass <- function(driver, state) {
    key <- uxPageKey(state)
    if (key %in% scanned) return(invisible())
    started <- Sys.time()
    scanned <<- c(scanned, key)
    if (!key %in% .ux$seen_pages) uxShot(driver, paste0("tour_", gsub(" > ", "_", key)), "navigation only: the journey never showed this page", "tour", force = TRUE)
    record <- list(page = uxPageTitle(state), key = key)
    if (Sys.time() > deadline) {
      record$not_scanned <- "timed out: the page pass's time limit"
      records[[length(records) + 1L]] <<- record
      jsonlite::write_json(records, file.path(dir, "a11y.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
      return(invisible())
    }
    record$axe <- tryCatch(uxAxe(driver), error = function(e) list(error = conditionMessage(e)))
    record$measures <- tryCatch(uxMeasures(driver), error = function(e) list(error = conditionMessage(e)))
    record$keyboard <- tryCatch(uxTabWalk(driver), error = function(e) list(error = conditionMessage(e)))
    record$light <- tryCatch({
      driver$run_js("if (document.body.classList.contains('dark-mode')) toggleDarkMode();")
      Sys.sleep(0.8)
      list(axe = uxAxe(driver), contrast = uxBadContrast(driver), measures = driver$get_js(h$uxf3Measures))
    }, error = function(e) list(error = conditionMessage(e)))
    driver$run_js("if (!document.body.classList.contains('dark-mode')) toggleDarkMode();")
    Sys.sleep(0.8)
    records[[length(records) + 1L]] <<- record
    tryCatch(uxDownloads(driver, state, file.path(dir, "downloads")), error = function(e) message("downloads: ", conditionMessage(e)))
    jsonlite::write_json(records, file.path(dir, "a11y.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
    uxWriteInventory()
    uxProgress("page pass %s (%.0f s)", uxPageTitle(state), as.numeric(difftime(Sys.time(), started, units = "secs")))
  }
  first <- uxState(driver)
  if (!is.null(first)) pass(driver, first)
  uxWalk(driver, pass)
  invisible(length(records))
}

# Texts under the contrast they need (helper-ux-fix2-scan.R's measure).
uxBadContrast <- function(driver) {
  records <- strsplit(driver$get_js(h$uxfContrast), "\n", fixed = TRUE)[[1L]]
  if (!length(records)) return(list())
  as.list(records[vapply(strsplit(records, "|", fixed = TRUE), function(r) as.numeric(r[[1L]]) < as.numeric(r[[2L]]), logical(1))])
}

uxFiguresJs <- paste0("JSON.stringify(Array.from(document.querySelectorAll('.content-wrapper img, .content-wrapper iframe, .content-wrapper canvas, .content-wrapper .html-widget'))",
  ".filter(function(e){return e.checkVisibility && e.checkVisibility({checkVisibilityCSS:true});}).map(function(e){return {tag:e.tagName.toLowerCase(),",
  "output:(e.closest('.shiny-bound-output')||{}).id||null, alt:e.getAttribute('alt'), title:e.getAttribute('title'), label:e.getAttribute('aria-label')};}))")

# What a screen reader is given: focusable things without a name, the words of every figure, live areas, landmarks,
# sliders, circles that turn, the marks of the tabs, steps and the left menu.
uxMeasures <- function(driver) {
  session <- driver$get_chromote_session()
  js <- function(code) driver$get_js(code)
  nodes <- session$Accessibility$getFullAXTree(timeout_ = 60)$nodes
  focusable <- Filter(function(n) !isTRUE(n$ignored) &&
    any(vapply(n$properties, function(p) identical(p$name, "focusable") && isTRUE(p$value$value), logical(1))), nodes)
  nameless <- Filter(function(n) !nzchar(trimws(n$name$value %||% "")) && !identical(n$role$value, "RootWebArea"), focusable)
  describe <- function(n) {
    node <- tryCatch(session$DOM$describeNode(backendNodeId = n$backendDOMNodeId)$node, error = function(e) NULL)
    paste(n$role$value, node$nodeName, paste(unlist(node$attributes), collapse = " "))
  }
  list(focusable = length(focusable), nameless = lapply(utils::head(nameless, 25L), describe),
    names = lapply(focusable, function(n) paste0(n$role$value, ": ", substr(n$name$value %||% "", 1L, 100L))),
    figures = jsonlite::fromJSON(js(uxFiguresJs), simplifyVector = FALSE),
    contrast = uxBadContrast(driver), edges = js(h$uxf3Measures), landmarks = js(h$uxf3Landmarks), unreachable = js(h$uxf3Unreachable),
    live = js("Array.from(document.querySelectorAll('[aria-live]')).filter(function(e){return e.checkVisibility();}).map(function(e){return (e.id||e.className)+'='+e.getAttribute('aria-live')+' '+(e.textContent||'').length;}).join('; ')"),
    circles = js("Array.from(document.querySelectorAll('.load-container, .shiny-spinner-placeholder, .loader, .fa-spin, .recalculating')).filter(function(e){return e.checkVisibility({checkVisibilityCSS:true});}).map(function(e){return e.className+' '+((e.closest('.shiny-bound-output,.shiny-spinner-output-container')||{}).id||'');}).join('; ')"),
    steps = js("Array.from(document.querySelectorAll('.stepper-step')).filter(function(e){return e.checkVisibility();}).map(function(e){return e.className+' | '+(e.textContent||'').replace(/\\s+/g,' ').trim()+' | '+(e.getAttribute('aria-label')||'')+' | '+(e.getAttribute('aria-current')||'');}).join(' ;; ')"),
    menu = js("Array.from(document.querySelectorAll('.sidebar-menu a')).filter(function(e){return e.checkVisibility();}).map(function(e){return (e.textContent||'').trim()+' '+(e.getAttribute('aria-current')||'-')+' '+getComputedStyle(e).boxShadow;}).join(' ;; ')"))
}
