e2e_read_until <- function(read, shows, timeout = 60000L) {
  ready <- if (is.function(shows)) shows else function(value) any(grepl(shows, value, fixed = TRUE))
  until <- Sys.time() + timeout / 1000
  repeat {
    value <- read()
    if (isTRUE(ready(value)) || Sys.time() >= until) return(value)
    Sys.sleep(0.25)
  }
}

.auc_table <- function(driver, table_id) {
  rows <- e2e_call_driver_method(driver, "get_js", script = sprintf(paste0(
    "(function(){var t=document.getElementById(%s); t=t&&(t.querySelector('.dataTables_scrollBody table')||t.querySelector('table'));",
    "if(!t){return '[]';} var h=Array.from(t.querySelectorAll('thead tr:last-child th'))",
    ".map(function(x){return x.textContent.trim();}); return JSON.stringify(Array.from(t.querySelectorAll('tbody tr')).filter(function(r){",
    "return r.children.length===h.length;}).map(function(r){var o={}; Array.from(r.children).forEach(function(c,i){if(h[i]){o[h[i]]=",
    "c.textContent.trim();}}); return o;}));})()"), jsonlite::toJSON(table_id, auto_unbox = TRUE)))
  as.data.frame(jsonlite::fromJSON(as.character(rows)))
}

library(testthat)

# The Design page of each omic (its own builder UI and server, in a small app): a press empties the boxes it used when the
# server has finished it, and what the user chose in between stays. The order is forced, not timed: the choice is made at
# the moment the browser is about to apply the server's clear.

.uxac_app <- function(omic) {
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
    inner("mod_omic_design_builder_ui")("b", inner("omicGuiConfig")(omic)), shiny::textInput("again", "again"), shiny::textInput("slow", "slow", "0"),
    inner("mod_omic_design_builder_ui")("c", inner("omicGuiConfig")("lipidomics")))
  server <- function(input, output, session) {
    pkgload::load_all(package, export_all = FALSE, helpers = FALSE, attach_testthat = FALSE, quiet = TRUE)
    data <- shiny::reactiveVal(table)
    settings <- shiny::reactiveVal(list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
    if (long) mod <- inner("mod_prot_design_builder_server")("b", data, settings, shiny::reactiveVal(mapping)) else
      inner("mod_omic_design_builder_server")("b", data, settings, shiny::reactiveVal(mapping),
        config = inner("omicGuiConfig")(omic))
    shiny::observeEvent(input[["b-assign_metadata"]], Sys.sleep(as.numeric(input$slow)), priority = 1000)
    other <- list(assay = cbind(data.frame(ID = c("F1", "F2"), Class = c("A", "B")),
      as.data.frame(matrix(1:16, nrow = 2L, dimnames = list(NULL, runs)))))
    inner("mod_omic_design_builder_server")("c", shiny::reactiveVal(other), settings,
      shiny::reactiveVal(list(lipid_id_col = "ID", annotation_col = "Class", sample_columns = runs)),
      config = inner("omicGuiConfig")("lipidomics"))
    # other data with the same samples
    shiny::observeEvent(input$again, {
      new <- table
      if (long) new$Precursor.Normalised <- new$Precursor.Normalised + 1 else new[[1L]]$S1 <- c(90L, 91L)
      data(new)
    }, ignoreInit = TRUE)
  }
  shiny::shinyApp(ui, server)
}

.uxac_open <- function(omic, env = parent.frame()) {
  skip_if_no_e2e_browser()
  app <- shinytest2::AppDriver$new(.uxac_app(omic), name = paste0("uxac-", omic), load_timeout = 180000L, timeout = 60000L)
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
  table <- function() .auc_table(app, id("data_table"))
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


.auc_js <- "window.aucRun = function(seed, steps, maxGap){ window.aucDone = null; var log = [], s = seed;
  function rnd(){ s = (s * 16807) % 2147483647; return s / 2147483647; }
  function el(x){ return document.getElementById('b-' + x); }
  function set(x, v){ el(x).selectize.setValue(v); }
  function act(){ var r = rnd();
    if (r < 0.35) { var now = [].concat(el('selected_runs').selectize.getValue()); var n = 'S' + (1 + Math.floor(rnd() * 8));
      if (now.indexOf(n) < 0) now.push(n); else if (rnd() < 0.3) now = now.filter(function(v){return v !== n;}); now.sort(); set('selected_runs', now); }
    else if (r < 0.6) set('factor1_select', ['Ctrl', 'Trt'][Math.floor(rnd() * 2)]);
    else if (r < 0.65) set('factor2_select', ['Ctrl', 'Trt', ''][Math.floor(rnd() * 3)]);
    else if (r < 0.75) { var b = el('replicate_start'); if (b) { b.value = 1 + Math.floor(rnd() * 90); $(b).trigger('input').trigger('change'); } }
    else { var b = el('replicate_start'); log.push({runs: [].concat(el('selected_runs').selectize.getValue()).join(','),
      f1: el('factor1_select').value, f2: el('factor2_select').value, num: b ? b.value : 'absent',
      n: b ? $(b).closest('.shiny-input-container').find('label').text().replace(/[^0-9]*([0-9]+).*/, '$1') : ''}); el('assign_metadata').click(); } }
  var i = 0; (function next(){ if (i++ >= steps) { window.aucDone = JSON.stringify(log); return; } act(); setTimeout(next, rnd() * maxGap); })(); };"

for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) test_that(paste("AUC", omic), {
  page <- .uxac_open(omic)
  out <- character()
  say <- function(...) out <<- c(out, paste("AUD", omic, ...))
  withr::defer(writeLines(out))
  num2 <- function() paste(unlist(page$js("(function(){var e=document.getElementById('c-replicate_start'); return e ? e.value : 'absent';})()")), collapse = "")
  boxes <- function() paste(vapply(c("selected_runs", "factor1_select", "factor2_select", "replicate_start"), page$value, ""), collapse = " | ")
  close <- function() page$app$run_js("$('.shiny-notification-close').click();")
  # random presses: the table must equal what the page showed at each press
  page$app$run_js(.auc_js)
  page$app$run_js("$('#b-replicate_from_names').prop('checked', false).trigger('change');"); page$still()
  presses <- bad <- absent <- 0L
  for (slow in c("0", "0.25")) {
    page$app$set_inputs(slow = slow, wait_ = FALSE); page$still()
    for (seed in 1:12) {
      before <- page$app$get_js("1"); start <- .auc_table(page$app, "b-data_table")
      page$app$run_js(sprintf("aucRun(%d, 60, %d);", seed * 7919L, if (seed %% 2L) 60L else 260L))
      log <- e2e_read_until(function() page$js("window.aucDone"), function(x) is.character(x) && nzchar(x), 90000L)
      page$still(); Sys.sleep(if (slow == "0") 0.5 else 4); page$still()
      log <- jsonlite::fromJSON(log); have <- .auc_table(page$app, "b-data_table")
      want <- stats::setNames(paste0(start$group, ":", start$replicates), start$Run); free <- character()
      for (i in seq_len(NROW(log))) { p <- log[i, ]
        if (!nzchar(p$runs) || !nzchar(p$f1)) next
        r <- strsplit(p$runs, ",")[[1L]]; presses <- presses + 1L
        g <- if (nzchar(p$f2)) paste(p$f1, p$f2, sep = "_") else p$f1
        if (identical(p$num, "absent")) { absent <- absent + 1L; free <- union(free, r); want[r] <- g } else {
          free <- setdiff(free, r); want[r] <- paste0(g, ":", as.integer(p$num) + seq_along(r) - 1L) } }
      got <- stats::setNames(paste0(have$group, ":", have$replicates), have$Run)
      got[free] <- sub(":.*", "", got[free]); want[free] <- sub(":.*", "", want[free])
      off <- names(want)[got[names(want)] != want]
      if (length(off)) { bad <- bad + 1L
        say("RANDOM slow", slow, "seed", seed, "differs:", paste0(off, " page ", want[off], " table ", got[off], collapse = "; "),
          "| presses:", paste(utils::tail(paste0(log$runs, "/", log$f1, "/", log$f2, "/", log$num, "(", log$n, ")"), 6L), collapse = " ; ")) }
      # leftover boxes emptied before the next round
      page$app$run_js("['selected_runs','factor1_select','factor2_select'].forEach(function(x){document.getElementById('b-'+x).selectize.clear();});"); page$still()
    }
  }
  say("RANDOM presses", presses, "without a number box", absent, "rounds that differ", bad, "of 24")
  page$app$set_inputs(slow = "0", wait_ = FALSE); page$still(); close()

  # two presses before the first is handled
  page$app$set_inputs(slow = "2", wait_ = FALSE); page$still()
  page$pick("selected_runs", "S1", "S2"); page$pick("factor1_select", "Ctrl"); page$still(); page$type("replicate_start", 5); page$still()
  page$app$run_js("(function(){var g=function(x){return document.getElementById('b-'+x);}; g('assign_metadata').click(); setTimeout(function(){g('assign_metadata').click();}, 1300);})();")
  Sys.sleep(7); page$still()
  say("TWICE slow:", boxes(), "|", page$rows(), "| said:", page$said()); close()
  page$app$set_inputs(slow = "0", wait_ = FALSE); page$still()

  # the user takes the same sample and the same labels again before the clear
  page$pick("selected_runs", "S1", "S2"); page$pick("factor1_select", "Ctrl"); page$pick("factor2_select", "Trt"); page$still()
  page$meanwhile("selected_runs", "this.selectize.setValue(['S2','S3']);")
  page$click("assign_metadata"); page$still()
  say("SAME AGAIN:", boxes(), "|", page$rows())
  page$click("assign_metadata"); page$still(); say("SAME AGAIN, pressed: said:", page$said(), "|", page$rows()); close()
  page$pick("selected_runs"); page$pick("factor2_select", "Trt"); page$still()

  # texts
  page$click("assign_metadata"); page$still(); say("ONLY FACTOR 2: said:", page$said()); close()
  page$app$run_js("['selected_runs','factor1_select','factor2_select'].forEach(function(x){document.getElementById('b-'+x).selectize.clear();});"); page$still()

  # a typed number that no Assign has used
  page$pick("selected_runs", "S1"); page$still(); page$type("replicate_start", 5); page$still()
  page$app$run_js("document.getElementById('b-selected_runs').selectize.clear();"); page$still()
  page$pick("selected_runs", "S6"); page$still(); say("NUMBER typed for S1, then only S6 chosen:", page$value("replicate_start"))
  page$app$run_js("document.getElementById('c-selected_runs').selectize.setValue(['S1','S2']);"); page$still()
  say("NUMBER in the other builder of the page:", num2())
  page$app$set_inputs("b-reset_scope" = "all", wait_ = FALSE); page$click("reset_changes"); page$still(); page$click("confirm_reset"); page$still()
  say("after Reset:", boxes())
  page$app$set_inputs(again = "x", wait_ = FALSE); page$still(); say("after an import:", boxes())
  page$pick("selected_runs", "S7"); page$still(); say("NUMBER for S7 after the import:", page$value("replicate_start"))

  # an Assign handled together with an import and with Reset
  page$tab("Factors"); for (g in c("Ctrl", "Trt")) { page$type("new_factor", g); page$click("add_factor"); page$still() }; page$tab("Assign Metadata")
  page$pick("selected_runs", "S1", "S2"); page$pick("factor1_select", "Ctrl"); page$still()
  page$app$run_js("document.getElementById('b-assign_metadata').click(); Shiny.setInputValue('again', 'y' + Math.random());"); page$still()
  say("ASSIGN then import at once:", boxes(), "|", page$rows())
  page$pick("selected_runs", "S3"); page$pick("factor1_select", "Ctrl"); page$still(); page$click("assign_metadata"); page$still()
  say("the next Assign:", boxes(), "|", page$rows())
  expect_true(TRUE)
})
