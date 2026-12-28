# Audit only. "Load Filtered Session" after the app's own later steps and after edits by the user.
.auOpen <- function(omic) {
  skip_if_no_e2e_browser()
  if (identical(omic, "transcriptomics")) skipWithoutTrxDeclReference()
  family <- .uxe_family(omic)
  app <- .uxe_window(omic, paste0("AUOPEN-", .uxe_prefix[[omic]]))
  d <- app$driver; trx <- identical(omic, "transcriptomics"); pre <- c(transcriptomics = "trx", lipidomics = "lipid", metabolomics = "metab")[[omic]]
  project <- dirname(dirname(app$source_dir)); results <- file.path(project, "results", omic)
  hash <- function() { f <- list.files(project, recursive = TRUE); stats::setNames(unname(tools::md5sum(file.path(project, f))), f) }
  say <- function(...) cat("\nAUOPEN", omic, ..., "\n")
  idle <- function(s = 6) { Sys.sleep(s); e2e_wait_for_idle(d, timeout = 600000L) }
  load <- function(what, since = NULL) {
    app$tab("de"); app$clear(); Sys.sleep(1)
    d$get_js("window.__a=[]; if(!window.__ao){window.__ao=new MutationObserver(function(){document.querySelectorAll('.modal-body,.shiny-notification').forEach(function(e){var t=e.innerText.trim(); if(t&&window.__a.indexOf(t)<0) window.__a.push(t);});}); window.__ao.observe(document.body,{childList:true,subtree:true,characterData:true});} true")
    e2e_click_testid(d, paste0(pre, "-da-load-session"), timeout = 120000L); idle(8)
    said <- as.character(d$get_js("window.__a.join(' | ')"))
    say("[", what, "] said:", substr(gsub("[[:space:]]+", " ", said), 1L, 700L))
    if (!is.null(since)) { now <- hash(); b <- intersect(names(now), names(since)); say("[", what, "] rewritten since the export:", paste(b[now[b] != since[b]], collapse = " ")) }
    app$cancel(); idle(2)
    grepl("already open", said, fixed = TRUE)
  }
  da <- function() {
    app$tab("de"); from <- Sys.time()
    if (trx) e2e_click_testid(d, "trx-da-run", timeout = 300000L) else e2e_click_da_run(d, omic, timeout = 300000L)
    until <- from + 420
    while (Sys.time() < until && !any(file.mtime(list.files(results, recursive = TRUE, full.names = TRUE)) > from)) Sys.sleep(3)
    idle(15); say("analysis written:", any(file.mtime(list.files(results, recursive = TRUE, full.names = TRUE)) > from))
  }
  export <- function() { app$tab("norm"); from <- Sys.time(); latest <- file.path(app$source_dir, "filtered_session_latest.json")
    e2e_click_testid(d, paste0(pre, "-norm-export-session"), timeout = 300000L); until <- from + 420
    while (Sys.time() < until && !isTRUE(file.mtime(latest) > from)) Sys.sleep(2)
    idle(15); say("exported:", isTRUE(file.mtime(latest) > from)); hash() }
  e2e_with_failure_artifacts(d, paste0("auopen-", omic), {
    family$analyse(app); idle(15); first <- hash()
    open <- c(export = load("just exported", first))
    for (tab in c("design", "norm", "import")) app$tab(tab)
    open["visited"] <- load("other pages visited", first)
    da(); open["analysis"] <- load("first analysis after the export", first)
    second <- export(); open["second"] <- load("exported again with results", second)
    da(); open["again"] <- load("the same analysis run again", second)
    ini <- file.path(app$source_dir, "config.ini"); say("config.ini as the app wrote it:", paste(readLines(ini), collapse = " / "))
    cat("\n[myParameters]\nmy_threshold = 5\n", file = ini, append = TRUE) # a file that holds a number, before the export
    third <- export(); open["third"] <- load("exported a third time", third)
    config <- file.path(app$source_dir, "config.ini"); kept <- readLines(config)
    edit <- function(what, file, change) { b <- readBin(file, "raw", file.size(file)); change(file); r <- load(what); writeBin(b, file); r }
    set <- grep("^[^;\\[][^=]*=[[:space:]]*[0-9.]+[[:space:]]*$", kept)[1L]
    say("numeric line edited:", kept[set])
    edits <- c(
      setting = edit("a setting of config.ini edited", config, function(f) writeLines(replace(kept, set, sub("=.*$", "= 777", kept[set])), f)),
      formula = edit("the formula of config.ini edited", config, function(f) writeLines(sub("^formula_string.*$", "formula_string = ~ 0 + group + batch", kept), f)),
      added = edit("a line added to config.ini", config, function(f) writeLines(c(kept, "my_setting = 3"), f)),
      design = edit("design_matrix.tab edited", file.path(app$source_dir, "design_matrix.tab"), function(f) cat("\n", file = f, append = TRUE)),
      comparisons = edit("contrast_strings.tab edited", file.path(app$source_dir, "contrast_strings.tab"), function(f) cat("x\n", file = f, append = TRUE)))
    open["restored"] <- load("every edit taken back", third)
    say("open:", paste(names(open), open, sep = "=", collapse = " ")); say("edits said open:", paste(names(edits), edits, sep = "=", collapse = " "))
    expect_true(open[["export"]]); expect_true(open[["visited"]]); expect_true(open[["restored"]]); expect_false(any(edits))
  })
}
