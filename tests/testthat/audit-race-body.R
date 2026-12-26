# Audit tooling, never merged: quick picks while the builder's boxes are refreshed, by value. Lines start RACE.
.j <- function(x, unbox = TRUE) jsonlite::toJSON(x, auto_unbox = unbox)
.sq <- function(x) gsub("[[:space:]]+", " ", x)
BOX <- c("contrast_group1", "contrast_group2", "factor1_select", "factor2_select", "factor3_select", "sample_to_rename",
  "selected_runs", "samples_to_transform", "tech_rep_samples", "samples_to_remove", "sample_role_runs")
.id <- function(a, x) paste0(a$pre, x)
.say <- function(a, ...) cat("RACE", a$label, format(Sys.time(), "%H:%M:%S"), ..., "\n")
.js <- function(a, x) a$driver$get_js(x)
.quiet <- function(a, limit = 120, need = 3) { n <- 0; t0 <- Sys.time()
  while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < limit) {
    if (isTRUE(.js(a, "!!document.getElementById('shiny-disconnected-overlay')"))) stop("THE APP SESSION HAS ENDED (disconnected overlay)")
    n <- if (isTRUE(.js(a, "document.documentElement.classList.contains('shiny-busy')"))) 0 else n + 1
    if (n >= need) return(TRUE); Sys.sleep(0.2) }; FALSE }
.click <- function(a, x) { .js(a, sprintf("(function(){var e=document.getElementById(%s); if(e) e.click(); return !!e;})()", .j(.id(a, x)))); Sys.sleep(0.4); .quiet(a) }
.pick <- function(a, x, v, multiple = FALSE) { .js(a, sprintf("(function(){document.getElementById(%s).selectize.setValue(%s); return true;})()", .j(.id(a, x)), .j(v, !multiple))); Sys.sleep(0.2); .quiet(a) }
.text <- function(a, x) .sq(.js(a, sprintf("(function(){var e=document.getElementById(%s); return e ? e.textContent : 'absent';})()", .j(.id(a, x)))))
.type <- function(a, x, v) { e2e_set_input(a$driver, .id(a, x), v, wait = FALSE); Sys.sleep(0.4); .quiet(a) }
.boxes <- function(a) stats::setNames(lapply(BOX, function(x) jsonlite::fromJSON(.js(a, sprintf(
  "(function(){var e=document.getElementById(%s); if(!e||!e.selectize) return '{}'; return JSON.stringify({v:[].concat(e.selectize.getValue()), o:Object.keys(e.selectize.options)});})()", .j(.id(a, x)))))), BOX)
.server <- function(a, x) { v <- tryCatch(a$driver$get_value(input = .id(a, x)), error = function(e) paste("ERR", conditionMessage(e))); v <- unlist(v); if (is.null(v)) "" else as.character(v) }
.c <- function(x) paste(sort(setdiff(as.character(unlist(x)), "")), collapse = ",")
.snap <- function(a, what) { Sys.sleep(1); .quiet(a); b <- .boxes(a)
  s <- lapply(stats::setNames(BOX, BOX), function(x) .server(a, x))
  bad <- BOX[vapply(BOX, function(x) length(b[[x]]) > 0 && !identical(.c(b[[x]]$v), .c(s[[x]])), NA)]
  truth <- if (length(b$sample_role_runs)) .c(b$sample_role_runs$o) else .c(b$selected_runs$o)
  uneven <- setdiff(BOX[6:10][vapply(BOX[6:10], function(x) !identical(.c(b[[x]]$o), truth), NA)], character())
  .say(a, "SNAP", what, "| values:", paste(BOX, vapply(BOX, function(x) .c(b[[x]]$v), ""), sep = "=", collapse = " "))
  .say(a, "SNAP", what, "| box/server differ:", if (length(bad)) paste(bad, vapply(bad, function(x) paste0("[box ", .c(b[[x]]$v), " server ", .c(s[[x]]), "]"), "")) else "none",
    "| sample boxes not as the design:", if (length(uneven)) uneven else "none", "| samples:", truth, "| factors offered:", .c(b$factor1_select$o), "/", .c(b$factor2_select$o), "/", .c(b$factor3_select$o),
    "| groups offered:", .c(b$contrast_group1$o), "/", .c(b$contrast_group2$o), "| factor line:", .text(a, "available_factors_display"), "| comparisons:", .text(a, "defined_contrasts_display"),
    "| formula:", .server(a, "formula_string"), "| said:", .said(a))
  invisible(b) }
.watch <- function(a) a$driver$run_js("window.rSaid=[]; window.rNote=function(){document.querySelectorAll('.shiny-notification').forEach(function(e){var t=e.innerText.replace(/^[^A-Za-z0-9]+/,''); if(t && e.rT!==t){e.rT=t; window.rSaid.push(t);}});}; if(!window.rObs){window.rObs=new MutationObserver(window.rNote); window.rObs.observe(document.body,{childList:true,subtree:true,characterData:true});}")
.said <- function(a) { x <- .sq(.js(a, "(function(){if(window.rNote) window.rNote(); return (window.rSaid||[]).join(' | ');})()")); a$driver$run_js("window.rSaid=[];"); substr(x, 1, 500) }
.dismiss <- function(a) a$driver$run_js("document.querySelectorAll('.shiny-notification-close').forEach(function(e){e.click();}); window.rSaid=[];")
.assign <- function(a, runs, group) { .pick(a, "selected_runs", runs, TRUE); e2e_wait_for_input_id(a$driver, .id(a, "replicate_start"), timeout = 60000L); .quiet(a); .pick(a, "factor1_select", group); .click(a, "assign_metadata"); Sys.sleep(0.5); .quiet(a) }
.addgroup <- function(a, g) { .type(a, "new_factor", g); .click(a, "add_factor"); Sys.sleep(0.3); .quiet(a) }
.clear_contrasts <- function(a) { for (i in 1:12) { gone <- !isTRUE(.js(a, sprintf("(function(){var b=document.querySelector('#'+CSS.escape(%s)+' button'); if(b) b.click(); return !!b;})()", .j(.id(a, "defined_contrasts_display")))))
    if (gone) return(TRUE); Sys.sleep(0.4); .quiet(a) }; FALSE }
# One repetition: Assign moves one sample, and the user picks Group 1 and Group 2 at chosen moments, then presses Add Contrast.
.rep <- function(a, moved, to, g1, g2, t1, t2, t3, forced) {
  .pick(a, "selected_runs", moved, TRUE); .pick(a, "factor1_select", to); .dismiss(a)
  a$driver$run_js(sprintf("(function(){var P=%s,f=%s,q=function(x){return document.getElementById(P+x);},s=function(x,v){q(x).selectize.setValue(v);};
    if(f){ $(q('contrast_group1')).one('shiny:updateinput',function(){this.selectize.setValue(%s);}); $(q('contrast_group2')).one('shiny:updateinput',function(){this.selectize.setValue(%s);}); }
    q('assign_metadata').click(); if(!f){ setTimeout(function(){s('contrast_group1',%s);},%d); setTimeout(function(){s('contrast_group2',%s);},%d); setTimeout(function(){q('add_contrast').click();},%d); } })();",
    .j(a$pre), if (forced) "true" else "false", .j(g1), .j(g2), .j(g1), t1, .j(g2), t2, t3))
  Sys.sleep(max(1, t3 / 1000 + 0.3)); .quiet(a, need = 4)
  if (forced) { .click(a, "add_contrast"); Sys.sleep(0.3); .quiet(a) }
}
.race <- function(a, moved, pair, third, n, nf, what) {
  home <- pair[[1L]]; at_third <- FALSE; tab <- NULL
  for (i in seq_len(n + nf)) {
    forced <- i > n; g <- if (runif(1) < 0.5) pair else rev(pair)
    .clear_contrasts(a)
    prior <- if (runif(1) < 0.5) c("", "") else rev(g)
    .pick(a, "contrast_group1", prior[[1L]]); .pick(a, "contrast_group2", prior[[2L]])
    t1 <- as.integer(runif(1, 0, 900)); t2 <- t1 + as.integer(runif(1, 20, 300)); t3 <- t2 + as.integer(runif(1, 20, 300))
    .rep(a, moved, if (at_third) home else third, g[[1L]], g[[2L]], t1, t2, t3, forced); at_third <- !at_third
    b <- .boxes(a); box <- c(paste(b$contrast_group1$v, collapse = ""), paste(b$contrast_group2$v, collapse = ""))
    srv <- c(.server(a, "contrast_group1"), .server(a, "contrast_group2")); listed <- .text(a, "defined_contrasts_display"); said <- .said(a)
    good <- grepl(paste0("group", g[[1L]], "-group", g[[2L]]), listed, fixed = TRUE)
    wrong <- !good && grepl("=group", listed)
    row <- data.frame(i, forced, good, wrong, boxkept = identical(box, g), agree = identical(box, srv), noticed = grepl("No comparison was added", said),
      moved_ok = identical(.c(b$contrast_group1$o), .c(c(pair, if (at_third) third))))
    tab <- rbind(tab, row)
    if (!good || !row$boxkept || !row$agree || !row$moved_ok) .say(a, "REP", what, i, if (forced) "forced" else paste0("t=", t1, "/", t2, "/", t3), "| prior", paste(prior, collapse = "-"), "| picked", paste(g, collapse = "-"),
      "| box", paste(box, collapse = "-"), "| server", paste(srv, collapse = "-"), "| listed:", listed, "| offered:", .c(b$contrast_group1$o), "| said:", said)
  }
  for (f in c(FALSE, TRUE)) { t <- tab[tab$forced == f, ]; .say(a, "RACE RESULT", what, if (f) "forced" else "timed", "| n", nrow(t), "| listed as picked", sum(t$good), "| other comparison listed", sum(t$wrong),
    "| nothing listed, no notice", sum(!t$good & !t$wrong & !t$noticed), "| nothing listed, with notice", sum(!t$good & !t$wrong & t$noticed), "| box kept", sum(t$boxkept), "| box=server", sum(t$agree), "| choices right", sum(t$moved_ok)) }
  if (at_third) .assign(a, moved, home)
}
# The sample-type box: two samples picked after an Assign, then Set sample type.
.roles <- function(a, moved, pair, third, runs, n) { at_third <- FALSE; full <- part <- none <- quiet_part <- 0L
  for (i in seq_len(n)) { two <- sample(setdiff(runs, moved), 2L); .pick(a, "sample_role_runs", character(), TRUE); .pick(a, "sample_role_type", "qc")
    .pick(a, "selected_runs", moved, TRUE); .pick(a, "factor1_select", if (at_third) pair[[1L]] else third); .dismiss(a)
    t1 <- as.integer(runif(1, 0, 900)); t2 <- t1 + as.integer(runif(1, 50, 250)); t3 <- t2 + as.integer(runif(1, 50, 300))
    a$driver$run_js(sprintf("(function(){var P=%s,q=function(x){return document.getElementById(P+x);}; q('assign_metadata').click(); setTimeout(function(){q('sample_role_runs').selectize.addItem(%s);},%d); setTimeout(function(){q('sample_role_runs').selectize.addItem(%s);},%d); setTimeout(function(){window.rAt=[].concat(q('sample_role_runs').selectize.getValue()).join(','); q('set_sample_role').click();},%d);})();",
      .j(a$pre), .j(two[[1L]]), t1, .j(two[[2L]]), t2, t3)); at_third <- !at_third
    Sys.sleep(t3 / 1000 + 0.5); .quiet(a, need = 4); s <- .text(a, "sample_role_summary"); got <- vapply(two, function(x) grepl(x, s, fixed = TRUE), NA); at <- .js(a, "window.rAt")
    k <- sum(got); if (k == 2) full <- full + 1L else if (k == 1) part <- part + 1L else none <- none + 1L
    if (k < 2) .say(a, "ROLE", i, "t=", paste(t1, t2, t3, sep = "/"), "| picked", .c(two), "| box at the press", at, "| box after", .c(.boxes(a)$sample_role_runs$v), "| summary:", s, "| said:", .said(a))
    .pick(a, "sample_role_runs", two, TRUE); .pick(a, "sample_role_type", "sample"); .click(a, "set_sample_role"); .quiet(a) }
  .say(a, "ROLE RESULT | n", n, "| both set", full, "| one set", part, "| none set", none); if (at_third) .assign(a, moved, pair[[1L]]) }
.file <- function(a, f = "contrast_strings.tab") { p <- file.path(a$source_dir, f); if (file.exists(p)) paste(readLines(p, warn = FALSE), collapse = " ; ") else "no file" }
.save <- function(a, what) { .dismiss(a); .click(a, "save_results"); Sys.sleep(2); .click(a, "sample_roles_keep"); for (i in 1:30) { Sys.sleep(1); .quiet(a) ; if (i > 5) break }
  .say(a, "SAVE", what, "| listed:", .text(a, "defined_contrasts_display"), "| file:", .file(a), "| said:", .said(a), "| modal:", substr(.sq(.js(a, "Array.from(document.querySelectorAll('.modal-body')).map(function(e){return e.innerText;}).join(' ')")), 1, 300)) }
.fill <- function(a, pair, r) { .pick(a, "contrast_group1", pair[[1L]]); .pick(a, "contrast_group2", pair[[2L]]); .pick(a, "sample_to_rename", r[[1L]]); .pick(a, "selected_runs", r[1:2], TRUE)
  .pick(a, "samples_to_transform", r[2:3], TRUE); .pick(a, "tech_rep_samples", r[2:3], TRUE); .pick(a, "samples_to_remove", r[[3L]], TRUE); .pick(a, "factor2_select", pair[[2L]]); .dismiss(a) }
.reset <- function(a, scope) { a$driver$run_js(sprintf("(function(){var e=document.getElementById(%s); if(e.selectize) e.selectize.setValue(%s); else {e.value=%s; $(e).trigger('change');}})()", .j(.id(a, "reset_scope")), .j(scope), .j(scope))); Sys.sleep(0.4); .quiet(a)
  .click(a, "reset_changes"); Sys.sleep(1); .click(a, "confirm_reset"); Sys.sleep(1); .quiet(a) }
.try <- function(a, what, expr) tryCatch(expr, error = function(e) .say(a, "HARNESS ERROR", what, substr(.sq(conditionMessage(e)), 1, 400)))
.set_up <- function(a, given, groups) { .type(a, "main_tabs", "Assign Metadata"); for (g in c(groups, "XX")) .addgroup(a, g); avail <- .boxes(a)$selected_runs$o
  for (g in groups) .assign(a, e2e_match_available_values(given$sample[given$group == g], avail), g); avail }
.main <- function(a, given, groups, n = 40L, nf = 6L, applet = FALSE) {
  .watch(a); Sys.sleep(1); set.seed(2612); avail <- .set_up(a, given, groups); runs1 <- e2e_match_available_values(given$sample[given$group == groups[[1L]]], avail); moved <- runs1[[1L]]
  .snap(a, "design made"); .click(a, "add_contrast"); .say(a, "ADD, nothing chosen | said:", .said(a), "| listed:", .text(a, "defined_contrasts_display"))
  .race(a, moved, groups, "XX", n, nf, "builder"); .snap(a, "after the race")
  .clear_contrasts(a); .pick(a, "contrast_group1", groups[[2L]]); .pick(a, "contrast_group2", groups[[1L]]); .click(a, "add_contrast"); .dismiss(a); .click(a, "add_contrast"); .say(a, "ADD twice | said:", .said(a), "| listed:", .text(a, "defined_contrasts_display"))
  .pick(a, "contrast_group2", groups[[2L]]); .dismiss(a); .click(a, "add_contrast"); .say(a, "ADD same group | said:", .said(a), "| listed:", .text(a, "defined_contrasts_display"))
  .try(a, "roles", .roles(a, moved, groups, "XX", avail, if (applet) 15L else 10L))
  if (applet) { .say(a, "BEFORE SAVE | listed:", .text(a, "defined_contrasts_display")); return(invisible(NULL)) }
  .save(a, "one comparison")
  r <- setdiff(avail, moved)
  .try(a, "rename", { .fill(a, rev(groups), r); .type(a, "new_sample_name", "zz_renamed"); .click(a, "rename_sample"); .snap(a, "sample renamed (it was picked in three boxes)") })
  .try(a, "remove", { now <- .boxes(a)$selected_runs$o; .fill(a, rev(groups), now); .click(a, "remove_samples"); .snap(a, "sample removed (picked in four boxes)") })
  for (scope in c("removed_samples", "last_save", "factors", "contrasts", "formula", "all")) .try(a, scope, {
    now <- .boxes(a)$selected_runs$o; .addgroup(a, "YY"); .assign(a, now[[1L]], "YY"); .fill(a, c("YY", groups[[2L]]), now); .reset(a, scope); .snap(a, paste("reset", scope)) })
  .try(a, "import design", { .set_up(a, given, groups); now <- .boxes(a)$selected_runs$o; .addgroup(a, "YY"); .assign(a, now[[1L]], "YY"); .fill(a, c("YY", groups[[2L]]), now)
    d <- a$driver; e2e_click_input_id(d, e2e_input_id(a$omic, "design", "show_import_modal"), timeout = 120000L); di <- e2e_input_id(a$omic, "design", if (a$omic == "proteomics") "import_dir_text" else "import_dir")
    e2e_wait_for_input_id(d, di, timeout = 60000L); e2e_set_input_and_idle(d, di, a$source_dir, timeout = 60000L); e2e_click_input_id(d, e2e_input_id(a$omic, "design", "confirm_import"), timeout = 120000L); Sys.sleep(8); .quiet(a)
    .snap(a, "design imported (Group 1 was a group of the unsaved design)"); a$design(); .race(a, moved, groups, "XX", 15L, 3L, "after the design import") })
  .try(a, "odd names", { .addgroup(a, "D&E <1>"); f <- .boxes(a)$factor1_select$o; .say(a, "ODD NAME factors:", .c(f)); odd <- setdiff(f, c(groups, "XX", "YY", "")); if (length(odd)) { .assign(a, runs1[[2L]], odd[[1L]]); .pick(a, "contrast_group1", odd[[1L]]); .pick(a, "contrast_group2", groups[[2L]]); .addgroup(a, "WW"); .assign(a, moved, "WW"); .snap(a, "odd group name kept") ; .click(a, "add_contrast"); .assign(a, runs1[1:2], groups[[1L]]); .snap(a, "picked group gone again; its comparison is listed"); .save(a, "comparison of a group that is gone"); .clear_contrasts(a) } })
  .try(a, "data again", { now <- .boxes(a)$selected_runs$o; .fill(a, groups, now); a$import(); a$design(); .snap(a, "data imported a second time"); if (!all(groups %in% .boxes(a)$contrast_group1$o)) .set_up(a, given, groups); .race(a, moved, groups, "XX", 15L, 3L, "after the second import")
    .clear_contrasts(a); .pick(a, "contrast_group1", groups[[2L]]); .pick(a, "contrast_group2", groups[[1L]]); .click(a, "add_contrast"); .save(a, "after the second import") })
  .say(a, "COMPLETE")
  .try(a, "reset names", { .click(a, "add_contrast"); .clear_contrasts(a); .say(a, "RESET NAMES, nothing renamed since the import"); .reset(a, "sample_names"); .snap(a, "after Sample names only") })
}
.start <- function(lane_id, omic, root, reuse = FALSE, envir = parent.frame()) {
  driver <- e2e_new_app_driver(case_id = paste0("RACE", if (reuse) "B", "-", lane_id), launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L); withr::defer(e2e_stop_driver(driver), envir = envir)
  e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L); e2e_select_omics(driver, omic, timeout = 60000L); e2e_complete_project_setup(driver, "race", root, timeout = 60000L)
  if (reuse) { Sys.sleep(2); e2e_click_testid(driver, "btn-reuse-project", timeout = 60000L) }; Sys.sleep(3); driver }
.lane <- function(lane_id, omic, restore = FALSE) { skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[[lane_id]]; root <- file.path(tempdir(), paste0("race-", lane_id, "-", Sys.getpid())); dir.create(root)
  prot <- omic == "proteomics"; driver <- .start(lane_id, omic, root); given <- e2e_read_lane_design(lane)
  if (omic == "transcriptomics") given <- given[, c("sample", "group")]
  a <- list(driver = driver, omic = omic, label = lane_id, pre = e2e_input_id(omic, "design", "builder-"), source_dir = file.path(e2e_project_base_dir(root, "race"), "scripts", omic))
  a$design <- function() { e2e_switch_workflow_tab(a$driver, omic, if (prot) "design_matrix" else "design", timeout = 120000L); Sys.sleep(1); .quiet(a) }
  a$import <- function() { if (prot) guiEntryInstallUniprotCache(e2e_proteomics_project_paths(root, "race")); e2e_switch_workflow_tab(a$driver, omic, if (prot) "setup_import" else "import", timeout = 120000L)
    if (omic == "transcriptomics") { e2e_wait_for_selector(a$driver, "trx-tab-import", timeout = 120000L); e2e_upload_file(a$driver, e2e_input_id(omic, "import", "assay1_file_std"), e2e_lane_seed_path(lane)); e2e_wait_for_idle(a$driver, timeout = 120000L); e2e_click_testid(a$driver, "trx-import-process", timeout = 120000L) }
    else { if (prot) e2e_wait_for_selector(a$driver, "prot-import-process", timeout = 180000L); .quiet(a); e2e_upload_lane_inputs(a$driver, lane); e2e_click_process_import(a$driver, omic) }
    e2e_answer_start_again(a$driver, timeout = 180000L); e2e_wait_for_step_status(a$driver, omic, "setup_import", "complete", timeout = 240000L); Sys.sleep(2) }
  a$import(); a$design(); groups <- unique(given$group)[1:2]
  if (identical(restore, "names")) { .watch(a); .set_up(a, given, groups); .snap(a, 'design made, nothing renamed'); .try(a, 'reset names', { .reset(a, 'sample_names'); .snap(a, 'after Sample names only') }); logs <- as.data.frame(driver$get_logs()); .say(a, 'LOG', .sq(paste(utils::tail(grep('rror|setNames|attribute|resetOmics', logs$message, value = TRUE), 12L), collapse = ' // '))); return(invisible()) }
  if (!restore) { .main(a, given, groups); expect_true(TRUE); return(invisible()) }
  .watch(a); .set_up(a, given, groups); .pick(a, "contrast_group1", groups[[2L]]); .pick(a, "contrast_group2", groups[[1L]]); .click(a, "add_contrast"); .save(a, "before the session export")
  if (prot) { e2e_run_prot_dia_qc(driver, timeout = 300000L); e2e_run_prot_normalization_export(driver, timeout = 300000L) } else { e2e_run_lipid_qc_finalize(driver, timeout = 240000L); e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 240000L); e2e_run_lipid_normalization_export(driver, timeout = 240000L) }
  for (i in 1:150) { if (any(file.exists(file.path(a$source_dir, c("filtered_session_latest.json", "filtered_session_data_latest.rds"))))) break; Sys.sleep(2) }; Sys.sleep(5)
  load <- function(a) { e2e_switch_workflow_tab(a$driver, omic, if (prot) "differential_expression" else "de", timeout = 120000L); .watch(a); e2e_click_da_load_session(a$driver, omic, timeout = 120000L); all <- ""
    for (i in 1:90) { .js(a, "document.querySelectorAll('[id$=confirm_load_session], [id$=confirm_replace_session]').forEach(function(b){b.click();}); true"); all <- paste(all, .said(a)); if (grepl("loaded|Error", all)) break; Sys.sleep(2) }; .say(a, "LOAD said:", substr(all, 1, 400)); Sys.sleep(3); .quiet(a); a$design() }
  .try(a, "load in the same session", { a$design(); now <- .boxes(a)$selected_runs$o; .addgroup(a, "YY"); .assign(a, now[[1L]], "YY"); .fill(a, c("YY", groups[[2L]]), now); .snap(a, "unsaved group picked, before the session is loaded"); load(a); .snap(a, "session loaded over unsaved picks") })
  e2e_stop_driver(driver); a$driver <- .start(lane_id, omic, root, TRUE)
  .try(a, "load in a new session", { load(a); .snap(a, "session loaded in a new app"); set.seed(7); moved <- e2e_match_available_values(given$sample[given$group == groups[[1L]]], .boxes(a)$selected_runs$o)[[1L]]; .addgroup(a, "XX"); .race(a, moved, groups, "XX", 40L, 6L, "restored session"); .snap(a, "after the race in the restored session") })
  .say(a, "COMPLETE"); expect_true(TRUE) }
.applet <- function() { skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[["prot_dia"]]; given <- e2e_read_lane_design(lane); app <- file.path(tempdir(), "race-applet"); src <- file.path(app, "src"); dir.create(src, recursive = TRUE)
  repo <- normalizePath(test_path("..", ".."), mustWork = FALSE); ini <- system.file("config", "config.ini", package = "MultiScholaR"); installed <- nzchar(system.file("Meta", package = "MultiScholaR"))
  writeLines(c(if (installed) "library(MultiScholaR)" else sprintf("pkgload::load_all(%s, quiet = TRUE)", .j(repo)), "options(shiny.testmode = TRUE)", "ns <- asNamespace('MultiScholaR')", sprintf("data_tbl <- vroom::vroom(%s, show_col_types = FALSE)", .j(e2e_lane_seed_path(lane))),
    sprintf("config_list <- MultiScholaR::readConfigFile(file = %s)", .j(ini)), "inputs <- ns$readDesignAppletInputs(environment())", "store <- tempfile('store-'); dir.create(store)",
    sprintf("shiny::shinyApp(ui = MultiScholaR::mod_prot_design_builder_ui('designBuilder'), server = ns$designAppletServer(inputs, %s, %s, store, new.env(parent = emptyenv())))", .j(src), .j(file.path(src, "design_matrix_results.rds")))), file.path(app, "app.R"))
  driver <- tryCatch(shinytest2::AppDriver$new(app, name = "race-applet", timeout = 90000L, load_timeout = 240000L, width = 1440L, height = 1100L, options = list(shiny.testmode = TRUE)), error = function(e) { cat("RACE applet start:", conditionMessage(e), "\n"); stop(e) })
  withr::defer(try(driver$stop())); a <- list(driver = driver, omic = "proteomics", label = "applet", pre = "designBuilder-", source_dir = src); Sys.sleep(8); .quiet(a)
  .main(a, given, unique(given$group), applet = TRUE)
  a$driver$run_js("document.getElementById('designBuilder-save_results').click();"); Sys.sleep(4); try(a$driver$run_js("var k=document.getElementById('designBuilder-sample_roles_keep'); if(k) k.click();")); Sys.sleep(25)
  .say(a, "APPLET FILES", paste(list.files(src), collapse = " "), "| comparisons:", .file(a), "| design:", .file(a, "design_matrix.tab")); .say(a, "COMPLETE"); expect_true(TRUE) }
