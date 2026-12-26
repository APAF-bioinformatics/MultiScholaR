library(testthat)
# Audit tooling, never merged: the formula box when a rename or a reset fails, in the applet; faults switched by a file.
source(testthat::test_path("audit-reset-body.R"), local = TRUE)
flag <- tempfile("fault-")
FAULT <- c(sprintf("flag <- %s", .j(flag)),
  "real_c <- get('omicsDesignComposeRenames', ns); utils::assignInNamespace('omicsDesignComposeRenames', function(...) { if (file.exists(flag)) { Sys.sleep(5); stop('boom') }; real_c(...) }, ns = 'MultiScholaR')",
  "real_t <- get('protDesignResetToast', ns); utils::assignInNamespace('protDesignResetToast', function(...) { if (file.exists(flag)) { Sys.sleep(5); stop('boom') }; real_t(...) }, ns = 'MultiScholaR')")
.applet <- function() { skip_if_no_e2e_browser(); lane <- read_e2e_manifest()[["prot_dia"]]; given <- e2e_read_lane_design(lane); app <- file.path(tempdir(), "race-applet"); src <- file.path(app, "src"); dir.create(src, recursive = TRUE)
  repo <- normalizePath(test_path("..", ".."), mustWork = FALSE); ini <- system.file("config", "config.ini", package = "MultiScholaR"); installed <- nzchar(system.file("Meta", package = "MultiScholaR"))
  writeLines(c(if (installed) "library(MultiScholaR)" else sprintf("pkgload::load_all(%s, quiet = TRUE)", .j(repo)), "options(shiny.testmode = TRUE)", "ns <- asNamespace('MultiScholaR')", FAULT, sprintf("data_tbl <- vroom::vroom(%s, show_col_types = FALSE)", .j(e2e_lane_seed_path(lane))),
    sprintf("config_list <- MultiScholaR::readConfigFile(file = %s)", .j(ini)), "inputs <- ns$readDesignAppletInputs(environment())", "store <- tempfile('store-'); dir.create(store)",
    sprintf("shiny::shinyApp(ui = MultiScholaR::mod_prot_design_builder_ui('designBuilder'), server = ns$designAppletServer(inputs, %s, %s, store, new.env(parent = emptyenv())))", .j(src), .j(file.path(src, "design_matrix_results.rds")))), file.path(app, "app.R"))
  driver <- tryCatch(shinytest2::AppDriver$new(app, name = "race-applet", timeout = 90000L, load_timeout = 240000L, width = 1440L, height = 1100L, options = list(shiny.testmode = TRUE)), error = function(e) { cat("RACE applet start:", conditionMessage(e), "\n"); stop(e) })
  withr::defer(try(driver$stop())); a <- list(driver = driver, omic = "proteomics", label = "applet", pre = "designBuilder-", source_dir = src); Sys.sleep(8); .quiet(a)
  .main(a, given, unique(given$group), applet = TRUE) }

.box <- function(a) .js(a, sprintf("document.getElementById(%s).value", .j(.id(a, "formula_string"))))
.typebox <- function(a, v) a$driver$run_js(sprintf("var e=document.getElementById(%s); e.focus(); e.value=%s; $(e).trigger('input'); $(e).trigger('change');", .j(.id(a, "formula_string")), .j(v)))
.press <- function(a, x) a$driver$run_js(sprintf("document.getElementById(%s).click();", .j(.id(a, x))))
A <- "~ 0 + group + replicates"; B <- "~ 0 + group + batch"
.main <- function(a, given, groups, applet) { .watch(a); .set_up(a, given, groups); r <- sort(setdiff(.boxes(a)$selected_runs$o, "")); names_now <- function() sort(setdiff(.boxes(a)$selected_runs$o, ""))
  out <- function(what) { Sys.sleep(8); .quiet(a); .p(a, "FBOX", what, "| box:", .box(a), "| server:", .server(a, "formula_string"), "| names as before:", identical(names_now(), r), "| alive:", !.dead(a), "| said:", .said(a)); .dismiss(a) }
  prep <- function(v) { .typebox(a, v); Sys.sleep(0.6); .quiet(a) }
  ren <- function() { .pick(a, "sample_to_rename", r[[1L]]); .type(a, "new_sample_name", "fb_new") }
  for (i in 1:2) {
    ren(); prep(A); file.create(flag); .press(a, "rename_sample"); out("failed rename, nothing typed meanwhile (want A)"); unlink(flag)
    ren(); prep(A); file.create(flag); .press(a, "rename_sample"); Sys.sleep(1.5); .typebox(a, B); .p(a, "FBOX typed B while busy:", .js(a, "document.documentElement.classList.contains('shiny-busy')")); out("failed rename, B typed meanwhile (want B)"); unlink(flag)
    ren(); prep(A); .press(a, "rename_sample"); Sys.sleep(3); .quiet(a); .p(a, "FBOX good rename | box:", .box(a), "| names:", names_now()); .go_reset(a, "sample_names")
    for (sc in c("contrasts", "all", "formula")) { prep(A); .dismiss(a); a$driver$run_js(sprintf("var e=document.getElementById(%s); if(e.selectize) e.selectize.setValue(%s); else {e.value=%s; $(e).trigger('change');}", .j(.id(a, "reset_scope")), .j(sc), .j(sc))); Sys.sleep(0.6); .quiet(a); .press(a, "reset_changes"); Sys.sleep(1.5); .quiet(a); file.create(flag); .press(a, "confirm_reset"); out(paste("failed reset", sc, "(want A)")); unlink(flag) }
    for (sc in c("contrasts", "factors", "all")) { prep(A); .dismiss(a); a$driver$run_js(sprintf("var e=document.getElementById(%s); if(e.selectize) e.selectize.setValue(%s); else {e.value=%s; $(e).trigger('change');}", .j(.id(a, "reset_scope")), .j(sc), .j(sc))); Sys.sleep(0.6); .quiet(a); .press(a, "reset_changes"); Sys.sleep(1.5); .quiet(a); file.create(flag); .press(a, "confirm_reset"); Sys.sleep(1.5); .typebox(a, B); .p(a, "FBOX typed B while busy:", .js(a, "document.documentElement.classList.contains('shiny-busy')")); out(paste("failed reset", sc, "B typed meanwhile", if (sc == "all") "(accepted: A)" else "(want B)")); unlink(flag) }
    prep(A); .go_reset(a, "formula"); .p(a, "FBOX good reset of the formula (want ~ 0 + group) | box:", .box(a), "| server:", .server(a, "formula_string")); .go_reset(a, "all"); .set_up(a, given, groups) }
  .p(a, "FBOX COMPLETE") }
test_that("FBOX applet", { .applet(); expect_true(TRUE) })
