# UX audit, round two, lane "shell": keyboard use the audit of the first head found wanting (the folder window, a held
# key, the focus after Continue and after a message is closed, the Integration tile of an open project).

# The app as users have it: not in test mode, so that the folder window exists.
uxf5Driver <- function(name, envir = parent.frame()) {
  spec <- environment(e2e_new_app_driver)
  original <- get("e2e_launch_spec", envir = spec)
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  assign("e2e_launch_spec", envir = spec, function(launch_surface = "run_app") {
    launch <- function() {
      setwd(app_root)
      options(multischolar.test_mode = FALSE)
      Sys.setenv(MULTISCHOLAR_TEST_MODE = "false")
      pkgload::load_all(export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)
      run_app()
    }
    environment(launch) <- list2env(list(app_root = root), parent = globalenv())
    launch
  })
  on.exit(assign("e2e_launch_spec", original, envir = spec))
  driver <- e2e_new_app_driver(name, launch_surface = "run_app", timeout = 90000L, load_timeout = 240000L, width = 1366L,
    height = 800L)
  withr::defer(driver$stop(), envir = envir)
  driver$wait_for_js("!!document.getElementById('msr-announce')", timeout = 90000L)
  Sys.sleep(2)
  driver
}

uxf5Key <- function(driver, key, code, vk, text = NULL, repeats = 0L) {
  input <- driver$get_chromote_session()$Input
  down <- list(type = if (is.null(text)) "rawKeyDown" else "keyDown", key = key, code = code, windowsVirtualKeyCode = vk)
  if (!is.null(text)) down$text <- text
  do.call(input$dispatchKeyEvent, down)
  for (i in seq_len(repeats)) do.call(input$dispatchKeyEvent, c(down, list(autoRepeat = TRUE)))
  input$dispatchKeyEvent(type = "keyUp", key = key, code = code, windowsVirtualKeyCode = vk)
  Sys.sleep(0.4)
}
uxf5Enter <- function(driver, repeats = 0L) uxf5Key(driver, "Enter", "Enter", 13L, "\r", repeats)
uxf5Active <- "(function() { var e = document.activeElement; return e ? e.tagName + '#' + e.id : 'none'; })()"

test_that("G5-02: a held key presses a tile once", {
  skip_if_no_e2e_browser()
  driver <- uxf5Driver("uxf5-held")
  driver$run_js("document.getElementById('proteomics_box').focus();")
  uxf5Enter(driver, repeats = 5L)
  expect_true(driver$get_js("document.getElementById('proteomics_box').classList.contains('selected')"))
  uxf5Key(driver, " ", "Space", 32L, " ", repeats = 4L)
  expect_false(driver$get_js("document.getElementById('proteomics_box').classList.contains('selected')"))
})

test_that("G5-09: the folder window takes the focus, Escape closes it alone, and the focus stays in the page after", {
  skip_if_no_e2e_browser()
  driver <- uxf5Driver("uxf5-window")
  root <- withr::local_tempdir()
  driver$run_js("document.getElementById('lipidomics_box').click();")
  Sys.sleep(1)
  driver$run_js("document.getElementById('start_analysis').focus();")
  uxf5Enter(driver)
  driver$wait_for_js("!!document.getElementById('browse_dir')", timeout = 30000L)
  Sys.sleep(1.5)
  driver$run_js("document.getElementById('browse_dir').focus();")
  uxf5Enter(driver)
  driver$wait_for_js("!!document.querySelector('.sF-modalContainer.in')", timeout = 30000L)
  Sys.sleep(2)
  expect_true(driver$get_js("!!document.activeElement.closest('.sF-modalContainer')"))
  for (i in seq_len(15L)) uxf5Key(driver, "Tab", "Tab", 9L)
  expect_true(driver$get_js("!!document.activeElement.closest('.sF-modalContainer')"))
  uxf5Key(driver, "Escape", "Escape", 27L)
  Sys.sleep(1.5)
  expect_false(driver$get_js("!!document.querySelector('.sF-modalContainer')"))
  expect_true(driver$get_js("!!document.getElementById('experiment_label')"))
  expect_identical(driver$get_js(uxf5Active), "BUTTON#browse_dir")

  # Continue by keyboard: the focus is on the page that opens, not lost.
  driver$run_js(sprintf(paste0("[['experiment_label', 'keys'], ['project_dir', %s]].forEach(function(p) { var e = ",
    "document.getElementById(p[0]); e.value = p[1]; e.dispatchEvent(new Event('input', {bubbles: true})); ",
    "e.dispatchEvent(new Event('change', {bubbles: true})); });"), jsonlite::toJSON(root, auto_unbox = TRUE)))
  Sys.sleep(1.5)
  driver$run_js("document.getElementById('confirm_setup').focus();")
  uxf5Enter(driver)
  driver$wait_for_js("!!document.querySelector('#shiny-tab-lipidomics_tab h2')", timeout = 120000L)
  Sys.sleep(6)
  expect_identical(driver$get_js("(function() { var e = document.activeElement; return e.tagName + ' ' + (e.closest('.tab-pane[id^=shiny-tab-]') || {}).id; })()"),
    "H2 shiny-tab-lipidomics_tab")

  # A message closed by keyboard: the focus stays in the page.
  driver$run_js("document.querySelector('.sidebar-menu a[data-value=\"home\"]').click();")
  Sys.sleep(1)
  driver$run_js("Shiny.notifications.show({html: 'A test message', duration: null, id: 'uxf5'});")
  Sys.sleep(1)
  driver$run_js("document.querySelectorAll('.shiny-notification:not(#shiny-notification-uxf5)').forEach(function(n) { n.remove(); });")
  driver$run_js("document.querySelector('#shiny-notification-uxf5 .shiny-notification-close').focus();")
  uxf5Enter(driver)
  Sys.sleep(2)
  expect_false(driver$get_js("document.activeElement === document.body"))
})

test_that("G1-41: the Integration tile of an open project does not say that a click leaves it out", {
  skip_if_no_e2e_browser()
  driver <- uxf5Driver("uxf5-tile")
  root <- withr::local_tempdir()
  driver$run_js("document.getElementById('lipidomics_box').click(); document.getElementById('metabolomics_box').click();")
  Sys.sleep(3)
  note <- "document.querySelector('.integration-auto-note').innerText"
  expect_match(driver$get_js(note), "leave it out", fixed = TRUE)
  e2e_complete_project_setup(driver, "tile", root, timeout = 60000L)
  driver$wait_for_js("!!document.querySelector('#shiny-tab-lipidomics_tab h2')", timeout = 120000L)
  Sys.sleep(6)
  driver$run_js("document.querySelector('.sidebar-menu a[data-value=\"home\"]').click();")
  Sys.sleep(2)
  expect_match(driver$get_js(note), "Added because you chose two or more omics", fixed = TRUE)
  expect_false(grepl("leave it out", driver$get_js(note), fixed = TRUE))
})
