library(testthat)

# PROBE (not for merging): how long the server is busy, how long a window takes to be bound, and when 200 ms of idle
# are first seen after the click that opens it.
probe_record <- "(function(){ if (window.ev) return true; window.ev = []; $(document).on('shiny:busy', function(){ window.ev.push(['busy', performance.now()]); }); $(document).on('shiny:idle', function(){ window.ev.push(['idle', performance.now()]); }); return true; })()"

test_that("probe: digest cycle and the import window", {
  driver <- e2e_new_app_driver("idle-probe", launch_surface = "run_app", timeout = 60000L, load_timeout = 300000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  root <- tempfile("project")
  dir.create(root)
  e2e_wait_for_selector(driver, "tile-lipidomics", timeout = 60000L)
  e2e_select_omics(driver, "lipidomics", timeout = 60000L)
  e2e_complete_project_setup(driver, "idleprobe", root, timeout = 60000L)
  e2e_wait_for_selector(driver, "lipid-tab-import", timeout = 120000L)
  Sys.sleep(10)
  driver$get_js(probe_record)
  driver$get_js("window.ev = []; true")
  Sys.sleep(10)
  ev <- jsonlite::fromJSON(driver$get_js("JSON.stringify(window.ev)"), simplifyVector = FALSE)
  what <- vapply(ev, function(x) x[[1]], "")
  at <- vapply(ev, function(x) x[[2]], 0)
  busy <- at[which(what == "idle")[-1L]] - at[which(what == "busy")][seq_along(which(what == "idle")[-1L])]
  gaps <- diff(at)[what[-length(what)] == "idle"]
  cat("\nIDLEPROBE quiet page, 10 s: busy periods", sum(what == "busy"), "; busy ms", paste(round(busy), collapse = " "),
    "\nIDLEPROBE idle gaps ms", paste(round(gaps), collapse = " "), "\n")
  button <- e2e_input_id("lipidomics", "design", "show_import_modal")
  field <- e2e_input_id("lipidomics", "design", "import_dir")
  for (i in 1:12) {
    result <- driver$get_js(sprintf(paste0("new Promise(function(done){ window.ev = []; var t0 = performance.now();",
      "var out = {modal: null, bound: null};",
      "var timer = setInterval(function(){ var now = performance.now() - t0; var el = document.getElementById('%s');",
      "if (el && out.modal === null) out.modal = now;",
      "if (el && el.classList.contains('shiny-bound-input') && out.bound === null) out.bound = now;",
      "if (now > 3000) { clearInterval(timer); var busy = window.ev.map(function(e){ return [e[0], e[1] - t0]; });",
      "var start = 0, first = null, isBusy = false; busy.forEach(function(e){ if (first !== null) return;",
      "if (e[0] === 'busy') { if (!isBusy && e[1] - start >= 200) first = start + 200; isBusy = true; } else { isBusy = false; start = e[1]; } });",
      "out.idle200 = first === null ? (isBusy ? null : start + 200) : first;",
      "out.events = busy.slice(0, 8).map(function(e){ return e[0] + '@' + Math.round(e[1]); }).join(' ');",
      "done(JSON.stringify(out)); } }, 5);",
      "document.getElementById('%s').click(); })"), field, button), timeout = 20000)
    cat("IDLEPROBE click", i, result, "\n")
    driver$get_js("$('.modal').modal('hide'); true")
    Sys.sleep(2)
  }
  expect_true(TRUE)
})

test_that("probe: proteomics Process pressed before any file", {
  driver <- e2e_new_app_driver("idle-probe-prot", launch_surface = "run_app", timeout = 60000L, load_timeout = 300000L)
  on.exit(e2e_stop_driver(driver), add = TRUE)
  root <- tempfile("project")
  dir.create(root)
  e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
  e2e_select_omics(driver, "proteomics", timeout = 60000L)
  e2e_complete_project_setup(driver, "idleprobep", root, timeout = 60000L)
  e2e_wait_for_selector(driver, "prot-tab-setup", timeout = 120000L)
  Sys.sleep(10)
  id <- e2e_input_id("proteomics", "import", "process_data")
  cat("\nIDLEPROBE prot button disabled:", driver$get_js(sprintf("document.getElementById('%s').disabled", id)), "\n")
  driver$get_js(sprintf("document.getElementById('%s').click(); true", id))
  Sys.sleep(5)
  cat("IDLEPROBE prot notices:", driver$get_js("Array.from(document.querySelectorAll('.shiny-notification')).map(e => e.innerText).join(' / ')"), "\n")
  expect_true(TRUE)
})
