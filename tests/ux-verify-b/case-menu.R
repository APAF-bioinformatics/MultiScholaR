# shell-01: what each entry of the left menu shows with several omics, as shipped and with two trial repairs.
pages_js <- r"---(
(function(){
  function vis(e){return !!e&&e.checkVisibility();}
  function top(e){return Math.round(e.getBoundingClientRect().top+window.scrollY);}
  var tabs={proteomics:'proteomics_workflow-workflow_tabs',metabolomics:'metabolomics_workflow-metabolomics_tabs',lipidomics:'lipidomics_workflow-lipidomics_tabs',
    transcriptomics:'transcriptomics_workflow-transcriptomics_tabs',integration:'integration_workflow-integration_tabs'};
  var shown={};
  Object.keys(tabs).forEach(function(k){var e=document.getElementById(tabs[k]);shown[k]=e?(vis(e)?('visible at y '+top(e)):'hidden'):'absent';});
  var home=document.getElementById('shiny-tab-home');
  return JSON.stringify({home:vis(home)&&home.offsetHeight>0?'visible':'hidden',omics:shown,
    panes:Array.from(document.querySelectorAll('.tab-pane[id^="shiny-tab-"]')).map(function(e){return e.id+(e.classList.contains('active')?' active':'')+(vis(e)?' visible':' hidden');}),
    headings:Array.from(document.querySelectorAll('.content-wrapper h1,.content-wrapper h2,.content-wrapper h4')).filter(vis).map(function(e){return e.innerText.trim();}).filter(function(t){return /Workflow|Experiment:|Welcome/.test(t);}),
    menu_marked:Array.from(document.querySelectorAll('.sidebar-menu li.active')).map(function(e){return e.innerText.trim();}),
    page_height:document.documentElement.scrollHeight,scroll:window.scrollY});
})()
)---"
pages <- function(x) jsonlite::fromJSON(js(x, pages_js), simplifyVector = FALSE)
press_menu <- function(x, value) { ok <- uxClickTab(x$driver, "sidebar", value); settle(x, 40); ok }

run_case <- function() {
  x <- context("ux_menu")
  start(x)
  d <- x$driver
  h$e2e_wait_for_selector(d, "tile-proteomics", timeout = 60000L)
  note("variant", fix)
  note("home at start", pages(x))
  step("setup", {
    setup(x, c("proteomics", "metabolomics"))
    note("just after setup with Proteomics and Metabolomics", pages(x))
    shot(x, "after_setup", "after setup with two omics")
  })
  step("menu", for (value in c("home", "metabolomics_tab", "integration_tab", "proteomics_tab")) {
    pressed <- press_menu(x, value)
    note(paste("pressed", value), c(list(entry_found = pressed), pages(x)))
    shot(x, paste0("menu_", value), paste("pressed", value))
  })
  # an entered value, then away and back
  field <- h$e2e_input_id("metabolomics", "import", "metabolite_id_col_custom")
  step("entered value", {
    press_menu(x, "metabolomics_tab")
    ids <- js(x, "JSON.stringify(Array.from(document.querySelectorAll('[id^=\"metabolomics_workflow-import\"]')).filter(function(e){return e.matches('input[type=text],select')&&(e.checkVisibility()||e.nextElementSibling&&e.nextElementSibling.checkVisibility());}).map(function(e){return e.id;}))")
    note("metabolomics import inputs", ids)
    lane <- h$read_e2e_manifest()[["metab_lc"]]
    h$e2e_upload_lane_inputs(d, lane)
    settle(x, 60)
    before <- text_of(x, "metab-tab-import")
    press_menu(x, "proteomics_tab")
    press_menu(x, "metabolomics_tab")
    after <- text_of(x, "metab-tab-import")
    note("chosen file still shown after leaving and returning", list(same = identical(before, after), characters = nchar(before %||% "")))
    shot(x, "metab_returned", "file chosen, went to Proteomics and back")
  })
  step("import and plots on a page that was hidden", {
    lane <- h$read_e2e_manifest()[["metab_lc"]]
    h$e2e_click_process_import(d, "metabolomics")
    settle(x, 120, 2000)
    press_menu(x, "proteomics_tab")
    press_menu(x, "metabolomics_tab")
    h$e2e_complete_metab_design_from_manifest(d, lane, timeout = 120000L)
    settle(x, 120, 2000)
    h$e2e_run_metab_qc_finalize(d, timeout = 120000L)
    settle(x, 120, 2000)
    press_menu(x, "home")
    press_menu(x, "metabolomics_tab")
    note("after a design and QC on Metabolomics", c(pages(x), list(images = js(x, "Array.from(document.querySelectorAll('#metabolomics_workflow-metabolomics_tabs ~ .tab-content img, .tab-content .js-plotly-plot')).filter(function(e){return e.checkVisibility();}).length"))))
    shot(x, "metab_after_qc", "metabolomics after QC, returned from Home")
  })
  step("add an omic", {
    press_menu(x, "home")
    click(x, "tile-transcriptomics", 60)
    settle(x, 60, 3000)
    note("just after adding Transcriptomics on Home", pages(x))
    shot(x, "added_trx", "added Transcriptomics on Home")
    for (value in c("transcriptomics_tab", "metabolomics_tab", "home", "proteomics_tab")) {
      press_menu(x, value)
      note(paste("after adding, pressed", value), pages(x))
      shot(x, paste0("menu2_", value), paste("after adding, pressed", value))
    }
    press_menu(x, "metabolomics_tab")
    note("metabolomics import tab text after adding an omic", substr(text_of(x, "metab-tab-import") %||% "", 1L, 400L))
  })
  step("speed", {
    press_menu(x, "metabolomics_tab")
    times <- vapply(1:3, function(i) { from <- Sys.time(); press_menu(x, "proteomics_tab"); press_menu(x, "metabolomics_tab"); as.numeric(difftime(Sys.time(), from, units = "secs")) }, 0)
    note("seconds for two menu presses, three times", round(times, 1))
  })
  stop_app(x)
}
