# Screenshots at 1366 x 768, both themes, of every state of Home, the setup window and the log box, for the owner to
# look at, with checks in the browser. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder.
library(testthat)

homeShotDir <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")

test_that("Home: every state, the buttons' reasons, keyboard use and the setup window", {
    skip_if(!nzchar(homeShotDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(homeShotDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- "ux-layout-home"
    root <- tempfile("home-")
    dir.create(file.path(root, "earlier", "results"), recursive = TRUE)
    dir.create(file.path(root, "earlier", "scripts", "proteomics"), recursive = TRUE)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)

    js <- function(code) driver$get_js(code)
    # What sticks out to the right of the window. The page cuts sideways overflow off, so the scroll width alone
    # would not show a part that is cut.
    sticking <- paste0("(function(){var d=document.documentElement,w=d.clientWidth,out=[];",
        "document.querySelectorAll('body *').forEach(function(e){var r=e.getBoundingClientRect();",
        "if(r.width>0&&r.height>0&&r.right>w+0.5&&getComputedStyle(e).visibility!=='hidden'&&out.length<8)",
        "out.push(e.tagName+'#'+e.id+'.'+String(e.className).slice(0,40)+' right='+Math.round(r.right));});",
        "if(d.scrollWidth>w)out.push('scrollWidth='+d.scrollWidth);",
        "return out.length?'window='+window.innerWidth+' client='+w+' body='+document.body.offsetWidth+': '",
        "+out.join(' | '):'';})()")
    # clearing the emulation would give the headless browser's own small window, so each size is set
    resize <- function(width) driver$get_chromote_session()$Emulation$setDeviceMetricsOverride(width = width,
        height = 768L, deviceScaleFactor = 1, mobile = FALSE)
    # the whole window as drawn, scroll bar included (get_screenshot() cuts off the scroll bar's width of the page)
    capture <- function(file) writeBin(jsonlite::base64_dec(
        driver$get_chromote_session()$Page$captureScreenshot()$data), file.path(homeShotDir(), file))
    shoot <- function(name) {
        # the theme the app starts with is left as it was
        for (width in c(1366L, 1024L)) {
            # 1366 comes first, as the window stands; set_window_size() waits for an idle that never comes
            if (width == 1024L) resize(width)
            Sys.sleep(1)
            for (theme in c("light", "dark")) {
                driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
                Sys.sleep(1)
                expect_identical(as.character(driver$get_js(sticking)), "",
                    info = paste(name, theme, width))
                capture(paste0(name, "-", theme, if (width == 1024L) "-1024", ".png"))
            }
        }
        resize(1366L)
        Sys.sleep(1)
    }
    off <- function(id) isTRUE(js(sprintf("document.getElementById('%s').disabled", id)))
    text <- function(selector) as.character(js(sprintf(
        "(function(){var e=document.querySelector('%s');return e?e.textContent:'';})()", selector)))
    inView <- function(id) isTRUE(js(sprintf(paste0("(function(){var r=document.getElementById('%s').",
        "getBoundingClientRect();return r.height>0&&r.top>=0&&r.bottom<=window.innerHeight;})()"), id)))
    wait <- function(code) e2e_wait_for_js(driver, code, timeout = 60000L)

    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    wait("document.getElementById('start_analysis').disabled")
    expect_true(off("use_earlier_project"))
    expect_match(text("#start_analysis_why"), "Start Analysis is off. Choose at least one omic first.", fixed = TRUE)
    expect_true(inView("start_analysis"))
    expect_match(text(".omic-next"), "choose what you want to analyse", fixed = TRUE)
    shoot("home-1-nothing-chosen")
    # the heading gets the focus for screen readers, without a frame round it
    expect_identical(js("getComputedStyle(document.querySelector('#shiny-tab-home h2')).outlineStyle"), "none")

    # keyboard alone: Enter on a focused tile chooses it
    driver$run_js(paste0("document.getElementById('proteomics_box').focus();document.getElementById('proteomics_box')",
        ".dispatchEvent(new KeyboardEvent('keydown',{key:'Enter',bubbles:true}));"))
    wait("!document.getElementById('start_analysis').disabled")
    driver$run_js("document.getElementById('lipidomics_box').click();")
    wait("document.querySelector('.omic-next').textContent.indexOf('press Start Analysis') > -1")
    wait("document.querySelector('.omic-status').textContent.indexOf('Lipidomics') > -1")
    expect_false(off("use_earlier_project"))
    expect_true(inView("start_analysis"))
    shoot("home-2-ready")

    # the overview shows that it opens and closes, closes, and stays closed
    expect_identical(js("getComputedStyle(document.querySelector('#home-overview summary')).display"), "list-item")
    driver$run_js("document.querySelector('#home-overview summary').click();")
    wait("!document.getElementById('home-overview').open")
    wait("document.cookie.indexOf('msrOverviewClosed=true') > -1")

    driver$run_js("document.getElementById('start_analysis').click();")
    wait("!!document.getElementById('experiment_label') && !!document.getElementById('project_dir')")
    Sys.sleep(1)
    expect_false(isTRUE(js("!!document.getElementById('browse_earlier_typed')")))
    shoot("home-3-setup-window")
    driver$set_inputs(project_dir = file.path(root, "nowhere"), wait_ = FALSE)
    Sys.sleep(1)
    driver$run_js("document.getElementById('confirm_setup').click();")
    wait("document.getElementById('project_dir_problem').textContent.indexOf('does not exist') > -1")
    wait("document.getElementById('project_path_preview').textContent === ''")
    shoot("home-4-setup-folder-refused")
    driver$set_inputs(project_dir = root, wait_ = FALSE)
    wait("document.getElementById('project_path_preview').textContent.indexOf('will be created') > -1")
    driver$run_js("document.querySelector('.modal-footer [data-dismiss], .modal-footer [data-bs-dismiss]').click();")
    wait("!document.getElementById('experiment_label')")

    driver$run_js("document.getElementById('use_earlier_project').click();")
    wait("!!document.getElementById('browse_earlier_typed')")
    Sys.sleep(1)
    expect_false(isTRUE(js("document.getElementById('experiment_label').offsetParent !== null")))
    expect_false(isTRUE(js("document.getElementById('project_dir').offsetParent !== null")))
    shoot("home-5-earlier-window")
    driver$run_js("document.getElementById('confirm_setup').click();")
    wait("document.getElementById('earlier_project_problem').textContent.indexOf('type or choose') > -1")
    expect_false(off("confirm_setup"))
    shoot("home-5b-earlier-empty-refused")
    driver$set_inputs(browse_earlier_typed = file.path(root, "earlier"), wait_ = FALSE)
    wait("document.getElementById('experiment_label').value === 'earlier'")
    wait("document.getElementById('earlier_project_note').textContent.indexOf('found') > -1")
    shoot("home-6-earlier-found")
    driver$run_js("document.getElementById('confirm_setup').click();")
    wait("!!document.getElementById('reuse_project')")
    Sys.sleep(1)
    shoot("home-7-project-exists")
    # Cancel goes back to the window it came from
    driver$run_js("document.getElementById('cancel_reuse').click();")
    wait("!!document.getElementById('browse_earlier_typed')")
    Sys.sleep(1)
    driver$run_js("document.getElementById('confirm_setup').click();")
    wait("!!document.getElementById('reuse_project')")
    Sys.sleep(1)
    driver$run_js("document.getElementById('reuse_project').click();")
    wait("!!document.querySelector('#dynamic_menu a[data-value=proteomics_tab]')")
    Sys.sleep(5)
    driver$run_js("document.querySelector('.sidebar-menu a[data-value=home]').click(); window.scrollTo(0, 0);")
    wait("document.querySelector('.omic-status').textContent.indexOf('Project open') > -1")
    expect_match(text(".omic-where"), "Project earlier", fixed = TRUE)
    expect_match(text(".omic-next"), "open Proteomics, Lipidomics or Integration in the menu on the left", fixed = TRUE)
    expect_false(off("start_analysis"))
    expect_false(isTRUE(js("document.getElementById('start_analysis-slot').classList.contains('omic-main')")))
    shoot("home-8-project-open")
    # the folder is named once, on the line that names the project
    expect_identical(js(paste0("document.getElementById('shiny-tab-home').innerText.split(",
        "document.querySelector('.omic-path').textContent).length - 1")), 1L)

    driver$run_js("document.getElementById('log-terminal-header').click();")
    wait("document.getElementById('log_terminal_content').offsetParent !== null")
    Sys.sleep(1)
    shoot("home-9-log-open")
    # the log's text against what is behind it, WCAG contrast, in both themes
    contrast <- paste0("(function(){var e=document.getElementById('log_terminal_content'),b=e;",
        "var rgb=function(c){return (c.match(/[0-9.]+/g)||[]).map(Number);};",
        "while(b){var g=rgb(getComputedStyle(b).backgroundColor);if(g.length<4||g[3]>0)break;b=b.parentElement;}",
        "var lum=function(c){return rgb(c).slice(0,3).map(function(v){v/=255;",
        "return v<=0.03928?v/12.92:Math.pow((v+0.055)/1.055,2.4);}).reduce(function(t,v,i){",
        "return t+v*[0.2126,0.7152,0.0722][i];},0);};",
        "var x=lum(getComputedStyle(e).color),y=lum(getComputedStyle(b).backgroundColor);",
        "return (Math.max(x,y)+0.05)/(Math.min(x,y)+0.05);})()")
    for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        expect_gte(as.numeric(js(contrast)), 4.5)
    }
    expect_identical(js("getComputedStyle(document.getElementById('log-content-wrapper')).overflowY"), "auto")
    e2e_assert_no_console_errors(driver)
})
