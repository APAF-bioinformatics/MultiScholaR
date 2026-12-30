# A real press on Continue (mouse down, held, mouse up) right after typing into a box of the setup windows. A browser
# sends no click when the button moves away from under the mouse in between, which a note that appears above it does.

library(testthat)

homePress <- function(window, hold, width, afterRefusal) {
    case <- sprintf("press-%s-%s-%d%s", window, format(hold), width, if (afterRefusal) "-after" else "")
    base <- tempfile("press-")
    dir.create(base)
    if (window == "earlier") {
        dir.create(file.path(base, "p", "results"), recursive = TRUE)
        dir.create(file.path(base, "p", "scripts", "proteomics"), recursive = TRUE)
    }
    driver <- e2e_new_app_driver(case_id = case, launch_surface = "run_app", timeout = 90000L, load_timeout = 180000L,
        width = width, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    session <- driver$get_chromote_session()
    js <- function(code) driver$get_js(code)
    wait <- function(code) e2e_wait_for_js(driver, code, timeout = 60000L)
    title <- function() as.character(js(paste0("(function(){var m=document.querySelector('#shiny-modal .modal-title');",
        "return m && document.querySelector('#shiny-modal').offsetParent !== undefined ? m.textContent : '';})()")))
    place <- function() unlist(js(paste0("(function(){var r=document.getElementById('confirm_setup')",
        ".getBoundingClientRect();return [r.left+r.width/2, r.top+r.height/2, r.top];})()")))
    mouse <- function(type, at) session$Input$dispatchMouseEvent(type = type, x = at[[1L]], y = at[[2L]],
        button = "left", clickCount = 1L)

    wait("!!document.getElementById('proteomics_box')")
    Sys.sleep(1)
    driver$run_js("document.getElementById('proteomics_box').click();")
    Sys.sleep(1)
    opener <- if (window == "earlier") "use_earlier_project" else "start_analysis"
    wait(sprintf("!document.getElementById('%s').disabled", opener))
    driver$run_js(sprintf("document.getElementById('%s').click();", opener))
    box <- if (window == "earlier") "browse_earlier_typed" else "project_dir"
    wait(sprintf("!!document.getElementById('%s') && !!document.getElementById('confirm_setup')", box))
    Sys.sleep(2)
    driver$run_js(paste0("window.msrClicks = 0; document.addEventListener('click', function(e) {",
        "if (e.target.closest('#confirm_setup')) window.msrClicks++; }, true);"))
    if (afterRefusal) {
        driver$run_js(sprintf("var e = document.getElementById('%s'); e.value = ''; $(e).trigger('change');", box))
        Sys.sleep(1)
        driver$run_js("document.getElementById('confirm_setup').click(); window.msrClicks = 0;")
        Sys.sleep(2)
    }
    opened <- title()
    driver$run_js(sprintf("var e = document.getElementById('%s'); e.focus(); e.select();", box))
    session$Input$insertText(text = if (window == "earlier") file.path(base, "p") else base)
    before <- place()
    mouse("mousePressed", before)
    Sys.sleep(hold)
    moved <- place()[[3L]] - before[[3L]]
    mouse("mouseReleased", before)
    Sys.sleep(5)
    clicks <- js("window.msrClicks")
    # empty when the window is gone; the window about an existing folder has another title
    after <- title()
    cat("PRESS", case, "moved", round(moved), "px, clicks", clicks, ", window before:", opened, ", after:",
        after, "\n")
    expect_identical(as.integer(clicks), 1L, info = case)
    expect_equal(moved, 0, tolerance = 1, info = case)
    if (window == "earlier") {
        expect_match(after, "Already Exists", fixed = TRUE, info = case)
        if (!grepl("Already Exists", after, fixed = TRUE)) return(invisible())
        Sys.sleep(1)
        driver$run_js("document.getElementById('reuse_project').click();")
    }
    wait("!!document.querySelector('#dynamic_menu a[data-value=proteomics_tab]')")
    Sys.sleep(3)
    expect_identical(as.integer(js("document.querySelectorAll('#dynamic_menu a[data-value]').length")), 1L, info = case)
    expect_length(list.dirs(base, recursive = FALSE), 1L)
}

test_that("Home: a held press on Continue, right after typing, is not lost", {
    skip_if_no_e2e_browser()
    # 6fec0c6c has one window only
    windows <- strsplit(Sys.getenv("MULTISCHOLAR_PRESS_WINDOWS", "setup,earlier"), ",")[[1L]]
    for (window in windows) for (width in c(1366L, 1024L)) for (hold in c(0.08, 0.2)) for (afterRefusal in c(FALSE, TRUE)) {
        tryCatch(homePress(window, hold, width, afterRefusal), error = function(e) {
            fail(paste(window, hold, width, afterRefusal, conditionMessage(e)))
        })
    }
})
