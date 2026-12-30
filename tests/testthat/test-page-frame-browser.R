# The shared page parts in a real browser, inside the real app's page (app_ui): the grey state of a button the server
# draws again, the action bar that stays in view, where the focus goes, the copy button and the rows of steps.

pfAppDir <- function(env = parent.frame()) {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
    dir <- withr::local_tempdir(.local_envir = env)
    writeLines(c(
        "options(multischolar.test_mode = TRUE)",
        sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
        "ns <- shiny::NS('m')",
        "page <- shiny::tags$div(id = 'pf',",
        "  shiny::uiOutput(ns('frame')),",
        "  shiny::tabsetPanel(id = ns('tabs'),",
        "    shiny::tabPanel('one', shiny::h3('Step one'),",
        "      omicActionBarUi(ns, shiny::actionButton(ns('run'), 'Run'), list(",
        "        shiny::tagAppendAttributes(shiny::uiOutput(ns('ruv_slot'), inline = TRUE), `data-button` = ns('ruv')))),",
        "      shiny::actionButton(ns('redraw'), 'Redraw'), shiny::textOutput(ns('runs')),",
        "      omicResultCard('done', 'Kept 1 of 2', details = 'log'),",
        "      shiny::tags$div(class = 'omic-substeps', do.call(shiny::tabsetPanel, lapply(1:12, function(i) {",
        "        shiny::tabPanel(paste('Step', i, if (i %% 3 == 0) 'with a much longer name' else ''), value = paste0('s', i),",
        "          if (i == 1) shiny::tabsetPanel(id = ns('inner'), shiny::tabPanel('a', 'x'), shiny::tabPanel('b', 'y')))",
        "      }))),",
        "      shiny::tags$div(style = 'height: 3000px;')),",
        "    shiny::tabPanel('two', shiny::uiOutput(ns('two')))))",
        "server <- function(input, output, session) {",
        "  shiny::insertUI('.content-wrapper section.content', 'afterBegin', immediate = TRUE, ui = page)",
        "  shiny::moduleServer('m', function(input, output, session) {",
        "    output$ruv_slot <- shiny::renderUI({ input$redraw; shiny::actionButton(session$ns('ruv'), 'Compute') })",
        "    registerOmicAction(session, 'ruv', function() 'The covariates are not wanted.', 'Compute', output)",
        "    registerOmicAction(session, 'run', function() NULL, 'Run', output)",
        "    output$frame <- shiny::renderUI({ input$redraw; input$tabs",
        "      omicPageFrameUi(session$ns, list(omic = 'Proteomics', experiment = 'demo', folder = '/tmp/a project'),",
        "        list(text = 'Next: open step two.', button = 'Open two')) })",
        "    output$two <- shiny::renderUI({ input$redraw; shiny::tagList(shiny::h3('Step two'), shiny::p('Second page.')) })",
        "    shiny::observeEvent(input$next_go, shiny::updateTabsetPanel(session, 'tabs', 'two'))",
        "    runs <- shiny::reactiveVal(0L)",
        "    shiny::observeEvent(input$run, {",
        "      runs(runs() + 1L)",
        "      shiny::updateActionButton(session, 'run', label = 'Apply the filter')",
        "    })",
        "    output$runs <- shiny::renderText(paste('runs', runs()))",
        "  })",
        "}",
        "shiny::shinyApp(function(request) app_ui(request), server)"), file.path(dir, "app.R"))
    dir
}

pfApp <- function(env = parent.frame()) {
    app <- shinytest2::AppDriver$new(app_dir = pfAppDir(env), name = "page-frame", load_timeout = 300000L,
        timeout = 60000L, width = 1366L, height = 768L)
    withr::defer(app$stop(), envir = env)
    app$wait_for_js("!!document.querySelector('#m-ruv') && !!document.querySelector('#m-next_go')", timeout = 120000L)
    app
}

pfEnter <- function(app) {
    keys <- app$get_chromote_session()$Input
    keys$dispatchKeyEvent(type = "keyDown", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L, text = "\r")
    keys$dispatchKeyEvent(type = "keyUp", key = "Enter", code = "Enter", windowsVirtualKeyCode = 13L)
    Sys.sleep(1)
}

pfRedraw <- function(app) {
    app$run_js("document.querySelectorAll('#m-ruv, #m-next_go').forEach(function(x) { x.dataset.old = '1'; });
        document.getElementById('m-redraw').click();")
    app$wait_for_js("!!document.getElementById('m-ruv') && !document.getElementById('m-ruv').dataset.old", timeout = 20000L)
    Sys.sleep(1)
}

test_that("a button the server draws again stays grey while its sentence says it is off", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- pfApp()
    off <- "document.getElementById('m-ruv').disabled"
    app$wait_for_js(off, timeout = 20000L)
    for (i in 1:2) {
        pfRedraw(app)
        expect_true(app$get_js(off))
    }
    expect_identical(app$get_js("document.getElementById('m-ruv_why').textContent"),
        "Compute is off. The covariates are not wanted.")
    expect_false(app$get_js("document.getElementById('m-run').disabled"))
})

test_that("the action bar stays in view in the real app's page", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- pfApp()
    top <- "document.querySelector('.omic-bar').getBoundingClientRect().top"
    # The app's page may open already scrolled down.
    app$run_js("window.scrollTo(0, 0); document.querySelector('.wrapper').scrollTop = 0;")
    Sys.sleep(1)
    expect_gt(app$get_js(top), 100)
    app$run_js("window.scrollTo(0, 1500); document.querySelector('.wrapper').scrollTop = 1500;")
    Sys.sleep(1)
    expect_lt(abs(app$get_js(top)), 2)
    # Sideways the page is cut off as before.
    expect_true(app$get_js("document.documentElement.scrollWidth <= document.documentElement.clientWidth"))
})

test_that("go to moves the focus to the page's heading, and a redraw keeps it there", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- pfApp()
    focused <- "document.activeElement.tagName + ' ' + document.activeElement.textContent.trim()"
    app$run_js("document.querySelector('#m-next_go').click();")
    app$wait_for_js("document.activeElement.textContent === 'Step two'", timeout = 20000L)
    # The second page is drawn again, heading and all.
    app$run_js("document.querySelector('#m-two h3').dataset.old = '1'; document.getElementById('m-redraw').click();")
    app$wait_for_js("!!document.querySelector('#m-two h3') && !document.querySelector('#m-two h3').dataset.old",
        timeout = 20000L)
    Sys.sleep(1)
    expect_identical(app$get_js(focused), "H3 Step two")
})

test_that("a second Enter does not start what took the place of the pressed button", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- pfApp()
    app$run_js("document.getElementById('m-run').focus();")
    pfEnter(app)
    app$wait_for_js("document.getElementById('m-run').textContent.trim() === 'Apply the filter'", timeout = 20000L)
    Sys.sleep(1)
    expect_false(app$get_js("document.activeElement.id === 'm-run'"))
    pfEnter(app)
    expect_identical(app$get_js("document.getElementById('m-runs').textContent"), "runs 1")
})

test_that("copy path answers, details look clickable and the steps stand in equal rows", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- pfApp()
    app$run_js("document.querySelector('.omic-copy').click();")
    app$wait_for_js("document.querySelector('.omic-copy').textContent !== 'Copy path'", timeout = 10000L)
    said <- app$get_js("document.querySelector('.omic-copy').textContent")
    expect_true(said %in% c("Copied", "Selected: press Ctrl+C"))
    if (said != "Copied") expect_identical(app$get_js("window.getSelection().toString()"), "/tmp/a project")
    summary <- "getComputedStyle(document.querySelector('.omic-card summary'))"
    expect_identical(app$get_js(paste0(summary, ".display")), "list-item")
    expect_identical(app$get_js(paste0(summary, ".cursor")), "pointer")
    rows <- app$get_js("(function() {
        var steps = Array.from(document.querySelectorAll('.omic-substeps > .tabbable > .nav > li'));
        var places = steps.map(function(x) { return x.getBoundingClientRect(); });
        return [new Set(places.map(function(r) { return Math.round(r.width); })).size,
            new Set(places.map(function(r) { return Math.round(r.top); })).size, steps.length];
    })()")
    expect_identical(as.integer(unlist(rows)), c(1L, 2L, 12L))
})

test_that("an inner tab set keeps its own layout, and the bar lies above the page and below a window", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- pfApp()
    expect_identical(app$get_js("getComputedStyle(document.getElementById('m-inner')).display"), "block")
    z <- as.integer(app$get_js("getComputedStyle(document.querySelector('.omic-bar')).zIndex"))
    expect_gt(z, 90L)
    expect_lt(z, 1030L)
})

test_that("a go to that opens no tab is forgotten, so a later tab click keeps its focus", {
    skip_if_no_e2e_browser()
    skip_on_cran()
    app <- pfApp()
    app$run_js("document.querySelector('#m-next_go').click();")
    app$wait_for_js("document.activeElement.textContent === 'Step two'", timeout = 20000L)
    # Already on that page: nothing opens. (The first one's own timers have run out by then.)
    Sys.sleep(2)
    app$run_js("document.querySelector('#m-next_go').click();")
    Sys.sleep(4)
    app$run_js("var tab = document.querySelector('#m-tabs a[data-value=one]'); tab.focus(); tab.click();")
    Sys.sleep(2)
    expect_identical(app$get_js("document.activeElement.getAttribute('data-value')"), "one")
})
