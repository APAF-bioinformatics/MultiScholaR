# Screenshots at 1366 x 768, both themes, of every state of the Quality control page of lipids, metabolites and RNA,
# and a check that the action bar is on the screen. Runs only when MULTISCHOLAR_SCREENS_DIR names a folder. Synthetic
# fixtures only.
library(testthat)

qcScreensDir <- function() Sys.getenv("MULTISCHOLAR_SCREENS_DIR")

qcScreensNote <- function(name, text) {
    line <- paste0("SCREENS ", name, ": ", paste(text, collapse = " "))
    message(line)
    cat(line, "\n", sep = "", file = file.path(qcScreensDir(), "checks.txt"), append = TRUE)
}

# The page from its top: the open tab's action bar is on the screen without scrolling, and stays in view after it.
qcScreensPage <- function(driver, name) {
    Sys.sleep(5)
    driver$run_js("window.scrollTo(0, 0)")
    place <- function() driver$get_js(paste0("(function() { var bars = Array.from(document.querySelectorAll('.omic-bar'))",
        ".filter(function(e) { return e.offsetParent !== null; }); if (!bars.length) return 'no bar'; var r = ",
        "bars[0].getBoundingClientRect(); return [r.top, r.bottom, window.innerHeight].map(Math.round).join(' ') + ",
        "' | ' + bars[0].innerText.replace(/\\s+/g, ' '); })()"))
    inView <- function(text) {
        v <- suppressWarnings(as.numeric(strsplit(sub(" \\|.*$", "", as.character(text)), " ")[[1L]]))
        length(v) == 3L && !anyNA(v) && v[1L] >= 0 && v[2L] <= v[3L]
    }
    shoot <- function(label) for (theme in c("light", "dark")) {
        driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
        Sys.sleep(1)
        driver$get_screenshot(file.path(qcScreensDir(), paste0(label, "-", theme, ".png")), selector = "viewport")
    }
    # no output on the page keeps a turning circle while nothing runs
    turning <- as.character(driver$get_js(paste0("(function() { return Array.from(document.querySelectorAll(",
        "'.tab-pane.active .recalculating')).filter(function(e) { return e.offsetParent !== null && ",
        "!(e.classList.contains('shiny-html-output') && !e.classList.contains('shiny-table-output')); })",
        ".map(function(e) { return e.id; }).join(' '); })()")))
    qcScreensNote(paste0(name, "-circles"), turning)
    expect_identical(turning, "", info = name)
    shoot(name)
    top <- place()
    qcScreensNote(name, top)
    # before any data the page has no bar: it says what is missing and the next line has the button that goes there
    if (grepl("before-any-data", name)) {
        driver$run_js("document.body.classList.remove('dark-mode')")
        return(invisible(NULL))
    }
    expect_true(inView(top), info = paste(name, top))
    driver$run_js("window.scrollTo(0, document.body.scrollHeight)")
    Sys.sleep(1)
    shoot(paste0(name, "-scrolled"))
    scrolled <- place()
    qcScreensNote(paste0(name, "-scrolled"), scrolled)
    expect_true(inView(scrolled), info = paste(name, "scrolled", scrolled))
    driver$run_js("window.scrollTo(0, 0); document.body.classList.remove('dark-mode')")
}

# Presses a step's button and reads what the page says at once, while R may still be busy: "Running" is drawn by the
# browser from the accepted press on.
qcScreensRunning <- function(driver, button, name) {
    seen <- driver$get_js(sprintf(paste0("(function() { var b = document.getElementById('%s'); b.click(); ",
        "var p = b.closest('.tab-pane'); var say = function(e) { return e ? getComputedStyle(e, '::before').content : ''; }; ",
        "return say(p.querySelector('[id$=-card]')) + ' | ' + say(p.querySelector('[id$=-bar_status]')); })()"), button))
    driver$get_screenshot(file.path(qcScreensDir(), paste0(name, "-running.png")), selector = "viewport")
    qcScreensNote(paste0(name, "-running"), seen)
    expect_match(as.character(seen), "Running. The results appear here", fixed = TRUE, info = name)
    expect_match(as.character(seen), "Running. Other buttons are paused", fixed = TRUE, info = name)
}

# "Finish anyway" closes its question at once: from that press until the result the Finalise tab must say Running,
# never its idle card. The browser notes what it shows every 100 ms, also while R computes.
qcScreensFinishAnyway <- function(driver, qc, short) {
    e2e_wait_for_input_id(driver, qc("s4_finalize-finalize_qc"), timeout = 120000L)
    driver$run_js(sprintf("document.getElementById('%s').click()", qc("s4_finalize-finalize_qc")))
    e2e_wait_for_input_id(driver, qc("s4_finalize-finalize_without_filter"), timeout = 120000L)
    Sys.sleep(2)
    driver$run_js(sprintf(paste0("(function() { var b = document.getElementById('%s'); var p = document.getElementById('%s')",
        ".closest('.tab-pane'); window.omicSeen = []; var note = function() { var c = p.querySelector('[id$=-card]'); ",
        "window.omicSeen.push(getComputedStyle(c, '::before').content.indexOf('Running') >= 0 ? 'running' : ",
        "(c.innerText.indexOf('Quality control finished') >= 0 ? 'finished' : 'idle')); }; b.click(); note(); ",
        "window.omicTimer = setInterval(note, 100); })()"), qc("s4_finalize-finalize_without_filter"),
        qc("s4_finalize-finalize_qc")))
    e2e_wait_for_step_status(driver, "lipidomics", "quality_control", "complete", timeout = 180000L)
    Sys.sleep(5)
    seen <- as.character(unlist(driver$get_js("(function() { clearInterval(window.omicTimer); return window.omicSeen; })()")))
    runs <- rle(seen)
    qcScreensNote(paste0(short, "-finish-anyway"), paste(runs$values, runs$lengths, collapse = ", "))
    expect_identical(runs$values, c("running", "finished"))
}

qcScreensJourney <- function(omic, short, prepare, finish_anyway = FALSE) {
    skip_if(!nzchar(qcScreensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    dir.create(qcScreensDir(), showWarnings = FALSE, recursive = TRUE)
    case_id <- paste0("ux-qc-screens-", short)
    root <- tempfile("screens-")
    dir.create(root)
    driver <- e2e_new_app_driver(case_id = case_id, launch_surface = "run_app", timeout = 90000L,
        load_timeout = 180000L, width = 1366L, height = 768L)
    on.exit(e2e_stop_driver(driver), add = TRUE)
    qc <- function(input) e2e_input_id(omic, "qc", input)
    titles <- MultiScholaR:::omicQcPageSteps(MultiScholaR:::omicGuiConfig(omic))
    number <- 0L
    look <- function(state) {
        # the "Finish anyway" journey takes no pictures of its own: the other journeys have them
        if (finish_anyway) return(invisible(NULL))
        number <<- number + 1L
        qcScreensPage(driver, sprintf("%s-%d-%s", short, number, state))
    }
    open <- function(component) {
        e2e_set_input_and_idle(driver, qc(paste0(short, "_qc_tabs")), titles$title[titles$component == component],
            timeout = 120000L)
    }
    e2e_with_failure_artifacts(driver, case_id, {
        e2e_wait_for_selector(driver, paste0("tile-", omic), timeout = 60000L)
        e2e_select_omics(driver, omic, timeout = 60000L)
        e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
        e2e_wait_for_selector(driver, paste0(short, "-tab-import"), timeout = 60000L)
        e2e_switch_workflow_tab(driver, omic, "qc", timeout = 120000L)
        look("before-any-data")
        e2e_switch_workflow_tab(driver, omic, "import", timeout = 120000L)
        prepare(driver)
        e2e_wait_for_step_status(driver, omic, "design_matrix", "complete", timeout = 180000L)
        e2e_switch_workflow_tab(driver, omic, "qc", timeout = 120000L)
        e2e_wait_for_selector(driver, paste0(short, "-tab-qc"), timeout = 120000L)
        if (finish_anyway) {
            open("omic_qc_finalize")
            qcScreensFinishAnyway(driver, qc, short)
            return(invisible(NULL))
        }
        filter <- if (omic == "transcriptomics") "trx_qc_filter" else "omic_qc_intensity"
        sub <- if (omic == "transcriptomics") "filter" else "intensity"
        open(filter)
        look("filter-ready")
        qcScreensRunning(driver, qc(paste0(sub, "-apply_filter")), paste0(short, "-filter"))
        e2e_wait_for_r6_state(driver, omic, paste0(c(lipidomics = "lipid", metabolomics = "metab",
            transcriptomics = "trx")[[omic]], if (omic == "transcriptomics") "_expression_filtered" else
            "_intensity_filtered"), timeout = 180000L)
        look("filter-done")
        open("omic_qc_duplicates")
        look("duplicates")
        open("omic_qc_samples")
        look("samples")
        if (omic != "transcriptomics") {
            open("omic_qc_itsd")
            look("standards")
        } else {
            open("trx_qc_compare")
            look("compare")
        }
        open("omic_qc_finalize")
        look("finalise-ready")
        e2e_click_input_id(driver, qc("s4_finalize-finalize_qc"), timeout = 180000L)
        e2e_finish_without_filter(driver, qc, 180000L)
        e2e_wait_for_step_status(driver, omic, "quality_control", "complete", timeout = 180000L)
        look("finalise-done")
        open(filter)
        look("filter-after-finalise")
    })
}

qcScreensLane <- function(omic, lane_id, design) function(driver) {
    lane <- read_e2e_manifest()[[lane_id]]
    e2e_upload_lane_inputs(driver, lane)
    e2e_click_process_import(driver, omic)
    e2e_wait_for_step_status(driver, omic, "setup_import", "complete", timeout = 180000L)
    design(driver, lane, timeout = 180000L)
}

test_that("lipidomics: every state of the Quality control page", {
    qcScreensJourney("lipidomics", "lipid",
        qcScreensLane("lipidomics", "lipid_canonical", e2e_complete_lipid_design_from_manifest))
})

test_that("metabolomics: every state of the Quality control page", {
    qcScreensJourney("metabolomics", "metab",
        qcScreensLane("metabolomics", "metab_gc", e2e_complete_metab_design_from_manifest))
})

test_that("transcriptomics: every state of the Quality control page", {
    skip_if(!nzchar(qcScreensDir()), "MULTISCHOLAR_SCREENS_DIR is not set")
    helpers <- new.env(parent = environment())
    journey <- parse(testthat::test_path("test-e2e-trx-journey.R"))
    for (expr in journey) if (identical(expr[[1L]], as.name("<-"))) eval(expr, helpers)
    reference <- trxDeclReference("trx_edge_12")
    design <- utils::read.delim(file.path(reference$dir, "design_matrix.tab"), stringsAsFactors = FALSE)
    qcScreensJourney("transcriptomics", "trx", function(driver) {
        helpers$.e2e_trx_import(driver, file.path(reference$dir, "counts.tsv"), 300000L)
        e2e_wait_for_step_status(driver, "transcriptomics", "setup_import", "complete", timeout = 300000L)
        helpers$.e2e_trx_design(driver, design, 300000L)
    })
})

test_that("Finish anyway: Running stands from the press until the result", {
    qcScreensJourney("lipidomics", "lipid",
        qcScreensLane("lipidomics", "lipid_canonical", e2e_complete_lipid_design_from_manifest), finish_anyway = TRUE)
})
