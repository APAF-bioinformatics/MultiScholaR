# Screenshots at 1366 x 768, both themes, of the states of the Integration pages in the real app, for the owner to
# look at. Runs only when MULTISCHOLAR_INT_SCREENS_DIR names a folder. Synthetic data; a stand-in replaces MOFA2 and
# returns the stored reference factors and weights.
library(testthat)

intScreensApp <- function() {
    app <- tempfile("intapp-")
    dir.create(app)
    reference <- normalizePath(testthat::test_path("..", "testdata", "integration", "mofa_reference"), mustWork = TRUE)
    writeLines(c(
        "library(MultiScholaR)",
        sprintf("reference <- %s", deparse(reference)),
        "stored <- function(name) utils::read.delim(file.path(reference, paste0(name, '.tsv')), stringsAsFactors = FALSE)",
        "trainer <- function(views, options) {",
        "    factors <- stored('factors'); f <- as.matrix(factors[-1L]); rownames(f) <- factors$biological_sample",
        "    f <- f[colnames(views[[1L]]), , drop = FALSE]; w <- stored('weights')",
        "    weights <- lapply(stats::setNames(names(views), names(views)), function(view) {",
        "        rows <- w[w$view == view, , drop = FALSE]; m <- as.matrix(rows[-(1:2)])",
        "        rownames(m) <- paste(view, rows$feature_id, sep = ':'); m[rownames(views[[view]]), , drop = FALSE] })",
        "    v <- stored('variance_explained')",
        "    r2 <- matrix(v$r2_percent, nrow = length(unique(v$factor)), dimnames = list(unique(v$factor), unique(v$view)))",
        "    r2 <- r2[, names(views), drop = FALSE]",
        "    list(factors = f, weights = weights, r2_per_factor = r2, r2_total = colSums(r2), elbo = c(-2, -1),",
        "        iterations = 186L, options = options, versions = list(MOFA2 = 'stored reference'), messages = character(),",
        "        model_file = list(bytes = as.raw(1:3), sha256 = strrep('d', 64L), size = 3))",
        "}",
        "utils::assignInNamespace('integrationTrainMofa', trainer, 'MultiScholaR')",
        "utils::assignInNamespace('integrationMofaCapability', function(...) list(available = TRUE, reason = NA_character_),",
        "    'MultiScholaR')",
        "MultiScholaR::run_app(test_mode = TRUE)"), file.path(app, "app.R"))
    app
}

test_that("Integration pages: each state", {
    out <- Sys.getenv("MULTISCHOLAR_INT_SCREENS_DIR")
    skip_if(!nzchar(out), "MULTISCHOLAR_INT_SCREENS_DIR is not set")
    skip_if_no_e2e_browser()
    corpus <- normalizePath(testthat::test_path("..", "testdata", "integration", "corpus"), mustWork = TRUE)
    driver <- shinytest2::AppDriver$new(intScreensApp(), width = 1366L, height = 768L, timeout = 30000L,
        load_timeout = 180000L)
    on.exit({
        cat(utils::tail(utils::capture.output(print(driver$get_logs())), 80L), sep = "\n")
        driver$stop()
    }, add = TRUE)
    note <- function(name, text) cat("SCREENS ", name, ": ", paste(text, collapse = " "), "\n", sep = "",
        file = file.path(out, "checks.txt"), append = TRUE)
    js <- function(code) driver$get_js(code)
    idle <- function() {
        Sys.sleep(3)
        if (inherits(try(driver$wait_for_idle(duration = 1000, timeout = 30000), silent = TRUE), "try-error"))
            note("not idle", "30 s")
    }
    shoot <- function(name) {
        note("shooting", paste(name, format(Sys.time(), "%H:%M:%S")))
        idle()
        driver$run_js("window.scrollTo(0, 0)")
        for (theme in c("light", "dark")) {
            driver$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
            Sys.sleep(1)
            driver$get_screenshot(file.path(out, paste0(name, "-", theme, ".png")), selector = "viewport")
        }
        driver$get_screenshot(file.path(out, paste0(name, "-whole-dark.png")), selector = "scrollable_area")
        driver$run_js("document.body.classList.remove('dark-mode')")
        note(name, js(paste0("(function() { var p = document.querySelector('.integration-page'); if (!p) return 'no page'; ",
            "var b = p.querySelector('.tab-pane.active .omic-bar .omic-main .btn'); var r = b && b.getBoundingClientRect(); ",
            "var n = p.querySelector('.omic-next, [data-testid=omic-next-line]'); ",
            "return 'main button ' + (r ? Math.round(r.top) + ' to ' + Math.round(r.bottom) + (b.disabled ? ' off' : ' on') : 'none') + ",
            "'; scroll width ' + document.documentElement.scrollWidth + ' of ' + window.innerWidth + ",
            "'; next: ' + (n ? n.innerText.replace(/\\s+/g, ' ') : ''); })()")))
    }
    tab <- function(value) {
        driver$run_js(sprintf("$(\"ul[id$='integration_tabs'] a[data-value='%s']\").tab('show')", value))
        idle()
    }
    press <- function(testid) {
        driver$run_js(sprintf("document.querySelector('[data-testid=\"%s\"]').click()", testid))
        idle()
    }
    tryShoot <- function(code) tryCatch(code, error = function(error) note("stopped", conditionMessage(error)))

    case_id <- "ux-layout-screens-integration"
    root <- tempfile("screens-")
    dir.create(root)
    e2e_wait_for_selector(driver, "tile-proteomics", timeout = 60000L)
    e2e_select_omics(driver, c("proteomics", "metabolomics", "lipidomics", "transcriptomics"), timeout = 60000L)
    e2e_complete_project_setup(driver, case_id, root, timeout = 60000L)
    Sys.sleep(10)
    driver$run_js("$(\"a[data-value='integration_tab']\").tab('show')")
    idle()
    shoot("int-01-import-nothing-saved")
    for (value in c("alignment", "model", "results", "enrichment", "record")) {
        tab(value)
        shoot(paste0("int-02-", value, "-not-ready"))
    }
    folders <- list.dirs(root)
    integration <- folders[basename(folders) == "integration" & !grepl("/(results|scripts)/", folders)]
    note("folder", integration)
    target <- integration[[1L]]
    for (omic in list.dirs(corpus, recursive = FALSE)) {
        dir.create(file.path(target, basename(omic)), showWarnings = FALSE, recursive = TRUE)
        file.copy(list.files(omic, full.names = TRUE), file.path(target, basename(omic)), overwrite = TRUE)
    }
    tab("import")
    press("integration-import-rescan")
    shoot("int-03-import-ready")
    press("integration-import-commit")
    shoot("int-04-import-done")
    tab("alignment")
    shoot("int-05-alignment-ready")
    press("integration-alignment-confirm")
    shoot("int-06-alignment-done")
    tab("model")
    shoot("int-07-model-ready")
    press("integration-model-run")
    shoot("int-08-model-done")
    tab("results")
    Sys.sleep(20)
    shoot("int-09-results-ready")
    press("integration-results-save")
    Sys.sleep(20)
    shoot("int-10-results-done")
    for (section in c("groups", "top", "correlation", "files")) {
        driver$run_js(sprintf("var e = document.querySelector('[id$=section_%s]'); if (e) e.scrollIntoView()", section))
        Sys.sleep(3)
        driver$get_screenshot(file.path(out, paste0("int-10-results-section-", section, "-light.png")), selector = "viewport")
    }
    tryShoot({
        driver$run_js("var e = document.querySelector('[data-testid=\"integration-results-param-top_features\"] input'); e.value = 0; $(e).trigger('change')")
        idle()
        driver$run_js("document.querySelector('[id$=section_top]').scrollIntoView()")
        Sys.sleep(2)
        driver$get_screenshot(file.path(out, "int-11-results-number-refused-light.png"), selector = "viewport")
        driver$run_js("var e = document.querySelector('[data-testid=\"integration-results-param-top_features\"] input'); e.value = 10; $(e).trigger('change')")
    })
    tab("enrichment")
    shoot("int-12-enrichment-ready")
    tab("record")
    shoot("int-13-record-ready")
    press("integration-record-save")
    Sys.sleep(20)
    shoot("int-14-record-done")
    tryShoot({
        tab("alignment")
        driver$run_js(paste0("var d = document.querySelectorAll('.integration-page .tab-pane.active details'); ",
            "d.forEach(function(x) { x.open = true; })"))
        idle()
        note("alignment inputs", js(paste0("Array.from(document.querySelectorAll('.integration-page .tab-pane.active input'))",
            ".map(function(x) { return x.type + ':' + x.name + '=' + x.value + (x.checked ? '*' : ''); }).join(' | ')")))
        driver$run_js(paste0("var r = Array.from(document.querySelectorAll('.integration-page .tab-pane.active input[type=radio]'))",
            ".filter(function(x) { return !x.checked; })[0]; if (r) r.click()"))
        idle()
        press("integration-alignment-confirm")
        shoot("int-15-alignment-changed")
        tab("results")
        shoot("int-16-results-out-of-date")
        tab("record")
        shoot("int-17-record-out-of-date")
    })
    expect_true(file.exists(file.path(out, "int-14-record-done-light.png")))
    expect_next_line_made(driver)
})
