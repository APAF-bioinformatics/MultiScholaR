# KIT-438 L0, the lifecycle check of the interactive co- and anti-regulation view, on a runner (synthetic inputs; no data set is read).
# Usage (package root, package installed): Rscript l0.R <out dir> [parts]; parts: "step6" (the stage B timing alone), "browser"
# (steps 1 to 5), "shots" (step 7, the restyle screenshots only), or "all" (default).
#   1. records whether the headless browser gives a WebGL context;
#   2. draws a 50-pair grid on the SVG path through the module, drives one real mouse click and reads the details panel;
#   3. asserts that a refusal renders its sentence and no figure;
#   4. times the SVG path on the ladder 500 / 1,000 / 2,000 pairs;
#   5. if a WebGL context exists, times the WebGL path on the ladder 5,000 / 10,000 / 20,000 pairs;
#   7. (KIT-438 restyle) screenshots of the tab: in the plain page of steps 2 and 3 (the same shell as the screenshot of the run before the
#      restyle) and in a shinydashboard page with the Sample Matching tab's UI beside it (the app's own look); also records the
#      fold-ins R438-01 (grid and table widgets inside the test-id div) and R438-02 (the first comparison is selected).
#   6. times integrationCoregulationPairingOf() once and integrationCoregulation(pairing =) on a generated input of the design size
#      (20,000 pairs outside the centre; 60,000 RNA features, 26,000 protein groups), median of 3: the Apply rule is decided from the call.
# Timing: from the output's invalidation to the resolution of the Plotly.react (or newPlot) promise in the page (performance.now()), each size 3 times, median.
# Every result is written to <out>/l0-results.tsv as it is obtained, so that a later failure keeps the earlier ones.
arguments <- commandArgs(trailingOnly = TRUE)
out <- if (length(arguments)) arguments[[1L]] else "out-kit438-l0"
parts <- if (length(arguments) > 1L) arguments[[2L]] else "all"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = FALSE))
source("tests/testthat/helper-kit436-coregulation.R")
`%||%` <- function(a, b) if (is.null(a)) b else a

rows <- list()
record <- function(step, item, value) {
    cat(sprintf("[step %s] %s: %s\n", step, item, paste(value, collapse = " ")))
    rows[[length(rows) + 1L]] <<- data.frame(step = as.character(step), item = item, value = paste(value, collapse = " "), stringsAsFactors = FALSE)
    utils::write.table(do.call(rbind, rows), file.path(out, "l0-results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
last_app <- NULL
attempt <- function(step, expr) tryCatch(expr, error = function(error) {
    record(step, "instrument_error", gsub("[\t\n]+", " ", conditionMessage(error)))
    if (!is.null(last_app)) tryCatch({
        logs <- utils::tail(last_app$get_logs(), 25L)
        record(step, "app_log_tail", gsub("[\t\n]+", " ", paste(logs$location, logs$level, substr(logs$message, 1L, 200L), collapse = " || ")))
        record(step, "page_busy", last_app$get_js("document.documentElement.classList.contains('shiny-busy')"))
    }, error = function(inner) record(step, "app_log_tail", conditionMessage(inner)))
    if (!is.null(last_app)) try(last_app$stop(), silent = TRUE)
})

# ---- the generated layers: `n_pairs` genes paired one to one (the first `n_out` with a call in at least one layer), `extra` features
# in each layer that have no partner.
l0Layers <- function(n_pairs, n_out, extra_rna = 0L, extra_protein = 0L, seed = 438L) {
    i <- 100L + seq_len(n_pairs)
    states <- names(K436_STATES)[names(K436_STATES) != "none"]
    withr::with_seed(seed, {
        kind <- c(rep(states, length.out = n_out), rep("none", n_pairs - n_out))
        magnitude <- stats::runif(n_pairs, 0.5, 3)
    })
    spec <- data.frame(i = i, kind = kind, stringsAsFactors = FALSE)
    spec$rna_state <- vapply(kind, function(k) K436_STATES[[k]][[1L]], "")
    spec$protein_state <- vapply(kind, function(k) K436_STATES[[k]][[2L]], "")
    fold <- function(state, size, j) ifelse(state == "up", size, ifelse(state == "down", -size, 0.05 * ifelse(j %% 2L == 0L, 1, -1)))
    spec$rna_fc <- fold(spec$rna_state, magnitude, i)
    spec$protein_fc <- fold(spec$protein_state, magnitude / 2, i)
    spec$rna_padj <- ifelse(spec$rna_state == "none", 0.5, 0.001)
    spec$protein_padj <- ifelse(spec$protein_state == "none", 0.5, 0.002)
    rna <- data.frame(feature_id = sprintf("rna%03d", i), SymbolX = sprintf("GENE%02d", i), locus_tag = NA_character_,
        reference_accession_used = NA_character_, map_status = NA_character_, stringsAsFactors = FALSE)
    protein <- data.frame(feature_id = sprintf("Q%05d", i), gene_names = tolower(sprintf("gene%02d SYN%02d", i, i)),
        group_gene_names = tolower(sprintf("gene%02d SYN%02d", i, i)), reference_accession_used = NA_character_, reference_gene = NA_character_,
        locus_tag = NA_character_, map_status = NA_character_, stringsAsFactors = FALSE)
    if (extra_rna > 0L) rna <- rbind(rna, data.frame(feature_id = sprintf("rnaX%05d", seq_len(extra_rna)), SymbolX = sprintf("XGENE%05d", seq_len(extra_rna)),
        locus_tag = NA_character_, reference_accession_used = NA_character_, map_status = NA_character_, stringsAsFactors = FALSE))
    if (extra_protein > 0L) protein <- rbind(protein, data.frame(feature_id = sprintf("QX%05d", seq_len(extra_protein)),
        gene_names = sprintf("xprot%05d", seq_len(extra_protein)), group_gene_names = sprintf("xprot%05d", seq_len(extra_protein)),
        reference_accession_used = NA_character_, reference_gene = NA_character_, locus_tag = NA_character_, map_status = NA_character_,
        stringsAsFactors = FALSE))
    rna$display_name <- paste0("disp_", rna$feature_id)
    protein$display_name <- sub(" .*$", "", protein$gene_names)
    protein$uniprot_accession <- sub("-[0-9]+$", "", sub(";.*$", "", protein$feature_id))
    rna <- rna[c("feature_id", "display_name", "SymbolX", "locus_tag", "reference_accession_used", "map_status")]
    protein <- protein[c("feature_id", "display_name", "uniprot_accession", "gene_names", "group_gene_names", "reference_accession_used",
        "reference_gene", "locus_tag", "map_status")]
    features <- list(rna = rna, protein = protein, spec = spec)
    list(rna = k436Layer("rna", features), protein = k436Layer("protein", features))
}

# ---- step 6: stage B at the design size.
step6 <- function() {
    n_pairs <- 25000L
    n_out <- 20000L
    built <- system.time(layers <- l0Layers(n_pairs, n_out, extra_rna = 35000L, extra_protein = 1000L))[["elapsed"]]
    record(6, "generated", sprintf("%d pairs (%d outside the centre), %d RNA features, %d protein groups, built in %.1f s", n_pairs, n_out,
        nrow(layers$rna$features), nrow(layers$protein$features), built))
    build <- unname(system.time(pairing <- integrationCoregulationPairingOf(layers))[["elapsed"]])
    record(6, "pairing_build_seconds", sprintf("%.2f", build))
    seconds <- numeric(3L)
    result <- NULL
    for (k in seq_along(seconds)) seconds[[k]] <- unname(system.time(result <- integrationCoregulation(layers, pairing = pairing))[["elapsed"]])
    record(6, "call_seconds_runs", sprintf("%.3f", seconds))
    record(6, "call_median_seconds", sprintf("%.3f", stats::median(seconds)))
    record(6, "tested_pairs", result$settings$tested_pairs)
    outside <- sum(result$pairs$tested & result$pairs$cell != "rna_none_protein_none")
    record(6, "pairs_outside_centre", outside)
    record(6, "apply_rule", if (stats::median(seconds) > 2) "Apply (the median call exceeds 2 s)" else "immediate (the median call is within 2 s)")
    texts <- integrationGuiTexts()
    extra <- c(layout = system.time(layout <- integrationCoregulationLayoutOf(result, webgl = TRUE, centre_open = FALSE))[["elapsed"]],
        table = system.time(integrationCoregulationTable(result, layers, texts))[["elapsed"]],
        figure = system.time(integrationCoregulationFigure(layout, result, texts))[["elapsed"]],
        summary = system.time(integrationCoregulationSummaryUi(result, texts))[["elapsed"]])
    record(6, "other_work_seconds (layout, table, figure, summary; not decisive)", sprintf("%s %.2f", names(extra), extra))
}

# ---- steps 1 to 5: the browser.
appDir <- function(code) {
    dir <- tempfile("kit438-l0-app-")
    dir.create(dir)
    root <- normalizePath(".")
    writeLines(c("options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)",
        sprintf("suppressMessages(pkgload::load_all(%s, export_all = TRUE, helpers = FALSE, quiet = TRUE))", deparse(root)),
        sprintf("source(%s)", deparse(file.path(root, "tests", "testthat", "helper-kit436-coregulation.R"))), code), file.path(dir, "app.R"))
    dir
}
GRID_READY <- paste0("(function(id){var el=document.getElementById(id);if(!el)return false;var gd=el._fullLayout?el:el.querySelector('.js-plotly-plot');",
    "return !!(gd&&gd._fullLayout&&gd._fullLayout.xaxis3&&gd.data&&gd.data.length>0);})")

main_app_code <- function(root_a, root_b) {
    source_lines <- deparse(l0Layers)
    c(paste0("l0Layers <- ", source_lines[[1L]]), source_lines[-1L], "layers <- l0Layers(50L, 40L)",
        sprintf("shown <- k436CoregulationImport(%s, layers, env = new.env())", deparse(root_a)),
        "refused_layers <- layers",
        "refused_layers$protein <- k436Layer('protein', comparison = list(name = 'A_vs_B', expression = 'groupA-groupB'))",
        sprintf("refused <- k436CoregulationImport(%s, refused_layers, env = new.env())", deparse(root_b)),
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), mod_integration_coregulation_ui('co'), mod_integration_coregulation_ui('refused'))",
        "server <- function(input, output, session) {",
        "    make <- function(manager) {",
        "        bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
        "        bus$state_manager <- manager",
        "        bus$integration_import <- list(imported = TRUE)",
        "        bus",
        "    }",
        "    mod_integration_coregulation_server('co', make(shown$manager), list())",
        "    mod_integration_coregulation_server('refused', make(refused$manager), list())",
        "}",
        "shiny::shinyApp(ui, server)")
}
pixel <- function(app, id, axis, x, y) {
    code <- sprintf(paste0("(function(){var el=document.getElementById('%s');var gd=el._fullLayout?el:el.querySelector('.js-plotly-plot');",
        "gd.scrollIntoView({block:'center'});var b=gd.getBoundingClientRect();var xa=gd._fullLayout.xaxis%s,ya=gd._fullLayout.yaxis%s;",
        "return [b.left+xa._offset+xa.d2p(%s), b.top+ya._offset+ya.d2p(%s)];})()"), id, axis, axis, x, y)
    as.numeric(unlist(app$get_js(code)))
}
click <- function(app, position) {
    chrome <- app$get_chromote_session()
    chrome$Input$dispatchMouseEvent(type = "mouseMoved", x = position[[1L]], y = position[[2L]])
    Sys.sleep(0.5)
    chrome$Input$dispatchMouseEvent(type = "mousePressed", x = position[[1L]], y = position[[2L]], button = "left", clickCount = 1L)
    chrome$Input$dispatchMouseEvent(type = "mouseReleased", x = position[[1L]], y = position[[2L]], button = "left", clickCount = 1L)
}

step_browser_click <- function() {
    root_a <- tempfile("l0-a-")
    root_b <- tempfile("l0-b-")
    dir.create(root_a)
    dir.create(root_b)
    dir <- appDir(main_app_code(root_a, root_b))
    app <- shinytest2::AppDriver$new(app_dir = dir, name = "kit438-l0", load_timeout = 300000L, timeout = 90000L, width = 1440L, height = 1100L, wait = FALSE)
    last_app <<- app
    record(1, "chrome", tryCatch(chromote::find_chrome(), error = function(error) "not found"))
    record(1, "user_agent", app$get_js("navigator.userAgent"))
    webgl <- isTRUE(app$get_js("(function(){var c=document.createElement('canvas');return !!(c.getContext('webgl')||c.getContext('experimental-webgl'));})()"))
    record(1, "webgl_context", webgl)
    app$wait_for_js(sprintf("%s('co-grid')", GRID_READY), timeout = 180000L)
    record(2, "grid_rendered", TRUE)
    record(2, "trace_type_at_50_pairs", app$get_js("(function(){var el=document.getElementById('co-grid');var gd=el._fullLayout?el:el.querySelector('.js-plotly-plot');return gd.data[0].type;})()"))
    layers <- l0Layers(50L, 40L)
    result <- integrationCoregulation(layers)
    pair <- result$pairs[result$pairs$cell == "rna_up_protein_up" & result$pairs$rank == 1L, ]
    position <- pixel(app, "co-grid", 3L, 1, 0.5)
    record(2, "click_pixel", sprintf("%.1f %.1f", position[[1L]], position[[2L]]))
    click(app, position)
    arrived <- tryCatch({
        app$wait_for_js(sprintf("document.querySelector('#co-details').innerText.indexOf('%s')>=0", pair$protein_id), timeout = 30000L)
        TRUE
    }, error = function(error) FALSE)
    details <- app$get_js("document.querySelector('#co-details').innerText")
    record(2, "click_filled_details", arrived)
    record(2, "details_text", gsub("[\t\r\n]+", " | ", details))
    selected <- app$get_js("Shiny.shinyapp.$inputValues['co-table_rows_selected']")
    record(2, "table_rows_selected", paste(unlist(selected), collapse = ","))
    app$get_screenshot(file.path(out, "kit438-l0-click.png"))
    # Step 3: the refused instance shows its sentence and no figure.
    sentence <- app$get_js("document.getElementById('refused-status').innerText")
    record(3, "refusal_text", gsub("[\t\r\n]+", " | ", sentence))
    record(3, "refusal_has_sentence", grepl("No comparison is the same in both omics", sentence, fixed = TRUE))
    on.exit(app$stop(), add = TRUE)
    record(3, "refusal_has_no_figure", isTRUE(app$get_js("(function(){var el=document.getElementById('refused-grid');return !(el&&(el._fullLayout||el.querySelector('.js-plotly-plot')));})()")))
    webgl
}

# ---- steps 4 and 5: the timing ladders on a render-only harness (the figure is built by the module's own functions).
step_ladders <- function(webgl) {
    code <- c("fake <- function(n) {",
        "    cells <- integrationCoregulationCells()",
        "    cells <- cells[cells$cell != 'rna_none_protein_none', ]",
        "    k <- rep(seq_len(nrow(cells)), length.out = n)",
        "    withr::with_seed(438L, f <- stats::runif(2L * n, -3, 3))",
        "    pairs <- data.frame(pair_id = sprintf('p%06d', seq_len(n)), gene_key = sprintf('g%06d', seq_len(n)), cell = cells$cell[k],",
        "        tested = TRUE, kept = TRUE, rna_id = sprintf('r%06d', seq_len(n)), rna_name = NA_character_, protein_id = sprintf('q%06d', seq_len(n)),",
        "        protein_names = NA_character_, rna_log2fc = f[seq_len(n)], protein_log2fc = f[n + seq_len(n)], rna_padj = 0.01, protein_padj = 0.01,",
        "        rna_called = cells$rna[k] != 'none', protein_called = cells$protein[k] != 'none', stringsAsFactors = FALSE)",
        "    pairs$rank <- stats::ave(seq_len(n), pairs$cell, FUN = seq_along)",
        "    list(pairs = pairs, settings = list(colour_limit = 3))",
        "}",
        "ui <- shiny::fluidPage(shinyjs::useShinyjs(), plotly::plotlyOutput('grid', height = '900px'))",
        "server <- function(input, output, session) {",
        "    output$grid <- plotly::renderPlotly({",
        "        run <- input$run",
        "        shiny::req(run)",
        "        result <- fake(run$size)",
        "        layout <- integrationCoregulationLayoutOf(result, webgl = isTRUE(run$webgl), centre_open = FALSE)",
        "        integrationCoregulationFigure(layout, result, integrationGuiTexts(), source = 'ladder')",
        "    })",
        "}",
        "shiny::shinyApp(ui, server)")
    app <- shinytest2::AppDriver$new(app_dir = appDir(code), name = "kit438-l0-ladder", load_timeout = 300000L, timeout = 120000L,
        width = 1440L, height = 1100L)
    on.exit(app$stop(), add = TRUE)
    webgl <- isTRUE(app$get_js("(function(){var c=document.createElement('canvas');return !!(c.getContext('webgl')||c.getContext('experimental-webgl'));})()"))
    record(5, "webgl_context_of_the_ladder_page", webgl)
    app$run_js("Shiny.setInputValue('run',{size:50,webgl:false,k:0},{priority:'event'})")
    app$wait_for_js(sprintf("%s('grid')", GRID_READY), timeout = 180000L)
    app$run_js(paste0("['react','newPlot'].forEach(function(m){var o=Plotly[m];Plotly[m]=function(){var p=o.apply(this,arguments);",
        "if(p&&p.then)p.then(function(){if(window.__t1===null)window.__t1=performance.now();});return p;};});"))
    ladder <- function(step, sizes, gl) {
        for (size in sizes) {
            seconds <- numeric(3L)
            for (k in 1:3) {
                # t0 is the invalidation; t1 is when Plotly.react (or newPlot) resolves for the figure the server then sends (the promise
                # is patched once, below, so a re-created graph div does not matter).
                app$run_js(sprintf("window.__t1=null;window.__t0=performance.now();Shiny.setInputValue('run',{size:%d,webgl:%s,k:%d},{priority:'event'});",
                    size, tolower(as.character(gl)), k))
                app$wait_for_js("window.__t1!==null", timeout = 100000L)
                seconds[[k]] <- app$get_js("window.__t1-window.__t0") / 1000
            }
            record(step, sprintf("%s_%d_seconds_runs", if (gl) "webgl" else "svg", size), sprintf("%.3f", seconds))
            record(step, sprintf("%s_%d_median_seconds", if (gl) "webgl" else "svg", size), sprintf("%.3f", stats::median(seconds)))
        }
    }
    ladder(4, c(500L, 1000L, 2000L), FALSE)
    if (isTRUE(webgl)) ladder(5, c(5000L, 10000L, 20000L), TRUE) else record(5, "webgl_ladder", "not measured on a runner: the browser gives no WebGL context")
}

# ---- step 7: the restyle's screenshots.
step_shots <- function() {
    # One store root per shell (a store root holds one import: reusing it gave "DIA state head already exists", run 49873102849).
    code_of <- function(root_a, n_pairs = 50L, n_out = 40L) c(
        {lines <- deparse(l0Layers); c(paste0("l0Layers <- ", lines[[1L]]), lines[-1L])},
        sprintf("layers <- l0Layers(%dL, %dL)", n_pairs, n_out),
        sprintf("shown <- k436CoregulationImport(%s, layers, env = new.env())", deparse(root_a)),
        "bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
        "bus$state_manager <- shown$manager",
        "bus$integration_import <- list(imported = TRUE)",
        "empty <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))",
        "plain <- identical(Sys.getenv('L0_SHELL'), 'plain')",
        "body <- shiny::tagList(shinyjs::useShinyjs(), shiny::tabsetPanel(type = 'pills',",
        "    shiny::tabPanel('Sample Matching', shiny::div(mod_integration_alignment_ui('al'))),",
        "    shiny::tabPanel('Co- and anti-regulation', mod_integration_coregulation_ui('co'))))",
        "ui <- if (plain) shiny::fluidPage(shinyjs::useShinyjs(), mod_integration_coregulation_ui('co')) else",
        "    shinydashboard::dashboardPage(shinydashboard::dashboardHeader(title = 'MultiScholaR'),",
        "        shinydashboard::dashboardSidebar(disable = TRUE), shinydashboard::dashboardBody(body))",
        "server <- function(input, output, session) {",
        "    mod_integration_coregulation_server('co', bus, list())",
        "    mod_integration_alignment_server('al', empty, list())",
        "}",
        "shiny::shinyApp(ui, server)")
    shoot <- function(shell, file, n_pairs = 50L, n_out = 40L, crowded = FALSE, tab_shot = FALSE) {
        withr::local_envvar(L0_SHELL = shell)
        root_a <- tempfile(paste0("l0s-", shell, "-"))
        dir.create(root_a)
        app <- shinytest2::AppDriver$new(app_dir = appDir(code_of(root_a, n_pairs, n_out)), name = paste0("kit438-l0-", shell), load_timeout = 300000L, timeout = 90000L,
            width = 1440L, height = 1100L, wait = FALSE)
        last_app <<- app
        on.exit(app$stop(), add = TRUE)
        if (identical(shell, "dashboard")) {
            # The pills open on the first tab (as the integration shell does); the screenshot of the alignment tab, then the view's tab.
            Sys.sleep(8)
            if (tab_shot) app$get_screenshot(file.path(out, "kit438-l0-sample-matching-tab.png"))
            app$run_js("var a=document.querySelectorAll('.nav-pills a');a[a.length-1].click();")
        }
        app$wait_for_js(sprintf("%s('co-grid')", GRID_READY), timeout = 180000L)
        record(7, paste0(shell, if (crowded) "_crowded" else "", "_grid_rendered"), TRUE)
        record(7, paste0(shell, if (crowded) "_crowded" else "", "_figure_height_px"), app$get_js(
            "(function(){var el=document.getElementById('co-grid');var gd=el._fullLayout?el:el.querySelector('.js-plotly-plot');return Math.round(gd.getBoundingClientRect().height);})()"))
        if (crowded) {
            app$get_screenshot(file.path(out, file))
            return(invisible())
        }
        record(7, paste0(shell, "_R438_02_first_comparison_selected"), app$get_js("(function(){var v=Shiny.shinyapp.$inputValues['co-comparison'];return !!(v&&v.length>0);})()"))
        record(7, paste0(shell, "_R438_01_widgets_inside_testid_div"), app$get_js(paste0("(function(){var g=document.querySelector('[data-testid=\"integration-coregulation-grid\"]');",
            "var t=document.querySelector('[data-testid=\"integration-coregulation-table\"]');return !!(g&&g.querySelector('#co-grid')&&t&&t.querySelector('#co-table'));})()")))
        position <- pixel(app, "co-grid", 3L, 1, 0.5)
        click(app, position)
        pair <- integrationCoregulation(l0Layers(50L, 40L))$pairs
        pair <- pair[pair$cell == "rna_up_protein_up" & pair$rank == 1L, ]
        arrived <- tryCatch({
            app$wait_for_js(sprintf("document.querySelector('#co-details').innerText.indexOf('%s')>=0", pair$protein_id), timeout = 30000L)
            TRUE
        }, error = function(error) FALSE)
        record(7, paste0(shell, "_click_filled_details"), arrived)
        app$get_screenshot(file.path(out, file))
    }
    shoot("plain", "kit438-l0-after-plain.png")
    shoot("dashboard", "kit438-l0-after-dashboard.png", tab_shot = TRUE)
    # The crowded case: 100 genes in each of the eight cells outside the centre (and 50 in the centre, collapsed).
    shoot("dashboard", "kit438-l0-after-crowded-100.png", n_pairs = 850L, n_out = 800L, crowded = TRUE)
}

if (parts %in% c("step6", "all")) attempt(6, step6())
if (parts %in% c("browser", "all")) {
    if (!(requireNamespace("shinytest2", quietly = TRUE) && requireNamespace("chromote", quietly = TRUE))) {
        record(1, "browser", "shinytest2 or chromote is not installed: steps 1 to 5 have no result")
    } else {
        webgl <- NULL
        attempt(2, webgl <- step_browser_click())
        attempt(4, step_ladders(webgl))
    }
}
if (parts %in% c("shots")) {
    if (!(requireNamespace("shinytest2", quietly = TRUE) && requireNamespace("chromote", quietly = TRUE))) {
        record(7, "browser", "shinytest2 or chromote is not installed: step 7 has no result")
    } else attempt(7, step_shots())
}
cat("l0 done\n")
