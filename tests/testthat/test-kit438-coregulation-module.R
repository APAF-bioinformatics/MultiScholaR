# KIT-438 (stage C of KIT-436): the co- and anti-regulation tab of the integration workflow. Synthetic fixture:
# helper-kit436-coregulation.R (the by-hand cells of KIT-436 D10). Every block opens with an `exists()` expectation on the new
# function it calls and returns when it fails (so on the base the failure is the assertion, never a later error). The
# tab exists only with the option `MultiScholaR.coregulation_view`, set by the blocks that need it.

k438Result <- function(...) integrationCoregulation(k436CoregulationLayers(), ...)

k438Missing <- function(name) {
    found <- exists(name, mode = "function")
    if (!found) expect_true(FALSE, label = paste(name, "exists"))
    !found
}

# The bus as the integration shell builds it (the option decides whether the tab is in it).
k438Bus <- function(manager = NULL) {
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    if (!is.null(manager)) shiny::isolate({
        bus$state_manager <- manager
        bus$integration_import <- list(imported = TRUE)
    })
    bus
}

k438Recorder <- function() {
    calls <- list()
    list(fn = function(...) {
        calls[[length(calls) + 1L]] <<- list(...)
        invisible(NULL)
    }, calls = function() calls)
}

# The module's injectable arguments for a test: the click source, no JavaScript, recorders for what goes to the browser.
k438Args <- function(bus, clicked = shiny::reactiveVal(NULL), recorders = list(mark = k438Recorder(), select = k438Recorder(),
    toggle = k438Recorder(), probe = k438Recorder()), progress = function(expr, ...) expr, ...) {
    list(workflow_data = bus, paths = list(), click = function(source) clicked(), probe = recorders$probe$fn,
        mark = function(session, shapes) recorders$mark$fn(shapes), select_row = function(session, index) recorders$select$fn(index),
        toggle = function(id, enabled) recorders$toggle$fn(id, enabled), renderPlotlyFn = function(expr, ...) shiny::renderText("grid"),
        withProgressFn = progress, search_delay = 1, ...)
}

# A result with `sizes` pairs in each of the nine cells (every pair tested, called in the layers the cell names), for the
# drawing's size rules; only what the layout reads.
k438FakeResult <- function(sizes) {
    cells <- integrationCoregulationCells()
    pairs <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
        n <- sizes[[i]]
        if (!n) return(NULL)
        data.frame(pair_id = sprintf("c%d_%05d", i, seq_len(n)), gene_key = sprintf("g%d_%05d", i, seq_len(n)), cell = cells$cell[[i]],
            rank = seq_len(n), tested = TRUE, kept = TRUE, rna_id = sprintf("r%d_%05d", i, seq_len(n)), rna_name = NA_character_,
            protein_id = sprintf("p%d_%05d", i, seq_len(n)), protein_names = NA_character_,
            rna_log2fc = rep(c(-1, 1), length.out = n), protein_log2fc = rep(c(1, -1), length.out = n), rna_padj = 0.01,
            protein_padj = 0.01, rna_called = cells$rna[[i]] != "none", protein_called = cells$protein[[i]] != "none",
            stringsAsFactors = FALSE)
    }))
    list(pairs = pairs, settings = list(colour_limit = 2))
}

k438Built <- function(layout, result, ...) plotly::plotly_build(integrationCoregulationFigure(layout, result, integrationGuiTexts(), ...))$x$data

k438Html <- function(tag) as.character(htmltools::renderTags(tag)$html)

# The colours of a built colour scale, whatever form plotly gives it.
k438Scale <- function(scale) {
    if (is.data.frame(scale)) return(as.character(scale[[2L]]))
    if (is.matrix(scale)) return(as.character(scale[, 2L]))
    vapply(scale, function(x) as.character(x[[2L]]), "")
}

test_that("KIT-438 C1a: with the tab present the six earlier tabs' statuses go through the chain as before", {
    if (k438Missing("integrationCoregulationViewEnabled")) return(invisible())
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    config <- integrationGuiConfig()
    keys <- vapply(config$shell$tabs, `[[`, "", "status_key")
    expect_identical(keys, c("integration_import", "integration_alignment", "integration_model", "integration_results",
        "integration_enrichment", "integration_record", "integration_coregulation"))
    expect_true("integration_coregulation" %in% names(config$shell$bus))
    testthat::skip_if_not(dir.exists(testthat::test_path("..", "testdata", "integration", "corpus")), "the tier-1 corpus is not present")
    root <- withr::local_tempdir()
    paths <- list(base_dir = root, integration_dir = file.path(root, "integration"), source_dir = file.path(root, "scripts", "integration"),
        results_dir = file.path(root, "results", "integration"), multiomic_inputs_dir = file.path(root, "results", "integration", "multiomic_inputs"))
    dir.create(paths$integration_dir, recursive = TRUE)
    dir.create(paths$source_dir, recursive = TRUE)
    shiny::testServer(mod_integration_server, args = list(project_dirs = list(integration = paths), omic_type = "integration",
        experiment_label = "kit438"), {
        session$flushReact()
        bus <- session$returned
        expect_identical(bus$tab_status[keys[1:6]], list(integration_import = "pending", integration_alignment = "disabled",
            integration_model = "disabled", integration_results = "disabled", integration_enrichment = "disabled",
            integration_record = "disabled"))
        step <- function(key) {
            status <- bus$tab_status
            status[[key]] <- "complete"
            bus$tab_status <- status
            session$flushReact()
        }
        step("integration_import")
        step("integration_alignment")
        expect_identical(bus$tab_status$integration_model, "pending")
        step("integration_model")
        expect_identical(bus$tab_status$integration_results, "pending")
        expect_identical(bus$tab_status$integration_record, "disabled")
        step("integration_results")
        expect_identical(bus$tab_status$integration_record, "pending")
        expect_identical(bus$tab_status$integration_enrichment, "pending")
    })
})

test_that("KIT-438 C1b: the new tab is disabled before an import, pending at an import and again after another, and stays pending", {
    if (k438Missing("integrationCoregulationViewEnabled")) return(invisible())
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    bus <- k438Bus()
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus), {
        session$flushReact()
        expect_identical(bus$tab_status$integration_coregulation, "disabled")
        commit <- function() {
            bus$integration_import <- list(imported = TRUE, at = Sys.time())
            bus$tab_status <- integrationImportStatus(bus$tab_status)
            session$flushReact()
        }
        commit()
        expect_identical(bus$tab_status$integration_coregulation, "pending")
        expect_identical(bus$tab_status$integration_alignment, "pending")
        expect_identical(bus$tab_status$integration_model, "disabled")
        # The later steps complete: the view stays open.
        for (key in c("integration_alignment", "integration_model", "integration_results", "integration_record")) {
            status <- bus$tab_status
            status[[key]] <- "complete"
            bus$tab_status <- status
            session$flushReact()
        }
        expect_identical(bus$tab_status$integration_coregulation, "pending")
        # A new import resets every later tab, then reopens this one.
        commit()
        expect_identical(bus$tab_status$integration_coregulation, "pending")
        expect_identical(bus$tab_status$integration_model, "disabled")
        expect_identical(bus$tab_status$integration_record, "disabled")
    })
})

test_that("KIT-438 C2 (guard): with the option unset the shell, the bus and the Results sentence are as before", {
    if (k438Missing("integrationCoregulationViewEnabled")) return(invisible())
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = NULL)
    expect_false(integrationCoregulationViewEnabled())
    config <- integrationGuiConfig()
    expect_identical(vapply(config$shell$tabs, `[[`, "", "status_key"), c("integration_import", "integration_alignment",
        "integration_model", "integration_results", "integration_enrichment", "integration_record"))
    expect_false("integration_coregulation" %in% names(config$shell$bus))
    expect_false("integration_coregulation" %in% names(omicWorkflowInitialBus(config$shell)$tab_status))
    concordance <- list(n = 12L, groups = c("A", "B"), pearson = 0.5, spearman = 0.4, same_sign = 0.7, low = FALSE)
    texts <- integrationGuiTexts()
    expect_identical(integrationCoregulationConcordanceLines(concordance, NULL, texts), integrationConcordanceText(concordance, texts))
    withr::local_options(MultiScholaR.coregulation_view = TRUE)
    expect_true(integrationCoregulationViewEnabled())
})

test_that("KIT-438 C3: the figure holds two markers per tested pair, with the symbol, colour and position of the by-hand oracle", {
    if (k438Missing("integrationCoregulationFigure")) return(invisible())
    result <- k438Result()
    limit <- result$settings$colour_limit
    layout <- integrationCoregulationLayoutOf(result, webgl = FALSE, centre_open = TRUE)
    traces <- k438Built(layout, result, source = "s")
    texts <- integrationGuiTexts()
    marker_traces <- Filter(function(trace) length(trace$x) > 0L, traces)
    expect_identical(sum(vapply(marker_traces, function(trace) length(trace$x), integer(1))), 2L * as.integer(result$settings$tested_pairs))
    # Gene 8 is the strongest of the cell "both higher" (the cell's order is the weaker layer's fold change, decreasing): the
    # first glyph, column 1 of row 1: RNA at y = 0.5, protein at y = -0.5.
    pair <- result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(8L)]
    expect_identical(result$pairs$cell[result$pairs$pair_id == pair], "rna_up_protein_up")
    for (layer in c("rna", "protein")) {
        trace <- Filter(function(trace) identical(trace$name, texts[[paste0("cor_layer_", layer)]]) && pair %in% unlist(trace$customdata),
            marker_traces)[[1L]]
        at <- match(pair, unlist(trace$customdata))
        expect_identical(as.numeric(trace$x[[at]]), 1)
        expect_identical(as.numeric(trace$y[[at]]), if (identical(layer, "rna")) 0.5 else -0.5)
        expect_identical(as.character(trace$marker$symbol[[at]]), "circle")
        fold <- result$pairs[[paste0(layer, "_log2fc")]][result$pairs$pair_id == pair]
        expect_equal(as.numeric(trace$marker$color[[at]]), pmin(pmax(fold, -limit), limit))
        expect_equal(as.numeric(trace$marker$cmin), -limit)
        expect_equal(as.numeric(trace$marker$cmax), limit)
    }
    # A glyph whose layer is not called is a square: gene 20 is called in protein only.
    weak <- result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(20L)]
    trace <- Filter(function(trace) identical(trace$name, texts[["cor_layer_rna"]]) && weak %in% unlist(trace$customdata), marker_traces)[[1L]]
    expect_identical(as.character(trace$marker$symbol[[match(weak, unlist(trace$customdata))]]), "square")
    # The colour scale is ColorBrewer's RdBu reversed, over [-L, L]; one colour bar only.
    scale_trace <- marker_traces[[1L]]
    expect_identical(k438Scale(scale_trace$marker$colorscale), rev(RColorBrewer::brewer.pal(11L, "RdBu")))
    expect_identical(sum(vapply(marker_traces, function(trace) isTRUE(trace$marker$showscale), logical(1))), 1L)
    # A pair not tested in both data sets has no marker; the centre cell is collapsed to its count until it is opened.
    untested <- result$pairs$pair_id[!result$pairs$tested]
    expect_gt(length(untested), 0L)
    expect_false(any(untested %in% unlist(lapply(marker_traces, function(trace) trace$customdata))))
    closed <- integrationCoregulationLayoutOf(result, webgl = FALSE, centre_open = FALSE)
    centre <- closed$cells[closed$cells$cell == "rna_none_protein_none", ]
    expect_true(centre$collapsed)
    expect_identical(centre$drawn, 0L)
    expect_identical(centre$total, as.integer(result$counts$cells[["rna_none_protein_none"]]))
    expect_false(any(closed$glyphs$cell == "rna_none_protein_none"))
})

test_that("KIT-438 C4: the path follows the size and the WebGL context; beyond a limit the lowest ranks are undrawn and the table holds every pair", {
    if (k438Missing("integrationCoregulationPath")) return(invisible())
    expect_identical(integrationCoregulationPath(1000L, FALSE)$path, "svg")
    expect_identical(integrationCoregulationPath(50000L, FALSE)$path, "svg")
    expect_identical(integrationCoregulationPath(1500L, TRUE)$path, "svg")
    expect_identical(integrationCoregulationPath(5000L, TRUE)$path, "webgl")
    expect_identical(integrationCoregulationPath(5000L, TRUE)$limit, INTEGRATION_COREGULATION_WEBGL_LIMIT)
    expect_identical(integrationCoregulationDrawn(c(5000L, 100L, 50L), 2000L), c(1850L, 100L, 50L))
    expect_identical(integrationCoregulationDrawn(c(10L, 20L), 100L), c(10L, 20L))
    expect_lte(sum(integrationCoregulationDrawn(c(900L, 900L, 901L), 2000L)), 2000L)
    expect_identical(sum(integrationCoregulationDrawn(c(900L, 900L, 901L), 2000L)), 2000L)
    big <- k438FakeResult(c(1500L, 0L, 1500L, 0L, 0L, 0L, 1500L, 0L, 1500L))
    svg <- integrationCoregulationLayoutOf(big, webgl = FALSE)
    expect_identical(svg$path, "svg")
    expect_lte(nrow(svg$glyphs), INTEGRATION_COREGULATION_SVG_LIMIT)
    expect_identical(svg$cells$total[[1L]], 1500L)
    expect_lt(svg$cells$drawn[[1L]], 1500L)
    # The lowest-ranked pairs are the ones left out, and the cell header says so.
    in_cell <- svg$glyphs[svg$glyphs$cell == svg$cells$cell[[1L]], ]
    expect_identical(in_cell$position, seq_len(nrow(in_cell)))
    # The header is wrapped to the cell's width with <br> (VAL-1053): read as one line.
    expect_match(gsub("<br>", " ", integrationCoregulationCellHeader(svg$cells, 1L, integrationGuiTexts()), fixed = TRUE),
        sprintf("first %d of 1500 shown; all 1500 are in the table", svg$cells$drawn[[1L]]), fixed = TRUE)
    expect_identical(unique(vapply(k438Built(svg, big), function(trace) trace$type, "")), "scatter")
    gl <- integrationCoregulationLayoutOf(big, webgl = TRUE)
    expect_identical(gl$path, "webgl")
    expect_identical(nrow(gl$glyphs), 6000L)
    expect_identical(unique(vapply(k438Built(gl, big), function(trace) trace$type, "")), "scattergl")
    # The table holds every pair whatever is drawn.
    result <- k438Result()
    table <- integrationCoregulationTable(result, k436CoregulationLayers(), integrationGuiTexts())
    expect_true(all(result$pairs$pair_id %in% table$id))
})

test_that("KIT-438 C5: a click fills the details and selects the table row; a table row selects the glyph", {
    if (k438Missing("mod_integration_coregulation_server")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    imported <- k436CoregulationImport(withr::local_tempdir())
    bus <- k438Bus(imported$manager)
    click_event <- shiny::reactiveVal(NULL)
    recorders <- list(mark = k438Recorder(), select = k438Recorder(), toggle = k438Recorder(), probe = k438Recorder())
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus, click_event, recorders), {
        session$flushReact()
        r <- session$returned
        result <- r$result()
        expect_false(inherits(result, "error"))
        expect_null(r$selected())
        pair <- result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(8L)]
        click_event(data.frame(curveNumber = 0L, pointNumber = 0L, x = 1, y = 0.5, customdata = pair, stringsAsFactors = FALSE))
        session$flushReact()
        expect_identical(r$selected(), pair)
        expect_identical(r$selected_row(), match(pair, r$table()$id))
        expect_identical(recorders$select$calls()[[length(recorders$select$calls())]][[1L]], match(pair, r$table()$id))
        details <- output$details$html
        expect_match(details, 'role="status"', fixed = TRUE)
        expect_match(details, "GENE08", ignore.case = TRUE)
        expect_match(details, k436RnaId(8L), fixed = TRUE)
        expect_match(details, k436ProteinId(8L), fixed = TRUE)
        # The glyph is outlined (in the cell's own axes) from the server, without a redraw.
        shapes <- recorders$mark$calls()[[length(recorders$mark$calls())]][[1L]]
        expect_gte(length(shapes), 1L)
        expect_true(any(vapply(shapes, function(shape) identical(shape$line$color, "#ff7f00"), logical(1))))
        # A row of the table selects its pair.
        other <- result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(3L)]
        session$setInputs(table_rows_selected = match(other, r$table()$id))
        session$flushReact()
        expect_identical(r$selected(), other)
        # The keyboard route's choice does the same.
        third <- result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(5L)]
        session$setInputs(row_choice = third)
        session$flushReact()
        expect_identical(r$selected(), third)
        # A click on something that is not a pair changes nothing.
        click_event(data.frame(customdata = "no-such-pair", stringsAsFactors = FALSE))
        session$flushReact()
        expect_identical(r$selected(), third)
    })
})

test_that("KIT-438 C7: the search is plain text over the named fields and finds features that are not drawn", {
    if (k438Missing("integrationCoregulationSearch")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    imported <- k436CoregulationImport(withr::local_tempdir())
    bus <- k438Bus(imported$manager)
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus), {
        session$flushReact()
        r <- session$returned
        result <- r$result()
        pair_of <- function(protein) result$pairs$pair_id[result$pairs$protein_id == protein]
        search <- function(text) {
            session$setInputs(search = text)
            session$elapse(500)
            session$flushReact()
        }
        # A protein accession.
        search(k436ProteinId(5L))
        expect_identical(r$matched(), pair_of(k436ProteinId(5L)))
        expect_identical(r$shown(), pair_of(k436ProteinId(5L)))
        # A gene name in another case.
        search("Gene06")
        expect_identical(r$matched(), pair_of(k436ProteinId(6L)))
        # An RNA identifier.
        search(k436RnaId(7L))
        expect_identical(r$matched(), pair_of(k436ProteinId(7L)))
        # Characters of a regular expression are text: this would match GENE05 as an expression.
        search("GENE.5")
        expect_identical(r$matched(), character())
        expect_identical(r$shown(), character())
        search("(")
        expect_identical(r$shown(), character())
        expect_match(output$search_note$html, integrationGuiTexts()[["cor_view_search_none"]], fixed = TRUE)
        # A protein group that is not drawn (its gene name belongs to two RNA features) is found, with its class as words.
        search("QH1")
        expect_identical(r$shown(), "feature:protein:QH1")
        expect_identical(r$matched(), character())
        expect_identical(r$table()$display[[2L]][match("feature:protein:QH1", r$table()$id)],
            integrationGuiTexts()[["cor_class_rna_name_not_unique"]])
        # An RNA feature measured in RNA only is found by its gene name (the manifest's column, not the display name).
        search("loner")
        expect_identical(r$shown(), "feature:rna:rnaLONE")
        # Nothing typed: no search.
        search("")
        expect_identical(r$shown(), r$table()$id)
    })
})

test_that("KIT-438 C8: the controls change the result; refusals show their sentence and no figure; the factor filter follows the model", {
    if (k438Missing("mod_integration_coregulation_server")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    texts <- integrationGuiTexts()
    imported <- k436CoregulationImport(withr::local_tempdir())
    bus <- k438Bus(imported$manager)
    recorders <- list(mark = k438Recorder(), select = k438Recorder(), toggle = k438Recorder(), probe = k438Recorder())
    model <- k436CoregulationModel()
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus, recorders = recorders,
        read_model = function(manager, trained) model), {
        session$flushReact()
        r <- session$returned
        before <- r$result()
        expect_identical(r$comparisons()$name, "B_vs_A")
        expect_false(before$settings$filter$available)
        expect_identical(before$settings$filter$reason, texts[["cor_filter_no_model"]])
        expect_false(recorders$toggle$calls()[[length(recorders$toggle$calls())]][[2L]])
        expect_match(output$filter_note$html, texts[["cor_filter_no_model"]], fixed = TRUE)
        # A stricter threshold moves genes into the centre cell and the counts follow.
        session$setInputs(alpha = 0.0005)
        session$flushReact()
        after <- r$result()
        expect_identical(after$settings$alpha, 0.0005)
        expect_gt(after$counts$cells[["rna_none_protein_none"]], before$counts$cells[["rna_none_protein_none"]])
        expect_identical(r$layout()$cells$total[r$layout()$cells$cell == "rna_none_protein_none"], as.integer(after$counts$cells[["rna_none_protein_none"]]))
        expect_match(output$summary$html, as.character(after$counts$cells[["rna_none_protein_none"]]), fixed = TRUE)
        # A threshold that is not a probability is stage B's own refusal: its sentence, no figure.
        session$setInputs(alpha = 2)
        session$flushReact()
        expect_true(inherits(r$result(), "integration_gui_refusal"))
        expect_match(output$status$html, texts[["cor_refusal_settings"]], fixed = TRUE)
        expect_null(r$layout())
        session$setInputs(alpha = NA_real_)
        session$flushReact()
        expect_false(inherits(r$result(), "error"))
        # With a model on the current import the factor filter is available and its subset is not empty.
        bus$integration_model <- list(reference = NULL, status = "computed")
        session$flushReact()
        expect_true(r$result()$settings$filter$available)
        expect_true(recorders$toggle$calls()[[length(recorders$toggle$calls())]][[2L]])
        session$setInputs(factor = "Factor1", top_n = 5)
        session$flushReact()
        filtered <- r$result()
        expect_true(filtered$settings$filter$active)
        expect_gt(sum(filtered$pairs$kept & filtered$pairs$tested), 0L)
        expect_lt(sum(filtered$pairs$kept & filtered$pairs$tested), sum(filtered$pairs$tested))
        expect_identical(nrow(r$layout()$glyphs), sum(filtered$pairs$kept & filtered$pairs$tested & filtered$pairs$cell != "rna_none_protein_none"))
        # A number of features that is not a whole number of at least one is refused in words, before the call.
        session$setInputs(top_n = 2.5)
        session$flushReact()
        expect_match(output$status$html, texts[["cor_view_topn_invalid"]], fixed = TRUE)
        # The refusal leaves the number and factor controls as they were (enabled), so the number can be corrected.
        toggled <- recorders$toggle$calls()
        last_of <- function(id) Filter(function(call) identical(call[[1L]], id), toggled)
        expect_true(utils::tail(last_of("top_n"), 1L)[[1L]][[2L]])
        expect_true(utils::tail(last_of("factor"), 1L)[[1L]][[2L]])
        session$setInputs(top_n = 5)
        session$flushReact()
        expect_false(inherits(r$result(), "error"))
        expect_true(r$result()$settings$filter$active)
    })
})

test_that("KIT-438 C8: with no shared comparison the view shows stage B's sentence and no figure", {
    if (k438Missing("mod_integration_coregulation_server")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    layers <- k436CoregulationLayers()
    layers$protein <- k436Layer("protein", comparison = list(name = "A_vs_B", expression = "groupA-groupB"))
    imported <- k436CoregulationImport(withr::local_tempdir(), layers)
    bus <- k438Bus(imported$manager)
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus), {
        session$flushReact()
        r <- session$returned
        expect_true(inherits(r$result(), "integration_coregulation_no_comparison"))
        expect_match(output$status$html, "No comparison is the same in both omics", fixed = TRUE)
        expect_null(r$layout())
        expect_identical(nrow(r$comparisons()), 0L)
    })
})

test_that("KIT-438 C8: a model product with table references gives the filter its subset (the fixture's own, not empty)", {
    if (k438Missing("integrationCoregulationModel")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    imported <- k436CoregulationImport(withr::local_tempdir())
    manager <- imported$manager
    plain <- k436CoregulationModel()
    references <- withWorkflowStateScope(manager, function() lapply(plain$weights, function(table)
        saveWorkflowOwnedTable(manager$.context, table)))
    product <- list(schema = INTEGRATION_MODEL_SCHEMA, weights = references)
    stored <- integrationCoregulationModel(manager, product, current = TRUE)
    expect_true(stored$current)
    expect_true(all(vapply(stored$weights, is.data.frame, logical(1))))
    layers <- k436CoregulationLayers()
    from_plain <- integrationCoregulation(layers, model = plain, factor = "Factor1", top_n = 5L)
    from_stored <- integrationCoregulation(layers, model = stored, factor = "Factor1", top_n = 5L)
    expect_true(from_stored$settings$filter$available)
    expect_true(from_stored$settings$filter$active)
    expect_gt(sum(from_stored$pairs$kept & from_stored$pairs$tested), 0L)
    expect_identical(from_stored$pairs$kept, from_plain$pairs$kept)
    expect_equal(from_stored$pairs$rna_weight, from_plain$pairs$rna_weight)
    # A model that lacks a data set switches the filter off and says why.
    one <- integrationCoregulationModel(manager, list(schema = INTEGRATION_MODEL_SCHEMA, weights = references[1L]), current = TRUE)
    expect_false(integrationCoregulation(layers, model = one, factor = "Factor1")$settings$filter$available)
})

test_that("KIT-438 C9: every string the tab uses is in the integration texts, before the shared block, and marked as a draft", {
    if (k438Missing("mod_integration_coregulation_server")) return(invisible())
    source <- testthat::test_path("..", "..", "R", "mod_integration_coregulation.R")
    gui <- testthat::test_path("..", "..", "R", "utils_integration_gui.R")
    testthat::skip_if_not(file.exists(source) && file.exists(gui), "the package sources are not beside the tests")
    code <- paste(readLines(source, warn = FALSE), collapse = "\n")
    keys <- unique(regmatches(code, gregexpr('texts\\[\\["[a-z0-9_]+"\\]\\]', code))[[1L]])
    keys <- sub('.*\\["([a-z0-9_]+)"\\].*', "\\1", keys)
    texts <- integrationGuiTexts()
    expect_true(length(keys) > 20L)
    expect_identical(setdiff(keys, names(texts)), character())
    own <- grep("^cor_view_|^tab_coregulation$|^step_coregulation$", names(texts), value = TRUE)
    shared <- names(integrationCoregulationTexts())
    own <- setdiff(own, shared)
    expect_gt(length(own), 20L)
    expect_true(all(match(own, names(texts)) < min(match(shared, names(texts)))))
    expect_true(any(grepl("KIT-438 (DRAFT WORDING FOR THE OWNER", readLines(gui, warn = FALSE), fixed = TRUE)))
})

test_that("KIT-438 C10: the summary holds the caption, kappa, the class counts, the notices (as information) and the subset's lines", {
    if (k438Missing("integrationCoregulationSummaryUi")) return(invisible())
    texts <- integrationGuiTexts()
    result <- k438Result()
    sentences <- integrationCoregulationSentences(result, texts)
    html <- k438Html(integrationCoregulationSummaryUi(result, texts))
    expect_match(html, htmltools::htmlEscape(sentences[["caption"]]), fixed = TRUE)
    expect_match(html, "0.317", fixed = TRUE)
    expect_match(html, htmltools::htmlEscape(sentences[["correlation"]]), fixed = TRUE)
    expect_match(html, htmltools::htmlEscape(sentences[["agreement_counts"]]), fixed = TRUE)
    expect_match(html, htmltools::htmlEscape(sprintf(texts[["cor_not_tested"]], texts[["cor_layer_protein"]], 1L)), fixed = TRUE)
    expect_match(html, htmltools::htmlEscape(sprintf(texts[["cor_clamped"]], sum(result$counts$clamped))), fixed = TRUE)
    for (class in c("paired", "several_genes", "protein_only_measured", "rna_only_measured")) {
        expect_match(html, htmltools::htmlEscape(texts[[paste0("cor_class_", class)]]), fixed = TRUE)
    }
    expect_false(grepl("Subset:", html, fixed = TRUE))
    noted <- result
    noted$notices <- list(list(id = "alpha", text = "NOTICE-ONE"))
    html <- k438Html(integrationCoregulationSummaryUi(noted, texts))
    expect_match(html, '<div class="alert alert-info">NOTICE-ONE</div>', fixed = TRUE)
    expect_false(grepl("alert-danger", html, fixed = TRUE))
    # With the factor filter on: the subset's label, its own numbers and the weight-sign line.
    filtered <- k438Result(model = k436CoregulationModel(), factor = "Factor1", top_n = 5L)
    own <- integrationCoregulationSentences(filtered, texts)
    html <- k438Html(integrationCoregulationSummaryUi(filtered, texts))
    expect_match(html, htmltools::htmlEscape(own[["subset"]]), fixed = TRUE)
    expect_match(html, htmltools::htmlEscape(own[["weight_sign"]]), fixed = TRUE)
    expect_match(html, htmltools::htmlEscape(own[["filter_limit"]]), fixed = TRUE)
    expect_match(html, texts[["cor_view_subset_heading"]], fixed = TRUE)
})

test_that("KIT-438 C11: the Results tab points to the view only where it is available; elsewhere its sentence is unchanged", {
    if (k438Missing("integrationCoregulationAvailable")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    texts <- integrationGuiTexts()
    concordance <- list(n = 12L, groups = c("A", "B"), pearson = 0.5, spearman = 0.4, same_sign = 0.7, low = FALSE)
    existing <- integrationConcordanceText(concordance, texts)
    withr::local_options(MultiScholaR.coregulation_view = TRUE)
    with_da <- k436CoregulationImport(withr::local_tempdir())$manager
    expect_true(integrationCoregulationAvailable(with_da))
    expect_identical(integrationCoregulationConcordanceLines(concordance, with_da, texts), texts[["cor_view_results_pointer"]])
    # Option off: as before.
    withr::local_options(MultiScholaR.coregulation_view = NULL)
    expect_false(integrationCoregulationAvailable(with_da))
    expect_identical(integrationCoregulationConcordanceLines(concordance, with_da, texts), existing)
    withr::local_options(MultiScholaR.coregulation_view = TRUE)
    # No shared comparison: as before.
    layers <- k436CoregulationLayers()
    layers$protein <- k436Layer("protein", comparison = list(name = "A_vs_B", expression = "groupA-groupB"))
    reversed <- k436CoregulationImport(withr::local_tempdir(), layers)$manager
    expect_false(integrationCoregulationAvailable(reversed))
    expect_identical(integrationCoregulationConcordanceLines(concordance, reversed, texts), existing)
    # The concordance table and its writer do not read the option (the file is written by code this stage does not touch).
    for (fn in list(integrationConcordance, integrationWriteResults)) expect_false(any(grepl("oregulation", deparse(fn))))
    # No manager: as before.
    expect_false(integrationCoregulationAvailable(NULL))
    # No differential analysis in the inputs (the corpus inputs predate it): as before.
    corpus <- testthat::test_path("..", "testdata", "integration", "corpus")
    testthat::skip_if_not(dir.exists(corpus), "the tier-1 corpus is not present")
    root <- withr::local_tempdir()
    dir.create(file.path(root, "integration"))
    for (omic in c("proteomics", "transcriptomics")) {
        dir.create(file.path(root, "integration", omic))
        file.copy(list.files(file.path(corpus, omic), full.names = TRUE), file.path(root, "integration", omic))
    }
    manager <- newIntegrationStateOwner(file.path(root, "store"))
    withr::defer(closeWorkflowStateOwner(manager))
    scan <- integrationScanProject(file.path(root, "integration"))
    integrationCommitImport(manager, integrationImportRequest(scan, scan$views$view))
    expect_false(integrationCoregulationAvailable(manager))
    expect_identical(integrationCoregulationConcordanceLines(concordance, manager, texts), existing)
})

test_that("KIT-438 C12: the details are announced, the controls are labelled, the table speaks in words", {
    if (k438Missing("mod_integration_coregulation_ui")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    texts <- integrationGuiTexts()
    ui <- k438Html(mod_integration_coregulation_ui("co"))
    for (control in c("comparison", "alpha", "colour_limit", "factor", "top_n", "show_centre", "search", "row_choice")) {
        id <- paste0("co-", control)
        expect_true(grepl(sprintf('<label[^>]*for="%s"', id), ui) || grepl(sprintf('<label[^>]*>\\s*<input[^>]*id="%s"', id), ui),
            info = control)
    }
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    imported <- k436CoregulationImport(withr::local_tempdir())
    bus <- k438Bus(imported$manager)
    click_event <- shiny::reactiveVal(NULL)
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus, click_event), {
        session$flushReact()
        r <- session$returned
        # Before anything is selected the panel is already there and says what to do.
        expect_match(output$details$html, 'role="status"', fixed = TRUE)
        expect_match(output$details$html, texts[["cor_view_details_none"]], fixed = TRUE)
        result <- r$result()
        pair <- result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(8L)]
        details <- integrationCoregulationDetails(result, pair, texts)
        expect_identical(details$field[1:3], unname(texts[c("cor_view_field_gene", "cor_view_field_match", "cor_view_field_cell")]))
        expect_false(any(grepl("tau|deciding|level|kept|rank", details$field, ignore.case = TRUE)))
        expect_identical(details$value[[2L]], texts[["cor_view_level_gene_name"]])
        # The table: plain column names, class words and cell words, never the codes.
        table <- r$table()
        expect_identical(names(table$display), unname(texts[c("cor_view_col_gene", "cor_view_col_kind", "cor_view_col_rna_id",
            "cor_view_col_rna_fc", "cor_view_col_rna_padj", "cor_view_col_protein_id", "cor_view_col_protein_fc",
            "cor_view_col_protein_padj")]))
        expect_false(any(grepl("_only_measured|rna_up_protein|several_genes|no_key", table$display[[2L]])))
        expect_true(texts[["cor_class_protein_only_measured"]] %in% table$display[[2L]])
        expect_true(texts[["cor_cell_rna_up_protein_up"]] %in% table$display[[2L]])
        # An unpaired feature's details give its class as words.
        feature <- integrationCoregulationDetails(result, "feature:rna:rnaLONE", texts)
        expect_true(texts[["cor_class_rna_only_measured"]] %in% feature$value)
    })
})

test_that("KIT-438 C13: with Apply on, a change takes effect only when Apply is pressed", {
    if (k438Missing("mod_integration_coregulation_server")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    imported <- k436CoregulationImport(withr::local_tempdir())
    bus <- k438Bus(imported$manager)
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus, apply_mode = TRUE), {
        session$flushReact()
        r <- session$returned
        first <- r$result()
        expect_false(inherits(first, "error"))
        session$setInputs(alpha = 0.0005)
        session$flushReact()
        expect_identical(r$result()$settings$alpha, first$settings$alpha)
        expect_identical(r$result()$counts$cells, first$counts$cells)
        session$setInputs(apply = 1L)
        session$flushReact()
        expect_identical(r$result()$settings$alpha, 0.0005)
        expect_false(identical(r$result()$counts$cells, first$counts$cells))
    })
})

# Layers in which every feature is paired one to one: the designed pairs 5 to 30 of the fixture, so that no feature is left over.
k438PairedLayers <- function() {
    features <- k436Features()
    keep <- 5:30
    features$spec <- features$spec[features$spec$i %in% keep, , drop = FALSE]
    features$rna <- features$rna[match(k436RnaId(keep), features$rna$feature_id), , drop = FALSE]
    features$protein <- features$protein[match(k436ProteinId(keep), features$protein$feature_id), , drop = FALSE]
    list(rna = k436Layer("rna", features), protein = k436Layer("protein", features))
}

test_that("KIT-438 C14: a result in which every feature is paired gives a table of the pairs alone, and searching and clicking work", {
    if (k438Missing("mod_integration_coregulation_server")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    imported <- k436CoregulationImport(withr::local_tempdir(), k438PairedLayers())
    bus <- k438Bus(imported$manager)
    click_event <- shiny::reactiveVal(NULL)
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus, click_event), {
        session$flushReact()
        r <- session$returned
        result <- r$result()
        expect_false(inherits(result, "error"))
        expect_true(all(result$features$class == "paired"))
        expect_identical(nrow(r$table()$display), nrow(result$pairs))
        expect_identical(r$table()$id, result$pairs$pair_id)
        session$setInputs(search = "gene08")
        session$elapse(500)
        session$flushReact()
        expect_identical(r$shown(), result$pairs$pair_id[result$pairs$protein_id == k436ProteinId(8L)])
        click_event(data.frame(customdata = result$pairs$pair_id[[1L]], stringsAsFactors = FALSE))
        session$flushReact()
        expect_identical(r$selected(), result$pairs$pair_id[[1L]])
    })
    # A table that cannot be built leaves the table empty and the module running (an error in an observer closes the session).
    testthat::local_mocked_bindings(integrationCoregulationTable = function(...) stop("no table"), .package = "MultiScholaR")
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus), {
        session$flushReact()
        expect_null(session$returned$table())
        expect_match(output$search_note$html, integrationGuiTexts()[["refusal_other"]], fixed = TRUE)
        expect_false(inherits(session$returned$result(), "error"))
    })
})

test_that("KIT-438 C15: going to another tab and back does not read or pair again", {
    if (k438Missing("mod_integration_coregulation_server")) return(invisible())
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    withr::local_options(MultiScholaR.integration_gui = TRUE, MultiScholaR.coregulation_view = TRUE)
    texts <- integrationGuiTexts()
    imported <- k436CoregulationImport(withr::local_tempdir())
    bus <- k438Bus(imported$manager)
    tab <- shiny::reactiveVal("other")
    shiny::isolate(bus$active_tab <- function() tab())
    builds <- 0L
    counting <- function(expr, message = "", ...) {
        if (identical(message, texts[["cor_view_building"]])) builds <<- builds + 1L
        expr
    }
    shiny::testServer(mod_integration_coregulation_server, args = k438Args(bus, progress = counting), {
        session$flushReact()
        r <- session$returned
        expect_null(r$result())
        expect_identical(builds, 0L)
        tab("coregulation")
        session$flushReact()
        expect_false(inherits(r$result(), "error"))
        expect_identical(builds, 1L)
        tab("other")
        session$flushReact()
        tab("coregulation")
        session$flushReact()
        tab("other")
        session$flushReact()
        tab("coregulation")
        session$flushReact()
        expect_identical(builds, 1L)
        expect_false(is.null(r$result()))
        # A new import starts again: nothing is built until the tab is shown.
        tab("other")
        session$flushReact()
        shiny::isolate(bus$integration_import <- list(imported = TRUE, again = 2L))
        session$flushReact()
        expect_identical(builds, 1L)
        tab("coregulation")
        session$flushReact()
        expect_identical(builds, 2L)
    })
})
