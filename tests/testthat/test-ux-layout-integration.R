# The Integration pages on the shared page parts: the step list, the next line and the buttons name the same step in
# each state; the settings of the results stand beside the figure they change and still change it.
library(testthat)

local({
    for (file in c("test-integration-gui.R", "test-integration-outputs.R")) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
        }
    }
})

intLayoutKeys <- c("integration_import", "integration_alignment", "integration_model", "integration_results",
    "integration_enrichment", "integration_record")

intLayoutText <- function(tag) paste(as.character(htmltools::renderTags(tag)$html), collapse = "")

# What the frame shows with these steps finished, on this page in this state.
intLayoutFrame <- function(complete, open, page = NULL, more = list()) {
    shell <- integrationGuiConfig()$shell
    status <- stats::setNames(as.list(rep("disabled", length(shell$tabs))),
        vapply(shell$tabs, `[[`, character(1), "status_key"))
    status[complete] <- "complete"
    status[[min(length(complete) + 1L, length(status))]] <- "pending"
    status[complete] <- "complete"
    # what stands behind a finished step, so that it does not read "Out of date"
    behind <- list()
    if ("integration_results" %in% complete) behind <- list(integration_results = list(), state_manager = list(.context =
        list(snapshot = list(exports = list(integration_mofa_model = list(results = list()))))))
    if ("integration_enrichment" %in% complete) behind$integration_enrichment <- list()
    if ("integration_record" %in% complete) behind$integration_record <- list()
    bus <- c(list(tab_status = status, page_states = if (!is.null(page)) stats::setNames(list(page), open)),
        utils::modifyList(behind, more))
    tab <- shell$tabs[[match(open, names(status))]]$value
    shiny::isolate(integrationFrameValues("test", list(results_dir = "results"), bus, tab, shell))
}

intLayoutWork <- function(frame) utils::head(frame$states$key[frame$states$state %in% c("now", "outdated")], 1L)

test_that("each button of an Integration bar has exactly one sentence, and each page one filled button", {
    pages <- list(import = list(mod_integration_import_ui, "import"),
        alignment = list(mod_integration_alignment_ui, c("confirm", "match_download")),
        model = list(mod_integration_model_ui, "run"),
        results = list(mod_integration_results_ui, "save"),
        enrichment = list(mod_integration_enrichment_ui, c("run", "download", "save")),
        record = list(mod_integration_record_ui, "save"))
    for (name in names(pages)) {
        html <- intLayoutText(pages[[name]][[1L]]("p"))
        count <- function(pattern) lengths(regmatches(html, gregexpr(pattern, html, fixed = TRUE)))
        expect_identical(count("class=\"omic-bar\""), 1L, info = name)
        for (id in pages[[name]][[2L]]) {
            expect_identical(count(sprintf("id=\"p-%s\"", id)), 1L, info = paste(name, id))
            expect_identical(count(sprintf("data-omic-why=\"p-%s\"", id)), 1L, info = paste(name, id))
        }
        main <- regmatches(html, regexpr("<span class=\"omic-main\">.*?</button>|<span class=\"omic-main\">.*?</a>", html))
        expect_length(main, 1L)
    }
})

test_that("each page and state: the step list and the next line name the same step", {
    button <- c(integration_import = "Import selected data", integration_alignment = "Confirm this sample table",
        integration_model = "Train the model", integration_results = "Save tables and figures to the project",
        integration_enrichment = "Run the enrichment", integration_record = "Save the results and write the report")
    for (at in seq_along(intLayoutKeys)) {
        key <- intLayoutKeys[[at]]
        before <- intLayoutKeys[seq_len(at - 1L)]
        label <- button[[key]]
        # Not ready: the page says what is missing and leads to the step the list marks.
        if (at > 1L) {
            # the step before is missing; before Record it is Results, as Enrichment between them is optional
            before_missing <- intLayoutKeys[seq_len(at - if (key == "integration_record") 3L else 2L)]
            frame <- intLayoutFrame(before_missing, key, list(state = "not_ready", button = label))
            work <- intLayoutWork(frame)
            expect_identical(frame$states$state[[at]], if (key == "integration_enrichment") "optional" else "wait",
                info = paste(key, "not ready"))
            expect_identical(frame$next_step$page, work, info = paste(key, "not ready"))
            expect_false(is.null(frame$next_step$button), info = paste(key, "not ready"))
        }
        # Ready: the list marks this page and the line stays on it.
        frame <- intLayoutFrame(before, key, list(state = "ready", button = label))
        if (key != "integration_enrichment") {
            expect_identical(intLayoutWork(frame), key, info = paste(key, "ready"))
            expect_identical(frame$next_step$page, key, info = paste(key, "ready"))
        }
        # Running: the bar says so.
        frame <- intLayoutFrame(before, key, list(state = "running", button = label))
        expect_true(nzchar(frame$next_step$bar), info = paste(key, "running"))
        # Done: the line leads to the step the list marks next (Enrichment is optional).
        frame <- intLayoutFrame(intLayoutKeys[seq_len(at)], key, list(state = "done", button = label))
        expect_identical(frame$states$state[[at]], "done", info = paste(key, "done"))
        work <- intLayoutWork(frame)
        if (length(work)) {
            expect_identical(frame$next_step$page, work, info = paste(key, "done"))
        } else {
            expect_null(frame$next_step$button, info = paste(key, "done"))
        }
    }
})

test_that("a new sample table or model makes the later finished pages read Out of date, and the line follows", {
    frame <- intLayoutFrame(intLayoutKeys, "integration_record", list(state = "ready", button = "Save"),
        more = list(integration_model_stale = TRUE, integration_enrichment = list(), integration_record = list(),
            state_manager = list(.context = list(snapshot = list(exports = list(
                integration_mofa_model = list(results = list())))))))
    expect_identical(frame$states$word[4:6], rep("Out of date", 3L))
    expect_identical(intLayoutWork(frame), "integration_results")
    expect_identical(frame$next_step$page, "integration_results")
})

# The settings of the results, with the section of the figure or table each one changes.
intLayoutSettingSections <- list(variance = "factors_shown",
    groups = c("design_covariate", "association_test", "p_adjust_method"),
    top = c("top_features", "weight_scale", "feature_values", "heatmap_scaling"),
    correlation = c("umap", "tsne", "umap_n_neighbors", "tsne_perplexity", "map_seed"),
    files = c("figure_format", "figure_width", "figure_height", "figure_dpi"))

test_that("the 17 settings of the results keep their ids and stand in the section of what they change", {
    html <- intLayoutText(mod_integration_results_ui("r"))
    spec <- integrationResultsParameterSpec()
    expect_setequal(unlist(intLayoutSettingSections), names(spec))
    expect_length(spec, 17L)
    at <- function(pattern) as.integer(regexpr(pattern, html, fixed = TRUE))
    sections <- c("limits", "variance", "groups", "top", "concordance", "support", "correlation", "files")
    starts <- vapply(sections, function(name) at(sprintf("id=\"r-section_%s\"", name)), integer(1))
    expect_false(any(starts < 0L))
    expect_false(is.unsorted(starts))
    for (section in names(intLayoutSettingSections)) {
        end <- c(starts[-1L], nchar(html))[[match(section, sections)]]
        for (name in intLayoutSettingSections[[section]]) {
            place <- at(sprintf("data-testid=\"integration-results-param-%s\"", name))
            expect_true(place > starts[[section]] && place < end, info = paste(section, name))
            expect_match(html, sprintf("id=\"r-param_%s", name), fixed = TRUE, info = name)
        }
    }
})

test_that("each setting of the results still changes what it stands beside", {
    paths <- intOutProject()
    fixture <- intOutModel(paths)
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    shiny::isolate({
        bus$state_manager <- fixture$manager
        bus$integration_model <- fixture$model
    })
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact()
        session$setInputs(weights_factor = "Factor2", weights_view = "transcriptomics")
        shown <- function(id) paste(unlist(output[[id]]), collapse = "")
        changes <- function(name, value, id) {
            before <- shown(id)
            do.call(session$setInputs, stats::setNames(list(value), paste0("param_", name)))
            expect_false(identical(shown(id), before), info = paste(name, id))
        }
        changes("factors_shown", "Factor1", "variance_table")
        changes("factors_shown", "all", "variance_table")
        changes("association_test", "anova", "association_intro")
        changes("p_adjust_method", "none", "association_intro")
        changes("top_features", 5, "weights_intro")
        changes("weight_scale", "raw", "weights_plot")
        changes("heatmap_scaling", "centre_scale", "heatmap_intro")
        changes("umap", TRUE, "maps_status")
        changes("umap_n_neighbors", 8, "umap_plot")
        changes("map_seed", 1, "umap_plot")
        changes("tsne", TRUE, "maps_status")
        changes("tsne_perplexity", 4, "tsne_plot")
        # One choice only, so there is nothing to change.
        expect_identical(integrationResultsParameterSpec()$design_covariate$choices, "group")
        expect_identical(integrationResultsParameterSpec()$feature_values$choices, "model_input")
        # The four settings of the saved files: what Save writes.
        session$setInputs(param_figure_format = "pdf", param_figure_width = 5, param_figure_height = 4,
            param_figure_dpi = 100, save = 1)
        figures <- bus$integration_results$figures
        expect_true(length(figures) > 0L)
        expect_true(all(grepl("[.]pdf$", unlist(figures))))
        expect_identical(session$returned()$parameters[c("figure_width", "figure_height", "figure_dpi")],
            list(figure_width = 5, figure_height = 4, figure_dpi = 100L))
    })
})

test_that("the Results, Record and Enrichment pages: not ready, ready, done, out of date, with the buttons that are on", {
    paths <- intOutProject()
    fixture <- intOutModel(paths)
    empty <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    bus <- do.call(shiny::reactiveValues, omicWorkflowInitialBus(integrationGuiConfig()$shell))
    state <- function(bus, key) shiny::isolate(bus$page_states[[key]]$state)
    off <- function(value) length(value) == 1L && !is.null(value) && nzchar(value)
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = empty, paths = paths), {
        session$flushReact()
        expect_identical(state(empty, "integration_results"), "not_ready")
        expect_true(off(output$save_why))
    })
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = empty, paths = paths), {
        session$flushReact()
        expect_identical(state(empty, "integration_record"), "not_ready")
        expect_true(off(output$save_why))
    })
    shiny::isolate({
        bus$state_manager <- fixture$manager
        bus$integration_model <- fixture$model
    })
    shiny::testServer(mod_integration_results_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact()
        expect_identical(state(bus, "integration_results"), "ready")
        expect_false(off(output$save_why))
        session$setInputs(save = 1)
        session$flushReact()
        expect_identical(state(bus, "integration_results"), "done")
        bus$integration_model_stale <- TRUE
        session$flushReact()
        expect_match(output$bar_status$html, "Out of date", fixed = TRUE)
        bus$integration_model_stale <- FALSE
    })
    shiny::testServer(mod_integration_record_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact()
        expect_identical(state(bus, "integration_record"), "ready")
        expect_false(off(output$save_why))
        session$setInputs(save = 1)
        session$flushReact()
        expect_identical(state(bus, "integration_record"), "done")
        # Every button of the bar has its reason output (one without keeps a busy circle turning).
        expect_no_error(output$download_report_why)
    })
    shiny::testServer(mod_integration_enrichment_server, args = list(workflow_data = bus, paths = paths), {
        session$flushReact()
        expect_true(state(bus, "integration_enrichment") %in% c("ready", "not_ready"))
    })
})
