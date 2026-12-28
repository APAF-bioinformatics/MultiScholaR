# Audit only: what the Quality control page of lipids says in states the author did not test. Prints; a few checks.
library(testthat)
say <- function(...) message("AUDIT ", ...)
plain <- function(x) trimws(gsub("[[:space:]]+", " ", gsub("<[^>]+>", " ", paste(as.character(x), collapse = " "))))
steps <- function(omic) omicQcPageSteps(omicGuiConfig(omic))
line <- function(omic, value) {
    facts <- base::list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
        normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
    omicNextStep(omic, toupper(omic), c(facts, base::list(page = "quality_control"), value))
}
auditServer <- function(object, body) {
    env <- do.call(shiny::reactiveValues, base::list(config_list = base::list(qc = base::list(mode = "x")), tab_status = base::list(setup_import = "complete",
        design_matrix = "complete", quality_control = "pending", normalization = "disabled"),
        design_matrix = object@design_matrix))
    shiny::isolate(omicsTestOwner(object, "lipid_raw_data_s4", workflow = env, omic_type = "lipidomics", env = testthat::teardown_env()))
    shiny::testServer(function(input, output, session) {
        session$userData$trigger <- shiny::reactiveVal(TRUE)
        omicGuiComponentServer("lipid_qc", "qc", base::list(workflow_data = env, experiment_paths = base::list(),
            omic_type = "lipidomics", experiment_label = "audit", qc_trigger = session$userData$trigger, selected_tab = NULL))
    }, {
        session$flushReact()
        session$setInputs(`qc-intensity-min_values_per_group` = 2, `qc-intensity-min_groups` = 1,
            `qc-intensity-intensity_cutoff_percentile` = 1, `qc-intensity-proportion_below_cutoff` = 0.5)
        body(session, output, env)
    })
}
sixSamples <- function() {
    runs <- paste0("S", 1:6)
    one <- function(shift) {
        v <- rbind(A = c(100,110,120,130,140,150), B = c(200,NA,NA,NA,NA,210), C = c(NA,NA,NA,300,310,NA), D = c(5,6,5,500,510,520),
            E = c(1,1,1,1,1,1), F = c(400,410,420,430,440,450), F2 = c(40,41,NA,43,44,45)) + shift
        t <- data.frame(lipid_id = c("A","B","C","D","E","F","F"), lipid = c("A","B","C","D","E","F","F"), v, check.names = FALSE, row.names = NULL)
        names(t)[3:8] <- runs
        t
    }
    createLipidomicsAssayData(lipid_data = list(Pos = one(0), Neg = one(3)), design_matrix = data.frame(Run = runs,
        group = rep(c("KO","WT"), each = 3), tech_rep_group = runs), lipid_id_column = "lipid_id", annotation_id_column = "lipid",
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", database_identifier_type = "lipid_id",
        internal_standard_regex = "", args = list())
}
look <- function(session, output, env, tab, title, what) {
    session$elapse(1200)
    session$setInputs(`qc-lipid_qc_tabs` = title)
    session$elapse(1200)
    get <- function(id) tryCatch(output[[paste0("qc-", tab, "-", id)]], error = function(e) paste("<", conditionMessage(e), ">"))
    html <- function(x) if (is.list(x)) x$html else x
    value <- shiny::isolate(env$page_states$quality_control)
    say("== ", what, " [tab ", title, "] history: ", paste(unlist(env$state_manager$getHistory()), collapse = " > "))
    told <- tryCatch(line("lipidomics", value), error = function(e) list(text = conditionMessage(e)))
    say("   next: ", told$text, " | go button: ", told$button %||% "none")
    say("   bar: ", plain(html(get("bar_status"))))
    say("   card: ", plain(html(get("card"))))
    for (id in grep(paste0("^", tab), c("intensity-apply_filter", "duplicates-detect_duplicates", "duplicates-resolve_duplicates",
        "samples-remove_samples", "s4_finalize-finalize_qc"), value = TRUE)) say("   why ", id, ": ", output[[paste0("qc-", id, "_why")]])
}
press <- function(session, id, n) { do.call(session$setInputs, stats::setNames(list(n), paste0("qc-", id))); session$elapse(1200) }
undo <- function(session, id, n) { press(session, id, n); press(session, paste0(id, "_confirm"), n) }

test_that("states of the lipid page", {
    object <- module_ci_lipid_qc_object()
    auditServer(object, function(session, output, env) {
        look(session, output, env, "duplicates", "Duplicate Resolution", "before the search")
        press(session, "duplicates-detect_duplicates", 1L)
        look(session, output, env, "duplicates", "Duplicate Resolution", "search found duplicates")
        press(session, "duplicates-resolve_duplicates", 1L)
        look(session, output, env, "duplicates", "Duplicate Resolution", "resolved")
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "filtered after resolve")
        for (a in names(env$state_manager$getState()@lipid_data)) say("   rows ", a, " ", nrow(env$state_manager$getState()@lipid_data[[a]]), ": ",
            paste(env$state_manager$getState()@lipid_data[[a]]$lipid_id, collapse = ","))
        undo(session, "duplicates-revert_duplicates", 1L)
        look(session, output, env, "duplicates", "Duplicate Resolution", "Revert pressed on tab 2 undid the filter")
        look(session, output, env, "intensity", "Intensity Filter", "Revert pressed on tab 2 undid the filter")
        press(session, "intensity-apply_filter", 2L)
        undo(session, "samples-revert_samples", 1L)
        look(session, output, env, "samples", "Sample Quality", "Revert pressed on samples undid the filter")
        undo(session, "intensity-revert_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "Revert pressed on tab 1 undid Resolve")
        look(session, output, env, "duplicates", "Duplicate Resolution", "Revert pressed on tab 1 undid Resolve")
    })
})

test_that("samples: a group left empty, two removals", {
    object <- sixSamples()
    auditServer(object, function(session, output, env) {
        press(session, "samples-check_samples", 1L)
        groups <- object@design_matrix$group
        ko <- object@design_matrix$Run[groups == groups[[1]]]
        session$setInputs(`qc-samples-samples_to_remove` = ko)
        say("warning: ", plain(output[["qc-samples-group_warning"]]$html))
        press(session, "samples-remove_samples", 1L)
        look(session, output, env, "samples", "Sample Quality", "removal of a whole group")
        press(session, "samples-check_samples", 2L)
        look(session, output, env, "samples", "Sample Quality", "then Check Samples pressed")
        session$setInputs(`qc-samples-samples_to_remove` = ko[1])
        press(session, "samples-remove_samples", 2L)
        look(session, output, env, "samples", "Sample Quality", "one removed")
        session$setInputs(`qc-samples-samples_to_remove` = ko[2])
        say("warning: ", plain(output[["qc-samples-group_warning"]]$html))
        press(session, "samples-remove_samples", 3L)
        look(session, output, env, "samples", "Sample Quality", "another removed")
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "filter after removal")
        undo(session, "intensity-revert_filter", 1L)
        undo(session, "samples-revert_samples", 1L)
        look(session, output, env, "samples", "Sample Quality", "Revert once after two removals")
        say("samples now: ", paste(env$state_manager$getState()@design_matrix$Run, collapse = ","))
    })
})

test_that("all or none removed; finish without filter; a failure and a new table with the same history", {
    object <- module_ci_lipid_qc_object(include_duplicates = FALSE)
    auditServer(object, function(session, output, env) {
        press(session, "duplicates-detect_duplicates", 1L)
        look(session, output, env, "duplicates", "Duplicate Resolution", "search found none")
        session$setInputs(`qc-intensity-min_values_per_group` = 1, `qc-intensity-proportion_below_cutoff` = 1)
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "loose filter")
        undo(session, "intensity-revert_filter", 1L)
        session$setInputs(`qc-intensity-intensity_cutoff_percentile` = 50, `qc-intensity-proportion_below_cutoff` = 0.1, `qc-intensity-min_groups` = 2)
        press(session, "intensity-apply_filter", 2L)
        look(session, output, env, "intensity", "Intensity Filter", "strict filter")
        press(session, "s4_finalize-finalize_qc", 1L)
        look(session, output, env, "s4_finalize", "Finalise QC", "finished")
        look(session, output, env, "duplicates", "Duplicate Resolution", "after finish")
        press(session, "duplicates-resolve_duplicates", 1L)
        look(session, output, env, "duplicates", "Duplicate Resolution", "Resolve pressed after finish, none twice")
        look(session, output, env, "s4_finalize", "Finalise QC", "after a step past the finish")
        say("tab status qc: ", env$tab_status$quality_control)
    })
})

test_that("filter by hand; Revert that undoes another tab's step; a step after the finish", {
    object <- sixSamples()
    auditServer(object, function(session, output, env) {
        session$setInputs(`qc-intensity-intensity_cutoff_percentile` = 10)
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "six samples, 10 percent")
        for (a in 1:2) say("   kept ", paste(env$state_manager$getState()@lipid_data[[a]]$lipid_id, collapse = ","))
        undo(session, "intensity-revert_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "plain Revert of the filter on its own tab")
        press(session, "duplicates-resolve_duplicates", 1L)
        undo(session, "intensity-revert_filter", 2L)
        look(session, output, env, "intensity", "Intensity Filter", "Resolve undone from tab 1")
        press(session, "duplicates-resolve_duplicates", 2L)
        undo(session, "duplicates-revert_duplicates", 1L)
        look(session, output, env, "duplicates", "Duplicate Resolution", "plain Revert of Resolve on its own tab")
        press(session, "s4_finalize-finalize_qc", 1L)
        press(session, "s4_finalize-finalize_without_filter", 1L)
        look(session, output, env, "s4_finalize", "Finalise QC", "finished without a filter")
        press(session, "intensity-apply_filter", 2L)
        press(session, "samples-check_samples", 1L)
        session$setInputs(`qc-samples-samples_to_remove` = "S1")
        press(session, "samples-remove_samples", 1L)
        look(session, output, env, "s4_finalize", "Finalise QC", "filter and a sample removal after the finish")
        say("   summary: ", plain(output[["qc-s4_finalize-data_summary"]]$html))
        look(session, output, env, "samples", "Sample Quality", "after the removal")
        press(session, "s4_finalize-undo_last", 1L); press(session, "s4_finalize-undo_last_confirm", 1L)
        press(session, "s4_finalize-undo_last", 2L); press(session, "s4_finalize-undo_last_confirm", 2L)
        look(session, output, env, "s4_finalize", "Finalise QC", "both undone, the finish stands")
        say("tab status qc: ", env$tab_status$quality_control)
    })
})

test_that("a filter that leaves nothing; one group only; a pooled sample", {
    object <- sixSamples()
    object@design_matrix$group <- "all"
    object@design_matrix$sample_role <- c("sample", "sample", "sample", "sample", "sample", "pooled")
    auditServer(object, function(session, output, env) {
        say("rule: ", output[["qc-intensity-intensity_rule_live"]])
        session$setInputs(`qc-intensity-min_values_per_group` = 5, `qc-intensity-intensity_cutoff_percentile` = 50, `qc-intensity-proportion_below_cutoff` = 0.1)
        say("rule: ", output[["qc-intensity-intensity_rule_live"]])
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "one group, strict")
        session$setInputs(`qc-intensity-min_groups` = 2)
        look(session, output, env, "intensity", "Intensity Filter", "groups required 2 of 1")
    })
    small <- sixSamples()
    small@lipid_data <- lapply(small@lipid_data, function(t) t[t$lipid_id == "C", ])
    auditServer(small, function(session, output, env) {
        session$setInputs(`qc-intensity-min_values_per_group` = 3)
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "everything would go")
        look(session, output, env, "s4_finalize", "Finalise QC", "everything went")
        press(session, "s4_finalize-finalize_qc", 1L)
        look(session, output, env, "s4_finalize", "Finalise QC", "finalise an empty table")
    })
})

test_that("RNA lines", {
    s <- steps("transcriptomics")
    h <- c("initial", "trx_raw_data_s4")
    for (case in list(list("nothing known", h, character()), list("search found none", h, "omic_qc_duplicates"),
        list("duplicates resolved", c(h, "trx_duplicates_resolved"), character()),
        list("filter done", c(h, "trx_expression_filtered"), character()))) for (open in s$title[1:3]) {
        l <- omicQcStepList(s, case[[2]], nothing = case[[3]])
        out <- line("transcriptomics", omicQcPageValue(l, open, TRUE))
        say("RNA ", case[[1]], " | tab ", open, " | now: ", l$title[l$status == "now"], " | ", out$text, " | button: ", out$button)
    }
    expect_true(TRUE)
})
