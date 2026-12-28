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
    shell <- omicGuiConfig("lipidomics")$shell
    full <- shiny::isolate(tryCatch(omicWorkflowFrameValues("lipidomics", "x", base::list(results_dir = "r"), env, "qc", shell),
        error = function(e) list(next_step = list(text = conditionMessage(e)))))
    say("   SHELL LINE: ", full$next_step$text, " | go: ", full$next_step$button %||% "none", " | page steps: ",
        paste(full$states$name, full$states$word, sep = "=", collapse = "; "))
    say("   sub-steps: ", plain(gsub("&quot;", "'", html(output[["qc-qc_steps"]]))), sub(".*data-steps=", "", gsub("&quot;", "", html(output[["qc-qc_steps"]]))))
    say("   bar: ", plain(html(get("bar_status"))))
    say("   card: ", plain(html(get("card"))))
    for (id in grep(paste0("^", tab), c("intensity-apply_filter", "duplicates-detect_duplicates", "duplicates-resolve_duplicates",
        "samples-remove_samples", "s4_finalize-finalize_qc"), value = TRUE)) say("   why ", id, ": ", output[[paste0("qc-", id, "_why")]])
}
press <- function(session, id, n) { do.call(session$setInputs, stats::setNames(list(n), paste0("qc-", id))); session$elapse(1200) }
undo <- function(session, id, n) { press(session, id, n); press(session, paste0(id, "_confirm"), n) }


bus <- function(env, ...) { v <- list(...); for (n in names(v)) env[[n]] <- v[[n]] }
test_that("undo after the finish; a loaded normalised table", {
    auditServer(sixSamples(), function(session, output, env) {
        press(session, "intensity-apply_filter", 1L)
        press(session, "s4_finalize-finalize_qc", 1L)
        look(session, output, env, "s4_finalize", "Finalise QC", "finished")
        press(session, "duplicates-resolve_duplicates", 1L)
        undo(session, "duplicates-revert_duplicates", 1L)
        look(session, output, env, "s4_finalize", "Finalise QC", "finished, Resolve applied and undone")
        look(session, output, env, "duplicates", "Duplicate Resolution", "finished, Resolve applied and undone")
    })
    auditServer(sixSamples(), function(session, output, env) {
        env$state_manager$saveState("lipid_correlation_filtered", sixSamples(), list(), "as a loaded session")
        env$tab_status <- list(setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_analysis = "pending", session_summary = "disabled")
        look(session, output, env, "intensity", "Intensity Filter", "loaded session (qc complete)")
        env$tab_status <- list(setup_import = "complete", design_matrix = "complete", quality_control = "pending",
            normalization = "complete", differential_analysis = "pending", session_summary = "disabled")
        look(session, output, env, "intensity", "Intensity Filter", "loaded session (qc pending)")
        look(session, output, env, "s4_finalize", "Finalise QC", "loaded session (qc pending)")
    })
})
test_that("groups named like pool and declared ordinary; a QC group", {
    pool <- sixSamples()
    pool@design_matrix$group <- rep(c("Pool_KO", "Pool_WT"), each = 3)
    pool@design_matrix$sample_role <- "sample"
    auditServer(pool, function(session, output, env) {
        look(session, output, env, "intensity", "Intensity Filter", "all groups named pool, declared ordinary")
        say("rule: ", output[["qc-intensity-intensity_rule_live"]])
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "the press itself")
    })
    qc <- sixSamples()
    qc@design_matrix$group <- c("KO", "KO", "WT", "WT", "QC", "QC")
    qc@design_matrix$sample_role <- c("sample", "sample", "sample", "sample", "qc", "qc")
    auditServer(qc, function(session, output, env) {
        session$setInputs(`qc-intensity-min_groups` = 3)
        look(session, output, env, "intensity", "Intensity Filter", "KO WT and a QC group, groups required 3")
        say("rule: ", output[["qc-intensity-intensity_rule_live"]])
        press(session, "intensity-apply_filter", 1L)
        look(session, output, env, "intensity", "Intensity Filter", "pressed")
    })
})
test_that("a failure and a new import with the same step names", {
    auditServer(sixSamples(), function(session, output, env) {
        press(session, "samples-check_samples", 1L)
        session$setInputs(`qc-samples-samples_to_remove` = c("S1", "S2", "S3"))
        press(session, "samples-remove_samples", 1L)
        restartOmicAnalysis(env, omicGuiConfig("lipidomics"))
        session$flushReact()
        say("history after the restart: ", paste(unlist(env$state_manager$getHistory()), collapse = " > "))
        env$state_manager$saveState("lipid_raw_data_s4", sixSamples(), list(), "a new import")
        env$tab_status <- list(setup_import = "complete", design_matrix = "complete", quality_control = "pending", normalization = "disabled")
        look(session, output, env, "samples", "Sample Quality", "after a new import")
    })
})
