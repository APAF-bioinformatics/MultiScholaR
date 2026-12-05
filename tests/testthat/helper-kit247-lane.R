# KIT-312: the KIT-247 lane drivers (moved unchanged from test-kit247-design-resave.R lines 7-243, so that
# test-kit312-gui-control-list.R can drive the same lanes). Texts are drafts (VAL-41; kit-247/wording.md).

kit247Click <- function(api, id) {
    current <- suppressWarnings(as.integer(api$input(id)))
    following <- if (length(current) == 1L && !is.na(current)) current + 1L else 1L
    api$set(stats::setNames(list(following), id))
}

#' The design builder through its inputs (guiEntryDesignActions, presses raised, several comparisons).
kit247DesignActions <- function(api, design, contrasts, prefix, tech_rep, formula = "~ 0 + group") {
    builder <- function(name) paste0(prefix, name)
    groups <- unique(design$group)
    for (i in seq_along(groups)) {
        api$set(stats::setNames(list(groups[[i]]), builder("new_factor")))
        kit247Click(api, builder("add_factor"))
    }
    for (i in seq_along(groups)) {
        api$set(stats::setNames(list(design$sample[design$group == groups[[i]]], groups[[i]], "", "", 1L),
            builder(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
        kit247Click(api, builder("assign_metadata"))
    }
    if (tech_rep && !is.null(design$tech_rep_group)) {
        for (set_name in unique(design$tech_rep_group)) {
            samples <- design$sample[design$tech_rep_group == set_name]
            if (length(samples) < 2L) next
            api$set(stats::setNames(list(samples, "manual", as.integer(design$replicates[match(samples[[1L]], design$sample)])),
                builder(c("tech_rep_samples", "tech_rep_assignment_mode", "manual_replicate_number"))))
            kit247Click(api, builder("assign_tech_reps"))
        }
    }
    for (pair in contrasts) {
        api$set(stats::setNames(list(pair[[1L]], pair[[2L]], formula), builder(c("contrast_group1", "contrast_group2", "formula_string"))))
        kit247Click(api, builder("add_contrast"))
    }
    kit247Click(api, builder("save_results"))
}

kit247LaneSpec <- function(lane_id) {
    switch(lane_id,
        prot_lfq = list(moved = "KO_5", new = "WT", contrast = c("KO", "WT")),
        prot_tmt = list(moved = NULL, new = "WT", contrast = c("KO", "WT")),
        prot_dia = list(moved = "KO_4", new = "WT", contrast = c("KO", "WT")),
        prot_dia_limpa = list(moved = "KO_4", new = "WT", contrast = c("KO", "WT")),
        lipid_canonical = list(moved = "KO_3", new = "WT", contrast = c("KO", "WT")),
        metab_lc = list(moved = "KO_3", new = "WT", contrast = c("KO", "WT")),
        trx_screen = list(moved = c("Sera_03_r1", "Sera_03_r2"), new = "RPMI", contrast = c("Sera", "RPMI"),
            new_replicate = 4L, new_set = "RPMI_04"))
}

#' Save Design again: kind "move" (one sample, or trx's technical-replicate set, to the other group), "contrast" (one
#' comparison added) or "same".
kit247Resave <- function(api, lane, kind) {
    prot <- identical(lane$omic_type, "proteomics")
    prefix <- if (prot) "design_matrix-builder-" else "design-builder-"
    spec <- kit247LaneSpec(lane$lane_id)
    design <- guiEntryReadDesign(api)
    if (prot) design$sample <- e2e_match_available_values(design$sample, api$choices("design_matrix-builder-selected_runs"))
    contrasts <- list(spec$contrast)
    if (identical(kind, "move")) {
        moved <- if (is.null(spec$moved)) design$sample[design$group != spec$new][[1L]] else spec$moved
        if (prot) moved <- e2e_match_available_values(moved, design$sample)
        rows <- design$sample %in% moved
        design$group[rows] <- spec$new
        if (!is.null(spec$new_set)) {
            design$tech_rep_group[rows] <- spec$new_set
            design$replicates[rows] <- spec$new_replicate
        }
    }
    if (identical(kind, "contrast")) contrasts <- list(spec$contrast, rev(spec$contrast))
    formula <- if (identical(kind, "formula")) "~ 0 + group + replicates" else "~ 0 + group"
    api$set(stats::setNames(list("design"), api$tabs))
    kit247DesignActions(api, design, contrasts, prefix, tech_rep = !prot, formula = formula)
}

kit247Confirm <- function(api, lane) {
    kit247Click(api, if (identical(lane$omic_type, "proteomics")) "design_matrix-confirm_design_resave" else "design-confirm_design_resave")
}

kit247NormTab <- function(lane) if (identical(lane$omic_type, "proteomics")) "normalization" else "norm"

kit247Reset <- function(api, lane) {
    api$set(stats::setNames(list(kit247NormTab(lane)), api$tabs))
    kit247Click(api, if (identical(lane$omic_type, "proteomics")) "normalization-reset_normalization" else "norm-reset_normalization")
}

kit247Run <- function(api, lane) {
    api$set(stats::setNames(list(kit247NormTab(lane)), api$tabs))
    if (identical(lane$omic_type, "proteomics")) {
        if (!isTRUE(lane$use_limpa)) api$set(list(`normalization-ruv_mode` = "skip"))
        kit247Click(api, "normalization-run_normalization")
    } else if (identical(lane$omic_type, "transcriptomics")) {
        kit247Click(api, "norm-run_normalization")
    } else {
        api$set(list(`norm-apply_itsd` = TRUE, `norm-norm_method` = "cyclicloess", `norm-ruv_mode` = "skip"))
        kit247Click(api, "norm-run_normalization")
    }
}

#' One lane up to the lane step `until`, then `actions(api, probe)`; `probe` reads the session. Returns what the actions
#' returned. The KIT-182 notice (`prot_norm_input_current`) is counted in `probe$notices()`.
kit247Lane <- function(lane_id, until, actions) {
    testthat::skip_if_not(workflowOwnerCapable(), "the session owner is not available (qs2/duckdb)")
    lane <- guiEntryLane(lane_id)
    omic <- lane$omic_type
    spec <- guiEntryServerSpec(omic)
    standard <- guiEntrySteps(lane)
    ids <- vapply(standard, `[[`, "", "id")
    prefix_steps <- standard[seq_len(match(until, ids))]
    root <- normalizePath(withr::local_tempdir(pattern = paste0("k247-", lane_id, "-")))
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true", http_proxy = "http://127.0.0.1:9", https_proxy = "http://127.0.0.1:9",
        HTTP_PROXY = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "", NO_PROXY = "")
    # KIT-304: the lanes drive today's RUV radio, as the GUI-entry lanes do (helper-gui-entry.R).
    withr::local_options(warn = 1, MultiScholaR.ruv_design_panel = FALSE)
    withr::local_seed(20261107L)
    project_dirs <- suppressMessages(setupDirectories(base_dir = file.path(root, "project", lane_id), omic_types = omic,
        label = NULL, force = TRUE, reuse_existing = TRUE))
    paths <- project_dirs[[omic]]
    old_dirs <- get0("project_dirs", envir = globalenv(), inherits = FALSE)
    assign("project_dirs", project_dirs, envir = globalenv())
    withr::defer(if (is.null(old_dirs)) rm("project_dirs", envir = globalenv()) else assign("project_dirs", old_dirs, envir = globalenv()))
    if (identical(omic, "proteomics")) {
        guiEntryInstallUniprotCache(paths)
        install_enrichment_doubles()
    }
    log <- new.env(parent = emptyenv())
    log$updates <- list(); log$notes <- list(); log$modals <- integer(); log$choices <- list()
    guiEntryInstallBrowserDouble(log)
    notices <- new.env(parent = emptyenv())
    notices$count <- 0L
    original_request <- get("diaNormalizationRequest", asNamespace("MultiScholaR"))
    testthat::local_mocked_bindings(diaNormalizationRequest = function(manager, settings, norm_data, grouping) {
        withCallingHandlers(original_request(manager, settings, norm_data, grouping),
            prot_norm_input_current = function(m) notices$count <- notices$count + 1L)
    }, .package = "MultiScholaR")
    inputs <- list(dir = guiEntryFixtureDir(lane), scratch = file.path(root, "inputs"), root = root, lane = lane, paths = paths)
    dir.create(inputs$scratch, showWarnings = FALSE)
    holder <- new.env(parent = emptyenv())
    suppressWarnings(suppressMessages(utils::capture.output(shiny::testServer(spec$server,
        args = list(id = spec$id, project_dirs = project_dirs, omic_type = omic, experiment_label = lane_id), {
        rootSession <- session$rootScope()
        prefix <- paste0(spec$id, "-")
        apply_updates <- function() {
            for (i in seq_len(50L)) {
                if (!length(log$updates)) return(invisible())
                pending <- log$updates; log$updates <- list()
                values <- stats::setNames(lapply(pending, `[[`, "value"), vapply(pending, `[[`, "", "id"))
                values <- values[!duplicated(names(values), fromLast = TRUE)]
                do.call(rootSession$setInputs, values)
            }
        }
        api <- list(
            set = function(values) {
                names(values) <- paste0(prefix, names(values))
                do.call(rootSession$setInputs, values)
                apply_updates()
            },
            defaults = function(ui_fn, id) {
                values <- omicsUiInputDefaults(ui_fn(id))
                if (length(values)) { names(values) <- paste0(prefix, names(values)); do.call(rootSession$setInputs, values); apply_updates() }
            },
            upload = function(id, path) {
                copy <- file.path(inputs$scratch, basename(path))
                file.copy(path, copy, overwrite = TRUE)
                value <- data.frame(name = basename(path), size = file.size(copy), type = "", datapath = copy, stringsAsFactors = FALSE)
                do.call(rootSession$setInputs, stats::setNames(list(value), paste0(prefix, id)))
                apply_updates()
            },
            input = function(id) shiny::isolate(rootSession$input[[paste0(prefix, id)]]),
            choices = function(id) log$choices[[paste0(prefix, id)]] %||% character(),
            modals = function() log$modals,
            workflow_data = workflow_data, session = session, inputs = inputs, tabs = spec$tabs)
        for (step in prefix_steps) {
            if (!is.null(step$tab)) api$set(stats::setNames(list(step$tab), spec$tabs))
            step$run(api)
            session$flushReact()
        }
        log$notes <- list()
        manager <- function() shiny::isolate(workflow_data$state_manager)
        probe <- list(
            lane = lane, paths = paths,
            head = function() manager()$current_state,
            entity = function(name = NULL) getWorkflowStateReference(manager(), name)$entity_id,
            history = function() guiEntryHistory(manager()),
            status = function() lapply(shiny::isolate(workflow_data$tab_status), as.character),
            notes = function() vapply(log$notes, `[[`, "", "message"),
            note_types = function() vapply(log$notes, `[[`, "", "type"),
            clear_notes = function() log$notes <- list(),
            modals = function() length(log$modals),
            notices = function() notices$count,
            bus = function(name) shiny::isolate(workflow_data[[name]]),
            steps = stats::setNames(standard, ids), tabs = spec$tabs,
            manager = manager, flush = function() session$flushReact())
        holder$result <- actions(api, probe)
        shiny::isolate(closeDIAStateAdapter(workflow_data$state_manager))
    }))))
    holder$result
}

kit247DesignState <- function(lane) {
    switch(lane$omic_type, proteomics = if (isTRUE(lane$use_limpa) || identical(lane$workflow_type, "DIA")) "raw_data_s4" else "protein_s4_initial",
        lipidomics = "lipid_raw_data_s4", metabolomics = "metab_raw_data_s4", transcriptomics = "trx_raw_data_s4")
}

#' E1/E4/E5/E6/E8/E10/E11 with E12, E16, and E2/E9/E11's Reset: a changed re-save confirmed after the normalisation.
kit247ChangedResave <- function(lane_id, until) {
    kit247Lane(lane_id, until, function(api, probe) {
        lane <- probe$lane
        design <- kit247DesignState(lane)
        out <- list(before_history = probe$history(), modals_before = probe$modals())
        kit247Resave(api, lane, "move")
        out$modals_after_save <- probe$modals()
        kit247Confirm(api, lane)
        probe$flush()
        out$design <- design
        out$history <- probe$history()
        out$head <- probe$head()
        out$status <- probe$status()
        out$notes <- probe$notes()
        probe$clear_notes()
        kit247Reset(api, lane)
        out$reset_history <- probe$history()
        out$reset_head <- probe$head()
        out$reset_notes <- probe$notes()
        out
    })
}

kit247ExpectCut <- function(out, info) {
    testthat::expect_gt(out$modals_after_save, out$modals_before)
    testthat::expect_identical(out$head, out$design, info = info)
    testthat::expect_identical(utils::tail(out$history, 1L), out$design, info = info)
    testthat::expect_identical(length(out$history), match(out$design, out$before_history), info = info)
    testthat::expect_identical(out$status$quality_control, "pending", info = info)
    testthat::expect_identical(out$status$normalization, "disabled", info = info)
    testthat::expect_identical(sum(grepl("The design was saved again", out$notes, fixed = TRUE)), 1L, info = info)
    # Reset after the cut brings nothing back.
    testthat::expect_identical(out$reset_head, out$design, info = info)
    testthat::expect_identical(out$reset_history, out$history, info = info)
}
