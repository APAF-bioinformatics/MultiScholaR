# KIT-315 (VAL-561): lipidomics and metabolomics offer every RUV method in the shipped app (the declared-design panel is
# on for every omic when MultiScholaR.ruv_design_panel is unset). VAL-643 (3) replaced the Skip pre-selection of VAL-575 by
# groups_all_features (technical_replicates where the design declares them; supplied_controls when a list is held, VAL-560 A):
# the declared `none` row is the single Skip entry, mapped to today's legacy Skip request. The guards of the Skip route
# (T4a, T4b, T4d, T8) choose the Skip entry explicitly.
# How each test fails on the base (staging plus KIT-312): T1 the gate list returns FALSE for lipid/metab; T2 `omicsRuvStep`
# ignores the omic; T3 the table inherits `groups_all_features` once opened; T5 there is no panel to pre-select in;
# T6 the DA node is switched on by the gate. T4 and T7 are guards (they pass on both).
library(testthat)

kit315Omics <- c("lipidomics", "metabolomics")

kit315Unset <- function(env = parent.frame()) withr::local_options(list(MultiScholaR.ruv_design_panel = NULL), .local_envir = env)

kit315Ui <- function(omic) if (identical(omic, "lipidomics")) mod_lipid_norm_ui("norm") else mod_metab_norm_ui("norm")

kit315Html <- function(ui) {
    html <- as.character(htmltools::renderTags(ui)$html)
    for (escaped in c("&#39;", "&#039;", "&#x27;")) html <- gsub(escaped, "'", html, fixed = TRUE)
    html
}

kit315Binding <- function(omic) if (identical(omic, "lipidomics")) lipidomicsDeclarationBinding else metabolomicsDeclarationBinding

# The module's input as the browser would send it from the rendered tab: every default, with the "norm-" prefix removed.
kit315Defaults <- function(omic) {
    defaults <- omicsUiInputDefaults(kit315Ui(omic))
    stats::setNames(defaults, sub("^norm-", "", names(defaults)))
}

kit315Settings <- function(omic, input) {
    choice <- omicNormReadRuvDesign(input, omic, function(line) NULL)
    expect_true(choice$ok)
    omicNormRunSettings(input, list(color_var = "group", shape_var = "group"), list(assay_names = "A"), list(),
        kit315Binding(omic), ruvDesign = choice$choice)
}

# The rendered tab's defaults with the Skip entry chosen (the pre-selection is groups_all_features since VAL-643).
kit315SkipInput <- function(omic) utils::modifyList(kit315Defaults(omic), list(ruv_design = "none"))

kit315Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# ---- T1: the gate ---------------------------------------------------------------------------------------------------

test_that("KIT-315 T1: with the option unset every omic shows the RUV design section, lipid/metab with every method and the legacy ones", {
    kit315Unset()
    expect_true(omicGuiRuvDesignEnabled())
    for (omic in c("proteomics", "transcriptomics", kit315Omics)) {
        expect_true(omicGuiRuvDesignEnabled(omic), info = omic)
        expect_true(omicGuiConfig(omic)$norm$ruv_design$enabled, info = omic)
    }
    for (omic in kit315Omics) {
        html <- kit315Html(kit315Ui(omic))
        expect_match(html, 'name="norm-ruv_design"', fixed = TRUE, info = omic)
        for (design in c("groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls", "legacy", "none")) {
            expect_match(html, sprintf('name="norm-ruv_design" value="%s"', design), fixed = TRUE, info = paste(omic, design))
        }
        # the legacy Automatic and Manual settings are under the legacy design
        for (mode in c("automatic", "manual")) {
            expect_match(html, sprintf('name="norm-ruv_mode" value="%s"', mode), fixed = TRUE, info = paste(omic, mode))
        }
        expect_match(html, "ruv-design-today", fixed = TRUE, info = omic)
    }
    withr::local_options(list(MultiScholaR.ruv_design_panel = TRUE))
    for (omic in c("proteomics", "transcriptomics", kit315Omics)) expect_true(omicGuiRuvDesignEnabled(omic), info = omic)
    withr::local_options(list(MultiScholaR.ruv_design_panel = FALSE))
    expect_false(omicGuiRuvDesignEnabled())
    for (omic in c("proteomics", "transcriptomics", kit315Omics)) {
        expect_false(omicGuiRuvDesignEnabled(omic), info = omic)
        expect_false(omicGuiConfig(omic)$norm$ruv_design$enabled, info = omic)
    }
    # the override hides the section: today's tab, Skip among the three modes
    expect_false(grepl('name="norm-ruv_design"', kit315Html(mod_lipid_norm_ui("norm")), fixed = TRUE))
    expect_match(kit315Html(mod_lipid_norm_ui("norm")), 'name="norm-ruv_mode" value="skip"', fixed = TRUE)
})

# ---- T2: the request reaches the panel's choice -----------------------------------------------------------------------

test_that("KIT-315 T2: with the option unset a declared design chosen in the lipid/metab panel reaches the RUV step; legacy choices send today's request", {
    kit315Unset()
    for (omic in kit315Omics) {
        binding <- kit315Binding(omic)
        input <- utils::modifyList(kit315Defaults(omic), list(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be"))
        settings <- kit315Settings(omic, input)
        expect_identical(settings$ruv_mode, "groups_all_features", info = omic)
        step <- omicsRuvStep(binding, settings$ruv_parameters)
        expect_identical(names(step$parameters), omicsRuvDesignParameterNames, info = omic)
        expect_identical(step$parameters$ruv_design, "groups_all_features", info = omic)
        for (mode in c("automatic", "manual")) {
            legacy <- kit315Settings(omic, utils::modifyList(kit315Defaults(omic), list(ruv_design = "legacy", ruv_mode = mode)))
            expect_identical(legacy$ruv_mode, mode, info = paste(omic, mode))
            expect_identical(names(omicsRuvStep(binding, legacy$ruv_parameters)$parameters), omicsRuvParameterNames,
                info = paste(omic, mode))
        }
    }
})

# ---- T3: pre-selection, the single Skip entry, no badge ---------------------------------------------------------------

test_that("KIT-315 T3 (VAL-643): groups_all_features is pre-selected (technical_replicates with technical replicates), every option stays offered; the `none` row is the single Skip entry; the Recommended badge is shown (VAL-643)", {
    for (setting in list(NULL, TRUE)) {
        withr::local_options(list(MultiScholaR.ruv_design_panel = setting))
        for (omic in kit315Omics) {
            info <- paste(omic, if (is.null(setting)) "unset" else "TRUE")
            table <- omicNormRuvRunTable(omic)
            expect_identical(table$selected, "groups_all_features", info = info)
            expect_identical(table$selected_with_technical_replicates, "technical_replicates", info = info)
            for (technical in c(FALSE, TRUE)) {
                expect_identical(omicNormRuvMarkTable(table, technical = technical)$selected,
                    if (technical) "technical_replicates" else "groups_all_features", info = paste(info, technical))
            }
            # nothing is removed: every design stays an option
            expect_true(all(c("groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls", "legacy", "none") %in%
                vapply(table$options, `[[`, "", "id")), info = info)
            # the tier and the recommended field are unchanged; the figures of the Skip entry are its own
            expect_identical(table$recommended, "groups_all_features", info = info)
            tiers <- vapply(table$options, `[[`, "", "tier")
            expect_identical(tiers[vapply(table$options, `[[`, "", "id") == "groups_all_features"], "recommended", info = info)
            none <- Find(\(option) identical(option$id, "none"), table$options)
            expect_identical(c(none$fdp, none$power), c(0.059, 0.003), info = info)
            expect_identical(sum(vapply(table$options, `[[`, "", "label") == "Skip RUV"), 1L, info = info)
            expect_identical(sum(grepl("(default)", vapply(table$options, `[[`, "", "label"), fixed = TRUE)), 0L, info = info)
            expect_identical(omicsUiInputDefaults(kit315Ui(omic))[["norm-ruv_design"]], "groups_all_features", info = info)
        }
    }
    kit315Unset()
    for (omic in kit315Omics) {
        html <- kit315Html(kit315Ui(omic))
        # the Recommended badge is on screen (VAL-643); the legacy radio does not offer a second Skip
        expect_true(grepl("ruv-design-tier-recommended", html, fixed = TRUE), info = omic)
        expect_false(grepl('name="norm-ruv_mode" value="skip"', html, fixed = TRUE), info = omic)
        expect_identical(kit315Defaults(omic)[["ruv_mode"]], "automatic", info = omic)
        # Automatic and Manual stay under `legacy`
        legacy <- Find(\(option) identical(option$id, "legacy"), omicNormRuvRunTable(omic)$options)
        expect_identical(legacy$tier, "legacy", info = omic)
    }
})

# ---- T4: byte-identity guard (passes on base and head) ----------------------------------------------------------------

test_that("KIT-315 T4a: the Skip entry's lipid/metab request, step and identity equal today's legacy Skip request", {
    for (omic in kit315Omics) {
        binding <- kit315Binding(omic)
        entry <- workflowOperationEntry(paste0(binding$prefix, "_ruv"))
        # the Skip entry chosen in the panel, option unset (VAL-643: Skip is no longer the pre-selection)
        kit315Unset()
        default <- kit315Settings(omic, kit315SkipInput(omic))
        default_step <- omicsRuvStep(binding, default$ruv_parameters)
        default_request <- workflowRequestOperation(NULL, entry, NULL, default_step$parameters)
        # today's route: the panel off, the radio at Skip, no design input
        withr::local_options(list(MultiScholaR.ruv_design_panel = FALSE))
        today_input <- utils::modifyList(kit315Defaults(omic), list(ruv_mode = "skip"))
        today_input$ruv_design <- NULL
        today <- kit315Settings(omic, today_input)
        today_step <- omicsRuvStep(binding, today$ruv_parameters)
        today_request <- workflowRequestOperation(NULL, entry, NULL, today_step$parameters)
        expect_identical(default$ruv_mode, "skip", info = omic)
        expect_identical(default, today, info = omic)
        expect_identical(default_step, today_step, info = omic)
        expect_identical(names(default_step$parameters), omicsRuvParameterNames, info = omic)
        expect_identical(default_request, today_request, info = omic)
    }
})

test_that("KIT-315 T4d: a non-GUI request naming the declared none still runs it; Skip chosen after Automatic is still Skip (head behaviour, not a guard)", {
    for (omic in kit315Omics) {
        binding <- kit315Binding(omic)
        kit315Unset()
        default <- kit315Settings(omic, kit315SkipInput(omic))
        declared <- omicsRuvStep(binding, c(default$ruv_parameters, list(ruv_design = "none", ruv_k = NULL, ruv_k_rule = NULL,
            ruv_k_seed = NULL, ruv_control_ids = NULL)))
        expect_identical(names(declared$parameters), omicsRuvDesignParameterNames, info = omic)
        expect_identical(declared$parameters$ruv_design, "none", info = omic)
        after <- kit315Settings(omic, utils::modifyList(kit315Defaults(omic), list(ruv_design = "none", ruv_mode = "automatic")))
        expect_identical(after$ruv_mode, "skip", info = omic)
        expect_identical(after$ruv_parameters$ruv_mode, "skip", info = omic)
    }
})

# The journeys: the same steps through the wrappers the modules call, with the RUV parameters the tab's request carries.
kit315Journey <- function(omic, ruv, env = parent.frame()) {
    lipid <- identical(omic, "lipidomics")
    owner_fn <- if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner
    fixture <- owner_fn(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    da_settings <- list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)
    out <- if (identical(ruv$ruv_mode, "skip")) {
        # A Skip run has no RUV step (the managed route runs it only `if (ruv)`); no supplied list is held.
        kit315Quiet(if (lipid) {
            runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
            runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
            commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete - ready for normalization")
            runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
            runLipidReferenceLog2(owner, 1, config, hydrate = FALSE)
            runLipidReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
            runLipidReferenceCorrelation(owner, "group", 0.5, config, hydrate = FALSE)
            list(da = runLipidReferenceDaAnalysis(owner, getWorkflowStateReference(owner), da_settings, fixture$workflow$contrasts_tbl))
        } else {
            runMetabReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
            runMetabReferenceDuplicateResolution(owner, config, hydrate = FALSE)
            commitWorkflowOmicsStoreStep(owner, "metab_qc_finalize", "metab_qc_complete", config, "QC processing complete - ready for normalization")
            runMetabReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
            runMetabReferenceLog2(owner, 1, config, hydrate = FALSE)
            runMetabReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
            runMetabReferenceCorrelation(owner, "group", 0.5, config, hydrate = FALSE)
            list(da = runMetabReferenceDaAnalysis(owner, getWorkflowStateReference(owner), da_settings, fixture$workflow$contrasts_tbl))
        })
    } else {
        kit315Quiet((if (lipid) lipidDeclarationsJourney else metabDeclarationsJourney)(fixture, ruv))
    }
    record <- buildWorkflowAnalysisRecord(owner)
    ruv_step <- Filter(function(step) isTRUE(step$operation %in% c("lipid_ruv", "metab_ruv")), record$steps)
    long <- if (lipid) "da_lipids_long" else "da_metabolites_long"
    list(out = out, ruv_step = ruv_step, summary = workflowRuvDesignSummary(record), da = as.data.frame(out$da$results[[long]]))
}

test_that("KIT-315 T4b: the Skip-entry journey (RUV step record, methods summary, DA table) equals today's Skip journey, both omics", {
    skip_if_not(workflowOwnerCapable())
    for (omic in kit315Omics) {
        kit315Unset()
        default <- kit315Journey(omic, kit315Settings(omic, kit315SkipInput(omic))$ruv_parameters)
        withr::local_options(list(MultiScholaR.ruv_design_panel = FALSE))
        today_input <- utils::modifyList(kit315Defaults(omic), list(ruv_mode = "skip"))
        today_input$ruv_design <- NULL
        today <- kit315Journey(omic, kit315Settings(omic, today_input)$ruv_parameters)
        # the default is Skip: no RUV step on either side
        expect_length(default$ruv_step, 0L)
        expect_length(today$ruv_step, 0L)
        expect_identical(default$summary, today$summary, info = omic)
        expect_identical(default$da, today$da, info = omic)
    }
})

test_that("KIT-315 T4c: one legacy Automatic lipidomics run chosen in the panel equals today's Automatic run", {
    skip_if_not(workflowOwnerCapable())
    kit315Unset()
    chosen <- utils::modifyList(kit315Defaults("lipidomics"), list(ruv_design = "legacy", ruv_mode = "automatic",
        auto_percentage_min = 5, auto_percentage_max = 10))
    default <- kit315Journey("lipidomics", kit315Settings("lipidomics", chosen)$ruv_parameters)
    withr::local_options(list(MultiScholaR.ruv_design_panel = FALSE))
    today_input <- chosen
    today_input$ruv_design <- NULL
    today <- kit315Journey("lipidomics", kit315Settings("lipidomics", today_input)$ruv_parameters)
    step_of <- function(x) x$ruv_step[[1L]][c("operation", "parameters", "outcomes")]
    expect_identical(step_of(default)$parameters, step_of(today)$parameters)
    expect_identical(default$da, today$da)
})

# ---- T5: a held supplied list -----------------------------------------------------------------------------------------

# The design the panel pre-selects (its last radio update) once the bus holds a list. Written against KIT-312's rule (a held
# list pre-selects `supplied_controls` in every omic): what is observed is the update the panel sends to the radio.
kit315Preselected <- function(omic, held) {
    updates <- list()
    local_mocked_bindings(updateRadioButtons = function(session, inputId, ..., selected = NULL) {
        updates[[length(updates) + 1L]] <<- list(id = inputId, selected = selected)
        invisible(NULL)
    }, .package = "shiny")
    design <- omicGuiConfig(omic)$norm$ruv_design
    bus <- shiny::reactiveValues(state_update_trigger = 0, state_manager = NULL, ruv_control_list = held)
    shiny::testServer(function(input, output, session) registerOmicNormRuvDesign(input, session, bus, design), {
        session$flushReact()
    })
    chosen <- Filter(function(update) identical(update$id, "ruv_design"), updates)
    if (length(chosen)) chosen[[length(chosen)]]$selected else NA_character_
}

test_that("KIT-315 T5 (A-03): a held supplied list pre-selects supplied_controls in lipid and metab, with and without technical replicates; no list leaves the VAL-643 pre-selection", {
    kit315Unset()
    for (omic in kit315Omics) {
        table <- omicNormRuvRunTable(omic)
        for (technical in c(FALSE, TRUE)) {
            info <- paste(omic, technical)
            expect_identical(omicNormRuvMarkTable(table, technical = technical, controls = TRUE)$selected, "supplied_controls", info = info)
            expect_identical(omicNormRuvMarkTable(table, technical = technical, controls = FALSE)$selected,
                if (technical) "technical_replicates" else "groups_all_features", info = info)
        }
        expect_identical(kit315Preselected(omic, c("g1", "g2")), "supplied_controls", info = omic)
        expect_true(kit315Preselected(omic, NULL) %in% c("groups_all_features", NA_character_), info = omic)
    }
})

kit315HeldJourney <- function(listed, ruv, env = parent.frame()) {
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    kit315Quiet({
        runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE, protected_features = listed)
        runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
        commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete - ready for normalization")
        runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
        runLipidReferenceLog2(owner, 1, config, hydrate = FALSE)
        runLipidReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
    })
    kit315Quiet(runLipidReferenceRuv(owner, ruv, config, hydrate = FALSE))
}

test_that("KIT-315 T5: with a held list the default (supplied_controls) run passes the consistency rule; Skip, Automatic and Manual by hand are refused (Skip at the run's start)", {
    skip_if_not(workflowOwnerCapable())
    kit315Unset()
    listed <- c(sprintf("pos_L%02d", 5:16), sprintf("neg_L%02d", 5:16))
    panel_input <- utils::modifyList(kit315Defaults("lipidomics"), list(ruv_design = "supplied_controls", ruv_k_rule = "user",
        ruv_k_user = 1, ruv_control_list = paste(listed, collapse = "\n")))
    supplied <- omicsRuvStep(lipidomicsDeclarationBinding, kit315Settings("lipidomics", panel_input)$ruv_parameters)$parameters
    expect_false(inherits(tryCatch(kit315HeldJourney(listed, supplied), error = function(e) e), "error"))
    for (mode in c("automatic", "manual")) {
        legacy <- utils::modifyList(lipidDeclarationsRuvParameters(), list(ruv_mode = mode))
        expect_s3_class(tryCatch(kit315HeldJourney(listed, legacy), error = function(e) e), "workflow_execution_invalid")
    }
    # Skip never reaches the RUV step: KIT-312's rule is applied where a Skip run starts (managed and in process)
    expect_s3_class(tryCatch(omicsAssertNoProtectedListWithoutRuv(stats::setNames(list(listed), QC_PROTECTED_ARGS_KEY),
        list(ruv_mode = "skip")), error = function(e) e), "workflow_execution_invalid")
    expect_null(omicsAssertNoProtectedListWithoutRuv(list(), list(ruv_mode = "skip")))
})

# ---- T8: the session export records the effective RUV mode (audit F-01) ----------------------------------------------

for (class in c("lipid", "metab")) {
    test_that(paste("KIT-315 T8:", class, "the session export records skip for the Skip entry and the design id for a declared design"), {
        skip_if_not(workflowOwnerCapable())
        kit315Unset()
        testthat::local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL, .package = "MultiScholaR")
        fixture <- kit172Owner(withr::local_tempdir(), kit172Object(kit172Values(315L)$values, class), class)
        withr::defer(try(closeDIAStateAdapter(fixture$owner), silent = TRUE))
        binding <- kit172Binding(class)
        kit172Quiet(commitWorkflowOmicsStoreStep(fixture$owner, paste0(binding$prefix, "_qc_finalize"), paste0(binding$prefix, "_qc_complete"),
            fixture$workflow$config_list, "QC complete"))
        omic <- if (identical(class, "lipid")) "lipidomics" else "metabolomics"
        export <- omicGuiConfig(omic)$norm$export
        collect <- function(input) shiny::isolate(kit172Quiet(
            collectWorkflowOmicsNormSession(binding, fixture$workflow, omicNormReactiveState(), input, "k315", export)))
        defaults <- kit315Defaults(omic)
        # the rendered defaults (hidden legacy radio at Automatic, the design at groups_all_features, VAL-643); the Skip entry: a Skip run
        expect_identical(defaults[["ruv_design"]], "groups_all_features")
        expect_identical(defaults[["ruv_mode"]], "automatic")
        session <- collect(kit315SkipInput(omic))
        expect_identical(session$ruv_mode, "skip")
        written <- new.env()
        kit172Quiet(saveWorkflowOmicsNormSessionArtifacts(binding, session, withr::local_tempdir(),
            list(request_id = "k315-export", timestamp = "20261205_120000"), export,
            writeLinesFn = function(text, path) written$text <- paste(text, collapse = "\n")))
        expect_match(written$text, "- RUV mode: skip", fixed = TRUE)
        # a declared design records its id; the legacy design records the radio
        declared <- defaults
        declared[["ruv_design"]] <- "groups_all_features"
        declared[["ruv_k_rule"]] <- "num_sv_be"
        expect_identical(collect(declared)$ruv_mode, "groups_all_features")
        legacy <- defaults
        legacy[["ruv_design"]] <- "legacy"
        legacy[["ruv_mode"]] <- "manual"
        expect_identical(collect(legacy)$ruv_mode, "manual")
        # a control list held on the bus (audit R-1): the rendered default is supplied_controls and the export records it
        fixture$workflow$ruv_control_list <- c("F001", "F002")
        held <- defaults
        held[["ruv_design"]] <- "supplied_controls"
        held[["ruv_k_rule"]] <- "num_sv_be"
        held_session <- collect(held)
        expect_identical(held_session$ruv_mode, "supplied_controls")
        kit172Quiet(saveWorkflowOmicsNormSessionArtifacts(binding, held_session, withr::local_tempdir(),
            list(request_id = "k315-export-held", timestamp = "20261205_130000"), export,
            writeLinesFn = function(text, path) written$text <- paste(text, collapse = "\n")))
        expect_match(written$text, "- RUV mode: supplied_controls", fixed = TRUE)
    })
}

# ---- T9: the Skip entry takes an earlier run's RUV summary off the tab (audit F-03) ----------------------------------

test_that("KIT-315 T9: a Skip-entry run at its start sets the none result, replacing an earlier declared run's", {
    kit315Unset()
    for (omic in kit315Omics) {
        normData <- omicNormReactiveState()
        earlier <- omicNormRuvDesignResult("groups_all_features", "num_sv_be", 1L, "groups", list(), route = "groups")
        omicNormSetRuvDesignResult(normData, earlier, omic)
        shiny::isolate(expect_identical(normData$ruv_design_result$design, "groups_all_features"))
        expect_false(omicNormSkipEntry(list(ruv_design = "groups_all_features", legacy = FALSE), normData, omic))
        shiny::isolate(expect_identical(normData$ruv_design_result$design, "groups_all_features"))
        choice <- omicNormRuvDesignChoice(list(ruv_design = "none"), omicNormRuvRunTable(omic), omic)
        expect_true(omicNormSkipEntry(choice, normData, omic))
        shiny::isolate(expect_identical(normData$ruv_design_result$design, "none"))
    }
})

test_that("KIT-315 T10: the wording is accurate: the Skip row is labelled \"Skip RUV\" with and without a held list; the help text names Skip and no hidden tier", {
    kit315Unset()
    for (omic in kit315Omics) {
        table <- omicNormRuvRunTable(omic)
        label <- function(t) Find(\(o) identical(o$id, "none"), t$options)$label
        expect_identical(label(omicNormRuvMarkTable(table, FALSE, FALSE)), "Skip RUV")
        marked <- omicNormRuvMarkTable(table, FALSE, TRUE)
        expect_identical(marked$selected, "supplied_controls")
        expect_identical(label(marked), "Skip RUV")
        html <- kit315Html(kit315Ui(omic))
        expect_match(html, "with Skip RUV nothing is corrected", fixed = TRUE, info = omic)
        expect_no_match(html, "in the recommended approach", fixed = TRUE, info = omic)
    }
    expect_match(kit315Html(mod_prot_norm_ui("norm")), "in the recommended approach", fixed = TRUE)
})

# ---- T6: the DA tab ---------------------------------------------------------------------------------------------------

test_that("KIT-315 T6: the DA tab of lipid/metab carries the association-warning node with the option unset, and it renders nothing for the Skip default", {
    kit315Unset()
    expect_match(kit315Html(mod_lipid_da_ui("da")), 'id="da-ruv_association_warning"', fixed = TRUE)
    expect_match(kit315Html(mod_metab_da_ui("da")), 'id="da-ruv_association_warning"', fixed = TRUE)
    for (omic in kit315Omics) {
        expect_null(omicDaRuvAssociationTags(omicDaRuvAssociationLines(NULL, omic)), info = omic)
    }
    withr::local_options(list(MultiScholaR.ruv_design_panel = FALSE))
    expect_false(grepl('id="da-ruv_association_warning"', kit315Html(mod_lipid_da_ui("da")), fixed = TRUE))
})

# ---- T7: proteomics and transcriptomics are unchanged (guard) ----------------------------------------------------------

test_that("KIT-315 T7: proteomics and transcriptomics keep their defaults, tiers, selection and recommendation", {
    kit315Unset()
    expect_identical(omicNormRuvRunTable("proteomics", "LFQ")$selected, "groups_all_features")
    expect_identical(omicNormRuvRunTable("proteomics", "LFQ")$recommended, "groups_all_features")
    expect_identical(omicNormRuvRunTable("proteomics", "DIA_LIMPA")$selected, "groups_all_features")
    expect_identical(omicNormRuvRunTable("transcriptomics")$selected, "groups_all_features")
    expect_identical(omicNormRuvRunTable("transcriptomics")$recommended, "groups_all_features")
    for (omic in c("proteomics", "transcriptomics")) {
        design <- omicGuiConfig(omic)$norm$ruv_design
        expect_null(design$skip_design, info = omic)
        expect_null(design$hidden_tier_labels, info = omic)
        expect_identical(design$tiers[["recommended"]], "Recommended", info = omic)
    }
    expect_identical(omicsUiInputDefaults(mod_prot_norm_ui("norm"))[["norm-ruv_design"]], "groups_all_features")
    expect_match(kit315Html(mod_prot_norm_ui("norm")), "ruv-design-tier-recommended", fixed = TRUE)
    expect_identical(omicsUiInputDefaults(mod_omic_norm_ui("norm", omicGuiConfig("transcriptomics")$norm))[["norm-ruv_design"]],
        "groups_all_features")
})
