# KIT-294 (VAL-458): lipidomics and metabolomics open the normalisation tab with RUV off ("Skip RUV"). The default is the
# `default` of the `ruv_iii` panel of `omicGuiFeatureNorm`, read by one radio button. Legacy Automatic and Manual stay
# offered, a record's mode replays as recorded, and proteomics, DIA and transcriptomics keep their default.
library(testthat)

kit294Omics <- c("lipidomics", "metabolomics")

kit294Config <- function(omic) if (identical(omic, "lipidomics")) omicGuiLipidNorm() else omicGuiMetabNorm()

kit294Ui <- function(omic) if (identical(omic, "lipidomics")) mod_lipid_norm_ui("norm") else mod_metab_norm_ui("norm")

# The tab's HTML with the attribute quotes of the conditions read as typed.
kit294Html <- function(omic) {
    html <- as.character(htmltools::renderTags(kit294Ui(omic))$html)
    for (escaped in c("&#39;", "&#039;", "&#x27;")) html <- gsub(escaped, "'", html, fixed = TRUE)
    html
}

test_that("KIT-294 T1: the lipidomics and metabolomics tabs keep Skip as the legacy mode default (VAL-643: the design list pre-selects groups_all_features) and still offer the three modes", {
    for (omic in kit294Omics) {
        ruv <- kit294Config(omic)$panels$ruv_iii
        expect_identical(unname(ruv$modes), c("automatic", "manual", "skip"), info = omic)
        expect_identical(ruv$default, "skip", info = omic)
        # The pre-selection as the harnesses read it (the checked input of the rendered tab). KIT-315 (VAL-561): with the
        # panel on (the option unset) the authoritative pre-selection is the design radio, whose `none` entry is Skip; the
        # legacy mode radio is reachable only under the `legacy` design and defaults to Automatic there. With the option
        # FALSE (today's tab) the mode radio is the pre-selection.
        expect_identical(omicsUiInputDefaults(kit294Ui(omic))[["norm-ruv_design"]], "groups_all_features", info = omic)  # VAL-643
        expect_identical(withr::with_options(list(MultiScholaR.ruv_design_panel = FALSE),
            omicsUiInputDefaults(kit294Ui(omic))[["norm-ruv_mode"]]), "skip", info = omic)
    }
})

test_that("KIT-294 T2: proteomics, DIA and transcriptomics keep Automatic as their default", {
    expect_identical(omicGuiProteomicsNorm()$panels$ruv_iii$default, "automatic")
    expect_identical(names(omicGuiProteomicsNorm()$panels$ruv_iii$modes)[[1L]], "Automatic")
    expect_identical(omicGuiTrxNorm()$panels$ruv_grid$default, "automatic")
    expect_identical(names(omicGuiTrxNorm()$panels$ruv_grid$modes)[[1L]], "Automatic")
})

# T3: a record's RUV step with `ruv_mode = "automatic"` replays as Automatic under the head's configuration. The recorded
# parameters are decoded as the replay decodes them and the step goes through the binding's replay entry; the per-assay
# optimiser is stubbed to record the mode it receives, so the test reads what reaches the computation, not the radio.
kit294Replay <- list(
    lipidomics = list(binding = quote(lipidomicsDeclarationBinding), owner = "lipidDeclarationsOwner",
        parameters = "lipidDeclarationsRuvParameters", optimiser = "runLipidPerAssayRuvOptimization", prefix = "lipid"),
    metabolomics = list(binding = quote(metabolomicsDeclarationBinding), owner = "metabDeclarationsOwner",
        parameters = "metabDeclarationsRuvParameters", optimiser = "runPerAssayRuvOptimization", prefix = "metab"))

kit294Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

for (omic in kit294Omics) local({
    omic <- omic
    spec <- kit294Replay[[omic]]
    test_that(sprintf("KIT-294 T3: a recorded Automatic %s step replays with Automatic", omic), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        fixture <- get(spec$owner)(root)
        owner <- fixture$owner
        withr::defer(closeDIAStateAdapter(owner))
        config <- fixture$workflow$config_list
        prefix <- spec$prefix
        # The journey up to the step before RUV (as the declarations' journeys run it).
        kit294Quiet({
            if (identical(omic, "lipidomics")) {
                runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
                runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
                commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete")
                runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
                runLipidReferenceLog2(owner, 1, config, hydrate = FALSE)
                runLipidReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
            } else {
                runMetabReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE)
                runMetabReferenceDuplicateResolution(owner, config, hydrate = FALSE)
                commitWorkflowOmicsStoreStep(owner, "metab_qc_finalize", "metab_qc_complete", config, "QC processing complete")
                runMetabReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
                runMetabReferenceLog2(owner, 1, config, hydrate = FALSE)
                runMetabReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
            }
        })
        # The record's parameters of the step, encoded as the record holds them, then decoded as the replay decodes them.
        values <- utils::modifyList(get(spec$parameters)(), list(ruv_mode = "automatic"))
        recorded <- lapply(names(values), function(name) list(name = name, source = "args",
            value = encodeWorkflowRecordValue(values[[name]])))
        parameters <- workflowReplayParameters(recorded, omicsRuvParameterNames)
        expect_identical(parameters$ruv_mode, "automatic")

        received <- character()
        stub <- function(theObject, ruv_mode, params, experiment_paths) {
            received <<- c(received, ruv_mode)
            stop("kit294 stub: the optimiser was reached")
        }
        stubs <- stats::setNames(list(stub), spec$optimiser)
        do.call(testthat::local_mocked_bindings, c(stubs, list(.package = "MultiScholaR")))
        step <- list(operation = paste0(prefix, "_ruv"), state = paste0(prefix, "_ruv_corrected"),
            description = "RUV-III batch correction complete")
        failure <- tryCatch(kit294Quiet(replayWorkflowOmicsStep(eval(spec$binding), owner, step, parameters)),
            error = function(e) e)
        expect_s3_class(failure, "error")
        expect_identical(received, "automatic")
    })
})

test_that("KIT-294 T4: each mode and its parameters are still offered and still reach the run settings", {
    for (omic in kit294Omics) {
        # KIT-315: with the panel on, Skip is the design radio's `none` entry and the legacy radio offers Automatic and Manual.
        html <- kit294Html(omic)
        for (mode in c("automatic", "manual", "skip")) {
            expect_true(grepl(sprintf("input.ruv_mode == '%s'", mode), html, fixed = TRUE), info = paste(omic, mode))
        }
        for (mode in c("automatic", "manual")) {
            expect_true(grepl(sprintf("name=\"norm-ruv_mode\" value=\"%s\"", mode), html, fixed = TRUE), info = paste(omic, mode))
        }
        expect_false(grepl("name=\"norm-ruv_mode\" value=\"skip\"", html, fixed = TRUE), info = omic)
        expect_true(grepl("name=\"norm-ruv_design\" value=\"none\"", html, fixed = TRUE), info = omic)
        today <- withr::with_options(list(MultiScholaR.ruv_design_panel = FALSE), kit294Html(omic))
        expect_true(grepl("name=\"norm-ruv_mode\" value=\"skip\"", today, fixed = TRUE), info = omic)
        for (id in c("norm-ruv_percentage", "norm-ruv_k", "norm-auto_percentage_min", "norm-auto_percentage_max")) {
            expect_true(grepl(sprintf("id=\"%s\"", id), html, fixed = TRUE), info = paste(omic, id))
        }
    }
    settings_of <- function(mode) omicNormRunSettings(list(norm_method = "cyclicloess", ruv_mode = mode,
        auto_percentage_min = 2, auto_percentage_max = 15, ruv_grouping_variable = "group", separation_metric = "max_difference",
        k_penalty_weight = 0.3, adaptive_k_penalty = FALSE, ruv_k = 3, ruv_percentage = 7),
        list(color_var = "group", shape_var = "group"), list(assay_names = "LCMS_Pos"), list(qc = tempdir()),
        list(qc_dir_role = "qc"))
    for (mode in c("automatic", "manual", "skip")) {
        settings <- settings_of(mode)
        expect_identical(settings$ruv_mode, mode)
        expect_identical(settings$ruv_parameters$ruv_mode, mode)
        expect_identical(settings$ruv_parameters$percentage_min, 2)
        expect_identical(settings$ruv_parameters$percentage_max, 15)
        expect_identical(settings$ruv_parameters$manual_k, 3)
        expect_identical(settings$ruv_parameters$manual_percentage, 7)
        expect_identical(settings$ruv_parameters$k_penalty_weight, 0.3)
        expect_false(settings$ruv_parameters$adaptive_k_penalty)
    }
})
