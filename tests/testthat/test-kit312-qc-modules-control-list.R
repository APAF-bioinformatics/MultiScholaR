# KIT-312 (item 2): the quality-filter modules hand the design tab's supplied controls (bus field `ruv_control_list`) to the
# protected filter variants. With a list on the bus the request carries `protected_features`; with none it is the request it
# always was. How each test fails on the base: `qcWithBusControls` / `qcBusControls` are absent there, and the modules'
# requests carry no `protected_features` (by value).

library(testthat)

k312QcBus <- function(listed = NULL, state = "duplicates_removed") {
    manager <- new.env()
    manager$current_state <- state
    shiny::reactiveValues(state_manager = manager, qc_params = list(), ruv_control_list = listed)
}

# Every managed apply of a module is recorded by its parameters (the managed step replaced, as in KIT-251).
k312QcManaged <- function(calls, env = parent.frame()) {
    testthat::local_mocked_bindings(
        workflowSessionApplication = function(...) structure(list(), class = "kit312_application"),
        installWorkflowManagedStep = function(...) list(
            apply = function(parameters, ...) {
                calls$apply[[length(calls$apply) + 1L]] <- parameters
                invisible(NULL)
            },
            cancel = function(...) invisible(NULL),
            active = function() NULL),
        protQcManagedApplyAllowed = function(...) TRUE,
        withDIAStateScope = function(manager, operation) operation(),
        .package = "MultiScholaR", .env = env)
}

k312QcModules <- list(
    list(name = "peptide intensity", server = quote(mod_prot_qc_peptide_intensity_server), apply = "apply_intensity_filter",
        inputs = list(use_strict_mode = FALSE, min_reps_per_group = 1, min_groups = 1, intensity_cutoff_percentile = 0.1)),
    list(name = "peptide replicate", server = quote(mod_prot_qc_peptide_replicate_server), apply = "apply_replicate_filter",
        inputs = list(replicate_group_column = "replicates")),
    list(name = "protein intensity", server = quote(mod_prot_qc_protein_intensity_server), apply = "apply_protein_intensity_filter",
        inputs = list(use_strict_mode = FALSE, min_reps_per_group = 1, min_groups = 1, proteins_intensity_cutoff_percentile = 0.1)),
    list(name = "protein replicate", server = quote(mod_prot_qc_protein_replicate_server), apply = "apply_protein_replicate_filter",
        inputs = list(protein_grouping_variable = "group", parallel_cores = 4)))

k312QcClick <- function(module, workflow) {
    server <- eval(module$server)
    args <- if (grepl("^peptide", module$name)) list(workflow_data = workflow, omic_type = "proteomics", experiment_label = "kit312") else
        list(workflow_data = workflow, experiment_paths = list(source_dir = tempdir(), protein_qc_dir = tempdir()),
            omic_type = "proteomics", experiment_label = "kit312")
    suppressMessages(shiny::testServer(server, args = args, {
        do.call(session$setInputs, module$inputs)
        session$flushReact()
        do.call(session$setInputs, stats::setNames(list(1), module$apply))
        session$flushReact()
    }))
}

test_that("(KIT-312 QC) the bus helpers: a list becomes protected_features, none leaves the request untouched", {
    request <- list(a = 1)
    expect_identical(qcWithBusControls(request, list(ruv_control_list = c("c1", "c2"))),
        list(a = 1, protected_features = c("c1", "c2")))
    expect_identical(qcWithBusControls(request, list()), request)
    expect_identical(qcWithBusControls(request, list(ruv_control_list = character())), request)
    expect_null(qcBusControls(list(ruv_control_list = NULL)))
})

for (module in k312QcModules) {
    local({
        module <- module
        test_that(sprintf("(KIT-312 QC) %s module, managed: the bus list reaches the request; no list, no protected_features", module$name), {
            calls <- new.env(parent = emptyenv())
            calls$apply <- list()
            k312QcManaged(calls)
            k312QcClick(module, k312QcBus(c("ERCC-1", "ERCC-2")))
            expect_length(calls$apply, 1L)
            if (length(calls$apply)) expect_identical(calls$apply[[1L]]$protected_features, c("ERCC-1", "ERCC-2"))
            calls$apply <- list()
            k312QcClick(module, k312QcBus(NULL))
            expect_length(calls$apply, 1L)
            if (length(calls$apply)) expect_false("protected_features" %in% names(calls$apply[[1L]]))
        })
    })
}

test_that("(KIT-312 QC) in process, the four proteomics steps put the bus list in the request they run", {
    seen <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(
        runDIAReferencePeptideGroups = function(workflowData, section, parameters, ...) {
            seen[[section]] <- parameters
            invisible(NULL)
        },
        assertProtQcHeadNotNormalised = function(...) invisible(NULL),
        assertQcStepNotApplied = function(...) invisible(NULL),
        workflowActionSpec = function(name) list(name = name, default_variant = "whole"),
        validateWorkflowActionParameters = function(...) invisible(NULL),
        workflowExecutionPolicy = function(...) NULL,
        getDIAStateReference = function(...) NULL,
        computeDIAReferenceProteinIntensityFilter = function(manager, reference, parameters, ...) {
            seen$protein_intensity <- parameters
            stop("kit312 stop")
        },
        computeDIAReferenceProteinReplicateFilter = function(manager, reference, parameters, ...) {
            seen$protein_replicate <- parameters
            stop("kit312 stop")
        },
        .package = "MultiScholaR")
    for (listed in list(c("ERCC-1", "ERCC-2"), NULL)) {
        rm(list = ls(seen), envir = seen)
        workflow <- k312QcBus(listed)
        shiny::isolate({
            runPeptideIntensityApplyStep(workflow, FALSE, 1, 1, 0.1)
            runPeptideReplicateApplyStep(workflow, "replicates")
            try(runProteinIntensityFilterApplyStep(workflow, FALSE, 1, 1, 0.1), silent = TRUE)
            try(runProteinReplicateFilterApplyStep(workflow, list(), "group", 1), silent = TRUE)
        })
        for (key in c("peptideIntensityFiltering", "removePeptidesWithOnlyOneReplicate", "protein_intensity", "protein_replicate")) {
            expect_identical(seen[[key]][["protected_features"]], listed, info = key)
        }
    }
})

for (omic in c("lipidomics", "metabolomics")) {
    test_that(sprintf("(KIT-312 QC) %s intensity filter tab: the step carries the bus list; none, no protected_features", omic), {
        config <- omicGuiConfig(omic)
        captured <- new.env(parent = emptyenv())
        captured$steps <- list()
        testthat::local_mocked_bindings(
            omicQcHeadMetadata = function(...) invisible(NULL),
            assertOmicQcHeadNotNormalised = function(...) invisible(NULL),
            runWorkflowOmicsQcAction = function(binding, workflow_data, step, ...) {
                captured$steps[[length(captured$steps) + 1L]] <- step
                invisible(NULL)
            },
            .package = "MultiScholaR")
        for (listed in list(c("ERCC-1", "ERCC-2"), NULL)) {
            captured$steps <- list()
            workflow <- shiny::reactiveValues(state_manager = "owner", ruv_control_list = listed)
            suppressMessages(shiny::testServer(mod_omic_qc_intensity_server, args = list(workflow_data = workflow,
                omic_type = omic, experiment_label = "kit312", config = config), {
                session$setInputs(intensity_cutoff_percentile = 10, proportion_below_cutoff = 0.5, min_values_per_group = 2, min_groups = 1)
                session$setInputs(apply_filter = 1L)
            }))
            expect_length(captured$steps, 1L)
            if (length(captured$steps)) expect_identical(captured$steps[[1L]]$parameters[["protected_features"]], listed)
        }
    })
}

test_that("(KIT-312 QC) transcriptomics expression filter: the managed commit and the in-process run carry the bus list", {
    seen <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(
        assertOmicQcHeadNotNormalised = function(...) invisible(NULL),
        readWorkflowOmicsMetadata = function(...) list(class = "TranscriptomicsAssayData"),
        workflowOmicsManagedActions = function(...) NULL,
        runTrxReferenceExpressionFilter = function(manager, config, ..., protected_features = NULL) {
            seen$protected <- protected_features
            stop("kit312 stop")
        },
        .package = "MultiScholaR")
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    for (listed in list(c("ERCC-1", "ERCC-2"), NULL)) {
        seen$protected <- "unset"
        workflow <- list(state_manager = new.env(), config_list = list(), ruv_control_list = listed)
        suppressMessages(runTrxQcExpressionFilter(workflow, shiny::reactiveVal(NULL), new.env()))
        expect_identical(seen$protected, listed)
    }
})
