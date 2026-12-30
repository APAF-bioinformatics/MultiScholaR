# KIT-030: the lipidomics and metabolomics modules and kernels hold nothing in the global environment.
# What they shared through it (config_list, contrasts_tbl, the filtering-progress trackers) travels on
# workflow_data; the figure writers take their directories as arguments; package helpers resolve by
# namespace; the DA holders keep a state name. The allowlist names the sites that remain by contract.
library(testthat)

omics_module_sources <- function() {
    root <- testthat::test_path("..", "..", "R")
    # KIT-109: the shared layer (mod_omic_*, func_omics_*) holds what the lipid and metab copies held.
    files <- list.files(root, pattern = "^(mod|func)_(lipid|metab|omic|omics)[A-Za-z0-9_]*\\.R$", full.names = TRUE)
    stats::setNames(lapply(files, readLines, warn = FALSE), basename(files))
}

omics_global_hits <- function(sources, pattern, allow = character()) {
    hits <- character()
    for (name in names(sources)) {
        lines <- grep(pattern, sources[[name]], perl = TRUE)
        lines <- lines[!vapply(sources[[name]][lines], function(line) any(vapply(allow, grepl, logical(1), x = line, fixed = TRUE)), logical(1))]
        if (length(lines)) hits <- c(hits, sprintf("%s:%d", name, lines))
    }
    hits
}

test_that("KIT-030: no lipid or metab module or kernel reads or writes the global environment", {
    sources <- omics_module_sources()
    # KIT-109: one or more files per family (the `> 100` count assumed the duplicate copies the series deleted).
    families <- c("^mod_lipid_", "^func_lipid_", "^mod_metab_", "^func_metab_", "^mod_omic_", "^func_omics_")
    missing <- families[!vapply(families, function(family) any(grepl(family, names(sources))), logical(1))]
    expect_identical(missing, character(0))

    # The summaries' `globalEnv` parameter is the script/test seam the module-CI tests drive; its one
    # remaining use is the guarded `project_dirs` write the report templates read by name (the
    # lipidomics and metabolomics templates stop without a global `project_dirs`; KIT-067 owns the
    # templates, the proteomics summary does the same). Nothing else may name the global environment.
    allowed_global_env <- c("globalEnv = .GlobalEnv")
    hits <- omics_global_hits(sources, "\\.GlobalEnv|globalenv\\(\\)|as\\.environment\\(1\\)", allowed_global_env)
    expect_identical(hits, character(0))

    # No assign() or get0()/get()/exists() of the pairs that used to be shared globally.
    shared <- "assign(Fn)?\\(\"(config_list|contrasts_tbl|filtering_progress_[a-z]+|omic_type|experiment_label)\""
    expect_identical(omics_global_hits(sources, shared), character(0))
    lookups <- "(get0|get|exists)\\(\"(config_list|contrasts_tbl|filtering_progress_[a-z]+|project_dirs|omic_type|experiment_label)\""
    expect_identical(omics_global_hits(sources, lookups), character(0))
})

test_that("KIT-030: the super-assignments in the lipid and metab code are the listed local closures", {
    sources <- omics_module_sources()
    # Each is a `<<-` to a variable of the enclosing function (an accumulator inside a tryCatch handler,
    # purrr callback or local helper), never to a global: listed so a new one is a review item.
    # KIT-109: the design validation's accumulators moved to the shared core (func_omics_design_shared.R); the deleted
    # lipid/metab design-validation and duplicates-helper files left the list.
    allowed_files <- c(
        "func_omics_design_shared.R",
        "func_lipid_da_model.R", "func_metab_da_core_engine.R",
        "func_lipid_da_results.R", "func_metab_da_orchestration.R",
        "func_lipid_s4_correlation_methods.R", "func_metab_s4_qc_methods.R",
        # KIT-308: `uncorrected_by_assay` (defined in the ruvIII_C_Varying method body) filled from the lapply callback
        "func_lipid_s4_ruv_methods.R", "func_metab_s4_ruv_methods.R"
    )
    # KIT-261: registerOmicNormRunButtonState's `shown_idle` (R/mod_omic_norm.R), the last state sent to the page:
    # the one line is exempt, so any other `<<-` in that shared module still fails.
    # KIT-350 and KIT-351: `committed` (mod_omic_design.R) and `frames` (mod_omic_design_builder.R) are each an enclosing-function local.
    # VAL-712 FS-02, per line: `exempt_entries` (func_lipid_s4_normalization_methods.R) is defined in the lipidIntensityFiltering
    # method for LipidomicsAssayData and filled from its per-assay callback; `message` (mod_omic_summary.R) is defined in
    # runOmicSummaryServer's export_session_state observer and set from its notify callback. Both are enclosing-function locals.
    # `result$notes` (func_omics_import_files.R) is the list built by the function that defines the `note` helper.
    # Page layout: `held` (mod_omic_da.R), `assignedAt` (mod_omic_design_builder.R), `hand` and `sent`
    # (mod_omic_import_feature_table.R) are each a local of the function that defines the writing closure.
    hits <- omics_global_hits(sources, "<<-", allow = c("shown_idle <<- idle", "committed <<- isTRUE(saved)", "frames <<- vapply(calls,",
        "exempt_entries[[length(exempt_entries) + 1L]] <<- attr(filtered_assay, \"kept_by_exemption\")",
        "if (identical(type, \"error\")) message <<- text",
        "result$notes <<- do.call(rbind, c(list(result$notes), rows))",
        "held[[length(held) + 1L]] <<- list(...)", "assignedAt <<- proc.time()", "hand[[id]] <<- ", "sent[[id]] <<- "))
    files_hit <- unique(sub(":.*$", "", hits))
    expect_identical(setdiff(files_hit, allowed_files), character(0))
})

test_that("KIT-030: the filtering-progress trackers live on the omic's bus inside a session and in the global environment outside one", {
    withr::local_options(list(shiny.testmode = TRUE))
    tracked <- c("filtering_progress_lipidomics", "filtering_progress_metabolomics")
    had <- vapply(tracked, exists, logical(1), envir = globalenv(), inherits = FALSE)
    saved <- lapply(tracked[had], get, envir = globalenv(), inherits = FALSE)
    withr::defer({
        for (name in tracked) if (exists(name, envir = globalenv(), inherits = FALSE)) rm(list = name, envir = globalenv())
        for (name in names(saved)) assign(name, saved[[name]], envir = globalenv())
    })
    for (name in tracked) if (exists(name, envir = globalenv(), inherits = FALSE)) rm(list = name, envir = globalenv())

    # Outside a session: the documented script behaviour (a global object, initialised once).
    expect_identical(workflowOmicsProgressOwner("lipidomics"), globalenv())
    first <- suppressMessages(getFilteringProgressLipidomics())
    expect_s4_class(first, "FilteringProgressLipidomics")
    expect_true(exists("filtering_progress_lipidomics", envir = globalenv(), inherits = FALSE))

    # Inside a session with a registered bus: the bus owns it and the global environment is untouched.
    bus <- shiny::reactiveValues(filtering_progress_metabolomics = NULL)
    session <- shiny::MockShinySession$new()
    shiny::withReactiveDomain(session, {
        registerWorkflowOmicsBus(session, "metabolomics", bus)
        expect_identical(workflowOmicsProgressOwner("metabolomics"), bus)
        progress <- suppressMessages(getFilteringProgressMetabolomics())
        expect_s4_class(progress, "FilteringProgressMetabolomics")
        updated <- updateFilteringProgressMetabolomics(
            progress, "1_Raw_Data", "LCMS_Pos",
            list(LCMS_Pos = list(n_metabolites = 3L, detected_per_sample = NULL, missingness = NULL,
                                 sum_intensity_per_sample = NULL, cv_distribution = NULL, is_metrics = NULL)),
            total_metabolites = 3L
        )
        expect_identical(shiny::isolate(bus$filtering_progress_metabolomics)@steps, "1_Raw_Data")
        expect_identical(shiny::isolate(bus$filtering_progress_metabolomics)@n_metabolites_total, 3)
        # The figure writers never read a workbook's globals inside a session.
        expect_null(workflowScriptGlobal("project_dirs"))
    })
    expect_false(exists("filtering_progress_metabolomics", envir = globalenv(), inherits = FALSE))
})
