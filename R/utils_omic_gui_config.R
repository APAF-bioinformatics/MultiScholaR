# KIT-102 W1: the omic GUI configuration contract (kit-101 design 4.1 to 4.4, values 4.11) and its
# validator. One plain list per omic with the groups `shell`, `binding` and `import`. It holds data,
# references to core functions (`utils_workflow_*`, `func_*`) and component ids, never a server
# or UI function. Every value is the one the GUI had at HEAD c1041c56 (before KIT-102), with the
# file:line it comes from there. KIT-102 W5 deleted the lipid and metab import helper files and the
# trx import section; in the provenance notes, `ui`, `processing`, `selection` and `output` are the
# lipid import's UI, processing, selection and output helper files at c1041c56 (for metab, `ui` is
# mod_metab_import_ui.R and `processing` and `display` its processing and display helper files) and
# `trx` is mod_transcriptomics.R at c1041c56. The values now render through the frame
# (mod_omic_import.R) and its source panels (mod_omic_import_feature_table.R,
# `protImportPanelUi` in mod_prot_import_ui.R). `import$preview` and `import$process` are the core's
# (`utils_workflow_omics_import.R`, `func_trx_counts.R`, `func_prot_import_*.R`); trx adds its count
# policy as `import$check`.
#
# KIT-103 W1 adds the `design` group (design 4.5) with the values the design tab and builder have at
# HEAD 3c657c14 (unchanged in R/ since 283f5eee), with their file:line there. KIT-103 W4 to W6
# deleted most of those design files (the lipid design helpers, mod_metab_design_builder_server.R,
# mod_metab_design_import_helpers.R, mod_metab_design_validation.R, the design section of
# mod_transcriptomics.R and mod_prot_design_builder_display_helpers.R), so the design group's
# file:line notes are provenance at 3c657c14; the values now render through the shared design tab
# and builder (mod_omic_design.R, mod_omic_design_builder.R). KIT-103 W7 wired the function fields
# to the core (`func_omics_design_shared.R`, `func_trx_design.R`, the declaration files,
# `utils_workflow_dia_state.R` and the proteomics annotation files) and made the ones every omic
# carries required (`validate`, `build_object`, `group_levels`; the feature-table import's
# `reader`, `record_design_file` and `check_files_first`), as KIT-102 W7 did for the import.
#
# KIT-104 W1 adds the `qc` group (design 4.6) with the values the QC tab and its sub-tabs have at
# HEAD b423b764 (R/ unchanged since f0e90318, the QC files since 321c2294), with their file:line
# there: the title, the tabset, the groups of sub-tabs (a component id each: the shared sub-tabs
# `omic_qc_*`, trx's filter plugin and proteomics' plugins, `mod_<component>_ui/server`), the start
# and completion, the tracking figure, the ITSD analysis, the finalise's per-omic differences, and
# the texts and notification ids the shared sub-tabs render per omic. KIT-104 W5 and W6 deleted
# seven of those files (the lipid intensity and duplicate helper files, mod_metab_qc_itsd.R and four
# metab helper files) and W7 the proteomics coordinator's body, so the qc group's file:line notes are
# provenance at b423b764; the values now render through the shared QC shell and sub-tabs
# (mod_omic_qc.R, mod_omic_qc_tabs.R). KIT-104 W8 made the
# finalise's function fields (`filtering_figure`, `finalize_alignment`), wired to the core by W2 to
# W6, required with the finalise sub-tab, which every feature omic has; `finalize_shell` (trx only)
# stays optional.
#
# KIT-105 W1 adds the `norm` group (design 4.7) with the values the lipid and metab normalisation
# tabs have at HEAD 9a98e765 (the lipid and metab norm files unchanged since 55a53d44), with their
# file:line there: the option sections in order with their options, the QC tabs, the stage grid, the
# RUV tab's texts, the managed run and correlation, the pre-QC on tab entry, the export's per-omic
# values, the ITSD selection table builder, the test ids and the per-omic display values of design
# D7 (the skip-correlation flag order, the final PCA's placeholder sizes). Proteomics (KIT-111) has
# none yet: its `norm` is NULL. The in-process run and correlation and the export's collector and
# saver are the core's (KIT-105 W2/W4) and required since KIT-105 W6. KIT-110 W3 adds trx's group
# (`omicGuiTrxNorm`, from mod_trx_norm.R and mod_transcriptomics.R at 38d9d25e): its option
# sections, its own run and reset handlers (the core's, utils_workflow_trx_norm.R) and the stage
# grid's fixed assay, file stem, stage prefixes and registered rows. Since then the validator
# requires a field only with the tab or panel that uses it (KIT-110 D8): the ITSD table with the
# `itsd` tab; the correlation, skip-correlation flags, final PCA and managed-correlation notice with
# the `correlation_filter` tab; the export with the `export` panel.
#
# KIT-106 W1 adds the `da` group (design 4.8, the ticket's D1 and D8) for all four omics, with the
# values the DA tabs have at the KIT-106 start commit b75561de (R/ unchanged since 46ec9e01), with
# their file:line there: the tab and status key, the test ids, the model (the formula input, or trx's
# model shown), the threshold and fold-change inputs, the table's columns, the summary, the nouns, the
# results tabs, the assay and table-filter rules, the views (static volcano, heatmap, table), the run
# and its source, the session load and its assay check, the refusal order (`preflight_first`), the
# texts, the download and proteomics' plugins (init, load, run, archive). Function fields are the
# core's; those still in an R/mod_*.R file at the start commit (lipid's preflight, trx's model text,
# static volcano, source read, contrast entries and export report) are wired when W2 moves them.
# `testids`, `summary`, `tabs` and `table_filter` are required with D8's always-required fields, as
# every omic carries them.
#
# KIT-107 W1 adds the `enrichment` group (design 4.9, the ticket's D1 and D9): proteomics' enrichment
# tab at the KIT-107 start commit 8e7294b6 (R/ unchanged since b9820d9e; the ten enrichment module
# files since 3880ddb0), with each value's file:line there: the tab, its status key and value, the
# declaration and its run, the DA source, the identifier column, the cutoffs, the correction, the
# excluded IEA flag, the taxon and its prefill, the result services, the organism filter's toggle and
# the completed state's name. Lipid, metab and trx carry `enrichment = NULL` (no enrichment tab). The
# function fields whose functions are still in R/mod_prot_enrich_*.R at the start commit
# (`organism`, `annotation`, `kernel`, and the organism filter's `mapping` and `apply`) are optional
# and absent until the W2 merge wires them; W4 makes them required. The declared parameters and the
# background are the declaration's, not repeated here; labels and help texts stay in the markup (D1).
#
# KIT-108 W1 adds the `summary` group (design 4.10, the ticket's D1, D4 and D9) for all four omics: the Summary &
# Export tab at the KIT-108 start commit 5be34ee5 (R/ identical to a19a6bf2 and to kit_107's source 8b92d7ac), with
# each value's file:line there: the module id and test id prefix, the label placeholder and description, the final
# state, the record's owner class, the publication copy (its gate, its required artifacts and the `project_dirs`
# global's lookup), the integration export (its file name, managed operation, in-process writer and trx's gate on the
# RUVIII export), the report (its template directory, template, label and template status), the export steps (trx's
# RUVIII export, D4) and the texts that differ per omic. The function fields whose functions are still in an R/mod_*.R
# file at the start commit (proteomics' final state, copy gate, integration file name and writer, report template and
# status; trx's final state, integration writer and the export step's choices, availability, parameters and status
# text; every omic's session-state payload) are optional and absent until the W3 (lipid, metab, trx) and W4
# (proteomics) merges wire them; W6 makes them required.

# ------------------------------------------------------------------------------------------------
# The entry point.
# ------------------------------------------------------------------------------------------------

#' The shared GUI layer's configuration of one omic, validated.
#' @param omic_type One of `proteomics`, `lipidomics`, `metabolomics` or `transcriptomics`.
#' @return A plain list with the groups `shell`, `binding`, `import`, `design`, `qc`, `norm`, `da`,
#'   `enrichment` and `summary`.
#' @noRd
omicGuiConfig <- function(omic_type) {
    builders <- list(proteomics = omicGuiConfigProteomics, lipidomics = omicGuiConfigLipidomics,
        metabolomics = omicGuiConfigMetabolomics, transcriptomics = omicGuiConfigTranscriptomics)
    if (!is.character(omic_type) || length(omic_type) != 1L || !omic_type %in% names(builders)) {
        cli::cli_abort(
            "{.arg omic_type} must be one of {.val {names(builders)}}, not {.val {omic_type}}.",
            class = "omic_gui_config_invalid")
    }
    validateOmicGuiConfig(builders[[omic_type]]())
}

# ------------------------------------------------------------------------------------------------
# The validator.
# ------------------------------------------------------------------------------------------------

#' Check an omic GUI configuration: each required field present with its type, the runner and the
#' other choices, every reference a function, the tab and status keys unique.
#' @param config A configuration, as `omicGuiConfig()` builds it.
#' @return `config`, invisibly. Otherwise an `omic_gui_config_invalid` error naming the field.
#' @noRd
validateOmicGuiConfig <- function(config) {
    if (!is.list(config)) omicGuiConfigAbort("config", "must be a list")
    schema <- omicGuiConfigSchema()
    groups <- c(shell = "named_list", binding = "named_list", import = "named_list",
        design = "named_list", qc = "named_list", norm = "named_list_or_null", da = "named_list",
        enrichment = "named_list_or_null", summary = "named_list")
    checkOmicGuiFields(config, groups)
    validateOmicGuiShell(config$shell, schema)
    validateOmicGuiBinding(config$binding, config$shell$omic_type, schema)
    validateOmicGuiImport(config$import, schema)
    validateOmicGuiDesign(config$design, config, schema)
    validateOmicGuiQc(config$qc, config$shell$routes, schema)
    if (!is.null(config$norm)) validateOmicGuiNorm(config$norm, schema)
    validateOmicGuiDa(config$da, schema)
    if (!is.null(config$enrichment)) validateOmicGuiEnrichment(config$enrichment, schema)
    validateOmicGuiSummary(config$summary, config$shell, schema)
    invisible(config)
}

#' The contract's fields and their types (design 4.2 to 4.5), by group. The type codes are
#' `omicGuiFieldHasType`'s.
#' @noRd
omicGuiConfigSchema <- function() {
    list(
        shell = c(omic_type = "chr1", prefix = "chr1", testid = "chr1", label = "chr1_or_null",
            label_lower = "chr1", header_icon = "chr1_or_null", tabset_id = "chr1",
            tab_style = "chr1", routes = "chr", tabs = "list", bus = "named_list",
            bus_registration = "chr1"),
        shell_optional = c(chain_rules = "named_list", extras = "chr"),
        tab = c(status_key = "chr1", value = "chr1", module_id = "chr1", component = "chr1",
            title = "chr1", icon = "chr1", testid = "chr1", step_name = "chr1", step_icon = "chr1"),
        binding = c(binding = "list", runner = "chr1", owner = "ref", read_state = "ref",
            read_metadata = "ref"),
        dia_binding = c(omic_type = "chr1", routes = "chr", route_for_format = "ref", owner = "ref",
            read_state = "ref", read_metadata = "ref", import_metadata = "refs"),
        import = c(source_panel = "chr1", title = "chr1", formats = "named_chr",
            default_format = "chr1", detect = "ref", help = "chr", success_text = "chr1",
            preview = "ref", process = "ref"),
        import_optional = c(route_choice = "named_chr", default_route = "chr1", aux_inputs = "chr0",
            testids = "named_chr", validate_mapping = "ref", check = "ref"),
        feature_table = c(format_heading = "chr1", assay_name = "chr1", id_label = "chr1",
            id_custom_label = "chr1", id_custom_placeholder = "chr1", annotation_label = "chr1",
            annotation_custom_placeholder = "chr1", second_assay = "lgl1", id_mapping_key = "chr1",
            aux_inputs = "chr0", validate_mapping = "ref", inputs = "named_chr",
            outputs = "named_chr", testids = "named_chr", status_modes = "named_list",
            format_labels = "named_chr", validation_noun = "chr1", assay_names = "named_list",
            notification_id = "chr1", refusal_prefix = "chr1", summary_file = "chr1",
            count_key = "chr1"),
        second_assay = c(second_assay_columns = "lgl1", readers = "refs"),
        assay_names = c(rule = "chr1", path_pattern = "chr1", messages = "named_chr"),
        # KIT-103: `run_order` is required and has no shared default.
        design = c(module_id = "chr1", help = "chr1", formula_default = "chr1", run_order = "ref",
            run_order_rule = "chr1", record_provenance = "ref", state_name = "by_route",
            state_description = "by_route", data_adapter = "chr1",
            design_import = "named_list_or_null", commit = "chr1", builder_ui = "chr1",
            record_excluded_runs = "lgl1", label_lower = "chr1", multi_assay_banner = "lgl1",
            no_data_text = "chr1", preview_text = "chr1", preview_assays = "lgl1",
            testids = "named_chr0", builder_texts = "named_chr", group_levels = "ref_or_null",
            validate = "ref_or_null", build_object = "ref"),
        design_optional = c(annotation_step = "refs"),
        design_wide = c(id_mapping_key = "chr1"),
        design_shared_builder = c(multi_assay_note = "chr1", matrix_heading = "chr1"),
        builder_texts = c(save_success = "chr1", no_assignment = "chr1",
            contrast_group_prefix = "chr1", contrast_as_is = "chr1", replicate_suffix = "chr1"),
        design_import = c(plugin = "chr1", import_dir_path = "chr1"),
        design_import_feature_table = c(id_candidates = "named_list", qc_baseline = "ref",
            preflight = "lgl1", preflight_contrasts = "lgl1", state_description = "chr1", reader = "ref",
            record_design_file = "lgl1", check_files_first = "lgl1"),
        id_candidates = c(id = "chr", annotation = "chr"),
        dia_design = c(initial_state = "ref", rename = "ref", subset = "ref", commit = "chr1"),
        # KIT-104 W1 (design 4.6). `complete_state` and `itsd` are NULL where the omic has none.
        qc = c(title = "chr1", tabset_id = "by_route", groups = "list", auto_init = "lgl1",
            complete_state = "route_map_or_null", itsd = "named_list_or_null", texts = "named_chr0",
            notification_ids = "named_chr0"),
        # KIT-104 W6 (F104-04): the finalise's shell read, `function(binding, manager)`, for an omic
        # whose class cannot be rebuilt as the generic shell (trx); optional.
        qc_read = c(finalize_shell = "ref"),
        qc_group = c(id = "chr1_or_null", title = "chr1_or_null", component = "chr1_or_null",
            tabs = "list"),
        qc_tab = c(id = "chr1", title = "chr1", component = "chr1", routes = "chr",
            needs_paths = "lgl1"),
        # Required with the shared finalise sub-tab; its function fields since KIT-104 W8, once their
        # functions were in the core (every feature omic carries them).
        qc_finalize = c(finalize_zero_rows = "lgl1", finalize_opens_norm = "lgl1",
            finalize_per_assay = "lgl1", filtering_figure = "ref", finalize_alignment = "ref"),
        qc_itsd = c(name_columns = "chr", metrics = "ref", quant = "ref", tip = "chr1"),
        # The texts and the notification ids each shared sub-tab renders, by its component.
        qc_texts = list(
            omic_qc_intensity = c("intensity_heading", "intensity_help", "intensity_proportion_help",
                "intensity_original_label", "intensity_working", "intensity_result_heading",
                "intensity_total", "intensity_success", "intensity_error"),
            omic_qc_duplicates = c("duplicates_help", "duplicates_none"),
            omic_qc_itsd = "itsd_pattern_help",
            omic_qc_finalize = c("finalize_total_label", "finalize_id_label", "finalize_total",
                "finalize_no_assays", "finalize_no_design")),
        qc_notifications = c(omic_qc_intensity = "intensity", omic_qc_duplicates = "duplicates",
            omic_qc_itsd = "itsd"),
        # KIT-105 W1 (design 4.7), checked when the omic has the group. KIT-110 D8: these always; the
        # others with the tab or panel that uses them (`norm_by_tab`, `norm_by_panel`), or by type when present.
        norm = c(module_id = "chr1", panels = "named_list", plot_tabs = "chr", stage_labels = "chr",
            assay_slots = "int1", ruv_heading = "chr1", ruv_help = "chr1", testids = "named_chr"),
        # KIT-120 W1: the fields of the frame's own actions, required unless the omic registers its own server
        # (`norm$server`): the run and the pre-QC on entry always, the others with their tab or panel.
        norm_frame = c(run = "named_list", pre_qc_on_entry = "lgl1"),
        norm_frame_by_tab = list(
            correlation_filter = c(correlation = "named_list", skip_correlation_flags = "chr1", final_pca = "named_list",
                # KIT-105 W5 (D7): whether a failed managed correlation is also shown as an error notification.
                managed_correlation_notify = "lgl1")),
        norm_frame_by_panel = list(export = c(export = "named_list")),
        # KIT-120 W1: the Post-Normalisation QC tab's heading and help (`norm_post_norm_qc`).
        norm_by_tab = list(itsd = c(itsd_table = "ref"), post_norm_qc = c(post_norm_qc = "named_list")),
        norm_post_norm_qc = c(heading = "chr1", help = "chr1"),
        # KIT-110 D3, D4, D7: an omic's own reset handler; the stage grid's fixed assay names, file stem, stage file
        # prefixes (`norm_stage_prefixes`) and registered assay rows.
        # KIT-120 W1: an omic's own server registrations, by name as the DA plugins are (a module function in an
        # R/mod_*.R file: `server(input, output, session, context)`, its actions and its outputs, in place of the frame's); the QC directory's key in the experiment paths (else the binding's
        # `qc_dir_role`); whether the stage grid shows an assay label row (shown unless FALSE) and names its files
        # `<stage prefix>_<kind>.png`, with no assay stem; the id of a UI output under the correlation tab's summary.
        # KIT-122 (audit F5): whether the RUV QC tab shows one result's plot, summary and table as static outputs (the
        # library's `omicNormRuvSingleResult`) in place of the per-assay `ruv_qc_ui`.
        norm_optional = c(reset = "ref", assay_names = "chr", image_stem = "chr1", stage_prefixes = "named_chr",
            output_assay_slots = "int1", server = "chr1", qc_dir = "chr1", assay_labels = "lgl1", image_stemless = "lgl1",
            correlation_slot = "chr1", ruv_single_result = "lgl1",
            # KIT-129 W2: the RUV design presets (`validateOmicGuiRuvDesign`), checked when the group has them.
            ruv_design = "named_list"),
        # KIT-129 W2 (ticket sections 1 and 2): the RUV design presets. `enabled` is the gate of the panel
        # section; `tiers` the tier labels; `k_rules` the rules for k with the texts shown beside the choice;
        # `tables` one preset table per route family, the first the one rendered, `route_tables` the workflow
        # types that take another; `conditions` the conditions the omic's simulations cover, shown once.
        norm_ruv_design = c(enabled = "lgl1", testid = "chr1", tiers = "named_chr", k_rules = "named_list",
            tables = "named_list"),
        norm_ruv_design_optional = c(route_tables = "named_chr", conditions = "chr1", skip_design = "chr1", hidden_tier_labels = "chr"),
        norm_ruv_tiers = c("recommended", "valid_with_conditions", "legacy", "none"),
        norm_ruv_k_rules = c("num_sv_be", "sweep_bounded", "user"),
        norm_ruv_k_rule = c(label = "chr1", reads = "chr1", pros = "chr1", cons = "chr1", diagnostic = "chr1"),
        # A table: the design selected when the tab opens, the recommended one, its options; the design selected
        # when the design matrix declares technical replicates, by type.
        norm_ruv_table = c(selected = "chr1", recommended = "chr1", options = "list"),
        # KIT-129 fourth pass item 2: the table's features in words, its texts (reasons, labels and refusals of the
        # run; one wording table, `omicGuiRuvTexts`) and the k rules the run path does not take on this route, with
        # the reason.
        norm_ruv_table_optional = c(selected_with_technical_replicates = "chr1", selected_with_batch = "chr1",
            features = "chr1", texts = "named_chr", k_rules_not_offered = "named_chr"),
        # Every table offers each of these once (the user's rule: every design in every omic); a route may add
        # the optional ones.
        norm_ruv_designs = c("groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls",
            "legacy", "none"),
        norm_ruv_designs_optional = c("legacy_correction", "batch_in_model", "groups_all_features_batch"),
        # An option: `status` says whether its figure is measured, pending (a simulation still running) or
        # unavailable (with the reason). A measured option carries `norm_ruv_figure`; no other carries a number.
        norm_ruv_option = c(id = "chr1", tier = "chr1", label = "chr1", description = "chr1", tooltip = "chr1",
            note = "chr1", status = "chr1", source = "chr1", test_form = "chr1", k_rules = "chr0"),
        norm_ruv_option_optional = c(replicate_structure = "chr1", control_rule = "chr1", fdp = "num1",
            fdp_where = "chr1", power = "num1", single_scenario = "lgl1", k_rule = "chr1", k_rules_pending = "chr",
            k_rule_figures = "named_list",
            unavailable = "chr1",
            # KIT-129 fourth pass item 2: a precondition on the design (`technical_replicates` or
            # `no_technical_replicates`; the reason is the table's text of that name), and a reason the run path does
            # not take the option on this route (the option keeps its figure).
            needs = "chr1", not_offered = "chr1"),
        norm_ruv_status = c("measured", "pending", "unavailable"),
        norm_ruv_figure = c("fdp", "fdp_where", "power"),
        norm_stage_prefixes = c("pre_norm", "post_norm", "ruv_corrected"),
        # `run` and `correlation`: the managed function and its in-process twin (the core's; D6).
        norm_action = c(managed = "ref", in_process = "ref"),
        # KIT-110 D4: an omic's own run handler and the settings it takes from the tab's inputs.
        norm_run_optional = c(settings = "ref", handler = "ref"),
        # `export`: the per-omic values (D7, P-18), and the core's collector and saver.
        norm_export = c(prefix = "chr1", counts_field = "chr1", samples = "chr1", progress = "named_list",
            summary_time = "chr1", collect = "ref", save = "ref"),
        norm_export_own = c(handler = "ref", restore = "ref"),
        # KIT-105 W5 (D7): the export's progress display: the gathering step's text, the closing step's text (none
        # when empty) and whether the saver steps the display through its files.
        norm_export_progress = c(gather = "chr1", complete = "chr0", steps = "lgl1"),
        norm_testids = c(method = "chr1", ruv_mode = "chr1", run = "chr1", export = "chr1", reset = "chr1"),
        # KIT-110 D8: the panels that need a test id (`run` always; `reset` optional).
        norm_testid_panels = list(method = "between_sample", ruv_mode = c("ruv_iii", "ruv_grid"), export = "export"),
        # The managed final PCA's placeholders (D7: "Preparing ..." and "Error: ..." text sizes).
        norm_final_pca = c(preparing_size = "num1", error_size = "num1"),
        # The shared panel library's option sections, in their order, and each one's options.
        norm_panels = list(aesthetics = character(), itsd = c(aggregation = "named_chr"),
            log2 = c(offset = "num1"), between_sample = c(methods = "named_chr", default = "chr1"),
            # KIT-110 D2: trx's TMM/logCPM and RUV grid.
            tmm_logcpm = character(),
            # KIT-120 W1: the manual k may be unset (proteomics fills it from the canonical correlation).
            ruv_iii = c(modes = "named_chr", default = "chr1", percentage = "num1", k = "num1_or_null", noun = "chr1"),
            ruv_grid = c(modes = "named_chr", default = "chr1", percentage_min = "num1", percentage_max = "num1",
                percentage_step = "num1", k_penalty_weight = "num1", percentage = "num1", k = "num1"),
            actions = character(), export = c(button = "chr1"),
            # KIT-120 W1: a download button (proteomics' S4 compatibility file; its handler is the omic's server's).
            s4_download = c(button = "chr1", label = "chr1", help = "chr1")),
        # KIT-120 W1: a section's own texts in place of the library's, by type when present; the RUV-III section's help
        # texts by name (`norm_ruv_help`).
        norm_panel_optional = list(between_sample = c(help = "chr1"), ruv_iii = c(help = "named_chr"),
            actions = c(run_label = "chr1"), export = c(label = "chr1", help = "chr1")),
        norm_ruv_help = c("grouping", "automatic", "range", "metric", "penalty", "adaptive", "manual", "manual_k", "skip",
            "skip_alternative"),
        # The QC tabs a frame can show, in their order.
        norm_plot_tabs = c("itsd", "ruv", "pca", "density", "rle", "correlation", "post_norm_qc", "correlation_filter", "log"),
        # KIT-106 W1 (design 4.8, D1, D8): the DA tab. These always; `views$heatmap` with the heatmap tab;
        # `session_load` with the load section (its test id) unless the `load` plugin renders it; `run` unless the
        # `run` plugin is present; `source` unless the `init` plugin is present; the rest by type when present.
        da = c(module_id = "chr1", status_key = "chr1", testids = "named_chr", model = "named_list",
            threshold = "named_list", lfc = "named_list", columns = "named_list", summary = "named_list",
            tabs = "named_chr", assays = "chr1", table_filter = "chr1", views = "named_list", texts = "named_chr",
            download = "named_list"),
        da_optional = c(status_keys = "chr", nouns = "named_chr", status_text = "ref", preflight = "ref",
            preflight_first = "lgl1", contrast_entries = "ref", contrast_entry = "ref", plugins = "named_chr",
            ruv_omic = "chr1", significance_choice = "lgl1", test_choice = "lgl1"),
        # `editable`: the formula input (its label, default and help); otherwise the model shown (its heading,
        # output and help), with its text and realised formula by type when present.
        da_model = c(editable = "lgl1", help = "chr"),
        da_model_editable = c(label = "chr1", default = "chr1"),
        da_model_shown = c(heading = "chr1", output = "chr1"),
        da_model_optional = c(text = "ref", formula = "ref"),
        da_input = c(label = "chr1", value = "num1", min = "num1", max = "num1", step = "num1"),
        da_lfc = c(tested = "lgl1"),
        # The table's columns: an omic that names its identifier by the object's slot (`id_slot`) has no `id`.
        da_columns = c(fold_change = "chr1", pvalue = "chr1", significance = "chr1"),
        da_columns_optional = c(id = "chr1", label = "chr1", id_slot = "chr1", significance_label = "chr1"),
        da_summary = c(noun = "chr1", significance_label = "chr1"),
        da_tabs = c("volcano", "heatmap", "table"),
        da_texts = c(status_waiting = "chr1", contrasts_none = "chr1"),
        da_texts_optional = c(status_ready = "chr1", status_not_ready = "chr1", status_ready_n = "chr1", title = "chr1", run_button = "chr1"),
        da_static_volcano = c(output = "chr1", show_labels = "lgl1", n_labels = "num1"),
        da_heatmap = c(kernel = "ref", labels_argument = "chr1", tree_cut = "named_list", save_prefix = "chr1",
            save_note = "lgl1"),
        da_tree_cut = c(default = "chr1", n_clusters = "num1", cut_height = "num1", min_cluster_size = "num1"),
        da_table = c(significance = "chr1", max_rows = "num1"),
        da_download = c(stem = "chr1", extension = "chr1"),
        da_run = c(managed = "ref", in_process = "ref"),
        da_source = c(class = "chr1", no_data = "chr1"),
        da_session_load = c(file = "chr1", assay_rule = "chr1", assay_message = "chr1"),
        da_session_load_own = c(handler = "ref", register = "ref", chooser = "chr1", help = "chr1"),
        da_plugins = c("init", "load", "run", "archive"),
        # KIT-107 W1 (design 4.9, D1, D9): the enrichment tab, checked when the omic has the group. The function
        # function groups `organism`, `annotation` and `kernel` (the core's, wired at the W2 merge) are required since
        # KIT-107 W4 and checked whole; `organism_filter` is NULL or its toggle's bus key (`mixed_species_from`) with
        # its `mapping` and `apply`.
        enrichment = c(module_id = "chr1", status_key = "chr1", tab_value = "chr1", operation = "ref", run = "ref",
            da_source = "named_list", id_column = "named_list", cutoffs = "named_list", correction = "named_list",
            exclude_iea = "lgl1", taxon = "named_list", services = "chr", organism_filter = "named_list_or_null",
            state_name = "chr1"),
        enrichment_optional = c(organism = "named_list", annotation = "named_list", kernel = "named_list"),
        enrichment_da_source = c(manifest = "ref", components = "chr", read = "ref"),
        enrichment_id_column = c(slot = "chr1", default = "chr1", gprofiler_override = "chr1"),
        enrichment_cutoffs = c("up", "down", "q"),
        enrichment_cutoff = c(value = "num1", min = "num1", max = "num1", step = "num1"),
        enrichment_correction = c(choices = "named_chr", selected = "chr1"),
        enrichment_taxon = c(default = "chr", prefill_from = "chr1"),
        enrichment_services = c("gprofiler2", "clusterprofiler", "stringdb"),
        enrichment_organism = c(supported = "ref", method = "ref"),
        enrichment_annotation = c(resolve = "ref", match = "ref"),
        enrichment_kernel = c(select = "ref", test_double = "ref"),
        # KIT-432 B3: the choice between the UniProt lookup and the user's own annotation file.
        enrichment_annotation_table = c(supported = "lgl1", default = "chr1"),
        enrichment_organism_filter = c(mixed_species_from = "chr1"),
        enrichment_organism_filter_optional = c(mapping = "ref", apply = "ref"),
        # KIT-108 W1 (design 4.10, D1, D4, D9): the Summary & Export tab, every omic. The function fields W3 and W4 wired
        # to the core are required since KIT-108 W6 (the session state, the final state's context or states, the
        # integration file name, the report template, an export step's functions). `export_steps` is a list, possibly
        # empty, of steps; `texts` the per-omic texts.
        summary = c(module_id = "chr1", testid = "chr1", placeholder = "chr1", description = "chr1",
            final_state = "named_list", copy = "named_list", integration = "named_list", report = "named_list",
            texts = "named_chr0", session_state = "ref"),
        summary_optional = c(record_class = "chr1_or_null"),
        # The final state: the head's by its `context` function, or the first of `states` with its `read_ids` reader.
        summary_final_state = c(context = "ref", states = "chr", read_ids = "ref"),
        # `required`: NULL (failures not classified) or the required artifacts' display names, checked by the validator.
        summary_copy = c(inherits = "lgl1"),
        summary_copy_optional = c(gate = "ref_or_null"),
        # `operation` and `requires` are present, NULL or a string; `filename` a string or a function; `write` the
        # in-process writer (NULL: the final object's RDS). KIT-136: `requires` may also be a function of the session's
        # bus giving the export's name or NULL (transcriptomics needs no RUVIII export when RUV was not applied).
        summary_integration = c(requires = "chr1_or_ref_or_null"),
        summary_integration_optional = c(write = "ref_or_null", missing_message = "chr1"),
        # `template`: a file name, or the route's resolver; a file name needs the `label` of the one-template status.
        # KIT-108 W1's captures: the report flow's per-omic order (`render_after_failed_template`: metab renders after
        # a failed template retrieval; `checking_progress_always`: proteomics shows the template check's progress when
        # the template is already in the project; `record_after_success`: proteomics exports the record bundle after
        # the report's success notice and outputs, the others before).
        summary_report = c(dir = "chr1", label = "chr1_or_null", render_after_failed_template = "lgl1",
            checking_progress_always = "lgl1", record_after_success = "lgl1"),
        summary_report_optional = c(status = "ref_or_null"),
        summary_export_step = c(id = "chr1", title = "chr1", help = "chr", choice = "named_list", button = "named_list",
            status = "named_list", figure = "named_list", operation = "chr1", accept = "ref", run_reference = "ref",
            publications = "list", error = "named_list"),
        summary_export_step_optional = c(parameters = "ref"),
        summary_export_choice = c(output = "chr1", input = "chr1", label = "chr1", selected = "chr1",
            unavailable = "chr"),
        summary_export_choice_optional = c(choices = "ref", available = "ref"),
        summary_export_button = c(input = "chr1", label = "chr1", testid = "chr1", icon = "chr1", class = "chr1"),
        summary_export_status = c(output = "chr1", idle = "chr1"),
        summary_export_status_optional = c(text = "ref"),
        summary_export_figure = c(output = "chr1", file = "chr1", dir = "chr1", height = "chr1", image = "named_chr",
            alt = "chr1", alt_idle = "chr1"),
        summary_export_publication = c(operation = "chr1", parameters = "named_list"),
        summary_export_error = c(prefix = "chr1", type = "chr1", duration = "num1")
    )
}

#' @noRd
validateOmicGuiShell <- function(shell, schema) {
    checkOmicGuiFields(shell, schema$shell, "shell")
    checkOmicGuiFields(shell, schema$shell_optional, "shell", required = FALSE)
    checkOmicGuiChoice(shell$tab_style, "shell$tab_style", c("icon_argument", "icon_in_title"))
    checkOmicGuiChoice(shell$bus_registration, "shell$bus_registration", c("omics", "userData"))
    for (i in seq_along(shell$tabs)) {
        checkOmicGuiFields(shell$tabs[[i]], schema$tab, sprintf("shell$tabs[[%d]]", i))
    }
    for (key in c("status_key", "value", "module_id", "testid")) {
        keys <- vapply(shell$tabs, `[[`, character(1), key)
        if (anyDuplicated(keys)) {
            omicGuiConfigAbort(paste0("shell$tabs$", key),
                sprintf("must be unique across the tabs (repeated: %s)", keys[anyDuplicated(keys)]))
        }
    }
    # The initial `tab_status` is derived from the tabs; the bus names its place.
    if (!"tab_status" %in% names(shell$bus)) {
        omicGuiConfigAbort("shell$bus", "must name `tab_status`")
    }
    invisible(shell)
}

#' @noRd
validateOmicGuiBinding <- function(binding, omic_type, schema) {
    checkOmicGuiFields(binding, schema$binding, "binding")
    checkOmicGuiChoice(binding$runner, "binding$runner", c("omics_actions", "dia_managed_step"))
    if (identical(binding$runner, "dia_managed_step")) {
        checkOmicGuiFields(binding$binding, schema$dia_binding, "binding$binding")
    }
    if (!identical(binding$binding$omic_type, omic_type)) {
        omicGuiConfigAbort("binding$binding", sprintf("must be the %s binding", omic_type))
    }
    invisible(binding)
}

#' @noRd
validateOmicGuiImport <- function(import, schema) {
    checkOmicGuiFields(import, schema$import, "import")
    checkOmicGuiFields(import, schema$import_optional, "import", required = FALSE)
    checkOmicGuiChoice(import$source_panel, "import$source_panel", c("feature_table", "proteomics"))
    if (!identical(import$source_panel, "feature_table")) return(invisible(import))
    checkOmicGuiFields(import, schema$feature_table, "import")
    checkOmicGuiFields(import$assay_names, schema$assay_names, "import$assay_names")
    checkOmicGuiChoice(import$assay_names$rule, "import$assay_names$rule",
        c("require_pair", "skip_incomplete"))
    if (import$second_assay) checkOmicGuiFields(import, schema$second_assay, "import")
    invisible(import)
}

#' The design group: its fields and choices; a per-route state names every route; the wide-table
#' adapter needs the column-mapping key, the shared builder UI its texts, and the `dia_long` adapter
#' the DIA adaptor's design entries with the same commit hook.
#' @noRd
validateOmicGuiDesign <- function(design, config, schema) {
    checkOmicGuiFields(design, schema$design, "design")
    checkOmicGuiFields(design, schema$design_optional, "design", required = FALSE)
    checkOmicGuiChoice(design$run_order_rule, "design$run_order_rule", c("mixedsort", "input"))
    checkOmicGuiChoice(design$data_adapter, "design$data_adapter", c("wide_assay_list", "dia_long"))
    checkOmicGuiChoice(design$commit, "design$commit", c("shared", "prot_hook"))
    checkOmicGuiChoice(design$builder_ui, "design$builder_ui", c("shared", "proteomics"))
    checkOmicGuiFields(design$builder_texts, schema$builder_texts, "design$builder_texts")
    for (field in c("state_name", "state_description")) {
        value <- design[[field]]
        if (length(value) > 1L && !setequal(names(value), config$shell$routes)) {
            omicGuiConfigAbort(paste0("design$", field), "must name each of the omic's routes")
        }
    }
    if (identical(design$builder_ui, "shared")) {
        checkOmicGuiFields(design, schema$design_shared_builder, "design")
    }
    if (identical(design$data_adapter, "wide_assay_list")) {
        checkOmicGuiFields(design, schema$design_wide, "design")
    } else {
        adaptor <- config$binding$binding$design
        checkOmicGuiFields(adaptor, schema$dia_design, "binding$binding$design")
        if (!identical(design$commit, adaptor$commit)) {
            omicGuiConfigAbort("design$commit", "must be the DIA adaptor's commit hook")
        }
    }
    if (!is.null(design$design_import)) validateOmicGuiDesignImport(design$design_import, schema)
    invisible(design)
}

#' The import-existing-design plugin: the feature table's reader values, or proteomics' own panel.
#' @noRd
validateOmicGuiDesignImport <- function(design_import, schema) {
    path <- "design$design_import"
    checkOmicGuiFields(design_import, schema$design_import, path)
    checkOmicGuiChoice(design_import$plugin, paste0(path, "$plugin"),
        c("feature_table", "proteomics"))
    checkOmicGuiChoice(design_import$import_dir_path, paste0(path, "$import_dir_path"),
        c("req", "empty"))
    if (!identical(design_import$plugin, "feature_table")) return(invisible(design_import))
    checkOmicGuiFields(design_import, schema$design_import_feature_table, path)
    checkOmicGuiFields(design_import$id_candidates, schema$id_candidates,
        paste0(path, "$id_candidates"))
    invisible(design_import)
}

#' The qc group (design 4.6): its fields; per-route values naming the omic's routes; the groups of
#' sub-tabs; and what the shared sub-tabs on them need (the finalise fields, the ITSD analysis, the
#' texts and the notification ids).
#' @param routes The omic's routes (`shell$routes`).
#' @noRd
validateOmicGuiQc <- function(qc, routes, schema) {
    checkOmicGuiFields(qc, schema$qc, "qc")
    checkOmicGuiFields(qc, schema$qc_read, "qc", required = FALSE)
    if (length(qc$tabset_id) > 1L && !setequal(names(qc$tabset_id), routes)) {
        omicGuiConfigAbort("qc$tabset_id", "must name each of the omic's routes")
    }
    if (!all(names(qc$complete_state) %in% routes)) {
        omicGuiConfigAbort("qc$complete_state", "must name only the omic's routes")
    }
    components <- validateOmicGuiQcGroups(qc$groups, routes, schema)
    if ("omic_qc_finalize" %in% components) {
        checkOmicGuiFields(qc, schema$qc_finalize, "qc")
        if (qc$finalize_per_assay) checkOmicGuiFields(qc$texts, c(finalize_count_column = "chr1"), "qc$texts")
    }
    if ("omic_qc_itsd" %in% components) {
        if (is.null(qc$itsd)) omicGuiConfigAbort("qc$itsd", "is required by the ITSD sub-tab")
        checkOmicGuiFields(qc$itsd, schema$qc_itsd, "qc$itsd")
    }
    for (component in intersect(components, names(schema$qc_texts))) {
        keys <- schema$qc_texts[[component]]
        checkOmicGuiFields(qc$texts, stats::setNames(rep("chr1", length(keys)), keys), "qc$texts")
    }
    for (component in intersect(components, names(schema$qc_notifications))) {
        checkOmicGuiFields(qc$notification_ids,
            stats::setNames("chr1", schema$qc_notifications[[component]]), "qc$notification_ids")
    }
    invisible(qc)
}

#' The QC groups: one unnamed group of flat tabs (lipid, metab, trx), or named groups rendered by
#' their group plugins (proteomics); tab ids unique within a group, tab routes the omic's.
#' @return The components the groups' tabs name.
#' @noRd
validateOmicGuiQcGroups <- function(groups, routes, schema) {
    for (i in seq_along(groups)) {
        path <- sprintf("qc$groups[[%d]]", i)
        checkOmicGuiFields(groups[[i]], schema$qc_group, path)
        if (!is.null(groups[[i]]$id) && (is.null(groups[[i]]$title) || is.null(groups[[i]]$component))) {
            omicGuiConfigAbort(path, "is a named group, so it needs a title and a component")
        }
        tabs <- groups[[i]]$tabs
        for (j in seq_along(tabs)) {
            checkOmicGuiFields(tabs[[j]], schema$qc_tab, sprintf("%s$tabs[[%d]]", path, j))
            if (!all(tabs[[j]]$routes %in% routes)) {
                omicGuiConfigAbort(sprintf("%s$tabs[[%d]]$routes", path, j), "must name only the omic's routes")
            }
        }
        ids <- vapply(tabs, `[[`, character(1), "id")
        if (anyDuplicated(ids)) {
            omicGuiConfigAbort(paste0(path, "$tabs$id"),
                sprintf("must be unique within the group (repeated: %s)", ids[anyDuplicated(ids)]))
        }
    }
    unnamed <- vapply(groups, function(group) is.null(group$id), logical(1))
    if (any(unnamed) && length(groups) > 1L) {
        omicGuiConfigAbort("qc$groups", "may hold an unnamed group only as its one group")
    }
    ids <- unlist(lapply(groups, `[[`, "id"))
    if (anyDuplicated(ids)) {
        omicGuiConfigAbort("qc$groups$id", sprintf("must be unique (repeated: %s)", ids[anyDuplicated(ids)]))
    }
    unique(unlist(lapply(groups, function(group) vapply(group$tabs, `[[`, character(1), "component"))))
}

#' The norm group (design 4.7): its fields; the option sections from the shared panel library, in
#' its order, each with its options; the QC tabs from the frame's set; three stage labels; the
#' managed run and its in-process twin; the correlation, the export's values and choices and the D7
#' display values with the tab or panel that uses them (KIT-110 D8); the test ids; and the optional
#' fields by type (an omic's own run and reset handlers, the stage grid's fixed values).
#' @noRd
validateOmicGuiNorm <- function(norm, schema) {
    checkOmicGuiFields(norm, schema$norm, "norm")
    sections <- names(schema$norm_panels)
    panels <- names(norm$panels)
    if (length(panels) == 0L || !all(panels %in% sections) || is.unsorted(match(panels, sections))) {
        omicGuiConfigAbort("norm$panels", sprintf("must name option sections of the panel library in its order (%s)",
            paste(sections, collapse = ", ")))
    }
    for (panel in panels) {
        checkOmicGuiFields(norm$panels[[panel]], schema$norm_panels[[panel]], paste0("norm$panels$", panel))
        checkOmicGuiFields(norm$panels[[panel]], schema$norm_panel_optional[[panel]], paste0("norm$panels$", panel),
            required = FALSE)
    }
    if (!all(names(norm$panels$ruv_iii$help) %in% schema$norm_ruv_help)) {
        omicGuiConfigAbort("norm$panels$ruv_iii$help", sprintf("must name help texts of the RUV-III section (%s)",
            paste(schema$norm_ruv_help, collapse = ", ")))
    }
    for (panel in intersect(c("between_sample", "ruv_iii", "ruv_grid"), panels)) {
        choices <- norm$panels[[panel]][[if (identical(panel, "between_sample")) "methods" else "modes"]]
        checkOmicGuiChoice(norm$panels[[panel]]$default, paste0("norm$panels$", panel, "$default"), choices)
    }
    tabs <- norm$plot_tabs
    if (anyDuplicated(tabs) || !all(tabs %in% schema$norm_plot_tabs) || is.unsorted(match(tabs, schema$norm_plot_tabs))) {
        omicGuiConfigAbort("norm$plot_tabs", sprintf("must name the frame's QC tabs once each, in their order (%s)",
            paste(schema$norm_plot_tabs, collapse = ", ")))
    }
    for (tab in intersect(names(schema$norm_by_tab), tabs)) checkOmicGuiFields(norm, schema$norm_by_tab[[tab]], "norm")
    if ("post_norm_qc" %in% tabs) checkOmicGuiFields(norm$post_norm_qc, schema$norm_post_norm_qc, "norm$post_norm_qc")
    checkOmicGuiFields(norm, schema$norm_optional, "norm", required = FALSE)
    if (!is.null(norm$ruv_design)) validateOmicGuiRuvDesign(norm$ruv_design, schema)
    # KIT-120 W1: an omic with its own server registers its actions itself; the frame's action fields are then unused.
    framed <- is.null(norm$server)
    # (audit F4) The frame looks nothing up for an omic with its own server, so the group names the stage grid's
    # QC directory and assay itself.
    if (!framed) checkOmicGuiFields(norm, c(qc_dir = "chr1", assay_names = "chr"), "norm")
    if (framed) {
        checkOmicGuiFields(norm, schema$norm_frame, "norm")
        for (tab in intersect(names(schema$norm_frame_by_tab), tabs)) checkOmicGuiFields(norm, schema$norm_frame_by_tab[[tab]], "norm")
        for (panel in intersect(names(schema$norm_frame_by_panel), panels)) {
            checkOmicGuiFields(norm, schema$norm_frame_by_panel[[panel]], "norm")
        }
    }
    if (!is.null(norm$stage_prefixes) && !setequal(names(norm$stage_prefixes), schema$norm_stage_prefixes)) {
        omicGuiConfigAbort("norm$stage_prefixes", sprintf("must name exactly the stages %s",
            paste(schema$norm_stage_prefixes, collapse = ", ")))
    }
    if (length(norm$stage_labels) != 3L) omicGuiConfigAbort("norm$stage_labels", "must hold the three stages' captions")
    if (framed) {
        checkOmicGuiFields(norm$run, schema$norm_action, "norm$run")
        checkOmicGuiFields(norm$run, schema$norm_run_optional, "norm$run", required = FALSE)
        # KIT-115 (A110-04): the frame calls an omic's own handler with `run$settings(input)`.
        if (!is.null(norm$run$handler) && is.null(norm$run$settings)) {
            omicGuiConfigAbort("norm$run$settings", "is required with norm$run$handler")
        }
    }
    if (framed && "correlation_filter" %in% tabs) {
        checkOmicGuiFields(norm$correlation, schema$norm_action, "norm$correlation")
        checkOmicGuiChoice(norm$skip_correlation_flags, "norm$skip_correlation_flags", c("before_commit", "after_commit"))
        checkOmicGuiFields(norm$final_pca, schema$norm_final_pca, "norm$final_pca")
    }
    if (framed && "export" %in% panels && is.list(norm$export) && is.function(norm$export$handler)) {
        # VAL-1254: an omic with its own export (trx) names only its two functions.
        checkOmicGuiFields(norm$export, schema$norm_export_own, "norm$export")
    } else if (framed && "export" %in% panels) {
        checkOmicGuiFields(norm$export, schema$norm_export, "norm$export")
        checkOmicGuiChoice(norm$export$samples, "norm$export$samples", c("design", "columns"))
        checkOmicGuiFields(norm$export$progress, schema$norm_export_progress, "norm$export$progress")
        checkOmicGuiChoice(norm$export$summary_time, "norm$export$summary_time", c("session", "written"))
    }
    needed <- c("run", names(Filter(function(owners) any(owners %in% panels), schema$norm_testid_panels)))
    checkOmicGuiFields(norm$testids, schema$norm_testids[needed], "norm$testids")
    checkOmicGuiFields(norm$testids, schema$norm_testids[setdiff(names(schema$norm_testids), needed)], "norm$testids",
        required = FALSE)
    invisible(norm)
}

#' The RUV design presets (KIT-129 W2; ticket sections 1 and 2): the gate, the four tiers' labels, the three k
#' rules with their texts, and each table.
#' @param design The norm group's `ruv_design`.
#' @param schema `omicGuiConfigSchema()`.
#' @return `design`, invisibly. Otherwise an `omic_gui_config_invalid` error naming the field.
#' @noRd
validateOmicGuiRuvDesign <- function(design, schema) {
    path <- "norm$ruv_design"
    checkOmicGuiFields(design, schema$norm_ruv_design, path)
    checkOmicGuiFields(design, schema$norm_ruv_design_optional, path, required = FALSE)
    if (!setequal(names(design$tiers), schema$norm_ruv_tiers)) {
        omicGuiConfigAbort(paste0(path, "$tiers"), sprintf("must name exactly the tiers %s",
            paste(schema$norm_ruv_tiers, collapse = ", ")))
    }
    if (!identical(names(design$k_rules), schema$norm_ruv_k_rules)) {
        omicGuiConfigAbort(paste0(path, "$k_rules"), sprintf("must name the k rules %s, in this order",
            paste(schema$norm_ruv_k_rules, collapse = ", ")))
    }
    for (rule in names(design$k_rules)) {
        checkOmicGuiFields(design$k_rules[[rule]], schema$norm_ruv_k_rule, paste0(path, "$k_rules$", rule))
    }
    if (length(design$tables) == 0L) omicGuiConfigAbort(paste0(path, "$tables"), "must hold at least one table")
    if (!all(design$route_tables %in% names(design$tables))) {
        omicGuiConfigAbort(paste0(path, "$route_tables"), sprintf("must name tables of the group (%s)",
            paste(names(design$tables), collapse = ", ")))
    }
    for (name in names(design$tables)) {
        validateOmicGuiRuvTable(design$tables[[name]], paste0(path, "$tables$", name), schema)
    }
    invisible(design)
}

#' One preset table: every design offered once, the selected ones among the available options, and the one
#' option of the recommended tier named as the recommended design.
#' @param table The table.
#' @param path Its path in the configuration, for the refusal.
#' @param schema `omicGuiConfigSchema()`.
#' @return `table`, invisibly.
#' @noRd
validateOmicGuiRuvTable <- function(table, path, schema) {
    checkOmicGuiFields(table, schema$norm_ruv_table, path)
    checkOmicGuiFields(table, schema$norm_ruv_table_optional, path, required = FALSE)
    for (i in seq_along(table$options)) {
        validateOmicGuiRuvOption(table$options[[i]], sprintf("%s$options[[%d]]", path, i), schema)
    }
    ids <- vapply(table$options, `[[`, character(1), "id")
    allowed <- c(schema$norm_ruv_designs, schema$norm_ruv_designs_optional)
    if (anyDuplicated(ids) || !all(schema$norm_ruv_designs %in% ids) || !all(ids %in% allowed)) {
        omicGuiConfigAbort(paste0(path, "$options"), sprintf("must offer each design once (%s; optionally %s)",
            paste(schema$norm_ruv_designs, collapse = ", "), paste(schema$norm_ruv_designs_optional, collapse = ", ")))
    }
    statuses <- vapply(table$options, `[[`, character(1), "status")
    selectable <- ids[statuses != "unavailable"]
    # KIT-129 fourth pass item 2: a precondition's reason is one of the table's texts (the reason when it is not met,
    # `omicNormRuvUnavailableReason`); a rule left out is a k rule.
    reasons <- c(technical_replicates = "no_technical_replicates", no_technical_replicates = "technical_replicates_declared")
    for (i in seq_along(table$options)) {
        needs <- table$options[[i]]$needs
        if (!is.null(needs) && !reasons[[needs]] %in% names(table$texts)) {
            omicGuiConfigAbort(sprintf("%s$options[[%d]]$needs", path, i), "must name one of the table's texts")
        }
    }
    if (!all(names(table$k_rules_not_offered) %in% schema$norm_ruv_k_rules)) {
        omicGuiConfigAbort(paste0(path, "$k_rules_not_offered"), "must name k rules")
    }
    for (field in intersect(c("selected", "recommended", "selected_with_technical_replicates", "selected_with_batch"), names(table))) {
        checkOmicGuiChoice(table[[field]], paste0(path, "$", field), selectable)
    }
    tiers <- vapply(table$options, `[[`, character(1), "tier")
    if (!identical(ids[tiers == "recommended"], table$recommended)) {
        omicGuiConfigAbort(paste0(path, "$recommended"), "must be the one option of the recommended tier")
    }
    invisible(table)
}

#' One preset: its fields; the figure with a measured status and with no other; the reason with an unavailable
#' one; the k rules it offers, the one selected, the ones without a measured figure and the figures measured with
#' another rule than the selected one; never the separation
#' rule with all features as controls (the two canonical-correlation curves coincide).
#' @param option The option.
#' @param path Its path in the configuration, for the refusal.
#' @param schema `omicGuiConfigSchema()`.
#' @return `option`, invisibly.
#' @noRd
validateOmicGuiRuvOption <- function(option, path, schema) {
    at <- \(field) paste0(path, "$", field)
    checkOmicGuiFields(option, schema$norm_ruv_option, path)
    checkOmicGuiFields(option, schema$norm_ruv_option_optional, path, required = FALSE)
    checkOmicGuiChoice(option$tier, at("tier"), schema$norm_ruv_tiers)
    checkOmicGuiChoice(option$status, at("status"), schema$norm_ruv_status)
    measured <- identical(option$status, "measured")
    for (field in schema$norm_ruv_figure) {
        if (measured && !field %in% names(option)) omicGuiConfigAbort(at(field), "is missing for a measured option")
        if (!measured && field %in% names(option)) {
            omicGuiConfigAbort(at(field), "must be absent unless the option's status is measured")
        }
    }
    for (field in intersect(c("fdp", "power"), names(option))) {
        if (option[[field]] < 0 || option[[field]] > 1) omicGuiConfigAbort(at(field), "must be a proportion (0 to 1)")
    }
    if (identical(option$status, "unavailable") != ("unavailable" %in% names(option))) {
        omicGuiConfigAbort(at("unavailable"), "must give the reason of an unavailable option, and of no other")
    }
    if (!is.null(option$needs)) checkOmicGuiChoice(option$needs, at("needs"), c("technical_replicates", "no_technical_replicates"))
    rules <- option$k_rules
    if (!all(rules %in% schema$norm_ruv_k_rules) || anyDuplicated(rules)) {
        omicGuiConfigAbort(at("k_rules"), sprintf("must name k rules once each (%s)",
            paste(schema$norm_ruv_k_rules, collapse = ", ")))
    }
    if (identical(option$control_rule, "all_features") && "sweep_bounded" %in% rules) {
        omicGuiConfigAbort(at("k_rules"), "must not offer the separation rule with all features as controls")
    }
    if ((length(rules) > 0L) != ("k_rule" %in% names(option)) || !all(option[["k_rule"]] %in% rules)) {
        omicGuiConfigAbort(at("k_rule"), "must be one of the option's k rules, and absent when it offers none")
    }
    if (!all(option$k_rules_pending %in% setdiff(rules, option[["k_rule"]]))) {
        omicGuiConfigAbort(at("k_rules_pending"), "must name k rules the option offers, other than the selected one")
    }
    # The figure measured with another rule than the selected one: a rule the option offers, not a pending one.
    others <- setdiff(rules, c(option[["k_rule"]], option$k_rules_pending, "user"))
    if (!all(names(option$k_rule_figures) %in% others)) {
        omicGuiConfigAbort(at("k_rule_figures"),
            "must be named by k rules the option offers, other than the selected, a pending one and the user's number")
    }
    for (rule in names(option$k_rule_figures)) {
        figure <- option$k_rule_figures[[rule]]
        checkOmicGuiFields(figure, c(fdp = "num1", fdp_where = "chr1", power = "num1", source = "chr1"),
            paste0(at("k_rule_figures"), "$", rule))
        if (any(c(figure$fdp, figure$power) < 0 | c(figure$fdp, figure$power) > 1)) {
            omicGuiConfigAbort(paste0(at("k_rule_figures"), "$", rule), "must hold proportions (0 to 1)")
        }
    }
    invisible(option)
}

#' The da group (KIT-106 D1, D8): its fields; the model, editable or shown; the threshold and fold-change
#' inputs; the table's columns, the summary, the results tabs from the frame's set in its order, the assay
#' and table-filter rules, the views, texts and download; the heatmap view with the heatmap tab; the
#' session load with the load section unless a plugin renders it; the run and the source unless a plugin
#' replaces them; the optional fields by type.
#' @noRd
validateOmicGuiDa <- function(da, schema) {
    checkOmicGuiFields(da, schema$da, "da")
    checkOmicGuiFields(da, schema$da_optional, "da", required = FALSE)
    checkOmicGuiFields(da$model, schema$da_model, "da$model")
    checkOmicGuiFields(da$model, if (da$model$editable) schema$da_model_editable else schema$da_model_shown, "da$model")
    # KIT-106 W6: a shown model's text and realised formula are required (trx's, wired at the W2 merge).
    checkOmicGuiFields(da$model, schema$da_model_optional, "da$model", required = !isTRUE(da$model$editable))
    checkOmicGuiFields(da$threshold, schema$da_input, "da$threshold")
    checkOmicGuiFields(da$lfc, c(schema$da_input, schema$da_lfc), "da$lfc")
    checkOmicGuiFields(da$columns, schema$da_columns, "da$columns")
    checkOmicGuiFields(da$columns, schema$da_columns_optional, "da$columns", required = FALSE)
    if (is.null(da$columns[["id"]]) == is.null(da$columns[["id_slot"]])) {
        omicGuiConfigAbort("da$columns", "must name the identifier by its column (`id`) or by the object's slot (`id_slot`)")
    }
    checkOmicGuiFields(da$summary, schema$da_summary, "da$summary")
    tabs <- names(da$tabs)
    if (anyDuplicated(tabs) || !all(c("volcano", "table") %in% tabs) || !all(tabs %in% schema$da_tabs) ||
        is.unsorted(match(tabs, schema$da_tabs))) {
        omicGuiConfigAbort("da$tabs", sprintf("must name the volcano and table tabs (and the heatmap's) once each, in their order (%s)",
            paste(schema$da_tabs, collapse = ", ")))
    }
    checkOmicGuiChoice(da$assays, "da$assays", c("multi", "single", "none"))
    checkOmicGuiChoice(da$table_filter, "da$table_filter", c("all_only", "all_or_combined", "store_page"))
    checkOmicGuiFields(da$views, c(static_volcano = "named_list", table = "named_list"), "da$views")
    checkOmicGuiFields(da$views$static_volcano, schema$da_static_volcano, "da$views$static_volcano")
    # KIT-106 W6: every omic's static volcano names its kernel (trx's wired at the W2 merge).
    checkOmicGuiFields(da$views$static_volcano, c(plot = "ref"), "da$views$static_volcano")
    checkOmicGuiFields(da$views$table, schema$da_table, "da$views$table")
    if ("heatmap" %in% tabs) {
        checkOmicGuiFields(da$views, c(heatmap = "named_list"), "da$views")
        checkOmicGuiFields(da$views$heatmap, schema$da_heatmap, "da$views$heatmap")
        checkOmicGuiFields(da$views$heatmap$tree_cut, schema$da_tree_cut, "da$views$heatmap$tree_cut")
        checkOmicGuiChoice(da$views$heatmap$tree_cut$default, "da$views$heatmap$tree_cut$default",
            c("none", "k_clusters", "height_cutoff", "dynamic"))
    }
    checkOmicGuiFields(da$texts, schema$da_texts, "da$texts")
    checkOmicGuiFields(da$texts, schema$da_texts_optional, "da$texts", required = FALSE)
    checkOmicGuiFields(da$download, schema$da_download, "da$download")
    plugins <- names(da$plugins)
    if (!all(plugins %in% schema$da_plugins)) {
        omicGuiConfigAbort("da$plugins", sprintf("must name only the plugins %s", paste(schema$da_plugins, collapse = ", ")))
    }
    if ("load_session" %in% names(da$testids) && !"load" %in% plugins && is.list(da$session_load) &&
        is.function(da$session_load$handler)) {
        # VAL-1254: an omic with its own load (trx) names its functions, the chooser and the button's help.
        checkOmicGuiFields(da$session_load, schema$da_session_load_own, "da$session_load")
    } else if ("load_session" %in% names(da$testids) && !"load" %in% plugins) {
        checkOmicGuiFields(da, c(session_load = "named_list"), "da")
        checkOmicGuiFields(da$session_load, schema$da_session_load, "da$session_load")
        checkOmicGuiFields(da$session_load, c(assay_omic_type = "chr1", assay_check_first = "lgl1"), "da$session_load",
            required = FALSE)
        checkOmicGuiChoice(da$session_load$assay_rule, "da$session_load$assay_rule", c("setequal", "identical"))
    }
    if (!"run" %in% plugins) {
        checkOmicGuiFields(da, c(run = "named_list"), "da")
        checkOmicGuiFields(da$run, schema$da_run, "da$run")
        checkOmicGuiFields(da$run, c(export_report = "ref"), "da$run", required = FALSE)
    }
    if (!"init" %in% plugins) {
        checkOmicGuiFields(da, c(source = "named_list"), "da")
        checkOmicGuiFields(da$source, schema$da_source, "da$source")
        # KIT-106 W6: the source read is required with the frame's own init (trx's wired at the W2 merge).
        checkOmicGuiFields(da$source, c(read_metadata = "ref"), "da$source")
    }
    invisible(da)
}

#' The enrichment group (KIT-107 D1, D9): its fields and types; the DA source, the identifier column; the three
#' cutoffs (`up`, `down`, `q`), each with its four numbers; the correction's choice among its choices; the taxon;
#' the result services from the tab's set (`gprofiler2`, `clusterprofiler`, `stringdb`); the organism filter, NULL or
#' its fields; and the optional function groups, whole when present.
#' @noRd
validateOmicGuiEnrichment <- function(enrichment, schema) {
    checkOmicGuiFields(enrichment, schema$enrichment, "enrichment")
    # KIT-107 W4: the function groups are the core's (wired at the W2 merge) and required.
    checkOmicGuiFields(enrichment, schema$enrichment_optional, "enrichment")
    checkOmicGuiFields(enrichment$da_source, schema$enrichment_da_source, "enrichment$da_source")
    checkOmicGuiFields(enrichment$id_column, schema$enrichment_id_column, "enrichment$id_column")
    if (!setequal(names(enrichment$cutoffs), schema$enrichment_cutoffs) || length(enrichment$cutoffs) != 3L) {
        omicGuiConfigAbort("enrichment$cutoffs", sprintf("must name exactly the cutoffs %s",
            paste(schema$enrichment_cutoffs, collapse = ", ")))
    }
    for (cutoff in schema$enrichment_cutoffs) {
        checkOmicGuiFields(enrichment$cutoffs[[cutoff]], schema$enrichment_cutoff, paste0("enrichment$cutoffs$", cutoff))
    }
    checkOmicGuiFields(enrichment$correction, schema$enrichment_correction, "enrichment$correction")
    checkOmicGuiChoice(enrichment$correction$selected, "enrichment$correction$selected",
        unname(enrichment$correction$choices))
    checkOmicGuiFields(enrichment$taxon, schema$enrichment_taxon, "enrichment$taxon")
    services <- enrichment$services
    if (anyDuplicated(services) || !all(services %in% schema$enrichment_services)) {
        omicGuiConfigAbort("enrichment$services", sprintf("must name result services among %s, once each",
            paste(schema$enrichment_services, collapse = ", ")))
    }
    if (!is.null(enrichment$organism_filter)) {
        checkOmicGuiFields(enrichment$organism_filter, schema$enrichment_organism_filter, "enrichment$organism_filter")
        checkOmicGuiFields(enrichment$organism_filter, schema$enrichment_organism_filter_optional,
            "enrichment$organism_filter")
    }
    for (group in names(schema$enrichment_optional)) {
        if (!is.null(enrichment[[group]])) {
            checkOmicGuiFields(enrichment[[group]], schema[[paste0("enrichment_", group)]], paste0("enrichment$", group))
        }
    }
    # KIT-432 B3: the annotation-source choice is offered by the omics that carry the field; the rest do not need it.
    if (!is.null(enrichment$annotation_table)) {
        checkOmicGuiFields(enrichment$annotation_table, schema$enrichment_annotation_table, "enrichment$annotation_table")
        checkOmicGuiChoice(enrichment$annotation_table$default, "enrichment$annotation_table$default",
            c("uniprot", "file"))
    }
    invisible(enrichment)
}

#' The summary group (KIT-108 D1, D4, D9): its fields and types; the module id is the shell's summary tab's (when the
#' shell has one) and the test id the shell's; the final state is named by its `context`, or by `states` with their `read_ids` reader, not both; the copy's
#' required artifacts are NULL or names; the integration's operation is NULL or a `*_integration_export` operation, its
#' gate NULL or an export with its message, its file name a string or a function; a report template given as a file
#' name has the label of the one-template status; each export step's panel strings and references.
#' @noRd
validateOmicGuiSummary <- function(summary, shell, schema) {
    checkOmicGuiFields(summary, schema$summary, "summary")
    checkOmicGuiFields(summary, schema$summary_optional, "summary", required = FALSE)
    # A shell configured without its summary tab (a shell test's reduced tabs) has no module id to match.
    tab <- Filter(function(tab) identical(tab$status_key, "session_summary"), shell$tabs)
    if (length(tab) == 1L && !identical(summary$module_id, tab[[1L]]$module_id)) {
        omicGuiConfigAbort("summary$module_id", "must be the module id of the shell's summary tab")
    }
    if (!identical(summary$testid, shell$testid)) omicGuiConfigAbort("summary$testid", "must be the shell's test id")
    final <- summary$final_state
    checkOmicGuiFields(final, schema$summary_final_state, "summary$final_state", required = FALSE)
    if (!is.null(final$context) && !is.null(final$states)) {
        omicGuiConfigAbort("summary$final_state", "must name the final state by `context` or by `states`, not both")
    }
    if (!is.null(final$states)) checkOmicGuiFields(final, c(read_ids = "ref"), "summary$final_state")
    if (is.null(final$context) && is.null(final$states)) {
        omicGuiConfigAbort("summary$final_state", "must name the final state by `context` or by `states`")
    }
    copy <- summary$copy
    checkOmicGuiFields(copy, schema$summary_copy, "summary$copy")
    checkOmicGuiFields(copy, schema$summary_copy_optional, "summary$copy", required = FALSE)
    if (!"required" %in% names(copy)) omicGuiConfigAbort("summary$copy$required", "is missing")
    if (!is.null(copy$required) && !omicGuiFieldHasType(copy$required, "chr0")) {
        omicGuiConfigAbort("summary$copy$required", "must be NULL or the required artifacts' names")
    }
    integration <- summary$integration
    checkOmicGuiFields(integration, schema$summary_integration, "summary$integration")
    checkOmicGuiFields(integration, schema$summary_integration_optional, "summary$integration", required = FALSE)
    if (!"operation" %in% names(integration)) omicGuiConfigAbort("summary$integration$operation", "is missing")
    operation <- integration$operation
    if (!is.null(operation) && !(omicGuiFieldHasType(operation, "chr1") && endsWith(operation, "_integration_export"))) {
        omicGuiConfigAbort("summary$integration$operation", "must be NULL or an `*_integration_export` operation")
    }
    if (!is.null(integration$requires)) {
        checkOmicGuiFields(integration, c(missing_message = "chr1"), "summary$integration")
    }
    if (!"filename" %in% names(integration)) omicGuiConfigAbort("summary$integration$filename", "is missing")
    if ("filename" %in% names(integration) && !(omicGuiFieldHasType(integration$filename, "chr1") ||
        is.function(integration$filename))) {
        omicGuiConfigAbort("summary$integration$filename", "must be a file name or a function")
    }
    report <- summary$report
    checkOmicGuiFields(report, schema$summary_report, "summary$report")
    checkOmicGuiFields(report, schema$summary_report_optional, "summary$report", required = FALSE)
    if (!"template" %in% names(report)) omicGuiConfigAbort("summary$report$template", "is missing")
    if ("template" %in% names(report)) {
        if (omicGuiFieldHasType(report$template, "chr1")) {
            checkOmicGuiFields(report, c(label = "chr1"), "summary$report")
        } else if (!is.function(report$template)) {
            omicGuiConfigAbort("summary$report$template", "must be a file name or a function")
        }
    }
    steps <- summary$export_steps
    if (!"export_steps" %in% names(summary)) omicGuiConfigAbort("summary$export_steps", "is missing")
    if (!is.list(steps) || is.object(steps)) omicGuiConfigAbort("summary$export_steps", "must be a list of steps")
    for (i in seq_along(steps)) {
        path <- sprintf("summary$export_steps[[%d]]", i)
        step <- steps[[i]]
        checkOmicGuiFields(step, schema$summary_export_step, path)
        checkOmicGuiFields(step, schema$summary_export_step_optional, path)
        checkOmicGuiFields(step$choice, schema$summary_export_choice, paste0(path, "$choice"))
        checkOmicGuiFields(step$choice, schema$summary_export_choice_optional, paste0(path, "$choice"))
        checkOmicGuiFields(step$button, schema$summary_export_button, paste0(path, "$button"))
        checkOmicGuiFields(step$status, schema$summary_export_status, paste0(path, "$status"))
        checkOmicGuiFields(step$status, schema$summary_export_status_optional, paste0(path, "$status"))
        checkOmicGuiFields(step$figure, schema$summary_export_figure, paste0(path, "$figure"))
        for (j in seq_along(step$publications)) {
            checkOmicGuiFields(step$publications[[j]], schema$summary_export_publication,
                sprintf("%s$publications[[%d]]", path, j))
        }
        checkOmicGuiFields(step$error, schema$summary_export_error, paste0(path, "$error"))
    }
    invisible(summary)
}

#' Check the fields a schema names: present (when required) and of their type.
#' @param values The list holding the fields.
#' @param schema Named character vector: field name to type code.
#' @param path The fields' path in the configuration, for the refusal; NULL at the top level.
#' @param required Whether an absent field is refused.
#' @noRd
checkOmicGuiFields <- function(values, schema, path = NULL, required = TRUE) {
    for (field in names(schema)) {
        where <- if (is.null(path)) field else paste0(path, "$", field)
        if (!field %in% names(values)) {
            if (required) omicGuiConfigAbort(where, "is missing")
            next
        }
        if (!omicGuiFieldHasType(values[[field]], schema[[field]])) {
            omicGuiConfigAbort(where, sprintf("must be of type %s", schema[[field]]))
        }
    }
    invisible(values)
}

#' Whether a value has a schema type: `chr1` one non-empty string; `chr1_or_null`; `chr` a
#' non-empty character vector; `chr0` a character vector; `named_chr`; `named_chr0` a possibly
#' empty named character vector; `by_route` one non-empty string, or non-empty strings named by
#' route; `route_map_or_null` NULL, or non-empty strings named by route (a route not named has no
#' value); `lgl1`; `num1` one number; `num1_or_null`; `int1` one positive whole number; `ref` a function;
#' `ref_or_null`; `refs` a named list of functions; `list` a non-empty list; `named_list`;
#' `named_list_or_null`.
#' @noRd
omicGuiFieldHasType <- function(value, type) {
    is_chr <- is.character(value) && !anyNA(value)
    named <- length(value) == 0L ||
        (!is.null(names(value)) && all(nzchar(names(value))) && !anyDuplicated(names(value)))
    is_chr1 <- is_chr && length(value) == 1L && nzchar(value)
    is_num1 <- is.numeric(value) && length(value) == 1L && !is.na(value)
    isTRUE(switch(type,
        num1 = is_num1,
        num1_or_null = is.null(value) || is_num1,
        int1 = is_num1 && value >= 1 && value == round(value),
        chr1 = is_chr1,
        chr1_or_null = is.null(value) || is_chr1,
        chr1_or_ref_or_null = is.null(value) || is_chr1 || is.function(value),
        chr = is_chr && length(value) >= 1L,
        chr0 = is_chr,
        named_chr = is_chr && length(value) >= 1L && named,
        named_chr0 = is_chr && named,
        by_route = is_chr && length(value) >= 1L && all(nzchar(value)) &&
            (length(value) == 1L || named),
        route_map_or_null = is.null(value) ||
            (is_chr && length(value) >= 1L && all(nzchar(value)) && !is.null(names(value)) && named),
        lgl1 = is.logical(value) && length(value) == 1L && !is.na(value),
        ref = is.function(value),
        ref_or_null = is.null(value) || is.function(value),
        refs = is.list(value) && length(value) >= 1L && named &&
            all(vapply(value, is.function, logical(1))),
        list = is.list(value) && length(value) >= 1L,
        named_list = is.list(value) && named,
        named_list_or_null = is.null(value) || (is.list(value) && named)))
}

#' @noRd
checkOmicGuiChoice <- function(value, field, choices) {
    if (!value %in% choices) {
        omicGuiConfigAbort(field,
            sprintf("must be one of %s, not %s", paste(choices, collapse = ", "), value))
    }
    invisible(value)
}

#' @noRd
omicGuiConfigAbort <- function(field, problem) {
    cli::cli_abort("omic GUI configuration field {.field {field}} {problem}.",
        class = "omic_gui_config_invalid")
}

# ------------------------------------------------------------------------------------------------
# Shared pieces: tabs, bus, binding and the feature-table panel's status displays.
# ------------------------------------------------------------------------------------------------

#' One workflow tab. Today the stepper icon is the tab icon for every omic.
#' @param component The tab's component id: today's public module is `mod_<component>_ui/server`.
#' @noRd
omicGuiTab <- function(status_key, value, module_id, component, title, icon, testid, step_name) {
    list(status_key = status_key, value = value, module_id = module_id, component = component,
        title = title, icon = icon, testid = testid, step_name = step_name, step_icon = icon)
}

#' The six tabs of lipid, metab and trx (mod_lipidomics.R:59-116, stepper :271-276; the same lines
#' in mod_metabolomics.R; mod_transcriptomics.R:220-225, stepper :265-269). Titles keep their
#' leading space: the shell writes them after the icon (`tab_style = "icon_in_title"`).
#' @noRd
omicGuiFeatureTabs <- function(prefix, da_title) {
    tab <- function(status_key, value, component, title, icon, step_name) {
        omicGuiTab(status_key, value, value, paste0(prefix, "_", component), title, icon,
            paste0(prefix, "-tab-", value), step_name)
    }
    list(
        tab("setup_import", "import", "import", " Import", "file-import", "Import"),
        tab("design_matrix", "design", "design", " Design", "th", "Design"),
        tab("quality_control", "qc", "qc", " Quality control", "check-double", "QC"),
        tab("normalization", "norm", "norm", " Normalisation", "balance-scale", "Normalise"),
        tab("differential_analysis", "de", "da", da_title, "chart-line", "DE"),
        tab("session_summary", "summary", "summary", " Summary and report", "download", "Summary")
    )
}

#' The initial bus of lipid, metab and trx, in today's order (mod_lipidomics.R:139-176,
#' mod_metabolomics.R:139-176, mod_transcriptomics.R:232-235). `tab_status` is derived from the
#' tabs.
#' @param assay_slot The omic's assay slot (`lipid_assay_data`, `metabolite_assay_data`); NULL
#'   for trx.
#' @noRd
omicGuiFeatureBus <- function(data_type, assay_slot = NULL) {
    bus <- list(data_tbl = NULL, data_format = NULL, data_type = data_type, column_mapping = NULL,
        config_list = list(), state_manager = NULL)
    if (!is.null(assay_slot)) bus[assay_slot] <- list(NULL)
    c(bus, list(contrasts = list(), contrasts_tbl = NULL, tab_status = NULL,
        state_update_trigger = NULL, processing_log = list()))
}

#' The shell of lipid, metab and trx: the header `paste0(" ", label, " Workflow")` after
#' `header_icon`, the pill tabset `<omic>_tabs` (mod_lipidomics.R:43-55;
#' mod_transcriptomics.R:217-219) and the bus registered with `registerWorkflowOmicsBus`
#' (mod_lipidomics.R:180, mod_transcriptomics.R:246).
#' @noRd
omicGuiFeatureShell <- function(omic_type, prefix, label, header_icon, route, da_title, bus) {
    list(omic_type = omic_type, prefix = prefix, testid = prefix, label = label,
        label_lower = tolower(label), header_icon = header_icon,
        tabset_id = paste0(omic_type, "_tabs"), tab_style = "icon_in_title", routes = route,
        tabs = omicGuiFeatureTabs(prefix, da_title), bus = bus, bus_registration = "omics")
}

#' The omics runner's binding group (`installWorkflowOmicsActions`, mod_lipidomics.R:196; the owner
#' `createWorkflowSessionOwner`, :194).
#' @noRd
omicGuiFeatureBinding <- function(binding, read_state, read_metadata) {
    list(binding = binding, runner = "omics_actions", owner = createWorkflowSessionOwner,
        read_state = read_state, read_metadata = read_metadata)
}

#' The feature-table panel's column status displays, the same for lipid, metab and trx: the
#' builder's success and empty modes, and whether a custom name matches case-insensitively (lipid
#' `output`:384, :398-399, :413-415, :429-431; metab `display`:63-195; now
#' mod_omic_import_feature_table.R).
#' @noRd
omicGuiFeatureStatusModes <- function() {
    list(id = c(success = "unique_ids"),
        annotation = c(success = "ok", empty = "optional"),
        id_custom = c(success = "found_unique_ids", empty = "prompt", case = "insensitive"),
        annotation_custom = c(success = "found", empty = "optional", case = "insensitive"))
}

#' The design tab of lipid, metab and trx (at 3c657c14): one frame (mod_lipid_design_ui.R; the same
#' in mod_metab_design.R:43-111) and one builder whose UI differs only in the omic word
#' (mod_lipid_design_builder_ui.R:218, :246; mod_metab_design_builder_ui.R:245, :273), with the
#' same texts in their servers. Trx rendered the lipid frame and builder under its profile. Since
#' KIT-103 W4/W5 they are the shared frame and builder (mod_omic_design.R, mod_omic_design_builder.R).
#' @param builder_word The omic word in the builder UI (trx showed lipid's until P-12, 2026-11-11).
#' @noRd
omicGuiFeatureDesign <- function(prefix, label_lower, builder_word, id_mapping_key) {
    list(module_id = "design",
        # mod_lipid_design_validation.R:5; metab inline (mod_metab_design.R:235-238)
        formula_default = "~ 0 + group", label_lower = label_lower,
        data_adapter = "wide_assay_list", id_mapping_key = id_mapping_key, commit = "shared",
        builder_ui = "shared",
        # mod_lipid_design_ui.R:85, :63, :73-74 (mod_metab_design.R:105, :83, :93-94)
        no_data_text = paste(" Please complete the 'Import' step first. The builder will appear",
            "once data is available."),
        preview_text = "This section shows the design matrix and contrasts saved to the workflow.",
        preview_assays = TRUE,
        # mod_lipid_design_server.R:47, :50, :57 (mod_metab_design.R:430, :441); trx has no import
        testids = c(import_dir = paste0(prefix, "-design-import-dir"),
            import_confirm = paste0(prefix, "-design-import-confirm")),
        multi_assay_note = if (identical(builder_word, "transcriptomics"))
            paste("<b>Note:</b> The design below applies to every sample in your count table: the sample assignments,",
                "factors and contrasts are the same for all genes.") else
            paste0("<b>Multi-Assay Note:</b> This ", builder_word,
                " workflow supports multiple assays ",
                " (e.g., LCMS_Pos, LCMS_Neg, GCMS). All assays share the SAME design matrix - ",
                " sample assignments, factors, and contrasts apply uniformly across all assays."),
        matrix_heading = "Your design",
        # mod_lipid_design_builder_state_helpers.R:621, :626; mod_lipid_design_builder_display_helpers.R
        # :41, :43, :132 (mod_metab_design_builder_server.R:783, :859, :493, :495)
        builder_texts = c(save_success = "Design saved successfully!",
            no_assignment = "No samples have been assigned to groups.",
            contrast_group_prefix = paste("Note: Contrasts will use 'group' prefix based on",
                "formula: ~ 0 + group"),
            contrast_as_is = "Note: Contrasts will use group names as-is",
            replicate_suffix = "selected samples:"))
}

#' The import-existing-design values of lipid and metab (mod_lipid_design_import_helpers.R;
#' mod_metab_design_import_helpers.R at 3c657c14): the column-mapping inference when
#' `column_mapping.json` is absent, the QC baseline, whether the import runs the DA preflight
#' (`preflight`: both since P-11, an invalid imported design is refused before anything is written),
#' whether the preflight's normalised contrasts replace the file's (`preflight_contrasts`: lipid, as
#' before; metab keeps the file's, so no valid metab import changes), and the state's description. The output `import_dir_path` waits for a path (`req`). The reader is
#' the core's (`readOmicsDesignImport`, KIT-103 W2). `record_design_file`: whether the provenance
#' records the imported design file (lipid) or the owner's source directory (metab, P-14).
#' `check_files_first`: whether the files are checked before the modal closes (metab, P-11).
#' @noRd
omicGuiFeatureDesignImport <- function(annotation_candidates, qc_baseline, preflight, class,
                                       record_design_file, check_files_first, preflight_contrasts) {
    list(plugin = "feature_table", import_dir_path = "req",
        id_candidates = list(id = c("Peak ID", "Alignment ID", "Alignment.ID", "peak id",
            "alignment id"), annotation = annotation_candidates),
        qc_baseline = qc_baseline, preflight = preflight, preflight_contrasts = preflight_contrasts,
        state_description = paste(class, "S4 object created from imported design"),
        reader = readOmicsDesignImport, record_design_file = record_design_file,
        check_files_first = check_files_first)
}

#' One QC sub-tab: its module id, title and component (`mod_<component>_ui/server`), the routes it
#' shows on, and whether its server takes the experiment paths (proteomics' protein specs).
#' @noRd
omicGuiQcTab <- function(id, title, component, routes, needs_paths = FALSE) {
    list(id = id, title = title, component = component, routes = routes, needs_paths = needs_paths)
}

#' The QC sub-tabs of lipid and metab: one unnamed group of the four shared sub-tabs, under today's
#' module ids and titles (mod_lipid_qc.R:58-84, :120-125, the titles at mod_lipid_qc_intensity.R:41,
#' mod_lipid_qc_duplicates.R:42, mod_lipid_qc_itsd.R:41, mod_lipid_qc_s4.R:43; the same in
#' mod_metab_qc.R:53-80, :116-121 and the metab sub-tab UIs).
#' @noRd
omicGuiFeatureQcGroups <- function(route) {
    list(list(id = NULL, title = NULL, component = NULL, tabs = list(
        omicGuiQcTab("intensity", "Intensity Filter", "omic_qc_intensity", route),
        omicGuiQcTab("duplicates", "Duplicate Resolution", "omic_qc_duplicates", route),
        omicGuiQcTab("itsd", "Internal Standards", "omic_qc_itsd", route),
        omicGuiQcTab("samples", "Sample Quality", "omic_qc_samples", route), # KIT-341
        omicGuiQcTab("s4_finalize", "Finalise QC", "omic_qc_finalize", route))))
}

#' The texts of lipid's and metab's QC sub-tabs, which differ only in the feature noun and the class
#' (lipid at b423b764: mod_lipid_qc_intensity.R:46, :47, :70; mod_lipid_qc_intensity_server_helpers.R
#' :22, :150, :202, :219, :235, :263; mod_lipid_qc_duplicates.R:48;
#' mod_lipid_qc_duplicates_server_helpers.R:26; mod_lipid_qc_itsd.R:57; mod_lipid_qc_s4.R:191, :203,
#' :251, :325, :366, :372. Metab: mod_metab_qc_intensity.R:46, :47, :70, :131, :364, :256, :265,
#' :310, :429; mod_metab_qc_duplicates_ui.R:24; mod_metab_qc_duplicates_ui_helpers.R:57;
#' mod_metab_qc_itsd_ui.R:25; mod_metab_qc_s4_server_helpers.R:60, :72, :194, :292, :338, :344).
#' `%d` stands for today's counts, in today's order.
#' @param noun The feature noun (`lipid`, `metabolite`).
#' @noRd
omicGuiFeatureQcTexts <- function(noun, class) {
    capitalised <- paste0(toupper(substr(noun, 1L, 1L)), substring(noun, 2L))
    plural <- paste0(noun, "s")
    c(intensity_heading = paste(capitalised, "Intensity Filter Parameters"),
        intensity_help = sprintf(paste("Filter %s based on intensity thresholds. %ss with low intensities",
            "across many samples will be removed."), plural, capitalised),
        # KIT-335 (VAL-822), DRAFT wording for the owner: the share is judged within each experimental group.
        intensity_proportion_help = sprintf(paste("Keep a %s when, in at least one group, fewer than this proportion of",
            "that group's samples are below the intensity threshold (default: 0.5). A %s that is low in every group is",
            "removed."), noun, noun),
        # KIT-217 (drafts W-1 to W-7 of the ticket's 5.4, for the owner's wording pass, VAL-41): the per-group count of
        # missing values; the figures in the second help are the simulation's (KIT-217 measurement M, 4.5).
        intensity_missing_heading = "Missing values",
        intensity_min_values_label = "Values required per group",
        intensity_min_values_help = sprintf(paste("A %s meets this in a group when it has a value in at least this many of",
            "that group's samples (in every sample, if the group has fewer). A missing value, including a zero read as",
            "missing at import, is not a value. Samples marked as pooled or QC on the Design page are not counted (for a design",
            "saved by an earlier version: groups named like \"pool\"). This rule assumes that, for a",
            "%s that does not change, values go missing for the same reasons in every group (for example, one detection",
            "limit for all samples)."), noun, noun),
        intensity_min_groups_label = "Groups required",
        intensity_min_groups_help = sprintf(paste("A %s is kept only if at least this many groups meet the requirement",
            "above. With the default 1, a %s measured in one group and missing from most or all samples of another is",
            "kept: it is tested if the other group has at least one value, and otherwise listed as not tested, so a drop",
            "to below detection stays visible. Choosing 2 removes such %s. In simulations with 2 groups of 6 samples and",
            "25 %% of values missing, requiring 2 groups removed 29 %% of the %s that truly changed 8-fold, most of them",
            "strongly decreased, and found 71 %% of those changes instead of 82 %%. For 2-fold changes, over all the",
            "simulated designs (2 or 4 groups of 3 to 45 samples, 5 to 25 %% of values missing), both settings found",
            "68 %%. A %s with no value in any sample is always removed. An assay with no value at all is left unchanged,",
            "and its differential analysis is refused."), noun, noun, plural, plural, noun),
        intensity_low_heading = "Low intensity",
        # KIT-335 (VAL-822), DRAFT wording for the owner.
        intensity_share_help = sprintf(paste("The share is counted within each group of the design. Samples marked as",
            "pooled or QC on the Design page, and samples without a group, are left out (for a design saved by an earlier",
            "version: groups named like \"pool\", \"QC\" or \"blank\"). A missing value is not counted as below the",
            "threshold, but its sample still counts in its group's total. A group where the %s has no value does not keep",
            "it; the settings above deal with missing values. Pooled and QC samples are still used in",
            "normalisation, and are not in the differential analysis. Blank and empty samples are removed when the design",
            "is saved."), noun),
        intensity_original_label = sprintf("Original %s:", plural),
        intensity_working = sprintf("Applying %s intensity filter...", noun),
        intensity_result_heading = paste(capitalised, "Intensity Filter Applied Successfully"),
        intensity_total = sprintf("Total: %%d -> %%d %s (removed %%d)", plural),
        # M05 (draft wording): kept of the total, then each assay (several assays only).
        intensity_success = sprintf("Intensity filter applied: kept %%d of %%d %s", plural),
        intensity_error = sprintf("Error applying %s intensity filter:", noun),
        duplicates_help = sprintf(paste("Identify and resolve duplicate %s IDs within each assay. When an ID appears more than",
            "once, one row is kept: the row measured in the most of the design's samples; among rows measured in equally many,",
            "the one with the highest average of its measured values; if still tied, the first in the table as imported. A",
            "missing value or an intensity of 0 counts as not measured. The kept row keeps its own name and annotation.",
            "Only the ID column is checked: rows that share a name or annotation but have different IDs are different",
            "features and are all kept."), noun), # KIT-326: the last two sentences are draft wording for the owner.
        duplicates_none = sprintf("All %s IDs are unique. No resolution needed.", noun),
        itsd_pattern_help = sprintf(paste("Regular expression to identify internal standards. It is matched in the",
            "annotation column, or in the %s ID column when there is no annotation column. Leave empty to use the pattern",
            "set at import."), noun),
        finalize_total_label = sprintf("Total %ss:", capitalised),
        finalize_id_label = sprintf("%s ID Column:", capitalised),
        finalize_count_column = paste0(capitalised, "s"),
        finalize_total = sprintf("Total %s retained: %%d", plural),
        finalize_no_assays = sprintf("Current %s object has no assay data to finalise.", class),
        finalize_no_design = sprintf("Current %s object has no design matrix rows to finalise.", class))
}

#' The lipidomics or metabolomics help on the between-sample methods, with the figures of that omic's simulations only
#' (DRAFT WORDING, VAL-1203, revised with KIT-293, VAL-477).
#' @param prefix `lipid` or `metab`.
#' @noRd
omicGuiFeatureNormHelp <- function(prefix) {
    figures <- if (identical(prefix, "lipid")) c(
        "compared with the ideal analysis, were, in lipidomics (64 samples): quantile 0.053, cyclic loess 0.068. Over all",
        "the designs simulated, from fewest to most extra false findings: internal standards alone (0.001), quantile",
        "(0.058), cyclic loess (0.074). None without internal standards ranked last: it lost the most power to find real",
        "differences (0.071 on average, 0.395 with 6 samples per group).") else c(
        "compared with the ideal analysis, were, in metabolomics (168 samples): quantile 0.059, cyclic loess 0.045. Over all",
        "the designs simulated, from fewest to most extra false findings: with standards, internal standards alone (0.008),",
        "cyclic loess (0.025), quantile (0.046); without standards, cyclic loess (0.023), quantile (0.042), a narrow lead.",
        "None without internal standards ranked last: it lost the most power to find real differences (0.136 on average",
        "without standards).")
    paste(c("These methods assume that most features do not differ between your groups. In simulated data with 20 %",
        "of features changed (no unwanted variation, RUV off), the extra false findings among the findings,", figures,
        "Recommended where your samples contain internal standards: tick 'Apply ITSD normalisation' and set this method to",
        "None (cyclic loess stays the default). This holds while the standards do not move with your groups: it was better",
        "than cyclic loess at a common shift of 0.025 in log2 between groups, no longer clearly better at 0.05 and worse at",
        "0.10, and one standard of five shifted by 1 log2 made it worse. Check the standards in the ITSD Selection tab.",
        "None applies no between-sample correction beyond the internal standards."), collapse = " ")
}

#' The normalisation tab of lipid and metab at 9a98e765 (design 4.7): one layout, written twice
#' (lipid generated by buildLipidNormOptionsControlPanel and buildLipidNormQcTabsetPanel,
#' mod_lipid_norm_ui_helpers.R; metab by hand, mod_metab_norm_ui.R:25-658), differing in the RUV
#' noun, the test ids and the per-omic values of design D7. The option sections, in order: the
#' aesthetics (:8-25), ITSD with its aggregation (:29-52, default median), log2 with its offset
#' (:57-65), the between-sample methods (:70-85), RUV-III with its modes, percentage and k
#' (:90-204), the actions (run, reset; :225-246) and the export button (:251-261). The QC tabs, the
#' stage captions, the assay rows and the RUV tab's texts: buildLipidNormQcTabsetPanel (:285-307;
#' metab :290-658). The managed run and correlation: the core's (utils_workflow_omics_actions.R:254,
#' :347), called by both tabs (mod_lipid_norm_workflow_helpers.R:150, :738;
#' mod_metab_norm_binding_helpers.R:628, mod_metab_norm_session_helpers.R:19). Both start the
#' pre-normalisation QC when the tab is opened (mod_lipid_norm_workflow_helpers.R:871-893;
#' mod_metab_norm_entry_helpers.R:84-96).
#' @param prefix The test-id prefix (`lipid`, `metab`).
#' @param noun The RUV-III control noun (`Lipids`, `Metabolites`).
#' @param export The export's `prefix`, `counts_field` and `samples` rule.
#' @param itsd_table The ITSD selection table builder, `function(assay_data, id_col, annotation_cols)`.
#' @param skip_correlation_flags When skip-correlation sets the tab's flags: before or after the
#'   store commit.
#' @param final_pca The managed final PCA's placeholder sizes.
#' @param managed_correlation_notify Whether a failed managed correlation is also notified as an error (KIT-105 W5).
#' @noRd
omicGuiFeatureNorm <- function(prefix, noun, export, itsd_table, skip_correlation_flags, final_pca, managed_correlation_notify) {
    list(module_id = "norm",
        panels = list(aesthetics = list(),
            itsd = list(aggregation = c("Median (recommended)" = "median", "Mean" = "mean", "Sum" = "sum")),
            # KIT-172: plain log2 (the offset is no longer offered; a record's offset replays).
            log2 = list(offset = 0),
            between_sample = list(methods = c("Cyclic Loess" = "cyclicloess", "Quantile" = "quantile",
                "None" = "none"), default = "cyclicloess",
                # DRAFT WORDING (VAL-1203): NRM-1 of WORDING-PASS-20261125, revised with KIT-293 (VAL-477,
                # docs/qa/workflow-execution/kit/kit-293/outcome.md): sections 1 (ordering, power), 3 (standards) and RS-07.
                help = omicGuiFeatureNormHelp(prefix)),
            # KIT-294 (VAL-458): with the design panel off (today's tab) the mode radio defaults to Skip; with the panel on,
            # the radio under the `legacy` design offers Automatic and Manual only and defaults to Automatic
            # (`omicNormRuvWithoutSkipMode`). Automatic is not labelled "recommended" (draft labels, VAL-41). With the
            # design panel on, the pre-selection is the design list's `none` (KIT-334, VAL-821; `groups_all_features` from VAL-643 (3) to KIT-334).
            ruv_iii = list(modes = c("Automatic" = "automatic", "Manual (advanced users)" = "manual",
                "Skip RUV (default)" = "skip"), default = "skip", percentage = 5, k = 2, noun = noun),
            actions = list(), export = list(button = "export_session")),
        plot_tabs = c("itsd", "ruv", "pca", "density", "rle", "correlation", "correlation_filter", "log"),
        stage_labels = c("Post-Filtering", "Post-Normalisation", "RUV-Corrected"), assay_slots = 2L,
        ruv_heading = "RUV Parameter Optimisation Results",
        ruv_help = paste("Canonical correlation plots and optimisation summary per assay. Each assay is optimised",
            "independently."),
        # The in-process twins and the export's collector and saver: the core's (KIT-105 W4; required since W6).
        run = list(managed = runWorkflowOmicsManagedNormalisation, in_process = runWorkflowOmicsInProcessNormalisation),
        correlation = list(managed = runWorkflowOmicsManagedCorrelation, in_process = runWorkflowOmicsInProcessCorrelation),
        pre_qc_on_entry = TRUE,
        export = c(export, list(collect = collectWorkflowOmicsNormSession, save = saveWorkflowOmicsNormSessionArtifacts)),
        itsd_table = itsd_table,
        testids = c(method = paste0(prefix, "-norm-method"), ruv_mode = paste0(prefix, "-norm-ruv-mode"),
            run = paste0(prefix, "-norm-run"), export = paste0(prefix, "-norm-export-session")),
        skip_correlation_flags = skip_correlation_flags, final_pca = final_pca,
        managed_correlation_notify = managed_correlation_notify,
        # KIT-315 (VAL-561): the declared `none` is the single Skip entry. KIT-334 (VAL-821, F-12): `none` is pre-selected and no
        # option carries the "Recommended" badge (the default is the recommendation).
        ruv_design = omicGuiRuvDesign(prefix, list(features = omicGuiRuvTableFeature(tolower(noun))),
            omic = c(lipid = "lipidomics", metab = "metabolomics")[[prefix]], skip_design = "none",
            hidden_tier_labels = "recommended"))
}

# ------------------------------------------------------------------------------------------------
# KIT-129 W2: the RUV design presets (ticket sections 1 and 2; the user's gate of 2026-11-18). One
# catalogue of designs (tier, label, description, tooltip, what the design does, its k rules) and one table of
# measured figures and notes per route family. The panel section (mod_omic_norm_panels.R) reads them;
# the study parameters, the record and the report templates are to read the same fields.
#
# The figures are KIT-124's: the mean false discovery proportion at a nominal 0.05 in the worst core
# cell with true effects (`fdp`, with the cell in words in `fdp_where`), and the power in the centre
# cell (`power`; 6 per group, 20% changed, one factor); `single_scenario` marks a figure measured in one cell. Each row's
# `source` gives the simulator, arm and cells; it is not shown. To update a figure when a simulation
# finishes, change the row's numbers and `source`, set `status = "measured"`, and drop the rule from
# `k_rules_pending` when a k rule's own figure arrives. The row's figure is the one measured with the pre-selected
# k rule (`k_rule`: the estimated number wherever it is defined, the user's decision M15 of 2026-11-18); a figure
# measured with the other rule is in `k_rule_figures`, by rule, with its own `source`. Nothing is computed from
# these numbers.
# ------------------------------------------------------------------------------------------------

#' The omics whose declared `none` is their single Skip entry (KIT-315, VAL-561): the run maps it to today's legacy Skip
#' request. Their normalisation group names it as `ruv_design$skip_design`.
#' @noRd
OMIC_RUV_SKIP_ENTRY_OMICS <- c("lipidomics", "metabolomics")

#' Whether the RUV design section is shown for an omic (the gate of KIT-129 W2; KIT-315, VAL-561: with the option unset it is
#' shown for every omic, lipidomics and metabolomics included, where `none` is pre-selected, KIT-334).
#' `options(MultiScholaR.ruv_design_panel = TRUE)` shows it for every omic and `FALSE` for none (the global override, as
#' the test setting sets it).
#' @param omic The omic; the gate is the same for every omic, and NULL (no omic) means every omic.
#' @return One logical.
#' @noRd
omicGuiRuvDesignEnabled <- function(omic = NULL) {
    override <- getOption("MultiScholaR.ruv_design_panel", NULL)
    if (is.null(override)) TRUE else isTRUE(override)
}

#' KIT-441 (VAL-1003). Whether the two batch options are offered: whenever the design section is (`omicGuiRuvDesignEnabled()`),
#' so no test-features switch is needed; the options are still shown only where the design declares a batch
#' (`omicNormRuvMarkBatchOptions()`). With the panel off (`FALSE`, the legacy radio) nothing is offered.
#' @return One logical.
#' @noRd
omicGuiRuvBatchOptionsEnabled <- function() omicGuiRuvDesignEnabled()

#' The log2 step's texts of lipidomics and metabolomics (KIT-172; proposed wording, implemented as proposed, the owner
#' edits before release, VAL-41): the section's sentence, the recorded-offset sentence of a project whose record used an
#' offset (`%s` the offset), the step-log line of the values set to missing (`%s` the counts per assay), the
#' interactive volcano's sentence where missing cells are drawn, and the warning shown when `scale` runs on log2 values
#' below 0 (`%s` the counts per assay).
#' @noRd
omicGuiLog2Texts <- function() {
    c(help = "log2 of each value; zeros are read as not detected at import",
        recorded_offset = paste("This project's record used log2(x + %s) for this step; its results replay with that offset.",
            "A new run uses plain log2."),
        nonpositive_log = "Log2 step: values set to missing (0 or below; not finite): %s",
        volcano_missing = paste("Samples with no value for a feature are drawn at 0 in this plot's sample panel; the",
            "interactive plot cannot draw missing values."),
        scale_warning = paste("Scale normalisation rescales each sample so that the median of its absolute log2 values is the",
            "same in every sample. Because it divides log2 values instead of shifting them, its result depends on the unit of",
            "your table (for example \u00b5M against nM). In this data, %s values reaching the log2 step are below 1, so",
            "their log2 values are negative, and taking absolute values treats a log2 value of \u22122 like +2. Cyclic Loess",
            "and Quantile do not depend on the unit."))
}

#' The internal-standard texts of the lipidomics and metabolomics tabs and records (KIT-260, VAL-241: OD-2 (b), OD-3 (a),
#' OD-4 (a); proposed wording, implemented as proposed, the owner edits it before release, VAL-41).
#' @noRd
omicGuiItsdTexts <- function() {
    c(import_help = paste("The pattern is case-sensitive. It is matched in the annotation column chosen above, or in",
            "the identifier column when no annotation column is chosen (the integration also looks in the identifier column). With 'Apply ITSD normalisation' ticked and no standard",
            "selected in the ITSD Selection tab, every matching row is used as an internal standard to normalise each sample",
            "and is then removed from the data. Leave it empty for none."),
        # %s: the assay; %d: the rows; %s: the rows, each as `row`.
        used_log = "ITSD, assay %s: %d rows used as internal standards, then removed: %s",
        # %s: the annotation; %s: the identifier column; %s: the identifier.
        row = "%s (%s %s)",
        # %s: the identifier column; %s: the identifier (a row without an annotation).
        row_no_annotation = "%s %s",
        # %s: the counts per assay in words.
        used_notification = paste("Internal-standard normalisation used %s rows as internal standards and removed them;",
            "the log names them."),
        # %s: where, e.g. "assay LCMS_Pos, 9 rows".
        legacy_note = paste("This project was imported with an internal-standard pattern that also matches features MS-DIAL",
            "annotated without MS/MS, or names containing 'IS-' in capitals; such features were used as internal standards",
            "and removed (%s)."),
        # %s: the data set; %s: the rows, each as `row`.
        integration_names = "%s: internal standards marked: %s.")
}

#' The proteomics label-free and TMT log2 texts (KIT-177; proposed wording, implemented as proposed, the owner edits
#' before release, VAL-41): the reopen sentence of a design saved by an earlier version, the notification and step-log
#' lines of the values set to missing at the design step (`%d` the counts), the refusal of a negative or infinite
#' quantity (`%s` the run and the values), and the warning shown when `scale` runs on log2 values below 0 (`%d` the count).
#' @noRd
omicGuiProtLog2Texts <- function() {
    c(reopen = paste("This design was saved by an earlier version, which added 1 to every value before taking log2.",
            "Your saved results are unchanged. If you save the design again, values are log2-transformed without adding 1,",
            "and later results will differ slightly, most for small values."),
        notice_zero = "%d values of 0",
        notice_nan = "%d values that were not a number",
        notice_both = "%d values of 0 and %d values that were not a number",
        notice_tail = "were read as not measured (missing). They are not used in the analysis.",
        log_zero = "Values equal to 0 set to missing: %d",
        log_nan = "Values that were not a number set to missing: %d",
        refusal = paste("Run '%s' contains negative or infinite values (for example %s). Quantities must be zero or",
            "positive; correct the file and import it again."),
        scale_warning = paste("Scale normalisation divides each sample by the median of its absolute log2 values. In this",
            "data, %d values are below 1, so their log2 values are negative, and taking absolute values treats a log2",
            "value of \u22122 like +2. The result then depends on the unit of your table. Cyclic Loess and Quantile do not",
            "have this problem."),
        scale_log = "Scale normalisation: log2 values below 0 in the input: %d")
}

#' An omic's RUV design group: the gate, the tier labels, the k rules and its tables.
#' @param prefix The omic's test-id prefix.
#' @param tables The preset tables, named; the first is the one the tab opens with.
#' @param route_tables The workflow types that take another table, named by type; NULL for none.
#' @param conditions The conditions the omic's simulations cover, shown under the options; NULL for none.
#' @param omic The omic's name, for the gate (`omicGuiRuvDesignEnabled`).
#' @param skip_design KIT-315 (VAL-561): the design that is the omic's single Skip entry (lipidomics and metabolomics:
#'   `none`); the run maps it to today's legacy Skip request and the legacy radio does not offer Skip again. NULL for none.
#' @param hidden_tier_labels KIT-315 (OQ-2): the tiers whose label is not shown on screen (the tier itself is unchanged).
#' @return The norm group's `ruv_design`.
#' @noRd
omicGuiRuvDesign <- function(prefix, tables, route_tables = NULL, conditions = NULL, omic = NULL, skip_design = NULL,
    hidden_tier_labels = NULL) {
    design <- list(enabled = omicGuiRuvDesignEnabled(omic), testid = paste0(prefix, "-norm-ruv-design"),
        tiers = c(recommended = "Recommended", valid_with_conditions = "Valid with conditions",
            legacy = "Legacy", none = "None"),
        k_rules = omicGuiRuvKRules(), tables = tables)
    design$route_tables <- route_tables
    design$conditions <- conditions
    design$skip_design <- skip_design
    design$hidden_tier_labels <- hidden_tier_labels
    design
}

#' The three rules for the number of factors (k), with the texts shown behind the choice's explanation (ticket
#' section 2; kit-124/design-review-20261118.md section 5: what each reads, for and against, the measured counts).
#' The ids are the record's `ruv_k_rule` values. Wording: docs/qa/workflow-execution/kit/kit-129/panel-ui/
#' wording-review.md (plain words first, the method's name second).
#' @return A named list of `label`, `reads`, `pros`, `cons` and `diagnostic`.
#' @noRd
omicGuiRuvKRules <- function() {
    list(
        num_sv_be = list(label = "Estimated number",
            reads = paste("The software estimates how many unwanted factors the data contain. It first sets the",
                "differences between the groups aside, then counts the patterns (principal components) in what is",
                "left that explain more of the variation than they do in 20 random shuffles (permutations) of the",
                "data. Method: sva::num.sv, method \"be\"."),
            pros = paste("It counts the factors directly, needs no control features and gives the same answer every",
                "time (fixed random seed). It is the pre-selected rule of every approach that estimates k.",
                # KIT-400 (DRAFT, M3b, item 13): the simulated counts are gone.
                "In simulation it was on average close to the true number of factors."),
            cons = paste("It comes from surrogate variable analysis (the sva package), not from the RUV publications.",
                "Because the group differences are set aside first, a factor that is tied to the groups can be",
                "under-counted. It is a rough estimate with only 3 samples per group.",
                if (!requireNamespace("sva", quietly = TRUE)) "It needs the optional R package sva, which is not installed."),
            diagnostic = paste("For each pattern, the share of the remaining variation it explains in your data",
                "beside the shuffled data, with the estimated number marked (RUV QC tab).")),
        sweep_bounded = list(label = "Separation rule",
            reads = paste("Uses the canonical-correlation plot, which shows for each k how strongly the first k",
                "patterns in the data are related to the groups: one curve for all features, one for the control",
                "features only. The rule takes the k at which the two curves are furthest apart, with an upper",
                "limit on k in small experiments."),
            pros = paste("It is this package's established diagnostic, links k to the controls you chose and needs",
                "no extra package."),
            # KIT-400 (DRAFT, M3b, item 13): the simulated counts are gone.
            cons = paste("It tends to count too many factors when there is one, and too few when there are several. It",
                "shows how free the controls are of group differences, not how many factors there are. It cannot be",
                "used when all features are the controls."),
            diagnostic = "The canonical-correlation plot and its table (RUV QC tab)."),
        user = list(label = "Your own number",
            reads = "You enter the number of factors.",
            pros = paste("The RUV publications ask for judgement guided by diagnostic plots rather than one",
                "automatic rule. Every approach accepts a number."),
            # KIT-400 (DRAFT, M3b, item 10): the sentence on the figures' rule is gone.
            cons = "It is only as good as your reading of the diagnostic plots.",
            diagnostic = paste("The estimated number's plot and the canonical-correlation plot. When all features",
                "are the controls, the canonical-correlation plot is drawn with controls chosen from the data, and",
                "says so.")))
}

#' The designs' common part (ticket section 1's table): tier, label (what is done, in plain words), description
#' (the visible second line: how, with the method's name), tooltip (the exact statement, extra detail only),
#' replicate structure, control rule, test form (the record's values) and k rules (section 2: the estimated number
#' for every design with a k, and pre-selected there (decision M15); the separation rule where a separate control
#' set exists; `k_rules_pending` are the combinations without a measured figure of their own: none since the new
#' arms were scored). The two legacy designs' descriptions end with what their test reads (`omicGuiRuvTable`).
#' @param features The omic's features in words (`proteins`, `genes`, `lipids`, `metabolites`).
#' @param method The RUV method's name by kind of design: `replicates` and `controls`, and `first_pass` where it differs
#'   from `controls` (transcriptomics: RUVs for the first-pass design since KIT-313, RUVg for a supplied list).
#' @return A named list of options without their figures.
#' @noRd
omicGuiRuvDesignCatalogue <- function(features, method) {
    in_model <- paste("The estimated factors are included as covariates in the differential model, which is fitted",
        "to the uncorrected values; the corrected values are used for plots and export only.")
    first_pass_method <- if ("first_pass" %in% names(method)) method[["first_pass"]] else method[["controls"]]
    earlier <- sprintf(paste("The %s that differ least between the groups in a first test serve as controls; an",
        "automatic search chooses how many of them, and the number of factors."), features)
    list(
        groups_all_features = list(id = "groups_all_features", tier = "recommended",
            label = sprintf("Estimate from all %s, within your groups", features),
            description = sprintf(paste("Samples of the same group are treated as replicates of each other, and all",
                "%s are used to estimate the unwanted variation (%s)."), features, method[["replicates"]]),
            tooltip = sprintf("%s with the experimental groups as replicate sets and all %s as negative controls. %s",
                method[["replicates"]], features, in_model),
            replicate_structure = "group", control_rule = "all_features", test_form = "factors_in_model",
            k_rules = c("num_sv_be", "user"), k_rule = "num_sv_be"),
        technical_replicates = list(id = "technical_replicates", tier = "valid_with_conditions",
            label = sprintf("Estimate from all %s, within your technical replicates", features),
            description = sprintf(paste("The technical replicates declared in the experimental design are compared",
                "with each other, and all %s are used to estimate the unwanted variation (%s)."), features,
                method[["replicates"]]),
            tooltip = sprintf(paste("%s with the technical replicates declared in the design as replicate sets and all",
                "%s as negative controls. %s"), method[["replicates"]], features, in_model),
            replicate_structure = "technical_replicates", control_rule = "all_features",
            test_form = "factors_in_model", k_rules = c("num_sv_be", "user"), k_rule = "num_sv_be"),
        supplied_controls = list(id = "supplied_controls", tier = "valid_with_conditions",
            label = sprintf("Estimate from your own list of control %s", features),
            description = sprintf(paste("You supply %s that you know do not differ between the groups (negative",
                "controls); the unwanted variation is estimated from them (%s)."), features, method[["controls"]]),
            tooltip = sprintf(paste("%s with a list of %s you know not to change between the groups as negative",
                "controls. %s"), method[["controls"]], features, in_model),
            replicate_structure = "group", control_rule = "supplied_list", test_form = "factors_in_model",
            k_rules = c("num_sv_be", "sweep_bounded", "user"), k_rule = "num_sv_be"),
        first_pass_nulls = list(id = "first_pass_nulls", tier = "valid_with_conditions",
            label = sprintf("Estimate from control %s chosen from the data", features),
            description = sprintf("%s (%s)", omicGuiRuvFirstPassAssumption(features), first_pass_method),
            tooltip = sprintf("%s with negative controls chosen from the data. %s %s", first_pass_method,
                omicGuiRuvFirstPassAssumption(features), in_model),
            replicate_structure = "group", control_rule = "first_pass_least_changed", test_form = "factors_in_model",
            k_rules = c("num_sv_be", "sweep_bounded", "user"), k_rule = "num_sv_be"),
        # KIT-314 (VAL-559, VAL-560): the two candidate options for a declared batch; DRAFT wording for the owner (VAL-560 F).
        batch_in_model = list(id = "batch_in_model", tier = "valid_with_conditions",
            label = "Use the batch you entered in the model",
            description = "Uses the batch you entered in the statistical model. Does not remove other unwanted variation.",
            tooltip = sprintf(paste("No removal of unwanted variation. The differential model is the groups plus the batch",
                "you entered in the design (~ group + batch), fitted to the normalised values of the %s."), features),
            test_form = "batch_in_model", k_rules = character()),
        groups_all_features_batch = list(id = "groups_all_features_batch", tier = "valid_with_conditions",
            label = sprintf("Estimate from all %s within your groups, and use the batch you entered", features),
            description = paste("Removes unwanted variation using the samples of each group as replicates, and also uses the batch",
                "you entered in the statistical model."),
            tooltip = sprintf(paste("%s with the experimental groups as replicate sets and all %s as negative controls. %s",
                "The batch you entered in the design is also a term of the differential model (~ group + batch + the factors)."),
                method[["replicates"]], features, in_model),
            replicate_structure = "group", control_rule = "all_features", test_form = "factors_and_batch_in_model",
            k_rules = c("num_sv_be", "user"), k_rule = "num_sv_be"),
        legacy = list(id = "legacy", tier = "legacy", label = "Approach of earlier versions", description = earlier,
            tooltip = sprintf(paste("The approach of earlier versions: the least significant %s of a first test are",
                "the negative controls, and a search over the share of controls (a sweep) chooses how many and k."),
                features),
            replicate_structure = "group", control_rule = "sweep_least_significant", k_rules = character()),
        legacy_correction = list(id = "legacy_correction", tier = "legacy",
            label = "Approach of earlier versions, values corrected before the test", description = earlier,
            tooltip = sprintf(paste("The approach of earlier versions in its correction mode: the least significant",
                "%s of a first test are the negative controls, the quantified matrix is corrected and the model",
                "carries no factors."), features),
            replicate_structure = "group", control_rule = "sweep_least_significant",
            test_form = "corrected_then_tested", k_rules = character()),
        none = list(id = "none", tier = "none", label = "No removal of unwanted variation",
            description = "The differential test is run on the normalised values as they are.",
            tooltip = "No RUV: the differential test reads the normalised values.",
            test_form = "none", k_rules = character()))
}

#' KIT-441 (VAL-1003; DRAFT wording for the owner, VAL-41, M3b: no figure and no simulation word in the note). The rows of
#' the two batch options in a table, now shown whenever a batch is declared: measured, with the figures of the KIT-314 counted
#' tables (`docs/qa/workflow-execution/kit/kit-314/counted/scored-means.tsv`; cell means over 1,000 seeds; the false
#' discovery proportion is the worst cell of the batch cells B0, BP25, BP50, BU, BC and BM as in the decision table, the power
#' is the cell S8 with the true batch entered). The figures are in the fields and in `source`, never in the note.
#' @param sim The simulator of the table: `s1` (classic), `s2` (DIA with limpa), `s3` (transcriptomics), `s4` (lipids, metabolites).
#' @param not_advised A named list of the notes (by design id) that say "Not advised" where the figures were poor (owner Q1,
#'   2026-12-16: DIA with limpa, lipidomics, metabolomics); the option stays offered.
#' @param extra_source Text appended to the source of both rows (the real data run of the classic table), or NULL.
#' @return A named list of the two rows without `needs` (the combined row takes the first option's).
#' @noRd
omicGuiRuvBatchRows <- function(sim, not_advised = list(), extra_source = NULL) {
    cell <- omicGuiRuvCells()
    f <- list(
        s1 = list(bim = c(0.025, 0.358, "bu"), comb = c(0.059, 0.630, "bp50"), where = "BU 0.025, S8 0.008; arm 52 BP50 0.059, S8 0.054"),
        s2 = list(bim = c(0.173, 0.469, "bu"), comb = c(0.083, 0.545, "bm"), where = "BU 0.173, S8 0.076; arm 52 BM 0.083, S8 0.049"),
        s3 = list(bim = c(0.060, 0.724, "bm"), comb = c(0.108, 0.225, "bm"), where = "BM 0.060, S8 0.049; arm 52 BM 0.108, S8 0.050"),
        s4 = list(bim = c(0.338, 0.392, "bc"), comb = c(0.302, 0.217, "bm"), where = "BC 0.338, S8 0.290; arm 52 BM 0.302, S8 0.079"))[[sim]]
    source <- function(arm) paste0("KIT-441 (VAL-1003): KIT-314 counted tables, scored-means.tsv, simulator ", toupper(sim), " arm ", arm,
        " (cell means over 1,000 seeds): worst batch cell ", f$where, "; power in the cell S8 (true batch entered)",
        if (!is.null(extra_source)) paste0("; ", extra_source))
    row <- function(id, key, arm, note) list(status = "measured", fdp = as.numeric(f[[key]][[1L]]),
        fdp_where = cell[[f[[key]][[3L]]]], power = as.numeric(f[[key]][[2L]]), note = not_advised[[id]] %||% note, source = source(arm))
    list(
        batch_in_model = row("batch_in_model", "bim", 51L, paste("Use this one if you entered a batch (for example a TMT plex or a",
            "plate) and want it in the statistical model. It does not remove other unwanted variation.")),
        groups_all_features_batch = row("groups_all_features_batch", "comb", 52L, paste("Use this one if you entered a batch and also",
            "expect other unwanted variation: it is removed using the samples of each group, and the batch is also in the model. It needs",
            "no technical replicates.")))
}

#' One preset table: the catalogue's designs in the rows' order, each with its measured figure and note. A legacy
#' design's description ends with what its test reads in this table (its `test_form`).
#' @param features,method `omicGuiRuvDesignCatalogue()`'s arguments.
#' @param rows The omic's rows, named by design: `status`, the figure, `note`, `source`, and any field of the
#'   catalogue the omic words differently.
#' @param selected_with_technical_replicates The design selected when the design declares technical replicates;
#'   `none` (KIT-334, VAL-821: no RUV is the default whatever the design); NULL where the omic has none.
#' @param k_rules_not_offered The k rules the run path does not take on this route, named, with the reason; NULL for
#'   none.
#' @param batch_rows `omicGuiRuvBatchRows()`'s rows of the two batch options, or NULL for a table without them.
#' @param selected The design selected when the tab opens: `none`, in every omic (KIT-334, VAL-821; `groups_all_features` was
#'   selected from VAL-643 (3) to KIT-334). The tier `recommended` still names `groups_all_features`.
#' @return The table. The selected design is the recommended one (decision M2; KIT-129 fourth pass item 2): the
#'   section is shown only with its gate on, so today's tab is unchanged.
#' @noRd
omicGuiRuvTable <- function(features, method, rows, selected_with_technical_replicates = "none",
    k_rules_not_offered = NULL, selected = "none", batch_rows = NULL) {
    catalogue <- omicGuiRuvDesignCatalogue(features, method)
    # KIT-314, KIT-441: the two batch options, measured on the simulator (`omicGuiRuvBatchRows()`); `omicNormRuvMarkTable()`
    # shows them whenever the design declares a batch. DRAFT wording for the owner.
    if (!is.null(batch_rows)) {
        at <- match("legacy", names(rows), nomatch = length(rows) + 1L)
        batch_rows$groups_all_features_batch$needs <- rows[["groups_all_features"]]$needs
        rows <- append(rows, batch_rows, after = at - 1L)
    }
    reads <- c(corrected_then_tested = "The values are corrected first, and the differential test is run on the corrected values.",
        factors_in_model = paste("The estimated factors are included as covariates in the differential test, which",
            "is run on the uncorrected values."))
    table <- list(selected = selected, recommended = "groups_all_features",
        options = unname(lapply(names(rows), \(id) {
            option <- utils::modifyList(catalogue[[id]], rows[[id]])
            if (identical(option$tier, "legacy")) {
                option$description <- paste(option$description, reads[[option$test_form]],
                    "Its settings appear below when it is selected.")
            }
            option
        })))
    table$selected_with_technical_replicates <- selected_with_technical_replicates
    table$features <- features
    table$texts <- omicGuiRuvTexts(features)
    # KIT-327: where the omic words an approach's label differently, the figure names it as this table shows it
    table$texts[paste0("factors_design_approach_", names(rows))] <- vapply(table$options, \(option) option$label, character(1))
    table$k_rules_not_offered <- k_rules_not_offered
    table
}

#' The RUV design section's texts beside the preset tables (KIT-129 fourth pass): the reasons an option or a k rule is
#' not available, the labels of the inputs the run reads, and the run's refusals of the panel's choices. One wording
#' table, under the user's review with the presets (docs/qa/workflow-execution/kit/kit-129/panel-ui/wording-review.md).
#' @param features The omic's features in words (`proteins`, `genes`, `lipids`, `metabolites`).
#' @return A named character vector.
#' @noRd
omicGuiRuvTexts <- function(features) {
    feature <- sub("s$", "", features)
    # KIT-327: the approaches' labels as the options show them (the labels read the features only, not the method's name)
    approaches <- omicGuiRuvDesignCatalogue(features, c(replicates = "", controls = ""))
    c(no_technical_replicates = "the experimental design declares no technical replicates.",
        technical_replicates_declared = paste("the experimental design declares technical replicates, so the approach",
            "within your technical replicates is used instead."),
        not_available = "This approach is not available:",
        k_rule_not_available = "This rule for the number of factors is not available here:",
        # VAL-526 (owner's exact label, used through this frame); the count line below it is a DRAFT for the owner's final look
        # (VAL-41); the hint is the owner's exact text, shown by the app only when nothing in the typed list matched.
        # VAL-526 (owner's exact label, kept; KIT-312 shows it beside the design tab's box).
        control_list = sprintf(paste("Your control %s: one identifier per line, exactly as it appears in your data's identifier column.",
            "Spaces, commas and semicolons are part of the identifier."), features),
        # KIT-312 (section C, DRAFT wording for the owner, VAL-41): the list is entered once, in the design tab; the
        # normalisation tab shows it read-only.
        control_list_design = "Control features for RUV (optional)",
        # KIT-389 (DRAFT): one plain line saying what the box is, shown before the help; the owner sets the final wording.
        control_list_what = sprintf(paste("Leave this empty unless you have %s known not to change between your groups (for example",
            "spike-in standards); while a list is entered, RUV on the Normalisation tab uses only these. Used by the RUV approach",
            "'%s own list of control %s' on the Normalisation tab."), features,
            # G3-08: the approach's name as that omic shows it (lipids and metabolites have their own, ruled 2026-11-19).
            if (features %in% c("lipids", "metabolites")) "Your" else "Estimate from your", features),
        control_list_help = if (identical(features, "genes")) paste("Genes you list here are kept through the expression filter (a gene with the same count in every sample is still removed) so",
            "that RUV can use them as controls, and are not tested for differential expression. While a list is entered, the",
            "expression filter keeps it, and RUV runs only with the supplied controls approach: any other approach is refused",
            "until you clear the list and run the quality control again. Changing the list and saving the design again sets",
            "aside the quality control and the later steps made with the old list.") else
            sprintf(paste("%s you list here are kept through the intensity,",
            "expression and missing-value filters so that RUV can use them as controls, and are not tested for",
            "differential abundance. A control with a missing value in any sample cannot be used as a control. While a list is",
            "entered, every quality filter keeps it, and RUV runs only with the supplied controls approach: any other approach",
            "(in lipidomics and metabolomics also skipping RUV) is refused until you clear the list and run the quality control again. A listed internal standard",
            "that the ITSD normalisation removes is removed before RUV and is reported as removed as internal standard. Changing",
            "the list and saving the design again sets aside the quality control and the later steps made with the old list."),
            paste0(toupper(substring(features, 1L, 1L)), substring(features, 2L))),
        control_list_readonly = "Control features for RUV, as entered in the design tab (read only)",
        control_list_readonly_empty = paste("No control features were entered. To use the supplied controls approach, enter",
            "them in the design tab and save the design again; quality control and the later steps are then run again."),
        control_list_count = "%d identifiers read from your list",
        control_list_count_one = "1 identifier read from your list",
        control_list_none_matched = paste("None of the identifiers in your list was found in your data. Put each identifier on its own",
            "line, exactly as it appears in your data: a line with commas, semicolons or tabs (for example a row copied from a",
            "spreadsheet) is read as one identifier."),
        seed = "Random seed for the estimated number:",
        k_missing = "Enter the number of factors (k) as a whole number of 1 or more.",
        # KIT-314 (DRAFT wording for the owner, VAL-560 F): the batch options' refusals. `%s`: the group pairs.
        batch_aliased = paste("Your batches and groups cannot be separated (a batch lies within one group, a batch holds",
            "several whole groups, or the batches are the same as the groups), so a difference between these groups could be a",
            "batch difference. This option cannot be used for: %s."),
        batch_too_few_df = "there are too few samples left over after the groups and the batches for this option.",
        batch_combined_too_few_df = "there are too few samples left over after the groups, the batches and one removed factor for this option.",
        batch_supplied_list = "a supplied control list needs the supplied-controls option.",
        seed_invalid = "Enter the random seed for the estimated number as a whole number.",
        list_missing = sprintf("Enter at least one control %s identifier in the design tab and save the design again.", feature),
        # KIT-129 fourth pass item 3: what the run did, under the options.
        result_heading = "What the last run did",
        result_design = "Approach used:",
        # KIT-400 (DRAFT, M3a): after a run of the approach of earlier versions (a reopened project).
        result_legacy_earlier = paste("This project was normalised with the approach of earlier versions, which this version no",
            "longer offers for new runs. The saved results are unchanged. If you run the normalisation again, the approach",
            "selected above is used and the results after this step are replaced."),
        # KIT-334 (VAL-821), DRAFT wording for the owner (VAL-41): said under the options before a run, and after a run that used none.
        default_none = paste("By default no RUV is applied: the differential analysis uses the model of your experimental design alone,",
            "with no unwanted-variation factors. RUV is available: choose one of the other approaches below to apply it."),
        result_none = "No RUV was applied: the differential analysis uses the model of your experimental design alone. RUV is available; choose another approach and run again to apply it.",
        result_k = "Number of factors (k):",
        result_rule_num_sv_be = "estimated number",
        result_rule_sweep_bounded = "separation rule",
        result_rule_user = "your own number",
        result_k_estimate = "estimated number for comparison:",
        result_k_estimate_none = "the estimated number could not be computed:",
        result_sets_group = "Replicates used: the samples of each group.",
        result_sets_technical_replicates = "Replicates used: your technical replicates (the measurements of each biological sample).",
        result_not_applied = "Unwanted variation was not removed:",
        result_seed = "Starting value of the random draws behind the estimated number (seed):",
        result_assay = "Assay",
        # KIT-129 fifth pass item 3: a supplied list. %d: the identifiers listed, then those found in the data.
        result_list = "Your list: %d identifiers, of which %d were found in your data.",
        # KIT-312 (ticket 3.7, DRAFT wording for the owner): listed identifiers the ITSD normalisation removed as standards.
        result_list_itsd = "%d of them were removed as internal standards by the ITSD normalisation, so they are not controls.",
        result_list_kept = "%d of them were kept through the quality filters although they would otherwise have been removed.",
        # KIT-322 (DRAFT wording for the owner's wording pass): a list written in the import spelling, matched through the
        # accession clean-up. %d: the entries matched to the accession that now stands for their group.
        result_list_translated = "%d of them were listed as protein groups or with an isoform number in your import table. They were matched to the accession that now stands for the group after the accession clean-up.",
        # %d: the entries not found, then those removed by a step, only inside a group, in a merged row, dropped, not in the table.
        result_list_not_found = "%d were not found: %d removed by a quality filter or another step, %d only inside a protein group (list the group itself to use it), %d in a row that merged other groups you did not list, %d dropped by the accession clean-up (decoy or contaminant only), %d not in your table.",
        # %d: the rows of the table the entries stand for.
        result_list_controls = "These identifiers are %d rows of your table.",
        # %d: the rows that combine several protein groups and are not used.
        result_list_merged = "%d rows of your table combine several protein groups after the accession clean-up. They are used as controls only when every one of their groups is in your list.",
        result_controls = "Controls used (measured in every sample):",
        separation_plot_heading = "Number of factors (k): the separation rule",
        # KIT-129 sixth pass (decisions M35, M36; drafts, the user sets the final wording): the check that an estimated
        # unwanted factor is associated with the groups, as a detection limit.
        # detectable: the largest association (0 to 1), the detection limit. KIT-400 (DRAFT, M3b, item 14): the two
        # sentences with the simulated false discovery proportions are gone.
        association_detectable = paste("An estimated unwanted factor is associated with your groups (%s; values above %s",
            "are detectable for this approach)."),
        # VAL-833 (draft wording, the owner's): above the detection limit but not above what a factor unrelated to the groups
        # reaches in 95 of 100: the largest association, the detection limit, the 95-in-100 value.
        association_within_range = paste("The largest association of an estimated unwanted factor with your groups (%s) is",
            "above the detection limit for this approach (%s) but within the range expected when no estimated factor is related to",
            "your groups (the largest of the unrelated factors stays at or under %s in 95 of 100)."),
        # not detectable: the largest association, then the detection limit.
        association_not_detectable = paste("No association between the estimated unwanted factors and your groups was",
            "detectable (largest %s; detection limit %s)."),
        # no limit: the largest association.
        association_no_limit = paste("Largest association of an estimated unwanted factor with your groups: %s. No detection",
            "limit has been established for this approach with this rule for the number of factors."),
        # M35: a typed k equal to the estimated number is checked against the estimated number's limit.
        association_typed_k_equals = paste("Your number of factors equals the estimated number, so the detection limit of the",
            "estimated number applies."),
        association_not_measured = "not measured",
        # DIA with limpa: the largest association.
        # KIT-400 (DRAFT, M3b, item 14): the simulated percentages are gone.
        association_dia_limpa = paste("Largest association of an estimated unwanted factor with your groups: %s. In DIA with",
            "limpa no detection limit has been established, so only strong associations would be detectable."),
        association_legacy = paste("No detection limit exists for the approach of earlier versions: the association of its",
            "factors with your groups does not show this condition, so it is not checked."),
        # KIT-129 fifth pass item 5: the RUV QC tab's column heading of the check.
        association_column = "Unwanted factors and your groups",
        # KIT-316 (VAL-559 item 3, VAL-562): the diagnostics beside the RUV choice. DRAFTS for the owner (VAL-41, VAL-560 F),
        # listed in docs/qa/workflow-execution/kit/kit-316/outcome.md. One template per diagnostic and status: only
        # numbers and names are filled in (`ruvDiagnosticSentences`), every number by `formatRuvDiagnosticNumber`.
        diag_heading = "What your data show (open to see plots of your own data that help you choose)",
        # KIT-400 (DRAFT, D2): the section is closed until opened and says where its plots come from.
        diag_head = paste("These plots are calculated from your own data, not from simulations. They describe your data;",
            "they do not choose for you. No approach is best on every data set."),
        diag_caption_before = paste("Before normalisation, on log2 values with each sample's median removed; some of what",
            "stands out here may be removed by your normalisation."),
        diag_caption_before_counts = paste("Before normalisation, on TMM log-CPM; some of what stands out here may be removed",
            "by your normalisation."),
        diag_caption_after = "After your normalisation.",
        # after a run of KIT-314's batch designs: the values read are not the display matrix (ticket section 9)
        diag_caption_after_batch = "After your normalisation, before the batch is removed for plots.",
        diag_assay = "Assay %s",
        diag_d1_heading = "Groups and batches",
        diag_d2_heading = "Variation the declared batch explains",
        diag_d3_heading = "Patterns left after the groups",
        diag_d3_batch_heading = "Patterns left after the groups and the batch",
        diag_d4_heading = "What the patterns go with",
        diag_d5_heading = "Your control features between the groups",
        diag_d6_heading = "The estimated factors",
        diag_d7_heading = "Effect on your comparisons",
        diag_d8_heading = "Controls not used for the estimate, before and after",
        # Rule L. %s: the labels rearranged, where, the level, the arrangements.
        diag_level = "With the %s labels rearranged %s this was at most %s in 95 of 100 arrangements (%s).",
        diag_level_within = "within your groups",
        diag_level_among = "among your samples",
        diag_level_enumerated = "all %s arrangements",
        diag_level_drawn = "%s arrangements drawn at random, seed %s",
        diag_level_too_few = "Too few samples for a chance level (%s distinct arrangements).",
        diag_level_technical = "Chance level not available yet with technical replicates.",
        diag_d1 = "Your %s groups and %s batches: the table gives the number of samples of each group in each batch.",
        # D1's cost of the batch in the model, per comparison that can be separated; shown only while the batch options are
        # offered (VAL-560). %s: the comparison, the factor on its standard errors, the degrees of freedom lost, and the
        # residual degrees of freedom without and with the batch.
        diag_d1_cost = paste("With the batch in the statistical model, the comparison %s has standard errors %s times as",
            "large from the layout alone, and %s fewer degrees of freedom (%s to %s)."),
        diag_d1_separable = "These comparisons can be separated from the batch: %s.",
        diag_d1_inseparable = paste("%s cannot be separated from the batch: a difference between these groups could be a batch",
            "difference. The options that use the batch cannot separate them. Removal without the batch sometimes did so on",
            "one public data set and cannot be relied on."),
        diag_d2 = sprintf(paste("The batch explains %%s %%%% of the variation left after the groups in a typical %s (median of %%s",
            "measured in every sample)."), feature),
        diag_d2_share = sprintf(paste("%%s %%%% of these %s are above the level one %s reaches 5 times in 100 when the batch has",
            "no effect."), features, feature),
        diag_d2_share_all = sprintf("Of all %%s %s with enough samples, %%s %%%% are above that level.", features),
        diag_d2_nested = "Only differences between batches of the same group can be measured here.",
        diag_d2_one_level = "Not computable: the batch has one level.",
        diag_d2_same_as_groups = "Not computable: the batch is the same as the groups.",
        diag_d2_too_few_df = "Not computable: too few samples to measure the batch beside the groups.",
        diag_d2_no_feature = sprintf("Not computable: no %s has enough samples.", feature),
        diag_d3_count = "After your groups are removed, the run's rule counts %s patterns.",
        diag_d3_count_one = "After your groups are removed, the run's rule counts 1 pattern.",
        diag_d3_count_units = "After your biological samples are removed, the run's rule counts %s patterns.",
        diag_d3_count_units_one = "After your biological samples are removed, the run's rule counts 1 pattern.",
        diag_d3_count_batch = "After your groups and the batch are removed, the run's rule counts %s patterns.",
        diag_d3_count_batch_one = "After your groups and the batch are removed, the run's rule counts 1 pattern.",
        # VAL-668 (owner, 2026-12-06): shown after D3's count for transcriptomics and DIA with limpa only (the routes of
        # `RUV_DIAGNOSTICS_D3_NULL_RATE`). Draft wording for the owner. KIT-400 (DRAFT, M3b, item 14): no simulated rate.
        diag_d3_count_caution = paste("In simulated data with no hidden pattern, this count found a pattern more often than",
            "expected by chance, so read it as an upper bound."),
        diag_d3_pattern = paste("Pattern %s holds %s %% of the remaining variation (shuffled data: %s %% on average); in %s of",
            "%s shuffles the pattern in this place was at least this large."),
        diag_d3_rule = "A pattern is counted when at most %s of %s shuffles reach it and every pattern before it was counted.",
        diag_d3_noise = sprintf(paste("If the counted patterns joined the statistical model, as the approach that uses all %s as",
            "controls adds them, the noise of a typical %s would change by a factor of %%s (the same number of patterns in",
            "shuffled data: %%s)."), features, feature),
        diag_d3_overlap = "For %s the overlap with the comparison would be %s.",
        diag_d3_approximate = paste("These two numbers are approximate here: the run estimates its factors after your",
            "normalisation."),
        diag_d3_approximate_counts = paste("These two numbers are approximate here: the run estimates its factors on another",
            "scale of the counts."),
        diag_d3_basis = sprintf("%%s %s measured in every sample; random start value (seed) %%s.", features),
        diag_d3_limit = paste("This shows how much variation there is beyond your groups. It does not show its cause, or",
            "whether removing it lowers false discoveries. Patterns taken from the data lower the noise factor even in",
            "shuffled data."),
        diag_not_computable = "Not computable: %s",
        diag_d3_batch_nothing = "Not computable: the batch is the same as the groups, so nothing further is removed.",
        diag_not_computed_size = sprintf(paste("Not computed automatically for a data set of this size (%%s %s measured in every",
            "sample, %%s samples)."), features),
        diag_compute = "Compute",
        diag_compute_pending = "Some of these diagnostics are not computed automatically in this session. Select Compute to compute them.",
        # the numbers are the range of samples and the rate KIT-316 measured (docs/qa/workflow-execution/kit/kit-316), through the formatter
        diag_computing = sprintf(paste("Computing the diagnostics. MultiScholaR will not respond until they are ready, and they",
            "cannot be stopped. Do not select Compute again. For %s to %s samples this takes about %s seconds per %s measured in",
            "every sample, for each assay; with more samples it takes much longer."),
            formatRuvDiagnosticNumber(12, "count"), formatRuvDiagnosticNumber(24, "count"), formatRuvDiagnosticNumber(0.01, "ratio"), feature),
        diag_timed_out = "Not computed: it took longer than %s s.",
        diag_d4 = "The %s accounts for %s, after the groups.",
        diag_d4_item = "%s %% of pattern %s",
        diag_d4_missing = "%s has missing values, so it cannot be compared with your groups.",
        diag_d4_constant = "%s cannot be compared with your groups: it has the same value for every sample in a group.",
        diag_d4_colour = "Colour the samples by",
        diag_d5 = sprintf(paste("%%s of your %%s control %s (%%s %%%%) differ between the groups at p < 0.05; one control does so 5",
            "times in 100 by chance."), features),
        diag_d5_shift = "The largest shift is between %s and %s: the controls are %s log2 lower in %s (median).",
        diag_d5_either = sprintf(paste("Either something unwanted differs between your groups, or some of these %s do change",
            "with your groups; the data cannot tell these apart."), features),
        diag_d5_normalisation = sprintf(paste("A shift of all controls in one direction can also come from the normalisation",
            "when many %s change in the same direction."), features),
        diag_d5_unreached = paste("Controls that the unwanted variation does not reach (for example standards added late)",
            "show nothing here."),
        diag_d5_none_in_data = sprintf("None of the %%s control %s of your list is in the data.", features),
        diag_d5_none_usable = sprintf("None of your %%s control %s was measured in enough samples of every group.", features),
        # D6. %s: the factor's number (or the number of factors), its correlation, the 95 % point of random factors.
        diag_d6 = "Factor %s against your groups: %s (a factor unrelated to your groups: at most %s in 95 of 100).",
        diag_d6_batch = "Factor %s against your batch: %s (a factor unrelated to your batch: at most %s in 95 of 100).",
        diag_d6_joint = "All %s factors together: %s (unrelated factors: at most %s).",
        diag_d7 = sprintf(paste("%%s: with the factors in the statistical model the standard error of a typical %s's fold change,",
            "before the test's variance moderation, changes by a factor of %%s: noise %%s, overlap with this comparison %%s",
            "(each the median of %%s %s; the three need not multiply exactly)."), feature, features),
        # D7 after a run of KIT-314's batch designs: the same sentence for the batch alone, and for the factors with it.
        diag_d7_batch = sprintf(paste("%%s: with the batch in the statistical model the standard error of a typical %s's fold change,",
            "before the test's variance moderation, changes by a factor of %%s: noise %%s, overlap with this comparison %%s",
            "(each the median of %%s %s; the three need not multiply exactly)."), feature, features),
        diag_d7_factors_batch = sprintf(paste("%%s: with the factors and the batch in the statistical model the standard error of a",
            "typical %s's fold change, before the test's variance moderation, changes by a factor of %%s: noise %%s, overlap",
            "with this comparison %%s (each the median of %%s %s; the three need not multiply exactly)."), feature, features),
        # %s: the batch's overlap on all samples (D1's number), exact from the layout.
        diag_d7_layout = "From the layout alone, with every sample measured, the batch gives an overlap of %s.",
        diag_d7_noise_batch = sprintf("A batch that does not affect a %s leaves the noise factor at about 1.00.", feature),
        diag_d7_noise_factors_batch = sprintf("Factors and a batch that do not affect a %s leave the noise factor at about 1.00.",
            feature),
        diag_d7_counts = sprintf(paste("Overlap with your comparison, on the samples where the %s was measured: above 2 for %%s %s,",
            "above 5 for %%s, above 10 for %%s; %%s can no longer be compared."), feature, features),
        diag_d7_moved = "%s fold changes differ by more than %s (log2 scale) between the model with these terms and the model without them.",
        diag_d7_reference = "Random factors of the same number give an overlap of at most %s in 95 of 100.",
        diag_d7_noise = "Unrelated factors leave the noise factor at about 1.00.",
        diag_d7_noise_shuffled = "Patterns taken from the data lower it even in shuffled data (%s here).",
        diag_d7_limit = "A factor below 1 does not show that false discoveries fall.",
        diag_d7_unweighted = "Computed without the measurement precision weights.",
        diag_d7_counts_model = paste("Computed on log-CPM by least squares; the test itself uses a count model, for which this",
            "number was not checked."),
        diag_d7_technical = "Not available yet with technical replicates.",
        diag_d7_not_computable = "Not computable: the terms of this approach add nothing to your groups.",
        # KIT-400 (DRAFT, M3a): the simulation figures are no longer on screen.
        diag_legacy = paste("Not shown for the approach of earlier versions: it tests the corrected values, whose uncertainty",
            "does not include the removal."),
        diag_d8 = paste("Controls not used to estimate the factors: %s of %s (%s %%) differed between the groups before the",
            "removal, %s of %s (%s %%) after; about 5 %% are expected after a removal that leaves no group difference in them."),
        # VAL-666 (owner, 2026-12-06): what the counted runs showed, in place of "the removal can take that difference out as well".
        diag_d8_removal = sprintf("If some of these %s change with your groups, the share after the removal can be higher than before.",
            features),
        diag_d8_size = paste("Not shown: this check is validated only with at least %s controls measured in every sample and",
            "at most %s factors (here: %s controls, %s factors)."),
        diag_d8_refused = "Not computable: %s",
        diag_axis_share = "Share of the variation left after the groups that the batch explains",
        diag_axis_features = sprintf("Number of %s", features),
        diag_axis_expected = "Expected when the batch has no effect (one feature's chance law)",
        diag_axis_p = "p-value of the difference between the groups",
        diag_axis_controls = "Number of controls",
        diag_axis_flat = "Expected when no control differs",
        diag_axis_pattern = "Pattern %s (groups removed)",
        diag_axis_group = "Group",
        diag_axis_factor = "Factor %s",
        diag_axis_factor_value = "Value of the factor in each sample",
        diag_axis_product = "Standard error with the factors relative to without (1 = no change)",
        diag_axis_before = "Before the removal",
        diag_axis_after = "After the removal",
        diag_table_group = "Group",
        # KIT-327 (ledger VAL-770): the figure of the estimated factors against the design. DRAFTS for the owner (VAL-41),
        # listed in the ticket's section 3.6. One template per sentence, only numbers and names filled in; no word or mark
        # changes with a factor's value. The labels of an approach and of a rule for the number of factors are the panel's
        # own (the options' labels above and `result_rule_*`), filled in below.
        factors_design_title = "Estimated factors against your design",
        factors_design_panel_values = "Value of each factor in each sample, by group",
        factors_design_panel_groups = "How strongly each factor follows your groups (0 to 1)",
        factors_design_panel_columns = "How strongly each factor follows each column of your design (0 to 1)",
        factors_design_axis_association = "Association (0 to 1)",
        factors_design_caption = paste("0 means the factor does not differ between the values of the column; 1 means the column",
            "accounts for the factor completely. Dashed line: the value that a factor unrelated to that column stays below 95",
            "times in 100."),
        # the limit's number.
        factors_design_limit = paste("The line is the detection limit checked in simulation for this approach (%s). A largest",
            "value above it is detectable. The limit is for your groups only; none exists for the other columns."),
        factors_design_limit_label = "detection limit %s",
        # the labels of the omic, the approach and the rule for the number of factors, separated by commas.
        factors_design_no_limit = "No detection limit was validated for this setting (%s), so these values are shown without a verdict.",
        factors_design_not_recorded = "This run recorded no check of its factors against your groups, so no limit is drawn.",
        factors_design_not_computed = "The check of the factors against your groups could not be computed for this run, so no limit is drawn.",
        factors_design_reading = paste("0 means the factor does not differ between the values of the column; 1 means the column",
            "accounts for the factor completely. A column with many different values gives a high number by chance. For every",
            "column except your groups, the dashed line and the number under the column name show the value that a factor",
            "unrelated to that column stays below 95 times in 100."),
        factors_design_reference_help = paste("The dashed line is a rough guide, not a detection limit. It was checked in",
            "simulation for the groups only, and estimated factors are not random: for a column that crosses your groups, an",
            "unrelated factor passes the line somewhat more often than 5 times in 100."),
        factors_design_interpretation = paste("A factor that follows your groups can mean two things. Unwanted variation may be",
            "mixed up with your groups, for example when most of one group was prepared on one day: this is a problem of the",
            "design that no method fully fixes. Or the factor may have picked up real differences between your groups: removing",
            "it then costs power or removes true effects. These numbers cannot tell the two apart. What helps: enter the batch,",
            "plate or preparation day in the design, so the factor can be compared with it, or supply control features known not",
            "to change. A factor that follows another column (a batch, a replicate number, a run order) varies together with that",
            "column. The replicate number only means something here if the same number marks samples prepared together in every",
            "group."),
        factors_design_reference = "unrelated factor: up to %s",
        factors_design_as_numbers = "(as numbers)",
        factors_design_footnote = "\u2020 Every value of this column belongs to one group, so its number includes the difference between the groups.",
        # the column's name, then the reason.
        factors_design_not_shown = "Not shown: %s (%s).",
        factors_design_reason_one_value = "one value only",
        factors_design_reason_too_many_values = "too many different values for the number of samples",
        factors_design_reason_missing_values = "missing for some samples",
        # the number of further columns.
        factors_design_more_columns = "%s further columns are not drawn; their numbers are in the analysis record.",
        factors_design_no_factor = "No factor was estimated in this run, so there is nothing to show.",
        factors_design_not_kept = "This approach does not keep its factors, so this figure is not drawn.",
        factors_design_one_group = "The design has one group only, so this figure is not drawn.",
        factors_design_omic_proteomics = "proteomics",
        factors_design_omic_dia_limpa = "DIA with limpa",
        factors_design_omic_transcriptomics = "transcriptomics",
        factors_design_omic_lipidomics = "lipidomics",
        factors_design_omic_metabolomics = "metabolomics",
        # KIT-331 (VAL-810): the residual degrees of freedom of the differential model. DRAFTS for the owner (VAL-41); one
        # template per sentence, only numbers and names are filled in (`daResidualDfLines`). T-2 (approved 2026-12-29): one
        # sentence for all omics: the df, the samples, the terms that are not 0; the second sentence where a test is run.
        da_df_itemised = "Residual degrees of freedom: %s (%s samples minus %s).",
        da_df_advice = "Higher is better; with very few, only large changes can be found.",
        # 1 to 3 left: the df, degree(s), is/are, the feature, the df, the 95 % range (low, high), the features.
        da_df_low = paste("Only %s residual %s of freedom %s left. The variance of each %s is then poorly known: with %s",
            "the true variance can lie anywhere from %s to %s times the estimate (95 %% range), so the test has little",
            "power to detect differences and leans on the spread shared across all %s. Fewer model terms (unwanted-variation",
            "factors, batch or covariates) or more samples leave more."),
        # none left: the fitted values, the samples.
        da_df_none = paste("The model fits %s values to %s samples, so nothing is left to estimate the spread of the data.",
            "The fold changes are reported and no test is run for this model. Use fewer model terms (unwanted-variation",
            "factors, batch or covariates) or a smaller formula."),
        # Design tab and RUV tab: the count before the run says what it counts.
        da_df_planned_lead = "Before any unwanted-variation factors are added: ",
        da_df_planned_lead_run = "With the factors of this run and the groups as the model (the differential tab gives the final count): ",
        # Warning 2 (VAL-813): factor, its association with batch, the reference, k, the rate in 100 (closed form).
        da_df_batch_followed = paste("Batch is in the model, and unwanted-variation factor %s follows it closely: its association",
            "with batch is %s. Chance alone would rarely give a value above %s for any of the %s factors (at most %s in 100).",
            "The batch term and this factor then describe much of the same variation, and the model spends residual degrees of",
            "freedom on both."),
        # none left between the biological units (technical replicates): the samples, the units.
        da_df_none_units = paste("The %s samples are technical replicates of only %s biological units, so nothing is left",
            "between the units to estimate the spread of the data. The fold changes are reported and no test is run for this",
            "model; the replicates are not treated as independent samples. Use fewer model terms (unwanted-variation factors,",
            "batch or covariates) or a smaller formula."),
        # every group is one biological unit measured several times (no test, replicates never independent).
        da_df_none_replication = paste("Every group is one biological sample measured several times, so there is no biological",
            "replicate to test against. The fold changes are reported and no test is run for this model; the replicates are not",
            "treated as independent samples. Each group needs at least two biological units."),
        # no residual df between the units, but the model was tested as before (no unwanted-variation factors in it).
        da_df_units_tested = paste("The %s samples are technical replicates of only %s biological units, so nothing is left",
            "between the units to estimate the spread of the data. This model was tested as before, with the replicates as",
            "a block, so its p-values should be read with caution."),
        da_df_units = paste("With technical replicates the test is carried by %s biological units, so the residual degrees",
            "of freedom counted between them are %s."),
        da_df_not_computable = "The residual degrees of freedom could not be counted for this model (%s).",
        vapply(stats::setNames(nm = paste0("factors_design_approach_", names(approaches))),
            \(key) approaches[[sub("factors_design_approach_", "", key, fixed = TRUE)]]$label, character(1)))
}

#' The new design's fields in words, for the saved study parameters, the report's methods paragraph and the record's
#' workbook (KIT-129 sixth pass items 4 and 6; drafts, the user sets the final wording; listed in
#' docs/qa/workflow-execution/kit/kit-129/panel-ui/wording-review.md). No value holds "=", which the reports' parser of
#' `study_parameters.txt` reads as a separator.
#' @return A named character vector.
#' @noRd
omicGuiRuvRecordTexts <- function() {
    c(section = "Unwanted variation (RUV)",
        approach = "Approach",
        design_groups_all_features = "all features as controls, the experimental groups as replicates",
        design_technical_replicates = "all features as controls, the declared technical replicates as replicates",
        design_supplied_controls = "a supplied list of control features, the experimental groups as replicates",
        design_first_pass_nulls = "controls chosen from the data: the features that changed least in a first test of the groups",
        design_first_pass_nulls_earlier = "controls chosen from the data: the features outside the 25% most significant of a first test",
        design_batch_in_model = "no removal of unwanted variation; the batch entered in the design is in the differential model",
        design_groups_all_features_batch = paste("all features as controls, the experimental groups as replicates; the batch",
            "entered in the design is also in the differential model"),
        design_none = "no correction for unwanted variation",
        replicates = "Replicates",
        # %s: the design's column
        replicates_group = "the experimental groups (column %s)",
        replicates_technical_replicates = "the declared technical replicates (column %s)",
        k_rule = "Rule for the number of factors (k)",
        rule_num_sv_be = "estimated number (sva num.sv, method be)",
        rule_sweep_bounded = "separation rule (canonical correlations of the controls against all features)",
        rule_user = "chosen by the analyst",
        k_typed = "Number of factors typed",
        k = "Number of factors applied",
        k_estimate = "Estimated number of factors",
        # %s: the estimated number, its random seed and its permutations
        k_estimate_value = "%s (random seed %s, %s permutations)",
        k_estimate_value_uncounted = "%s (random seed %s, number of permutations not recorded)",
        controls = "Controls used (measured in every sample)",
        list = "Supplied control list",
        # %s: identifiers listed, found in the data, the list's sha256
        list_value = "%s identifiers, %s found in the data (sha256 %s)",
        # KIT-312 (a draft for the owner's wording): the listed controls the quality filters kept although they failed a rule.
        list_kept = "Supplied controls kept through the quality filters",
        first_pass = "First test for the controls",
        first_pass_share = "Share of the features kept as controls",
        # %s: the share in percent, the features, the fewest controls
        first_pass_share_value = "at most %s%% of the %s kept as controls (fewest kept: %s)",
        design_correlation = "Canonical correlation of the estimated factors with the groups",
        first_limma_f_test_groups = "limma F test of the groups",
        first_dpcde_f_test_groups = "limpa dpcDE F test of the groups",
        first_limma_smallest_pairwise_p = "limma, the smallest p-value over the pairwise comparisons of the groups",
        first_edger_qlf_f_test_groups = "edgeR quasi-likelihood F test of the groups",
        se = "Standard errors of the comparisons",
        se_exact_per_comparison = "exact for each comparison (the comparison refitted as a model coefficient, limma contrastAsCoef)",
        se_contrasts_fit = "limma contrasts.fit (exact when the model holds only the group means; with other terms in the model, such as a batch or a covariate, it is approximate for a feature with missing values or observation weights)",
        se_edger_contrast = "edgeR, each comparison tested as a contrast of one fit",
        # KIT-407 (DRAFT): the differential test the transcriptomics analysis ran, when it was not the default
        se_da_limma_voom = "limma, each comparison tested as a contrast of one voom fit",
        se_da_wilcoxon = "not applicable (the rank test has no model standard errors)",
        test = "Test",
        test_limma_treat_trend_robust = "limma treat with the eBayes trend and robust settings",
        test_limpa_dpcde = "limpa dpcDE with limma eBayes",
        test_limma_da_settings = "limma with the differential analysis tab's eBayes settings",
        test_edger_qlf = "edgeR quasi-likelihood F test",
        test_da_limma_voom = "limma-voom moderated t test",
        test_da_wilcoxon = "Wilcoxon rank-sum test",
        association = "Association of the factors with the groups",
        # %s: the largest association, then the outcome's words
        association_value = "largest %s; %s",
        outcome_detectable = "detectable (above the detection limit of %s for this approach)",
        outcome_not_detectable = "not detectable (detection limit %s)",
        outcome_no_limit = "no detection limit established for this approach with this rule for the number of factors",
        not_applied = "Not applied",
        # %s: the assay's name
        assay = "assay %s",
        methods = "Methods text",
        # %s: the method, the replicate sets, the controls, k, the k rule, the standard errors, the test
        methods_applied = paste("Unwanted variation was estimated with %s, using %s as replicate sets and %s as negative",
            "controls. %s factor(s) were used (%s) and included as covariates in the differential model fitted to the",
            "uncorrected values; the corrected matrix was used for figures and export only. Standard errors: %s. Test: %s."),
        # RUVg uses no replicate sets. %s: the method, the controls, k, the k rule, the standard errors, the test
        methods_applied_ruvg = paste("Unwanted variation was estimated with %s, using %s as negative controls. %s factor(s)",
            "were used (%s) and included as covariates in the differential model fitted to the uncorrected values; the",
            "corrected matrix was used for figures and export only. Standard errors: %s. Test: %s."),
        methods_none = "No correction for unwanted variation was applied.",
        methods_batch_only = "No removal of unwanted variation was asked for, so no unwanted factors were estimated.",
        # Printed after the methods sentence of a design with the batch; `reportRuvDesignWithoutDa` leaves it out.
        methods_batch_term = "The batch entered in the design is a term of the differential model.",
        # %s: the method, the reason
        methods_not_applied = "%s could not be applied (%s); no correction was made.",
        # %s: the largest association, the detection limit
        # KIT-312 (a draft for the owner's wording). %s: the number of supplied controls
        methods_kept = "%s supplied controls were kept through the quality filters, which would otherwise have removed them.",
        methods_association = paste("At least one estimated factor was associated with the experimental groups (largest",
            "association %s, above the detection limit of %s for this approach)."),
        method_ruviii = "RUV-III (Molania et al., 2019)",
        method_ruvs = "RUVs (Risso et al., 2014)",
        method_ruvg = "RUVg (Risso et al., 2014)",
        sets_group = "the experimental groups",
        sets_technical_replicates = "the declared technical replicates",
        # %s: the features in words (proteins, genes, lipids, metabolites)
        controls_all = "all %s",
        # %s: the number of listed controls found, the features
        controls_supplied = "a supplied list of %s %s",
        controls_first_pass = "the %s that changed least in a first test of the groups",
        controls_first_pass_earlier = "the %s outside the 25%% most significant of a first test")
}

#' The scenarios of KIT-124's simulations in words, for `fdp_where`: the condition only (the column heading says
#' it is the worst scenario tested; a figure measured in one scenario carries `single_scenario`).
#' @return A named character vector by scenario.
#' @noRd
omicGuiRuvCells <- function() {
    c(c1 = "12 samples per group", c2 = "10% of features truly different", c3 = "no unwanted variation present",
        c5 = "unwanted variation tied to the groups (correlation 0.3)",
        c6 = "4 samples per group, each measured twice (technical duplicates)", c7 = "three groups",
        # KIT-441: the cells of the batch options' figures (KIT-314 counted tables, `scored-means.tsv`).
        bu = "unwanted variation tied to the groups (correlation 0.3), with the true batch entered",
        bc = "a batch strongly unbalanced over the groups (5 to 1 in each pair), with the true batch entered",
        bm = "six batches of two samples, each with one sample of each group",
        bp50 = "half of the batch labels wrong")
}

#' G3-08 (S-10): the note of an approach that is not advised, naming the approach to use instead.
#' @param against What it is not advised for. @param features The omic's features in words.
#' @return One string.
#' @noRd
omicGuiRuvNotAdvised <- function(against, features) {
    sprintf("Not advised for %s. If you need RUV, use 'Estimate from all %s, within your groups'.", against, features)
}

#' KIT-400 (DRAFT wording for the owner, M3b and M3c): the "When to use it" note of each approach that can be chosen, with
#' no simulated figure. Where an omic words a note differently its table overrides the entry (lipidomics and metabolomics
#' for the first two, DIA with limpa and the lipid/metab tables for the controls chosen from the data and the no-RUV row).
#' @param features The omic's features in words.
#' @return A named list of notes by design id.
#' @noRd
omicGuiRuvWhenToUse <- function(features) {
    list(
        none = paste("Use this one if your samples were prepared and measured together and you do not expect differences",
            "between batches, run days or handling."),
        groups_all_features = paste("If you expect unwanted variation (for example several batches, run days or operators) and",
            "have no technical replicates, use this one. It needs no control list. It assumes that samples of the same group",
            "should look alike. It is less reliable with only 3 samples per group."),
        technical_replicates = paste("Use this one if you have enough technical replicates to bridge your batches: the same",
            "sample prepared or measured more than once, with at least one repeated sample in every batch."),
        supplied_controls = sprintf(paste("Use this one if you have a list of %s that you know do not change between your",
            "groups, for example spike-ins or housekeeping %s. It is only as good as the list."), features, features),
        first_pass_nulls = sprintf(paste("Use this one only if your groups were spread evenly over the batches and you expect",
            "few %s to change."), features))
}

#' The assumption of the design first_pass_nulls in plain words (KIT-313 3.5; DRAFT wording, the owner's, VAL-41): what the
#' controls are, what goes wrong when many features change, and what the check does. The stopping sentence is part of the
#' text only once the limits of the joint check hold a stratum whose refusal is accepted (`ruvDesignCorrelationLimits`).
#' @param features The omic's features in words.
#' @return One string.
#' @noRd
omicGuiRuvFirstPassAssumption <- function(features) {
    shares <- unique(ruvFirstPassDefaults()$share)
    kept <- if (length(shares) == 1L) sprintf("at most %s%% of the %s", format(100 * shares), features) else
        sprintf("a share of the %s set for each omic", features)
    paste0(sprintf(paste("Assumes that most %s do not change between your groups. The controls are the %s that changed least in a",
        "first test of the groups (%s). If many %s do change, the factors can absorb the differences between your groups. The app",
        "checks whether the estimated factors almost coincide with your groups"), features, features, kept, features),
        if (any(ruvDesignCorrelationLimits()$refuse_acceptance_outcome %in% "accepted")) {
            paste0(", and may stop when they do for designs it has been checked on; for other designs it may show a warning. ",
                "A stop does not mean RUV would harm your data; every other option stays available.")
        } else ", and may show a warning when they do.")
}

#' Classic proteomics (DIA with IQ, LFQ, TMT): ticket section 1a, simulator S1.
#' @return The table.
#' @noRd
omicGuiRuvTableClassic <- function() {
    cell <- omicGuiRuvCells()
    when <- omicGuiRuvWhenToUse("proteins")
    omicGuiRuvTable("proteins", c(replicates = "RUV-III", controls = "RUV-III"), list(
        groups_all_features = list(status = "measured", fdp = 0.067, fdp_where = cell[["c1"]], power = 0.92,
            note = when$groups_all_features, # KIT-400 (DRAFT)
            source = paste("KIT-129 1a; KIT-124 S1 arm 32 (scored/exact-gha; the shipped arm 34 identical, confirmation round",
                "Part 1): worst cell C1 0.067 (more than 10% in 0.117, limit 0.057), C0 0.055, power C0 0.92")),
        technical_replicates = list(status = "measured", fdp = 0.055, fdp_where = cell[["c6"]], power = 0.90,
            single_scenario = TRUE, needs = "technical_replicates",
            note = when$technical_replicates, # KIT-400 (DRAFT)
            source = "KIT-129 1a; KIT-124 S1 arm 38 (scored/confirm-gha; identical to arm 33): C6 0.055, power C6 0.90"),
        supplied_controls = list(status = "measured", fdp = 0.054, fdp_where = cell[["c5"]], power = 0.91,
            note = when$supplied_controls, # KIT-400 (DRAFT)
            k_rule_figures = list(sweep_bounded = list(fdp = 0.060, fdp_where = cell[["c6"]], power = 0.91,
                source = "KIT-124 S1 arm 41 (scored/confirm-gha): worst cell C6 0.060, power C0 0.91")),
            source = "KIT-129 1a; KIT-124 S1 arm 35 (scored/confirm-gha): worst cell C5 0.054, power C0 0.91; arm 36: C1 0.121"),
        first_pass_nulls = list(status = "measured", fdp = 0.079, fdp_where = cell[["c5"]], power = 0.92,
            note = when$first_pass_nulls, # KIT-400 (DRAFT)
            k_rule_figures = list(sweep_bounded = list(fdp = 0.079, fdp_where = cell[["c5"]], power = 0.91,
                source = "KIT-124 S1 arm 40 (scored/confirm-gha): worst cell C5 0.079, at most 0.056 elsewhere, power C0 0.91")),
            source = "KIT-129 1a; KIT-124 S1 arm 39 (scored/confirm-gha): worst cell C5 0.079, at most 0.053 elsewhere, power C0 0.92"),
        # KIT-201 (VAL-131, D2): the legacy test now gives TREAT the trend and robust settings; its figures are arm 28's.
        legacy = list(status = "measured", fdp = 0.389, fdp_where = cell[["c5"]], power = 0.92,
            test_form = "corrected_then_tested",
            # KIT-304 (VAL-491, VAL-496, VAL-511, VAL-518): the owner's wording (the auditor's replacement, accepted); figures from KIT-303
            # stage 3 (docs/qa/workflow-execution/kit/kit-303/stage3/cells303.tsv, arms Ta1 and Tb; the figures are in
            # kit-304/commit2-figures.md).
            tooltip = paste("Approach of earlier versions: the unwanted variation is estimated and taken out of your values,",
                "and the groups are then compared on the cleaned values. The test now allows for the factors that were removed",
                "(designs with technical replicates are not adjusted; a model with terms other than the groups, such as batch,",
                "is refused). In simulations where the number of factors was known and all proteins served as controls, with 2",
                "factors removed and 12, 8 or 6 samples in two groups: without missing values, 5.0 to 5.1 in 100 proteins that",
                "truly did not differ had a p-value below 0.05 (5 are expected), the same as the recommended approach; with 10 to",
                "25% of the values missing (at random, or more often the low ones), 5.8 to 7.1 in 100 of the proteins it reported",
                "were not truly different (5 are expected), and the recommended approach did better with 8 or more samples (5.0 to",
                "5.8 in 100) but not with 6 (6.3 to 8.6 in 100). Proteins left with no degrees of freedom after the removal are",
                "listed as not tested. The figures beside this option come from earlier simulations of the whole approach,",
                "including its own choice of controls and number of factors, before this adjustment. With many missing values the",
                "recommended approach also reported slightly more false discoveries than the target in simulation (6.2 in 100",
                "against 5); for lipids and metabolites measured in only a few samples its estimates could be far off, which has",
                "not been checked for proteins. Use it to reproduce an analysis made with an earlier version, or to compare.",
                "Simulated data only."),
            note = paste("For comparison with the approach of earlier versions; analyses saved with earlier versions",
                "replay unchanged. False discoveries ranged from 3% to 39% across the scenarios tested, against a target",
                "of 5%; 10.1% in the reference scenario. These figures were measured before this version adjusted the test",
                "for the removed factors; the adjustment lowers them by an amount not measured for this approach as a whole."),
            source = "KIT-129 1a; KIT-124 S1 arm 28 (scored/exact-gha): worst cell C5 0.389, C0 0.101, power C0 0.92"),
        none = list(status = "measured", fdp = 0.052, fdp_where = cell[["c3"]], power = 0.49,
            note = when$none, # KIT-400 (DRAFT)
            source = "KIT-129 1a; KIT-124 S1 arm 37 (scored/confirm-gha; identical to arm 27): worst cell C3 0.052, power C0 0.49")),
        batch_rows = omicGuiRuvBatchRows("s1", extra_source = paste("real multi-plex TMT (KIT-295 run 3, table-twin.tsv): no batch term 1",
            "call, 1 true; batch in the model 38 calls, 37 true, 1 false")))
}

#' KIT-441 (VAL-1003): the table of a TMT workflow, the classic table that opens on the batch in the model where the design
#' declares a batch (the plex; `omicNormRuvMarkTable()` applies `selected_with_batch` only when that option is open) and that
#' says so under the options. DRAFT wording for the owner.
#' @return The table.
#' @noRd
omicGuiRuvTableTmt <- function() {
    table <- omicGuiRuvTableClassic()
    table$selected_with_batch <- "batch_in_model"
    table$texts[["default_batch_in_model"]] <- paste("Your design gives more than one batch (for TMT, normally the plex), so a new run",
        "includes it in the statistical model by default (as usual for multi-plex TMT). You can choose another option.")
    table
}

#' DIA with limpa: ticket section 1b, simulator S2 (run on the `fastlimpadpc` engine).
#' @return The table.
#' @noRd
omicGuiRuvTableDiaLimpa <- function() {
    cell <- omicGuiRuvCells()
    when <- omicGuiRuvWhenToUse("proteins")
    table <- omicGuiRuvTable("proteins", c(replicates = "RUV-III", controls = "RUV-III"), list(
        groups_all_features = list(status = "measured", fdp = 0.056, fdp_where = cell[["c6"]], power = 0.91,
            # The user's answer U2: on a design with technical replicates the groups are selectable in classic
            # proteomics only.
            needs = "no_technical_replicates",
            note = when$groups_all_features, # KIT-400 (DRAFT; M42 and VAL-511 item 20 sentences leave the screen with M3b)
            source = paste("KIT-129 1b; KIT-124 S2 arm 32 (scored/exact-gha; the shipped arm 34 identical, confirmation round",
                "Part 1): worst cell C6 0.056, C5 0.053, power C0 0.91")),
        technical_replicates = list(status = "measured", fdp = 0.056, fdp_where = cell[["c6"]], power = 0.77,
            single_scenario = TRUE, needs = "technical_replicates",
            note = when$technical_replicates, # KIT-400 (DRAFT)
            source = "KIT-129 1b; KIT-124 S2 arm 32 in C6 (scored/exact-gha; the shipped arm 34 identical): C6 0.056, power C6 0.77"),
        supplied_controls = list(status = "measured", fdp = 0.056, fdp_where = cell[["c6"]], power = 0.91,
            note = when$supplied_controls, # KIT-400 (DRAFT)
            k_rule_figures = list(sweep_bounded = list(fdp = 0.057, fdp_where = cell[["c5"]], power = 0.90,
                source = "KIT-124 S2 arm 41 (scored/confirm-gha): worst cell C5 0.057, power C0 0.90")),
            source = "KIT-129 1b; KIT-124 S2 arm 35 (scored/confirm-gha): worst cell C6 0.056, power C0 0.91; arm 36: C1 0.090"),
        first_pass_nulls = list(status = "measured", fdp = 0.147, fdp_where = cell[["c5"]], power = 0.92,
            note = omicGuiRuvNotAdvised("DIA with limpa", "proteins"), # KIT-400 (DRAFT, D5)
            k_rule_figures = list(sweep_bounded = list(fdp = 0.151, fdp_where = cell[["c5"]], power = 0.92,
                source = "KIT-124 S2 arm 40 (scored/confirm-gha): worst cell C5 0.151, C0 0.095, power C0 0.92")),
            source = "KIT-129 1b; KIT-124 S2 arm 39 (scored/confirm-gha): worst cell C5 0.147, C1 0.072, C0 0.092, power C0 0.92"),
        legacy = list(status = "measured", fdp = 0.435, fdp_where = cell[["c5"]], power = 0.90,
            label = "Approach of earlier versions, factors in the test", test_form = "factors_in_model",
            # KIT-304 (VAL-491): DRAFT, the owner's wording. The factors are in the test here; the controls and the number
            # of factors come from the earlier search (KIT-124 S2 arm 4).
            tooltip = paste("Approach of earlier versions with the factors in the test: the factors are included in the",
                "test as covariates, but the control proteins and the number of factors come from the earlier search.",
                "In simulation, 29 in 100 of the proteins it reported were not truly different in the reference",
                "scenario, and 44 in 100 in the worst scenario tested (5 are expected). Use it to reproduce an analysis",
                "made with an earlier version, or to compare. Simulated data only."),
            note = paste("For reproducing analyses made with earlier versions. It chooses its controls as the limpa",
                "workflow script does. False discoveries ranged from 5% to 44% across the scenarios tested; 29.0%",
                "in the reference scenario."),
            source = "KIT-129 1b; KIT-124 S2 arm 4 (scored/confirm-gha): worst cell C5 0.435, C0 0.290, power C0 0.90"),
        legacy_correction = list(status = "measured", fdp = 0.466, fdp_where = cell[["c5"]], power = 0.91,
            # KIT-304 (VAL-491, VAL-496, VAL-511, VAL-518): the owner's wording; figures from KIT-303 stage 3: Ta1 and the ceiling (A2)
            # of limpa-PL303.tsv for C0, C1, C2, C7, S1, S4 and of the "Limpa correction mode" table of stage3/DECISION-TABLE.md for
            # C4 (limpa-PL303.tsv leaves C4 out): null05 0.054 to 0.091, ceiling 0.048 to 0.049.
            tooltip = paste("Approach of earlier versions, correction mode: the unwanted variation is estimated and taken out",
                "of your values, and the groups are then compared on the cleaned values. The test now allows for the",
                "degrees of freedom the removal used up, which reduces the excess of false positives but does not remove it.",
                "In simulations where the number of factors and the control proteins were known and no unwanted factor was tied",
                "to the groups, 5.4 to 9.1 in 100 proteins that truly did not differ had a p-value below 0.05 (5 are expected;",
                "4.8 to 4.9 with the true unwanted factor in the test), the most with 3 samples per group or three unwanted",
                "factors (8.8 and 9.1). The figures beside this option come from earlier simulations of the whole approach,",
                "before this adjustment. With many missing values the",
                "recommended approach also reported slightly more false discoveries than the target in simulation; for",
                "lipids and metabolites measured in only a few samples its estimates could be far off, which has not been",
                "checked for proteins. Use it to reproduce an analysis made with an earlier version. Simulated data only."),
            note = paste("For reproducing analyses made with earlier versions. False discoveries ranged from 8% to",
                "47% across the scenarios tested. These figures were measured before this version adjusted the test for the",
                "removed factors; the adjustment lowers them by an amount not measured for this approach as a whole."),
            source = "KIT-129 1b; KIT-124 S2 arm 3 (scored/confirm-gha): worst cell C5 0.466, power C0 0.91"),
        none = list(status = "measured", fdp = 0.191, fdp_where = cell[["c5"]], power = 0.56,
            # KIT-400 (DRAFT, M3c): DIA with limpa starts on the first option instead.
            note = paste("Use this one only if you are confident there is no batch or run-order effect. For DIA with limpa",
                "the default removes unwanted variation instead."),
            source = "KIT-129 1b; KIT-124 S2 arm 1 (the shipped arm 37 identical, confirmation round Part 1): worst cell C5 0.191, C0 0.065, power C0 0.56")),
        selected = "groups_all_features", selected_with_technical_replicates = "technical_replicates",
        batch_rows = omicGuiRuvBatchRows("s2", not_advised = list(
            batch_in_model = omicGuiRuvNotAdvised("DIA with limpa", "proteins")))) # KIT-441 (DRAFT; owner Q1)
    # VAL-832 (owner, 2026-12-09), DRAFT wording for the owner (VAL-41): DIA with limpa keeps RUV with the groups' design by default.
    table$texts[["default_none"]] <- paste("In DIA with limpa, RUV with your groups' design and all proteins as controls is applied by",
        "default: in simulation, analysis without RUV did not keep false discoveries at the 5% target when unwanted variation was present.")
    table$texts[["apply_hint"]] <- "Your choice is applied when you press 'Compute RUV-III Covariates' at the top of the Normalisation page."
    table$texts[["default_technical_replicates"]] <- paste("In DIA with limpa, RUV with your technical replicates as controls is applied",
        "by default: in simulation, analysis without RUV did not keep false discoveries at the 5% target when unwanted variation",
        "was present.")
    table
}

#' Transcriptomics: ticket section 1c, simulator S3. Technical replicates are summed into samples at the design
#' step, so that design is shown disabled with the reason (the user's answer U3).
#' @return The table.
#' @noRd
omicGuiRuvTableTrx <- function() {
    cell <- omicGuiRuvCells()
    when <- omicGuiRuvWhenToUse("genes")
    omicGuiRuvTable("genes", c(replicates = "RUVSeq's RUVs", controls = "RUVSeq's RUVg", first_pass = "RUVSeq's RUVs"), list(
        groups_all_features = list(status = "measured", fdp = 0.055, fdp_where = cell[["c2"]], power = 0.77,
            note = when$groups_all_features, # KIT-400 (DRAFT; the VAL-511 item 21 sentence leaves the screen with M3b)
            source = paste("KIT-129 1c; KIT-124 S3 arm 31 (scored/exact-gha; the shipped arm 34 identical, confirmation round",
                "Part 1): worst cell C2 0.055, power C0 0.77; arm 34 stress S3 0.052 (scored/confirm-gha)")),
        technical_replicates = list(status = "unavailable",
            # KIT-401 (DRAFT): the reason only; the screen adds "Not available:". The note is KIT-400's.
            unavailable = paste("in this version the technical replicates of a biological sample are added together into",
                "one sample before the analysis, so none are left for RUV to compare. See the Design tab for the",
                "two kinds of technical replicate."),
            note = "Not offered in transcriptomics.",
            source = "KIT-129 1c, answer U3; KIT-128 (the sum at the design step)"),
        supplied_controls = list(status = "measured", fdp = 0.056, fdp_where = cell[["c2"]], power = 0.76,
            note = when$supplied_controls, # KIT-400 (DRAFT)
            k_rule_figures = list(sweep_bounded = list(fdp = 0.053, fdp_where = cell[["c2"]], power = 0.61,
                source = "KIT-124 S3 arm 41 (scored/confirm-gha; identical to arm 22): worst cell C2 0.053, power C0 0.61")),
            source = "KIT-129 1c; KIT-124 S3 arm 35 (scored/confirm-gha): worst cell C2 0.056, power C0 0.76; arm 36: C1 0.076"),
        first_pass_nulls = list(status = "measured", fdp = 0.083, fdp_where = cell[["c5"]], power = 0.77,
            note = when$first_pass_nulls, # KIT-400 (DRAFT)
            # KIT-313 3.6: arm 31 of the validation run (the first-pass rule at share 0.75), set run 47519364701; the cells are
            # those the earlier row cited (worst cell C5, power C0), docs/qa/workflow-execution/kit/kit-313/predictions.md AR2
            source = paste("KIT-313 5.2 setting run 47519364701, limits-shipped/k313-arm-measures.tsv arm 31 (share 0.75,",
                "estimated number of factors): worst cell C5 0.083, C0 0.048, power C0 0.77")),
        legacy = list(status = "measured", fdp = 0.299, fdp_where = cell[["c5"]], power = 0.73,
            test_form = "factors_in_model",
            # KIT-304 (VAL-495): DRAFT, the owner's wording. The factors are in the test; no value is subtracted.
            tooltip = paste("Approach of earlier versions: the factors are included in the test, but the control genes (the",
                "least significant genes of a first test) and the number of factors come from the earlier search. In",
                "simulation, 30 in 100 of the genes reported were not truly different when the unwanted variation was tied",
                "to the groups at a correlation of 0.3, and 72 in 100 at 0.6 (5 are expected); at most 5.4 in 100 in the",
                "other scenarios tested. Use it to reproduce an analysis made with an earlier version."),
            note = paste("For reproducing analyses made with earlier versions. It fails when the unwanted variation",
                "is tied to the groups: 30% false discoveries at a correlation of 0.3, 72% at 0.6. At most 5.4% in",
                "the other scenarios tested."),
            source = paste("KIT-129 1c; KIT-124 S3 arm 3 (scored/confirm-gha): worst cell C5 0.299, stress S3 0.724, at most",
                "0.054 elsewhere, power C0 0.73")),
        none = list(status = "measured", fdp = 0.044, fdp_where = cell[["c3"]], power = 0.005,
            note = when$none, # KIT-400 (DRAFT)
            source = "KIT-129 1c; KIT-124 S3 arm 1 (the shipped arm 37 identical, confirmation round Part 1): worst cell C3 0.044, power C0 0.005")),
        selected_with_technical_replicates = NULL, batch_rows = omicGuiRuvBatchRows("s3"))
}

#' Lipidomics and metabolomics: ticket section 1d, simulator S4 (one table for both, scored over two assays).
#' Every figure is the shipped method's, from KIT-124's confirmation round (scored/confirm-gha; KIT-129 final figures,
#' 2026-11-20).
#' @param features `lipids` or `metabolites`.
#' @return The table.
#' @noRd
omicGuiRuvTableFeature <- function(features) {
    cell <- omicGuiRuvCells()
    when <- omicGuiRuvWhenToUse(features)
    table <- omicGuiRuvTable(features, c(replicates = "RUV-III", controls = "RUV-III"), list(
        groups_all_features = list(status = "measured", fdp = 0.085, fdp_where = cell[["c5"]], power = 0.47,
            needs = "no_technical_replicates",
            # KIT-400 (DRAFT, M3c): one more sentence for lipids and metabolites.
            note = paste(when$groups_all_features, sprintf(paste("If most of one group was run in one batch, be cautious: the",
                "correction is less reliable for %s then."), features)),
            source = paste("KIT-129 1d; KIT-124 S4 arm 34 (scored/confirm-gha): worst cell C5 0.085, C0 0.072, stress S3 0.148,",
                "S1 0.111, S8 0.180, power C0 0.47")),
        technical_replicates = list(status = "measured", fdp = 0.063, fdp_where = cell[["c6"]], power = 0.34,
            single_scenario = TRUE, needs = "technical_replicates",
            note = when$technical_replicates, # KIT-400 (DRAFT)
            source = paste("KIT-129 1d; KIT-124 S4 arm 38 (scored/confirm-gha; the cell is reported, not core): C6 0.063,",
                "power C6 0.34")),
        supplied_controls = list(status = "measured", fdp = 0.079, fdp_where = cell[["c5"]], power = 0.40,
            label = sprintf("Your own list of control %s, for example internal standards that were not used for normalisation",
                features),
            note = paste("Use this one if you have internal standards that were not used for normalisation and do not differ",
                "between your groups. It is only as good as the list."), # KIT-400 (DRAFT, M3c)
            k_rule_figures = list(sweep_bounded = list(fdp = 0.095, fdp_where = cell[["c5"]], power = 0.26,
                source = paste("KIT-124 S4 arm 41 (scored/confirm-gha; 2,327 of 9,000 rows refused by M32 and scored",
                    "without RUV): worst cell C5 0.095, C0 0.081, power C0 0.26"))),
            source = "KIT-129 1d; KIT-124 S4 arm 35 (standards; scored/confirm-gha): worst cell C5 0.079, power C0 0.40; arm 36: C2 0.399"),
        first_pass_nulls = list(status = "measured", fdp = 0.203, fdp_where = cell[["c5"]], power = 0.48,
            note = omicGuiRuvNotAdvised(features, features), # KIT-400 (DRAFT, D5)
            k_rule_figures = list(sweep_bounded = list(fdp = 0.261, fdp_where = cell[["c5"]], power = 0.53,
                source = "KIT-124 S4 arm 40 (scored/confirm-gha): worst cell C5 0.261, C0 0.108, power C0 0.53")),
            source = paste("KIT-129 1d; KIT-124 S4 arm 39 (scored/confirm-gha; C4 void): worst cell C5 0.203,",
                "C7 0.084 (rules 2, 3 fail), C0 0.063, C1 0.052, C2 0.073, C3 0.058, power C0 0.48")),
        legacy = list(status = "measured", fdp = 0.557, fdp_where = cell[["c2"]], power = 0.42,
            test_form = "corrected_then_tested",
            note = paste("Measured in earlier versions, when this design took its control features from the top of",
                "the table instead of choosing them by comparing the groups; in the simulations the rows were in random",
                "order, so the controls were a random set of features, some with real differences. More than 90% of",
                "those simulated data sets had more than 10% false discoveries (47.0% in the reference scenario). These",
                "figures do not describe the current selection, which has not yet been measured."),
            source = paste("KIT-129 1d; KIT-124 S4 arm 3 (scored/confirm-gha): worst cell C2 0.557, C0 0.470, power C0",
                "0.42; controls positional (random rows) before KIT-190")),
        # KIT-315 (VAL-561): in lipidomics and metabolomics this row is the single Skip entry; the run maps it to today's
        # legacy Skip request. KIT-334 (VAL-821): it is pre-selected again in every omic (VAL-643 (3) had moved the selection to `groups_all_features`); its label is "Skip RUV" (draft wording for the owner, VAL-41); the figures are those
        # measured for no RUV.
        none = list(status = "measured", fdp = 0.059, fdp_where = cell[["c7"]], power = 0.003,
            label = "Skip RUV",
            note = when$none, # KIT-400 (DRAFT)
            source = "KIT-129 1d; KIT-124 S4 arm 37 (scored/confirm-gha; identical to arm 1): worst cell C7 0.059, power C0 0.003")),
        # KIT-441 (DRAFT; owner Q1): the batch options measured poorly here and are not advised; they stay offered.
        batch_rows = omicGuiRuvBatchRows("s4", not_advised = list(
            batch_in_model = omicGuiRuvNotAdvised(features, features),
            groups_all_features_batch = omicGuiRuvNotAdvised(features, features))))
    # KIT-291 (VAL-1174, VAL-1175): DRAFT wording for the owner. The caution on missing values is added to the tooltip (hover
    # text) of the first option, for lipids and metabolites only: the notes carry no figure (KIT-400), the tooltip is the place
    # for extra detail. The figures are the counted simulation's (KIT-291). The caution comes first: Chromium cuts a tooltip at
    # 1,024 characters on Windows, so the method sentence after it is what a cut would remove.
    at <- match("groups_all_features", vapply(table$options, `[[`, "", "id"))
    table$options[[at]]$tooltip <- paste(sprintf(paste(
        "Caution if your data have many missing values. This option applies the unwanted-variation correction to every",
        "%s, including %s with many missing values. When a %s is missing in many samples, too little data is left to",
        "separate the correction from the real group difference, and the reported fold change for that %s can be wrong by a",
        "very large amount. In our simulated tests with 5%% or 20%% of values missing, at least one fold-change error of more",
        "than 32-fold (5 on the log2 scale) occurred in about 1 in 4 simulated data sets (2,353 of 9,600), compared with about",
        "1 in 370 (26 of 9,600) when no unwanted-variation correction was used. The errors fall on the %s with the fewest",
        "measured values. If your %s often have missing values, check how many values were measured in each group for any %s",
        "with a surprisingly large fold change, or choose a different correction option. These figures come from simulated",
        "data and may differ in your experiment."), sub("s$", "", features), features, sub("s$", "", features),
        sub("s$", "", features), features, features, sub("s$", "", features)), table$options[[at]]$tooltip)
    table
}

#' The DA tab of lipid and metab at the KIT-106 start commit (b75561de; the DA files unchanged since
#' 35f855bd for lipid and 0aee1526 for metab): one layout written twice (mod_lipid_da_ui.R:9-444,
#' mod_metab_da.R:38-523), differing in the test-id prefix, the nouns and the per-omic values of design
#' D7. Shared: the tab and status key (mod_lipid_da_analysis_helpers.R:272; mod_metab_da_observer_helpers.R:671),
#' the formula input and its help (mod_lipid_da_ui.R:24-30), the threshold and fold-change inputs
#' (:35-50), the tabs (:120, :177, :373), the static volcano's labels (mod_lipid_da_display_helpers.R:
#' 137-138; mod_metab_da_display_helpers.R:436-437), the heatmap's tree-cut defaults (mod_lipid_da_ui.R:
#' 310-331; mod_metab_da.R:333-366, KIT-101 F-03) and save note (mod_lipid_da.R:74-87;
#' mod_metab_da_registration_helpers.R:40), the table's defaults (mod_lipid_da_ui.R:399-420), the status and
#' contrasts texts (mod_lipid_da_display_helpers.R:29-40; mod_metab_da_display_helpers.R:278-329) and the
#' managed DA (utils_workflow_omics_actions.R:521, called at mod_lipid_da_analysis_helpers.R:198,
#' mod_metab_da_observer_helpers.R:722).
#' @param prefix The test-id prefix (`lipid`, `metab`).
#' @param values The per-omic values: `columns`, `summary`, `nouns`, `table_filter`, `static_volcano`
#'   (the plot), `heatmap` (its kernel, its label argument and save prefix), `run_in_process`, `source`,
#'   `session_load`, `preflight_first`, `download` (the file stem).
#' @noRd
omicGuiFeatureDa <- function(prefix, values) {
    list(module_id = "de", status_key = "differential_analysis",
        testids = c(load_session = paste0(prefix, "-da-load-session"), run = paste0(prefix, "-da-run"),
            download = paste0(prefix, "-da-download"), results_tabs = paste0(prefix, "-da-results-tabs")),
        model = list(editable = TRUE, label = "Model Formula:", default = "~ 0 + group",
            help = "Model formula from your design, if one was saved."),
        # KIT-325 (VAL-714): the label no longer names one method; DRAFT WORDING FOR THE OWNER.
        threshold = list(label = "FDR threshold:", value = 0.05, min = 0.001, max = 0.2, step = 0.005),
        significance_choice = TRUE,
        lfc = list(label = "Log Fold-Change Cutoff:", value = 0, min = 0, max = 2, step = 0.1, tested = TRUE),
        columns = values$columns, summary = values$summary, nouns = values$nouns,
        tabs = c(volcano = "Volcano Plot", heatmap = "Heatmap", table = "Differential abundance results"),
        assays = "multi", table_filter = values$table_filter,
        views = list(
            static_volcano = list(output = "volcano_static", plot = values$static_volcano, show_labels = TRUE, n_labels = 15),
            heatmap = list(kernel = values$heatmap$kernel, labels_argument = values$heatmap$labels_argument,
                tree_cut = list(default = "none", n_clusters = 4, cut_height = 10, min_cluster_size = 5),
                save_prefix = values$heatmap$save_prefix, save_note = TRUE),
            table = list(significance = "significant", max_rows = 1000)),
        run = list(managed = runWorkflowOmicsManagedDa, in_process = values$run_in_process),
        source = values$source, session_load = values$session_load,
        preflight_first = values$preflight_first,
        texts = c(status_ready = "Ready. Press 'Run differential abundance' to test {tested}.",
            status_waiting = paste("Not ready yet: finish the Normalisation tab first (run it, then apply or skip the",
                "correlation filter)."),
            contrasts_none = "No contrasts defined.\nLoad a filtered session or define contrasts in the design tab."),
        download = list(stem = values$download, extension = "csv"))
}

#' The lipid assay-name rule and messages (lipid `processing`:443-468; now
#' `validateOmicsImportAssayNames()`): a second name needs a second file and the reverse. Trx runs
#' the same rule (`processing`:652).
#' @noRd
omicGuiLipidAssayNames <- function() {
    list(rule = "require_pair", path_pattern = "[/\\\\]",
        messages = c(required = "Primary lipidomics assay name is required",
            path = "Assay names must not contain path separators",
            pair = "Second lipidomics assay requires both a file and an assay name",
            duplicate = "Duplicate lipidomics assay names are not allowed"))
}

#' KIT-339 (T02): the assay-name rule of the transcriptomics import: the lipid rule with transcriptomics wording
#' (DRAFT messages).
#' @noRd
omicGuiTrxAssayNames <- function() {
    rule <- omicGuiLipidAssayNames()
    rule$messages <- c(required = "Primary transcriptomics assay name is required",
        path = "Assay names must not contain path separators",
        pair = "Second transcriptomics assay requires both a file and an assay name",
        duplicate = "Duplicate transcriptomics assay names are not allowed")
    rule
}

#' KIT-339 (T02): the count table's mapping validation: the lipid one, with the feature count also under `n_genes` (the
#' key the transcriptomics import's check reads; `n_lipids` is kept for the readers of the summary).
#' @noRd
validateTrxCountMapping <- function(data, id_column, sample_columns) {
    validation <- validateLipidColumnMapping(data, id_column, sample_columns)
    if (!is.null(validation$summary$n_lipids)) validation$summary$n_genes <- validation$summary$n_lipids
    # G3-10: the shared check words its findings for lipids; on RNA data they name genes and where to resolve them.
    repeated <- if (!is.null(validation$summary$n_lipids)) length(unique(data[[id_column]][duplicated(data[[id_column]])])) else 0L
    validation$warnings[grepl("duplicate lipid IDs detected", validation$warnings, fixed = TRUE)] <- sprintf(
        "%d gene %s on more than one row. You can keep one row for %s on Quality control, Duplicate Genes.", repeated,
        if (repeated == 1L) "ID appears" else "IDs appear", if (repeated == 1L) "it" else "each")
    validation$errors <- gsub("Lipid ID", "Gene ID", validation$errors, fixed = TRUE)
    validation
}

#' The lipid panel's column ids (lipid `ui`:167, :188, :176, :196); trx renders them too.
#' @noRd
omicGuiLipidColumnIds <- function() {
    list(inputs = c(id_col = "lipid_id_col", id_col_custom = "lipid_id_col_custom"),
        outputs = c(id_status = "lipid_id_status", id_status_custom = "lipid_id_status_custom"))
}

# ------------------------------------------------------------------------------------------------
# Proteomics.
# ------------------------------------------------------------------------------------------------

#' The proteomics configuration: the DIA binding adaptor (utils_workflow_prot_declarations.R), the
#' owner `createDIASessionOwner` (mod_proteomics.R:266) and the DIA reader `readDIAStateMetadata`
#' (utils_workflow_dia_state.R:237).
#' @noRd
omicGuiConfigProteomics <- function() {
    list(shell = omicGuiProteomicsShell(),
        binding = list(binding = proteomicsDiaBinding, runner = "dia_managed_step",
            owner = createDIASessionOwner, read_state = readDIAStateMetadata,
            read_metadata = readDIAStateMetadata),
        import = omicGuiProteomicsImport(),
        design = omicGuiProteomicsDesign(),
        qc = omicGuiProteomicsQc(),
        # KIT-120: proteomics' tab on the shared frame (P-32 closed).
        norm = omicGuiProteomicsNorm(),
        da = omicGuiProteomicsDa(),
        enrichment = omicGuiProteomicsEnrichment(),
        summary = omicGuiProteomicsSummary())
}

#' Proteomics' normalisation tab on the shared frame (KIT-120; mod_prot_norm_ui.R and
#' mod_prot_norm_observer_helpers.R at 8ca68e93, mapped in kit-120/sites.md). The sections are the library's in its
#' order, with proteomics' own inputs, defaults, help texts, labels and test ids; the manual k starts unset (it is
#' filled from the canonical correlation). The tabs are the frame's without ITSD and the log, with the
#' Post-Normalisation QC tab. The stage grid shows the protein table's twelve figures under their existing file names
#' (`pre_norm_pca.png` ...) in `protein_qc_dir`, without an assay label. The actions and the other outputs are
#' proteomics' own (`protNormFrameServer`), for all five routes; the DIA_LIMPA route's covariates panel is rendered by
#' that server under the correlation summary.
#' @noRd
omicGuiProteomicsNorm <- function() {
    list(module_id = "normalization",
        panels = list(aesthetics = list(),
            between_sample = list(methods = c("Cyclic Loess" = "cyclicloess", "Quantile" = "quantile",
                "None" = "none"), default = "cyclicloess",
                # DRAFT WORDING (VAL-1203): what each choice estimates.
                help = paste(
                    "Method for between-sample normalisation (default: Cyclic Loess). Cyclic Loess makes the typical protein",
                    "of similar intensity the same in every sample, and Quantile makes the whole distribution the same, so",
                    "the fold changes are changes relative to the typical protein. None applies no further normalisation;",
                    "values from DIA-NN, MaxQuant or other software may already be normalised by that software. The fold",
                    "changes are then changes in measured intensity. Reading them as changes in the amount of the",
                    "protein assumes that the amount loaded and the instrument's response did not differ systematically",
                    "between your groups; with equal total protein loaded, they are changes in the protein's share of the",
                    "total protein. Your data alone cannot tell you which of the two applies.")),
            ruv_iii = list(modes = c("Automatic" = "automatic", "Manual (advanced users)" = "manual",
                "Skip RUV (troublesome datasets)" = "skip"), default = "automatic", percentage = 5, k = NULL, noun = "Proteins",
                help = c(
                    # KIT-174 (a): what the column does (proposed wording, implemented as
                    # proposed; the owner edits before release, VAL-41).
                    grouping = paste(
                        "Choose the column that holds your experimental groups (normally",
                        "'group'). Samples that share a value in this column are treated as",
                        "replicates of each other: RUV-III takes what differs between them to be",
                        "unwanted variation and builds its correction from it. In the Automatic",
                        "and Manual modes, and in both RUV modes of DIA with limpa, the same",
                        "column is also used to pick the control proteins (those that differ",
                        "least between its values), and, except in Manual mode, the number of",
                        "factors; the sample-correlation filter on this tab compares samples",
                        "within it. Do not choose 'batch', or any column in which a value",
                        "contains samples of more than one group: the correction would then be",
                        "built from the differences between your groups, and the differences",
                        "between batches would stay in the data. If you know each sample's batch,",
                        "add it to the Model Formula on the Differential abundance tab instead,",
                        "for example ~ 0 + group + batch. If the design declares technical",
                        "replicates, those are the replicates RUV-III uses; this column still",
                        "picks the control proteins."
                    ),
                    automatic = paste("These parameters control the automatic optimisation of RUV-III negative control",
                        "selection. The function tests different percentages and finds the optimal balance between",
                        "separation quality and k value."),
                    range = paste("Range of percentages to test (1-50%). Start with 1-20% for most datasets. Larger datasets",
                        "may benefit from higher ranges."),
                    metric = paste("Method for evaluating separation between All and Control groups in canonical correlation",
                        "plots. Max difference is most robust for typical datasets."),
                    penalty = paste("Controls how strongly high k values are penalised (0.1 = lenient, 0.9 = strict). Higher",
                        "values favour lower k to preserve biological signal."),
                    adaptive = "Automatically adjusts penalty thresholds based on dataset size. Recommended for most analyses.",
                    manual_k = "Will be auto-populated from canonical correlation analysis",
                    skip = paste("Batch correction will not be applied. Use this option for datasets where RUV-III is",
                        "problematic or unnecessary."),
                    skip_alternative = paste("Alternative approach: Consider including batch as a covariate in your",
                        "differential abundance model if batch effects are present."))),
            actions = list(run_label = "Run Normalisation & RUV"),
            export = list(button = "export_filtered_session", label = "Export Filtered Data Session",
                help = "Save filtered data and contrasts for later differential abundance analysis"),
            s4_download = list(button = "export_s4_compatibility", label = "Export S4 compatibility RDS",
                help = paste("Optional: downloads the current protein table as an R object (.RDS) for older tools. Apply or",
                    "skip the correlation filter first. For R users; not needed for this app."))),
        plot_tabs = c("ruv", "pca", "density", "rle", "correlation", "post_norm_qc", "correlation_filter"),
        stage_labels = c("Post-Filtering", "Post-Normalisation", "RUV-Corrected"), assay_slots = 1L,
        # With the RUV design section off, the earlier tab's search is what chooses k and the controls (Automatic mode), so its wording stays.
        ruv_heading = if (omicGuiRuvDesignEnabled("proteomics")) "What RUV did in this run" else "RUV Parameter Optimisation Results",
        ruv_help = if (omicGuiRuvDesignEnabled("proteomics")) paste("The summary shows the number of factors (k) and the",
            "controls this run used. This table shows a search over several percentages of control proteins.") else
            paste("Canonical correlation plot and optimisation summary for RUV-III parameter selection. This plot",
            "shows the separation between 'All' and 'Control' protein groups across different k values."),
        ruv_single_result = TRUE,
        post_norm_qc = list(heading = "Filtering Progression Summary",
            help = paste("Summary of protein filtering steps through normalisation and RUV correction. This step removes",
                "proteins with excessive missing values after RUV processing.")),
        correlation_slot = "ruv_covariates_panel",
        server = "protNormFrameServer",
        assay_names = "proteins", image_stemless = TRUE, qc_dir = "protein_qc_dir", assay_labels = FALSE,
        testids = c(method = "prot-norm-method", ruv_mode = "prot-norm-ruv-mode", run = "prot-norm-run",
            export = "prot-norm-export-session"),
        # KIT-129 W2: the classic routes' table, and DIA with limpa's once the workflow type is known.
        ruv_design = omicGuiRuvDesign("prot", list(classic = omicGuiRuvTableClassic(), dia_limpa = omicGuiRuvTableDiaLimpa(),
                tmt = omicGuiRuvTableTmt()),
            route_tables = c(DIA_LIMPA = "dia_limpa", TMT = "tmt"),
            # KIT-400 (M3b, item 10): the sentence on the conditions of the simulated figures is gone with them.
            omic = "proteomics", hidden_tier_labels = "recommended"))
}

#' The proteomics Summary & Export tab at 5be34ee5 (mod_prot_summary_*.R; KIT-108 D1): the module id and test ids (the
#' shell's tab, `omicGuiProteomicsShell`; mod_prot_summary_ui.R:33, :46, :64, :72, :106), the placeholder and
#' description (:25, :27), the record and its bundle only on a `DIAStateAdapter` owner
#' (mod_prot_summary_session_helpers.R:59; mod_prot_summary_report_helpers.R:545), the copy's failures unclassified and
#' its `project_dirs` global looked up with `inherits = FALSE` (mod_prot_summary_publication_helpers.R:89-153, :105), no
#' managed integration operation and no gate (mod_prot_summary_session_helpers.R:82-98), the package's template directory
#' (mod_prot_summary_report_helpers.R:254), no one-template label (the route's status lists four templates, :29-61), no
#' export step, the native integration's notification (mod_prot_summary_session_helpers.R:97-98), and the report flow's
#' order (W1's captures): the progress "Detecting workflow type..." and the template check's progress always
#' (mod_prot_summary_report_helpers.R:512, :520), a failed retrieval stopping the report (:528-530), the record bundle
#' after the success notice and outputs (:534-550; `activateProtSummaryRenderedReport`, :389-408). Wired by KIT-108 W4
#' (utils_workflow_dia_summary.R; the integration writer returns the save's notice, :97-98, and the session-state
#' payload is `protSummarySessionState`, today's export in the core's shape): `final_state$context`
#' (`resolveProtSummaryFinalS4State`, mod_prot_summary_report_helpers.R:1-27), `copy$gate` (today's
#' `assertDIAExportReady(getDIAActiveManager())`, mod_prot_summary_publication_helpers.R:104), `integration$filename`
#' and `$write` (native `%s_%s_final.msdia.tar` with the archive's refresh and copy, else `%s_%s_final_s4.RDS` and
#' `saveRDS`; mod_prot_summary_session_helpers.R:82-93), `report$template` (`resolveProtSummaryReportTemplate`,
#' mod_prot_summary_report_helpers.R:131-248), `report$status` (`buildProtSummaryTemplateStatus`, :29-61) and
#' `session_state` (`prepareProtSummarySessionStateExport`, mod_prot_summary_session_helpers.R:181-215).
#' @noRd
omicGuiProteomicsSummary <- function() {
    list(module_id = "session_summary", testid = "prot", placeholder = "e.g., my_proteomics_analysis",
        description = "Full protein analysis workflow with config parameters",
        # KIT-108 W4: the route's plugins (utils_workflow_dia_summary.R); the integration writer returns its notice
        # (KIT-061: "Saved Integration input", the contract's folder `integration/proteomics/`).
        final_state = list(context = resolveProtSummaryFinalS4State),
        record_class = "DIAStateAdapter",
        # no required artifact: every file that could not be copied is named on the page
        copy = list(gate = protSummaryCopyGate, required = character(), inherits = FALSE),
        integration = list(filename = protSummaryIntegrationFilename, operation = NULL, write = protSummaryIntegrationWrite,
            requires = NULL),
        report = list(dir = "proteomics", template = resolveProtSummaryReportTemplate, label = NULL,
            status = buildProtSummaryTemplateStatus, render_after_failed_template = FALSE, checking_progress_always = TRUE,
            record_after_success = TRUE),
        session_state = protSummarySessionState,
        export_steps = list(),
        # KIT-061: the integration input is not written while the owner holds no final matrix.
        texts = c(progress_detect = "Detecting workflow type...",
            integration_not_written = "not written (no final proteomics matrix yet)"))
}

#' The proteomics enrichment tab at 8e7294b6 (mod_prot_enrich*.R; KIT-107 D1): the tab, its status key and value
#' (the shell's tab, utils_omic_gui_config.R:1080-1081 at the start commit, module id = status key; the run's
#' status write, mod_prot_enrich_state_helpers.R:264-276; the tab observer's test,
#' mod_prot_enrich_registration_helpers.R:336), the
#' declaration and its run (`diaEnrichmentOperation`, `runDIAReferenceEnrichment`; utils_workflow_dia_da.R:539-559,
#' :572-601), the DA source (the manifest test, utils_workflow_dia_da.R:115; the source state's components the run
#' hydrates, mod_prot_enrich_analysis_helpers.R:533-534; the DA tables' reader, func_general_s4_objects.R:164-196), the
#' identifier column (the object's slot, its default and g:Profiler's gene-name override,
#' mod_prot_enrich_analysis_helpers.R:1-21), the cutoffs (mod_prot_enrich.R:53-60, :63-70, :73-80), the correction
#' (:144-152), the excluded IEA flag (not an input; mod_prot_enrich_analysis_helpers.R:41), the taxon and its prefill
#' from the bus (mod_prot_enrich.R:83-88; mod_prot_enrich_registration_helpers.R:81-108), the result tabs
#' (mod_prot_enrich.R:161-376; STRING-DB the placeholder), the organism filter's toggle and the bus key that switches
#' it on (mod_prot_enrich.R:93-99; mod_prot_enrich_registration_helpers.R:110-153) and the completed state
#' (mod_prot_enrich_state_helpers.R:227). The W2 merge wires the function fields whose functions are in
#' R/mod_prot_enrich_*.R at the start commit: `organism` (`buildProtEnrichSupportedOrganisms`,
#' mod_prot_enrich_observer_helpers.R:164-181; `resolveProtEnrichAnalysisMethod`, mod_prot_enrich_execution_helpers.R:
#' 206-236), `annotation` (`resolveProtEnrichUniprotAnnotations`, `resolveProtEnrichAnnotationMatching`,
#' mod_prot_enrich_input_helpers.R:599-717, :719-774), `organism_filter$mapping` and `$apply`
#' (`resolveProtEnrichOrganismMapping`, `applyProtEnrichOrganismFilter`, :1-180, :182-274) and `kernel`
#' (`resolveProtEnrichProcessEnrichmentsFn`, `runProtEnrichDeterministicProcessEnrichments`,
#' mod_prot_enrich_execution_helpers.R:196-204, :126-194).
#' @noRd
omicGuiProteomicsEnrichment <- function() {
    cutoff <- function(value, min, max, step) list(value = value, min = min, max = max, step = step)
    list(module_id = "enrichment_analysis", status_key = "enrichment_analysis", tab_value = "enrichment",
        operation = diaEnrichmentOperation, run = runDIAReferenceEnrichment,
        da_source = list(manifest = isDIAResultManifest, components = c("design_matrix", "protein_id_table"),
            read = createDAResultsForEnrichment),
        # KIT-167 (8.3 item 3): the reference identifiers' column, offered only with the gate on.
        id_column = c(list(slot = "protein_id_column", default = "uniprot_acc", gprofiler_override = "gene_name"),
            if (referenceMappingEnabled()) list(mapped = "reference_accession_used")),
        cutoffs = list(up = cutoff(0, 0, 5, 0.1), down = cutoff(0, 0, 5, 0.1), q = cutoff(0.05, 0.001, 0.2, 0.005)),
        correction = list(choices = c(`g:SCS (Conservative)` = "gSCS", `FDR (Less Conservative)` = "fdr"),
            selected = "gSCS"),
        exclude_iea = FALSE,
        taxon = list(default = "", prefill_from = "taxon_id"),
        services = c("gprofiler2", "clusterprofiler", "stringdb"),
        organism_filter = list(mixed_species_from = "mixed_species_analysis", mapping = resolveProtEnrichOrganismMapping,
            apply = applyProtEnrichOrganismFilter),
        # KIT-107 W2 merge: the core's functions (utils_workflow_enrichment.R, utils_workflow_dia_enrichment.R).
        organism = list(supported = buildProtEnrichSupportedOrganisms, method = resolveProtEnrichAnalysisMethod),
        annotation = list(resolve = resolveProtEnrichUniprotAnnotations, match = resolveProtEnrichAnnotationMatching),
        kernel = list(select = resolveProtEnrichProcessEnrichmentsFn, test_double = runProtEnrichDeterministicProcessEnrichments),
        annotation_table = list(supported = TRUE, default = "uniprot"), # KIT-432 B3
        state_name = "enrichment_completed")
}

#' The proteomics DA tab at b75561de (mod_prot_da_*.R; KIT-106 D5): the tab and status key (mod_proteomics.R, the
#' shell's tab), the keys the run plugin also writes (utils_workflow_dia_da.R:451-452), the test ids
#' (mod_prot_da_ui.R:33, :98, :112, :125), the formula input and its help (:45-52), the threshold and fold-change
#' inputs (:57-71), the table's columns (the object's `protein_id_column`; mod_prot_da_render_table.R:28, :61-71) and
#' its summary (:103-149), the nouns (mod_prot_da_ui.R:183, :227, :254, :377; mod_prot_da_render_heatmap.R:117), the
#' tabs (mod_prot_da_ui.R:138, :208, :436), no assay selectors, the table paged from the store
#' (mod_prot_da_render_table.R:12-28), the static volcano with its label inputs' defaults (mod_prot_da_render_volcano.R:
#' 32-44), the heatmap (generateProtDAHeatmap, which routes a DA manifest to generateDIAReferenceHeatmap,
#' func_prot_da_heatmap.R:56-57; mod_prot_da_render_heatmap.R:31-99), its tree-cut defaults (mod_prot_da_ui.R:306-362)
#' and save prefix (mod_prot_da_render_heatmap.R:152), no save note (P-25), the status and contrasts texts (the
#' completed status, `diaDaStatusText`, is the plugins' own: KIT-109 removed the unread field), the
#' download (mod_prot_da_render_table.R:151-160). The init, load, run and archive steps are plugins (D5): each is the
#' handler today's server calls (mod_prot_da_server.R:36-45) or the archive chooser (mod_prot_da_ui.R:80-88).
#' @noRd
omicGuiProteomicsDa <- function() {
    # KIT-109 (A106-05): `status_keys` and `status_text` removed; the plugin server read neither.
    list(module_id = "differential_expression", status_key = "differential_expression", ruv_omic = "proteomics",
        testids = c(load_session = "prot-da-load-session", run = "prot-da-run", download = "prot-da-download",
            results_tabs = "prot-da-results-tabs"),
        model = list(editable = TRUE, label = "Model Formula:", default = "~ 0 + group",
            help = "Model formula from your design, if one was saved."),
        # KIT-325 (VAL-714): the label no longer names one method; DRAFT WORDING FOR THE OWNER.
        threshold = list(label = "FDR threshold:", value = 0.05, min = 0.001, max = 0.2, step = 0.005),
        significance_choice = TRUE,
        lfc = list(label = "Log Fold-Change Cutoff:", value = 0, min = 0, max = 2, step = 0.1, tested = TRUE),
        columns = list(id_slot = "protein_id_column", fold_change = "log2FC", pvalue = "raw_pvalue",
            significance = "fdr_qvalue"),
        summary = list(noun = "genes", significance_label = "q"),
        nouns = c(top_n = "Top N Genes:", scaling = "Row (gene) scaling", labels = "Show Gene Labels",
            label_top = "Label Top Proteins", cluster = "proteins"),
        tabs = c(volcano = "Volcano Plot", heatmap = "Heatmap", table = "Differential abundance results"),
        assays = "none", table_filter = "store_page",
        views = list(
            static_volcano = list(output = "volcano_plot_static", plot = generateProtDAVolcanoStatic, show_labels = TRUE,
                n_labels = 10),
            heatmap = list(kernel = generateProtDAHeatmap, labels_argument = "show_gene_names",
                tree_cut = list(default = "k_clusters", n_clusters = 4, cut_height = 0.5, min_cluster_size = 3),
                save_prefix = "prot_", save_note = FALSE),
            table = list(significance = "significant", max_rows = 1000)),
        texts = c(status_waiting = "[WAITING] Waiting for analysis...\nClick 'Run differential abundance' to start",
            # DRAFT WORDING FOR THE OWNER (A26): before a run the status says what is missing, or how many comparisons will be tested.
            status_not_ready = "[NOT READY] No data is loaded yet.\nFinish the Normalisation tab, then come back here.",
            status_ready_n = "[READY] %s will be tested.\nPress 'Run differential abundance' to start.",
            contrasts_none = "No contrasts available.\nComplete normalisation and\ncorrelation filtering first."),
        download = list(stem = "proteomics_da_results_", extension = "csv"),
        plugins = c(init = "da_server_init_handlers", load = "da_server_load_session_handler",
            run = "da_server_run_analysis_handler", archive = "prot_da_session_archive"))
}

#' The proteomics QC tab (mod_prot_qc.R, mod_prot_qc_peptide.R, mod_prot_qc_protein.R at b423b764):
#' the peptide and protein groups, rendered by their group plugins `mod_prot_qc_{peptide,protein}`,
#' each tab one of the 17 sub-tab plugins with the routes it shows on. The tabs per route are
#' today's spec tables (`getProtQcPeptideModuleSpecs`, :28-84; `getProtQcProteinModuleSpecs`,
#' :27-87): a tab's component is its `uiFn`/`serverFn` stem; `needs_paths` is the protein specs'
#' `needsExperimentPaths` (the peptide runner passes the paths by name when it has them, :96-103).
#' TMT and LFQ show the protein group only (mod_prot_qc.R:98-133). The sub-tabs start on the
#' design's trigger only (:150-201); QC completes on `protein_replicate_filtered` (:204-216), which
#' the DIA_LIMPA route never reaches (P-16, fixed by KIT-104 W7).
#' @noRd
omicGuiProteomicsQc <- function() {
    peptide <- function(id, title, stem, routes) {
        omicGuiQcTab(id, title, paste0("prot_qc_peptide_", stem), routes)
    }
    protein <- function(id, title, stem, routes) {
        omicGuiQcTab(id, title, paste0("prot_qc_protein_", stem), routes, needs_paths = TRUE)
    }
    dia <- c("DIA", "DIA_LIMPA")
    common <- c("DIA", "TMT", "LFQ")
    list(title = "Quality Control & Filtering", # mod_prot_qc.R:43
        # mod_prot_qc.R:121, :130 (TMT, LFQ), :138 (DIA, DIA_LIMPA)
        tabset_id = c(DIA = "qc_tabs_lfq", DIA_LIMPA = "qc_tabs_lfq", TMT = "qc_tabs_tmt",
            LFQ = "qc_tabs_tmt"),
        groups = list(
            # mod_prot_qc.R:140; mod_prot_qc_peptide.R:32-38 (DIA_LIMPA), :40-83 (DIA)
            list(id = "peptide_qc", title = "Peptide QC", component = "prot_qc_peptide", tabs = list(
                peptide("qvalue_filter", "Q-Value Filter", "qvalue", dia),
                peptide("protein_peptide_filter", "Protein Evidence", "protein", "DIA"),
                peptide("rollup", "Precursor Rollup", "rollup", dia),
                peptide("intensity_filter", "Intensity Filter", "intensity", "DIA"),
                peptide("sample_filter", "Sample Quality", "sample", "DIA"),
                peptide("replicate_filter", "Replicate Filter", "replicate", "DIA"),
                peptide("imputation", "Imputation", "impute", "DIA"),
                peptide("log2_matrix", "Log2 Matrix", "log2", "DIA_LIMPA"),
                peptide("accession_cleanup", "Peptide Accession Cleanup", "accession", "DIA_LIMPA"))),
            # mod_prot_qc.R:123, :131, :141; mod_prot_qc_protein.R:27-35 (DIA), :37-68, :73-79
            # (DIA_LIMPA)
            list(id = "protein_qc", title = "Protein QC", component = "prot_qc_protein", tabs = list(
                protein("rollup", "IQ Protein Rollup", "rollup", "DIA"),
                protein("cleanup", "Accession Cleanup", "cleanup", common),
                protein("intensity_filter", "Protein Intensity Filter", "intensity", common),
                protein("duplicate_removal", "Duplicate Removal", "dedup", common),
                protein("replicate_filter", "Protein Replicate Filter", "replicate", common),
                protein("dpc_quant", "DPC Quantification", "dpc_quant", "DIA_LIMPA"),
                protein("normalisation", "Between-Sample Normalisation", "normalisation", "DIA_LIMPA"),
                protein("peptide_count", "Peptide Count Filter", "peptide_count", "DIA_LIMPA")))),
        auto_init = FALSE,
        # P-16 (KIT-104 W7, the lead's decision 2026-11-08): DIA_LIMPA completes at its last QC
        # state (mod_prot_qc_protein_peptide_count.R), so normalisation opens as on the other routes.
        complete_state = c(DIA = "protein_replicate_filtered", DIA_LIMPA = "peptide_count_filtered",
            TMT = "protein_replicate_filtered", LFQ = "protein_replicate_filtered"),
        itsd = NULL, texts = stats::setNames(character(), character()),
        notification_ids = stats::setNames(character(), character()))
}

#' The proteomics shell (mod_proteomics.R): no header; the icon as `tabPanel`'s argument
#' (:117-184, stepper :380-386); the bus (:205-245) on `session$userData` (:248); the
#' peptide-checkpoint panel (:101-113, :275-304). TMT and LFQ open the QC tab after the design, as
#' DIA does (VAL-26, KIT-180).
#' @noRd
omicGuiProteomicsShell <- function() {
    tab <- function(status_key, value, component, title, icon, testid, step_name) {
        omicGuiTab(status_key, value, status_key, component, title, icon, testid, step_name)
    }
    bus <- list(data_tbl = NULL, fasta_file_path = NULL, config_list = NULL, taxon_id = NULL,
        organism_name = NULL, design_matrix = NULL, data_cln = NULL, contrasts_tbl = NULL,
        state_manager = NULL, peptide_data = NULL, protein_log2_quant = NULL, protein_data = NULL,
        ruv_normalised_for_da_analysis_obj = NULL, da_analysis_results_list = NULL,
        uniprot_dat_cln = NULL, enrichment_results = NULL, tab_status = NULL,
        state_update_trigger = NULL, processing_log = list())
    list(omic_type = "proteomics", prefix = "prot", testid = "prot", label = NULL,
        label_lower = "proteomics", header_icon = NULL, tabset_id = "workflow_tabs",
        tab_style = "icon_argument", routes = c("DIA", "DIA_LIMPA", "TMT", "LFQ"),
        tabs = list(
            tab("setup_import", "setup", "prot_import", "Import", "upload",
                "prot-tab-setup", "Import"),
            tab("design_matrix", "design", "prot_design", "Design", "table",
                "prot-tab-design", "Design"),
            tab("quality_control", "qc", "prot_qc", "Quality control", "chart-line",
                "prot-tab-qc", "QC"),
            tab("normalization", "normalization", "prot_norm", "Normalisation", "balance-scale",
                "prot-tab-normalization", "Normalise"),
            tab("differential_expression", "da", "prot_da", "Differential abundance", "chart-bar",
                "prot-tab-da", "DE"),
            tab("enrichment_analysis", "enrichment", "prot_enrich", "Enrichment",
                "network-wired", "prot-tab-enrichment", "Enrich"),
            tab("session_summary", "session_summary", "prot_summary", "Summary and report",
                "file-export", "prot-tab-session-summary", "Summary")),
        bus = bus, bus_registration = "userData",
        chain_rules = list(optional = "enrichment_analysis"), # A33: a finished DA opens the Summary; Enrichment may be skipped
        extras = "peptide_checkpoint")
}

#' The proteomics source panel's data: the title (the frame, mod_omic_import.R), and the format
#' override and DIA-NN route choices, the step headings, the auxiliary inputs and the test ids that
#' `protImportPanelUi` (mod_prot_import_ui.R) renders; the success text is the one
#' `completeProtImportSuccessState` shows (mod_prot_import_processing_helpers.R).
#' @noRd
omicGuiProteomicsImport <- function() {
    list(source_panel = "proteomics", title = "Setup & Import Data",
        formats = c("Auto-detect" = "auto", "DIA-NN" = "diann", "Spectronaut DIA" = "spectronaut",
            "FragPipe LFQ" = "fragpipe", "MaxQuant LFQ" = "maxquant",
            "Proteome Discoverer TMT" = "pd_tmt"),
        default_format = "auto",
        route_choice = c("DIA, iq MaxLFQ (optional imputation from technical replicates)" = "DIA",
            "DIA with limpa (models missing values)" = "DIA_LIMPA"),
        default_route = "DIA",
        # func_prot_import_detection.R:14
        detect = detectProteomicsFormat,
        # The header read and the reading by format (func_prot_import_detection.R,
        # func_prot_import_readers.R); the source panel calls them in its own order.
        preview = readProtImportHeaders, process = importProteomicsData,
        help = c(search = "Step 1: Import Searched Data File", fasta = "Step 2: Import FASTA File",
            organism = "Step 3: Organism Information"),
        aux_inputs = c("fasta", "organism", "mapping_files"),
        testids = c(search_results_file = "prot-import-search-results-file",
            fasta_file = "prot-import-fasta-file", process = "prot-import-process"),
        success_text = "Data import successful!")
}

#' The proteomics design tab (mod_prot_design.R) over the `dia_long` adapter (the DIA adaptor's
#' `design` entries), with its own builder UI (`mod_prot_design_builder_ui`, back-reference #4),
#' its own import panel and its own commit (`runProtDesignBuilderSaveFlow`). `build_object`
#' (`buildProtDesignStateCheckpoint`) and `annotation_step` (the UniProt and FASTA steps) are the
#' core's (KIT-103 W3, utils_workflow_dia_state.R and the proteomics annotation files). File:line
#' notes are at 3c657c14; mod_prot_design_builder_display_helpers.R was deleted by KIT-103 W6.
#' @noRd
omicGuiProteomicsDesign <- function() {
    list(module_id = "design_matrix",
        # mod_prot_design.R:82
        help = paste("Use the tools below to define your experimental groups and the contrasts for",
            "differential analysis. Alternatively, import an existing design from a previous",
            "analysis."),
        # No save-time preflight reads it (D7); the builder's contrast note names it
        # (mod_prot_design_builder_display_helpers.R:400-406 at 3c657c14).
        formula_default = "~ 0 + group",
        # mod_prot_design_builder_state_helpers.R:348
        run_order = gtools::mixedsort, run_order_rule = "mixedsort", group_levels = NULL,
        validate = NULL,
        # utils_workflow_dia_state.R:742, called in buildProtDesignStateCheckpoint
        # (mod_prot_design_state_helpers.R:15, :98)
        record_provenance = setDIAStepProvenance,
        # KIT-103 W3: the design state's checkpoint (utils_workflow_dia_state.R) and the annotation
        # step (func_prot_annotation_uniprot_full_helpers.R, func_prot_annotation_fasta_processing_helpers.R).
        build_object = buildProtDesignStateCheckpoint,
        annotation_step = list(uniprot = retrieveProtDesignUniprotAnnotations,
            fasta = processProtDesignImportedFasta),
        # mod_prot_design_state_helpers.R:19-21, :90-91, by route (`workflowType`)
        state_name = c(DIA = "raw_data_s4", DIA_LIMPA = "raw_data_s4", TMT = "protein_s4_initial",
            LFQ = "protein_s4_initial"),
        state_description = c(DIA = "Initial Peptide S4 object created after design matrix.",
            DIA_LIMPA = "Initial Peptide S4 object created after design matrix.",
            TMT = "Initial Protein S4 object created from TMT data after design matrix.",
            LFQ = "Initial Protein S4 object created from LFQ data after design matrix."),
        data_adapter = "dia_long",
        # mod_prot_design_import_helpers.R:564-573: in test mode `import_dir_path` renders "" until
        # a path is typed.
        design_import = list(plugin = "proteomics", import_dir_path = "empty"),
        commit = "prot_hook", builder_ui = "proteomics", record_excluded_runs = FALSE,
        label_lower = "proteomics", multi_assay_banner = FALSE,
        # mod_prot_design.R:117, :98, :101-107
        no_data_text = paste(" Please complete the 'Import' step first. The builder will",
            "appear here once data is available."),
        preview_text = paste("This section shows the design matrix and contrasts that have been",
            "saved to the workflow."),
        preview_assays = FALSE,
        # mod_prot_design.R:78; mod_prot_design_builder_action_helpers.R:7
        testids = c(import_existing = "prot-design-import-existing",
            replicate_start = "prot-design-replicate-start"),
        # mod_prot_design_builder_state_helpers.R:109, :122; mod_prot_design_builder_display_helpers.R
        # :403, :405; mod_prot_design_builder_action_helpers.R:4 (all at 3c657c14)
        builder_texts = c(
            # KIT-351 (DRAFT): shown when Save Design is pressed, before the protein annotation (minutes) has run.
            save_success = paste("Saving the design. If protein annotations need to be fetched from UniProt,",
                "this can take several minutes."),
            no_assignment = paste("No samples have been assigned to groups. Please assign metadata",
                "before saving."),
            contrast_group_prefix = paste0("Note: Contrasts will use 'group' prefix (e.g., ",
                "groupGA_Control-groupGA_Elevated)\nbased on current formula: ~ 0 + group"),
            contrast_as_is = "Note: Contrasts will use group names as-is (e.g., GA_Control-GA_Elevated)",
            replicate_suffix = "selected runs:"))
}

# ------------------------------------------------------------------------------------------------
# Lipidomics.
# ------------------------------------------------------------------------------------------------

#' The lipidomics configuration (mod_lipidomics.R; the readers utils_workflow_lipid_declarations.R
#' :120, :123).
#' @noRd
omicGuiConfigLipidomics <- function() {
    list(shell = omicGuiFeatureShell("lipidomics", "lipid", "Lipidomics", "flask", "LIPIDOMICS",
            " Differential abundance", omicGuiFeatureBus("lipid", "lipid_assay_data")),
        binding = omicGuiFeatureBinding(lipidomicsDeclarationBinding, readLipidWorkflowState,
            readLipidWorkflowMetadata),
        import = omicGuiLipidImport(),
        design = omicGuiLipidDesign(),
        qc = omicGuiLipidQc(),
        norm = omicGuiLipidNorm(),
        da = omicGuiLipidDa(),
        # KIT-107 D9: no enrichment tab.
        enrichment = NULL,
        summary = omicGuiLipidSummary())
}

#' The publication copy of lipid, metab and trx at 5be34ee5 (KIT-108 D1): no gate; the three required artifacts whose
#' failure stops the copy (`classifyLipidSummaryCopyFailures`, mod_lipid_summary_state_helpers.R:211-227, called at
#' mod_lipid_summary_workflow_helpers.R:268-277; metab's mod_metab_summary_observer_helpers.R:147-163, :617-626); the
#' `project_dirs` global looked up with `exists`' default `inherits = TRUE` (mod_lipid_summary_workflow_helpers.R:255;
#' mod_metab_summary_observer_helpers.R:603).
#' @noRd
omicGuiFeatureSummaryCopy <- function() {
    list(gate = NULL, required = c("Contrasts Table", "Design Matrix", "Study Parameters"), inherits = TRUE)
}

#' The lipid Summary & Export tab at 5be34ee5 (mod_lipid_summary*.R; KIT-108 D1): the module id and test ids (the
#' shell's tab; mod_lipid_summary.R:41, :61-134), the placeholder and description (:53, :55), the final state: the first
#' of the six data states, head first, read as ids on a managed session (`readLipidWorkflowIds`,
#' utils_workflow_lipid_declarations.R:130), else `getState` (`collectLipidSummaryWorkflowArgsContext`,
#' mod_lipid_summary_state_helpers.R:312-377, states :322-329, :332, :336-337), the record whenever there is a bus
#' (mod_lipid_summary_workflow_helpers.R:67, :479), the copy (`omicGuiFeatureSummaryCopy`), the integration file and its
#' managed operation, else the final object's RDS in process (:89, :124-132), the template, its directory and its
#' label (:359, :387; mod_lipid_summary_state_helpers.R:7-24), the report flow's order (the template check's progress
#' only when the template is missing, :407-408; a failed retrieval stops the report, :444-446; the record bundle before
#' the success notice, :477-494), no export step and no text of its own. Wired at the W3 merge: `session_state`
#' (`prepareLipidSummarySessionState`, mod_lipid_summary_state_helpers.R:133-209).
#' @noRd
omicGuiLipidSummary <- function() {
    list(module_id = "summary", testid = "lipid", placeholder = "e.g., my_lipidomics_analysis",
        description = "Full lipidomics analysis workflow with normalisation and differential abundance",
        final_state = list(states = c("lipid_correlation_filtered", "lipid_norm_complete", "lipid_ruv_corrected",
            "lipid_normalized", "loaded_for_de", "lipid_qc_complete"), read_ids = readLipidWorkflowIds),
        record_class = NULL,
        copy = omicGuiFeatureSummaryCopy(),
        # KIT-135: the in-process writer writes the RDS as before, then the declared integration input beside it.
        integration = list(filename = "%s_%s_final_s4.RDS", operation = "lipid_integration_export", write = lipidSummaryIntegrationWrite,
            requires = NULL),
        report = list(dir = "lipidomics", template = "lipidomics_report.rmd", label = "Lipidomics", status = NULL,
            render_after_failed_template = FALSE, checking_progress_always = FALSE, record_after_success = FALSE),
        export_steps = list(),
        texts = character(),
        session_state = prepareLipidSummarySessionState)
}

#' The lipid DA tab at b75561de (the shared values are `omicGuiFeatureDa`'s). The columns
#' (mod_lipid_da_results_helpers.R:106), the summary's noun and label (:6-7), the nouns (mod_lipid_da_ui.R:195,
#' :222, :301; mod_lipid_da_display_helpers.R:239), the table filter where only "All" means every assay
#' (mod_lipid_da_results_helpers.R:20, :117), the static volcano and heatmap kernels (mod_lipid_da_display_helpers.R:
#' 121-140, :158, :173) and the heatmap's save prefix (mod_lipid_da_export_helpers.R:74), the in-process reference DA
#' (mod_lipid_da_analysis_helpers.R:218), the source and its no-data text (:34-36), the session file and assay check:
#' a set comparison, for a lipidomics session only (mod_lipid_da_session_helpers.R:56-64, :227), the preflight after
#' the running notice (mod_lipid_da_analysis_helpers.R:139-157), the download's stem (mod_lipid_da_results_helpers.R:
#' 173-193). The preflight (`validateLipidDaAnalysisPreflight`, mod_lipid_da_analysis_helpers.R:84) moved
#' to the core at KIT-106 W2 (func_omics_design_shared.R) and is wired.
#' @noRd
omicGuiLipidDa <- function() {
    da <- omicGuiFeatureDa("lipid", list(
        columns = list(id = "lipid_id", label = "lipid_name", fold_change = "logFC", pvalue = "raw_pvalue",
            significance = "fdr_qvalue"),
        # KIT-172: the count of rows not tested because a compared group has no observed value.
        summary = list(noun = "lipids", significance_label = "Q", not_tested = TRUE),
        nouns = c(top_n = "Top N Lipids:", scaling = "Row (lipid) scaling", labels = "Show Lipid Labels", cluster = "lipids"),
        table_filter = "all_only",
        static_volcano = generateLipidDAVolcanoStatic,
        heatmap = list(kernel = generateLipidDAHeatmap, labels_argument = "show_lipid_names", save_prefix = "lipid_"),
        run_in_process = runLipidReferenceDaAnalysis,
        source = list(read_metadata = readLipidWorkflowMetadata, class = "LipidomicsAssayData",
            no_data = "No lipidomics data loaded. Import your data first, or load a filtered session saved earlier."),
        session_load = list(file = "lipid_filtered_session_data_latest.rds", register = registerOmicsDaSessionChooser,
            chooser = "omicsDaSessionChooser", assay_rule = "setequal",
            assay_omic_type = "lipidomics",
            assay_message = "Loaded lipid session assay_names do not match S4 lipid_data assays: session [%s], S4 [%s]",
            # Checked before the session is adopted, as metab's: a refused file leaves the open analysis as it was.
            assay_check_first = TRUE),
        preflight_first = FALSE,
        download = "lipidomics_da_results_"))
    # KIT-106 W2 moved the preflight to the core (func_omics_design_shared.R); wired at the W2 merge.
    da$preflight <- validateLipidDaAnalysisPreflight
    da
}

#' The lipid normalisation tab (mod_lipid_norm_*.R at 9a98e765; the shared values are
#' `omicGuiFeatureNorm`'s). The RUV noun (mod_lipid_norm_ui_helpers.R:187, :194) and the test ids
#' (:84, :103, :234, :259). The export: the `lipid_` files (mod_lipid_norm_workflow_helpers.R:412-416,
#' :576), the `lipid_counts` field (:382) and the per-assay sample count of design samples among the
#' columns (:336-346; P-18). The ITSD selection table: buildLipidItsdSelectionTable
#' (func_lipid_norm_support_helpers.R:19), as the tab calls it (mod_lipid_norm_observer_helpers.R:181,
#' mod_lipid_norm_workflow_helpers.R:212). D7: skip-correlation sets the flags before the store commit
#' (mod_lipid_norm_workflow_helpers.R:633-639); the managed final PCA's placeholders are sizes 5 and 4
#' (mod_lipid_norm_support_helpers.R:350-351). KIT-105 W5 (D7, at f8d4c5fc): the export's progress shows the
#' gathering and the completion steps only, and the summary carries the session's export time
#' (mod_lipid_norm_workflow_helpers.R:469, :568-577); a failed managed correlation is logged, not notified (:738-743).
#' @noRd
omicGuiLipidNorm <- function() {
    omicGuiFeatureNorm("lipid", "Lipids",
        export = list(restore = restoreOmicsNormTabState, prefix = "lipid_", counts_field = "lipid_counts", samples = "design",
            progress = list(gather = "Gathering data and publishing outputs...", complete = "Export complete", steps = FALSE),
            summary_time = "session"),
        itsd_table = function(assay_data, id_col, annotation_cols, ...) {
            buildLipidItsdSelectionTable(assay_data = assay_data, lipid_id_col = id_col, annotation_cols = annotation_cols, ...)
        },
        skip_correlation_flags = "before_commit", final_pca = list(preparing_size = 5, error_size = 4),
        managed_correlation_notify = TRUE)
}

#' The lipid QC tab (mod_lipid_qc*.R at b423b764). `itsd` holds the inline analysis's entries
#' (mod_lipid_qc_itsd.R): the name columns tried after the id and annotation columns (:257-263), the
#' metrics kernel with its id-column argument (:282-287), the quant getter (:305) and the refusal's
#' tip (:337).
#' @noRd
omicGuiLipidQc <- function() {
    list(title = "Lipid Quality Control & Filtering", # mod_lipid_qc.R:45
        tabset_id = "lipid_qc_tabs", # mod_lipid_qc.R:120
        groups = omicGuiFeatureQcGroups("LIPIDOMICS"),
        # Started on the trigger or when the state's class is the binding's (mod_lipid_qc.R:129-159).
        auto_init = TRUE, complete_state = NULL,
        # mod_lipid_qc_intensity_server_helpers.R:142; mod_lipid_qc_s4.R:450 (func_lipid_qc.R:134)
        filtering_figure = updateLipidFiltering,
        itsd = list(name_columns = c("Lipid name", "Name", "lipid"),
            metrics = function(assay_data, is_pattern, id_col, sample_id_col, ...) {
                getLipidInternalStandardMetrics(assay_data = assay_data, is_pattern = is_pattern,
                    lipid_id_col = id_col, sample_id_col = sample_id_col, ...)
            },
            quant = getLipidQuantData,
            tip = "Tip: Check if your data has a column with lipid names (e.g., 'Lipid name')"),
        # Any zero-row assay is refused (mod_lipid_qc_s4.R:365); normalisation opens (:420-436); a
        # per-assay table (:75-79).
        finalize_zero_rows = TRUE, finalize_opens_norm = TRUE, finalize_per_assay = TRUE,
        # D11 (KIT-104 W5, the shared finalise's first consumer): the shared alignment with lipid's
        # arguments (mod_lipid_qc_s4.R:374-394 at b423b764).
        finalize_alignment = function(shell) omicsQcFinalizeAlignment(shell, "lipidomics"),
        texts = omicGuiFeatureQcTexts("lipid", "LipidomicsAssayData"),
        # mod_lipid_qc_intensity_server_helpers.R:151; mod_lipid_qc_duplicates_server_helpers.R:373,
        # :415; mod_lipid_qc_itsd.R:223
        notification_ids = c(intensity = "lipid_intensity_filter_working",
            duplicates = "lipid_dup_resolve_working", itsd = "is_analysis_working"))
}

#' The lipid design tab (mod_lipid_design_*.R at 3c657c14). `validate` is the core's save preflight
#' (`validateOmicsDesignSave`, as `validateLipidDesignDaPreflight` was called) and `build_object` the
#' core's object (`lipidDesignObject`, the inline `createLipidomicsAssayData` call), KIT-103 W2.
#' @noRd
omicGuiLipidDesign <- function() {
    c(omicGuiFeatureDesign("lipid", "lipidomics", "lipidomics", "lipid_id_col"), list(
        # mod_lipid_design_ui.R:39
        help = paste("Use the tools below to define your experimental groups and contrasts for",
            "differential analysis. All assays (Pos/Neg modes) share the same design matrix."),
        # mod_lipid_design_builder_server.R:43; mod_lipid_design_builder_state_helpers.R:298, :395
        run_order = gtools::mixedsort, run_order_rule = "mixedsort", group_levels = NULL,
        # utils_workflow_lipid_declarations.R:211; mod_lipid_design_builder_helpers.R:175-183
        record_provenance = recordLipidDesignProvenance, state_name = "lipid_raw_data_s4",
        state_description = "Initial LipidomicsAssayData S4 object created after design matrix",
        validate = function(results, columnMapping) {
            validateOmicsDesignSave(results, columnMapping, "lipidomics")
        },
        build_object = lipidDesignObject,
        # mod_lipid_design_ui.R:42-49; the builder's removed runs are not returned
        # (mod_lipid_design_builder_server.R:180-183)
        record_excluded_runs = FALSE, multi_assay_banner = TRUE,
        # mod_lipid_design_import_helpers.R:230, :388 (func_lipid_qc.R:134), :293-305, :383
        design_import = omicGuiFeatureDesignImport(c("Lipid name", "Lipid.name", "Name", "name"),
            updateLipidFiltering, preflight = TRUE, class = "LipidomicsAssayData",
            record_design_file = TRUE, check_files_first = FALSE, preflight_contrasts = TRUE)))
}

#' The lipid panel (the provenance abbreviations are the file header's).
#' @noRd
omicGuiLipidImport <- function() {
    c(omicGuiLipidColumnIds(), list(source_panel = "feature_table",
        # ui:359, :87
        title = "Lipidomics Data Import", format_heading = "Step 1: Select Vendor Format",
        # ui:77-84, :93
        formats = c("MS-DIAL" = "msdial", "Progenesis QI" = "progenesis", "XCMS" = "xcms",
            "Compound Discoverer" = "compound_discoverer", "LipidSearch" = "lipidsearch",
            "Other/Custom" = "custom"),
        default_format = "msdial",
        # selection:23
        detect = detectLipidomicsFormat,
        # The core's preview and import (utils_workflow_omics_import.R).
        preview = previewOmicsImport, process = importOmicsTables,
        # ui:100, :105, :168, :189, :191, :210, :233
        help = "Import one or more assay files (e.g., LCMS_Pos, LCMS_Neg, GCMS)",
        assay_name = "LCMS_Pos", id_label = "Lipid ID Column", id_custom_label = "Lipid ID Column",
        id_custom_placeholder = "e.g., Compound_ID", annotation_label = "Annotation Column",
        annotation_custom_placeholder = "e.g., Lipid_Name",
        # ui:113-125. The reader per detected format (processing:395-406; the preview,
        # selection:39-43); the second assay's reader is given the id and annotation columns
        # (processing:408-425).
        second_assay = TRUE,
        readers = list(default = importLipidMSDIALData, lipidsearch = importLipidSearchData),
        second_assay_columns = TRUE,
        # processing:470-472; ui:255-285 (in order); output:5
        id_mapping_key = "lipid_id_col",
        aux_inputs = c("exclude_norm", "sanitize_names", "is_pattern", "negative_handling"),
        validate_mapping = validateLipidColumnMapping,
        # ui:96, :110-111, :123-124, :171, :213, :271, :283, :336
        testids = c(vendor_format = "lipid-import-vendor-format",
            assay1_name = "lipid-import-assay1-name", assay1_file = "lipid-import-assay1-file",
            assay2_name = "lipid-import-assay2-name", assay2_file = "lipid-import-assay2-file",
            id_col = "lipid-import-lipid-id-col", annotation_col = "lipid-import-annotation-col",
            sanitize_names = "lipid-import-sanitize", is_pattern = "lipid-import-is-pattern",
            process = "lipid-import-process"),
        status_modes = omicGuiFeatureStatusModes(),
        # processing:5-13, :153
        format_labels = c(msdial = "MS-DIAL", lipidsearch = "LipidSearch",
            progenesis = "Progenesis QI", xcms = "XCMS",
            compound_discoverer = "Compound Discoverer", trx_counts = "Count table"),
        validation_noun = "Lipids",
        assay_names = omicGuiLipidAssayNames(),
        # processing:646, :683, :561, :296, :721
        notification_id = "lipid_import_working", refusal_prefix = "Invalid lipidomics import",
        summary_file = "lipidomics_import_summary.tsv", count_key = "n_lipids",
        success_text = "Data imported successfully!"))
}

# ------------------------------------------------------------------------------------------------
# Metabolomics.
# ------------------------------------------------------------------------------------------------

#' The metabolomics configuration (mod_metabolomics.R; the readers
#' utils_workflow_metab_declarations.R:111, :114).
#' @noRd
omicGuiConfigMetabolomics <- function() {
    list(shell = omicGuiFeatureShell("metabolomics", "metab", "Metabolomics", "flask",
            "METABOLOMICS", " Differential abundance",
            omicGuiFeatureBus("metabolite", "metabolite_assay_data")),
        binding = omicGuiFeatureBinding(metabolomicsDeclarationBinding, readMetabWorkflowState,
            readMetabWorkflowMetadata),
        import = omicGuiMetabImport(),
        design = omicGuiMetabDesign(),
        qc = omicGuiMetabQc(),
        norm = omicGuiMetabNorm(),
        da = omicGuiMetabDa(),
        # KIT-107 D9: no enrichment tab.
        enrichment = NULL,
        summary = omicGuiMetabSummary())
}

#' The metab Summary & Export tab at 5be34ee5 (mod_metab_summary*.R; KIT-108 D1): the module id and test ids (the
#' shell's tab; mod_metab_summary.R:57, :70, :88, :96, :130), the placeholder and description (:49, :51), the final
#' state: the first of the six data states, head first, read as ids on a managed session (`readMetabWorkflowIds`,
#' utils_workflow_metab_declarations.R:124), else `getState` (mod_metab_summary_observer_helpers.R:310-328), the record
#' whenever there is a bus (:395, :885), the copy (`omicGuiFeatureSummaryCopy`), the integration file and its managed
#' operation, else the final object's RDS in process (:420-425, :459-467), the template, its directory and its label
#' (:757, :784; mod_metab_summary_server_helpers.R:1-27), the report flow's order (the template check's progress only
#' when the template is missing, :769-773; after a failed retrieval the report still renders, :819-846; the record bundle
#' before the success notice, :883-900), no export step and no text of its own. Wired at the W3 merge:
#' `session_state` (`prepareMetabSummarySessionState`, mod_metab_summary_observer_helpers.R:70-145).
#' @noRd
omicGuiMetabSummary <- function() {
    list(module_id = "summary", testid = "metab", placeholder = "e.g., my_metabolomics_analysis",
        description = "Full metabolomics analysis workflow with normalisation and differential abundance",
        final_state = list(states = c("metab_correlation_filtered", "metab_norm_complete", "metab_ruv_corrected",
            "metab_normalized", "loaded_for_de", "metab_qc_complete"), read_ids = readMetabWorkflowIds),
        record_class = NULL,
        copy = omicGuiFeatureSummaryCopy(),
        # KIT-135: the in-process writer writes the RDS as before, then the declared integration input beside it.
        integration = list(filename = "%s_%s_final_s4.RDS", operation = "metab_integration_export", write = metabSummaryIntegrationWrite,
            requires = NULL),
        report = list(dir = "metabolomics", template = "metabolomics_report.rmd", label = "Metabolomics", status = NULL,
            render_after_failed_template = TRUE, checking_progress_always = FALSE, record_after_success = FALSE),
        export_steps = list(),
        texts = character(),
        session_state = prepareMetabSummarySessionState)
}

#' The metab DA tab at b75561de (the shared values are `omicGuiFeatureDa`'s). The columns
#' (mod_metab_da_display_helpers.R:131-143), the summary's noun and label (:93-99), the nouns (mod_metab_da.R:222,
#' :249, :328; mod_metab_da_display_helpers.R:224), the table filter where "All" and "Combined" mean every assay and a
#' missing `comparison` or `friendly_name` column matches nothing (:13-29), the static volcano and heatmap kernels
#' (:423-440, :480, :491). In mod_metab_da_observer_helpers.R: the heatmap's save prefix (:37), the in-process
#' reference DA (:739), the source and its no-data text (:303, :309, :337), the session file and assay check, in
#' order (:448, :789-803), the preflight before the running notice (:306-382, :384-424; `validateMetabDesignDaPreflight`,
#' func_omics_design_shared.R:788) and the download's stem (:264).
#' @noRd
omicGuiMetabDa <- function() {
    da <- omicGuiFeatureDa("metab", list(
        columns = list(id = "metabolite_id", label = "metabolite_name", fold_change = "logFC", pvalue = "raw_pvalue",
            significance = "fdr_qvalue"),
        # KIT-172: the count of rows not tested because a compared group has no observed value.
        summary = list(noun = "metabolites", significance_label = "Q", not_tested = TRUE),
        nouns = c(top_n = "Top N Metabolites:", scaling = "Row (metabolite) scaling", labels = "Show Metabolite Labels",
            cluster = "metabolites"),
        table_filter = "all_or_combined",
        static_volcano = generateMetabDAVolcanoStatic,
        heatmap = list(kernel = generateMetabDAHeatmap, labels_argument = "show_metabolite_names", save_prefix = "metab_"),
        run_in_process = runMetabReferenceDaAnalysis,
        source = list(read_metadata = readMetabWorkflowMetadata, class = "MetaboliteAssayData",
            no_data = "No metabolomics data loaded. Import your data first, or load a filtered session saved earlier."),
        session_load = list(file = "metab_filtered_session_data_latest.rds", register = registerOmicsDaSessionChooser,
            chooser = "omicsDaSessionChooser", assay_rule = "identical",
            assay_message = "Session assay_names do not match current_s4_object assays: session=%s; object=%s",
            # KIT-106 W2 (D7, from W1's captures): the assays are checked before the session is adopted (lipid too).
            assay_check_first = TRUE),
        preflight_first = TRUE,
        download = "metabolomics_da_results_"))
    # KIT-106 W4: the frame calls the preflight with the state read for the run, the contrasts and the formula
    # (`omicDaPreflight`, mod_omic_da.R); metab's validator takes the state's design and assays, and is not called without
    # a formula (mod_metab_da_observer_helpers.R:351-362 at fe97aac1). It is looked up by name when it runs.
    da$preflight <- function(currentS4, contrastsTbl, formulaString) {
        if (is.null(formulaString)) return(list(valid = TRUE))
        preflight <- validateMetabDesignDaPreflight(designMatrix = currentS4@design_matrix, assayList = currentS4@metabolite_data,
            contrastsTbl = contrastsTbl, formulaString = formulaString, sampleIdCol = currentS4@sample_id,
            groupCol = currentS4@group_id, requireContrasts = TRUE,
            # G2-05: a numeric identifier column is not a sample column.
            columnMapping = list(metabolite_id_col = currentS4@metabolite_id_column, annotation_col = currentS4@annotation_id_column))
        # a sample without a value in a column of the formula: said before Run, as lipidomics says it
        values <- omicsDaDesignValuesRefusal(omicsOrdinaryRows(currentS4@design_matrix), formulaString,
            currentS4@metabolite_data, currentS4@sample_id)
        if (!is.null(values)) {
            preflight$valid <- FALSE
            preflight$errors <- c(preflight$errors, values)
        }
        preflight
    }
    da
}

#' The metab normalisation tab (mod_metab_norm*.R at 9a98e765; the shared values are
#' `omicGuiFeatureNorm`'s, written by hand in mod_metab_norm_ui.R:25-658). The RUV noun
#' (mod_metab_norm_ui.R:209, :216) and the test ids (:106, :125, :256, :281). The export: the
#' `metab_` files (mod_metab_norm_session_helpers.R:181, :576, :757), the `metabolite_counts` field
#' (:538) and the per-assay sample count of the columns less the id and annotation columns (:480-497;
#' P-18). The ITSD selection table: buildItsdSelectionTable (func_metab_norm_support_helpers.R:111),
#' as the tab calls it (resolveMetabNormManualItsdFeatureIds, mod_metab_norm_pipeline_helpers.R:177).
#' D7: skip-correlation sets the flags after the store commit (mod_metab_norm_session_helpers.R:349-361,
#' :427-436); the managed final PCA's placeholders are both size 5 (mod_metab_norm_render_helpers.R:420-422).
#' KIT-105 W5 (D7, at 037bc246): the export's progress shows the gathering step and then each of the saver's files,
#' with no completion step, and the summary carries the time it is written (mod_metab_norm_session_helpers.R:566, :580,
#' :672, :720-749); a failed managed correlation is also notified as an error (:15-21, :91-94).
#' @noRd
omicGuiMetabNorm <- function() {
    omicGuiFeatureNorm("metab", "Metabolites",
        export = list(restore = restoreOmicsNormTabState, prefix = "metab_", counts_field = "metabolite_counts", samples = "design",
            progress = list(gather = "Gathering data...", complete = character(0), steps = TRUE), summary_time = "written"),
        itsd_table = function(assay_data, id_col, annotation_cols, ...) {
            buildItsdSelectionTable(assay_data = assay_data, metabolite_id_col = id_col, annotation_cols = annotation_cols, ...)
        },
        skip_correlation_flags = "after_commit", final_pca = list(preparing_size = 5, error_size = 5),
        managed_correlation_notify = TRUE)
}

#' The metab QC tab (mod_metab_qc*.R at b423b764). `itsd` holds `analyzeMetabQcItsdData`'s entries
#' (mod_metab_qc_itsd.R): the name columns (`metabQcItsdColumns`, :36-44), the metrics kernel with
#' its id-column argument (:102-107), the quant getter (:125) and the refusal's tip (:157).
#' @noRd
omicGuiMetabQc <- function() {
    list(title = "Metabolite Quality Control & Filtering", # mod_metab_qc.R:44
        tabset_id = "metab_qc_tabs", # mod_metab_qc.R:116
        groups = omicGuiFeatureQcGroups("METABOLOMICS"),
        # Started on the trigger or when the state's class is the binding's (mod_metab_qc.R:125-167).
        auto_init = TRUE, complete_state = NULL,
        # mod_metab_qc_intensity.R:206; mod_metab_qc_s4_server_helpers.R:398 (func_metab_qc.R:268)
        filtering_figure = updateMetaboliteFiltering,
        itsd = list(name_columns = c("Metabolite name", "Name", "metabolite"),
            metrics = function(assay_data, is_pattern, id_col, sample_id_col, ...) {
                getInternalStandardMetrics(assay_data = assay_data, is_pattern = is_pattern,
                    metabolite_id_col = id_col, sample_id_col = sample_id_col, ...)
            },
            quant = getMetaboliteQuantData,
            tip = "Tip: Check if your data has a column with metabolite names (e.g., 'Metabolite name')"),
        # Only an empty assay list is refused (mod_metab_qc_s4_server_helpers.R:335-339); only
        # `quality_control` is set (:368-378); a per-assay table (mod_metab_qc_s4.R:73-77).
        finalize_zero_rows = FALSE, finalize_opens_norm = FALSE, finalize_per_assay = TRUE,
        # D11, the parity check (KIT-104 W6): the shared alignment with lipid's arguments; today's
        # metab finalise checked the class, the assay list and the design rows only
        # (mod_metab_qc_s4_server_helpers.R:320-350 at 827f2328).
        finalize_alignment = function(shell) omicsQcFinalizeAlignment(shell, "metabolomics"),
        texts = omicGuiFeatureQcTexts("metabolite", "MetaboliteAssayData"),
        # mod_metab_qc_intensity.R:365; mod_metab_qc_duplicates_server_helpers.R:418;
        # mod_metab_qc_itsd.R:402
        notification_ids = c(intensity = "metab_intensity_filter_working",
            duplicates = "metab_dup_resolve_working", itsd = "is_analysis_working"))
}

#' The metab design tab (mod_metab_design*.R at 3c657c14). `validate` is the core's save preflight
#' (`validateOmicsDesignSave`, as `validateMetabDesignDaPreflight` was called) and `build_object` the
#' core's object (`metabDesignObject`, the inline `createMetaboliteAssayData` call), KIT-103 W2.
#' @noRd
omicGuiMetabDesign <- function() {
    c(omicGuiFeatureDesign("metab", "metabolomics", "metabolomics", "metabolite_id_col"), list(
        # mod_metab_design.R:59
        help = paste("Use the tools below to define your experimental groups and contrasts for",
            "differential analysis. All assays (Pos/Neg modes) share the same design matrix."),
        # mod_metab_design_builder_server.R:237
        run_order = gtools::mixedsort, run_order_rule = "mixedsort", group_levels = NULL,
        # utils_workflow_metab_declarations.R:193; mod_metab_design.R:341-351
        record_provenance = recordMetabDesignProvenance, state_name = "metab_raw_data_s4",
        state_description = "Initial MetaboliteAssayData S4 object created after design matrix",
        validate = function(results, columnMapping) {
            validateOmicsDesignSave(results, columnMapping, "metabolomics")
        },
        build_object = metabDesignObject,
        # mod_metab_design.R:62-68
        record_excluded_runs = FALSE, multi_assay_banner = TRUE,
        # mod_metab_design_import_helpers.R:250, :433 (func_metab_qc.R:268), :424; the import ran
        # no DA preflight until P-11 (GUI audit R4): it now refuses an invalid design as lipid's does,
        # and keeps the file's contrasts
        design_import = omicGuiFeatureDesignImport(c("Metabolite name", "Metabolite.name", "Name",
            "name"), updateMetaboliteFiltering, preflight = TRUE, class = "MetaboliteAssayData",
            record_design_file = TRUE, check_files_first = TRUE, preflight_contrasts = FALSE)))
}

#' The metab panel (the provenance abbreviations are the file header's). Its ids, labels and
#' messages stay metab's; its layout is the shared panel's (KIT-102 contract).
#' @noRd
omicGuiMetabImport <- function() {
    list(source_panel = "feature_table",
        # ui:26, :31
        title = "Metabolomics Data Import", format_heading = "Step 1: Select Vendor Format",
        # ui:36-43
        formats = c("MS-DIAL" = "msdial", "Progenesis QI" = "progenesis", "XCMS" = "xcms",
            "Compound Discoverer" = "compound_discoverer", "Other/Custom" = "custom"),
        default_format = "msdial",
        # processing:323
        detect = detectMetabolomicsFormat,
        # The core's preview and import (utils_workflow_omics_import.R).
        preview = previewOmicsImport, process = importOmicsTables,
        # ui:50, :62, :176, :195, :197, :215, :236
        help = "Import one or more assay files (e.g., LCMS_Pos, LCMS_Neg, GCMS)",
        assay_name = "LCMS_Pos", id_label = "Metabolite ID Column",
        id_custom_label = "Metabolite ID Column", id_custom_placeholder = "e.g., Compound_ID",
        annotation_label = "Annotation Column",
        annotation_custom_placeholder = "e.g., Metabolite_Name",
        # ui:95-137. Every format is read with the MS-DIAL reader (processing:19, :36; the preview,
        # :324-325); the second assay's reader is given the file only.
        second_assay = TRUE,
        readers = list(default = importMetabMSDIALData, metabolights_maf = importMetabolightsMafData),
        second_assay_columns = FALSE,
        # processing:69; ui:259-273 (in order); display:231
        id_mapping_key = "metabolite_id_col", aux_inputs = c("is_pattern", "sanitize_names", "negative_handling"),
        validate_mapping = validateMetabColumnMapping,
        # ui:175, :194, :182, :202
        inputs = c(id_col = "metabolite_id_col", id_col_custom = "metabolite_id_col_custom"),
        outputs = c(id_status = "metabolite_id_status",
            id_status_custom = "metabolite_id_status_custom"),
        # ui:46, :64, :70, :108, :114, :318
        testids = c(vendor_format = "metab-import-vendor-format",
            assay1_name = "metab-import-assay1-name", assay1_file = "metab-import-assay1-file",
            assay2_name = "metab-import-assay2-name", assay2_file = "metab-import-assay2-file",
            process = "metab-import-process"),
        status_modes = omicGuiFeatureStatusModes(),
        # display:46-52, :264
        format_labels = c(msdial = "MS-DIAL", progenesis = "Progenesis QI", xcms = "XCMS",
            compound_discoverer = "Compound Discoverer", metabolights_maf = "Metabolite table with an internal-standard flag column"),
        validation_noun = "Metabolites",
        # A second assay counts only with both a file and a name (processing:24-29); the path rule
        # runs in the validation (:137-138) and the duplicate message lists the names (:29).
        assay_names = list(rule = "skip_incomplete", path_pattern = "[/\\\\\r\n\t]",
            messages = c(required = "Metabolomics import requires non-empty assay names.",
                pair = "Second metabolomics assay requires both a file and an assay name",
                path = "Assay names must not contain path separators or control characters.",
                duplicate = "Duplicate metabolomics assay names are not allowed: ")),
        # processing:557, :588, :270, :79, :435
        notification_id = "metab_import_working", refusal_prefix = "Invalid metabolomics import",
        summary_file = "metabolomics_import_summary.tsv", count_key = "n_metabolites",
        success_text = "Data imported successfully!")
}

# ------------------------------------------------------------------------------------------------
# Transcriptomics.
# ------------------------------------------------------------------------------------------------

#' The transcriptomics configuration: the transcriptomics profile's fields at c1041c56
#' (mod_transcriptomics.R:32-49; KIT-102 W5 removed the import-only ones) and the lipid panel's
#' values it rendered under that profile (design 4.12).
#' @noRd
omicGuiConfigTranscriptomics <- function() {
    list(shell = omicGuiFeatureShell("transcriptomics", "trx", "Transcriptomics", "chart-line",
            "TRANSCRIPTOMICS", " Differential expression", omicGuiFeatureBus("transcriptomics")),
        # The metadata reader as the profile's (:48), with the reference the other readers take.
        binding = omicGuiFeatureBinding(transcriptomicsDeclarationBinding, readTrxWorkflowState,
            function(manager, reference = NULL) {
                readWorkflowOmicsMetadata(transcriptomicsDeclarationBinding, manager, reference)
            }),
        import = omicGuiTrxImport(),
        design = omicGuiTrxDesign(),
        qc = omicGuiTrxQc(),
        norm = omicGuiTrxNorm(),
        da = omicGuiTrxDa(),
        # KIT-107 D9: no enrichment tab.
        enrichment = NULL,
        summary = omicGuiTrxSummary())
}

#' The trx Summary & Export tab at 5be34ee5: the lipid tab under the profile's summary entries (KIT-108 D1, D4;
#' the profile's normalisation, DA and summary entries, mod_transcriptomics.R:45-57; the profile, :39-41): the module id and test ids (the
#' shell's tab; the profile's `testid`, :39; mod_lipid_summary.R:41), the placeholder and description (:52-53), the record
#' whenever there is a bus, the copy (`omicGuiFeatureSummaryCopy`), the integration file and its managed operation
#' (:54; mod_lipid_summary_workflow_helpers.R:89, :124-127) gated on the accepted RUVIII export with its message
#' (mod_transcriptomics.R:56; `trxSummaryIntegrationReady`, mod_trx_summary.R:143; mod_lipid_summary_workflow_helpers.R:
#' 119-122), the template, its directory and its label (mod_transcriptomics.R:39; mod_lipid_summary_state_helpers.R:17,
#' :20), lipid's report flow (mod_lipid_summary_workflow_helpers.R:352-534), the RUVIII export step
#' (`omicGuiTrxRuviiiExportStep`) and the save's text before that export
#' (mod_lipid_summary_workflow_helpers.R:121). Wired at the W3 merge: `final_state$context` (`trxSummaryContext`,
#' mod_trx_summary.R:121-126), `integration$write` (`trxSummaryIntegrationWrite`, :136-139) and `session_state` (the
#' lipid payload with `trxSummaryStateObject`, :130-132; mod_lipid_summary_state_helpers.R:158, :168, :172).
#' @noRd
omicGuiTrxSummary <- function() {
    list(module_id = "summary", testid = "trx", placeholder = "e.g., my_transcriptomics_analysis",
        description = "Full transcriptomics analysis workflow with normalisation, differential expression and the RUVIII integration export",
        final_state = list(context = trxSummaryContext),
        record_class = NULL,
        copy = omicGuiFeatureSummaryCopy(),
        integration = list(filename = "transcriptomics_normalized_data.tsv", operation = "trx_integration_export",
            write = trxSummaryIntegrationWrite, requires = trxSummaryIntegrationRequires,
            missing_message = "The integration export needs the RUVIII export: run it in the panel above, then save again."),
        report = list(dir = "transcriptomics", template = "transcriptomics_report.rmd", label = "Transcriptomics",
            status = NULL, render_after_failed_template = FALSE, checking_progress_always = FALSE,
            record_after_success = FALSE),
        export_steps = list(omicGuiTrxRuviiiExportStep()),
        texts = c(integration_not_written = "not written (no integration export yet)"),
        session_state = trxSummarySessionState)
}

#' Trx's RUVIII export at 5be34ee5 as an export step (KIT-108 D4; mod_trx_summary.R:23-117): the panel
#' (`trxSummaryExportUi`, :43-54: title, help text, the choice's output, the button, the status and the figure), the
#' choice (the radio input, its label and default, the unavailable text; `trxSummaryServer`, :99-104), the status's idle
#' text (:110), the figure (`ruviii_before_and_after.png` in `publication_graphs_dir`, :111-115), the managed product
#' and its acceptance on the head (`acceptTrxRuviiiExport`, utils_workflow_trx_declarations.R:411; mod_trx_summary.R:
#' 76-83), the in-process run (`runTrxReferenceRuviiiExport`, utils_workflow_trx_declarations.R:815; mod_trx_summary.R:
#' 88), the publications (:73) and the error notification (:68-71). Wired at the W3 merge: `choice$choices`
#' (`trxRuviiiMChoices`, :25-29), `choice$available` (`trxHeadHasTechnicalReplicates`, :33-40), `parameters`
#' (`trxRuviiiExportParameters`, new: :76-78) and `status$text` (`trxRuviiiStatusText`, :58-61).
#' @noRd
omicGuiTrxRuviiiExportStep <- function() {
    list(id = "ruviii_export", title = "RUVIII Integration Export",
        help = c("Exports a table with the unwanted variation removed. The integration file for combining with other omics needs",
            "it; it is also used for plots and other tools. The differential expression results are not changed by it. The",
            "replicates it uses are the samples of each group, or the design's technical replicates when it has them."),
        choice = list(output = "ruviii_m_ui", input = "ruviii_m_source", label = "Replicates used:",
            selected = "group", unavailable = c("Technical replicates: not available; the design has no technical",
                "replicates."), choices = trxRuviiiMChoices,
            available = trxHeadHasTechnicalReplicates),
        button = list(input = "run_ruviii_export", label = "Run RUVIII Export", testid = "trx-summary-ruviii-export",
            icon = "play", class = "btn-primary"),
        status = list(output = "ruviii_status", idle = "Not run yet.", text = trxRuviiiStatusText),
        figure = list(output = "ruviii_before_after", file = "ruviii_before_and_after.png", dir = "publication_graphs_dir",
            height = "500px", image = c(content_type = "image/png", width = "100%", height = "auto"),
            alt = "RUVIII before and after", alt_idle = "RUVIII export not run yet"),
        operation = "trx_ruviii_export", accept = acceptTrxRuviiiExport, run_reference = runTrxReferenceRuviiiExport,
        parameters = trxRuviiiExportParameters,
        publications = list(list(operation = "trx_qc_figures", parameters = list(stage = "ruviii")),
            list(operation = "trx_composite_figure", parameters = list(figure = "ruviii_before_and_after"))),
        error = list(prefix = "RUVIII export error:", type = "error", duration = 15))
}

#' The trx DA tab at b75561de: lipid's tab under the profile's DA entries (mod_transcriptomics.R:49-53, mod_trx_da.R).
#' No load section (mod_lipid_da_ui.R:60); the heat map tab (P-10); the test ids by the profile's prefix (:11). The model
#' shown in place of the formula input, its text and the realised formula of the managed settings (mod_trx_da.R:24-39;
#' mod_lipid_da_analysis_helpers.R:197); the threshold and display-only fold-change labels (mod_transcriptomics.R:49-50;
#' the binding's `da_fixed`, utils_workflow_trx_declarations.R:722); the columns (mod_transcriptomics.R:51); the
#' summary (mod_trx_da.R:157); one assay, on which the volcano opens (:123); the static volcano (:74-78); the in-process
#' reference DA (mod_transcriptomics.R:53); the source's class and no-data text (mod_trx_da.R:129-130); the texts
#' (:51-54, and lipid's contrasts text); the download's stem (:167). Wired at the KIT-106 W2 merge, after W2 moved them
#' from mod_trx_da.R to utils_workflow_trx_da.R: the model text (`trxDaModelText`), the static volcano (`trxDaStaticVolcano`), the source read (`trxDaReadMetadata`), the
#' contrast entries (`trxDaContrastEntries`, `trxDaContrastEntry`) and the export report (`trxDaExport`).
#' @noRd
omicGuiTrxDa <- function() {
    list(module_id = "de", status_key = "differential_analysis", ruv_omic = "transcriptomics",
        test_choice = TRUE, # KIT-407 (VAL-925): the selector of the test beside the default
        testids = c(load_session = "trx-da-load-session", run = "trx-da-run", download = "trx-da-download",
            results_tabs = "trx-da-results-tabs"),
        # VAL-1254 (P-1): the session load of the other omics; the file is the native session archive.
        session_load = list(handler = loadTrxDaSession, register = registerTrxDaSessionChooser,
            chooser = "trxDaSessionChooser",
            help = "Only needed to continue an analysis you saved earlier."),
        model = list(editable = FALSE, heading = "Model", output = "formula_display",
            # KIT-407: the first help sentence names the chosen test (DRAFT WORDING FOR THE OWNER).
            help = c("Each gene's counts are compared between your groups with the test you choose (the app pre-selects one for your design and says why), and the",
                "false discovery rate is adjusted by the Benjamini-Hochberg method. The model has one average per group, plus the",
                "unwanted factors from the normalisation when it added them, and the batch when your design adjusts for one.",
                "No test is applied to the size of the fold change."),
            formula = trxRealisedFormula, fitted = trxDaFittedFormula, text = trxDaModelText),
        threshold = list(label = "FDR (BH) threshold:", value = 0.05, min = 0.001, max = 0.2, step = 0.005),
        lfc = list(label = "Fold-change line (display only; no test):", value = 0, min = 0, max = 2, step = 0.1,
            tested = FALSE),
        columns = list(id = "GeneID", label = "GeneName", fold_change = "logFC", pvalue = "PValue", significance = "FDR",
            significance_label = "FDR (BH)"),
        summary = list(noun = "genes", significance_label = "FDR (BH)"),
        nouns = c(top_n = "Top N Genes:", scaling = "Row (gene) scaling", labels = "Show Gene Labels", cluster = "genes"),
        tabs = c(volcano = "Volcano Plot", heatmap = "Heatmap", table = "Results Table"),
        assays = "single", table_filter = "all_only",
        views = list(static_volcano = list(output = "volcano_static", plot = trxDaStaticVolcano, show_labels = TRUE,
            n_labels = 15),
            # P-10: the shared heat map tab; saved with 'Save Heatmap' only, as proteomics' (`save_note` FALSE).
            heatmap = list(kernel = generateTrxDAHeatmap, labels_argument = "show_gene_names",
                tree_cut = list(default = "none", n_clusters = 4, cut_height = 10, min_cluster_size = 5),
                save_prefix = "trx_", save_note = FALSE, note = trxDaHeatmapValuesNote()),
            table = list(significance = "significant", max_rows = 1000)),
        contrast_entries = trxDaContrastEntries, contrast_entry = trxDaContrastEntry,
        run = list(managed = runWorkflowOmicsManagedDa, in_process = runTrxReferenceDaAnalysis,
            export_report = trxDaExport),
        source = list(class = "TranscriptomicsAssayData", read_metadata = trxDaReadMetadata,
            no_data = "Run the normalisation first: the differential analysis runs on the normalised data."),
        preflight_first = FALSE,
        texts = c(title = "Differential expression", run_button = "Run differential expression",
            status_ready = paste("Ready. Press 'Run differential expression' to test {tested}. The test uses your filtered read",
                "counts and allows for sequencing depth (TMM factors)."),
            status_waiting = "Not ready: run the normalisation first.",
            contrasts_none = "No contrasts defined.\nDefine contrasts in the design tab."),
        download = list(stem = "transcriptomics_da_results_", extension = "csv"))
}

#' The trx normalisation tab (KIT-110): `trxNormOptionsPanel`, `mod_trx_norm_server` and the profile's
#' `norm_*` fields at 38d9d25e (mod_trx_norm.R:25-53, :215-235; mod_transcriptomics.R:48-52), as values. The options:
#' TMM and logCPM (mod_trx_norm.R:40-41); the RUV grid, its modes and default (:43-44) and its inputs' values
#' (:28-31, :35-36); the actions with the reset's test id (:48-52). The profile's tabs, captions and RUV texts, one
#' assay row (mod_transcriptomics.R:48-52; mod_lipid_norm_ui.R:26 at 38d9d25e). The run and reset are trx's own
#' handlers (D4; the core's, utils_workflow_trx_norm.R, from mod_trx_norm.R:57-64, :130-187, :191-207). The stage grid:
#' the one count table (mod_trx_norm.R:219), the file stem `trx` and the stage prefixes (:222-223), and the
#' registrars' default of two assay rows (:221-224, P-21). No pre-QC on tab entry: the shell calls trx's server
#' without `selected_tab` (mod_omic_workflow.R:214). No ITSD or correlation-filter tab (D7); the session export is the panel below (VAL-1254).
#' @noRd
omicGuiTrxNorm <- function() {
    list(module_id = "norm",
        panels = list(tmm_logcpm = list(),
            ruv_grid = list(modes = c("Automatic" = "automatic", "Manual (advanced users)" = "manual"),
                default = "automatic", percentage_min = 5, percentage_max = 30, percentage_step = 5, k_penalty_weight = 0.05,
                percentage = 10, k = 2),
            actions = list(),
            # VAL-1254 (P-1): the session export of the other omics, at the same place.
            export = list(button = "export_session", label = "Export Normalised Data")),
        plot_tabs = c("ruv", "pca", "rle", "correlation", "log"),
        # P-10: the tab shows the correlation only; RNA has no correlation filter (DRAFT wording for the owner).
        correlation_help = paste("Pearson correlation between every two samples of the same group (pooled and quality control",
            "samples left out), on the log2 counts per million (logCPM) of each step: raw, after TMM, and after the RUV step",
            "(the table 'ruv_normalised_log_values.tsv', or 'normalised_log_values.tsv' when no RUV was applied).",
            "No sample is removed by this figure."),
        stage_labels = c("Raw logCPM", "TMM logCPM", "With RUV factors in the model"), assay_slots = 1L,
        ruv_heading = "RUVs Control Selection (canonical correlation)",
        # KIT-339 (T04): DRAFT wording (the owner sets the final text; recorded in the ticket). One sentence per option.
        ruv_help = paste("Which genes estimate the unwanted variation depends on the option chosen above. 'Estimate from all",
            "genes' (within your groups or within your technical replicates) uses every gene and picks no control genes.",
            "'Estimate from your own list of control genes' uses only the genes you listed. 'Estimate from control genes chosen",
            "from the data' uses the genes that changed least between your groups in a first test. The approach of earlier",
            "versions also uses the genes that differ least between the groups in a first test (the CCA panels and the grid of",
            "percentages belong to it)."),
        run = list(managed = runTrxNormManaged, in_process = runTrxNormInProcess, settings = trxNormGridParameters,
            handler = runTrxNormalisation),
        reset = resetTrxNormalisation,
        export = list(handler = exportTrxNormSession, restore = restoreTrxNormTabState),
        pre_qc_on_entry = FALSE,
        assay_names = "counts", image_stem = "trx", stage_prefixes = c(pre_norm = "raw", post_norm = "tmm", ruv_corrected = "ruvs"),
        output_assay_slots = 2L,
        testids = c(ruv_mode = "trx-norm-ruv-mode", run = "trx-norm-run", reset = "trx-norm-reset",
            export = "trx-norm-export-session"),
        ruv_design = omicGuiRuvDesign("trx", list(genes = omicGuiRuvTableTrx()), omic = "transcriptomics",
            hidden_tier_labels = "recommended"))
}

#' The trx QC tab: at b423b764 the lipid QC orchestrator and finalise under the transcriptomics profile's QC
#' fields (mod_transcriptomics.R:38-41; mod_trx_qc_filter.R): the expression-filter plugin and the
#' shared finalise with one table. Since KIT-104 W6 the profile has no QC field: the tab is the
#' shared shell under this configuration, with the figure, alignment and shell read below.
#' @noRd
omicGuiTrxQc <- function() {
    list(title = "Transcriptomics Quality Control & Filtering", # mod_transcriptomics.R:38
        tabset_id = "trx_qc_tabs", # mod_trx_qc_filter.R:179
        # mod_trx_qc_filter.R:179-180, the titles at :77 and mod_lipid_qc_s4.R:43
        groups = list(list(id = NULL, title = NULL, component = NULL, tabs = list(
            # G1-32 (S-8): duplicate genes are resolved before the expression filter.
            # KIT-341: the shared duplicates and sample tabs, and the before-and-after figures of the QC steps.
            omicGuiQcTab("duplicates", "Duplicate Genes", "omic_qc_duplicates", "TRANSCRIPTOMICS"),
            omicGuiQcTab("filter", "Expression Filter", "trx_qc_filter", "TRANSCRIPTOMICS"),
            omicGuiQcTab("samples", "Sample Quality", "omic_qc_samples", "TRANSCRIPTOMICS"),
            omicGuiQcTab("compare", "Before and After", "trx_qc_compare", "TRANSCRIPTOMICS"),
            omicGuiQcTab("s4_finalize", "Finalise QC", "omic_qc_finalize", "TRANSCRIPTOMICS")))),
        # The lipid orchestrator's class check under the profile (mod_lipid_qc.R:151-158).
        auto_init = TRUE, complete_state = NULL, itsd = NULL,
        # The finalise's tracking figure from the worker's metrics, or from the state in process, as
        # trx's finalise drew it (trxQcFinalizeCollaborators, mod_trx_qc_filter.R:234-237 at 827f2328).
        filtering_figure = function(theObject = NULL, metrics = NULL, ...) {
            trxQcFilteringFigure(NULL, metrics %||% trxFilteringMetrics(theObject))
        },
        # D10, the parity check (KIT-104 W6): trx's own design check (func_trx_design.R); today's trx
        # finalise checked the class, the row counts and the design rows only (mod_trx_qc_filter.R:224-229).
        finalize_alignment = trxDesignAlignment,
        # F104-04 (lead decision, option 1): the class's validity refuses a count table with no rows,
        # so the finalise reads a structural shell: the stored slots and design, the count table as its
        # zero-row prototype (`trxReadTemplate`, which runs no validity) and the stored row counts.
        finalize_shell = function(binding, manager) {
            if (!inherits(manager, "DIAStateAdapter")) {
                cli::cli_abort(paste(binding$step_scope, "needs the session's state owner"), class = "saved_entity_scope")
            }
            reference <- getWorkflowStateReference(manager)
            if (is.null(reference)) return(NULL)
            withWorkflowStateScope(manager, function() {
                shell <- trxReadTemplate(manager, reference)
                tables <- readWorkflowStateMetadata(manager, reference)$data$components[[binding$data_slot]]
                attr(shell, "assay_rows") <- vapply(tables, function(table) as.integer(table$metadata$shape[[1L]]), integer(1))
                shell
            })
        },
        # Any zero-row assay is refused (mod_trx_qc_filter.R:226); lipid's tab status opens
        # normalisation (mod_lipid_qc_s4.R:420-436); one table, no per-assay table (:75).
        finalize_zero_rows = TRUE, finalize_opens_norm = TRUE, finalize_per_assay = FALSE,
        # mod_trx_qc_filter.R:202-203, :212, :227 (one refusal for both checks)
        # KIT-341: DRAFT wording for the owner (the duplicates tab).
        texts = c(duplicates_help = paste("Find gene IDs that appear on more than one row of the count table and keep one row for each.",
            "The row kept is the one with the highest mean count across the design's samples; if rows are equal, the first one in the table.",
            "Only the gene ID is compared: rows with the same gene name but different IDs are different genes and are all kept."),
            duplicates_none = "All gene IDs are unique. Nothing to resolve.",
            finalize_total_label = "Total Genes:", finalize_id_label = "Gene ID Column:",
            finalize_total = "Total genes retained: %d",
            finalize_no_assays = "Current TranscriptomicsAssayData object has no genes or no design rows to finalise.",
            finalize_no_design = "Current TranscriptomicsAssayData object has no genes or no design rows to finalise."),
        notification_ids = c(duplicates = "trx_dup_resolve_working"))
}

#' The trx design tab: at 3c657c14 the lipid frame and builder under the transcriptomics profile's design
#' fields (mod_transcriptomics.R:36-41; design 4.12; KIT-103 W5 removed them from the profile).
#' `group_levels` (`trxDesignGroupLevels`), `validate` (`trxDesignCheck`) and `build_object`
#' (`trxDesignObject`) are func_trx_design.R's (KIT-103 W2).
#' @noRd
omicGuiTrxDesign <- function() {
    design <- c(omicGuiFeatureDesign("trx", "transcriptomics", "transcriptomics", "lipid_id_col"), list(
        # mod_transcriptomics.R:36-38
        help = paste("Samples are matched to the count columns by sample name only, in the counts",
            "file's order; there is no positional mapping. Each group needs at least two samples.",
            "The order in which you add the factor levels is the group level order the analysis",
            "uses."),
        # mod_transcriptomics.R:39-41
        run_order = identity, run_order_rule = "input",
        record_provenance = recordTrxDesignProvenance, state_name = "trx_raw_data_s4",
        state_description = "Initial TranscriptomicsAssayData S4 object created after design matrix",
        group_levels = trxDesignGroupLevels, validate = trxDesignCheck, build_object = trxDesignObject,
        # The removed runs on the result (mod_lipid_design_builder_server.R:180-183); no banner. KIT-350: the import
        # button (it was absent under a profile, mod_lipid_design_ui.R:34, :42): a design file applied to the data
        # imported in the session, and a design saved by the builder restored as saved. There is no QC baseline step.
        record_excluded_runs = TRUE, multi_assay_banner = FALSE,
        design_import = omicGuiFeatureDesignImport(c("GeneName", "Gene name", "gene_name"),
            function(...) invisible(NULL), preflight = TRUE, class = "TranscriptomicsAssayData",
            record_design_file = TRUE, check_files_first = TRUE, preflight_contrasts = FALSE)))
    design$testids <- character()
    # G1-05 (S-7): the model is fixed and shown read-only (DRAFT wording for the owner).
    design$fixed_model_text <- paste("In transcriptomics the model is set for you: one average per group, plus the",
        "unwanted-variation factors, the batch, or both, if you choose them on the Normalisation tab. The Differential",
        "Expression tab shows the exact model.")
    # KIT-401 (DRAFT): the Technical Replicates tab's paragraph; transcriptomics only (an optional key).
    design$tech_rep_note <- paste("RNA-seq has two kinds of technical replicate.",
        "(1) The same library sequenced on more than one lane or run: mark these here; their counts are added together",
        "into one sample.",
        "(2) The same RNA prepared as separate libraries, or the same sample repeated in another batch: this version adds",
        "these together as well when you mark them. It cannot yet keep them separate to estimate batch effects. If you",
        "prefer, keep one library per biological sample and remove the others on the Sample Quality tab under Quality",
        "Control.",
        "Do not leave repeats of one biological sample unmarked: the test would count them as independent samples and",
        "report too many differences.")
    design
}

#' The trx panel: at c1041c56 the lipid panel under the trx profile (`ui` with the profile, the
#' lipid `processing` called from trx:139); now the shared feature-table panel.
#' @noRd
omicGuiTrxImport <- function() {
    c(omicGuiLipidColumnIds(), list(source_panel = "feature_table",
        # trx:35; ui:87
        title = "Transcriptomics Data Import", format_heading = "Step 1: Format",
        # trx:34-35
        formats = c("Count table (gene ID, gene name, sample counts)" = "trx_counts"),
        default_format = "trx_counts",
        # One format, reported with full confidence (trx:89; now `previewTrxCountsImport()`).
        detect = function(headers, filename = NULL) list(format = "trx_counts", confidence = 1),
        # The count table's preview and the count policy (func_trx_counts.R); the core's import.
        preview = previewTrxCountsImport, process = importOmicsTables, check = checkTrxImportCounts,
        # trx:37-39, :36; ui:189, :191, :233 (the lipid texts, unchanged under the profile)
        help = paste("One delimited count table: a gene ID column, a gene name column and one",
            "column per sample, named exactly as in the design. Counts must be whole numbers: a",
            "missing, negative or fractional count is refused, with no rounding. Sample names are",
            "kept as they are in the file."),
        assay_name = "counts", id_label = "Gene ID Column", id_custom_label = "Gene ID Column",
        id_custom_placeholder = "e.g., Compound_ID", annotation_label = "Gene Name Column",
        annotation_custom_placeholder = "e.g., Gene_Name",
        # ui:113; trxDesignObject reads `lipid_id_col` (trx:195); ui:255
        second_assay = FALSE, id_mapping_key = "lipid_id_col", aux_inputs = character(),
        # output:5; trx:117
        validate_mapping = validateTrxCountMapping,
        # ui:96, :110-111, :171, :213, :336
        testids = c(vendor_format = "trx-import-format", assay1_name = "trx-import-assay1-name",
            assay1_file = "trx-import-assay1-file", id_col = "trx-import-id-col",
            annotation_col = "trx-import-annotation-col", process = "trx-import-process"),
        status_modes = omicGuiFeatureStatusModes(),
        # processing:11, :153
        format_labels = c(trx_counts = "Count table"), validation_noun = "Genes",
        assay_names = omicGuiTrxAssayNames(),
        # processing:646; trx:119, :144; processing:296, :721
        notification_id = "trx_import_working", refusal_prefix = "Invalid transcriptomics import",
        summary_file = "transcriptomics_import_summary.tsv", count_key = "n_genes",
        success_text = "Data imported successfully!"))
}
