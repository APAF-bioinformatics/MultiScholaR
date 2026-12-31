# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# KIT-105 W4: the normalisation tab's panel library (kit-101 design 4.7), from the lipid tab's
# helper files at f8d4c5fc (mod_lipid_norm_ui_helpers.R, mod_lipid_norm_support_helpers.R,
# mod_lipid_norm_runtime_helpers.R and mod_lipid_norm_observer_helpers.R; deleted by W4): the
# option sections of `config$norm$panels`, the QC tabset with its stage grid, the correlation-filter
# tab, and the renderers and registrars of the tab's outputs. The shared frame (mod_omic_norm.R)
# assembles them. Ids, texts and markup are the lipid tab's, byte for byte; KIT-110 added trx's
# TMM/logCPM and RUV grid sections and the reset's optional test id, trx's markup byte for byte.
# Recorded divergence from conventions/R-shiny.md: the wellPanel layout is kept (existing-code
# scope rule).

# ------------------------------------------------------------------------------------------------
# The option sections (column 3).
# ------------------------------------------------------------------------------------------------

#' The design-driven select of the aesthetics and the RUV grouping (`ns(id)`, its four default choices).
#' @noRd
omicNormDesignSelect <- function(ns, id, label) {
    shiny::selectInput(ns(id), label, choices = c("group", "factor1", "factor2", "batch"), selected = "group", width = "100%")
}

#' The option sections `norm$panels` names, in its order: each a list of tags in the well panel
#' (mod_lipid_norm_ui_helpers.R:6-261 at f8d4c5fc; KIT-110: trx's `tmm_logcpm` and `ruv_grid`, mod_trx_norm.R:26-47 at
#' 38d9d25e). Only the named sections are built. `norm` is the omic's `norm` group. KIT-120: a section shows the
#' omic's own text where its options name one (`help`, `run_label`, `label`), else the library's.
#' @noRd
omicNormOptionSections <- function(ns, norm) {
    panels <- norm$panels
    section <- function(name) switch(name,
        aesthetics = list(shiny::hr(), shiny::tags$details(omicNormSummary("Plot Aesthetics"),
            shiny::helpText("Only changes how the plots look; does not change the analysis."),
            omicNormDesignSelect(ns, "color_variable", "Colour by:"),
            shiny::helpText("Variable to use for plot colouring"), omicNormDesignSelect(ns, "shape_variable", "Shape by:"),
            shiny::helpText("Variable to use for plot shapes"))),
        itsd = list(shiny::hr(), shiny::h4("ITSD Normalisation"),
            shiny::checkboxInput(ns("apply_itsd"), "Apply ITSD normalisation", value = TRUE, width = "100%"),
            # DRAFT WORDING (VAL-1203): NRM-2 of WORDING-PASS-20261125.md.
            shiny::helpText(paste("Recommended where your samples contain internal standards. Standards that do not change",
                "between your groups correct each sample without the assumption that most features are unchanged (see",
                "Between-Sample Normalisation). Choose standards that are measured in every sample and are not affected by",
                "your groups.")),
            shiny::conditionalPanel(condition = "input.apply_itsd == true", ns = ns,
                shiny::selectInput(ns("itsd_aggregation"), "ITSD Aggregation:", choices = panels$itsd$aggregation,
                    selected = unname(panels$itsd$aggregation[[1L]]), width = "100%"),
                shiny::helpText("Method to combine multiple internal standards per sample. Select standards in ITSD Selection tab.")),
            shiny::helpText(omicNormItsdEffectText()),
            shiny::uiOutput(ns("itsd_outcome"))),
        # KIT-172: plain log2, no offset offered; a project whose record used one says so (the server's output).
        log2 = list(shiny::hr(), shiny::h4("Log2 Transform"),
            shiny::helpText(omicGuiLog2Texts()[["help"]]),
            shiny::uiOutput(ns("log2_recorded_offset")),
            shiny::helpText("Applied after ITSD normalisation")),
        between_sample = list(shiny::hr(), shiny::h4("Between-Sample Normalisation"),
            testid(shiny::selectInput(ns("norm_method"), "Normalisation Method:", choices = panels$between_sample$methods,
                selected = panels$between_sample$default, width = "100%"), norm$testids[["method"]]),
            # G4-12: the two sentences first where the omic has internal standards; the simulation's numbers on request.
            if ("itsd" %in% names(panels)) shiny::tagList(
                shiny::helpText(omicNormMethodAdvice(if (any(grepl("^metab", unlist(norm$testids)))) "metabolites" else "lipids")),
                shiny::tags$details(omicNormSummary("Why these recommendations?"), shiny::helpText(panels$between_sample$help)))
            else shiny::helpText(panels$between_sample$help %||% "Method for between-sample normalisation"),
            # G3-10: what a route says about the method (proteomics' server; empty for the other omics).
            shiny::uiOutput(ns("norm_method_note"))),
        tmm_logcpm = list(shiny::hr(), shiny::h4("TMM and logCPM"),
            shiny::helpText("edgeR TMM normalisation factors of the filtered counts; log2 counts per million with a prior count of 2.")),
        # KIT-129 W2: with the gate on, today's RUV controls leave the column for the RUV design section above it
        # (`omicNormRuvDesignSection`), where they are shown under today's design; else today's.
        ruv_iii = , ruv_grid = if (!isTRUE(norm$ruv_design$enabled)) omicNormRuvToday(ns, norm),
        # Run and the session export are in the action bar; the reset and the R object are under "More".
        actions = list(shiny::hr(), shiny::tags$details(omicNormSummary("More: reset"),
            omicNormResetButton(ns, if ("reset" %in% names(norm$testids)) norm$testids[["reset"]]),
            omicActionWhyUi(ns("reset_normalization")),
            shiny::helpText(paste("Returns to the table before normalisation. This page's results are discarded and the",
                "differential analysis has to be run again. Quality-control results are kept.")))),
        export = list(shiny::helpText(panels$export$help %||% "Save normalised data for later analysis"),
            shiny::helpText(paste("To continue on another day, use the export button at the top when normalisation is finished.",
                "Without it, you start again from the import."))),
        # KIT-120: a download button; its handler is the omic's server's (proteomics' S4 compatibility file).
        s4_download = list(shiny::tags$details(omicNormSummary("More: download for R users"),
            shiny::downloadButton(ns(panels$s4_download$button), panels$s4_download$label),
            shiny::helpText(panels$s4_download$help))))
    lapply(stats::setNames(names(panels), names(panels)), section)
}

#' The line that opens a folded part, with the marker and underline that show it opens.
#' @noRd
omicNormSummary <- function(text) shiny::tags$summary(text, style = "display: list-item; cursor: pointer; text-decoration: underline;")

#' The reset button, with its test id when the omic has one (KIT-110: trx's; lipid and metab have none).
#' @noRd
omicNormResetButton <- function(ns, testId = NULL) {
    button <- shiny::actionButton(ns("reset_normalization"), "Reset to Pre-Normalisation", class = "btn-default", width = "100%",
        icon = shiny::icon("undo"))
    if (is.null(testId)) button else testid(button, testId)
}

#' The RUV grid section (KIT-110, trx; mod_trx_norm.R:26-47 at 38d9d25e): RUVs' modes, and the automatic grid's and the
#' manual run's inputs with the grid's values. The input bounds and help texts are trx's, literal.
#' @noRd
omicNormRuvGridSection <- function(ns, grid, testId) {
    automatic <- shiny::conditionalPanel(condition = "input.ruv_mode == 'automatic'", ns = ns,
        shiny::h5("Automatic Optimisation Parameters"),
        shiny::fluidRow(shiny::column(4, shiny::numericInput(ns("auto_percentage_min"), "Min %:", value = grid$percentage_min, min = 1, max = 50, width = "100%")),
            shiny::column(4, shiny::numericInput(ns("auto_percentage_max"), "Max %:", value = grid$percentage_max, min = 1, max = 50, width = "100%")),
            shiny::column(4, shiny::numericInput(ns("auto_percentage_step"), "Step %:", value = grid$percentage_step, min = 1, max = 25, width = "100%"))),
        shiny::numericInput(ns("k_penalty_weight"), "K Value Penalty Weight:", value = grid$k_penalty_weight, min = 0, max = 0.9, step = 0.01,
            width = "100%"),
        shiny::helpText("The notebook's grid: 5 to 30 % by 5, k capped at 3 below 15 samples and 4 otherwise, penalty 0.05; the",
            "percentage and k with the maximum composite score are chosen."))
    manual <- shiny::conditionalPanel(condition = "input.ruv_mode == 'manual'", ns = ns,
        omicSliderWithNumber(shiny::sliderInput(ns("ruv_percentage"), "% Genes as Inferred Negative Controls:", min = 1, max = 50, value = grid$percentage, step = 1,
            width = "100%")),
        shiny::numericInput(ns("ruv_k"), "Number of Factors (k):", value = grid$k, min = 1, max = 4, width = "100%"),
        shiny::helpText("k must not exceed the cap (3 below 15 samples, 4 otherwise); a larger k is refused."))
    list(shiny::hr(), shiny::h4("RUVs (RUVSeq)"),
        testid(shiny::radioButtons(ns("ruv_mode"), "RUV Parameter Tuning:", choices = grid$modes, selected = grid$default,
            width = "100%"), testId),
        shiny::helpText("RUVs uses inferred negative controls (the least significant genes in a preliminary group GLM). Its factors",
            "W_1..W_k enter the differential expression model as covariates; the RUVs-corrected logCPM is for display only."),
        # KIT-318 (VAL-643): the counts the factors are estimated on; upper quartile is the default, raw the earlier rule.
        shiny::radioButtons(ns("ruv_estimation_counts"), "Counts used to estimate the factors:",
            choices = c("Upper-quartile normalised counts (recommended)" = "upper_quartile", "Raw filtered counts (as in earlier versions)" = "raw"),
            selected = "upper_quartile", width = "100%"),
        shiny::helpText("Differential expression always uses the raw filtered counts, with the factors as covariates."),
        automatic, manual)
}

#' The RUV-III section: the modes, the grouping, and the automatic, manual and skip panels
#' (mod_lipid_norm_ui_helpers.R:88-222 at f8d4c5fc), with the omic's control noun.
#' @noRd
omicNormRuvSection <- function(ns, ruv, testId) {
    # KIT-120: the omic's own help text by name (`ruv$help`), else the library's; a text only an omic has is shown
    # when it names one.
    help <- function(name, default = NULL) {
        text <- if (name %in% names(ruv$help)) ruv$help[[name]] else default
        if (is.null(text)) NULL else shiny::helpText(text)
    }
    list(shiny::hr(), shiny::h4("RUV-III Batch Correction"),
        testid(shiny::radioButtons(ns("ruv_mode"), "RUV Parameter Tuning:", choices = ruv$modes, selected = ruv$default,
            width = "100%"), testId),
        omicNormDesignSelect(ns, "ruv_grouping_variable", "RUV Grouping Variable:"),
        help("grouping", "Experimental factor to preserve during batch correction (shared across assays)"),
        shiny::conditionalPanel(condition = "input.ruv_mode == 'automatic'", ns = ns,
            shiny::h5("Automatic Optimisation Parameters"),
            help("automatic", "Auto-optimisation runs independently for each assay (pos/neg)"),
            shiny::fluidRow(
                shiny::column(6, shiny::numericInput(ns("auto_percentage_min"), "Min %:", value = 1, min = 1, max = 50, width = "100%")),
                shiny::column(6, shiny::numericInput(ns("auto_percentage_max"), "Max %:", value = 20, min = 1, max = 50, width = "100%"))),
            help("range", "Range of percentages to test (1-50%)"),
            shiny::selectInput(ns("separation_metric"), "Separation Quality Metric:", choices = list(
                "Maximum Difference (recommended)" = "max_difference", "Mean Difference" = "mean_difference",
                "Area Under Curve" = "auc", "Weighted Difference (deprecated)" = "weighted_difference"),
                selected = "max_difference", width = "100%"),
            help("metric"),
            omicSliderWithNumber(shiny::sliderInput(ns("k_penalty_weight"), "K Value Penalty Weight:", min = 0.1, max = 0.9, value = 0.5, step = 0.1,
                width = "100%")),
            help("penalty", "Controls penalty for high k values (0.1 = lenient, 0.9 = strict)"),
            shiny::checkboxInput(ns("adaptive_k_penalty"), "Adaptive K Penalty (sample size aware)", value = TRUE, width = "100%"),
            help("adaptive"),
            shiny::br()),
        shiny::conditionalPanel(condition = "input.ruv_mode == 'manual'", ns = ns,
            omicSliderWithNumber(shiny::sliderInput(ns("ruv_percentage"), sprintf("%% %s as Negative Controls:", ruv$noun), min = 1, max = 20,
                value = ruv$percentage, step = 1, width = "100%")),
            help("manual", sprintf("Percentage of most stable %s used as negative controls", tolower(ruv$noun))),
            shiny::numericInput(ns("ruv_k"), "Number of Factors (k):", value = ruv$k, min = 1, max = 10, width = "100%"),
            help("manual_k", "Number of unwanted variation factors to remove"),
            shiny::br()),
        shiny::conditionalPanel(condition = "input.ruv_mode == 'skip'", ns = ns,
            shiny::tags$div(style = "background-color: #fff3cd; border: 1px solid #ffc107; padding: 10px; border-radius: 4px;",
                shiny::h5("RUV-III Will Be Skipped", style = "color: #856404; margin-top: 0;"),
                shiny::helpText(if ("skip" %in% names(ruv$help)) ruv$help[["skip"]] else
                    "Batch correction will not be applied. Consider including batch as a covariate in the differential abundance model if batch effects are present.",
                    style = "margin-bottom: 0;"),
                if ("skip_alternative" %in% names(ruv$help)) {
                    shiny::helpText(ruv$help[["skip_alternative"]], style = "margin-bottom: 0; font-style: italic;")
                }),
            shiny::br()))
}

# ------------------------------------------------------------------------------------------------
# KIT-129 W2: the RUV design section (ticket sections 1 and 2), shared by the four omics. It reads the
# configuration's presets (`norm$ruv_design`, utils_omic_gui_config.R) and is shown only with their gate on:
# with it off every function below returns today's markup or nothing. Presentation only: no input here is read
# by a computation yet. New ids, all static: the inputs `ruv_design`, `ruv_k_rule` and `ruv_k_user`, the output
# slot `ruv_design_summary` under the options (the factor-to-group association and a run's notices) and, in the
# RUV QC tab, one plot slot per assay row for the estimated count's diagnostic (`ruv_k_estimate_assay<n>`).
# The section is a block of the tab's full width above the options column and the QC tabset (the column is too
# narrow for it): the designs as rows of one comparison list (tier, design, false discoveries, power, note), the
# k rules side by side. Its styles are the `ruv-design` rules of app_ui.R's style block.
# ------------------------------------------------------------------------------------------------

#' Today's RUV section of an omic: the RUVSeq grid's where its panels name one, else RUV-III's.
#' @param ns The module's namespace function.
#' @param norm The omic's `norm` group.
#' @return A list of tags.
#' @noRd
omicNormRuvToday <- function(ns, norm) {
    if ("ruv_grid" %in% names(norm$panels)) {
        return(omicNormRuvGridSection(ns, norm$panels$ruv_grid, norm$testids[["ruv_mode"]]))
    }
    omicNormRuvSection(ns, norm$panels$ruv_iii, norm$testids[["ruv_mode"]])
}

#' One preset as a radio choice, a row of the comparison list: its tier, its label with its description under it
#' and the note on when to use it; the tooltip (the exact statement, extra detail only) is the title. KIT-400 (M3b):
#' no simulated figure is shown; the reason an approach cannot be chosen is kept, in the note cell.
#' @param option A preset of the table.
#' @param tiers The tier labels.
#' @return A tag.
#' @noRd
omicNormRuvOptionTag <- function(option, tiers) {
    cell <- \(name, ...) shiny::tags$span(class = paste0("ruv-design-", name), ...)
    # KIT-129 fourth pass item 2: an option the run path does not take here, or whose precondition the design does
    # not meet, says why it cannot be chosen (an unavailable preset carries its own reason).
    reason <- option$unavailable_now %||% (if (identical(option$status, "unavailable")) option$unavailable)
    shiny::tags$span(title = option$tooltip,
        class = paste(unique(c("ruv-design-option", if (!identical(option$status, "measured")) paste0("is-", option$status),
            if (!is.null(reason)) "is-unavailable")), collapse = " "),
        cell("tier", if (!is.null(option$advice)) shiny::tags$strong(option$advice, shiny::tags$span(class = "sr-only", ":"))
            else if (nzchar(tiers[[option$tier]])) shiny::tags$strong(
                class = paste0("ruv-design-tier-", gsub("_", "-", option$tier, fixed = TRUE)),
                tiers[[option$tier]], shiny::tags$span(class = "sr-only", ":"))),
        cell("label", option$label, cell("description", option$description)),
        cell("note", option$note,
            if (!is.null(reason)) cell("status", paste("Not available:", reason))))
}

#' The tier labels as shown (KIT-315, OQ-2): the omic's `hidden_tier_labels` are blank, so no badge is drawn for them on
#' screen. The tier of each option and the table's `recommended` are unchanged.
#' @param design The norm group's `ruv_design`.
#' @return The tier labels, named by tier.
#' @noRd
omicNormRuvShownTiers <- function(design) {
    tiers <- design$tiers
    tiers[intersect(design$hidden_tier_labels, names(tiers))] <- ""
    tiers
}

#' The comparison list's column headings, above the options. They are for the eye: each option's own text carries its
#' tier in words.
#' @return A tag.
#' @noRd
omicNormRuvOptionHeader <- function() {
    cell <- \(name, ...) shiny::tags$span(class = paste0("ruv-design-", name), ...)
    shiny::tags$div(class = "ruv-design-header", `aria-hidden` = "true", cell("tier", "Advice"), cell("label", "Approach"),
        # KIT-400 (DRAFT): the evidence column is gone with the simulated figures.
        cell("note", "When to use it"))
}

#' A JavaScript condition for `conditionalPanel`: whether an input's value is one of `values`.
#' @param input_id The input's id, without its namespace.
#' @param values The values.
#' @return One string.
#' @noRd
omicNormRuvJsIn <- function(input_id, values) {
    sprintf("[%s].indexOf(input.%s) >= 0", paste0("'", values, "'", collapse = ", "), input_id)
}

#' Every preset of a design group's tables, once per id.
#' @param design The norm group's `ruv_design`.
#' @return A list of presets named by id.
#' @noRd
omicNormRuvPresets <- function(design) {
    options <- unlist(lapply(unname(design$tables), `[[`, "options"), recursive = FALSE)
    ids <- vapply(options, `[[`, character(1), "id")
    stats::setNames(options, ids)[unique(ids)]
}

#' The radio group of a table's presets under the list's column headings; a preset that is not available is
#' disabled.
#' @param ns The module's namespace function.
#' @param design The norm group's `ruv_design`.
#' @param table The table shown.
#' @return A tag.
#' @noRd
omicNormRuvDesignRadio <- function(ns, design, table) {
    # KIT-129 fourth pass item 2: as the tab opens, before the session's design is read, no technical replicates.
    table <- omicNormRuvMarkTable(table, technical = FALSE)
    radio <- shiny::radioButtons(ns("ruv_design"), "How unwanted variation is removed:",
        choiceNames = lapply(table$options, omicNormRuvOptionTag, tiers = omicNormRuvShownTiers(design)),
        choiceValues = vapply(table$options, `[[`, character(1), "id"), selected = table$selected, width = "100%")
    for (option in table$options) {
        if (!identical(option$status, "unavailable") && is.null(option$unavailable_now)) next
        radio <- htmltools::tagQuery(radio)$find("input")$
            filter(\(input, i) identical(htmltools::tagGetAttribute(input, "value"), option$id))$
            addAttrs(disabled = NA)$allTags()
    }
    radio <- htmltools::tagQuery(radio)$find(".shiny-options-group")$before(omicNormRuvOptionHeader())$allTags()
    testid(radio, design$testid)
}

#' The choice of k: the rule's radio group (its choices follow the selected design; `registerOmicNormRuvDesign`)
#' and the number, always visible; behind a disclosure that is closed until opened (a native `details` element,
#' keyboard operable), each rule's reading, strengths, limits and diagnostic shown where the rule is defined, the
#' rules side by side with their rows aligned.
#' @param ns The module's namespace function.
#' @param design The norm group's `ruv_design`.
#' @return A list of tags.
#' @noRd
omicNormRuvKSection <- function(ns, design) {
    presets <- omicNormRuvPresets(design)
    offering <- \(rule) names(Filter(\(preset) rule %in% preset$k_rules, presets))
    with_k <- names(Filter(\(preset) length(preset$k_rules) > 0L, presets))
    # The choices rendered first are the selected design's; today's design has none, so the recommended one's.
    table <- design$tables[[1L]]
    first <- presets[[if (table$selected %in% with_k) table$selected else table$recommended]]
    first_rules <- setdiff(first$k_rules, names(table$k_rules_not_offered))
    labels <- vapply(design$k_rules, `[[`, character(1), "label")
    texts <- table$texts
    rule_text <- lapply(names(design$k_rules), \(rule) {
        text <- design$k_rules[[rule]]
        shiny::conditionalPanel(condition = omicNormRuvJsIn("ruv_design", offering(rule)), ns = ns,
            class = "ruv-design-k-rule",
            shiny::tags$p(class = "ruv-design-k-rule-name", shiny::tags$strong(text$label)), shiny::tags$p(text$reads),
            shiny::tags$p(shiny::tags$strong("Strengths: "), text$pros),
            shiny::tags$p(shiny::tags$strong("Limits: "), text$cons),
            shiny::tags$p(shiny::tags$strong("Plot to check: "), text$diagnostic))
    })
    list(
        shiny::conditionalPanel(condition = omicNormRuvJsIn("ruv_design", with_k), ns = ns, class = "ruv-design-k",
            shiny::h5("Number of factors (k)"),
            shiny::helpText("k is the number of separate patterns of unwanted variation (factors) that are estimated",
                "and taken into account in the test."),
            shiny::tags$div(class = "ruv-design-k-choice",
                # The page itself offers a design's rules at the click on it (`omicNormRuvKRuleScript`).
                `data-k-rules-for` = ns("ruv_design"), `data-design` = table$selected,
                `data-k-rules` = as.character(jsonlite::toJSON(omicNormRuvKRuleChoices(design, table), auto_unbox = TRUE)),
                shiny::radioButtons(ns("ruv_k_rule"), "How the number of factors is chosen:",
                    choices = stats::setNames(first_rules, labels[first_rules]), selected = first[["k_rule"]],
                    width = "100%"),
                shiny::tags$div(id = ns("ruv_k_rule_note"), class = "help-block", role = "status", style = "display: none;"),
                shiny::tags$script(shiny::HTML(omicNormRuvKRuleScript())),
                shiny::conditionalPanel(condition = "input.ruv_k_rule == 'user'", ns = ns,
                    shiny::numericInput(ns("ruv_k_user"), "Number of factors (k):", value = NA, min = 1, step = 1,
                        width = "100%")),
                # KIT-129 fourth pass item 2: the seed of the estimated number (also counted beside your own number).
                shiny::conditionalPanel(condition = "input.ruv_k_rule != 'sweep_bounded'", ns = ns,
                    shiny::numericInput(ns("ruv_k_seed"), texts[["seed"]], value = RUV_FACTOR_COUNT_SEED, step = 1,
                        width = "100%"))),
            if (length(table$k_rules_not_offered) > 0L) shiny::conditionalPanel(
                condition = omicNormRuvJsIn("ruv_design", intersect(with_k, offering(names(table$k_rules_not_offered)))),
                ns = ns, shiny::helpText(paste(texts[["k_rule_not_available"]], table$k_rules_not_offered[[1L]]))),
            shiny::tags$details(class = "ruv-design-k-why",
                shiny::tags$summary("How is this chosen? What each rule does, its strengths and its limits"),
                shiny::tags$div(class = "ruv-design-k-rules", rule_text),
                shiny::conditionalPanel(condition = omicNormRuvJsIn("ruv_design", setdiff(with_k, offering("sweep_bounded"))),
                    ns = ns, shiny::helpText("The separation rule is not offered when all features are the controls: the",
                        "two curves it compares are then the same."))),
            shiny::helpText("Whichever rule you use, its diagnostic plot is shown in the RUV QC tab and saved with the",
                "QC outputs.")))
}

#' The RUV design section, a block of the tab's full width: every preset with its figure and note, the output slot
#' under them, the choice of k, and today's RUV controls shown under today's design. Nothing with the gate off:
#' today's section is then in the options column (`omicNormOptionSections`).
#' @param ns The module's namespace function.
#' @param norm The omic's `norm` group.
#' @return A tag, or NULL.
#' @noRd
omicNormRuvDesignSection <- function(ns, norm) {
    design <- norm$ruv_design
    if (!isTRUE(design$enabled)) return(NULL)
    presets <- omicNormRuvPresets(design)
    legacy <- names(Filter(\(preset) identical(preset$tier, "legacy"), presets))
    run_label <- norm$panels$actions$run_label %||% "Run Normalisation Pipeline"
    shiny::tags$section(class = "well ruv-design", `aria-label` = "Unwanted variation (RUV)", shiny::tags$details(
        class = "ruv-design-fold",
        # G4-13: closed to one line that names the approach selected now.
        shiny::tags$summary("Optional: remove unwanted variation (RUV). Now: ",
            # .noWS: no space between the label and its full stop.
            shiny::tags$strong(shiny::textOutput(ns("ruv_design_now"), inline = TRUE), .noWS = c("inside", "after")), ". ",
            shiny::tags$u("Change")),
        shiny::helpText("Unwanted variation is variation between samples that comes from the measurement rather than",
            "the biology, such as batch, run order or sample handling. RUV (Remove Unwanted Variation) estimates it",
            "as a small number of factors so that it does not distort the differential analysis."),
        shiny::uiOutput(ns("ruv_default_note")),
        omicNormRuvDesignRadio(ns, design, design$tables[[1L]]),
        shiny::uiOutput(ns("ruv_batch_gap")),
        shiny::helpText(class = "ruv-design-apply", shiny::uiOutput(ns("ruv_apply_hint"), inline = TRUE),
            "Choosing alone changes nothing."),
        # KIT-400 (DRAFT, M3a, M3b): what the test uses; the earlier approach is no longer named. With a Skip entry
        # (lipidomics, metabolomics) the sentence names Skip RUV.
        if (length(design$skip_design)) {
            shiny::helpText("Unless you choose Skip RUV, the corrected values are used for the plots, the exported tables and",
                "the multi-omics integration. The differential test is run on the uncorrected values, with the estimated",
                "factors included in the statistical model.")
        } else shiny::helpText("When unwanted variation is removed, the corrected values are used for the plots, the exported",
            "tables and the multi-omics integration. The differential test is run on the uncorrected values, with the",
            "estimated factors included in the statistical model. With no RUV nothing is corrected."),
        shiny::helpText("RUV can change the number of significant results in either direction. Each factor also uses one",
            "degree of freedom of the test."),
        # KIT-129 fourth pass item 2: the supplied list, read by the run under that design.
        shiny::conditionalPanel(condition = "input.ruv_design == 'supplied_controls'", ns = ns,
            # KIT-312 (section C): the list is entered once, in the design tab; here it is shown, not edited.
            shiny::uiOutput(ns("ruv_control_list_readonly")),
            shiny::uiOutput(ns("ruv_control_list_count"))),
        shiny::uiOutput(ns("ruv_design_summary")),
        # KIT-316: what the data show, beside the choice (R/mod_omic_norm_ruv_diagnostics.R).
        # KIT-344 (M14): the long diagnostics scroll inside a box instead of running the page to thousands of pixels.
        shiny::div(class = "ruv-diagnostics-scroll", style = "max-height: 700px; overflow-y: auto; padding-right: 8px;",
            omicNormRuvDiagnosticsSection(ns, design, norm$assay_slots)),
        omicNormRuvKSection(ns, design),
        shiny::conditionalPanel(condition = omicNormRuvJsIn("ruv_design", legacy), ns = ns, class = "ruv-design-today",
            omicNormRuvToday(ns, omicNormRuvWithoutSkipMode(norm, design)))))
}

#' KIT-315 (VAL-561): where the declared `none` is the omic's single Skip entry (`design$skip_design`), the legacy radio
#' offers Automatic and Manual only, with Automatic as its default, so there is no second Skip entry. Anything else is
#' returned as it is.
#' @param norm The omic's `norm` group.
#' @param design Its `ruv_design`.
#' @return `norm`.
#' @noRd
omicNormRuvWithoutSkipMode <- function(norm, design) {
    if (is.null(design$skip_design) || is.null(norm$panels$ruv_iii)) return(norm)
    modes <- norm$panels$ruv_iii$modes
    norm$panels$ruv_iii$modes <- modes[modes != "skip"]
    norm$panels$ruv_iii$default <- unname(norm$panels$ruv_iii$modes[[1L]])
    norm
}

#' The RUV QC tab's static plot slots for the estimated count's diagnostic, one per assay row, shown under the
#' designs that choose a k. Nothing with the gate off.
#' @param ns The module's namespace function.
#' @param view The omic's `norm` group.
#' @return A tag, or NULL.
#' @noRd
omicNormRuvKDiagnosticSlots <- function(ns, view) {
    design <- view$ruv_design
    if (!isTRUE(design$enabled)) return(NULL)
    with_k <- names(Filter(\(preset) length(preset$k_rules) > 0L, omicNormRuvPresets(design)))
    with_separation <- names(Filter(\(preset) "sweep_bounded" %in% preset$k_rules, omicNormRuvPresets(design)))
    # KIT-129 fifth pass item 5: the check that a factor follows the groups, one column (ticket section 3 (2))
    # KIT-327: the figure of the estimated factors against the design, above the check's table
    list(omicNormRuvFactorsDesignSlots(ns, view$assay_slots), shiny::div(style = "color: #212529;", shiny::tableOutput(ns("ruv_design_association_table"))),
        shiny::conditionalPanel(condition = omicNormRuvJsIn("ruv_design", with_k), ns = ns, shiny::hr(),
        shiny::h5("Number of factors (k): the estimated number", style = "text-align: center;"),
        shiny::helpText(design$k_rules$num_sv_be$diagnostic),
        lapply(seq_len(view$assay_slots), \(n) shinyjqui::jqui_resizable(
            shiny::plotOutput(ns(sprintf("ruv_k_estimate_assay%d", n)), height = "400px")))),
        # KIT-129 fourth pass item 3: the separation rule's plot of the last run, where the run computed one.
        shiny::conditionalPanel(condition = paste(omicNormRuvJsIn("ruv_design", with_separation), "&& input.ruv_k_rule == 'sweep_bounded'"),
            ns = ns, shiny::hr(),
            shiny::h5(design$tables[[1L]]$texts[["separation_plot_heading"]], style = "text-align: center;"),
            shiny::helpText(design$k_rules$sweep_bounded$diagnostic),
            # KIT-129 fifth pass item 4: one plot per assay row where the omic has several (lipid/metab)
            if ((view$assay_slots %||% 1L) > 1L) lapply(seq_len(view$assay_slots), \(n) shinyjqui::jqui_resizable(
                shiny::plotOutput(ns(sprintf("ruv_k_separation_assay%d", n)), height = "400px"))) else
                shinyjqui::jqui_resizable(shiny::plotOutput(ns("ruv_k_separation_plot"), height = "400px"))))
}

#' The table of a design group for a workflow type: the route's where the group names one, else the first.
#' @param design The norm group's `ruv_design`.
#' @param manager The bus's state manager (proteomics' carries `workflow_type`); anything else has no route.
#' @return The table's name.
#' @noRd
omicNormRuvTableName <- function(design, manager) {
    route <- if (is.environment(manager)) manager$workflow_type else NULL
    if (checkmate::test_string(route) && route %in% names(design$route_tables)) {
        return(design$route_tables[[route]])
    }
    names(design$tables)[[1L]]
}

#' Replace the presets shown by another table's (a route with its own figures), with that table's selection.
#' @param session The module's session.
#' @param design The norm group's `ruv_design`.
#' @param table The table to show.
#' @return NULL, invisibly.
#' @noRd
omicNormRuvShowTable <- function(session, design, table, kept = NULL) {
    # (KIT-129 fourth pass item 2: `table` is marked, `omicNormRuvMarkTable`; its selection is the default there.)
    shiny::updateRadioButtons(session, "ruv_design",
        choiceNames = lapply(table$options, omicNormRuvOptionTag, tiers = omicNormRuvShownTiers(design)),
        choiceValues = vapply(table$options, `[[`, character(1), "id"),
        selected = omicNormRuvChoiceKept(table, kept))
    invisible(NULL)
}

#' KIT-314 (P-11). The radio's value after the options are shown again: the user's choice `kept` when the change was only
#' in the batch options and that choice is still available, else the table's default.
#' @param table The marked table. @param kept The user's choice, or NULL when the change is not only the batch options'.
#' @return One design id.
#' @noRd
omicNormRuvChoiceKept <- function(table, kept = NULL) {
    open <- Filter(\(option) is.null(option$unavailable_now) && !identical(option$status, "unavailable"), table$options)
    if (checkmate::test_string(kept) && kept %in% vapply(open, `[[`, character(1), "id")) kept else table$selected
}

#' What each design of a table offers for k: the rules taken on this route, their labels and the design's own default.
#' @param design The norm group's `ruv_design`.
#' @param table The table shown.
#' @return A list named by design id, one entry for each design that has rules.
#' @noRd
omicNormRuvKRuleChoices <- function(design, table) {
    offering <- Filter(\(option) length(option$k_rules) > 0L, table$options)
    stats::setNames(lapply(offering, \(option) {
        # KIT-129 fourth pass item 2: a rule the run path does not take on this route is not offered.
        rules <- setdiff(option$k_rules, names(table$k_rules_not_offered))
        list(rules = I(rules), labels = I(unname(vapply(design$k_rules[rules], `[[`, character(1), "label"))),
            default = option[["k_rule"]])
    }), vapply(offering, `[[`, character(1), "id"))
}

#' Plain JavaScript (jQuery, as the page has it). The rules for k follow the design in the page, at the click on the
#' design, so that a rule chosen afterwards is never put back by the server's later answer, and a run takes what the
#' page shows. A design change sets that design's own default rule and the choice made before it is forgotten. A line
#' under the choice says so, until the next choice, where that default replaces the user's own number or a rule that is
#' not offered any more.
#' @noRd
omicNormRuvKRuleScript <- function() {
    paste(
        "(function() {",
        "  if (window.msrRuvKRules || !window.jQuery) return;",
        "  var $ = window.jQuery, tables = {}, seen = {}, chosen = {}, setting = false;",
        "  window.msrRuvKRules = true;",
        "  var id = function(x) { return $(document.getElementById(x)); };",
        "  var sibling = function(design, name) { return design.replace(/design$/, name); };",
        "  var checked = function(name) { return $('input[name=\"' + name + '\"]:checked').val(); };",
        "  var table = function(design) {",
        "    return tables[design] || $('[data-k-rules-for=\"' + design + '\"]').data('k-rules') || {};",
        "  };",
        "  var offer = function(design, keep) {",
        "    var entry = table(design)[checked(design)];",
        "    if (!entry) return;",  # a design without a k of its own leaves the hidden choice as it is
        "    var rule = sibling(design, 'k_rule'), box = id(rule).find('.shiny-options-group'), own = chosen[design];",
        "    var lost = own && entry.rules.indexOf(own.value) < 0;",
        "    box.empty();",
        "    entry.rules.forEach(function(value, i) {",
        "      box.append($('<div class=\"radio\">').append($('<label>').append(",
        "        $('<input type=\"radio\">').attr({name: rule, value: value}), $('<span>').text(entry.labels[i]))));",
        "    });",
        "    var selected = keep && own && !lost ? own.value : entry['default'];",
        "    var label = entry.labels[entry.rules.indexOf(selected)];",
        "    var dropped = own && own.value !== selected && (lost || own.value === 'user');",
        "    setting = true;",
        "    box.find('input[value=\"' + selected + '\"]').prop('checked', true).trigger('change');",
        "    setting = false;",
        "    var note = id(sibling(design, 'k_rule_note'));",
        "    if (dropped) {",
        "      var k = own.value === 'user' ? id(sibling(design, 'k_user')).val() : '';",
        # Shown before its text is set, so that a screen reader reads it.
        "      note.show().text(\"'\" + own.label + \"'\" + (k ? ' (k = ' + k + ')' : '') +",
        "        (lost ? ' is not offered for this approach' : ' is not kept when the approach changes') +",
        "        \", so the number of factors is now chosen by '\" + label + \"'.\");",
        "    }",
        "    if (!keep || lost) delete chosen[design];",
        "  };",
        "  $(document).on('change', '.shiny-input-radiogroup', function() {",
        "    var name = this.id, value = checked(name);",
        "    if (/ruv_design$/.test(name)) {",
        # The design the page was built with counts as seen: showing the options again with it keeps the rule.
        "      if ((seen[name] || $('[data-k-rules-for=\"' + name + '\"]').data('design')) === value) return;",
        "      seen[name] = value;",
        "      id(sibling(name, 'k_rule_note')).hide().text('');",
        "      offer(name, false);",
        "    } else if (/ruv_k_rule$/.test(name) && !setting) {",
        "      var design = name.replace(/k_rule$/, 'design');",
        "      chosen[design] = {value: value, label: $.trim($(this).find('input:checked').parent().text())};",
        "      id(sibling(design, 'k_rule_note')).hide().text('');",
        "    }",
        "  });",
        # The route's own table (the server's `msr-ruv-k-rules`): offered again only where what is shown differs.
        "  var arm = function() {",
        "    window.Shiny.addCustomMessageHandler('msr-ruv-k-rules', function(message) {",
        "      tables[message.design] = message.choices;",
        "      var entry = message.choices[checked(message.design)];",
        "      var shown = $('input[name=\"' + sibling(message.design, 'k_rule') + '\"]').map(function() { return this.value; }).get();",
        "      if (entry && shown.join() !== entry.rules.join()) offer(message.design, true);",
        "    });",
        "  };",
        "  if (window.Shiny && window.Shiny.addCustomMessageHandler) { arm(); } else { $(arm); }",
        "})();",
        sep = "\n")
}

#' Offer the k rules of the selected design, with the rule its figure was measured with selected, from the server: only
#' where the server itself puts options back (a new import). At a design change the page does it. A design
#' without a k of its own (today's, none) leaves the choice as it is: its panel is hidden.
#' @param session The module's session.
#' @param design The norm group's `ruv_design`.
#' @param table The table shown.
#' @param selected The selected design's id.
#' @return NULL, invisibly.
#' @noRd
omicNormRuvShowKRules <- function(session, design, table, selected) {
    option <- Find(\(option) identical(option$id, selected), table$options)
    if (length(option$k_rules) == 0L) return(invisible(NULL))
    # KIT-129 fourth pass item 2: a rule the run path does not take on this route is not offered.
    rules <- setdiff(option$k_rules, names(table$k_rules_not_offered))
    labels <- vapply(design$k_rules[rules], `[[`, character(1), "label")
    shiny::updateRadioButtons(session, "ruv_k_rule", choices = stats::setNames(rules, unname(labels)),
        selected = option[["k_rule"]])
    invisible(NULL)
}

#' The section's observers: the table of the workflow type once it is known (an omic with tables by route), and the
#' k rules of its designs for the page to offer. None with the gate off.
#' @param input,session The module's.
#' @param workflowData The bus.
#' @param design The norm group's `ruv_design`.
#' @return NULL, invisibly.
#' @noRd
registerOmicNormRuvDesign <- function(input, session, workflowData, design, output = NULL, normData = NULL, slots = 1L,
    runLabel = NULL) {
    run_label <- runLabel %||% "Run Normalisation Pipeline"
    if (!isTRUE(design$enabled)) return(invisible(NULL))
    if (!is.null(output) && !is.null(normData)) registerOmicNormRuvDesignOutputs(output, normData, design, slots, input, workflowData)
    if (!is.null(output) && !is.null(normData)) {
        registerOmicNormRuvDiagnosticsOutputs(input, output, session, normData, design, slots,
            route = function() ruvDiagnosticsRouteLabel(workflowData$state_manager))
    }
    # KIT-129 fourth pass item 2: the table of the route and whether the session's design declares technical
    # replicates, read again on each state change; the options are shown again, with their default selection, only
    # when what is available changes.
    shown_table <- shiny::reactive({
        # The manager's workflow type is not reactive; the bus's trigger marks a state change (proteomics' idiom).
        workflowData$state_update_trigger
        name <- omicNormRuvTableName(design, workflowData$state_manager)
        list(name = name, table = omicNormRuvMarkTable(design$tables[[name]],
            omicNormRuvHeadTechnicalReplicates(workflowData$state_manager),
            batch = omicNormRuvHeadBatchDeclaration(workflowData$state_manager),
            controls = length(workflowData$ruv_control_list) > 0L))
    })
    # VAL-832: the sentence on the default follows the route's table (DIA with limpa opens on RUV, the others on no RUV).
    if (!is.null(output)) {
        output$ruv_design_now <- shiny::renderText({
            table <- shown_table()$table
            id <- input$ruv_design %||% table$selected
            label <- Find(\(option) identical(option$id, id), table$options)$label %||% ""
            # The choice is not the run: the approach of the last run is named beside it.
            ran <- normData$ruv_design_result$design
            last <- if (length(ran) == 1L) Find(\(option) identical(option$id, ran),
                design$tables[[shown_table()$name]]$options)$label
            if (is.null(last)) label else sprintf("%s (last run: %s)", label, last)
        })
        output$ruv_batch_gap <- shiny::renderUI({
            offered <- omicGuiRuvBatchOptionsEnabled() && any(vapply(design$tables[[shown_table()$name]]$options,
                \(option) option$id %in% c("batch_in_model", "groups_all_features_batch"), NA))
            text <- if (offered) omicNormRuvBatchGapText(omicsHeadBatchGap(workflowData$state_manager))
            if (!is.null(text)) shiny::helpText(text)
        })
        output$ruv_search_note <- shiny::renderUI({
            note <- omicNormRuvSearchNote(normData$ruv_design_result, shown_table()$table$features)
            if (!is.null(note)) shiny::helpText(note)
        })
        output$ruv_apply_hint <- shiny::renderUI({
            texts <- shown_table()$table$texts
            # `texts` is a named character vector: `[[` on a name it lacks is an error, not NULL.
            shiny::tags$span(if ("apply_hint" %in% names(texts)) texts[["apply_hint"]] else sprintf("Then press '%s'.", run_label))
        })
        # The sentence is shown only while it is true of the pre-selection: with a supplied control list it is not
        # shown on any route, and with technical replicates pre-selected only where a sentence for that exists.
        output$ruv_default_note <- shiny::renderUI({
            table <- shown_table()$table
            text <- switch(as.character(table$selected), technical_replicates = table$texts[["default_technical_replicates"]],
                batch_in_model = table$texts[["default_batch_in_model"]], supplied_controls = NULL, table$texts[["default_none"]])
            # G3-07: whether the batch the user entered is in the test, for the approach selected.
            used <- omicNormRuvBatchUseNote(table, input$ruv_design %||% table$selected,
                formula = !identical(names(design$tables), "genes"))
            # G3-08 (S-10): one sentence for the user who is not sure, on every route.
            sure <- paste(c(text, "If you are not sure, keep the default."), collapse = " ")
            if (is.null(used)) return(shiny::helpText(sure))
            shiny::tagList(shiny::helpText(sure), shiny::helpText(used))
        })
    }
    shown <- shiny::reactiveVal(omicNormRuvAvailabilityKey(names(design$tables)[[1L]],
        omicNormRuvMarkTable(design$tables[[1L]], technical = FALSE)))
    shiny::observe({
        current <- shown_table()
        key <- omicNormRuvAvailabilityKey(current$name, current$table)
        previous <- shiny::isolate(shown())
        if (identical(key, previous)) return(invisible(NULL))
        # KIT-314 (T5): a change only in the batch options keeps the user's still-available choice.
        batch_only <- identical(key[c("name", "closed", "selected")], previous[c("name", "closed", "selected")])
        omicNormRuvShowTable(session, design, current$table, kept = if (batch_only) shiny::isolate(input$ruv_design))
        shown(key)
    })
    # The page offers a design's rules itself; it is told the route's table.
    shiny::observe(session$sendCustomMessage("msr-ruv-k-rules", list(design = session$ns("ruv_design"),
        choices = omicNormRuvKRuleChoices(design, shown_table()$table))))
    # VAL-1254: a loaded session's options, after the tab has shown what this design offers (the lower priority).
    if (!is.null(normData)) shiny::observeEvent(normData$ruv_restore, {
        values <- normData$ruv_restore$values
        # The design first: the page sets that design's default rule when it changes, and the saved rule then follows.
        for (id in names(values)[order(names(values) != "ruv_design")]) session$sendInputMessage(id, list(value = values[[id]]))
        normData$session_filled <- values
        # Used up once the saved design shows: a later choice of design gets its own default rule.
        if (is.null(values$ruv_design) || identical(shiny::isolate(input$ruv_design), values$ruv_design)) normData$ruv_restore <- NULL
    }, priority = -10)
    if (!is.null(normData)) {
        trackSessionFilled(input, normData)
        shiny::observeEvent(workflowData$new_data_at, {
            normData$ruv_restore <- NULL
            normData$itsd_restore <- NULL
        })
        onBrowserCaughtUp(input, session, function() workflowData$new_data_at, "new_data_caught_up", function() {
            resetOmicNormFilledOptions(input, session, workflowData, design, shown_table()$table, normData$session_filled)
            normData$session_filled <- NULL
        })
    }
    # G2-31: the last choice that could be made, kept when an unavailable one is pressed.
    earlier <- new.env(parent = emptyenv())
    shiny::observeEvent(input$ruv_design, {
        table <- shown_table()$table
        option <- Find(\(option) identical(option$id, input$ruv_design), table$options)
        reason <- option$unavailable_now %||% (if (identical(option$status, "unavailable")) option$unavailable)
        if (!is.null(reason)) {
            # Not selectable here: said, and the earlier choice (else the default of this design) selected again.
            kept <- Find(\(option) identical(option$id, earlier$id), table$options)
            open <- !is.null(kept) && is.null(kept$unavailable_now) && !identical(kept$status, "unavailable")
            shiny::showNotification(paste0(table$texts[["not_available"]], " ", sub("\\.$", "", reason), ". ",
                if (open) "Your earlier choice is kept." else "The default is selected."), type = "warning", duration = 10)
            shiny::updateRadioButtons(session, "ruv_design", selected = if (open) earlier$id else table$selected)
            return(invisible(NULL))
        }
        earlier$id <- input$ruv_design
        restore <- shiny::isolate(normData$ruv_restore)$values
        if (identical(restore$ruv_design, input$ruv_design)) normData$ruv_restore <- NULL
    })
    invisible(NULL)
}

#' At a new import, put each option a session load filled back to what the page shows for this data and route, unless it
#' has since been changed by hand. `shinyjs::reset` restores the value a control was first built with, so the controls
#' the page sets again itself (the approach and its rule for k; on DIA with limpa the RUV mode and the between-sample
#' method) are set the way the page sets them; the others are reset.
#' @param input,session The module's.
#' @param workflowData The bus.
#' @param design The norm group's `ruv_design`.
#' @param table The marked table shown.
#' @param filled The values the load sent, named by input id.
#' @noRd
resetOmicNormFilledOptions <- function(input, session, workflowData, design, table, filled) {
    untouched <- function(id) !is.null(filled[[id]]) &&
        identical(as.character(shiny::isolate(input[[id]])), as.character(filled[[id]]))
    manager <- shiny::isolate(workflowData$state_manager)
    limpa <- identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")
    set <- character()
    if (untouched("ruv_design")) {
        shiny::updateRadioButtons(session, "ruv_design", selected = table$selected)
        set <- "ruv_design"
    }
    # A design without a k of its own leaves the rule's choice as the tab was built: that one is reset.
    approach <- if (length(set)) table$selected else shiny::isolate(input$ruv_design)
    if (untouched("ruv_k_rule") && length(Find(\(option) identical(option$id, approach), table$options)$k_rules)) {
        omicNormRuvShowKRules(session, design, table, approach)
        set <- c(set, "ruv_k_rule")
    }
    if (limpa && untouched("ruv_mode")) {
        shiny::updateRadioButtons(session, "ruv_mode", choices = protNormRuvModeChoices("DIA_LIMPA"), selected = "covariates")
        set <- c(set, "ruv_mode")
    }
    if (limpa && !is.null(filled[["norm_method"]])) {
        updateProtNormMethodSelector(session, manager)
        set <- c(set, "norm_method")
    }
    resetSessionFilledInputs(input, filled[setdiff(names(filled), set)])
}

#' G3-07. What the Normalization tab says about the batch for the approach selected: a batch entered and not used, or,
#' for TMT without one, what a plex is for. NULL otherwise. DRAFT wording for the owner.
#' @param table The marked table shown (the batch options are in it only when the design declares a batch).
#' @param selected The selected approach's id.
#' @noRd
omicNormRuvBatchUseNote <- function(table, selected, formula = TRUE) {
    ids <- c("batch_in_model", "groups_all_features_batch")
    if (any(vapply(table$options, \(option) option$id %in% ids, NA))) {
        if (checkmate::test_string(selected) && selected %in% ids) return(NULL)
        return(paste0("You entered a batch, but the approach selected here does not use it",
            if (formula) ", unless your formula contains it", "."))
    }
    # Only the TMT table opens on the batch.
    if (is.null(table$selected_with_batch) || !omicGuiRuvBatchOptionsEnabled()) return(NULL)
    paste("Did you measure more than one TMT plex? Enter the plex of each sample in Design, Assign Metadata,",
        "'Batch, plate or plex', and save the design again. Quality control and normalisation then have to be applied",
        "again. The plex can then be put in the statistical model. With a single plex you do not need it.")
}

#' The section's outputs of the last run (KIT-129 fourth pass item 3): under the options, what was done
#' (`ruv_design_summary`); in the RUV QC tab the estimated number's diagnostic per assay row (`plotRuvFactorCount`) and
#' the separation rule's plot when the run computed one. They read `normData$ruv_design_result`
#' (`omicNormRuvDesignResult`), which a run of a new design sets and a run of a legacy design clears.
#' @param output The module's output.
#' @param normData The tab's state.
#' @param design The norm group's `ruv_design`.
#' @param slots The tab's assay rows (`norm$assay_slots`).
#' @return NULL, invisibly.
#' @noRd
registerOmicNormRuvDesignOutputs <- function(output, normData, design, slots = 1L, input = NULL, workflowData = NULL) {
    presets <- omicNormRuvPresets(design)
    texts <- design$tables[[1L]]$texts
    # KIT-312 (section C): the list the design tab saved (bus field `ruv_control_list`), shown read only, and VAL-526's
    # count of the identifiers read from it under the box.
    output$ruv_control_list_readonly <- shiny::renderUI(omicNormControlListReadonlyTag(workflowData$ruv_control_list, texts))
    output$ruv_control_list_count <- shiny::renderUI(omicNormControlListCountTag(workflowData$ruv_control_list, texts))
    output$ruv_design_summary <- shiny::renderUI({
        workflowData$state_update_trigger
        omicNormRuvResultTags(normData$ruv_design_result, presets, texts, omicNormRuvHeadDesign(workflowData$state_manager))
    })
    # KIT-129 fifth pass item 5: the RUV QC tab's column of the check, from the same recorded values
    output$ruv_design_association_table <- shiny::renderTable({
        rows <- omicNormRuvAssociationRows(normData$ruv_design_result, texts)
        shiny::req(nrow(rows) > 0L)
        rows
    }, striped = TRUE, width = "100%")
    for (n in seq_len(slots %||% 1L)) local({
        slot <- n
        output[[sprintf("ruv_k_estimate_assay%d", slot)]] <- shiny::renderPlot({
            result <- normData$ruv_design_result
            estimate <- if (length(result$assays) >= slot) result$assays[[slot]]$estimate
            shiny::req(is.list(estimate))
            plotRuvFactorCount(estimate)
        }, alt = function() {
            result <- normData$ruv_design_result
            omicsRuvFactorCountAlt(if (length(result$assays) >= slot) result$assays[[slot]]$estimate)
        })
    })
    output$ruv_k_separation_plot <- shiny::renderPlot({
        plot <- normData$ruv_design_result$separation_plot
        shiny::req(!is.null(plot))
        if (inherits(plot, "grob")) grid::grid.draw(plot) else print(plot)
    }, alt = function() omicsRuvCancorAlt(normData$ruv_design_result$separation_plot))
    # KIT-129 fifth pass item 4: per assay row, the separation rule's plot of a lipid/metab run that computed it
    if ((slots %||% 1L) > 1L) for (n in seq_len(slots)) local({
        slot <- n
        output[[sprintf("ruv_k_separation_assay%d", slot)]] <- shiny::renderPlot({
            result <- normData$ruv_design_result
            plot <- if (length(result$assays) >= slot) result$assays[[slot]]$separation_plot
            shiny::req(!is.null(plot))
            if (inherits(plot, "grob")) grid::grid.draw(plot) else print(plot)
        }, alt = function() {
            result <- normData$ruv_design_result
            omicsRuvCancorAlt(if (length(result$assays) >= slot) result$assays[[slot]]$separation_plot)
        })
    })
    invisible(NULL)
}

#' What a run of a new design did, in the panel's words (KIT-129 fourth pass item 3): the approach, per assay k with the
#' rule that gave it (the estimated number beside a typed k, decision M33), or why no factor was removed; the replicate
#' sets; the seed.
#' @param result `omicNormRuvDesignResult`'s value, or NULL (nothing shown).
#' @param presets The design group's presets by id.
#' @param texts The table's texts.
#' @return A tag, or NULL.
#' @noRd
omicNormRuvResultTags <- function(result, presets, texts, head_design = NULL, features = "features") {
    if (is.null(result)) return(NULL)
    line <- \(...) shiny::tags$p(...)
    text <- \(key) if (checkmate::test_string(key) && key %in% names(texts)) texts[[key]]
    label <- presets[[result$design]]$label %||% result$design
    assays <- result$assays
    several <- length(assays) > 1L
    k_lines <- lapply(names(assays), function(name) {
        assay <- assays[[name]]
        prefix <- if (several) paste(texts[["result_assay"]], name, "-") else NULL
        if (!isTRUE(assay$applied)) return(line(paste(c(prefix, texts[["result_not_applied"]], assay$reason), collapse = " ")))
        rule <- text(paste0("result_rule_", result$k_rule)) %||% result$k_rule
        beside <- if (identical(result$k_rule, "user")) {
            if (!is.na(assay$k_estimate %||% NA)) paste0("; ", texts[["result_k_estimate"]], " ", assay$k_estimate) else
                if (!is.null(assay$k_estimate_reason) && !is.na(assay$k_estimate_reason))
                    paste0("; ", texts[["result_k_estimate_none"]], " ", assay$k_estimate_reason)
        }
        line(paste(c(prefix, texts[["result_k"]], paste0(assay$k, " (", rule, beside, ")")), collapse = " "))
    })
    # KIT-129 fifth pass item 3: a supplied list, how much of it the data holds and the controls used per assay.
    list_lines <- if (!is.null(result$control_list)) c(list(line(paste(sprintf(texts[["result_list"]], result$control_list$listed,
        result$control_list$listed - result$control_list$unmatched - (result$control_list$itsd %||% 0L)),
        if (length(result$control_list$itsd)) sprintf(texts[["result_list_itsd"]], as.integer(result$control_list$itsd)),
        if (length(result$control_list$kept) && result$control_list$kept > 0L)
            sprintf(texts[["result_list_kept"]], as.integer(result$control_list$kept))))),
        # KIT-322: one line per sentence of a list the accession clean-up's key map translated (none for any other run)
        lapply(omicNormRuvTranslationText(result$control_list, texts, assays), line), lapply(names(assays), function(name) {
            if (is.null(assays[[name]]$control_count)) return(NULL)
            line(paste(c(if (several) paste(texts[["result_assay"]], name, "-"), texts[["result_controls"]], assays[[name]]$control_count),
                collapse = " "))
        }))
    sets <- text(paste0("result_sets_", result$replicate_structure))
    # KIT-129 fourth pass item 4 (sixth pass, M35, M36): the check that a factor follows the groups, per assay: detectable
    # or not against the approach's detection limit, the value without a verdict where none applies, and under a legacy
    # design that it is not available.
    association_lines <- lapply(names(assays), function(name) {
        a <- assays[[name]]$association
        words <- omicNormRuvAssociationText(a, texts, result$route)
        if (is.null(words)) return(NULL)
        prefix <- if (several) paste(texts[["result_assay"]], name, "-") else NULL
        if (ruvAssociationIsAssociated(a$ruv_group_association_outcome, a$ruv_group_association, a$ruv_group_association_reference)) {
            return(shiny::tags$p(class = "ruv-design-warning", role = "alert", shiny::tags$strong(paste(c(prefix, words), collapse = " "))))
        }
        line(paste(c(prefix, words), collapse = " "))
    })
    # KIT-313: the joint check of the factors against the groups (the design first_pass_nulls only), per assay.
    correlation_lines <- lapply(names(assays), function(name) {
        words <- omicNormRuvDesignCorrelationText(assays[[name]]$design_correlation)
        if (is.null(words)) return(NULL)
        prefix <- if (several) paste(texts[["result_assay"]], name, "-") else NULL
        text <- paste(c(prefix, words), collapse = " ")
        if (isTRUE(assays[[name]]$design_correlation$ruv_design_correlation_outcome %in% c("warning", "refusal"))) {
            return(shiny::tags$p(class = "ruv-design-warning", role = "alert", shiny::tags$strong(text)))
        }
        line(text)
    })
    shiny::tags$div(class = "ruv-design-result", `aria-live` = "polite",
        shiny::tags$h5(texts[["result_heading"]]),
        line(texts[["result_design"]], label),
        if (identical(result$design, "none")) line(texts[["result_none"]]) else k_lines,
        list_lines,
        if (!identical(result$design, "none") && !is.null(sets)) line(sets),
        if (!is.na(result$seed %||% NA) && result$k_rule %in% c("num_sv_be", "user")) line(texts[["result_seed"]], result$seed),
        association_lines,
        correlation_lines,
        omicNormRuvPlannedDfTags(result, head_design, texts, features),
        if (isTRUE(result$legacy)) line(texts[["association_legacy"]]),
        # KIT-400 (DRAFT): a run of the approach of earlier versions says that this version no longer offers it. A Skip
        # run sets a `none` result (omicNormSkipEntry()) whose `legacy` is FALSE, so it never reaches this line.
        if (isTRUE(result$legacy)) line(texts[["result_legacy_earlier"]]))
}

#' KIT-331 (VAL-810): what the differential model will have left with the run's k factors (and the declared batch, when
#' the option puts it in the model): the planned count, per assay, from the head's design with the groups as the model.
#' The first model, not the DA tab's formula (the DA tab shows the run's own count). NULL without a design, a legacy run,
#' or an assay without factors.
#' @param result The run's result. @param head_design `omicNormRuvHeadDesign`'s value, or NULL.
#' @param texts,features As `daResidualDfLines`.
#' @noRd
omicNormRuvPlannedDfTags <- function(result, head_design, texts, features = "features") {
    if (is.null(head_design) || isTRUE(result$legacy) || identical(result$design, "none")) return(NULL)
    batch_in_model <- identical(result$design, "batch_in_model")
    entries <- lapply(result$assays, function(assay) {
        if (!isTRUE(assay$applied)) return(NULL)
        formula <- paste("~ 0 +", head_design$group_id, if (batch_in_model) "+ batch")
        daModelResidualDfPlanned(head_design$design, formula, assay$k, head_design$group_id,
            if (batch_in_model) "batch")
    })
    entries <- Filter(Negate(is.null), entries)
    if (!length(entries)) return(NULL)
    names(entries) <- names(result$assays)[vapply(result$assays, function(assay) isTRUE(assay$applied), NA)]
    daResidualDfTags(entries, texts, features, batch = FALSE, lead = texts[["da_df_planned_lead_run"]])
}

#' The joint check of the estimated factors against the groups in the panel's words (KIT-313 3.2; DRAFT wording, the owner's,
#' VAL-41): the canonical correlation to 3 decimals and, against the bound that applied, whether it is above it. NULL
#' without a value.
#' @param check The recorded check (`ruvDesignCorrelationFieldNames()`), or NULL.
#' @noRd
omicNormRuvDesignCorrelationText <- function(check) {
    value <- check[["ruv_design_correlation", exact = TRUE]]
    if (is.null(value) || is.na(value)) return(NULL)
    bound <- check[["ruv_design_correlation_bound", exact = TRUE]] %||% NA_real_
    outcome <- check[["ruv_design_correlation_outcome", exact = TRUE]] %||% ""
    inside <- identical(check[["ruv_design_correlation_warning_domain", exact = TRUE]], "inside") ||
        identical(check[["ruv_design_correlation_refusal_domain", exact = TRUE]], "inside")
    sprintf("Together, the estimated factors have a correlation of %.3f with your groups%s.", value, if (is.na(bound)) "" else
        switch(outcome, warning = , refusal = sprintf(", above %.3f%s", bound, if (inside) " (checked bound for this design)" else
            " (what unrelated factors reach in about 5 in 100 cases)"), sprintf(", not above %.3f", bound)))
}

#' The check that a factor follows the groups in the panel's words (KIT-129 fourth pass item 4; fifth pass item 5: shared
#' by the panel, the RUV QC tab's table and the DA tab's line; sixth pass, M35 and M36: a detection limit; KIT-400
#' (M3b): the simulated false discovery proportions are no longer shown): the recorded value and limit to 3
#' decimals; NULL without a value or for another outcome.
#' @param a The recorded check (`ruvGroupAssociationRecordFields`). @param texts The table's texts.
#' @param route The result's route (`dia_limpa` adds its sentence).
#' @noRd
omicNormRuvAssociationText <- function(a, texts, route = NA_character_) {
    if (is.null(a) || is.na(a$ruv_group_association %||% NA)) return(NULL)
    value <- sprintf("%.3f", a$ruv_group_association)
    limit <- sprintf("%.3f", a$ruv_group_association_threshold %||% NA_real_)
    typed <- if (identical(a$ruv_group_association_basis, "typed_k_equals_estimated_number")) texts[["association_typed_k_equals"]]
    words <- switch(a$ruv_group_association_outcome %||% "",
        detectable = if (!ruvAssociationIsAssociated("detectable", a$ruv_group_association, a$ruv_group_association_reference)) {
            sprintf(texts[["association_within_range"]], value, limit, sprintf("%.3f", a$ruv_group_association_reference))
        } else sprintf(texts[["association_detectable"]], value, limit),
        not_detectable = sprintf(texts[["association_not_detectable"]], value, limit),
        no_limit = if (identical(route, "dia_limpa")) sprintf(texts[["association_dia_limpa"]], value) else
            sprintf(texts[["association_no_limit"]], value),
        NULL)
    if (is.null(words)) return(NULL)
    paste(c(words, typed), collapse = " ")
}

#' The RUV QC tab's table of the check (KIT-129 fifth pass item 5, ticket section 3 (2)): one row per assay with a
#' recorded value, its column the panel's words for it; the assay column only where the omic has several assays.
#' @param result `omicNormRuvDesignResult`'s value, or NULL. @param texts The table's texts.
#' @return A data frame, with no row when there is nothing to show.
#' @noRd
omicNormRuvAssociationRows <- function(result, texts) {
    assays <- result$assays %||% list()
    words <- lapply(assays, function(assay) omicNormRuvAssociationText(assay$association, texts, result$route))
    shown <- names(Filter(Negate(is.null), words))
    rows <- stats::setNames(data.frame(unlist(words[shown], use.names = FALSE) %||% character(), stringsAsFactors = FALSE),
        texts[["association_column"]])
    if (length(assays) > 1L) rows <- cbind(stats::setNames(data.frame(shown, stringsAsFactors = FALSE), texts[["result_assay"]]), rows)
    rows
}

#' One run's result for the panel (KIT-129 fourth pass item 3), in one shape for every omic.
#' @param design The design's id. @param k_rule The k rule. @param seed The count's seed, or NA.
#' @param replicate_structure `group`, `technical_replicates` or NA.
#' @param assays Per assay (one, `all`, outside lipid/metab): `k`, `k_estimate` (beside a typed k), `k_estimate_reason`,
#'   `applied`, `reason`, `estimate` (the count's record for `plotRuvFactorCount`, or NULL).
#' @param separation_plot The separation rule's plot of the run, or NULL.
#' @param control_list A supplied list (KIT-129 fifth pass item 3): `list(listed, unmatched)`, the counts; NULL otherwise.
#'   Its assays carry `control_count`, the controls used.
#' @noRd
omicNormRuvDesignResult <- function(design, k_rule, seed, replicate_structure, assays, separation_plot = NULL, route = NA_character_,
    legacy = FALSE, control_list = NULL) {
    list(design = design, k_rule = k_rule %||% NA_character_, seed = seed %||% NA_integer_,
        replicate_structure = replicate_structure %||% NA_character_, assays = assays, separation_plot = separation_plot, route = route,
        legacy = legacy, control_list = control_list)
}

#' A product's supplied list for the panel (KIT-129 fifth pass item 3): its counts, or NULL without one.
#' @param record The product's record of the list (`ruv_control_list_count`, `ruv_control_list_unmatched`).
#' @noRd
omicNormRuvControlList <- function(record) {
    if (is.null(record$ruv_control_list_count)) return(NULL)
    out <- list(listed = as.integer(record$ruv_control_list_count), unmatched = length(record$ruv_control_list_unmatched))
    # KIT-312: the controls kept through a quality filter they failed, when the record states it
    if (!is.null(record$ruv_control_count_kept_by_exemption)) out$kept <- as.integer(record$ruv_control_count_kept_by_exemption)
    # KIT-312 (ticket 3.7): the listed identifiers ITSD normalisation removed as internal standards
    if (length(record$ruv_control_list_removed_as_itsd)) out$itsd <- length(record$ruv_control_list_removed_as_itsd)
    # KIT-322: what the accession clean-up's key map did to the list, when the record states it
    if (!is.null(record$ruv_control_list_translated)) {
        out$translated <- as.integer(record$ruv_control_list_translated)
        out$reasons <- vapply(RUV_CONTROL_NOT_FOUND_REASONS, function(reason)
            as.integer(record$ruv_control_list_not_found_reasons[[reason]] %||% 0L), integer(1))
        out$left_out <- as.integer(record$ruv_control_rows_left_out_merged %||% 0L)
    }
    out
}

#' The sentences of a list the accession clean-up's key map translated (KIT-322, drafts for the owner's wording pass).
#' @param control_list `omicNormRuvControlList()`'s value. @param texts The panel's texts. @param assays The result's assays.
#' @return Character (possibly empty).
#' @noRd
omicNormRuvTranslationText <- function(control_list, texts, assays) {
    if (is.null(control_list$translated)) return(character())
    rows <- assays[[1L]]$control_count
    c(if (control_list$translated > 0L) sprintf(texts[["result_list_translated"]], control_list$translated),
        if (sum(control_list$reasons) > 0L) do.call(sprintf, c(list(texts[["result_list_not_found"]], sum(control_list$reasons)),
            as.list(unname(control_list$reasons)))),
        if (control_list$translated > 0L && length(rows) && !is.na(rows)) sprintf(texts[["result_list_controls"]], as.integer(rows)),
        if (control_list$left_out > 0L) sprintf(texts[["result_list_merged"]], control_list$left_out))
}

#' A run of a legacy design, for the panel (KIT-129 fourth pass item 4): its name and that the check is not available.
#' @noRd
omicNormRuvLegacyResult <- function(design = "legacy") omicNormRuvDesignResult(design, NA, NA, NA, list(), legacy = TRUE)

#' Set the tab's last-run result (KIT-129 fourth pass item 3); nothing with the gate off.
#' @param normData The tab's state. @param result The result, or NULL (a legacy run: the summary is cleared).
#' @param omic The omic, for the gate's default.
#' @noRd
omicNormSetRuvDesignResult <- function(normData, result, omic = NULL) {
    if (!omicGuiRuvDesignEnabled(omic) || is.null(normData)) return(invisible(NULL))
    normData$ruv_design_result <- result
    normData$ruv_record_result <- NULL # a run's own result, not a reopened record's
    invisible(result)
}

#' The result of the classic normalisation's product (KIT-129 fourth pass item 3); NULL for today's design.
#' @param saved The product's value (`diaNormalizationOperation`).
#' @noRd
protNormRuvDesignResult <- function(saved) {
    design <- saved$parameters$ruv_design
    if (is.null(design)) return(omicNormRuvLegacyResult())
    r <- saved$ruv_result
    if (identical(design, "none")) return(omicNormRuvDesignResult("none", NA, NA, NA, list()))
    applied <- isTRUE(r$ruv_applied)
    omicNormRuvDesignResult(design, r$ruv_k_rule, r$ruv_k_seed, saved$ruv_model$replicate_structure,
        list(all = list(k = if (applied) saved$best_k else 0L, k_estimate = r$ruv_k_estimate, k_estimate_reason = r$ruv_k_estimate_reason,
            applied = applied, reason = r$ruv_not_applied_reason, estimate = r$k_estimate, association = r$ruv_group_association,
            design_correlation = r$ruv_first_pass, control_count = if (!is.null(r$ruv_control_list_count)) saved$ruv_model$control_count)),
        separation_plot = if (identical(r$ruv_k_rule, "sweep_bounded")) r$best_cancor_plot, control_list = omicNormRuvControlList(r))
}

#' The result of DIA with limpa's RUV covariates product (KIT-129 fourth pass item 3); NULL for today's rule.
#' @param saved The product's value. @param design The panel's design id (the route's product names its control rule only).
#' @noRd
diaRuvDesignResult <- function(saved, design) {
    if (is.null(saved$ruv_control_rule)) return(omicNormRuvLegacyResult(if (identical(saved$ruv_mode, "correction")) "legacy_correction" else "legacy"))
    r <- saved$ruv_result
    applied <- isTRUE(saved$ruv_applied)
    result <- omicNormRuvDesignResult(design %||% saved$ruv_control_rule, saved$ruv_k_rule, saved$parameters$ruv_k_seed,
        saved$replicate_structure, list(all = list(k = saved$best_k, k_estimate = saved$ruv_k_estimate,
            k_estimate_reason = r$ruv_k_estimate_reason, applied = applied, reason = saved$ruv_not_applied_reason, estimate = r$k_estimate,
            association = r$ruv_group_association, design_correlation = r$ruv_first_pass)),
        separation_plot = r$k_sweep$cancor_plot, route = "dia_limpa")
    if (identical(saved$ruv_mode, "correction")) result$corrected <- TRUE
    result
}

#' The result of the lipid/metab new design's RUV product (KIT-129 fourth pass item 3), per assay; NULL for today's.
#' @param value The product's value (`omicsRuvDesignOperation`).
#' @noRd
omicsRuvDesignResult <- function(value) {
    design <- value$ruv_design
    if (is.null(design)) return(omicNormRuvLegacyResult())
    if (identical(design, "none")) return(omicNormRuvDesignResult("none", NA, NA, NA, list()))
    assays <- lapply(stats::setNames(names(value$factors), names(value$factors)), function(assay) {
        record <- value$factors[[assay]]
        list(k = record$k, k_estimate = record$ruv_k_estimate, k_estimate_reason = record$k_estimate_reason,
            applied = isTRUE(value$ruv_applied[[assay]]), reason = record$reason, estimate = value$k_estimate[[assay]],
            association = record$ruv_group_association, design_correlation = record$ruv_first_pass,
            control_count = if (!is.null(value$ruv_control_list_count)) value$control_count[[assay]],
            separation_plot = value$separation_plots[[assay]])
    })
    omicNormRuvDesignResult(design, value$ruv_k_rule, value$ruv_k_seed, value$ruv_replicate_structure, assays,
        control_list = omicNormRuvControlList(value))
}

#' The result of the transcriptomics declared choice (KIT-129 fourth pass item 3).
#' @param value The choice's value (`trxChooseRuvDesign`, the declared `trx_ruv_grid` product).
#' @param outcomes The RUVs step's outcomes (`trx_ruvs`; item 4: the factor-tied-to-groups check), or NULL.
#' @noRd
trxRuvDesignResult <- function(value, outcomes = NULL) {
    d <- value[["ruv_design", exact = TRUE]]
    if (is.null(d)) return(omicNormRuvLegacyResult())
    if (identical(d$id, "none")) return(omicNormRuvDesignResult("none", NA, NA, NA, list()))
    omicNormRuvDesignResult(d$id, d$k_rule, value$k_record$k_seed %||% value$settings$ruv_k_seed,
        if (identical(d$method, "RUVs")) "group", list(all = list(k = d$k, k_estimate = value$k_record$k_estimate,
            k_estimate_reason = value$k_record$k_estimate_reason, applied = isTRUE(d$applied), reason = d$reason,
            estimate = value$k_estimate, association = if (!is.null(outcomes$ruv_group_association_outcome))
                outcomes[ruvGroupAssociationRecordFields],
            design_correlation = if (!is.null(outcomes$ruv_design_correlation_outcome)) outcomes[ruvDesignCorrelationFieldNames()])),
        # KIT-129 fifth pass item 4: the separation rule's plot, where the run computed the rule
        separation_plot = value[["separation_plot", exact = TRUE]],
        # KIT-312: the supplied list's counts, with the controls kept through the filters
        control_list = if (identical(d$control_rule, "supplied_list")) omicNormRuvControlList(list(
            ruv_control_list_count = length(unique(value$settings$ruv_control_ids %||% character())),
            ruv_control_list_unmatched = d$unmatched, ruv_control_count_kept_by_exemption = outcomes$ruv_control_count_kept_by_exemption)))
}

#' Why an option cannot be chosen on this session (KIT-129 fourth pass item 2): the reason the run path does not take
#' it on this route, or its precondition on the design (technical replicates declared, or not); NULL when it can.
#' An option the table marks unavailable carries its own reason (`unavailable`) and is disabled as rendered.
#' @param option A preset of the table.
#' @param table Its table (its `texts`).
#' @param technical Whether the session's design declares technical replicates.
#' @return One string, or NULL.
#' @noRd
omicNormRuvUnavailableReason <- function(option, table, technical) {
    if (identical(option$status, "unavailable")) return(NULL)
    if (!is.null(option$not_offered)) return(option$not_offered)
    needs <- option$needs
    if (identical(needs, "technical_replicates") && !isTRUE(technical)) return(table$texts[["no_technical_replicates"]])
    if (identical(needs, "no_technical_replicates") && isTRUE(technical)) return(table$texts[["technical_replicates_declared"]])
    NULL
}

#' A table as shown on this session (KIT-129 fourth pass item 2): each option that cannot be chosen carries its
#' reason (`unavailable_now`), and the selection is the default of this design: the design for technical replicates
#' when the design declares them (decision M6), else the table's (the recommended design, decision M2).
#' @param table A preset table.
#' @param technical Whether the session's design declares technical replicates.
#' @param controls Whether the design tab left a supplied control list on the bus (KIT-312, VAL-560 A): then
#'   `supplied_controls` is the selection where the table offers it, so the default run is the one the list is for.
#' @return The table.
#' @noRd
omicNormRuvMarkTable <- function(table, technical, controls = FALSE, batch = NULL) {
    # KIT-400 (M3a): the approach of earlier versions is not offered on screen. Its rows stay in the table (the record
    # for the supplement) and the run path still reads them (`omicNormRuvRunTable()`, replay).
    table$options <- Filter(\(option) !identical(option$tier, "legacy"), table$options)
    table$options <- lapply(table$options, function(option) {
        option$unavailable_now <- omicNormRuvUnavailableReason(option, table, technical)
        option
    })
    table$options <- omicNormRuvMarkBatchOptions(table$options, table$texts, batch, controls)
    preferred <- if (isTRUE(technical)) table$selected_with_technical_replicates
    open <- vapply(table$options, \(option) is.null(option$unavailable_now) && !identical(option$status, "unavailable"), NA)
    ids <- vapply(table$options, `[[`, character(1), "id")
    # KIT-441 (VAL-1003): on a table that names one (the TMT route's), the batch option selected when it is open, that is
    # when the design declares an estimable batch; it comes before the technical-replicate default. A supplied control
    # list closes it (`omicNormRuvMarkBatchOptions()`) and still selects `supplied_controls` below.
    with_batch <- table$selected_with_batch
    use_batch <- !is.null(with_batch) && with_batch %in% ids[open]
    table$selected <- if (use_batch) with_batch else if (!is.null(preferred) && preferred %in% ids[open]) preferred else
        if (table$selected %in% ids[open]) table$selected else table$recommended
    if (isTRUE(controls) && "supplied_controls" %in% ids[open]) {
        table$selected <- "supplied_controls"
    }
    # G3-08, G4-13 (S-10): a word of advice on every row, and the selected row says that it is the default.
    table$options <- lapply(table$options, function(option) {
        default <- identical(option$id, table$selected)
        option$advice <- if (default) "Default" else omicNormRuvAdvice(option, table$features)
        if (default) option$note <- paste(option$note, "This is the default for your design.")
        option
    })
    table
}

#' What the search over control proteins of the RUV QC tab chose in the last run (G3-08). NULL before a run, after a run
#' without RUV and for other omics than proteomics.
#' @param result `omicNormRuvDesignResult`'s value, or NULL. @param features The omic's features in words.
#' @return One string, or NULL.
#' @noRd
omicNormRuvSearchNote <- function(result, features) {
    if (is.null(result) || !identical(features, "proteins") || identical(result$design, "none")) return(NULL)
    if (isTRUE(result$legacy)) return("In this run it chose the controls and the number of factors.")
    if (identical(result$k_rule, "sweep_bounded")) return("In this run it chose the number of factors.")
    "In this run it did not choose the number of factors or the controls."
}

#' The word in the list's "Advice" column for a row that is not the default (G4-13, S-10).
#' @param option A preset of a table. @param features The omic's features in words.
#' @return One string.
#' @noRd
omicNormRuvAdvice <- function(option, features) {
    # No advice to choose an approach that cannot be chosen; its reason stands in the note.
    if (!is.null(option$unavailable_now) || identical(option$status, "unavailable")) return("Not available")
    against <- regmatches(option$note %||% "", regexec("^Not advised for ([^.:]+)", option$note %||% ""))[[1L]]
    if (length(against)) return(paste("Not advised for", against[[2L]]))
    switch(option$id, groups_all_features = "First choice when RUV is needed",
        technical_replicates = "Only if your design has them",
        batch_in_model = , groups_all_features_batch = "If you entered a batch",
        supplied_controls = "Only if you have such a list",
        first_pass_nulls = paste("Only if few", features %||% "features",
            "change and your groups are spread evenly over the batches"),
        none = "If you expect no unwanted variation", "Optional")
}

#' KIT-314 (VAL-560 B, C), KIT-441. The two batch options on this session: dropped unless the design section is on
#' (`omicGuiRuvBatchOptionsEnabled()`) and the design declares a batch; otherwise open when the declaration is estimable, and closed with the reason (the pairs that cannot
#' be separated, too few degrees of freedom, a supplied control list) when it is not. Another reason already set (the
#' technical-replicate precondition) stays.
#' @param options The table's options. @param texts The table's texts.
#' @param batch `omicBatchDeclaration()`'s value, or NULL. @param supplied Whether a supplied control list is held.
#' @return The options.
#' @noRd
omicNormRuvMarkBatchOptions <- function(options, texts, batch, supplied = FALSE) {
    ids <- c("batch_in_model", "groups_all_features_batch")
    is_batch <- vapply(options, \(option) option$id %in% ids, NA)
    if (!any(is_batch)) return(options)
    if (!omicGuiRuvBatchOptionsEnabled() || !isTRUE(batch$declared)) return(options[!is_batch])
    pairs <- paste(batch$inestimable_pairs$group_a, batch$inestimable_pairs$group_b, sep = " and ")
    why <- function(id) {
        if (isTRUE(supplied)) return(texts[["batch_supplied_list"]])
        if (identical(batch$class, "aliased")) return(sprintf(texts[["batch_aliased"]], paste(pairs, collapse = ", ")))
        if (identical(batch$class, "too_few_df")) return(texts[["batch_too_few_df"]])
        if (identical(id, "groups_all_features_batch") && batch$residual_df - 1L < 1L) return(texts[["batch_combined_too_few_df"]])
        NULL
    }
    lapply(options, function(option) {
        if (option$id %in% ids && is.null(option$unavailable_now)) option$unavailable_now <- why(option$id)
        option
    })
}

#' The design table (every row) and slots of the head state, from the state's metadata and design table only; NULL
#' without a session state or when it cannot be read.
#' @param manager The bus's state manager.
#' @noRd
omicsHeadStateDesign <- function(manager) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    tryCatch(withWorkflowStateScope(manager, function() {
        reference <- getWorkflowStateReference(manager)
        if (is.null(reference)) return(NULL)
        spec <- readWorkflowStateMetadata(manager, reference)$data
        list(design = as.data.frame(materializeWorkflowTable(manager$.context, spec$components$design_matrix)),
            slots = spec$slots)
    }), error = function(error) NULL)
}

#' KIT-314, KIT-441. The declaration of the head state's design (`omicBatchDeclaration`); NULL with the design section off,
#' without a session state or when it cannot be read.
#' @param manager The bus's state manager.
#' @noRd
omicNormRuvHeadBatchDeclaration <- function(manager) {
    if (!omicGuiRuvBatchOptionsEnabled()) return(NULL)
    head <- omicsHeadStateDesign(manager)
    if (is.null(head)) return(NULL)
    # VAL-1257: the batch is judged on the ordinary samples, as the run judges it.
    tryCatch(omicBatchDeclaration(omicsOrdinaryRows(head$design), head$slots$group_id %||% "group"),
        error = function(error) NULL)
}

#' The samples without a batch in the head state's design, where others have one; `character(0)` otherwise.
#' @param manager The bus's state manager.
#' @noRd
omicsHeadBatchGap <- function(manager) {
    head <- omicsHeadStateDesign(manager)
    if (is.null(head)) return(character(0))
    omicsBatchGapSamples(omicsOrdinaryRows(head$design), head$slots$sample_id %||% "Run",
        head$slots$group_id %||% "group")
}

#' The line under the RUV options where the two batch options are missing because of a partly entered batch.
#' @param missing The samples without a batch. @return The sentence, or NULL.
#' @noRd
omicNormRuvBatchGapText <- function(missing) {
    if (!length(missing)) return(NULL)
    # DRAFT wording for the owner.
    sprintf("The options with batch are not offered: %s %s no batch. Enter it on the Design page and save.",
        omicsDesignNameList(missing, 10L), if (length(missing) == 1L) "has" else "have")
}

#' What decides whether the options are shown again: the table's name, the options that cannot be chosen, the selection
#' and (KIT-314) the batch options' presence and reasons.
#' @noRd
omicNormRuvAvailabilityKey <- function(name, table) {
    batch_ids <- c("batch_in_model", "groups_all_features_batch")
    is_batch <- vapply(table$options, \(option) option$id %in% batch_ids, NA)
    reasons <- \(options) vapply(options, \(option) option$unavailable_now %||% "", character(1))
    list(name = name, closed = reasons(table$options[!is_batch]), selected = table$selected,
        batch = stats::setNames(reasons(table$options[is_batch]), vapply(table$options[is_batch], `[[`, character(1), "id")))
}

#' Whether the head state's design declares technical replicates (the kernels' rule,
#' `resolveProtTechnicalReplicateBlock`), from the state's metadata and its design table only; FALSE without a
#' session state or when it cannot be read.
#' @param manager The bus's state manager.
#' @return One logical.
#' @noRd
omicNormRuvHeadTechnicalReplicates <- function(manager) {
    if (!inherits(manager, "DIAStateAdapter")) return(FALSE)
    tryCatch(withWorkflowStateScope(manager, function() {
        reference <- getWorkflowStateReference(manager)
        if (is.null(reference)) return(FALSE)
        spec <- readWorkflowStateMetadata(manager, reference)$data
        design <- omicsOrdinaryRows(as.data.frame(materializeWorkflowTable(manager$.context, spec$components$design_matrix)))
        isTRUE(resolveProtTechnicalReplicateBlock(design, spec$slots$group_id %||% NA_character_,
            spec$slots$technical_replicate_id %||% NA_character_, check = FALSE)$technical)
    }), error = function(error) FALSE)
}

#' The identifiers typed in the RUV control list box (KIT-307, VAL-523): one identifier per line. The text is split on
#' line breaks only (`\r\n`, `\n`, `\r`); each line is trimmed, empty lines are dropped, and spaces, commas and
#' semicolons inside a line stay part of the identifier (metabolite names such as `Taurocholic acid` hold spaces).
#' A list typed with commas is therefore one identifier, which does not match and is refused by the run.
#' @param text The box's text, or NULL.
#' @return The distinct identifiers in entry order (`character(0)` when the box is empty).
#' @noRd
omicNormParseControlList <- function(text) {
    lines <- trimws(strsplit(paste(text, collapse = "\n"), "\r\n|\n|\r")[[1L]], whitespace = "[[:space:]]")
    unique(lines[nzchar(lines)])
}

#' KIT-312 (section C). The supplied control list as the normalisation tab shows it: the identifiers the design tab saved,
#' one per line, in a box that cannot be edited; a plain note when none were entered.
#' @param listed The bus field `ruv_control_list` (identifiers), or NULL.
#' @param texts The table's texts.
#' @return A tag.
#' @noRd
omicNormControlListReadonlyTag <- function(listed, texts) {
    ids <- omicNormParseControlList(listed)
    if (!length(ids)) return(shiny::helpText(texts[["control_list_readonly_empty"]]))
    shiny::tagList(shiny::tags$label(texts[["control_list_readonly"]]),
        shiny::tags$textarea(paste(ids, collapse = "\n"), readonly = "readonly", rows = 4L, class = "form-control",
            style = "width: 100%;"))
}

#' KIT-312 (section C). The module's input for a run, with the control list the design tab saved (bus field
#' `ruv_control_list`) as `ruv_control_list`, the text the run path reads. A bus without a list leaves the input's own
#' value (a test's, or a replayed setting; the app's tab has no such input any more).
#' @param input The module's input, or a list with its values.
#' @param workflowData The bus.
#' @return A list of the input's values (the input itself when it cannot be read as one).
#' @noRd
omicNormRuvInput <- function(input, workflowData) {
    values <- if (inherits(input, "reactivevalues")) shiny::isolate(shiny::reactiveValuesToList(input)) else input
    listed <- workflowData$ruv_control_list
    if (length(listed) && is.list(values)) values[["ruv_control_list"]] <- paste(listed, collapse = "\n")
    values
}

#' The unwanted-variation options of a run as the tab's inputs hold them (VAL-1254): a session keeps them and puts them
#' back.
#' @return A named list of single values.
#' @noRd
omicNormRuvInputValues <- function(input) {
    values <- if (inherits(input, "reactivevalues")) shiny::isolate(shiny::reactiveValuesToList(input)) else input
    keys <- grep(paste0("^(ruv_(design|k|k_rule|k_user|k_seed|mode|percentage|grouping_variable|estimation_counts)|auto_percentage_.*|",
            "k_penalty_weight|norm_method|apply_itsd|itsd_aggregation|log_offset|min_pearson_correlation_threshold)$"),
        names(values), value = TRUE)
    Filter(function(value) is.atomic(value) && length(value) == 1L && !is.na(value), values[keys])
}

#' The line under the control list box (VAL-526): how many identifiers were read from the typed list. NULL while the box is empty.
#' @param text The box's text, or NULL.
#' @param texts The table's texts.
#' @return A tag, or NULL.
#' @noRd
omicNormControlListCountTag <- function(text, texts) {
    count <- length(omicNormParseControlList(text))
    if (count == 0L) return(NULL)
    shiny::helpText(if (count == 1L) texts[["control_list_count_one"]] else sprintf(texts[["control_list_count"]], count))
}

#' A run's refusal message with the control list hint (VAL-526), app only. When nothing in the typed list matched the data, the
#' refusal is followed by the owner's hint on how the list is read; any other message is returned as it is. The scripted entry
#' points take vectors and never pass through the app's handlers, so they do not get the hint. The match is on the refusals'
#' text (four routes, one of them from a worker, so a condition class would not always survive).
#' @param message A refusal message.
#' @return `message`, with the hint after it when nothing matched.
#' @noRd
omicNormRuvControlListHint <- function(message) {
    none_matched <- grepl("none of the (supplied control ids|[0-9]+ listed control identifiers)", message) ||
        grepl("(^|[^0-9])0 of the [0-9]+ supplied control ids are genes of the filtered counts", message)
    if (!none_matched) return(message)
    # KIT-309: a full stop and a space between the refusal (which ends without one) and the hint
    paste0(sub("[.]?[[:space:]]*$", "", message), ". ", omicGuiRuvTexts("features")[["control_list_none_matched"]])
}

#' The panel's choice for the run (KIT-129 fourth pass item 2), read when the run starts: the design, its k rule, the
#' typed k, the seed and the supplied list, in the run path's names. NULL with the gate off or without the section's
#' input; `legacy` TRUE under a legacy design (the omic then builds today's request from today's controls).
#' Refuses, with the table's words, an option the run path does not take on this route, a rule it does not take, a
#' missing or fractional typed k, a seed that is not a whole number and an empty list; the preconditions on the data
#' (technical replicates, k against the limit and the controls) are the kernels' refusals, with their messages.
#' @param input The module's input (or a list with its values).
#' @param table The route's preset table.
#' @param omic The omic: the gate, and the omics whose `none` is the Skip entry (`OMIC_RUV_SKIP_ENTRY_OMICS`).
#' @return NULL, or `list(ruv_design, legacy, ruv_k_rule, ruv_k, ruv_k_seed, ruv_control_ids)`.
#' @noRd
omicNormRuvDesignChoice <- function(input, table, omic = NULL) {
    design <- input[["ruv_design"]]
    if (!omicGuiRuvDesignEnabled(omic) || is.null(design)) return(NULL)
    refuse <- function(message) rlang::abort(message, class = "omic_norm_ruv_design_invalid")
    texts <- table$texts
    option <- Find(\(option) identical(option$id, design), table$options)
    if (is.null(option)) refuse(paste(texts[["not_available"]], design))
    reason <- if (identical(option$status, "unavailable")) option$unavailable else option$not_offered
    if (!is.null(reason)) refuse(paste(texts[["not_available"]], reason))
    if (identical(option$tier, "legacy")) return(list(ruv_design = design, legacy = TRUE))
    # KIT-315 (VAL-561): in lipidomics and metabolomics the declared `none` is the single Skip entry; it runs as today's
    # legacy Skip request (`omicNormApplyRuvDesign` sets the mode), never as the declared none.
    if (identical(design, "none") && isTRUE(omic %in% OMIC_RUV_SKIP_ENTRY_OMICS)) {
        return(list(ruv_design = "none", legacy = TRUE, skip = TRUE))
    }
    if (identical(design, "none")) {
        return(list(ruv_design = "none", legacy = FALSE, ruv_k_rule = NULL, ruv_k = NULL, ruv_k_seed = NULL, ruv_control_ids = NULL))
    }
    # KIT-314: no removal of unwanted variation; the declared batch is a term of the differential model.
    if (identical(design, "batch_in_model")) {
        return(list(ruv_design = design, legacy = FALSE, ruv_k_rule = NULL, ruv_k = NULL, ruv_k_seed = NULL,
            ruv_control_ids = NULL, ruv_batch_column = "batch"))
    }
    rule <- input[["ruv_k_rule"]]
    if (!checkmate::test_choice(rule, option$k_rules)) refuse(paste(texts[["k_rule_not_available"]], rule %||% ""))
    if (rule %in% names(table$k_rules_not_offered)) refuse(paste(texts[["k_rule_not_available"]], table$k_rules_not_offered[[rule]]))
    k <- NULL
    if (identical(rule, "user")) {
        k <- input[["ruv_k_user"]]
        if (!checkmate::test_number(k) || k < 1 || k != round(k)) refuse(texts[["k_missing"]])
        k <- as.integer(k)
    }
    seed <- NULL
    if (rule %in% c("num_sv_be", "user")) {
        seed <- input[["ruv_k_seed"]] %||% RUV_FACTOR_COUNT_SEED
        if (!checkmate::test_number(seed) || seed != round(seed) || abs(seed) > .Machine$integer.max) refuse(texts[["seed_invalid"]])
        seed <- as.integer(seed)
    }
    ids <- NULL
    if (identical(design, "supplied_controls")) {
        ids <- omicNormParseControlList(input[["ruv_control_list"]])
        if (!length(ids)) refuse(texts[["list_missing"]])
    }
    choice <- list(ruv_design = design, legacy = FALSE, ruv_k_rule = rule, ruv_k = k, ruv_k_seed = seed, ruv_control_ids = ids)
    if (identical(design, "groups_all_features_batch")) choice$ruv_batch_column <- "batch"
    choice
}

#' The route's preset table for the run (the configuration's, without building the whole configuration).
#' @param omic `proteomics`, `lipidomics`, `metabolomics` or `transcriptomics`.
#' @param route The proteomics workflow type (`DIA_LIMPA` takes its own table).
#' @noRd
omicNormRuvRunTable <- function(omic, route = NULL) {
    switch(omic,
        proteomics = if (identical(route, "DIA_LIMPA")) omicGuiRuvTableDiaLimpa() else omicGuiRuvTableClassic(),
        lipidomics = omicGuiRuvTableFeature("lipids"), metabolomics = omicGuiRuvTableFeature("metabolites"),
        transcriptomics = omicGuiRuvTableTrx())
}

#' The options column: `norm$panels`' sections in their order.
#' @noRd
omicNormOptionsColumn <- function(ns, norm) {
    sections <- omicNormOptionSections(ns, norm)
    # The method first, the plot colours last: they change no result.
    last <- intersect("aesthetics", names(sections))
    sections <- c(sections[setdiff(names(sections), last)], sections[last])
    shiny::column(3, do.call(shiny::wellPanel, c(list(omicNormFilterSettings(ns, norm), shiny::h4("Normalisation Options")),
        do.call(c, unname(sections)))))
}

# ------------------------------------------------------------------------------------------------
# The QC tabset (column 9).
# ------------------------------------------------------------------------------------------------

#' One figure tab's rows: per assay its label and the three stages' images (`<kind>_<stage>_assay<n>`;
#' mod_lipid_norm_ui_helpers.R:270-279 at f8d4c5fc).
#' @param labels The three stages' captions.
#' @param assays The assay rows.
#' @noRd
omicNormStageRows <- function(ns, kind, labels, assays, assayLabels = TRUE) {
    stages <- c("post_filter", "post_norm", "ruv_corrected")
    # G3-12: as many rows as there are assays; a further row is shown once its assay has a name.
    row_of <- function(n, ...) if (n > 1L && assayLabels) shiny::conditionalPanel(
        condition = sprintf("output['assay%d_label_%s']", n, kind), ns = ns, shiny::hr(), ...) else
        if (n > 1L) shiny::tagList(shiny::hr(), ...) else shiny::tagList(...)
    rows <- lapply(assays, function(n) row_of(n,
        if (assayLabels) shiny::fluidRow(shiny::column(12, shiny::h5(shiny::textOutput(ns(sprintf("assay%d_label_%s", n, kind))), style = "margin-bottom: 5px;"))),
        # `omic-stage-row` (app_ui): three across where each has 250 px, else onto further rows
        shiny::fluidRow(class = "omic-stage-row", lapply(seq_along(stages), function(i) shiny::column(4,
            # T-4: the third caption follows the run (`omicNormRuvStageHeading`), so it cannot name a correction that did not run
            shiny::tags$small(if (i == 3L) shiny::textOutput(ns(sprintf("ruv_stage_heading_%s_%d", kind, n)), inline = TRUE) else
                labels[[i]], style = "display: block; text-align: center; white-space: pre-line;"),
            shinyjqui::jqui_resizable(shiny::imageOutput(ns(sprintf("%s_%s_assay%d", kind, stages[[i]], n)), height = "400px")))))))
    shiny::tagList(rows)
}

#' What a reopened proteomics session's record says about its last RUV step, in the shape the heading reads; NULL where
#' the record holds no RUV step.
#' @param manager The bus's state manager.
#' @noRd
omicNormRuvRecordedResult <- function(manager) {
    record <- tryCatch(buildWorkflowAnalysisRecord(manager), error = function(error) {
        logger::log_warn(paste("Could not read the RUV step from the analysis record:", conditionMessage(error)))
        NULL
    })
    steps <- Filter(function(step) step$operation %in% c("normalization-ruv", "protein_ruv_covariates"), record$steps)
    if (!length(steps)) return(NULL)
    step <- steps[[length(steps)]]
    mode <- Filter(function(parameter) identical(parameter$name, "ruv_mode"), step$parameters)
    list(design = step$outcomes$ruv_design %||% "legacy",
        k_rule = step$outcomes$ruv_k_rule,
        assays = list(all = list(applied = isTRUE(step$outcomes$ruv_applied), k_estimate = step$outcomes$ruv_k_estimate)),
        route = if (identical(step$operation, "protein_ruv_covariates")) "dia_limpa" else NA_character_,
        corrected = length(mode) > 0L && identical(decodeWorkflowRecordValue(mode[[1L]]$value), "correction"))
}

#' The caption over the third stage's figures (T-4, approved 2026-12-29; DRAFT wording).
#' @param label The omic's caption for a RUV step that corrected the values (`norm$stage_labels[[3]]`).
#' @param result `normData$ruv_design_result`, or NULL.
#' @param complete Whether the RUV step ran (DIA with limpa marks its covariates, not a corrected table).
#' @param assay The assay the heading stands over; where the result holds that assay, it alone decides.
#' @return "RUV step" before a run (or where the run is not known), "No RUV applied" where no factor was applied, "With
#'   RUV factors in the model" for the DIA with limpa route's covariates, whose values are not corrected, else `label`.
#' @noRd
omicNormRuvStageHeading <- function(label, result, complete, assay = NULL) {
    if (!isTRUE(complete) || is.null(result)) return("RUV step")
    if (length(assay) && !is.null(result$assays[[assay]])) result$assays <- result$assays[assay]
    if (identical(result$design, "none") || (length(result$assays) && !any(vapply(result$assays, function(assay)
        isTRUE(assay$applied), logical(1))))) return("No RUV applied")
    # DIA with limpa's covariates: the data analysed are not corrected, and the figures draw the adjusted matrix
    if (identical(result$route, "dia_limpa") && !isTRUE(result$corrected)) {
        return("With RUV factors in the model\nValues shown: adjusted for quality control only")
    }
    # RNA: the factors are in the test, and the figures draw the values corrected for display
    if (identical(label, "With RUV factors in the model")) return(paste0(label, "\nValues shown: corrected for display only"))
    label
}

#' The QC tabset `norm_qc_tabs`: the tabs of `view$plot_tabs` in their order, the stage grid of `view$assay_slots` rows
#' with `view$stage_labels`, and the RUV tab's `view$ruv_heading` and `view$ruv_help` (mod_lipid_norm_ui_helpers.R:285-307
#' at f8d4c5fc). `view` is the omic's `norm` group.
#' @noRd
omicNormQcTabset <- function(ns, view) {
    assays <- seq_len(view$assay_slots)
    # KIT-344 (M16, DRAFT wording, VAL-836): lipid and metabolomics (the omics with the ITSD tab) log2 only in the normalisation
    # step; their first RLE panel is drawn on log2 values for display, and the caption says so.
    figure <- function(title, icon, kind, help = NULL) {
        labels <- view$stage_labels
        if (identical(kind, "rle") && "itsd" %in% view$plot_tabs) labels[1L] <- paste(labels[1L], "(shown on the log2 scale)")
        shiny::tabPanel(title, icon = shiny::icon(icon), shiny::br(), if (!is.null(help)) shiny::helpText(help),
            omicNormStageRows(ns, kind, labels, assays, !isFALSE(view$assay_labels)))
    }
    centred <- function(title, icon, heading, help, ...) shiny::tabPanel(title, icon = shiny::icon(icon), shiny::br(),
        shiny::fluidRow(shiny::column(12, shiny::h5(heading, style = "text-align: center;"), shiny::helpText(help), shiny::hr(), ...)))
    tabs <- list(
        itsd = centred("ITSD Selection", "flask", "Internal Standard Selection per Assay",
            "Select internal standards for each assay. Pre-selected candidates are auto-detected from naming patterns (ITSD, IS, labelled compounds).",
            shiny::uiOutput(ns("itsd_selection_ui"))),
        ruv = centred("RUV QC", "chart-line", view$ruv_heading, view$ruv_help,
            # G3-08: whether the search shown chose anything in the last run (proteomics, with the RUV design section).
            shiny::uiOutput(ns("ruv_search_note")),
            if (isTRUE(view$ruv_single_result)) omicNormRuvSingleResult(ns) else shiny::uiOutput(ns("ruv_qc_ui")),
            omicNormRuvKDiagnosticSlots(ns, view)),
        pca = figure("PCA", "project-diagram", "pca"),
        density = figure("PC1/PC2 box plots", "chart-area", "density"),
        rle = figure("RLE", "chart-bar", "rle"),
        correlation = figure("Correlation", "th", "correlation", view$correlation_help),
        # KIT-120: the filtering-progression figure and text, filled by the omic's server (proteomics).
        post_norm_qc = shiny::tabPanel("Post-Normalisation QC", icon = shiny::icon("chart-bar"), shiny::br(),
            shiny::fluidRow(shiny::column(12, shiny::h5(view$post_norm_qc$heading, style = "text-align: center;"),
                shiny::helpText(view$post_norm_qc$help),
                shinyjqui::jqui_resizable(shiny::plotOutput(ns("post_norm_filtering_summary"), height = "600px")), shiny::br(),
                shiny::verbatimTextOutput(ns("filtering_summary_text"))))),
        correlation_filter = omicNormCorrelationFilterTab(ns, view$correlation_slot),
        log = shiny::tabPanel("Log", icon = shiny::icon("list-alt"), shiny::br(), shiny::fluidRow(shiny::column(12,
            shiny::h5("Normalisation Pipeline Log", style = "text-align: center;"), shiny::verbatimTextOutput(ns("norm_log"))))))
    order <- c("itsd", "pca", "density", "rle", "correlation", "ruv", "post_norm_qc", "correlation_filter", "log")
    shown <- view$plot_tabs[order(match(view$plot_tabs, order))]
    shiny::column(9, omicNormResultCard(ns, view),
        do.call(shiny::tabsetPanel, c(list(id = ns("norm_qc_tabs")), unname(tabs[shown]))))
}

#' The RUV QC tab's content for an omic with one RUV result (`norm$ruv_single_result`; KIT-122, audit F5; proteomics):
#' the canonical-correlation plot, the optimisation summary and the results table as static outputs, which the omic's
#' server fills (`registerProtNormRenderOutputs`). They were created through a `renderUI` on `ruv_qc_ui`.
#' @noRd
omicNormRuvSingleResult <- function(ns) {
    panel <- omicGuiRuvDesignEnabled("proteomics")
    shiny::fluidRow(
        shiny::column(8, shinyjqui::jqui_resizable(shiny::plotOutput(ns("ruv_canonical_correlation_plot"), height = "500px"))),
        shiny::column(4, shiny::wellPanel(
            shiny::h5(if (panel) "What RUV used in this run" else "Optimisation Summary"),
            shiny::verbatimTextOutput(ns("ruv_optimization_summary")), shiny::br(),
            shiny::h5(if (panel) "The control search of earlier versions" else "Optimisation Results"),
            shiny::helpText(if (panel) "Results for all tested percentages. This search chose the controls or k only with the earlier-versions option, or with the Separation rule without your own control list; otherwise it is reference only."
                else "Detailed results for all tested percentages:"),
            DT::dataTableOutput(ns("ruv_optimization_table")))))
}

#' The correlation tab's help texts for a route (G3-10): only DIA with limpa has the covariates button.
#' @noRd
omicNormCorrelationHelp <- function(route) {
    filter <- paste("A sample stays if its correlation with at least one other sample of its group reaches this value;",
        "otherwise it is removed from the rest of the analysis. A sample with no other sample of its group to compare with",
        "is kept without being tested.")
    # Only proteomics names a route, and only its filter leaves pool and QC samples out of the pairs.
    if (!is.null(route)) filter <- paste(filter, "Pool and QC samples are kept without being tested.")
    skip <- "Keeps every sample. Then go to Differential abundance."
    if (identical(route, "DIA_LIMPA")) {
        filter <- paste(filter, "On DIA with limpa, if you chose a RUV approach, press 'Compute RUV-III Covariates' at the top of the page after this filter to apply it.")
        skip <- "Keeps every sample. Then go to Differential abundance (if you chose a RUV approach, first press 'Compute RUV-III Covariates' at the top of the page)."
    }
    list(filter = filter, skip = skip)
}

#' The between-sample method in two sentences for the omics with internal standards (G4-12; DRAFT wording).
#' @param noun `lipids` or `metabolites`.
#' @noRd
omicNormMethodAdvice <- function(noun) {
    paste("Makes the samples comparable. If your samples contain internal standards and the standards do not differ",
        "between your groups: tick 'Apply ITSD normalisation' and choose None. Otherwise keep Cyclic Loess. Cyclic Loess",
        sprintf("and Quantile assume that most %s do not change between your groups.", noun),
        "None without internal standards makes no correction.")
}

#' What a route says about the between-sample method (G3-10); NULL where it says nothing of its own.
#' @noRd
protNormMethodRouteNote <- function(route, method, imported = NULL) {
    if (identical(route, "DIA_LIMPA")) {
        return(paste("This is the method you chose in Quality control > Between-Sample Normalisation. To change it, use that",
            "step. The run here draws the figures; the values stay as Quality control made them."))
    }
    if (identical(route, "TMT")) {
        return(paste(if (identical(method, "none")) "None applies no further normalisation.", "MultiScholaR reads the",
            "'Abundance:' columns of Proteome Discoverer, not its normalised ones."))
    }
    # LFQ: what the values in the file already had done to them, as the import read them
    if (!identical(route, "LFQ")) return(NULL)
    switch(paste(imported$format %||% "", imported$quantity_used %||% ""),
        "maxquant lfq" = "Your file: MaxQuant LFQ intensities, already normalised between samples by MaxQuant.",
        "maxquant intensity" = "Your file: plain MaxQuant intensities, not normalised.",
        "fragpipe maxlfq" = paste("Your file: FragPipe MaxLFQ intensities. FragPipe normalises them between samples unless",
            "'Normalize intensity across runs' was switched off."),
        "fragpipe intensity" = paste("Your file: FragPipe 'Intensity' columns. MultiScholaR cannot tell whether FragPipe",
            "normalised them."))
}

#' The correlation threshold a new project shows. A loaded session whose run skipped the filter shows it too: what such a
#' session holds is 0 or a value that was never applied.
#' @noRd
omicNormCorrelationThresholdDefault <- function() 0.5

#' The correlation filtering tab: the filter's results and the final picture (mod_lipid_norm_ui_helpers.R:311-371 at
#' f8d4c5fc). The threshold is in the settings column (`omicNormFilterSettings`), Apply and Skip in the action bar.
#' @noRd
omicNormCorrelationFilterTab <- function(ns, slot = NULL) {
    # Proteomics (the omic with its own panel here): side by side only from 1200 px, so that below it the figure has
    # the whole width and none of its labels is cut.
    side <- function(width, ...) {
        if (is.null(slot)) shiny::column(width, ...) else shiny::div(class = paste0("col-xs-12 col-lg-", width), ...)
    }
    shiny::tabPanel("Correlation Filtering", icon = shiny::icon("filter"), shiny::br(), shiny::fluidRow(
        side(4, shiny::wellPanel(
            shiny::h5("Filter Results"),
            # M18: long lines wrap instead of being cut off at the right.
            shiny::tagAppendAttributes(shiny::verbatimTextOutput(ns("correlation_filter_summary")),
                style = "white-space: pre-wrap; overflow-wrap: anywhere;"),
            # KIT-120: an omic's own panel under the summary (`norm$correlation_slot`; proteomics' DIA_LIMPA covariates).
            if (!is.null(slot)) shiny::uiOutput(ns(slot)))),
        side(8,
            shiny::h5(shiny::textOutput(ns("final_qc_heading"), inline = TRUE), style = "text-align: center;"),
            shinyjqui::jqui_resizable(shiny::plotOutput(ns("final_qc_plot"), height = "500px")))))
}

# ------------------------------------------------------------------------------------------------
# The tab's state, log and aesthetics.
# ------------------------------------------------------------------------------------------------

#' The tab's reactive values (mod_lipid_norm_runtime_helpers.R:1-23 at f8d4c5fc). KIT-075: the `*_obj` slots hold state
#' references, not objects.
#' @noRd
omicNormReactiveState <- function() {
    shiny::reactiveValues(assay_names = NULL, itsd_selections = list(), pre_norm_qc_generated = FALSE,
        normalization_complete = FALSE, ruv_complete = FALSE, ruv_run_stopped = FALSE, correlation_filtering_complete = FALSE, qc_plot_paths = list(),
        post_filter_obj = NULL, post_itsd_obj = NULL, post_log2_obj = NULL, post_norm_obj = NULL, ruv_corrected_obj = NULL,
        correlation_filtered_obj = NULL, ruv_optimization_results = list(), correlation_results = list(),
        plot_refresh_trigger = 0, normalization_log = character(0), itsd_outcome = NULL)
}

#' The tab's log: `addLog(message)` appends `[HH:MM:SS] message` to `normData$normalization_log`.
#' @noRd
omicNormAddLog <- function(normData) {
    function(message) {
        normData$normalization_log <- c(normData$normalization_log, sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), message))
        invisible(normData$normalization_log)
    }
}

#' The plot aesthetics: the colour and shape variables, `group` when unset.
#' @noRd
omicNormPlotAestheticsGetter <- function(input) {
    function() {
        list(color_var = if (is.null(input$color_variable) || identical(input$color_variable, "")) "group" else input$color_variable,
            shape_var = if (is.null(input$shape_variable) || identical(input$shape_variable, "")) "group" else input$shape_variable)
    }
}

# ------------------------------------------------------------------------------------------------
# The stage grid's renderers and registrars (with an omic's file stem and stage prefixes: trx's, KIT-110).
# ------------------------------------------------------------------------------------------------

#' An image slot's renderer factory: `function(assaySlot, plotType, stagePrefix)` gives the renderImage of
#' `<sanitised assay>_<stagePrefix>_<plotType>.png` in `experimentPaths[[qcDirKey]]`.
#' @param sanitizeAssayNameFn The file stem of an assay name (trx: `trx`, its `norm$image_stem`).
#' @param qcDirKey The QC directory's key in `experimentPaths`.
#' @param normalisedFn Whether the project holds a normalised table (a reopened project that was undone does not).
#' @noRd
omicNormQcImageRenderer <- function(normData, experimentPaths,
    sanitizeAssayNameFn = function(assayName) gsub("[^A-Za-z0-9]", "_", tolower(assayName)), qcDirKey, noRuvNote = FALSE, ruvPendingFn = function() FALSE, normalisedFn = function() TRUE) {
    # No image: width and height stay in the answer, so that the browser takes away only the old `src` (with all
    # three leaving at once, shiny's image binding can skip `src` and the old picture stays on screen).
    noImage <- function(alt) list(src = "", width = "100%", height = "auto", alt = alt)
    function(assaySlot, plotType, stagePrefix) {
        # Bind this output's own spec now: the registrars call this in a loop (F105-01).
        force(assaySlot)
        force(plotType)
        force(stagePrefix)
        shiny::renderImage({
            normData$plot_refresh_trigger
            assay_names <- normData$assay_names
            if (is.null(assay_names) || length(assay_names) < assaySlot) return(noImage("Assay not detected yet"))
            assay_name <- assay_names[[assaySlot]]
            # KIT-120: an empty stem gives `<stagePrefix>_<plotType>.png` (`norm$image_stemless`).
            stem <- sanitizeAssayNameFn(assay_name)
            filename <- paste0(if (nzchar(stem)) paste0(stem, "_"), stagePrefix, "_", plotType, ".png")
            qc_dir <- experimentPaths[[qcDirKey]]
            if (is.null(qc_dir)) return(noImage("QC directory not configured"))
            img_path <- file.path(qc_dir, filename)
            # A file the earlier analysis left in the folder is not this one's figure.
            earlier <- file.exists(img_path) && (identical(omicNormFigureStamp(img_path), normData$stale_figures[[filename]]) ||
                (!identical(unname(stagePrefix), "pre_norm") && !startsWith(stagePrefix, "raw") &&
                    !isTRUE(normData$normalization_complete) && !isTRUE(normalisedFn())))
            if (!file.exists(img_path) || earlier) {
                # KIT-344 (M1): before the run the plot is to come; after it, a RUV stage that was not run (Skip RUV keeps the normalised object as the corrected one) is not produced
                # for the route, and any other missing plot failed to draw. The app's styles turn each alt into a plain note.
                # Proteomics keeps the two objects under `normalized_protein_obj` and `ruv_normalized_obj`.
                post <- normData$post_norm_obj %||% normData$normalized_protein_obj
                ruv <- normData$ruv_corrected_obj %||% normData$ruv_normalized_obj
                # Proteomics (`noRuvNote`): the RUV view is decided from the run, not from the objects' identity. While the chosen RUV
                # step is still to be done it says when the view appears; after a skipped or declared-none RUV it says there is none.
                if (noRuvNote && grepl("^ruv", stagePrefix) && isTRUE(normData$normalization_complete)) {
                    if (isTRUE(ruvPendingFn())) return(noImage("Appears after you press 'Compute RUV-III Covariates'."))
                    if (isTRUE(normData$ruv_optimization_result$ruv_skipped)) return(noImage("No RUV in this run, so there is no RUV view."))
                }
                reason <- if (!isTRUE(normData$normalization_complete)) "Plot not generated yet:"
                    else if (grepl("^ruv", stagePrefix) && !is.null(post) && identical(ruv, post)) "Plot not produced for this route:"
                    else "Plot could not be drawn:"
                # Proteomics (`noRuvNote`): a skipped RUV is the user's choice, said so, without the file name.
                if (noRuvNote && identical(reason, "Plot not produced for this route:")) return(noImage("No RUV in this run, so there is no RUV view."))
                return(noImage(paste(reason, filename)))
            }
            list(src = img_path, contentType = "image/png", width = "100%", height = "auto", alt = omicsNormPictureAlt(plotType, stagePrefix, assay_name))
        }, deleteFile = FALSE)
    }
}

#' What tells one writing of a figure file from another.
#' @noRd
omicNormFigureStamp <- function(path) {
    info <- file.info(path, extra_cols = FALSE)
    paste(format(as.numeric(info$mtime), digits = 17), info$size)
}

#' The figure files now in a QC directory, by name: what `omicNormQcImageRenderer` no longer shows until written again.
#' @noRd
omicNormFigureStamps <- function(directory) {
    files <- if (is.null(directory)) character() else list.files(directory, pattern = "[.]png$", full.names = TRUE)
    stats::setNames(lapply(files, omicNormFigureStamp), basename(files))
}

#' The stage grid's image slots `<kind>_<post_filter|post_norm|ruv_corrected>_assay<n>`, for `assaySlots` assays, each the
#' renderer of its assay, kind and stage file prefix.
#' @param stagePrefixes The file prefix of each stage (KIT-097: trx's `raw`, `tmm`, `ruvs`, its `norm$stage_prefixes`).
#' @noRd
registerOmicNormQcImageOutputs <- function(output, renderQcImageForAssay,
    stagePrefixes = c(pre_norm = "pre_norm", post_norm = "post_norm", ruv_corrected = "ruv_corrected"), assaySlots = 2L) {
    stages <- c(post_filter = "pre_norm", post_norm = "post_norm", ruv_corrected = "ruv_corrected")
    for (kind in c("pca", "density", "rle", "correlation")) {
        for (n in seq_len(assaySlots)) {
            for (stage in names(stages)) {
                output[[sprintf("%s_%s_assay%d", kind, stage, n)]] <- renderQcImageForAssay(n, kind, stagePrefixes[[stages[[stage]]]])
            }
        }
    }
    invisible(output)
}

#' An assay label's renderer factory: `function(assaySlot)` gives `Assay: <name>`; without one, the first slot says when
#' the plots appear and the others are empty.
#' @noRd
omicNormAssayLabelRenderer <- function(normData) {
    function(assaySlot) {
        # Bind this output's own slot now: the registrars call this in a loop (F105-01).
        force(assaySlot)
        shiny::renderText({
            if (!is.null(normData$assay_names) && length(normData$assay_names) >= assaySlot) {
                paste("Assay:", normData$assay_names[[assaySlot]])
            } else {
                # G3-12: nothing is looked for while the app is idle.
                if (is.null(normData$assay_names) && assaySlot == 1L) "The plots appear here after the normalisation." else ""
            }
        })
    }
}

#' The stage grid's labels `assay<n>_label_<kind>`.
#' @noRd
registerOmicNormAssayLabelOutputs <- function(output, renderAssayLabel, assaySlots = 2L) {
    for (kind in c("pca", "density", "rle", "correlation")) {
        for (n in seq_len(assaySlots)) {
            output[[sprintf("assay%d_label_%s", n, kind)]] <- renderAssayLabel(n)
            # G3-12: the label of a further row decides whether its row is shown, so it is drawn while hidden.
            if (n > 1L) try(shiny::outputOptions(output, sprintf("assay%d_label_%s", n, kind), suspendWhenHidden = FALSE), silent = TRUE)
        }
    }
    invisible(output)
}

#' The log tab's renderer factory.
#' @noRd
omicNormLogRenderer <- function(normData) {
    function() {
        shiny::renderText({
            if (length(normData$normalization_log) == 0) return("Normalisation log will appear here as you apply steps...")
            paste(normData$normalization_log, collapse = "\n")
        })
    }
}

#' @noRd
registerOmicNormLogOutput <- function(output, renderNormLog) {
    output$norm_log <- renderNormLog()
    invisible(output)
}

#' The RUV QC tab's renderer factory: per assay its canonical-correlation plot, summary and results table.
#' @noRd
omicNormRuvQcUiRenderer <- function(normData, ns) {
    function() {
        shiny::renderUI({
            shiny::req(normData$assay_names)
            # KIT-129 fourth pass item 5: after a new design's run (set under the gate only) there is no sweep or grid
            # to show; the RUV design section's outputs show what the run did.
            result <- normData$ruv_design_result
            # KIT-344 (T06, DRAFT wording): the panels only where they exist; otherwise one sentence.
            if (!is.null(result) && !isTRUE(result$legacy)) return(shiny::p(
                "No search for control features was run, so there is nothing to show here."))
            if (!any(vapply(normData$assay_names, function(name) !is.null(normData$ruv_optimization_results[[name]]), logical(1)))) {
                return(shiny::p("These plots appear here after a run that searches for control features."))
            }
            shiny::tagList(purrr::map(normData$assay_names, function(assay_name) {
                safe_name <- gsub("[^A-Za-z0-9]", "_", tolower(assay_name))
                shiny::tagList(
                    shiny::fluidRow(shiny::column(12, shiny::h5(paste("Assay:", assay_name),
                        style = "border-bottom: 1px solid #ddd; padding-bottom: 5px;"))),
                    shiny::fluidRow(
                        shiny::column(8, shinyjqui::jqui_resizable(shiny::plotOutput(ns(paste0("cancor_plot_", safe_name)), height = "400px"))),
                        shiny::column(4, shiny::wellPanel(shiny::h6("Optimisation Summary"),
                            shiny::verbatimTextOutput(ns(paste0("ruv_summary_", safe_name))), shiny::br(),
                            shiny::h6("Results Table"), DT::dataTableOutput(ns(paste0("ruv_table_", safe_name)))))),
                    shiny::hr())
            }))
        })
    }
}

#' @noRd
registerOmicNormRuvQcOutput <- function(output, renderRuvQcUi) {
    output$ruv_qc_ui <- renderRuvQcUi()
    invisible(output)
}

#' Each assay's RUV outputs once the optimisation has results: the canonical-correlation plot, the summary and the table
#' (mod_lipid_norm_observer_helpers.R:87-148 at f8d4c5fc).
#' @noRd
registerOmicNormRuvCancorOutputs <- function(output, normData) {
    shiny::observe({
        shiny::req(normData$assay_names)
        shiny::req(length(normData$ruv_optimization_results) > 0)
        purrr::walk(normData$assay_names, function(assay_name) {
            safe_name <- gsub("[^A-Za-z0-9]", "_", tolower(assay_name))
            output[[paste0("cancor_plot_", safe_name)]] <- shiny::renderPlot({
                result <- normData$ruv_optimization_results[[assay_name]]
                if (!is.null(result) && isTRUE(result$success) && !is.null(result$cancor_plot)) return(result$cancor_plot)
                omicNormTextPlot("No data", 6)
            }, alt = function() {
                result <- normData$ruv_optimization_results[[assay_name]]
                if (!is.null(result) && isTRUE(result$success) && !is.null(result$cancor_plot))
                    omicsRuvCancorAlt(result$cancor_plot) else "No data"
            })
            output[[paste0("ruv_summary_", safe_name)]] <- shiny::renderText(omicNormRuvSummary(normData$ruv_optimization_results[[assay_name]]))
            output[[paste0("ruv_table_", safe_name)]] <- DT::renderDataTable({
                result <- normData$ruv_optimization_results[[assay_name]]
                if (!is.null(result) && isTRUE(result$success) && !is.null(result$optimization_results)) {
                    DT::datatable(result$optimization_results, options = list(pageLength = 5, dom = "t"), rownames = FALSE)
                } else {
                    NULL
                }
            })
        })
    })
    invisible(output)
}

#' One assay's RUV optimisation summary text.
#' @noRd
omicNormRuvSummary <- function(result) {
    if (is.null(result)) return("Not yet computed")
    # KIT-242 Part B: an assay kept without RUV says so, with the reason.
    if (!is.null(result$ruv_not_applied)) return(result$ruv_not_applied)
    if (!isTRUE(result$success)) return(paste0("Failed: ", result$error))
    # KIT-190 I01: where the cap reduced the search's k, the k removed is shown with the k found.
    k_line <- if (!is.null(result$k_removed) && !is.null(result$k_found) && !is.na(result$k_found) &&
        !is.na(result$k_removed) && result$k_found != result$k_removed) {
        sprintf("Factors removed: %d (the search found %d; at most %d with %d samples)", as.integer(result$k_removed),
            as.integer(result$k_found), as.integer(result$k_cap %||% result$k_removed), as.integer(result$k_samples %||% NA_integer_))
    } else paste0("Best k: ", result$best_k)
    paste0(k_line, "\n", "Best %: ", result$best_percentage, "\n", "Separation: ",
        round(result$separation_score, 4), "\n", "Controls: ", sum(result$control_genes_index, na.rm = TRUE))
}

#' A text placeholder plot.
#' @noRd
omicNormTextPlot <- function(label, size) {
    ggplot2::ggplot() + ggplot2::annotate("text", x = 0.5, y = 0.5, label = label, size = size) + ggplot2::theme_void()
}

# ------------------------------------------------------------------------------------------------
# The ITSD selection, the correlation summary and the final QC plot.
# ------------------------------------------------------------------------------------------------

#' The ITSD selection tab's UI: one table per assay.
#' @noRd
omicNormItsdSelectionUi <- function(normData, ns) {
    shiny::renderUI({
        shiny::req(normData$assay_names)
        if (!is.null(normData$itsd_unavailable)) return(shiny::helpText(normData$itsd_unavailable))
        shiny::tagList(purrr::map(normData$assay_names, function(assay_name) {
            safe_name <- gsub("[^A-Za-z0-9]", "_", tolower(assay_name))
            shiny::wellPanel(shiny::h5(paste("Assay:", assay_name)), DT::dataTableOutput(ns(paste0("itsd_table_", safe_name))), shiny::br())
        }))
    })
}

#' What the step does with and without standards (S-5; DRAFT wording).
#' @noRd
omicNormItsdEffectText <- function() {
    paste("Where standards are found, each sample is corrected by them and they are then removed from the data. Where none",
        "is found, this step changes nothing, and only the Between-Sample Normalisation method makes samples comparable.")
}

#' The last run's internal-standard counts per assay, kept on the page (G1-16); nothing before a run.
#' @noRd
omicNormItsdOutcomeUi <- function(normData) {
    shiny::renderUI({
        outcome <- normData$itsd_outcome
        if (!length(outcome$itsd$applied_per_assay)) return(NULL)
        shiny::tagList(shiny::strong("Last run:"), lapply(omicsItsdPageLines(outcome$itsd, outcome$method), shiny::helpText))
    })
}

#' The ITSD selection tab's sentence when the list cannot be read (G1-16; DRAFT wording).
#' @noRd
omicNormItsdUnreadableText <- function() {
    paste("The list of possible internal standards could not be read. With 'Apply ITSD normalisation' ticked, the run",
        "searches the annotation column, or the ID column when there is no annotation column, with the pattern from the",
        "import.")
}

#' What the ITSD tab says when the open analysis holds no values from before normalisation (DRAFT wording for the owner).
#' @noRd
omicNormItsdUnavailableText <- function() {
    paste("No internal-standard table is shown. It is made from the values before normalisation, and the open analysis",
        "holds only normalised values. To choose internal standards, import the data again.")
}

#' The ITSD selection tables, built a page at a time from the values before normalisation (VAL-1254: the head's state, or,
#' once the head is normalised, the last state before it) (KIT-082; nothing whole kept), and the shown
#' rows' feature ids (`itsd_candidate_ids`, KIT-078: a managed run resolves a selection without the matrix). Synchronous,
#' so that Run cannot race the selection (mod_lipid_norm_observer_helpers.R:150-230 at f8d4c5fc).
#' @param config The omic's GUI configuration (its binding and `norm$itsd_table`).
#' @noRd
omicNormItsdTables <- function(output, workflowData, normData, config) {
    shiny::req(normData$assay_names)
    shiny::req(workflowData$state_manager)
    binding <- config$binding$binding
    manager <- workflowData$state_manager
    before <- NULL
    normData$itsd_unavailable <- NULL
    if (inherits(manager, "DIAStateAdapter") && omicNormHeadNormalised(binding, manager)) {
        before <- omicNormPreNormalisationStep(binding, manager)
        if (is.null(before)) {
            normData$itsd_unavailable <- omicNormItsdUnavailableText()
            normData$itsd_candidate_ids <- NULL
            return(invisible(NULL))
        }
    }
    shell <- tryCatch(readWorkflowOmicsShell(binding, workflowData$state_manager, before), error = function(e) NULL)
    if (is.null(shell) || !inherits(shell, binding$class)) return(invisible(NULL))
    id_col <- methods::slot(shell, binding$id_slot)
    annotation <- shell@annotation_id_column
    annotation_cols <- if (!is.na(annotation) && nzchar(annotation)) annotation
    pattern <- shell@internal_standard_regex
    flagged <- unlist(omicsItsdFlaggedIds(shell), use.names = FALSE)
    design_samples <- shell@design_matrix[[shell@sample_id]]
    rm(shell)
    build <- config$norm$itsd_table
    # KIT-214 (E-8): each candidate's mean and CV over the design's samples that hold numbers (the builder's own rule only
    # when there are none).
    build_page <- function(page) {
        sample_columns <- omicsDesignNumericColumnsOf(page, design_samples, id_col)
        table <- if (length(sample_columns)) build(page, id_col, annotation_cols, sample_columns = sample_columns) else {
            build(page, id_col, annotation_cols)
        }
        # S-5: the rows ticked at the start are those the run would use.
        used <- omicsItsdRunRows(page, pattern, id_col, annotation) |
            (length(flagged) > 0L & omicsItsdRunRows(page, pattern, id_col, annotation, flagged))
        table$is_candidate <- table$feature_id %in% as.character(page[[id_col]])[used]
        table[order(!table$is_candidate, table$cv_percent), , drop = FALSE]
    }
    stored_tables <- tryCatch(readWorkflowOmicsItsdTables(binding, workflowData$state_manager, normData$assay_names,
        build_page, reference = before), error = function(e) {
        logger::log_warn(paste("Could not read the ITSD candidate tables:", conditionMessage(e)))
        NULL
    })
    if (is.null(stored_tables)) {
        # G1-16: say so instead of an endless circle.
        normData$itsd_candidate_ids <- list()
        purrr::walk(normData$assay_names, function(assay_name) {
            output[[paste0("itsd_table_", gsub("[^A-Za-z0-9]", "_", tolower(assay_name)))]] <- DT::renderDataTable({
                shiny::validate(shiny::need(FALSE, omicNormItsdUnreadableText()))
            })
        })
        return(invisible(NULL))
    }
    selection_tables <- lapply(stats::setNames(normData$assay_names, normData$assay_names), function(assay_name) stored_tables[[assay_name]])
    normData$itsd_candidate_ids <- lapply(selection_tables, function(table) table$feature_id)
    # VAL-1254: a loaded session's own selection is selected again, so that normalising again uses the same standards.
    restore <- shiny::isolate(normData$itsd_restore)
    if (!identical(restore$manager, manager)) restore <- NULL
    purrr::walk(normData$assay_names, function(assay_name) {
        selection_table <- selection_tables[[assay_name]]
        chosen <- restore$selections[[assay_name]]
        output[[paste0("itsd_table_", gsub("[^A-Za-z0-9]", "_", tolower(assay_name)))]] <- DT::renderDataTable({
            if (is.null(selection_table)) return(NULL)
            DT::datatable(selection_table,
                selection = list(mode = "multiple", selected = chosen %||% which(selection_table$is_candidate)),
                filter = "top", options = list(pageLength = 10, scrollX = TRUE, order = list(list(4, "desc"), list(3, "asc"))),
                rownames = FALSE) |>
                omicNormItsdCandidateStyle() |>
                DT::formatRound(columns = c("mean_intensity", "cv_percent"), digits = 2)
        })
    })
    invisible(NULL)
}

#' The ITSD selection's tracking: each assay table's selected rows into `normData$itsd_selections`.
#' @noRd
registerOmicNormItsdSelectionTracking <- function(input, normData) {
    shiny::observe({
        shiny::req(normData$assay_names)
        purrr::walk(normData$assay_names, function(assay_name) {
            input_id <- paste0("itsd_table_", gsub("[^A-Za-z0-9]", "_", tolower(assay_name)), "_rows_selected")
            shiny::observeEvent(input[[input_id]], {
                normData$itsd_selections[[assay_name]] <- input[[input_id]]
                logger::log_info(paste("ITSD selection updated for", assay_name, ":", length(input[[input_id]]), "features selected"))
            }, ignoreNULL = FALSE)
        })
    })
    invisible(normData)
}

#' The correlation filter's summary: per assay the pairs and their correlations, and the samples kept (the designs from
#' the states' metadata, KIT-075).
#' @param readMetadata The omic's metadata reader (`config$binding$read_metadata`).
#' @noRd
omicNormCorrelationSummary <- function(normData, workflowData, readMetadata) {
    shiny::renderText({
        normData$normalisation_runs
        if (!normData$correlation_filtering_complete || !omicsCorrelationInUse(workflowData$state_manager))
            return("Apply correlation filter to see results...")
        corr_results <- normData$correlation_results
        filtered_obj <- normData$correlation_filtered_obj
        original_obj <- if (!is.null(normData$ruv_corrected_obj)) normData$ruv_corrected_obj else normData$post_norm_obj
        if (is.null(corr_results) || length(corr_results) == 0) return("No correlation results available.")
        summary_lines <- c("=== Correlation Filtering Summary ===\n")
        for (assay_name in names(corr_results)) {
            assay_corr <- corr_results[[assay_name]]
            if (!is.null(assay_corr) && nrow(assay_corr) > 0) {
                values <- assay_corr$pearson_correlation
                summary_lines <- c(summary_lines, sprintf("\n[%s]\n  Sample pairs: %d\n  Correlation: mean=%.3f, min=%.3f, max=%.3f",
                    assay_name, nrow(assay_corr), round(mean(values, na.rm = TRUE), 3), round(min(values, na.rm = TRUE), 3),
                    round(max(values, na.rm = TRUE), 3)))
            }
        }
        if (!is.null(original_obj) && !is.null(filtered_obj)) {
            original_samples <- nrow(readMetadata(workflowData$state_manager, original_obj)$design_matrix)
            filtered_samples <- nrow(readMetadata(workflowData$state_manager, filtered_obj)$design_matrix)
            summary_lines <- c(summary_lines, sprintf(
                "\n\n[Sample Filtering]\n  Original: %d samples\n  After filtering: %d samples\n  Removed: %d samples",
                original_samples, filtered_samples, original_samples - filtered_samples))
            # KIT-255 (VAL-283): a line only when a sample was set missing in an assay and stays in the design.
            excluded_line <- omicsCorrelationExclusionSummaryLine(
                readMetadata(workflowData$state_manager, filtered_obj)$slots$args$correlation_exclusions)
            if (!is.null(excluded_line)) summary_lines <- c(summary_lines, paste0("\n  ", excluded_line))
        }
        paste(summary_lines, collapse = "")
    })
}

#' The samples the correlation filter removed, for the omics whose summary is rendered from the tab's state.
#' @noRd
omicNormCorrelationRemovedSamples <- function(normData, workflowData, readMetadata) {
    shiny::renderUI({
        original_obj <- if (!is.null(normData$ruv_corrected_obj)) normData$ruv_corrected_obj else normData$post_norm_obj
        filtered_obj <- normData$correlation_filtered_obj
        if (!isTRUE(normData$correlation_filtering_complete) || is.null(original_obj) || is.null(filtered_obj)) return(NULL)
        normData$normalisation_runs
        if (!omicsCorrelationInUse(workflowData$state_manager)) return(NULL)
        # a skipped filter has no correlations and removed nothing
        if (!length(normData$correlation_results)) return(NULL)
        before <- readMetadata(workflowData$state_manager, original_obj)
        after <- readMetadata(workflowData$state_manager, filtered_obj)
        sample <- before$slots$sample_id %||% "Run"
        removal <- omicsCorrelationRemoval(before$design_matrix, sample, before$slots$group_id %||% "group",
            setdiff(as.character(before$design_matrix[[sample]]), as.character(after$design_matrix[[sample]])))
        shiny::tags$div(style = "white-space: pre-wrap; overflow-wrap: anywhere;", omicsCorrelationRemovalText(removal))
    })
}

#' The final QC plot: the PCA of the correlation-filtered state (else the RUV-corrected, else the normalised). KIT-082: a
#' managed session's worker draws it (`workflowOmicsFinalPca`), with the omic's placeholder sizes (D7); in process the
#' state is read for this render only (KIT-075) and the binding's `final_pca` draws it.
#' @param getPlotAesthetics The tab's aesthetics getter.
#' @param config The omic's GUI configuration.
#' @noRd
omicNormFinalQcPlot <- function(normData, getPlotAesthetics, workflowData, config) {
    binding <- config$binding$binding
    sizes <- config$norm$final_pca
    shiny::renderPlot(alt = "Final quality control picture: a PCA of the samples, or a note saying why it is not shown yet.", {
        shiny::req(normData$correlation_filtering_complete || normData$ruv_complete)
        current_reference <- normData$correlation_filtered_obj %||% normData$ruv_corrected_obj %||% normData$post_norm_obj
        if (is.null(current_reference)) return(omicNormTextPlot("No data", 6))
        # a table saved with no sample left cannot be drawn: said in words, never the reader's error
        if (omicDaNoSamples(tryCatch(readWorkflowOmicsMetadata(binding, workflowData$state_manager, current_reference),
            error = function(e) NULL))) return(omicNormTextPlot("No samples are left, so there is no picture.", 6))
        aesthetics <- getPlotAesthetics()
        runner <- workflowOmicsManagedActions(binding$omic_type)
        if (!is.null(runner)) {
            entry <- workflowOmicsFinalPca(binding, runner, workflowData$state_manager, current_reference, aesthetics$color_var,
                aesthetics$shape_var)
            if (is.null(entry)) return(omicNormTextPlot("Preparing the final QC plot...", sizes$preparing_size))
            if (!is.null(entry$message)) return(omicNormTextPlot(paste("Error:", entry$message), sizes$error_size))
            return(grid::grid.draw(entry$plot))
        }
        current_s4 <- config$binding$read_state(workflowData$state_manager, current_reference)
        tryCatch(binding$final_pca(current_s4, aesthetics$color_var, aesthetics$shape_var),
            error = function(e) omicNormTextPlot(paste("Error:", e$message), 4))
    })
}

#' G5-14: a slider with a number box beside it, so that the value can be read and typed, and has a name for a screen
#' reader. The two are kept the same in the browser (`omicSliderNumberScript()`); the server reads the slider as before.
#' @param slider A `shiny::sliderInput()`.
#' @return A tag.
#' @noRd
omicSliderWithNumber <- function(slider) {
    range <- htmltools::tagQuery(slider)$find("input")$selectedTags()[[1L]]
    label <- htmltools::tagQuery(slider)$find("label")$selectedTags()[[1L]]
    attribute <- function(name) htmltools::tagGetAttribute(range, name)
    shiny::tags$div(class = "omic-slider-number", slider, shiny::tags$input(type = "number", class = "form-control slider-number",
        `data-slider` = attribute("id"), `aria-label` = paste(unlist(label$children), collapse = " "),
        min = attribute("data-min"), max = attribute("data-max"), step = attribute("data-step"), value = attribute("data-from"),
        style = "max-width: 110px; margin-bottom: 15px;"))
}

#' The script that keeps a slider and its number box the same.
#' @noRd
omicSliderNumberScript <- function() {
    paste("$(document).on('shiny:inputchanged', function(e) {",
        "  $('input.slider-number[data-slider=\"' + e.name + '\"]').val(e.value);",
        "});",
        "$(document).on('change', 'input.slider-number', function() {",
        "  var slider = $(document.getElementById($(this).data('slider')));",
        "  var range = slider.data('ionRangeSlider'), value = parseFloat(this.value);",
        "  if (!range) return;",
        "  if (!isNaN(value)) { range.update({from: value}); slider.trigger('change'); }",
        "  this.value = range.result.from;",
        # The slider's own message waits 250 ms; a button clicked at once would run with the value before the typed one.
        "  if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue($(this).data('slider'), range.result.from);",
        "});",
        "$(document).on('keydown', 'input.slider-number', function(e) {",
        "  if (e.key === 'Enter') { e.preventDefault(); $(this).trigger('change'); }",
        "});", sep = "\n")
}

#' The green of a candidate internal standard, with dark text on it in both themes.
#' @noRd
omicNormItsdCandidateStyle <- function(table) {
    DT::formatStyle(table, "is_candidate", backgroundColor = DT::styleEqual(TRUE, "#d4edda"),
        color = DT::styleEqual(TRUE, "#1a1a1a"))
}
