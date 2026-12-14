# KIT-400: the normalisation tab's RUV section loses the approach of earlier versions (ledger M3a) and every simulated
# figure (M3b, items 13 and 14); the reason an approach cannot be chosen stays. The tests are written from the ticket and
# fail on the base commit. Forbidden values are matched with their base text, not as bare numbers (re-audit 2, R2-4).

ruvDesignOmics <- c("proteomics", "lipidomics", "metabolomics", "transcriptomics")

ruvDesignTables <- function() {
    tables <- lapply(stats::setNames(ruvDesignOmics, ruvDesignOmics), \(omic) omicGuiConfig(omic)$norm$ruv_design$tables)
    unlist(tables, recursive = FALSE)
}

ruvDesignHtml <- function(omic, enabled) {
    withr::local_options(MultiScholaR.ruv_design_panel = enabled)
    as.character(htmltools::renderTags(mod_omic_norm_ui("norm", omicGuiConfig(omic)$norm))$html)
}

# KIT-400 (M3a): no option of tier `legacy` is in the list shown, in any omic and route; the tables keep their rows.
test_that("KIT-400: the list shown has no option of the approach of earlier versions; the tables and their schema keep it", {
    tables <- ruvDesignTables()
    for (name in names(tables)) {
        for (technical in c(FALSE, TRUE)) for (controls in c(FALSE, TRUE)) {
            shown <- omicNormRuvMarkTable(tables[[name]], technical = technical, controls = controls)$options
            expect_false(any(vapply(shown, \(option) identical(option$tier, "legacy"), NA)), info = paste(name, technical, controls))
            expect_false(any(c("legacy", "legacy_correction") %in% vapply(shown, `[[`, "", "id")), info = paste(name, technical, controls))
        }
        # the table itself keeps the rows (the record for the supplement)
        expect_true("legacy" %in% vapply(tables[[name]]$options, `[[`, "", "id"), info = name)
    }
    for (omic in ruvDesignOmics) {
        config <- omicGuiConfig(omic)
        expect_identical(validateOmicGuiConfig(config), config, info = omic)
        html <- ruvDesignHtml(omic, TRUE)
        expect_false(grepl('name="norm-ruv_design" value="legacy', html, fixed = TRUE), info = omic)
        # the earlier controls stay in the page (never shown): the mode inputs are still rendered
        expect_match(html, 'id="norm-ruv_mode"', fixed = TRUE, info = omic)
    }
    # lipid/metab designs and the grouping warning read the grouping variable, which is rendered only there
    for (omic in c("lipidomics", "metabolomics")) {
        expect_match(ruvDesignHtml(omic, TRUE), 'id="norm-ruv_grouping_variable"', fixed = TRUE, info = omic)
    }
    # the run path still reads the rows: a design the radio no longer offers is still known to it
    expect_true(!is.null(Find(\(option) identical(option$id, "legacy"), omicNormRuvRunTable("lipidomics")$options)))
})

test_that("KIT-400: the reason an approach cannot be chosen stays on screen, once, with the row disabled", {
    classic <- omicNormRuvRunTable("proteomics")
    html <- ruvDesignHtml("proteomics", TRUE)
    reason <- htmltools::htmlEscape(paste("Not available:", classic$texts[["no_technical_replicates"]]))
    expect_identical(lengths(regmatches(html, gregexpr(reason, html, fixed = TRUE))), 1L)
    expect_match(regmatches(html, regexpr('<input type="radio" name="norm-ruv_design" value="technical_replicates"[^>]*>', html)),
        "disabled", fixed = TRUE)
    trx <- omicNormRuvRunTable("transcriptomics")
    html <- ruvDesignHtml("transcriptomics", TRUE)
    reason <- htmltools::htmlEscape(paste("Not available:", trx$options[[2L]]$unavailable))
    expect_identical(lengths(regmatches(html, gregexpr(reason, html, fixed = TRUE))), 1L)
    expect_match(regmatches(html, regexpr('<input type="radio" name="norm-ruv_design" value="technical_replicates"[^>]*>', html)),
        "disabled", fixed = TRUE)
    # the batch rows' "Not yet measured in simulation." sentence is gone with the figures
    expect_false(grepl("Not yet measured in simulation", html, fixed = TRUE))
})

test_that("KIT-400: the texts that held simulated figures take fewer values (slot counts)", {
    texts <- omicGuiRuvTexts("features")
    keys <- c("association_detectable", "association_not_detectable", "association_no_limit", "association_dia_limpa",
        "diag_d3_count_caution")
    expect_identical(lengths(regmatches(texts[keys], gregexpr("%s", texts[keys], fixed = TRUE))),
        c(association_detectable = 2L, association_not_detectable = 2L, association_no_limit = 1L, association_dia_limpa = 1L,
            diag_d3_count_caution = 0L))
})

# KIT-400 (M3b, items 13 and 14): no simulated figure on the named surfaces. The tables' own fdp and power values are
# matched as the screen formatted them, on the option rows.
test_that("KIT-400: no simulated figure is on the option list, the k disclosure, the check's words or the D3 sentences", {
    forbidden <- c("1.94 where", "2.9 where", "1.55 where", "pattern in 41 %", "pattern in 12 %", "86% of data", "37% at")
    figures <- unlist(lapply(ruvDesignTables(), \(table) lapply(table$options, \(option) c(option$fdp, option$power,
        unlist(lapply(option$k_rule_figures, \(other) c(other$fdp, other$power)))))))
    formatted <- unique(c(sprintf("%.1f%%", 100 * figures), paste0(vapply(100 * figures, format, ""), "%")))
    expectNone <- function(text, info) {
        expect_false(any(vapply(forbidden, \(value) any(grepl(value, text, fixed = TRUE)), NA)), info = info)
    }
    # the option list and the k disclosure of each omic and route
    surfaces <- list()
    for (omic in ruvDesignOmics) surfaces[[omic]] <- ruvDesignHtml(omic, TRUE)
    for (name in names(ruvDesignTables())) {
        table <- omicNormRuvMarkTable(ruvDesignTables()[[name]], technical = FALSE)
        design <- omicGuiConfig(sub("\\..*$", "", name))$norm$ruv_design
        surfaces[[name]] <- paste(vapply(table$options, \(option) as.character(omicNormRuvOptionTag(option,
            omicNormRuvShownTiers(design))), ""), collapse = "\n")
    }
    for (name in names(surfaces)) {
        expectNone(surfaces[[name]], name)
        # (the figures' own formats are matched on the option rows, whose names hold a dot)
        if (!grepl(".", name, fixed = TRUE)) next
        for (value in formatted) {
            expect_false(grepl(paste0("(?<![0-9.])\\Q", value, "\\E"), surfaces[[name]], perl = TRUE),
                info = paste(name, value))
        }
    }
    # the check's words, for a detectable associated result and for DIA with limpa without a limit
    design <- omicGuiConfig("proteomics")$norm$ruv_design
    presets <- omicNormRuvPresets(design)
    texts <- design$tables[[1L]]$texts
    result <- function(check, route = NA_character_) as.character(omicNormRuvResultTags(omicNormRuvDesignResult(
        "groups_all_features", "num_sv_be", 7L, "group", list(all = list(k = 1L, applied = TRUE, association = check)),
        route = route), presets, texts))
    # recorded checks as the run records them, with the simulated proportions still in the record (the screen no longer reads them)
    check <- function(outcome) {
        limit <- identical(outcome, "detectable")
        list(ruv_group_association = 0.21, ruv_group_association_threshold = if (limit) 0.058077853 else NA_real_,
            ruv_group_association_flag = if (limit) TRUE else NA, ruv_group_association_outcome = outcome,
            ruv_group_association_source = "a source", ruv_group_association_basis = if (limit) "estimated_number" else NA_character_,
            ruv_group_association_fdp_0 = 0.0535118, ruv_group_association_fdp_03 = 0.0560489,
            ruv_group_association_fdp_06 = 0.0616284, ruv_group_association_uncorrected_06 = 0.593446)
    }
    expectNone(result(check("detectable")), "detectable")
    expectNone(result(check("no_limit"), "dia_limpa"), "dia_limpa")
    expect_false(grepl("simulation", result(check("no_limit"), "dia_limpa"), fixed = TRUE))
    expect_false(grepl("simulation|5\\.4%|5\\.6%|6\\.2%|59\\.3%", result(check("detectable"))))
    expect_match(result(check("detectable")), "values above 0.058 are detectable for this approach).", fixed = TRUE)
    # D3's sentences on the two routes that show the caution
    d3 <- list(status = "ok", k = 3L, patterns = data.frame(pattern = 1:2, share = c(0.3, 0.1), shuffled_mean = c(0.09, 0.08),
        reached = c(0L, 3L)), permutations = 200L, rule_threshold = 10L, noise = NA_real_, pairs = NULL, features_used = 500L,
        seed = 20261118L)
    for (route in names(RUV_DIAGNOSTICS_D3_NULL_RATE)) {
        sentences <- ruvDiagnosticSentences("d3", d3, texts, list(stage = "after", route = route))
        expectNone(sentences, route)
        expect_true(texts[["diag_d3_count_caution"]] %in% sentences, info = route)
    }
})

test_that("KIT-400: a run of the approach of earlier versions is labelled as such and says it is no longer offered; a Skip run does not", {
    design <- omicGuiConfig("lipidomics")$norm$ruv_design
    presets <- omicNormRuvPresets(design)
    texts <- design$tables[[1L]]$texts
    legacy <- as.character(omicNormRuvResultTags(omicNormRuvLegacyResult(), presets, texts))
    expect_match(legacy, "Approach of earlier versions", fixed = TRUE)
    expect_false(grepl(">legacy<|legacy</p>", legacy))
    expect_match(legacy, htmltools::htmlEscape(texts[["result_legacy_earlier"]]), fixed = TRUE)
    expect_match(legacy, texts[["association_legacy"]], fixed = TRUE)
    # DIA with limpa's own label of its correction mode is the one shown, never the internal id
    limpa <- omicGuiConfig("proteomics")$norm$ruv_design
    limpa_presets <- omicNormRuvPresets(limpa)
    shown <- as.character(omicNormRuvResultTags(omicNormRuvLegacyResult("legacy_correction"), limpa_presets,
        limpa$tables$dia_limpa$texts))
    expect_match(shown, htmltools::htmlEscape(limpa_presets$legacy_correction$label), fixed = TRUE)
    expect_false(grepl("legacy_correction", shown, fixed = TRUE))
    skip <- as.character(omicNormRuvResultTags(omicNormRuvDesignResult("none", NA, NA, NA, list()), presets, texts))
    expect_false(grepl(texts[["result_legacy_earlier"]], skip, fixed = TRUE))
    expect_false(grepl("earlier versions", skip, fixed = TRUE))
})

test_that("KIT-400: 'What your data show' is closed on entry and says where its plots come from", {
    for (omic in ruvDesignOmics) {
        html <- ruvDesignHtml(omic, TRUE)
        section <- regmatches(html, regexpr('(?s)<section class="ruv-diagnostics".*?</section>', html, perl = TRUE))
        expect_length(section, 1L)
        expect_false(grepl("<details open", section, fixed = TRUE), info = omic)
        expect_match(section, "These plots are calculated from your own data, not from simulations.", fixed = TRUE)
    }
})
