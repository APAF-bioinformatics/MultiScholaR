# KIT-295 pure tests (no session, no fixture): the guard's evidence rule for "RUV not applied" (lifecycle read 5, point 2),
# the limpa correction read from the analysis record (point 3a) and the analysis record's check (point 3c). Run at the
# start of the next lifecycle send (`lifecycle.R`), which stops if one fails. FT is spent: no fixture item.
root <- Sys.getenv("K295_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-writer.R"))

msg <- "Error: RUV-III cannot estimate <n> factors from <n> control observed in every sample of assay \"tl<n>\". choose a smaller k"

test_that("app messages map to classes by the pattern table (KIT-305, KIT-306; rows still to fill never match)", {
    tab <- utils::read.delim(file.path(root, "docs/qa/workflow-execution/kit/kit-295/message-patterns.tsv"),
                             colClasses = "character", na.strings = character(), quote = "")
    expect_identical(k295ClassFromMessage(msg, tab), "omics_ruv_insufficient_controls")
    expect_identical(k295ClassFromMessage(c(NA, msg), tab), "omics_ruv_insufficient_controls")
    expect_true(is.na(k295ClassFromMessage("Error: something else", tab)))
    expect_true(is.na(k295ClassFromMessage(character(), tab)))
    expect_true(is.na(k295ClassFromMessage(NA_character_, tab)))
    expect_identical(k295ClassFromMessage("Invalid proteomics design: Proteomics DA contrast 'groupZZ-groupL' references terms absent", tab),
                     "k295_design_term_absent")
    # an empty pattern (a row to fill from the final wording) never matches, even an empty message
    expect_true(is.na(k295ClassFromMessage("anything", data.frame(pattern = "", class = "x", stringsAsFactors = FALSE))))
    expect_identical(k295ClassFromMessage("summary dictionary exceeds limits", tab), "saved_entity_limit")
    expect_identical(k295ClassFromMessage("Error: summary batch exceeds read limit", tab), "saved_entity_limit")
    expect_identical(k295ClassFromMessage("The normalisation is not finished: the correction for unwanted variation (RUV) could not be applied, so the data have not been corrected.", tab), "omics_ruv_manual_stop")
    expect_identical(k295ClassFromMessage("The normalisation is not finished: a step of the run failed (the error is shown above), so", tab), "omics_ruv_manual_stop")
    expect_identical(k295ClassFromMessage("The differential analysis cannot run yet: the RUV-III step did not run, so the RUV-III factors are not in the model.", tab), "limpa_ruv_failed_da_refused")
    expect_identical(k295ClassFromMessage("This analysis cannot use the remove-then-test option, because the model includes \"batch\" besides the groups.", tab), "ruv_legacy_formula_outside_replicate_sets")
})

test_that("a completed omics legacy cell without a corrected state never passes the guard (KIT-305)", {
    expect_false(k295KFound(list(k_omics = list(note = "no metab_ruv_corrected state", no_corrected_state = TRUE)), "metab_lc"))
    expect_false(k295KFound(list(k_omics = list(note = "no lipid_ruv_corrected state", no_corrected_state = TRUE)), "lipid_canonical"))
    expect_true(k295KFound(list(k_omics = list(source = "step value", k = "2,2")), "lipid_canonical"))
})

test_that("the limpa correction read takes the analysis record's step outcomes", {
    rec <- list(steps = list(list(operation = "protein_dpc", outcomes = list(rows = 5)),
                             list(operation = "protein_ruv_covariates",
                                  outcomes = list(k = 2, ruv_k_rule = "num_sv_be", ruv_applied = TRUE,
                                                  ruv_not_applied_reason = NULL, ruv_mode = "correction"))))
    r <- k295LimpaFromRecord(rec)
    expect_null(r$note)
    expect_identical(r$best_k, "2")
    expect_identical(r$ruv_k_rule, "num_sv_be")
    expect_true(k295KFound(list(k_proteomics = r), "prot_dia_limpa"))
    expect_false(k295KFound(list(k_proteomics = k295LimpaFromRecord(list(steps = list(list(operation = "x"))))), "prot_dia_limpa"))
    expect_false(k295KFound(list(k_proteomics = k295LimpaFromRecord(NULL)), "prot_dia_limpa"))
    na <- k295LimpaFromRecord(list(steps = list(list(operation = "protein_ruv_covariates",
                                                      outcomes = list(ruv_applied = FALSE, ruv_not_applied_reason = "k = 0")))))
    expect_true(k295KFound(list(k_proteomics = na), "prot_dia_limpa"))
})

test_that("the analysis record check withholds feature-level values and replaces control id lists by their count", {
    small <- list(schema = "multischolar.analysis_record.v1", steps = list(list(operation = "a", outcomes = list(rows = 10))),
                  design = list(samples = sprintf("S%03d", 1:180)))
    expect_true(k295RecordCheck(small)$ok)
    big <- c(small, list(features = sprintf("F%05d", 1:5000)))
    expect_false(k295RecordCheck(big)$ok)
    many <- c(small, list(tables = lapply(1:30, function(i) as.list(seq_len(900)))))
    expect_false(k295RecordCheck(many)$ok)
    withids <- list(parameters = list(ruv_control_ids = sprintf("LBL_%02d", 1:21), ruv_k = 1))
    clean <- k295RecordSanitise(withids)
    expect_identical(clean$parameters$ruv_control_ids$count, 21L)
    expect_identical(clean$parameters$ruv_k, 1)
    expect_true(k295RecordCheck(clean)$ok)
})

test_that("the record sanitiser keeps NULL elements and the order of a record (the preview hook error)", {
    rec <- list(a = NULL, b = list(ruv_control_ids = sprintf("X%02d", 1:5), c = NULL, d = 1), e = list(NULL, 2), f = "x")
    clean <- k295RecordSanitise(rec)
    expect_identical(names(clean), c("a", "b", "e", "f"))
    expect_identical(clean$b$ruv_control_ids$count, 5L)
    expect_identical(clean$f, "x")
    expect_length(clean$e, 2L)
    expect_true(k295RecordCheck(clean)$ok)
    expect_identical(k295RecordSanitise(NULL), NULL)
})

test_that("the limpa correction read carries the W-group association from the analysis record", {
    rec <- list(steps = list(list(operation = "protein_ruv_covariates",
                                  outcomes = list(k = 1, ruv_applied = TRUE, ruv_group_association_statistic = 0.12,
                                                  ruv_group_association_outcome = "not_tied", ruv_mode = "correction"))))
    r <- k295LimpaFromRecord(rec)
    expect_identical(r$best_k, "1")
    expect_match(r$ruv_group_association, "ruv_group_association_statistic=0.12")
    expect_match(r$ruv_group_association, "ruv_group_association_outcome=not_tied")
    none <- k295LimpaFromRecord(list(steps = list(list(operation = "protein_ruv_covariates", outcomes = list(k = 1)))))
    expect_true(is.na(none$ruv_group_association))
})

test_that("lifecycle read 7: the refusal is mapped from the last matching step (any outcome, ITSD excluded); control elements are held as count and sha256", {
    tab <- utils::read.delim(file.path(root, "docs/qa/workflow-execution/kit/kit-295/message-patterns.tsv"),
                             colClasses = "character", na.strings = character(), quote = "")
    m <- "Error: assay 'LCMS_Pos': none of the 15 listed control identifiers is a feature of this assay The normalisation is not finished: a step of the run failed (the error is shown above)"
    expect_identical(k295ClassFromMessage(m, tab), "omics_ruv_controls_unmatched")
    steps <- data.frame(step = c("import", "qc_itsd", "norm", "correlation"), outcome = c("ok", "refused", "ok", "did_not_complete"),
                        message = c(NA, "Error analyzing internal standards: No internal standard pattern provided.", m, NA),
                        stringsAsFactors = FALSE)
    mp <- k295MapRefusal(steps, tab)
    expect_identical(mp$step, "norm"); expect_identical(mp$class, "omics_ruv_controls_unmatched")
    steps$message[[3]] <- NA
    mp2 <- k295MapRefusal(steps, tab)           # only the ITSD refusal is left: it is excluded
    expect_true(is.na(mp2$step))
    rec <- list(steps = list(list(outcomes = list(ruv_control_list_unmatched = paste0("p", 1:2000), ruv_control_ids = paste0("p", 1:50),
                                                   nested = list(controls_found = 1:900), ruv_control_count = 12L, k = 2L))))
    clean <- k295RecordSanitise(rec)
    o <- clean$steps[[1]]$outcomes
    expect_identical(o$ruv_control_list_unmatched$count, 2000L)
    expect_identical(nchar(o$ruv_control_list_unmatched$sha256), 64L)
    expect_identical(o$nested$controls_found$count, 900L)
    expect_identical(o$ruv_control_count, 12L)
    expect_identical(o$k, 2L)
    expect_true(k295RecordCheck(clean)$ok)
    chk <- k295RecordCheck(list(a = list(feature_ids = paste0("f", 1:500))))
    expect_false(chk$ok); expect_identical(chk$where, "/a/feature_ids")
    arec <- list(steps = list(list(outcomes = list(ruv_control_list_count = 5L, ruv_control_list_found = 3L))))
    cc <- k295ControlsCheck(arec, c("a b", "c", "d d", "e"))
    expect_identical(cc$runner_listed, 4L); expect_identical(cc$app_listed, 5L); expect_identical(cc$app_found, 3L)
    expect_null(k295ControlsCheck(arec, NULL))
    cm <- k295ControlsCheckFromMessage(data.frame(step = "norm", message = m, stringsAsFactors = FALSE), c("Taurocholic acid", "x"))
    expect_identical(cm$app_listed, 15L); expect_identical(cm$runner_listed, 2L)
})

test_that("da-counts: one row per assay and contrast, counts only, k as a string", {
    da <- data.frame(feature_id = paste0("f", 1:8), assay = rep(c("A", "B"), each = 4), contrast = "groupKO-groupWT",
                     log2fc = c(1, -1, 0.2, 2, -3, 0.5, NA, 1), p = c(0.001, 0.002, 0.5, NA, 0.01, 0.2, 0.3, NA),
                     called_own = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE), stringsAsFactors = FALSE)
    ct <- k295DaCounts(da, "2")
    expect_identical(names(ct), c("assay", "contrast", "tested", "significant", "up", "down", "k"))
    expect_identical(nrow(ct), 2L)
    expect_identical(ct$tested, c(3L, 3L)); expect_identical(ct$significant, c(2L, 1L))
    expect_identical(ct$up, c(1L, 0L)); expect_identical(ct$down, c(1L, 1L))
    expect_true(all(ct$up + ct$down == ct$significant)); expect_true(all(ct$k == "2"))
    expect_false("feature_id" %in% names(ct))
    expect_identical(k295KValue(list(k_proteomics = list(best_k = "3"))), "3")
    expect_identical(k295KValue(list(k_trx = list(k = "2"))), "2")
    expect_identical(k295KValue(list(k_omics = list(k = "2,1"))), "2,1")
    expect_true(is.na(k295KValue(list(k_proteomics = list(best_k = NA)))))
    expect_identical(nrow(k295DaCounts(da[0, ], "1")), 0L)
})

test_that("KIT-308: not_tested lists are held as count and sha256; the unmatched-controls pattern covers the hint and the other routes", {
    tab <- utils::read.delim(file.path(root, "docs/qa/workflow-execution/kit/kit-295/message-patterns.tsv"),
                             colClasses = "character", na.strings = character(), quote = "")
    clean <- k295RecordSanitise(list(outcomes = list(ruv_df_adjustment = list(not_tested = paste0("p", 1:900), k_apply = 2L))))
    expect_identical(clean$outcomes$ruv_df_adjustment$not_tested$count, 900L)
    expect_identical(clean$outcomes$ruv_df_adjustment$k_apply, 2L)
    hint <- paste("Error: assay 'tl4': none of the 4 listed control identifiers is a feature of this assay None of the identifiers in your list was found in your data. Put each identifier on its own line.",
                  "The normalisation is not finished: a step of the run failed (the error is shown above)")
    expect_identical(k295ClassFromMessage(hint, tab), "omics_ruv_controls_unmatched")
    expect_identical(k295ClassFromMessage("0 of the 12 supplied control ids are genes of the filtered counts", tab), "omics_ruv_controls_unmatched")
    expect_identical(k295ClassFromMessage("none of the 5 listed control identifiers is a protein of this data set", tab), "omics_ruv_controls_unmatched")
    # the harness masks digits in the stored step messages as <n> (FT-8)
    expect_identical(k295ClassFromMessage("Error: assay 'LCMS_Pos': none of the <n> listed control identifiers is a feature of this assay The normalisation is not finished: a step of the run failed", tab), "omics_ruv_controls_unmatched")
    expect_identical(k295ClassFromMessage("<n> of the <n> supplied control ids are genes of the filtered counts", tab), "omics_ruv_controls_unmatched")
})

test_that("Declaration read 2: W from the design, the schema check, the contrast map, truth coverage and the record sanitiser", {
    dm <- data.frame(sample = c("a", "b", "c"), group = c("x", "x", "y"), W1 = c(0.1, 0.2, 0.3), W2 = c(1, 2, 3), stringsAsFactors = FALSE)
    w <- k295WFromDesign(dm, "sample")
    expect_identical(names(w), c("sample", "factor", "w")); expect_identical(nrow(w), 6L)
    expect_identical(unique(w$factor), c("W1", "W2"))
    wt <- k295WFromDesign(data.frame(s = c("a", "b"), W_1 = c(1, 2)), "s")
    expect_identical(unique(wt$factor), "W_1")
    expect_null(k295WFromDesign(data.frame(sample = "a", group = "x"), "sample"))
    d <- withr::local_tempdir(); k295Write(data.frame(assay = "all", design = "none", k = "NA", fallback = "not_recorded"), file.path(d, "ruv.tsv"))
    rec <- k295AppendW(w, d, "groups_all_features", "2")
    expect_identical(rec$n_factors, 2L); expect_identical(rec$n_samples, 3L)
    r <- utils::read.delim(file.path(d, "ruv.tsv"), stringsAsFactors = FALSE)
    expect_identical(nrow(r), 7L); expect_identical(sum(r$fallback == "w_from_design_matrix"), 6L)
    expect_true("w" %in% names(r))
    sc <- k295SchemaCheck(c("H1", "H2", "H4"), c("feature_id", "assay", "h1", "h2", "h3"))
    expect_identical(sc$matched_exact, 0L); expect_identical(sc$matched_lowercased, 2L)
    expect_identical(sc$unmatched_design, 1L); expect_identical(sc$unmatched_matrix, 1L); expect_identical(sc$case_only, 2L)
    cm <- k295ContrastLabels(c("groupKO-groupWT", "groupZ-groupWT"), list(c("KO", "WT")))
    expect_identical(cm$matched, c(TRUE, FALSE)); expect_identical(cm$declared[[1]], "KO|WT")
    env <- list(featureKey = function(feature_id, arm) data.frame(status = c("ok", "ok", "unmapped")[seq_along(feature_id)]))
    tc <- k295TruthCoverage(env, c("a", "b", "c"))
    expect_identical(tc$ok, 2L); expect_identical(tc$unmapped, 1L); expect_identical(tc$ambiguous, 0L)
    tcn <- k295TruthCoverage(list(), c("a"))
    expect_true(is.na(tcn$ok)); expect_false(is.na(tcn$note))
    rr <- k295RecordSanitise(list(ruv_df_adjustment = list(not_tested = paste0("p", 1:800), k_apply = 2L), history = c("a", "b")))
    expect_identical(rr$ruv_df_adjustment$not_tested$count, 800L); expect_identical(rr$history, c("a", "b"))
    expect_null(k295RecordSanitise(NULL))
})

test_that("scorer wiring: option class, config, nuisance resolution, plan rows, key remap and truth files with species", {
    expect_identical(k295OptionClass("prot_lfq", "none"), "none")
    expect_identical(k295OptionClass("prot_lfq", "legacy_automatic"), "correcting")
    expect_identical(k295OptionClass("prot_lfq", "groups_all_features"), "w_in_model")
    expect_identical(k295OptionClass("prot_dia_limpa", "legacy_correction"), "correcting")
    expect_identical(k295OptionClass("prot_dia_limpa", "legacy_covariates"), "w_in_model")
    expect_identical(k295OptionClass("trx_screen", "legacy_manual"), "w_in_model")
    expect_identical(k295OptionClass("metab_lc", "technical_replicates"), "w_in_model")
    config <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    expect_identical(config$band[config$unit_regex == "^(lc-full|p15)$"], "proteomics_dia")
    expect_false(is.null(k295ConfigFor(config, "lc-full"))); expect_false(is.null(k295ConfigFor(config, "airway-full")))
    expect_false(is.null(k295ConfigFor(config, "lipid_s0-u921"))); expect_false(is.null(k295ConfigFor(config, "Z168")))
    expect_null(k295ConfigFor(config, "nothing"))
    nz <- k295ResolveNuisance("batch,side", "categorical,categorical", c("sample", "group", "batch"))
    expect_identical(nz$cols, "batch"); expect_identical(nz$types, "categorical")
    d <- withr::local_tempdir()
    dfile <- file.path(d, "design.tsv")
    k295Write(data.frame(sample = c("a", "b", "c", "d"), group = c("x", "x", "y", "y"), replicate = c(1, 2, 1, 2)), dfile)
    cells <- data.frame(run = c("lc-full@none", "lc-full@legacy_automatic", "lc-full@groups_all_features", "lc-full@none@failure"),
                        unit = "lc-full", option = c("none", "legacy_automatic", "groups_all_features", "none"), route = "prot_dia",
                        set = "lc", variant = "N1", design = "A", induced = c("", "", "", "failure"), stringsAsFactors = FALSE)
    plan <- k295BuildPlan(cells, config, function(run) dfile, function(run) "x,y", truth_dir = "/t", contrast_map = "")
    expect_identical(nrow(plan), 3L)                                   # the induced failure is not scored
    expect_identical(plan$option_class, c("none", "correcting", "w_in_model"))
    expect_identical(unique(plan$baseline_run), "lc-full@none")
    expect_identical(unique(plan$nuisance_cols), "replicate"); expect_identical(unique(plan$nuisance_types), "order")
    expect_identical(unique(plan$key_adapter), "identity")          # featureKey sets are remapped before scoring
    expect_identical(unique(plan$truth_frame_rules), "ecoli")
    expect_identical(unique(plan$batch_main), "")
    cd <- file.path(d, "cells"); dir.create(file.path(cd, "r1"), recursive = TRUE)
    k295Write(data.frame(feature_id = c("P1;P2", "P3"), p = c(0.1, 0.2)), file.path(cd, "r1", "da.tsv"))
    n <- k295RemapKeys(cd, "r1", function(ids) c("K1", NA)[seq_along(ids)])
    expect_identical(n, 1L)
    nw <- utils::read.delim(file.path(cd, "r1", "da.tsv"), stringsAsFactors = FALSE)
    expect_identical(nw$feature_id, c("K1", "P3"))
    expect_true(file.exists(file.path(cd, "r1", "da-app.tsv")))
    tb <- list("E-C" = data.frame(key = c("K1", "K2"), class = c("changed", "null"), expected = c(1, 0), truth_status = "scored", reason = NA))
    expect_identical(k295WriteTruth(tb, file.path(d, "truth"), "k160", data.frame(key = c("K1", "K2"), species = c("yeast", "ecoli"))), 1L)
    tw <- utils::read.delim(file.path(d, "truth", "k160", "E-C.tsv"), stringsAsFactors = FALSE)
    expect_identical(tw$species, c("yeast", "ecoli"))
})

test_that("FT-10b: a design with technical libraries is collapsed to the matrix's units", {
    des <- data.frame(sample = c("RPMI_01_r1", "RPMI_01_r2", "Sera_01_r1", "Sera_01_r2"), group = c("RPMI", "RPMI", "Sera", "Sera"),
                      tech_rep_group = c("RPMI_1", "RPMI_1", "Sera_1", "Sera_1"), stringsAsFactors = FALSE)
    d <- k295CollapseDesign(des, c("feature_id", "assay", "RPMI_1", "Sera_1"))
    expect_identical(d$sample, c("RPMI_1", "Sera_1")); expect_identical(d$group, c("RPMI", "Sera")); expect_identical(nrow(d), 2L)
    d2 <- k295CollapseDesign(des, c("feature_id", "assay", "rpmi_01_r1", "rpmi_01_r2", "sera_01_r1", "sera_01_r2"))
    expect_identical(nrow(d2), 4L)                                       # lowercased match: unchanged
    d3 <- k295CollapseDesign(des, c("feature_id", "assay", "zzz"))
    expect_identical(nrow(d3), 4L)                                       # no column matches: unchanged
})

test_that("FT-10c: the collapse matches a summed unit named without its leading zeros", {
    des <- data.frame(sample = c("RPMI_01_r1", "RPMI_01_r2", "Sera_02_r1", "Sera_02_r2"), group = c("RPMI", "RPMI", "Sera", "Sera"),
                      tech_rep_group = c("RPMI_01", "RPMI_01", "Sera_02", "Sera_02"), stringsAsFactors = FALSE)
    d <- k295CollapseDesign(des, c("feature_id", "assay", "Sera_2", "RPMI_1"))
    expect_identical(sort(d$sample), c("RPMI_1", "Sera_2")); expect_identical(nrow(d), 2L)
    expect_identical(d$group[d$sample == "Sera_2"], "Sera")
})

test_that("the schema check counts matches after the collapse (SEQC lane summing)", {
    des <- data.frame(sample = c("s1_A_1_L1", "s1_A_1_L2", "s1_B_1_L1", "s1_B_1_L2"), group = c("A", "A", "B", "B"),
                      tech_rep_group = c("s1_A_1", "s1_A_1", "s1_B_1", "s1_B_1"), stringsAsFactors = FALSE)
    mc <- c("feature_id", "assay", "s1_A_1", "s1_B_1")
    raw <- k295SchemaCheck(des$sample, mc)
    col <- k295CollapseDesign(des, mc)
    after <- k295SchemaCheck(col$sample, mc)
    expect_identical(raw$unmatched_design, 4L)
    expect_identical(after$unmatched_design, 0L); expect_identical(after$matched_lowercased, 2L); expect_identical(after$unmatched_matrix, 0L)
})
