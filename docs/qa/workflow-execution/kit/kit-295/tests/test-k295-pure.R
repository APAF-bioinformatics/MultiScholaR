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
    expect_identical(k295ClassFromMessage("Normalization error: k = <n> and at most <n> can be estimated (a residual degree of freedom beside the groups and the batch) (ruv_k_above_limit)", tab), "ruv_k_above_limit")      # X-04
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
    expect_identical(config$band[config$unit_regex == "^p15"], "proteomics_dia"); expect_identical(config$primary_groups[config$unit_regex == "^p15"], "H1E_E,H1E_C")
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
    expect_identical(unique(plan$nuisance_cols), "replicate"); expect_identical(unique(plan$nuisance_types), "order")   # p15 (A), VAL-536
    expect_identical(unique(plan$key_adapter), "identity")          # featureKey sets are remapped before scoring
    expect_identical(unique(plan$truth_frame_rules), "ecoli")
    expect_identical(unique(plan$batch_main), "")
    cd <- file.path(d, "cells"); dir.create(file.path(cd, "r1"), recursive = TRUE)
    k295Write(data.frame(feature_id = c("P1;P2", "P3"), p = c(0.1, 0.2)), file.path(cd, "r1", "da.tsv"))
    n <- k295RemapKeys(cd, "r1", function(ids) data.frame(key = c("K1", NA)[seq_along(ids)], status = c("ok", "unmapped")[seq_along(ids)]))
    expect_identical(unname(n[["tables"]]), 1L); expect_identical(unname(n[["marked"]]), 1L)
    nw <- utils::read.delim(file.path(cd, "r1", "da.tsv"), stringsAsFactors = FALSE)
    expect_identical(nw$feature_id, c("K1", "unmapped:P3"))
    expect_true(file.exists(file.path(cd, "r1", "da-app.tsv")))
    tb <- list("E-C" = data.frame(key = c("K1", "K2"), class = c("changed", "null"), expected = c(1, 0), truth_status = "scored", reason = NA))
    expect_identical(k295WriteTruth(tb, file.path(d, "truth"), "k160", data.frame(key = c("K1", "K2"), species = c("yeast", "ecoli"))), 1L)
    tw <- utils::read.delim(file.path(d, "truth", "k160", "E-C.tsv"), stringsAsFactors = FALSE)
    expect_identical(tw$species, c("yeast", "ecoli"))
})

test_that("FT-10b: a design with technical libraries is collapsed to the matrix's units", {
    des <- data.frame(sample = c("RPMI_01_r1", "RPMI_01_r2", "Sera_01_r1", "Sera_01_r2"), group = c("RPMI", "RPMI", "Sera", "Sera"),
                      tech_rep_group = c("RPMI_1", "RPMI_1", "Sera_1", "Sera_1"), stringsAsFactors = FALSE)
    d <- k295CollapseDesign(des, c("feature_id", "assay", "RPMI_1", "Sera_1"), "tech_rep_group")
    expect_identical(d$sample, c("RPMI_1", "Sera_1")); expect_identical(d$group, c("RPMI", "Sera")); expect_identical(nrow(d), 2L)
    d2 <- k295CollapseDesign(des, c("feature_id", "assay", "rpmi_01_r1", "rpmi_01_r2", "sera_01_r1", "sera_01_r2"), "tech_rep_group")
    expect_identical(nrow(d2), 4L)                                       # lowercased match: unchanged
    d3 <- k295CollapseDesign(des, c("feature_id", "assay", "zzz"), "tech_rep_group")
    expect_identical(nrow(d3), 4L)                                       # no column matches: unchanged
})

test_that("FT-10c: the collapse matches a summed unit named without its leading zeros", {
    des <- data.frame(sample = c("RPMI_01_r1", "RPMI_01_r2", "Sera_02_r1", "Sera_02_r2"), group = c("RPMI", "RPMI", "Sera", "Sera"),
                      tech_rep_group = c("RPMI_01", "RPMI_01", "Sera_02", "Sera_02"), stringsAsFactors = FALSE)
    d <- k295CollapseDesign(des, c("feature_id", "assay", "Sera_2", "RPMI_1"), "tech_rep_group")
    expect_identical(sort(d$sample), c("RPMI_1", "Sera_2")); expect_identical(nrow(d), 2L)
    expect_identical(d$group[d$sample == "Sera_2"], "Sera")
})

test_that("the schema check counts matches after the collapse (SEQC lane summing)", {
    des <- data.frame(sample = c("s1_A_1_L1", "s1_A_1_L2", "s1_B_1_L1", "s1_B_1_L2"), group = c("A", "A", "B", "B"),
                      tech_rep_group = c("s1_A_1", "s1_A_1", "s1_B_1", "s1_B_1"), stringsAsFactors = FALSE)
    mc <- c("feature_id", "assay", "s1_A_1", "s1_B_1")
    raw <- k295SchemaCheck(des$sample, mc)
    col <- k295CollapseDesign(des, mc, "tech_rep_group")
    after <- k295SchemaCheck(col$sample, mc)
    expect_identical(raw$unmatched_design, 4L)
    expect_identical(after$unmatched_design, 0L); expect_identical(after$matched_lowercased, 2L); expect_identical(after$unmatched_matrix, 0L)
})

# ---- Declaration read 3, part 1 (wiring repairs; known-answer tests) ----

test_that("R3-12: da-counts go to the private folder unless the mode is score", {
    expect_identical(k295DaCountsPath("score", "/rec", "/cell"), "/rec/da-counts.tsv")
    for (m in c("", "schema-check", "anything")) expect_identical(k295DaCountsPath(m, "/rec", "/cell"), "/cell/private/da-counts.tsv")
})

test_that("R3-09: the collapse takes the declared unit column, refuses non-injective keys and varying columns, and counts", {
    des <- data.frame(sample = paste0("L", 1:4), group = c("x", "x", "y", "y"), batch = c("b1", "b1", "b2", "b2"),
                      unit = c("A_1", "A_1", "B_1", "B_1"), stringsAsFactors = FALSE)
    d <- k295CollapseDesign(des, c("feature_id", "assay", "A_1", "B_1"), "unit", "batch")
    expect_identical(sort(d$sample), c("A_1", "B_1")); expect_false(attr(d, "diag")$refused)
    # no declared unit column: nothing is searched
    d0 <- k295CollapseDesign(des, c("feature_id", "assay", "A_1", "B_1"), NULL)
    expect_identical(nrow(d0), 4L)
    # A_01 and A_1 collide
    des2 <- des; des2$unit <- c("A_01", "A_01", "A_1", "A_1")
    d2 <- k295CollapseDesign(des2, c("feature_id", "assay", "A_1", "A_01"), "unit")
    expect_true(attr(d2, "diag")$refused); expect_identical(attr(d2, "diag")$reason, "keys are not injective")
    expect_true(attr(d2, "diag")$key_collisions > 0L); expect_identical(nrow(d2), 4L)
    # 0.05 and 0.5 collide in the matrix columns
    des3 <- des; des3$unit <- c("0.05", "0.05", "0.5", "0.5")
    d3 <- k295CollapseDesign(des3, c("feature_id", "assay", "0.05", "0.5"), "unit")
    expect_true(attr(d3, "diag")$refused)
    # a column that varies within a unit: refused, counted
    des4 <- des; des4$batch <- c("b1", "b2", "b2", "b2")
    d4 <- k295CollapseDesign(des4, c("feature_id", "assay", "A_1", "B_1"), "unit", "batch")
    expect_true(attr(d4, "diag")$refused); expect_identical(attr(d4, "diag")$nonconstant_units, 1L)
    # NA cells per plan column
    des5 <- des; des5$batch[[2L]] <- NA
    d5 <- k295CollapseDesign(des5, c("feature_id", "assay", "A_1", "B_1"), "unit", "batch")
    expect_identical(unname(attr(d5, "diag")$na_cells[["batch"]]), 1L)
    # a column that is not in the design
    d6 <- k295CollapseDesign(des, c("feature_id", "assay", "A_1", "B_1"), "zzz")
    expect_true(attr(d6, "diag")$refused)
})

test_that("R3-10: only status ok keeps its key; the rest can never equal a truth key", {
    d <- withr::local_tempdir(); k295Write(data.frame(feature_id = c("P1", "P2", "P3"), p = 1), file.path(d, "r", "da.tsv"))
    n <- k295RemapKeys(d, "r", function(ids) data.frame(key = c("P2", "P3", "P3"), status = c("ok", "ambiguous", "unmapped")))
    tb <- utils::read.delim(file.path(d, "r", "da.tsv"), stringsAsFactors = FALSE)
    expect_identical(tb$feature_id, c("P2", "unmapped:P2", "unmapped:P3"))   # P2's id maps to the truth key P3's id? no: the second id is marked, its text is the app id P2
    expect_identical(unname(n[["marked"]]), 2L)
    expect_false(any(tb$feature_id[2:3] %in% c("P1", "P2", "P3")))
})

test_that("R3-11 writer: the contrast map carries the orientation, and reversed labels are counted", {
    cm <- k295ContrastLabels(c("groupE-groupC", "groupC-groupE", "groupE-groupZ"), list(c("E", "C")))
    expect_identical(cm$orientation, c("same", "reversed", NA_character_))
    expect_identical(cm$matched, c(TRUE, TRUE, FALSE))
})

test_that("R3-08: truth items are written per id and contrast; KIT-161 is split by reading; KIT-165 is B-A; Schurch n6 uses the hold-out", {
    tb <- function(k) data.frame(key = k, class = "null", expected = 0, truth_status = "scored", reason = NA)
    t161 <- list("ion1:E-A:share" = tb("a"), "ion1:E-A:fold" = tb("b"), "ion1:E-A:total" = tb("c"), "cox:H-L:human_constant" = tb("d"))
    it <- k295TruthItems(161L, t161, "ion1-full", "ion1")
    expect_identical(vapply(it, function(x) paste(x$id, x$contrast), ""), c("k161share E-A", "k161fold E-A"))
    ic <- k295TruthItems(161L, t161, "cox-full", "cox")
    expect_identical(vapply(ic, function(x) paste(x$id, x$contrast), ""), "k161 H-L")
    i165 <- k295TruthItems(165L, list(null = tb("lA:x")), "lipid_s0-u1")
    expect_identical(i165[[1L]]$id, "k165"); expect_identical(i165[[1L]]$contrast, "B-A")
    t163 <- list("D5-D6" = tb("e1"), "F7-D6" = tb("e2"), "M8-D6" = tb("e3"), "A-B" = tb("g1"), "Snf2-WT" = tb("y1"))
    hold <- tb("hold")
    expect_identical(vapply(k295TruthItems(163L, t163, "qbal", "quartet_bal"), function(x) x$id, ""), c("k163", "k163", "k163"))
    sn <- k295TruthItems(163L, t163, "schurch_n6-d1", "schurch_n6", holdout = hold)
    expect_identical(sn[[1L]]$table$key, "hold")
    sf <- k295TruthItems(163L, t163, "schurch_full", "schurch_full", holdout = hold)
    expect_identical(sf[[1L]]$table$key, "y1")
    sq <- k295TruthItems(163L, t163, "seqc-s1", "seqc", ercc = list("A-B" = tb("ERCC-1")))
    expect_identical(vapply(sq, function(x) x$id, ""), c("k163qpcr", "k163ercc"))
    d <- withr::local_tempdir()
    expect_identical(k295WriteTruthItems(it, d), 2L)
    expect_true(file.exists(file.path(d, "k161share", "E-A.tsv"))); expect_true(file.exists(file.path(d, "k161fold", "E-A.tsv")))
})

test_that("R3-08: the ERCC truth is the log2 ratio of the declared mixes", {
    ex <- data.frame(`ERCC ID` = c("E1", "E2", "E3"), subgroup = c("A", "B", "C"), `concentration in Mix 1 (attomoles/ul)` = c(100, 40, 10),
                     `concentration in Mix 2 (attomoles/ul)` = c(100, 10, 20), check.names = FALSE)
    tr <- k295ErccTruth(ex, c("A-B", "A-C", "C-D", "D-B"))
    expect_identical(tr[["A-B"]]$class, c("null", "changed", "changed"))
    expect_equal(tr[["A-B"]]$expected, c(0, 2, -1))
    expect_equal(tr[["A-C"]]$expected[[1L]], 0)                  # E1 is constant across mixes: 0 in every contrast
    expect_equal(tr[["A-C"]]$expected[[2L]], log2(40 / (0.75 * 40 + 0.25 * 10)))
    expect_equal(tr[["C-D"]]$expected[[3L]], log2((0.75 * 10 + 0.25 * 20) / (0.25 * 10 + 0.75 * 20)))
    expect_identical(nrow(k295ErccTruth(ex, "A-B", ids = "E2")[["A-B"]]), 1L)
})

test_that("R3-04: the plan row carries the declared fields; pairing and the safeguard", {
    config <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    expect_true(all(c("primary_groups", "display_assay", "bootstrap", "seed", "pair_rule", "full_unit") %in% names(config)))
    expect_identical(sum(config$unit_regex == "^p15"), 1L)          # one p15 line is active (the other is switched off)
    d <- withr::local_tempdir()
    mk <- function(u, batch) { f <- file.path(d, paste0(u, ".tsv")); k295Write(data.frame(sample = paste0(u, 1:2), group = c("D5", "D6"), batch = batch), f); f }
    cells <- data.frame(run = c("lipid_s0-u001@none", "lipid_s0-u001@groups_all_features", "schurch-full@none", "schurch-n6-d1@none", "H01a@none", "H01b@none", "H02a@none"),
                        unit = c("lipid_s0-u001", "lipid_s0-u001", "schurch-full", "schurch-n6-d1", "H01a", "H01b", "H02a"),
                        option = c("none", "groups_all_features", "none", "none", "none", "none", "none"),
                        route = c("lipid_canonical", "lipid_canonical", "trx_screen", "trx_screen", "metab_lc", "metab_lc", "metab_lc"),
                        set = c("lipid_s0", "lipid_s0", "schurch_full", "schurch_n6", "H", "H", "H"), variant = "N1", design = "A", induced = "", stringsAsFactors = FALSE)
    files <- stats::setNames(c(mk("a", "b1"), mk("a", "b1"), mk("sf", "x"), mk("sn", "x"), mk("h1a", c("b2", "b3")), mk("h1b", c("b4", "b5")), mk("h2a", c("b2", "b3"))), cells$run)
    labels <- data.frame(app_label = "groupB-groupA", declared = "B|A", stringsAsFactors = FALSE)
    primary_of <- function(run) if (grepl("schurch", run)) "Snf2,WT" else if (grepl("^H[0-9]", run)) "D5,D6" else "B,A"
    plan <- k295BuildPlan(cells, config, function(run) files[[run]], primary_of, records_dir = d, contrast_labels = labels)
    lp <- plan[plan$unit == "lipid_s0-u001", ]
    expect_identical(unique(lp$level), "lipid_s0")
    expect_identical(unique(lp$display_assay), "LCMS_Pos"); expect_identical(unique(lp$seed), "20261201")
    expect_identical(unique(lp$primary_contrast), "groupB-groupA"); expect_identical(unique(lp$n_samples), "2")
    expect_identical(unique(lp$nuisance_missing), "plate,order_within_plate")      # the declared columns the design lacks are listed
    expect_identical(unique(lp$treat_lfc), "0")
    expect_true(all(plan$primary_ok))
    pr <- k295AddPairing(plan, file.path(d, "pair"))
    p2 <- pr$plan
    expect_identical(p2$full_run[p2$unit == "schurch-n6-d1"], "schurch-full@none")
    expect_identical(p2$full_run[p2$unit == "schurch-full"], "")
    th <- p2[p2$unit == "H01a", ]
    expect_identical(th$pair_group, "split:H01"); expect_identical(th$level, "tl4_h")
    expect_true(file.exists(th$pair_shared_file))
    sh <- utils::read.delim(th$pair_shared_file, stringsAsFactors = FALSE)
    expect_identical(sh$shares, FALSE)
    expect_true(any(pr$check$status == "UNPAIRED" & pr$check$item == "split:H02"))     # H2a has no partner: the safeguard fires
    expect_true(any(pr$check$status == "paired" & pr$check$item == "split:H01"))
    shared_unit <- k295AddPairing(transform(plan[plan$unit == "H01a", ], design_file = files[["H01a@none"]]), file.path(d, "p3"))
    expect_true(any(shared_unit$check$status == "UNPAIRED"))
    # the declared primary is checked against the cell's own
    bad <- k295BuildPlan(cells[1L, ], config, function(run) files[[run]], function(run) "A,B", records_dir = d, contrast_labels = labels)
    expect_false(bad$primary_ok)
})

test_that("p15: A and B are one config line each and only one is active", {
    cfg <- utils::read.delim(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"), colClasses = "character", na.strings = character(), quote = "")
    p <- cfg[cfg$unit_regex == "^p15", ]
    expect_identical(nrow(p), 2L); expect_identical(sort(p$active), c("FALSE", "TRUE"))
    expect_identical(p$nuisance_cols[p$active == "TRUE"], "replicate"); expect_identical(p$nuisance_cols[p$active == "FALSE"], "")        # (A) active: VAL-536
    expect_true(all(nzchar(p$nuisance_note)))
})

test_that("R3-04: the treat threshold is read from the record's ledger line", {
    d <- withr::local_tempdir()
    jsonlite::write_json(list(treat_ledger = list("da x differential_expression-treat_lfc_cutoff 0.58 ui_default ui")), file.path(d, "record.json"), auto_unbox = TRUE)
    expect_identical(k295TreatLfc(file.path(d, "record.json")), "0.58")
    expect_identical(k295TreatLfc(file.path(d, "none.json")), "0")
})

test_that("scorer round 3 columns: readings, the replicate-group rule and the primary file are written from the config", {
    config <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    expect_identical(config$nuisance_readings[config$unit_regex == "^C[0-9]+_[0-9]+$"], "batch;side")
    expect_identical(config$nuisance_readings[config$unit_regex == "^qbal$"], "batch;protocol")
    expect_true(all(grepl("^regex:", config$rep_from[config$unit_regex %in% c("^(A15|Z168|Z156)$", "^C[0-9]+_[0-9]+$", "^H[0-9]+[ab]$")])))
    d <- withr::local_tempdir(); f <- file.path(d, "design.tsv")
    k295Write(data.frame(sample = c("tl4_b01_d5_1", "tl4_b01_d6_1"), group = c("D5", "D6"), batch = "b01", side = "H"), f)
    cells <- data.frame(run = "C0_01@none", unit = "C0_01", option = "none", route = "metab_lc", set = "C", variant = "N1", design = "A", induced = "", stringsAsFactors = FALSE)
    pl <- k295BuildPlan(cells, config, function(run) f, function(run) "D5,D6")
    expect_identical(pl$nuisance_readings, "batch;side"); expect_identical(pl$primary_file, file.path(d, "primary.txt"))
    expect_true(grepl("^regex:", pl$rep_from))
    # the regex rule gives the T-L4 replicate group <batch>_<material> from the sample name
    m <- regmatches("tl4_b01_d5_1", regexec("^tl4_(b[0-9]+)_([a-z0-9]+)_[0-9]+$", "tl4_b01_d5_1"))[[1L]]
    expect_identical(paste(m[-1L], collapse = "_"), "b01_d5")
})

test_that("R3-03 and the real unit ids: every family's unit id finds exactly one active config row; levels from the rule; per-assay k on a mixed refusal", {
    config <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    ids <- c("lc-full", "p15", "cox-full", "ion1-full", "R0-full", "tmt_tech-full", "airway-full", "qbal", "qpair-cross_time-D5", "qbatch-P_ILM_L1_B1",
             "seqc-AGR", "schurch-full", "schurch-n6-d3", "A15", "Z168", "Z156", "H01a", "H10b", "C0_01", "C2_10", "lipid_s0-u001", "lipid_s3-u010", "lipid_full-sp1", "lipid_s0-u921")
    for (u in ids) expect_identical(sum(vapply(config$unit_regex, function(r) grepl(r, u), logical(1))), 1L, info = u)
    lv <- function(u) k295LevelOf(config$level_rule[vapply(config$unit_regex, function(r) grepl(r, u), logical(1))][[1L]], u)
    expect_identical(lv("lipid_s0-u001"), "lipid_s0"); expect_identical(lv("lipid_s3-u010"), "lipid_s3"); expect_identical(lv("lipid_full-sp1"), "lipid_full")
    expect_identical(lv("qbatch-P_ILM_L1_B1"), "quartet_batch"); expect_identical(lv("qpair-cross_time-D5"), "quartet_pairs")
    expect_identical(lv("seqc-AGR"), "seqc"); expect_identical(lv("schurch-n6-d3"), "schurch_n6"); expect_identical(lv("schurch-full"), "")
    expect_identical(lv("C0_01"), "tl4_c0"); expect_identical(lv("C2_10"), "tl4_c2"); expect_identical(lv("H10b"), "tl4_h")
    expect_identical(lv("A15"), ""); expect_identical(lv("cox-full"), ""); expect_identical(lv("qbal"), "")
    # mixed refusal: LCMS_Pos kept 2 factors, LCMS_Neg was refused (no k): each assay keeps its own k
    fa <- list(LCMS_Pos = list(assay = "LCMS_Pos", status = "ok", k = 2L, ruv_k_estimate = 2L),
               LCMS_Neg = list(assay = "LCMS_Neg", status = "refused", reason = "too few controls"), T = list(status = "none", k = 0L))
    fo <- k295FactorsPerAssay(fa)
    expect_identical(fo$LCMS_Pos$k, "2"); expect_identical(fo$LCMS_Neg$k, "0"); expect_identical(fo$LCMS_Neg$status, "refused"); expect_identical(fo$T$k, "0")
    expect_null(k295FactorsPerAssay(NULL))
})

test_that("production unit tests use the real unit ids (a Schurch draw is schurch-n6-d<k>; the old name matches nothing)", {
    expect_true(k295IsSchurchDraw("schurch-n6-d1")); expect_true(k295IsSchurchDraw("schurch-n6-d10"))
    expect_false(k295IsSchurchDraw("schurch-full")); expect_false(k295IsSchurchDraw("schurch_n6-d1"))
    tb <- function(k) data.frame(key = k, class = "null", expected = 0, truth_status = "scored", reason = NA)
    sn <- k295TruthItems(163L, list("Snf2-WT" = tb("full")), "schurch-n6-d3", "schurch_n6", holdout = tb("hold"))
    expect_identical(sn[[1L]]$table$key, "hold")
    sf <- k295TruthItems(163L, list("Snf2-WT" = tb("full")), "schurch-full", "schurch_full", holdout = tb("hold"))
    expect_identical(sf[[1L]]$table$key, "full")
    expect_length(k295TruthItems(163L, list("D5-D6" = tb("a"), "F7-D6" = tb("b"), "M8-D6" = tb("c")), "qpair-cross_time-D5", "quartet_pairs"), 3L)
    expect_length(k295TruthItems(163L, list("D5-D6" = tb("a"), "F7-D6" = tb("b"), "M8-D6" = tb("c")), "qbatch-P_ILM_L1_B1", "quartet_batch"), 3L)
})

test_that("the plan is built from the cell specification joined to the results, completed non-induced cells only (the redo's wiring defect)", {
    specs <- data.frame(run = c("a@none", "a@x", "a@none@failure", "a@y"), unit = "airway-full", option = c("none", "groups_all_features", "none", "legacy_automatic"),
                        route = "trx_screen", set = "airway", variant = "N1", design = "A", induced = c("", "", "failure", ""), stringsAsFactors = FALSE)
    res <- data.frame(run = c("a@y", "a@x", "a@none", "a@none@failure"), exit = c("refused", "completed", "completed", "refused"), stringsAsFactors = FALSE)
    jx <- k295JoinSpecs(specs, res)
    expect_identical(jx$exit, c("completed", "completed", "refused", "refused"))
    expect_null(k295JoinSpecs(NULL, res))
    d <- withr::local_tempdir(); f <- file.path(d, "design.tsv"); k295Write(data.frame(sample = c("s1", "s2"), group = c("dex", "untrt"), cell = c("c1", "c2")), f)
    config <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    pl <- k295BuildPlan(jx, config, function(run) f, function(run) "dex,untrt")
    expect_identical(sort(pl$run), c("a@none", "a@x"))            # the refused cell and the induced failure are not scored
    expect_identical(unique(pl$nuisance_cols), "cell")
    # results without the specification select no cell (the defect)
    expect_null(tryCatch(k295BuildPlan(res, config, function(run) f, function(run) "dex,untrt"), error = function(e) NULL))
})

test_that("the scorer's label forms: A_vs_B is rewritten from the declared pair (original kept); ambiguous labels are counted and unchanged", {
    d <- withr::local_tempdir()
    k295Write(data.frame(feature_id = c("g1", "g2"), contrast = c("dex_vs_untrt", "dex_vs_untrt"), p = c(0.1, 0.2)), file.path(d, "r1", "da.tsv"))
    k295Write(data.frame(feature_id = "g1", contrast = "groupB-groupA", p = 0.1), file.path(d, "r2", "da.tsv"))
    k295Write(data.frame(feature_id = c("g1", "g2"), contrast = c("untrt_vs_dex", "a_vs_b_vs_c"), p = c(0.1, 0.2)), file.path(d, "r4", "da.tsv"))
    k295Write(data.frame(feature_id = "g1", contrast = "x_vs_y", p = 0.1), file.path(d, "r5", "da.tsv"))
    res <- k295NormaliseContrastLabels(d, c("r1", "r2", "r3", "r4", "r5"), list(c("dex", "untrt")))
    expect_identical(res$rewritten, 2L); expect_identical(res$ambiguous, 3L)       # r2's undeclared groupB-groupA, r4's a_vs_b_vs_c and r5's undeclared x_vs_y
    expect_identical(unique(utils::read.delim(file.path(d, "r1", "da.tsv"), stringsAsFactors = FALSE)$contrast), "dex-untrt")
    expect_identical(utils::read.delim(file.path(d, "r4", "da.tsv"), stringsAsFactors = FALSE)$contrast, c("untrt-dex", "a_vs_b_vs_c"))   # reversed order kept
    expect_identical(unique(utils::read.delim(file.path(d, "r5", "da.tsv"), stringsAsFactors = FALSE)$contrast), "x_vs_y")
    expect_identical(unique(utils::read.delim(file.path(d, "r1", "da-label-app.tsv"), stringsAsFactors = FALSE)$contrast), "dex_vs_untrt")
    expect_false(file.exists(file.path(d, "r2", "da-label-app.tsv")))
    # a declared pair whose group name contains _vs_: the label is still built from the pair (the scorer splits on the hyphen against the group names)
    k295Write(data.frame(feature_id = "g1", contrast = "a_vs_b_vs_c", p = 0.1), file.path(d, "r6", "da.tsv"))
    expect_identical(k295NormaliseContrastLabels(d, "r6", list(c("a_vs_b", "c")))$rewritten, 1L)   # exact form of the declared pair a_vs_b / c: still built from the pair
})

test_that("limma labels group<g1>-group<g2> are normalised to g1-g2 from the declared pair; a plain label is left alone", {
    d <- withr::local_tempdir()
    k295Write(data.frame(feature_id = c("a", "b", "c"), contrast = c("groupD5-groupD6", "groupF7-groupD6", "groupD6-groupD5"), p = 0.1), file.path(d, "m", "da.tsv"))
    k295Write(data.frame(feature_id = "a", contrast = "D5-D6", p = 0.1), file.path(d, "p", "da.tsv"))
    res <- k295NormaliseContrastLabels(d, c("m", "p"), list(c("D5", "D6"), c("F7", "D6")))
    expect_identical(res$rewritten, 1L); expect_identical(res$ambiguous, 0L)
    expect_identical(utils::read.delim(file.path(d, "m", "da.tsv"), stringsAsFactors = FALSE)$contrast, c("D5-D6", "F7-D6", "D6-D5"))
    expect_false(file.exists(file.path(d, "p", "da-label-app.tsv")))
    k295Write(data.frame(feature_id = "a", contrast = "groupX-groupY", p = 0.1), file.path(d, "u", "da.tsv"))
    expect_identical(k295NormaliseContrastLabels(d, "u", list(c("D5", "D6")))$ambiguous, 1L)
})

test_that("control names resolve one-to-one and case-insensitively to the data's exact identifiers; no match or ambiguity stays unmatched", {
    ids <- c("cholic acid", "glycocholic acid", "Taurocholic Acid", "taurocholic acid", "Other")
    r <- k295ResolveControls(c("Glycocholic acid", "Sulfadimethoxine", "Taurocholic acid", "cholic acid"), ids)
    expect_identical(r$status, c("resolved", "absent", "ambiguous", "resolved"))
    expect_identical(r$exact_identifier, c("glycocholic acid", NA, NA, "cholic acid"))
    expect_identical(r$table_spelling[[1L]], "Glycocholic acid")           # the table's spelling stays beside the exact identifier
    expect_identical(nrow(k295ResolveControls(character(), ids)), 0L)
})

test_that("the controls trace compares names case-insensitively (the table spells a control with a capital, the data in lowercase)", {
    expect_identical(k295PresentCaseless(c("Glycocholic acid", "cholic acid", "Sulfadimethoxine"), c("glycocholic acid", "cholic acid", "x")), c(TRUE, TRUE, FALSE))
    expect_identical(k295PresentCaseless(character(), "a"), logical())
})

test_that("a parameter record {name, value} whose name carries control has its value held as count and sha256 (the withheld supplied record)", {
    rec <- list(steps = list(list(parameters = list(list(name = "k", value = 2L), list(name = "ruv_control_ids", value = list(value = paste0("P", 1:2122)))))))
    clean <- k295RecordSanitise(rec)
    pr <- clean$steps[[1L]]$parameters
    expect_identical(pr[[1L]]$value, 2L)
    expect_identical(pr[[2L]]$value$count, 2122L); expect_identical(nchar(pr[[2L]]$value$sha256), 64L)
    expect_true(k295RecordCheck(clean)$ok)
})

test_that("the contrast map uses the same declared-pair normalisation as the DA table; an undeclared label is unchanged", {
    pairs <- list(c("D5", "D6"), c("F7", "D6"))
    expect_identical(k295NormaliseLabels(c("groupD5-groupD6", "dex_vs_x", "groupF7-groupD6", "D5-D6"), pairs), c("D5-D6", "dex_vs_x", "F7-D6", "D5-D6"))
    expect_identical(k295NormaliseLabels(character(), pairs), character())
    expect_identical(k295NormaliseLabels("dex_vs_untrt", list(c("dex", "untrt"))), "dex-untrt")
})

test_that("cross-unit pairing on multi-unit fixtures: Schurch draws and their full unit, a two-level lipid set, T-L4 halves with a split boundary, Quartet batch units", {
    config <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    d <- withr::local_tempdir()
    mkd <- function(u, batch, grp = c("A", "B")) { f <- file.path(d, paste0(u, ".tsv")); k295Write(data.frame(sample = paste0(u, "_", 1:2), group = grp, batch = batch), f); f }
    spec <- function(runs, units, opts, route, set) data.frame(run = runs, unit = units, option = opts, route = route, set = set, variant = "N1", design = "A", induced = "", exit = "completed", stringsAsFactors = FALSE)
    plan_of <- function(specs, primary) {
        files <- stats::setNames(vapply(seq_len(nrow(specs)), function(i) mkd(specs$unit[[i]], c("b1", "b2")), ""), specs$run)
        k295BuildPlan(specs, config, function(run) files[[run]], function(run) primary)
    }
    # (1) Schurch: full + two draws, two options
    s1 <- spec(c("sf@none", "sf@g", "d1@none", "d1@g", "d2@none", "d2@g"), c(rep("schurch-full", 2), rep("schurch-n6-d1", 2), rep("schurch-n6-d2", 2)),
               rep(c("none", "groups_all_features"), 3), "trx_screen", c(rep("schurch_full", 2), rep("schurch_n6", 4)))
    p1 <- k295AddPairing(plan_of(s1, "Snf2,WT"), file.path(d, "o1"))
    expect_identical(p1$plan$full_run[p1$plan$run == "d1@none"], "sf@none"); expect_identical(p1$plan$full_run[p1$plan$run == "d2@g"], "sf@g")
    expect_identical(p1$plan$full_run[p1$plan$unit == "schurch-full"], c("", ""))
    expect_identical(nrow(p1$check), 0L)
    s1m <- s1[s1$run != "sf@g", ]                                  # the full unit lacks the groups_all_features cell
    p1m <- k295AddPairing(plan_of(s1m, "Snf2,WT"), file.path(d, "o1m"))
    expect_identical(sort(p1m$check$item[p1m$check$status == "UNPAIRED"]), c("d1@g", "d2@g"))
    # (2) two-level lipid set: levels aggregate, nothing pairs
    s2 <- spec(c("a1@none", "a2@none", "b1@none", "b2@none"), c("lipid_s0-u001", "lipid_s0-u002", "lipid_s1-u001", "lipid_s1-u002"), "none", "lipid_canonical", c("lipid_s0", "lipid_s0", "lipid_s1", "lipid_s1"))
    p2 <- k295AddPairing(plan_of(s2, "B,A"), file.path(d, "o2"))
    expect_identical(p2$plan$level, c("lipid_s0", "lipid_s0", "lipid_s1", "lipid_s1")); expect_identical(p2$plan$pair_group, rep("", 4)); expect_identical(nrow(p2$check), 0L)
    # (3) T-L4 halves: two complete splits and one half alone; the boundary between splits is never crossed
    hu <- c("H01a", "H01b", "H02a", "H02b", "H03a")
    s3 <- spec(paste0(hu, "@none"), hu, "none", "metab_lc", "H")
    files3 <- stats::setNames(c(mkd("H01a", c("b2", "b3")), mkd("H01b", c("b4", "b5")), mkd("H02a", c("b2", "b6")), mkd("H02b", c("b6", "b7")), mkd("H03a", c("b8", "b9"))), s3$run)
    p3 <- k295AddPairing(k295BuildPlan(s3, config, function(run) files3[[run]], function(run) "D5,D6"), file.path(d, "o3"))
    expect_identical(sort(unique(p3$plan$pair_group)), c("split:H01", "split:H02", "split:H03"))
    expect_identical(sort(p3$check$item[p3$check$status == "paired"]), c("split:H01", "split:H02"))
    expect_identical(p3$check$item[p3$check$status == "UNPAIRED"], "split:H03")
    sh1 <- utils::read.delim(p3$plan$pair_shared_file[p3$plan$unit == "H01a"], stringsAsFactors = FALSE)
    sh2 <- utils::read.delim(p3$plan$pair_shared_file[p3$plan$unit == "H02a"], stringsAsFactors = FALSE)
    expect_identical(nrow(sh1), 1L); expect_identical(nrow(sh2), 1L)
    expect_false(sh1$shares); expect_true(sh2$shares)                 # H02a and H02b both hold b6: they share a batch; H01a and H01b do not
    expect_false(any(sh1$unit_a %in% c("H02a", "H02b") | sh1$unit_b %in% c("H02a", "H02b")))   # no pair crosses a split boundary
    # (4) Quartet batch units: one group, three pairs; a single unit is UNPAIRED
    qu <- c("qbatch-A", "qbatch-B", "qbatch-C")
    s4 <- spec(paste0(qu, "@none"), qu, "none", "trx_screen", "quartet_batch")
    p4 <- k295AddPairing(plan_of(s4, "D5,D6"), file.path(d, "o4"))
    expect_identical(unique(p4$plan$pair_group), "level:quartet_batch"); expect_identical(p4$check$status, "paired")
    expect_identical(nrow(utils::read.delim(p4$plan$pair_shared_file[[1L]], stringsAsFactors = FALSE)), 3L)
    p4one <- k295AddPairing(plan_of(s4[1L, ], "D5,D6"), file.path(d, "o4b"))
    expect_identical(p4one$check$status, "UNPAIRED")                   # a request that holds one unit of a group (the group split across jobs)
})

test_that("SEQC supplied controls: the ratio-1 ERCC subgroup of the ExFold table intersected with the unit's features", {
    ex <- data.frame(`ERCC ID` = c("ERCC-1", "ERCC-2", "ERCC-3", "ERCC-4"), subgroup = c("A", "B", "C", "A"),
                     `concentration in Mix 1 (attomoles/ul)` = c(100, 40, 10, 50), `concentration in Mix 2 (attomoles/ul)` = c(100, 10, 20, 50), check.names = FALSE)
    r <- k295SeqcControls(ex, c("ERCC-1", "ERCC-2", "ERCC-4", "GENE1"))
    expect_identical(r$n_matched, 2L); expect_equal(r$share_matched, 1)
    expect_false(r$applicable); expect_identical(r$controls, character()); expect_match(r$gate, "not applicable: n < 20 ratio-1 ERCC after the expression filter", fixed = TRUE)   # P2-11
    r2 <- k295SeqcControls(ex, c("ERCC-1", "GENE1"))
    expect_identical(r2$n_matched, 1L); expect_identical(r2$unmatched, "ERCC-4"); expect_equal(r2$share_matched, 0.5)
    expect_identical(length(k295SeqcControls(ex, character())$controls), 0L)
})

test_that("P2-09: log lines that could carry a call count have their digits masked", {
    x <- c("Glimma: Highlighting 123 significant genes (45 up, 78 down)", "Found 9 significant proteins", "INFO read 1000 rows", "12 up and 3 down", "plain 7", "Highlighting 4 genes")
    m <- k295MaskLines(x)
    expect_identical(m[[1L]], "Glimma: Highlighting <n> significant genes (<n> up, <n> down)")
    expect_identical(m[[2L]], "Found <n> significant proteins"); expect_identical(m[[3L]], "INFO read 1000 rows")
    expect_false(any(grepl("[0-9]", m[c(1L, 2L, 4L, 6L)]))); expect_identical(m[[5L]], "plain 7")
    expect_identical(k295MaskLines(character()), character())
})

test_that("P2-01: every counted pre-flight unit id finds exactly one active plan-config row", {
    cfg <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    ids <- readLines(file.path(root, "docs/qa/workflow-execution/kit/kit-295/tests/preflight-unit-ids.txt"))
    ids <- ids[!grepl("^ion0", ids)]            # ion0 is not a counted unit (KIT-161 counts ion1 only)
    expect_gt(length(ids), 100L)
    n <- vapply(ids, function(u) sum(vapply(cfg$unit_regex, function(r) grepl(r, u), logical(1))), 1L)
    expect_equal(unname(n), rep(1L, length(ids)))
})

test_that("P2-04: a refused assay carries a refusal note and k 0; a computed assay carries none", {
    r <- k295FactorsPerAssay(list(a = list(status = "refused", reason = "x"), b = list(status = "computed", k = 2)))
    expect_equal(r$a$k, "0"); expect_true(grepl("refused", r$a$note)); expect_null(r$b$note); expect_equal(r$b$k, "2")
})

test_that("P2-02, P2-03: C sets pair by level; bootstrap flags are as declared", {
    cfg <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    g <- function(u) k295ConfigFor(cfg, u)
    expect_equal(g("C0_3")$pair_rule, "level"); expect_equal(k295LevelOf(g("C2_7")$level_rule, "C2_7"), "tl4_c2")
    expect_equal(g("qbal")$bootstrap, "TRUE"); expect_equal(g("schurch-full")$bootstrap, "TRUE"); expect_equal(g("schurch-n6-d1")$bootstrap, "FALSE")
    expect_equal(g("A15")$bootstrap, "TRUE"); expect_equal(g("seqc-site1")$bootstrap, "FALSE")
})

test_that("P2-11: with 23 ratio-1 ids all present the SEQC gate is applicable and lists them", {
    n <- 25L
    ex <- data.frame(`ERCC ID` = sprintf("ERCC-%02d", 1:n), `concentration in Mix 1 (attomoles/ul)` = rep(10, n), `concentration in Mix 2 (attomoles/ul)` = rep(10, n), check.names = FALSE)
    r <- k295SeqcControls(ex, sprintf("ERCC-%02d", 1:n))
    expect_true(r$applicable); expect_length(r$controls, n); expect_identical(r$gate, "applicable")
    r2 <- k295SeqcControls(ex, sprintf("ERCC-%02d", 1:19)); expect_false(r2$applicable); expect_identical(r2$n_matched, 19L)
})

test_that("P2-12: the ERCC truth defaults to the A-B contrast only", {
    ex <- data.frame(`ERCC ID` = c("E1", "E2"), `concentration in Mix 1 (attomoles/ul)` = c(100, 40), `concentration in Mix 2 (attomoles/ul)` = c(100, 10), check.names = FALSE)
    expect_identical(names(k295ErccTruth(ex)), "A-B")
})

test_that("P2-07: the sealed export holds counts per measure and status, never a metric value", {
    d <- withr::local_tempdir(); o <- file.path(d, "out"); dir.create(file.path(d, "priv"))
    m <- data.frame(run = c("r1", "r1", "r2", "r2"), measure = c("truth_fdp", "truth_tpr", "truth_fdp", "scorer_error"), assay = "", contrast = "", detail = "",
                    value = c(0.123456, 0.654321, 0.111111, NA), status = c("computed", "computed", "computed", "not computed (scorer error)"), stringsAsFactors = FALSE)
    k295Write(m, file.path(d, "priv", "metrics.tsv")); k295Write(data.frame(run = "r1", needs = "r2", partner = "r3"), file.path(d, "priv", "set-unpaired.tsv"))
    k295Write(data.frame(a = 1:3), file.path(d, "priv", "agreement.tsv"))
    k295SealedExport(file.path(d, "priv"), o)
    expect_false(file.exists(file.path(o, "metrics.tsv")))
    ct <- utils::read.delim(file.path(o, "sealed-counts.tsv")); expect_equal(ct$n_rows[ct$measure == "truth_fdp" & ct$status == "computed"], 2L)
    expect_equal(utils::read.delim(file.path(o, "sealed-totals.tsv"))$scorer_error_rows, 1L)
    expect_equal(utils::read.delim(file.path(o, "sealed-files.tsv"))$n_rows[1L], 3L)
    all_txt <- unlist(lapply(list.files(o, full.names = TRUE), readLines)); expect_false(any(grepl("0.123456|0.654321|0.111111", all_txt)))
})

test_that("extra preparation arguments: integer lists are integers (KIT-166 c_levels), names stay character", {
    expect_identical(k295ParseExtraValue("0,2"), c(0L, 2L)); expect_identical(k295ParseExtraValue("10"), 10L)
    expect_identical(k295ParseExtraValue("A15,C,H"), c("A15", "C", "H")); expect_identical(k295ParseExtraValue("quartet_bal"), "quartet_bal")
})

test_that("KIT-163 truth components follow the request's units", {
    expect_identical(k295TruthComponents(c("qbal", "qpair-1")), "quartet")
    expect_identical(k295TruthComponents(c("seqc-AGR", "seqc-BGI")), "taqman")
    expect_identical(k295TruthComponents(c("schurch-full", "schurch-n6-d3")), "schurch")
    expect_identical(k295TruthComponents("airway-full"), c("quartet", "taqman", "primepcr", "schurch"))
})

test_that("a truth shared by the units of a job is written once; the first file stays", {
    d <- withr::local_tempdir()
    it1 <- list(list(id = "k165", contrast = "B-A", table = data.frame(key = "a", class = "null", expected = 0)))
    it2 <- list(list(id = "k165", contrast = "B-A", table = data.frame(key = "b", class = "null", expected = 0)))
    k295WriteTruthItems(it1, d); expect_identical(k295WriteTruthItems(it2, d), 1L)
    expect_identical(utils::read.delim(file.path(d, "k165", "B-A.tsv"))$key, "a")
})

test_that("declared nuisance readings are kept only where every named column exists in the design", {
    expect_identical(k295KeepReadings("batch;protocol", "batch"), "batch")
    expect_identical(k295KeepReadings("batch,protocol;lane", c("batch", "lane")), "lane")
    expect_identical(k295KeepReadings("", "batch"), ""); expect_identical(k295KeepReadings("batch", character()), "")
})

# ---- Declaration read 4 repairs (tests committed before the code; each fails on 8bd7b14b2) ----------------------------------------
kit_dir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295")

test_that("D4-04: no helper named n shadows the ticket number in the runner sources", {
    for (f in c("lifecycle.R", "counted.R")) {
        ln <- readLines(file.path(kit_dir, f), warn = FALSE)
        expect_false(any(grepl("^\\s*n <- function", ln)), info = f)
    }
})

test_that("D4-03: each quartet_pairs unit declares its own donor against D6 as the primary contrast", {
    cfg <- k295PlanConfig(file.path(kit_dir, "plan-config.tsv"))
    ids <- grep("^qpair-", readLines(file.path(kit_dir, "tests/preflight-unit-ids.txt")), value = TRUE)
    expect_gt(length(ids), 11L)
    for (u in ids) expect_identical(k295ConfigFor(cfg, u)$primary_groups, paste0(sub("^.*-", "", u), ",D6"), info = u)
    expect_identical(k295ConfigFor(cfg, "qbal")$primary_groups, "D5,D6")
})

test_that("D4-01: the transcriptomics legacy cells read their W from the design matrix like the other W-in-model options", {
    expect_true(k295WantsWFromDesign("transcriptomics", "legacy_automatic"))
    expect_true(k295WantsWFromDesign("transcriptomics", "legacy_manual"))
    expect_true(k295WantsWFromDesign("transcriptomics", "groups_all_features"))
    expect_false(k295WantsWFromDesign("transcriptomics", "none"))
    expect_false(k295WantsWFromDesign("proteomics", "legacy_automatic"))
    expect_true(k295WantsWFromDesign("proteomics", "first_pass_nulls"))
})

test_that("D4-06: the exemplar candidates let the 9.2 item 4 rule decide: quartet_bal, not a SEQC site", {
    cfg <- k295PlanConfig(file.path(kit_dir, "plan-config.tsv"))
    expect_identical(k295ConfigFor(cfg, "qbal")$exemplar_candidate, "TRUE")
    expect_identical(k295ConfigFor(cfg, "seqc-AGR")$exemplar_candidate, "FALSE")
})

test_that("D4-05: the 14 counted requests exist, use lower-case names and fit the job limit with set-up", {
    fs <- list.files(file.path(kit_dir, "counted-requests"), "[.]json$", full.names = TRUE)
    expect_length(fs, 14L)
    for (f in fs) {
        j <- jsonlite::read_json(f)
        expect_match(j$label, "^[a-z0-9._-]+$", info = f)
        tot <- sum(vapply(j$scripts, function(s) as.numeric(s$timeout_minutes), 1)) + 15
        expect_lte(tot, 345, label = basename(f))
        expect_true(all(vapply(j$scripts, function(s) as.numeric(s$timeout_minutes) <= 280, logical(1))), info = f)
    }
})
