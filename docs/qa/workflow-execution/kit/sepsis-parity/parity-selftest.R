# Sepsis parity (post hoc, descriptive): the self-test I-self of plan section 4. Synthetic fixtures only; no file of the project and no
# real identifier is read. It prints "fixture <name>: pass|fail" per fixture and a final "SELFTEST pass|fail", and nothing else.
# Needs parity-handler.R, parity-guard.R, parity-measures.R and parity-rows.R sourced first. Base R plus digest.

st_good <- function() data.frame(omic = "rna", source = "sd7", row_id = "E", measure_id = "spearman_rho", group_id = NA_character_,
    n = 100, k = NA_real_, estimate = 0.9, interval_low = 0.8, interval_high = 0.95, label = "high", hash_value = NA_character_, stringsAsFactors = FALSE)

st_with <- function(df, ...) { a <- list(...); for (nm in names(a)) df[[nm]] <- a[[nm]]; df }

st_synthetic_M <- function(n = 200L) {
    i <- seq_len(n)
    lt <- 2 * sin(i / 7); lo <- 0.5 + 0.9 * lt + 0.1 * cos(3 * i)
    po <- pmax(10^(-1.5 * abs(lo)), 1e-12); pt <- pmax(10^(-1.5 * abs(lt)), 1e-12)
    data.frame(id = sprintf("synthetic_feature_%03d", i), lo = lo, po = po, ao = pm_bh(po), as = NA_real_, lt = lt, at = pm_bh(pt), ord_t = pt,
        stringsAsFactors = FALSE)
}

st_leak <- function(make_bad, register = character(), expect = NULL) {
    pg_reset_universe(); on.exit(pg_reset_universe())
    pg_register(register)
    good_ok <- length(pg_check(st_good())) == 0L
    problems <- pg_check(make_bad(st_good()))
    good_ok && length(problems) > 0L && (is.null(expect) || expect %in% problems)
}

st_fixtures <- list(
    spearman_fisher = function() {
        sp <- pm_spearman(1:5, c(2, 1, 4, 3, 5))
        abs(sp[["rho"]] - 0.8) < 1e-12 && sp[["n"]] == 5 && abs(sp[["lo"]] - (-0.2796)) < 1e-3 && abs(sp[["hi"]] - 0.9862) < 1e-3 &&
            identical(pm_band(0.8), "high") && identical(pm_band(0.79), "moderate") && identical(pm_band(0.49), "low")
    },
    wilson = function() { w <- pm_wilson(5, 10); abs(w[[1L]] - 0.2366) < 1e-3 && abs(w[[2L]] - 0.7634) < 1e-3 },
    exact_binomial = function() { e <- pm_exact(0, 10); e[[1L]] == 0 && abs(e[[2L]] - 0.3085) < 1e-3 },
    cat_identical_lists = function() {
        id <- paste0("id", 1:100); ct <- pm_cat(id, 1:100, 100:1, 1:100, 100:1)
        nrow(ct) == 3L && all(ct$cat == 1) && all(abs(ct$chance - ct$k / 100) < 1e-12)
    },
    shift_and_slope_of_planted_offset_and_scale = function() {
        t <- seq(-3, 3, length.out = 61); o <- 0.5 + 2 * t
        sh <- pm_shift(o, t)
        abs(sh[["median"]] - 0.5) < 1e-9 && abs(pm_slope(o, t) - 2) < 1e-9
    },
    bh_by_hand = function() {
        all(abs(pm_bh(c(0.01, 0.04, 0.03, 0.005)) - c(0.02, 0.04, 0.04, 0.02)) < 1e-12)
    },
    missing_value_exclusion = function() {
        b <- pm_bh(c(0.01, NA, 0.04, 0.03, 0.005))
        is.na(b[[2L]]) && all(abs(b[-2L] - c(0.02, 0.04, 0.04, 0.02)) < 1e-12)
    },
    orientation_check_fires_on_reversed = function() {
        a <- seq(-3, 3, length.out = 100); keep <- rep(TRUE, 100)
        identical(pm_orient(a, -a, keep)$status, "reversed") && identical(pm_orient(a, 1.1 * a, keep)$status, "pass") &&
            identical(pm_orient(a[1:20], a[1:20], keep[1:20])$status, "few") && identical(pm_orient(a, 5 * a, keep)$status, "scale")
    },
    isd_group_by_tag_or_description = function() {
        g <- data.frame(locus = paste0("L", 1:5), protein = c("WP_1.1", "WP_2.1", "WP_3.1", "WP_4.1", "WP_5.1"),
            gene = c("isdB", NA, NA, "hemE", "harA"),
            product = c("heme uptake protein IsdB", "LPXTG-anchored heme-scavenging protein IsdA", "staphylobilin-forming heme oxygenase IsdI",
                "uroporphyrinogen decarboxylase", "haptoglobin-binding heme uptake protein HarA"), stringsAsFactors = FALSE)
        tag_only <- unique(pm_strip_version(g$protein[!is.na(g$gene) & grepl("^isd[A-I]$", g$gene)]))
        rev8 <- unique(pm_strip_version(g$protein[(!is.na(g$gene) & grepl("^isd[A-I]$", g$gene)) | grepl("iron-regulated surface determinant|\\bisd[A-I]\\b", g$product, ignore.case = TRUE)]))   # the rev 8 rule: HarA was not a member
        both <- pr_isd_set(g)
        length(tag_only) == 1L && identical(sort(both), c("WP_1", "WP_2", "WP_3", "WP_5")) && length(rev8) == 3L && !"WP_4" %in% both &&
            identical(pr_isd_set(data.frame(protein = "WP_9.1", gene = NA, product = "Iron-Regulated Surface Determinant protein", stringsAsFactors = FALSE)), "WP_9")
    },
    metabolite_groups_are_always_called_and_gc_first = function() {
        pg_reset_universe(); on.exit(pg_reset_universe())
        mk <- function(keys, sgn) {
            k <- length(keys); lfc <- sgn * seq(1, 2, length.out = k)
            o <- data.frame(hmdb = unname(PR_NAMED_HMDB[keys]), namekey = keys, lo = lfc, po = rep(0.001, k), ao = rep(0.001, k), stringsAsFactors = FALSE)
            s <- data.frame(hmdb = unname(PR_NAMED_HMDB[keys]), namekey = keys, lt = lfc, at = rep(0.001, k), stringsAsFactors = FALSE)
            list(o = o, s = s, scale = FALSE)
        }
        gc <- mk(c("cholesterol", "palmiticacid", "oleicacid"), 1); lc <- mk("palmiticacid", -1)   # palmitic acid in both views: GC-MS (up) must be used, not LC-MS (down)
        both <- pp_new(); pr_metab_groups(both, list(gc = gc, lc = lc)); tb <- pp_table(both)
        one <- pp_new(); pr_metab_groups(one, list(lc = lc)); t1 <- pp_table(one)
        pick <- function(t, m, g) t$estimate[t$measure_id == m & t$group_id %in% g]
        src <- paste(deparse(body(pr_run_metab)), collapse = " ")
        identical(pick(tb, "g_up_ours", "c"), 3) && identical(pick(tb, "g_down_ours", "c"), 0) && identical(pick(tb, "g_up_theirs", "c"), 3) &&
            sum(t1$measure_id == "g_reason" & t1$label == "view_stopped") == 2L &&
            grepl("pr_metab_groups(acc, views)", src, fixed = TRUE) && !grepl("length(views)", src, fixed = TRUE)   # the call is not conditional on both views (rev 6 defect)
    },
    o_d_bar_is_ninety_percent = function() {
        a <- c(seq(-3, -1.1, length.out = 50), seq(1.1, 3, length.out = 50)); keep <- rep(TRUE, 100)
        flip <- function(k) { r <- a; i <- round(seq(1, 100, length.out = k)); r[i] <- -r[i]; r }
        r92 <- flip(8); r89 <- flip(11)
        identical(pm_orient(a, r92, keep, min_share = 0.90)$status, "pass") && identical(pm_orient(a, r89, keep, min_share = 0.90)$status, "fail") &&
            identical(pm_orient(a, r92, keep)$status, "fail") &&
            abs(pm_orient(a, r92, keep, min_share = 0.90)$share - 0.92) < 1e-12 && abs(pm_orient(a, r89, keep, min_share = 0.90)$share - 0.89) < 1e-12
    },
    named_metabolite_groups_with_one_stopped_view = function() {
        pg_reset_universe(); on.exit(pg_reset_universe())
        mk <- function(keys) {
            k <- length(keys); lfc <- seq(1, 2, length.out = k)
            o <- data.frame(hmdb = unname(PR_NAMED_HMDB[keys]), namekey = keys, lo = lfc, po = rep(0.001, k), ao = rep(0.001, k), stringsAsFactors = FALSE)
            s <- data.frame(hmdb = unname(PR_NAMED_HMDB[keys]), namekey = keys, lt = lfc, at = rep(0.001, k), stringsAsFactors = FALSE)
            list(o = o, s = s, scale = FALSE)
        }
        lc <- mk(c("palmiticacid", "betaine", "taurine"))
        one <- pp_new(); pr_named_metab(one, list(lc = lc)); t1 <- pp_table(one)
        gc <- mk(c("cholesterol", "palmiticacid", "oleicacid", "betaine", "dimethylglycine", "taurine"))
        two <- pp_new(); pr_named_metab(two, list(gc = gc, lc = lc)); t2 <- pp_table(two)
        zero <- pp_new(); pr_named_metab(zero, list()); t0 <- pp_table(zero)
        gs <- gc; gs$scale <- TRUE
        sc <- pp_new(); pr_named_metab(sc, list(gc = gs, lc = lc)); t3 <- pp_table(sc)
        length(pg_check(t1)) == 0L && length(pg_check(t0)) == 0L &&
            all(c("c", "d") %in% t1$group_id[t1$measure_id == "g_reason" & t1$label == "view_stopped"]) &&
            sum(t1$measure_id == "g_verdict_ours" & t1$label == "not_testable") == 2L && !any(t1$measure_id == "g_up_ours") &&
            sum(t0$measure_id == "g_reason" & t0$label == "view_stopped") == 2L &&
            !any(t2$measure_id == "g_reason") && sum(t2$measure_id == "g_quantified_ours") == 2L &&
            sum(t3$measure_id == "g_reason" & t3$label == "view_stopped") == 2L
    },
    one_call_function_on_both_sides = function() {
        t1 <- data.frame(padj = c(0.01, 0.2, 0.04), lfc = c(2, 3, 0.5)); t2 <- t1
        sum(pm_call(t1$padj, t1$lfc, TRUE)) == 1L && sum(pm_call(t1$padj, t1$lfc, FALSE)) == 2L &&
            identical(pm_call(t1$padj, t1$lfc, TRUE), pm_call(t2$padj, t2$lfc, TRUE))
    },
    matching_passes_and_duplicates = function() {
        a <- c("A.1", "B.1", "C.1", "C.1", "D.1"); b <- c("B.1", "A.2", "E.1", "C.1", "D.1")
        m <- pm_match_keys(list(a, pm_strip_version(a)), list(b, pm_strip_version(b)), c("exact", "second_key"))
        sum(m$how == "exact") == 2L && sum(m$how == "second_key") == 1L && m$excluded_ours == 2L && m$excluded_theirs == 0L
    },
    group_verdict_rule = function() {
        identical(pm_verdict(c(1, 2, 1.5, 3), c(TRUE, TRUE, FALSE, TRUE), "up"), "agree") &&
            identical(pm_verdict(-c(1, 2, 1.5, 3), c(TRUE, TRUE, FALSE, TRUE), "up"), "disagree") &&
            identical(pm_verdict(c(1, -1, 1, -1), c(TRUE, TRUE, FALSE, TRUE), "up"), "mixed") &&
            identical(pm_verdict(c(1, 2), c(TRUE, TRUE), "up"), "not_testable")
    },
    leak_feature_id_column = function() st_leak(function(d) st_with(d, feature_id = "EW029_RS00005"), expect = "columns"),
    leak_gene_symbol_in_a_name_column = function() st_leak(function(d) st_with(d, label = "purA"), register = "purA", expect = "scan"),
    leak_accession_in_free_text = function() st_leak(function(d) st_with(d, label = "see WP_000123.1"), expect = "scan"),
    leak_molecule_name = function() st_leak(function(d) st_with(d, label = "Cholesterol"), register = "cholesterol", expect = "scan"),
    leak_sample_id = function() st_leak(function(d) st_with(d, label = "S-50590"), expect = "scan"),
    leak_group_row_of_fewer_than_3_features = function() st_leak(function(d) st_with(d, group_id = "a", measure_id = "g_up_ours", n = 2), expect = "min_features"),
    leak_unlisted_column = function() st_leak(function(d) st_with(d, extra = "x"), expect = "columns"),
    leak_hash_on_a_data_row = function() st_leak(function(d) st_with(d, hash_value = strrep("a", 64)), expect = "hash_on_other_measure"),
    handler_replaces_accession_in_error = function() {
        old <- ph_env$log; log <- tempfile("st-log-"); ph_set_log(log); on.exit({ ph_set_log(old); unlink(log) })
        out <- utils::capture.output({ r <- ph_run(function() stop("bad WP_000123.1 and purA")); if (!r$ok) ph_print_failure(r$code) })
        text <- paste(readLines(log, warn = FALSE), collapse = "\n")
        identical(out, "CODE E99") && identical(r$code, "E99") && grepl("WP_000123", text, fixed = TRUE) && !grepl("WP_000123|purA", out)
    },
    handler_fixed_code_of_a_parity_error = function() {
        r <- ph_run(function() ph_stop("E03")); identical(r$code, "E03") && !r$ok &&
            identical(conditionMessage(ph_error("E03")), "E03") && identical(ph_error("nonsense")$code, "E99")
    },
    handler_silences_warnings_and_messages = function() {
        old <- ph_env$log; log <- tempfile("st-log-"); ph_set_log(log); on.exit({ ph_set_log(old); unlink(log) })
        msg <- character(); r <- NULL
        out <- utils::capture.output(msg <- utils::capture.output(r <- ph_run(function() { warning("gene purA"); message("WP_000123.1"); 1 }), type = "message"))
        r$ok && identical(r$value, 1) && !length(out) && !length(msg) && grepl("purA", paste(readLines(log, warn = FALSE), collapse = " "), fixed = TRUE)
    },
    writer_refuses_while_a_fixture_failed = function() {
        keep <- pg_env$selftest_passed; on.exit(pg_env$selftest_passed <- keep)
        path <- tempfile("st-out-"); pg_env$selftest_passed <- FALSE
        r <- ph_run(function() pg_write(st_good(), path))
        !r$ok && identical(r$code, "E01") && !file.exists(path)
    },
    writer_roundtrip_and_refusal = function() {
        keep <- pg_env$selftest_passed; on.exit(pg_env$selftest_passed <- keep)
        pg_env$selftest_passed <- TRUE
        p1 <- tempfile("st-out-"); p2 <- tempfile("st-out-"); on.exit(unlink(c(p1, p2)), add = TRUE)
        r1 <- ph_run(function() pg_write(st_good(), p1))
        r2 <- ph_run(function() pg_write(st_with(st_good(), label = "S-50590"), p2))
        r1$ok && file.exists(p1) && grepl("^[0-9a-f]{64}$", r1$value) && length(pg_reread(p1, pg_format(st_good()))) == 0L &&
            !r2$ok && identical(r2$code, "E02") && !file.exists(p2)
    },
    reread_detects_a_changed_file = function() {
        keep <- pg_env$selftest_passed; on.exit(pg_env$selftest_passed <- keep)
        pg_env$selftest_passed <- TRUE
        p <- tempfile("st-out-"); on.exit(unlink(p), add = TRUE)
        ph_run(function() pg_write(st_good(), p))
        writeLines(sub("0.9", "0.8", readLines(p), fixed = TRUE), p)
        "reread_differs" %in% pg_reread(p, pg_format(st_good()))
    },
    name_key_folds_case_and_whitespace_only = function() {
        identical(pm_name_key(c("Palmitic  Acid", "N,N-Dimethylglycine", " Taurine ")), c("palmiticacid", "n,n-dimethylglycine", "taurine"))
    },
    contrast_label_accepts_both_forms = function() {
        pr_contrast_ok("Sera_vs_RPMI=groupSera-groupRPMI") && pr_contrast_ok(rep("groupSera-groupRPMI", 3)) && !pr_contrast_ok("groupRPMI-groupSera") &&
            !pr_contrast_ok(c("groupSera-groupRPMI", "Sera_vs_RPMI=groupSera-groupRPMI")) && !pr_contrast_ok(NA_character_)
    },
    scale_outcome_drops_only_the_fold_change_measures = function() {
        pg_reset_universe(); on.exit(pg_reset_universe())
        M <- st_synthetic_M(); pg_register(M$id)
        acc <- pp_new()
        mt <- list(io = seq_len(nrow(M)), it = seq_len(nrow(M)), how = rep("exact", nrow(M)), excluded_ours = 0L, excluded_theirs = 0L)
        pp_source_rows(acc, "rna", "sd7", M, list(list(id = "R-i", fc = FALSE), list(id = "R-ii", fc = TRUE)), 200L, NA, 210L, 220L, mt, "D-RNA", "L-RNA", scale = TRUE)
        tab <- pp_table(acc)
        length(pg_check(tab)) == 0L && !any(tab$measure_id %in% c("shift_median", "shift_mad_abs", "slope")) && !any(tab$row_id == "R-ii") &&
            any(tab$row_id == "R-i") && any(tab$measure_id == "spearman_rho") && any(tab$measure_id == "sign_all_share") &&
            any(tab$measure_id == "cat_value") && any(tab$measure_id == "fc_dropped" & tab$label %in% "scale")
    },
    recovery_rows_are_suppressed_together = function() {
        pg_reset_universe(); on.exit(pg_reset_universe())
        M <- st_synthetic_M(); M$at <- rep(1, nrow(M)); pg_register(M$id)
        acc <- pp_new()
        pp_call_rows(acc, "rna", "sd7", M, list(id = "R-i", fc = FALSE))
        n_suppressed <- acc$suppressed
        tab <- pp_table(acc)
        n_suppressed >= 2L && !any(tab$measure_id %in% c("recovery_theirs_by_ours", "recovery_ours_by_theirs")) && any(tab$measure_id == "chance_theirs_by_ours")
    },
    rows_of_a_planted_comparison_pass_the_guard = function() {
        pg_reset_universe(); on.exit(pg_reset_universe())
        M <- st_synthetic_M(); pg_register(M$id)
        acc <- pp_new()
        mt <- list(io = seq_len(nrow(M)), it = seq_len(nrow(M)), how = rep("exact", nrow(M)), excluded_ours = 0L, excluded_theirs = 0L)
        pp_source_rows(acc, "rna", "sd7", M, list(list(id = "R-i", fc = FALSE), list(id = "R-ii", fc = TRUE)), 200L, NA, 210L, 220L, mt, "D-RNA", "L-RNA")
        pp_group_rows(acc, "proteins", "workbook", "W-ii", "a", "up", list(in_group = 5, lfc = c(1, 2, 3, -1), sig = c(TRUE, TRUE, FALSE, FALSE)),
            list(in_group = 5, lfc = c(1, 2, 3, 1), sig = c(TRUE, FALSE, FALSE, TRUE)))
        pp_group_rows(acc, "proteins", "workbook", "W-ii", "b", "down", list(in_group = 2, lfc = c(1, 2), sig = c(FALSE, FALSE)),
            list(in_group = 4, lfc = c(-1, -2, -3), sig = c(TRUE, TRUE, FALSE)))
        tab <- pp_table(acc)
        length(pg_check(tab)) == 0L && nrow(tab) > 40L && any(tab$measure_id == "recovery_theirs_by_ours") &&
            sum(tab$measure_id == "g_verdict_ours" & tab$label == "not_testable") == 1L && !any(tab$measure_id == "g_up_ours" & tab$group_id %in% "b")
    })

#' Run every fixture; print one line each and the verdict; set the guard's flag. Returns TRUE when all pass.
st_run <- function(verbose = TRUE) {
    pg_env$selftest_passed <- FALSE
    results <- vapply(names(st_fixtures), function(nm) {
        ok <- tryCatch(isTRUE(st_fixtures[[nm]]()), error = function(e) { ph_log_line("error", e); FALSE })
        if (verbose) cat("fixture ", nm, ": ", if (ok) "pass" else "fail", "\n", sep = "")
        ok
    }, logical(1))
    pg_reset_universe()
    all_ok <- all(results)
    cat("SELFTEST ", if (all_ok) "pass" else "fail", "\n", sep = "")
    pg_env$selftest_passed <- all_ok
    all_ok
}
