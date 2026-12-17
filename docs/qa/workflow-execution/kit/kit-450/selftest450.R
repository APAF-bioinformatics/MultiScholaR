# KIT-450: the self-test. Synthetic data only (no benchmark file is read). Part 1: the measure functions against hand-computed values, the
# class_label kind and the writer cases, the arm builder. Part 2 (cfg$fixture): jobs B and C end to end on KIT-447's synthetic world
# (k447_fixture, planted ICU effects), every table written through the schema and checked by the guard.

K450_B_TABLES <- c("b_calls", "b_offset", "b_offset_decile", "b_spearman", "b_direction", "b_overlap", "b_class_share")
K450_C_TABLES <- c("c_control", "c_delta", "c_shift", "instrument_c_settings")

k450_selftest <- function(cfg) {
    expect <- function(label, cond, value = "") k447_check(label, tryCatch(isTRUE(cond), error = function(e) FALSE), value)
    refuses <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")
    dir.create(cfg$tmp, recursive = TRUE, showWarnings = FALSE)
    sc <- cfg$schema

    k447_stage("selftest:measures", function() {
        m <- k450_median_ci(1:9)
        expect("median and its order-statistic interval on 1 to 9", identical(unname(m[c("median", "lo", "hi", "iqr")]), c(5, 2, 8, 4)), paste(m, collapse = ","))
        id <- sprintf("f%03d", 1:100)
        d <- k450_deciles(1:100, 100:1, id)
        expect("deciles by the rank of the axis: lowest axis first", d$n[[1L]] == 10L && d$median[[1L]] == 95.5 && d$median[[10L]] == 5.5 && nrow(d) == 10L)
        d <- k450_deciles(1:30, 30:1, id[1:30])
        expect("a decile cell of 3 features is suppressed", all(is.na(d$n)) && all(is.na(d$median)))
        r <- k450_direction(c(1, 1, -1, 0, 0, 1), c(1, 0, -1, 1, 0, -1))
        expect("direction split by hand: higher 3 / 2 / 1, lower 1 / 2 / 1", identical(r$ours_called, c(3L, 1L)) && identical(r$theirs_called, c(2L, 2L)) && identical(r$both, c(1L, 1L)) &&
            isTRUE(all.equal(r$found_by_ours, c(0.5, 0.5))) && isTRUE(all.equal(r$precision, c(1 / 3, 1))), paste(r$both, collapse = ","))
        expect("Wilson limits of 1 of 2", isTRUE(all.equal(c(r$found_lo[[1L]], r$found_hi[[1L]]), k447_wilson(1, 2))))
        r <- k450_direction(c(1, 1, -1, 0, 0, 1), c(1, 0, -1, 1, 0, -1), suppress = TRUE)
        expect("class rows: counts of 1 to 4 are written NA, and what depends on them", all(is.na(r$ours_called) & is.na(r$both) & is.na(r$found_by_ours) & is.na(r$precision)))
        big <- c(rep(1, 10), rep(0, 5)); r <- k450_direction(big, big, suppress = TRUE)
        expect("class rows: a count of 10 is kept", r$ours_called[[1L]] == 10L && r$both[[1L]] == 10L && r$found_by_ours[[1L]] == 1)
        a <- data.frame(feature_id = paste0("f", 1:50), assay = "a", contrast = "c", log2fc = seq(-1, 1, length.out = 50), p = seq(0.001, 0.9, length.out = 50), s_own = 0.5,
            called_own = rep(c(TRUE, FALSE), 25), stringsAsFactors = FALSE)
        expect("control: an identical table passes", isTRUE(k450_control(a, a)$pass))
        b <- a; b$log2fc[3] <- b$log2fc[3] + 1e-3
        expect("control: a difference of 1e-3 in one fold change fails", !isTRUE(k450_control(a, b)$pass))
        b <- a[-1, ]
        expect("control: a different feature set fails and says so", { x <- k450_control(a, b); !x$same_features && !x$pass })
        b <- a; b$called_own[2] <- !b$called_own[2]
        expect("control: a different app call fails", !isTRUE(k450_control(a, b)$pass))
        set.seed(3L); e <- stats::rnorm(41L)
        expect("offset of equal vectors is 0 with an interval containing 0", { ci <- k450_median_ci(e - e); ci[["median"]] == 0 && ci[["lo"]] <= 0 && ci[["hi"]] >= 0 })
    })

    k447_stage("selftest:class_label", function() {
        out <- file.path(cfg$tmp, "classes"); unlink(out, recursive = TRUE)
        k447_add_universe(c("LEAKGENE1", "p001", "P12345", "Some lipid 30:1"))
        k450_set_classes(c("PC", "TG", "Plasmenyl-PC"), c("PC 30:1", "TG 50:2", "Plasmenyl-PC 36:1", "ClassLike"))
        row <- data.frame(omic = "lipid", arm = "counted", class = "class_PC", side = "pkg", members = 20L, share_higher = 0.5, stringsAsFactors = FALSE)
        expect("accepted: a class label of the input", !refuses(k447_write(row, "b_class_share", out, sc)))
        expect("accepted: the pooled label", !refuses(k447_write(transform(row, class = "class_other_small"), "b_class_share", out, sc)))
        expect("accepted: a sanitised label (plasmenyl-PC)", !refuses(k447_write(transform(row, class = "class_Plasmenyl_PC"), "b_class_share", out, sc)))
        expect("refused: a label that is not in the input's set", refuses(k447_write(transform(row, class = "class_Other"), "b_class_share", out, sc)))
        expect("refused: a bare gene symbol or species as a label", refuses(k447_write(transform(row, class = "LEAKGENE1"), "b_class_share", out, sc)))
        expect("refused: a label that equals a feature identifier", { k450_set_classes(c("PC", "ClassLike"), c("ClassLike", "x")); refuses(k447_write(transform(row, class = "class_ClassLike"), "b_class_share", out, sc)) })
        k450_set_classes(c("PC", "TG", "Plasmenyl-PC"), c("PC 30:1"))
        expect("refused: a label of more than 24 characters after the prefix", refuses(k447_write(transform(row, class = "class_aaaaaaaaaaaaaaaaaaaaaaaaa"), "b_class_share", out, sc)))
        expect("the guard accepts what the writer wrote", !length(k447_guard(out, sc)))
        writeLines(c("omic\tarm\tclass\tside\tmembers\tshare_higher", "lipid\tcounted\tclass_PC_30_1\tpkg\t20\t0.5"), file.path(out, "b_class_share.tsv"))
        expect("the guard refuses a label written behind the writer that is not in the set", length(k447_guard(out, sc)) >= 1L)
        unlink(out, recursive = TRUE)
        st <- data.frame(unit = "c-none-proteomics", omic = "protein", arm = "nonorm", field = "kernel_method", value = "none", stringsAsFactors = FALSE)
        expect("accepted: a settings row", !refuses(k447_write(st, "instrument_c_settings", out, sc)))
        expect("refused: an identifier of the run in a settings value", refuses(k447_write(transform(st, value = "leakgene1"), "instrument_c_settings", out, sc)))
        expect("refused: an accession in a settings value", refuses(k447_write(transform(st, value = "x Q9ABC1 y"), "instrument_c_settings", out, sc)))
        expect("refused: a patient key in a settings value", refuses(k447_write(transform(st, value = "sample p017"), "instrument_c_settings", out, sc)))
        expect("the settings table passes the guard", !length(k447_guard(out, sc)))
        expect("the settings table withholds a refused value instead of stopping", { x <- k450_settings_table(tempdir(), NULL, NULL); is.data.frame(x) })
        unlink(out, recursive = TRUE)
    })

    k447_stage("selftest:arm", function() {
        if (!is.null(cfg$patched) && file.exists(cfg$patched)) {
            txt <- paste(readLines(cfg$patched, warn = FALSE), collapse = "\n")
            expect("the patched driver builds the override id from the route's prefix", grepl('prefix <- if (identical(ome, "proteomics")) "normalization-" else "norm-"', txt, fixed = TRUE) &&
                grepl('paste0(prefix, "norm_method")', txt, fixed = TRUE) && grepl('stats::setNames(list("none")', txt, fixed = TRUE))
        }
        if (requireNamespace("msrval", quietly = TRUE)) {
            f <- get("valNormPrefix", envir = asNamespace("msrval"))
            expect("msrval's normalisation prefix per route: proteins normalization-, lipids and metabolites norm-", identical(c(f("prot_lfq"), f("lipid_canonical"), f("metab_gc")), c("normalization-", "norm-", "norm-")))
            arm <- list(id = "nonorm", options = list(), overrides = stats::setNames(list("none"), paste0(f("prot_lfq"), "norm_method")))
            expect("the plain arm has no builder, so valRunWorkflow reads its options and overrides", is.null(arm$builder) && identical(names(arm$overrides), "normalization-norm_method"))
            expect("a plain arm reads as the shipped arm for the RUV state", identical(msrval::valCellRuv("prot_lfq", arm), msrval::valCellRuv("prot_lfq", msrval::valArmShipped())))
        } else k447_note("msrval is not installed here: the prefix and the plain arm are checked in the job that has it", "skipped", "INFO")
    })

    k447_stage("selftest:armM", function() {
        set.seed(11L)
        u <- stats::rnorm(40L, 20, 3); tt <- c(0.5, -0.3, 0.1, 0, 0.8, -0.6, 0.2, -0.7)
        N <- outer(u, tt, "+"); dimnames(N) <- list(sprintf("f%02d", 1:40), paste0("r", 1:8))
        s <- k450_centre(N)
        expect("centring: a planted per-sample shift is recovered (complete matrix)", isTRUE(all.equal(unname(s), tt - mean(tt), tolerance = 1e-12)), paste(round(s, 3), collapse = ","))
        Dc <- sweep(N, 2L, s, "-")
        expect("centring: after it every feature is constant across the samples", max(apply(Dc, 1L, function(x) diff(range(x)))) < 1e-12)
        N2 <- N; N2[sample(length(N2), 60L)] <- NA; N2[3L, ] <- NA; s2 <- k450_centre(N2)
        expect("centring: missing cells stay missing, and a row with no value is skipped", identical(is.na(sweep(N2, 2L, s2, "-")), is.na(N2)) && all(is.finite(s2)))
        N3 <- N; N3[, 4L] <- NA
        expect("centring: a sample with no observed value stops", refuses(k450_centre(N3)))
        # the refit
        M <- matrix(stats::rnorm(30L * 8L, 22, 2), 30L, 8L, dimnames = list(sprintf("f%02d", 1:30), paste0("r", 1:8)))
        dm <- data.frame(Run = colnames(M), group = rep(c("ICU", "nonICU"), each = 4L), stringsAsFactors = FALSE)
        rf <- k450_refit_da(M, dm)
        expect("refit: the fold change is the difference of the group means", isTRUE(all.equal(rf$log2fc, unname(rowMeans(M[, 1:4]) - rowMeans(M[, 5:8])), tolerance = 1e-10)))
        M2 <- M; M2[1L, ] <- NA; M2[2L, 1:3] <- NA
        expect("refit: a feature with no value is dropped, one with some values is kept", { r2 <- k450_refit_da(M2, dm, TRUE); nrow(r2) == 29L && !"f01" %in% r2$feature_id && "f02" %in% r2$feature_id })
        # the control rule
        ut <- cbind(rf, assay = "a", contrast = "c", stringsAsFactors = FALSE)
        expect("control: an identical refit passes", isTRUE(k450_refit_control(ut, rf)$pass))
        rf2 <- rf; rf2$p[5L] <- rf2$p[5L] * 0.5
        expect("control: a halved p-value fails", !isTRUE(k450_refit_control(ut, rf2)$pass))
        expect("control: a different feature set fails and says so", { x <- k450_refit_control(ut, rf[-1L, ]); !x$same_features && !x$pass })
        expect("control: a call count that differs fails", { rf3 <- rf; rf3$log2fc <- rf3$log2fc + 1e-3; !isTRUE(k450_refit_control(ut, rf3)$pass) })
        # D equals N
        expect("D equals N: identical, a subset of features", isTRUE(k450_d_equals_n(N[1:20, ], N)[["ok"]]))
        expect("D equals N: a changed cell, a different missing pattern", !isTRUE(k450_d_equals_n(replace(N, 5L, N[5L] + 1), N)[["ok"]]) && !isTRUE(k450_d_equals_n(replace(N, 5L, NA), N)[["ok"]]))
        # the per-sample summary
        miss <- c(0.1, 0.2, 0.1, 0.3, 0.2, 0.1, 0.4, 0.2)
        ss <- k450_sample_summary("protein", s, miss, rep(c("ICU", "nonICU"), each = 4L), 40L)
        expect("summary: three rows, delta_s is the difference of the group means", identical(ss$group, c("all", "ICU", "nonICU")) && isTRUE(all.equal(ss$delta_s[[1L]], mean(s[1:4]) - mean(s[5:8]))) &&
            isTRUE(all.equal(ss$mean_missing_share[2:3], c(mean(miss[1:4]), mean(miss[5:8])))))
        # the writer cases for the new tables and the dropped app_call rows
        out <- file.path(cfg$tmp, "armm"); unlink(out, recursive = TRUE)
        sh <- data.frame(omic = "protein", profile = c("counted_minus_none", "counted_minus_median", "median_minus_none"), decile = 1L, n = 20L, median_shift = c(-0.2, -0.1, 0.1), stringsAsFactors = FALSE)
        expect("writer: m_shift", !refuses(k447_write(sh, "m_shift", out, sc)))
        expect("writer: m_shift refuses a profile that is not in the set", refuses(k447_write(transform(sh, profile = "other"), "m_shift", out, sc)))
        expect("writer: m_sample_summary (with NA cells)", !refuses(k447_write(ss, "m_sample_summary", out, sc)))
        bc <- data.frame(omic = "protein", arm = rep(c("median", "median", "none"), 1), source = "pkg", call_rule = c("bh", "app_call", "app_call"), tested = 10L, called = 1L, higher = 1L, lower = 0L, median_log2fc = 0, stringsAsFactors = FALSE)
        expect("writer: b_calls accepts the arm median", !refuses(k447_write(bc, "b_calls", out, sc)))
        kept <- k450_drop_median_app_call(list(b_calls = bc, b_overlap = NULL))$b_calls
        expect("the app_call rows of arm median are dropped, those of arm none stay", nrow(kept) == 2L && !any(kept$arm == "median" & kept$call_rule == "app_call"))
        expect("writer: instrument_m_settings and instrument_m", !refuses(k447_write(data.frame(unit = "c-none-proteomics", omic = "protein", arm = "nonorm", field = "x", value = "y", stringsAsFactors = FALSE), "instrument_m_settings", out, sc)) &&
            !refuses(k447_write(data.frame(check = "a", value = "b", status = "PASS", detail = "", stringsAsFactors = FALSE), "instrument_m", out, sc)))
        expect("the guard accepts what the writer wrote", !length(k447_guard(out, sc)), paste(k447_guard(out, sc), collapse = ";"))
        unlink(out, recursive = TRUE)
        if (!is.null(cfg$patched) && file.exists(cfg$patched)) {
            txt <- paste(readLines(cfg$patched, warn = FALSE), collapse = "\n")
            expect("the patched driver writes the matrices by the object's id column and one assay", grepl("k450_matrix_id <- function", txt, fixed = TRUE) && grepl("more than one assay", txt, fixed = TRUE) && grepl('paste0("matD-", tag', txt, fixed = TRUE))
        }
    })

    if (isTRUE(cfg$engines)) k447_stage("selftest:engines", function() {
        have <- requireNamespace("MultiScholaR", quietly = TRUE)
        expect("the package is installed for the engine comparison", have)
        if (!have) return(invisible(NULL))
        set.seed(5L)
        M <- matrix(stats::rnorm(60L * 12L, 22, 2), 60L, 12L, dimnames = list(sprintf("f%02d", 1:60), paste0("r", 1:12)))
        M[1:30, 1:6] <- M[1:30, 1:6] + 0.4
        M[sample(length(M), 80L)] <- NA; M[1L, ] <- NA
        dm <- data.frame(Run = colnames(M), group = rep(c("ICU", "nonICU"), each = 6L), replicates = colnames(M), stringsAsFactors = FALSE); rownames(dm) <- dm$Run
        ct <- "groupICU - groupnonICU"
        same <- function(res, mine, label) {
            fe <- res$fit.eb; r <- rownames(fe$coefficients); i <- match(mine$feature_id, r)
            expect(paste0(label, ": the same features"), !anyNA(i) && setequal(r, mine$feature_id), paste(length(r), nrow(mine)))
            d1 <- max(abs(fe$coefficients[i, 1L] - mine$log2fc)); d2 <- max(abs(fe$p.value[i, 1L] - mine$p))
            expect(paste0(label, ": log2fc and p equal the package engine to 1e-9"), d1 <= 1e-9 && d2 <= 1e-9, sprintf("%.2g %.2g", d1, d2))
        }
        pe <- MultiScholaR::runTestsContrasts(M, ct, dm, "~ 0 + group", eBayes_trend = TRUE, eBayes_robust = TRUE, treat_lfc_cutoff = 0, group_id = "group", technical_replicate_id = "replicates")
        same(pe, k450_refit_da(M, dm, TRUE), "proteins (runTestsContrasts, treat lfc 0)")
        le <- MultiScholaR::runTestsContrastsLipidDA(M, ct, dm, "~ 0 + group", sample_id_col = "Run", treat_lfc_cutoff = NA, eBayes_trend = TRUE, eBayes_robust = TRUE, group_id = NULL, technical_replicate_id = NULL)
        same(le, k450_refit_da(M, dm, FALSE), "lipids (runTestsContrastsLipidDA)")
    })

    if (isTRUE(cfg$fixture)) k447_stage("selftest:pipeline", function() {
        fx <- k447_fixture(file.path(cfg$tmp, "world"))
        before <- length(k447_env$instrument); failed <- length(k447_env$failed)
        ref <- file.path(cfg$tmp, "ref"); dir.create(ref, showWarnings = FALSE)
        for (f in c("ref-q1-counts.tsv", "ref-q4-overlap.tsv")) file.copy(file.path(cfg$here, f), ref, overwrite = TRUE)
        b <- k450_run_b(list(work = fx$work, da_dir = fx$da_dir, ref_dir = ref, skip_pins = TRUE))
        expect("job B on the synthetic study: every stage ran", length(k447_env$failed) == failed, paste(k447_env$failed, collapse = ";"))
        expect("job B: the tables of the schema", all(K450_B_TABLES %in% names(b)), paste(setdiff(K450_B_TABLES, names(b)), collapse = ";"))
        out <- file.path(cfg$tmp, "b-out"); unlink(out, recursive = TRUE)
        for (n in intersect(K450_B_TABLES, names(b))) k447_write(b[[n]], n, out, sc)
        expect("job B: every table passes the writer and the guard", !length(k447_guard(out, sc)) && length(list.files(out)) == length(K450_B_TABLES))
        # a planted world: the proteins called higher by the stand-in package exist and the first 30 proteins carry the planted effect
        calls <- b$b_calls[b$b_calls$source == "pkg" & b$b_calls$call_rule == "bh", ]
        expect("job B: the package rows count all four omics", setequal(calls$omic, c("protein", "rna", "lipid", "metabolite")))
        dr <- b$b_direction[b$b_direction$omic == "lipid" & b$b_direction$stratum == "class", ]
        expect("job B: the lipid classes of the synthetic study are reported", nrow(dr) > 0L && all(grepl("^class_", dr$class)), paste(unique(dr$class), collapse = ";"))
        expect("job B: the class share table holds PC, TG and plasmenyl-PC", setequal(b$b_class_share$class, c("class_PC", "class_TG", "class_Plasmenyl_PC")), paste(unique(b$b_class_share$class), collapse = ";"))
        # job C: the none tables shift every fold change by -0.2 (a stand-in for the normalisation); the controls are the counted tables
        priv <- file.path(cfg$tmp, "priv"); unlink(priv, recursive = TRUE); dir.create(priv)
        for (o in names(K450_UNITS)) {
            d <- k450_fread(k450_counted_path(fx$da_dir, o)); u <- K450_UNITS[[o]]
            utils::write.table(d, file.path(priv, paste0("da-c-ship-", u, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
            d$log2fc <- d$log2fc - 0.2
            utils::write.table(d, file.path(priv, paste0("da-c-none-", u, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
            for (arm in c("nonorm", "shipped")) {
                tag <- paste0("c-", if (arm == "nonorm") "none" else "ship", "-", u)
                x <- data.frame(unit = tag, omic = u, arm = arm, field = c("kernel_method", "matrix_check", "samples_entering_da", "formula"),
                    value = c(if (arm == "nonorm") "none" else "cyclicloess", paste("features 5, samples 100; equal to either at 1e-9:", if (arm == "nonorm") "TRUE" else "FALSE"), "100; set hash abc", "y ~ icu"), stringsAsFactors = FALSE)
                utils::write.table(x, file.path(priv, paste0("settings-", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
            }
        }
        k447_env$instrument <- utils::head(k447_env$instrument, before)
        cc <- k450_run_c(list(work = fx$work, da_dir = fx$da_dir, ref_dir = ref, private = priv, skip_pins = TRUE))
        inner <- do.call(rbind, utils::tail(k447_env$instrument, length(k447_env$instrument) - before)); k447_env$instrument <- utils::head(k447_env$instrument, before)
        expect("job C on the synthetic study: every stage ran", length(k447_env$failed) == failed, paste(k447_env$failed, collapse = ";"))
        expect("job C: the tables of the schema", all(c(K450_B_TABLES, K450_C_TABLES) %in% names(cc)), paste(setdiff(c(K450_B_TABLES, K450_C_TABLES), names(cc)), collapse = ";"))
        expect("job C: the three controls pass", all(cc$c_control$pass) && nrow(cc$c_control) == 3L)
        expect("job C: the settings checks pass for the three omics", all(inner$status[grepl("kernel records|matrix after normalisation|control unit", inner$check)] == "PASS"), paste(inner$check[inner$status == "FAIL"], collapse = ";"))
        h <- cc$c_delta[cc$c_delta$omic == "protein" & cc$c_delta$measure == "median_log2fc", ]
        expect("job C: the change table shows the planted shift of -0.2 in the median fold change", nrow(h) == 1L && isTRUE(all.equal(h$difference, -0.2, tolerance = 1e-8)), h$difference)
        sh <- cc$c_shift[cc$c_shift$omic == "lipid", ]
        expect("job C: the decile shift table holds +0.2 where it has cells", all(abs(sh$median_shift[!is.na(sh$median_shift)] - 0.2) < 1e-8) && any(!is.na(sh$median_shift)))
        out <- file.path(cfg$tmp, "c-out"); unlink(out, recursive = TRUE)
        for (n in intersect(c(K450_B_TABLES, K450_C_TABLES), names(cc))) k447_write(cc[[n]], n, out, sc)
        expect("job C: every table passes the writer and the guard", !length(k447_guard(out, sc)), paste(k447_guard(out, sc), collapse = ";"))
        unlink(out, recursive = TRUE)
        # a failed control is reported, not hidden
        d <- k450_fread(file.path(priv, "da-c-ship-proteomics.tsv")); d$p[3] <- d$p[3] * 0.5
        utils::write.table(d, file.path(priv, "da-c-ship-proteomics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        cc2 <- k450_run_c(list(work = fx$work, da_dir = fx$da_dir, ref_dir = ref, private = priv, skip_pins = TRUE))
        expect("job C: a planted difference in a control is found", !cc2$c_control$pass[cc2$c_control$omic == "protein"] && all(cc2$c_control$pass[cc2$c_control$omic != "protein"]))
        k447_env$instrument <- utils::head(k447_env$instrument, before); k447_env$failed <- utils::head(k447_env$failed, failed)
    })
    list()
}
