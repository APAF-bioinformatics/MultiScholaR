# KIT-447 job B: the factor route of question 2 and the specificity of question 3. Post hoc, descriptive.
# k447_run_factor(cfg) reads the runner-only file the patched harness wrote (run-job.patch: the full-n model, every factor's ranking and
# the values the package's correlated tests read) and returns aggregate tables only.
# cfg: rds, harness (lib.R's folder), identity_new and identity_stored (the identity record of this model and of the freeze run),
# members_fn(ids, sources), ns (the package's namespace).

K447_STORED <- list(r2 = 49.0721, ranked = c(protein = 736L, rna = 12934L),
    factor_values_sha256 = "e5040e05d109ecfbb6d4d14c2f24578b6c4e44d5926cefc0baf23b04f6ff8cf0",
    calibration_sha256 = "84cf4bdd2683fd21b2aa8bfa77c2a1452068152f2e00939d4e43d6195613246d")   # frozen/calibration.tsv at 4b3aeb60f
K447_SOURCES <- list(protein = c("GO:BP", "KEGG", "REAC"), rna = c("KEGG", "REAC"))

#' One of the package's correlated tests on one factor and one family (the package's own function, sizes and BH).
k447_pkg_test <- function(ns, test, table, sets, y, design, counts) {
    sets <- lapply(sets, function(g) intersect(g, rownames(y))); sets <- sets[lengths(sets) > 0L]
    t2g <- data.frame(term = rep(names(sets), lengths(sets)), gene = unlist(sets, use.names = FALSE), stringsAsFactors = FALSE)
    t2n <- data.frame(term = names(sets), name = names(sets), stringsAsFactors = FALSE)
    r <- ns$integrationEnrichmentPathwayTest(table[, c("identifier", "value")], t2g, t2n, K447$seed,
        ns$integrationGseaSettings(min_size = K447$min_set, max_size = K447$max_set), test = test, values = list(y = y, design = design, counts = counts))
    t <- r$terms
    if (!nrow(t)) return(NULL)
    data.frame(set = as.character(t$ID), method = paste0("pkg_", test), members = as.integer(t$setSize), statistic = as.numeric(t$effect),
        direction = tolower(as.character(t$Direction)), p = as.numeric(t$pvalue), p_adj = as.numeric(t$p.adjust), family = nrow(t), stringsAsFactors = FALSE)
}

k447_run_factor <- function(cfg) {
    S <- new.env()
    targets <- k347_read_tsv(file.path(cfg$harness, "targets.tsv"))
    pairs <- k347_read_tsv(file.path(cfg$harness, "frozen", "pairs.tsv"))
    # the benchmark's own count of each set's members among the factor's ranked identifiers (its calibration unit); `pairs.tsv` was
    # counted on the DA tables' identifiers and decides only which pairs are scored
    calib <- k347_read_tsv(file.path(cfg$harness, "frozen", "calibration.tsv"))
    calib_sha <- digest::digest(file.path(cfg$harness, "frozen", "calibration.tsv"), algo = "sha256", file = TRUE)
    k447_check("frozen calibration table: the file committed with the benchmark", identical(calib_sha, K447_STORED$calibration_sha256), calib_sha)
    frozen_count <- function(view, set_id) { n <- calib$members_measured[calib$view == view & calib$set_id == set_id]; if (length(n)) as.integer(n[[1L]]) else NA_integer_ }
    posthoc <- k347_read_tsv(file.path(cfg$harness, "frozen", "targets-posthoc.tsv"))
    gene_sets <- targets[targets$view != "metabolite", , drop = FALSE]
    nd <- posthoc$set[posthoc$expected == "nondirectional"]
    scored_pairs <- function(view) pairs[pairs$view == view & pairs$engine == "integration_string" & as.logical(pairs$scored), , drop = FALSE]
    tables <- list()
    add <- function(name, x) { if (!is.null(x) && nrow(x)) tables[[name]] <<- rbind(tables[[name]], x); invisible(NULL) }
    # `cfg$only`: a rerun of one stage that failed on its mechanics; the model is loaded and checked, the other stages keep the results they have
    stage <- function(name, fn) if (is.null(cfg$only) || identical(name, cfg$only)) k447_stage(name, fn)

    k447_stage("load", function() {
        R <- readRDS(cfg$rds); S$R <- R
        fv <- R$factor_values
        k447_add_universe(c(R$samples$patient, fv$biological_sample, unlist(R$model_ids), unlist(lapply(R$design, as.character)),
            unlist(lapply(R$views, function(v) c(rownames(v$y), colnames(v$y), v$samples, unlist(lapply(v$factors, function(f) c(f$table$identifier, f$table$feature_id))))))))
        S$factors <- R$factors; S$scored <- match(R$scored_factor, R$factors)
        S$use <- seq_len(min(5L, length(R$factors)))
        if (is.na(S$scored)) stop("the scored factor is not among the model's factors")
        k447_note("model: factors", length(R$factors)); k447_note("model: position of the scored factor", S$scored)
        ori <- R$orientation$orientation[match(R$factors, R$orientation$factor)]; S$orientation <- ori
        k447_check("orientation of the scored factor: the table's value is the one the benchmark scored with", isTRUE(ori[[S$scored]] == R$scored_orientation), ori[[S$scored]])
        new <- k347_read_tsv(cfg$identity_new); old <- k347_read_tsv(cfg$identity_stored)
        same <- k347_identity_compare(new, old)
        hash <- new$value[new$field == "factor_values_sha256"]
        k447_check("identity of the retrained model against the freeze run (frozen rule)", same %in% c("equal", "within_tolerance"), same,
            if (identical(as.character(hash), K447_STORED$factor_values_sha256)) "factor values: the stored hash" else "factor values: a different hash")
        if (!same %in% c("equal", "within_tolerance")) { S$halt <- TRUE; stop("the retrained model is not the freeze run's model: nothing is analysed") }
        a <- R$association; r2 <- as.numeric(a$r2_percent[match(R$scored_factor, a$factor)])
        detail <- sprintf("adjusted p %.4g", as.numeric(a$p_adjusted[match(R$scored_factor, a$factor)]))
        if (identical(same, "equal")) k447_check("scored factor: R squared with ICU within 0.01 of the stored 49.0721", isTRUE(abs(r2 - K447_STORED$r2) <= 0.01), sprintf("%.4f", r2), detail)
        else k447_note("scored factor: R squared with ICU (the model is within tolerance, not equal; the stored value is 49.0721)", sprintf("%.4f", r2), "INFO", detail)
        v <- R$variance
        if (is.data.frame(v) && nrow(v)) {
            names_of <- unlist(R$view_names)
            add("q3_variance", data.frame(factor = match(as.character(v$factor), R$factors), view = ifelse(v$view %in% names_of, names(names_of)[match(v$view, names_of)], "other"),
                view_position = match(as.character(v$view), unique(as.character(v$view))), r2_percent = as.numeric(v$r2_percent), stringsAsFactors = FALSE))
        }
        for (v in names(R$views)) {
            V <- R$views[[v]]; t1 <- V$factors[[R$scored_factor]]$table; ref <- R$reference[[v]]
            k447_check(paste0("ranked identifiers of the scored factor (", v, "): the stored count"), nrow(t1) == K447_STORED$ranked[[v]], nrow(t1), paste("stored", K447_STORED$ranked[[v]]))
            k447_check(paste0("the ranking of this route equals with_ranking()'s (", v, ")"),
                identical(as.character(t1$identifier), as.character(ref$identifier)) && isTRUE(all.equal(as.numeric(t1$value), as.numeric(ref$value))), nrow(ref))
            k447_check(paste0("one value matrix for every factor (", v, ")"), all(vapply(V$factors, function(f) isTRUE(f$same_y), logical(1))),
                sprintf("%d identifiers x %d samples", nrow(V$y), ncol(V$y)))
            k447_note(paste0("correlation method (", v, ")"), paste(unique(vapply(V$factors, function(f) as.character(f$correlation_method), character(1))), collapse = ";"))
        }
        cpu <- tryCatch(sub("^[^:]*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[[1L]]), error = function(e) "unknown")
        k447_note("runner CPU", cpu)
    })
    if (isTRUE(S$halt) || is.null(S$R)) return(tables)

    stage("membership", function() {
        R <- S$R; S$mem <- list()
        for (v in names(R$views)) {
            # the scored factor's list first and in its own order: the query the calibration unit sent
            ids <- unique(c(as.character(R$views[[v]]$factors[[R$scored_factor]]$table$identifier), unlist(lapply(R$views[[v]]$factors, function(f) as.character(f$table$identifier)))))
            S$mem[[v]] <- cfg$members_fn(ids, K447_SOURCES[[v]])
            k447_add_terms(S$mem[[v]]$names)
            k447_check(paste0("g:Profiler release (", v, ")"), identical(S$mem[[v]]$version, K447_GPROFILER), S$mem[[v]]$version, paste("the benchmark saw", K447_GPROFILER))
            t1 <- R$views[[v]]$factors[[R$scored_factor]]$table
            sp <- scored_pairs(v)
            now <- vapply(sp$set, function(k) { h <- k447_find_set(S$mem[[v]], k); if (is.null(h)) 0L else length(intersect(h$genes, t1$identifier)) }, integer(1))
            was <- vapply(sp$set_id, function(k) frozen_count(v, k), integer(1))
            equal <- !anyNA(was) && all(now == was)
            k447_check(paste0("members of the scored sets among the ranked identifiers (", v, "): the frozen counts"),
                equal, paste(now, collapse = ";"), paste("frozen calibration", paste(was, collapse = ";"), "; frozen pairs (DA identifiers)", paste(sp$members_measured, collapse = ";")))
            # declared: with the release the benchmark saw a difference stops the job; with a moved release it is reported side by side
            if (!equal && identical(S$mem[[v]]$version, K447_GPROFILER)) { S$halt <- TRUE; stop("member counts differ from the frozen ones under the same release") }
        }
    })
    if (isTRUE(S$halt) || (is.null(cfg$only) && length(S$mem) < 2L)) return(tables)

    stage("factor_members", function() {
        R <- S$R; f <- R$scored_factor; o <- S$orientation[[S$scored]]
        for (v in names(R$views)) {
            t1 <- R$views[[v]]$factors[[f]]$table; N <- nrow(t1); tenth <- ceiling(0.1 * N)
            icu_value <- o * t1$value; pct <- 100 * (rank(icu_value) - 0.5) / N
            top <- t1$identifier[order(-icu_value, t1$identifier)][seq_len(tenth)]; bottom <- t1$identifier[order(icu_value, t1$identifier)][seq_len(tenth)]
            in_model <- t1$identifier[as.character(t1$feature_id) %in% as.character(R$model_ids[[R$view_names[[v]]]])]
            for (i in seq_len(nrow(gene_sets))) {
                hit <- k447_find_set(S$mem[[v]], gene_sets$term_key[[i]])
                g <- if (is.null(hit)) character() else intersect(hit$genes, t1$identifier)
                several <- length(g) >= 2L   # a set with one measured member gets its count only
                add("q3_factor_members", data.frame(view = v, set = gene_sets$term_key[[i]], role = gene_sets$role[[i]],
                    scored = gene_sets$set[[i]] %in% scored_pairs(v)$set_id, members = length(g), members_frozen = frozen_count(v, gene_sets$set[[i]]),
                    members_in_model = if (several) sum(g %in% in_model) else NA_integer_, in_top_tenth_icu = if (several) sum(g %in% top) else NA_integer_,
                    in_bottom_tenth_icu = if (several) sum(g %in% bottom) else NA_integer_,
                    median_percentile_icu = if (several) stats::median(pct[match(g, t1$identifier)]) else NA_real_, features_ranked = N, stringsAsFactors = FALSE))
            }
        }
    })

    stage("factor_tests", function() {
        R <- S$R; S$returned <- list()
        for (v in names(R$views)) for (fi in S$use) {
            f <- S$factors[[fi]]; V <- R$views[[v]]; P <- V$factors[[f]]; o <- S$orientation[[fi]]
            tab <- P$table[!duplicated(P$table$identifier), , drop = FALSE]
            da <- data.frame(id = as.character(tab$identifier), effect = as.numeric(tab$value), stat = as.numeric(tab$value), stringsAsFactors = FALSE)
            cell <- list()
            for (src in names(S$mem[[v]]$sets)) {
                sets <- S$mem[[v]]$sets[[src]]
                runs <- list(gsea_ranking = function() { fam <- k447_family(sets, da$id); r <- k447_gsea(da, fam); r$method <- "gsea_ranking"; r[, c("set", "method", "members", "statistic", "direction", "p", "p_adj", "family")] },
                    pkg_camera = function() k447_pkg_test(cfg$ns, "camera", tab, sets, V$y, P$design, V$counts),
                    pkg_camera_pr = function() k447_pkg_test(cfg$ns, "camera_pr", tab, sets, V$y, P$design, V$counts))
                for (m in names(runs)) {
                    r <- tryCatch(runs[[m]](), error = function(e) { k447_check(sprintf("test %s, %s, factor %d, %s", m, v, fi, src), FALSE, "failed", k447_safe_line(conditionMessage(e))); NULL })
                    if (is.null(r)) next
                    r$source <- src
                    r$direction_icu <- NA_character_; ok <- !is.na(r$direction)
                    r$direction_icu[ok] <- k347_direction_icu(r$direction[ok], o)
                    add("q3_factor_family", data.frame(view = v, factor = fi, method = m, source = src, family = nrow(r), sets_below_0_05 = sum(r$p_adj < K447$alpha, na.rm = TRUE), stringsAsFactors = FALSE))
                    cell[[length(cell) + 1L]] <- r
                }
            }
            if (!length(cell)) next
            cell <- do.call(rbind, cell); cell$key <- k347_term_key(cell$set)
            if (v == "rna") S$returned[[as.character(fi)]] <- cell$set[cell$method == "pkg_camera" & !is.na(cell$p_adj) & cell$p_adj < K447$alpha]
            for (i in seq_len(nrow(gene_sets))) for (m in c("gsea_ranking", "pkg_camera", "pkg_camera_pr")) {
                r <- cell[!is.na(cell$key) & cell$key == gene_sets$term_key[[i]] & cell$method == m, , drop = FALSE]
                expected <- gene_sets$expected[[i]]; expected_ph <- if (gene_sets$set[[i]] %in% nd) "nondirectional" else expected
                met <- function(e) if (!e %in% c("up", "down", "nondirectional")) NA else if (!nrow(r)) FALSE else any(k347_recovered(r$p_adj, r$direction_icu, e))
                add("q3_factor_tests", data.frame(view = v, factor = fi, scored_factor = fi == S$scored, orientation = o, method = m, set = gene_sets$term_key[[i]],
                    role = gene_sets$role[[i]], expected = expected, expected_posthoc = expected_ph, scored = gene_sets$set[[i]] %in% scored_pairs(v)$set_id,
                    testable = nrow(r) > 0L, members = if (nrow(r)) r$members[[1L]] else NA_integer_, family = if (nrow(r)) r$family[[1L]] else NA_integer_,
                    statistic = if (nrow(r)) r$statistic[[1L]] else NA_real_, direction_icu = if (nrow(r)) r$direction_icu[[1L]] else NA_character_,
                    p = if (nrow(r)) r$p[[1L]] else NA_real_, p_adj = if (nrow(r)) r$p_adj[[1L]] else NA_real_, met = met(expected), met_posthoc = met(expected_ph), stringsAsFactors = FALSE))
            }
        }
        t <- tables$q3_factor_tests
        t <- t[t$scored_factor & t$scored & t$role == "target", , drop = FALSE]
        for (v in unique(t$view)) for (m in unique(t$method)) for (col in c("met", "met_posthoc")) {
            x <- t[t$view == v & t$method == m, , drop = FALSE]; n <- sum(x[[col]] %in% TRUE)
            add("q2_factor_route", data.frame(view = v, scoring = if (col == "met") "pre_registered" else "posthoc_h9", method = m, scored_targets = nrow(x), met = n,
                reading = if (m != "gsea_ranking") "not_the_deciding_method" else if (n >= 2L) "loss_in_string_step" else "ranking_does_not_carry_targets", stringsAsFactors = FALSE))
        }
    })

    stage("max_r2_null", function() {
        R <- S$R; fv <- R$factor_values
        # the model's biological sample, its run in the design, the patient of the sample table (as the benchmark's own permuted-factor null maps them)
        run <- as.character(R$design$run[match(as.character(fv$biological_sample), as.character(R$design$biological_sample))])
        at <- match(run, as.character(R$samples$patient))
        if (anyNA(at)) stop("a sample of the model has no row in the sample table")
        icu <- as.integer(R$samples$icu[at]); sex <- as.character(R$samples$sex[at])
        k447_check("groups of the model equal the sample table's", all((fv$group == "ICU") == (icu == 1L)), nrow(fv))
        used <- S$factors[S$use]   # declared: the largest R squared over factors 1 to 5
        Fm <- as.matrix(fv[, used, drop = FALSE]); ok <- stats::complete.cases(Fm)
        k447_note("samples with a value on every factor", sum(ok), "INFO", sprintf("of %d", nrow(Fm)))
        r <- k447_max_r2_null(Fm[ok, , drop = FALSE], icu[ok], sex[ok])
        a <- R$association[match(used, R$association$factor), , drop = FALSE]
        exceed <- vapply(r$observed, function(x) sum(r$null >= x), integer(1))
        add("q3_max_r2", data.frame(factor = S$use, scored_factor = S$use == S$scored, r2_percent = 100 * unname(r$observed),
            r2_percent_package = as.numeric(a$r2_percent), p_adjusted_package = as.numeric(a$p_adjusted), null_max_at_or_above = unname(exceed), shuffles = length(r$null),
            p_max_r2 = (1 + exceed) / (1 + length(r$null)), stringsAsFactors = FALSE))
        q <- c(0.5, 0.9, 0.95, 0.99, 1)
        add("q3_max_r2_null", data.frame(quantile = q, r2_percent = 100 * unname(stats::quantile(r$null, q, type = 7)), stringsAsFactors = FALSE))
    })

    stage("coexpression", function() {
        R <- S$R; V <- R$views$rna; y <- V$y; fv <- R$factor_values
        group <- as.character(fv$group[match(colnames(y), as.character(fv$biological_sample))])
        if (anyNA(group)) stop("a column of the RNA values has no group")
        out <- list()
        for (src in names(S$mem$rna$sets)) {
            fam <- k447_family(S$mem$rna$sets[[src]], rownames(y), K447$coexpr_min, K447$coexpr_max)
            if (!length(fam)) next
            r <- k447_coexpression(y, fam, group); r$source <- src
            out[[length(out) + 1L]] <- r
        }
        x <- do.call(rbind, out)
        x$vif_within_group <- 1 + (x$members - 1) * x$mean_cor_within_group
        x$rank_within_group <- rank(-x$mean_cor_within_group, ties.method = "min"); x$sets <- nrow(x)
        x$role <- targets$role[match(k347_term_key(x$set), targets$term_key)]; x$role[is.na(x$role)] <- "other"
        x$factors_returning_camera <- vapply(x$set, function(s) sum(vapply(S$returned, function(r) s %in% r, logical(1))), integer(1))
        x$factors_tested <- length(S$returned)
        add("q3_coexpression", x[, c("set", "source", "role", "members", "mean_cor_within_group", "mean_cor_total", "vif_within_group", "rank_within_group", "sets",
            "factors_returning_camera", "factors_tested")])
    })

    tables
}
