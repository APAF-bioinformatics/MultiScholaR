# KIT-447: the self-test. Synthetic data only (no benchmark file is read): the helpers against R's own lm, anova and binom.test, the
# leak fixtures the guard must refuse, both pipelines end to end on a synthetic world with a planted answer, and (online) the three
# services with well-known public identifiers. Every expectation is a PASS or FAIL row of instrument_selftest.

K447_OMIC_TABLES <- c("q1_da_counts", "q1_target_members", "q1_tryptophan", "q2_family", "q2_grid", "q2_met", "q2_decision", "q2_counts", "q4_matching",
    "q4_reproduction", "q4_cat", "q4_effect", "q4_overlap", "q4_top219", "q4_named", "q4_classes", "q4_pathways", "q4_named_terms", "q3_fits", "q3_sizes")
K447_FACTOR_TABLES <- c("q3_variance", "q3_factor_members", "q3_factor_family", "q3_factor_tests", "q2_factor_route", "q3_max_r2", "q3_max_r2_null", "q3_coexpression")

#' A synthetic study in the shape of the benchmark's inputs, with planted ICU effects. Returns the paths and the fake services.
k447_fixture <- function(dir) {
    set.seed(447L)
    unlink(dir, recursive = TRUE)
    work <- file.path(dir, "work"); da_dir <- file.path(dir, "da"); assoc <- file.path(dir, "assoc")
    for (d in c(file.path(work, "raw"), file.path(work, "derived"), da_dir, file.path(assoc, "kit428", c("100", "200")), file.path(assoc, "kit442", "300"))) dir.create(d, recursive = TRUE)
    ids <- 1:110; in_set <- setdiff(1:101, 54L)
    clin <- data.frame(sample_id = ids, Sample_label = paste0("S", ids), COVID = as.integer(ids <= 101L), ICU_1 = rep(0:1, length.out = 110L),
        Gender = ifelse(ids %% 3L == 0L, "F", "M"), Age_less_than_90 = 30 + (ids * 7L) %% 50L, stringsAsFactors = FALSE)
    clin$ICU_1[in_set] <- rep(0:1, 50L); clin$Gender[110L] <- ""
    clin$Hospital_free_days_45 <- pmax(0, round(35 - 20 * clin$ICU_1 + stats::rnorm(110L, 0, 6)))
    acc <- sprintf("P%05d", 10000L + 1:120)
    genes <- c("MPO", "LCN2", "CD24", paste0("GENE", 1:397))
    lip <- c(sprintf("PC 30:%d", 1:20), sprintf("TG 50:%d", 1:20), sprintf("Plasmenyl-PC 36:%d", 1:20))
    met <- c("L-Kynurenine", "Quinolinic acid", "L-Tryptophan", paste("Metabolite", 1:27)); tgt <- c("Citric acid", paste("Targeted", 1:4))
    bio <- data.frame(standardized_name = c(acc, lip, met, tgt, genes), omics_id = rep(1:5, c(120L, 60L, 30L, 5L, 400L)), keep = "1", stringsAsFactors = FALSE)
    bio$standardized_name[1:3] <- paste0(acc[1:3], ";Q9", c("AAA1", "BBB2", "CCC3"))
    bio$biomolecule_id <- 1000L + seq_len(nrow(bio))
    at <- function(o) which(bio$omics_id == o)
    eff <- numeric(nrow(bio))
    eff[at(1L)[1:30]] <- 1.2; eff[at(1L)[41:60]] <- -1.2
    eff[at(2L)[1:20]] <- -1; eff[at(2L)[21:40]] <- 1; eff[at(2L)[41:60]] <- -1
    eff[at(3L)[1:2]] <- 1.2
    eff[at(5L)[1:40]] <- 1.2; eff[at(5L)[41:70]] <- -1.2; eff[at(5L)[71:90]] <- 1.2
    X <- matrix(stats::rnorm(nrow(bio) * 110L), nrow(bio), 110L) + outer(eff, clin$ICU_1)
    miss <- cbind(sample(at(1L), 40L, replace = TRUE), sample(110L, 40L, replace = TRUE)); X[miss] <- NA

    # the authors' database: their joins, their stored tests (lm and anova, sample 54 left out, BH over all biomolecules)
    db <- DBI::dbConnect(RSQLite::SQLite(), file.path(work, "raw", "synthetic.sqlite"))
    on.exit(DBI::dbDisconnect(db), add = TRUE)
    DBI::dbWriteTable(db, "deidentified_patient_metadata", clin)
    DBI::dbWriteTable(db, "biomolecules", bio[, c("biomolecule_id", "standardized_name", "omics_id", "keep")])
    raw <- do.call(rbind, lapply(1:5, function(o) data.frame(rawfile_id = o * 1000L + ids, sample_id = ids, keep = 1L, ome_id = o)))
    DBI::dbWriteTable(db, "rawfiles", raw)
    tables <- c("proteomics", "lipidomics", "metabolomics", "metabolomics", "transcriptomics")
    for (t in unique(tables)) {
        om <- which(tables == t)
        runs <- raw[raw$ome_id %in% om, , drop = FALSE]
        DBI::dbWriteTable(db, paste0(t, "_runs"), data.frame(replicate_id = runs$rawfile_id, rawfile_id = runs$rawfile_id))
        rows <- which(bio$omics_id %in% om)
        long <- data.frame(replicate_id = as.vector(outer(bio$omics_id[rows] * 1000L, ids, "+")), biomolecule_id = rep(bio$biomolecule_id[rows], 110L),
            normalized_abundance = as.vector(X[rows, , drop = FALSE]))
        DBI::dbWriteTable(db, paste0(t, "_measurements"), long[!is.na(long$normalized_abundance), , drop = FALSE])
    }
    d <- clin[clin$sample_id != 54L, , drop = FALSE]; keep <- clin$sample_id != 54L
    stored <- do.call(rbind, lapply(seq_len(nrow(bio)), function(i) {
        d$y <- X[i, keep]; dd <- d[!is.na(d$y), , drop = FALSE]
        a1 <- stats::anova(stats::lm(y ~ COVID + Gender + Age_less_than_90, dd), stats::lm(y ~ COVID + ICU_1 + Gender + Age_less_than_90, dd))
        a2 <- stats::anova(stats::lm(Hospital_free_days_45 ~ Age_less_than_90 + Gender, dd), stats::lm(Hospital_free_days_45 ~ y + Age_less_than_90 + Gender, dd))
        data.frame(biomolecule_id = bio$biomolecule_id[[i]], comparison = c("ICU", "Hospital_free_days_45"), test = "LR_test",
            effect_size = c(a1$F[[2L]], a2$F[[2L]]), p_value = c(a1[["Pr(>F)"]][[2L]], a2[["Pr(>F)"]][[2L]]), stringsAsFactors = FALSE)
    }))
    stored$q_value <- stats::ave(stored$p_value, stored$comparison, FUN = function(p) stats::p.adjust(p, "BH"))
    DBI::dbWriteTable(db, "pvalues", stored)
    go <- rep(NA_character_, nrow(bio))
    go[at(1L)] <- sprintf("process %d [GO:00900%02d]", (seq_along(at(1L)) - 1L) %/% 10L, (seq_along(at(1L)) - 1L) %/% 10L)
    go[at(1L)[1:20]] <- "complement activation, classical pathway [GO:0006958]; process 0 [GO:0090000]"
    go[at(5L)] <- sprintf("process %d [GO:00901%02d]", (seq_along(at(5L)) - 1L) %/% 25L, (seq_along(at(5L)) - 1L) %/% 25L)
    go[at(5L)[1:40]] <- "neutrophil degranulation [GO:0043312]; antimicrobial humoral response [GO:0019730]"
    symbols <- c(K447_NAMED$named_proteins[1:10], paste0("SYM", 11:120))
    meta <- rbind(data.frame(biomolecule_id = bio$biomolecule_id[!is.na(go)], metadata_type = "GO_biological_process", metadata_value = go[!is.na(go)], stringsAsFactors = FALSE),
        data.frame(biomolecule_id = bio$biomolecule_id[at(1L)], metadata_type = "gene_name", metadata_value = symbols, stringsAsFactors = FALSE),
        data.frame(biomolecule_id = bio$biomolecule_id[at(2L)], metadata_type = "Lipid Class", metadata_value = rep(c("PC", "TG", "Plasmenyl-PC"), each = 20L), stringsAsFactors = FALSE),
        data.frame(biomolecule_id = bio$biomolecule_id[at(3L)], metadata_type = "Larger_class", metadata_value = "Amino acids", stringsAsFactors = FALSE))
    DBI::dbWriteTable(db, "metadata", meta)

    # the benchmark's derived inputs and counted DA tables (a two-sample t test stands in for the package)
    patient <- sprintf("p%03d", in_set)
    samples <- data.frame(patient = patient, sample_id = in_set, Sample_label = clin$Sample_label[in_set], icu = clin$ICU_1[in_set], sex = clin$Gender[in_set],
        age = clin$Age_less_than_90[in_set], stringsAsFactors = FALSE)
    utils::write.table(samples, file.path(work, "derived", "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    wide <- function(first, values) { colnames(values) <- patient; cbind(first, as.data.frame(values, check.names = FALSE)) }
    put <- function(x, name) data.table::fwrite(x, file.path(work, "derived", name), sep = "\t", quote = FALSE, na = "")
    Xs <- X[, in_set, drop = FALSE]
    lfq <- 2^(20 + Xs[at(1L), ]); lfq[is.na(lfq)] <- 0; colnames(lfq) <- paste("LFQ intensity", patient)
    pg <- cbind(data.frame(`Majority protein IDs` = bio$standardized_name[at(1L)], Reverse = "", `Potential contaminant` = "", `Only identified by site` = "",
        check.names = FALSE, stringsAsFactors = FALSE), as.data.frame(lfq, check.names = FALSE))
    pg$Reverse[120L] <- "+"
    put(pg, "prot_pg.txt")
    counts <- matrix(stats::rpois(400L * 100L, exp(5 + 0.5 * Xs[at(5L), ])), 400L, 100L)
    put(wide(data.frame(GeneID = genes, GeneName = genes, stringsAsFactors = FALSE), counts), "rna.tsv")
    put(wide(data.frame(Feature.Name = lip, Lipid.Class = rep(c("PC", "TG", "Plasmenyl-PC"), each = 20L), stringsAsFactors = FALSE), 2^(15 + Xs[at(2L), ])), "lipid.tsv")
    put(wide(data.frame(Feature.Name = met, HMDB = "", KEGG = c("C00328", "C03722", "C00078", sprintf("C9%04d", 1:27)), stringsAsFactors = FALSE), 2^(15 + Xs[at(3L), ])), "metab.tsv")
    icu <- samples$icu
    da <- function(E, id) {
        r <- t(vapply(seq_len(nrow(E)), function(i) { y <- E[i, ]; tt <- stats::t.test(y[icu == 1L], y[icu == 0L]); c(unname(tt$estimate[[1L]] - tt$estimate[[2L]]), tt$p.value) }, numeric(2)))
        x <- data.frame(feature_id = id, assay = "a", contrast = "ICU-nonICU", log2fc = r[, 1L], p = r[, 2L], stringsAsFactors = FALSE)
        x$s_own <- stats::p.adjust(x$p, "BH"); x$call_statistic <- "s_own"; x$called_own <- x$s_own < 0.05; x$mean_expression <- rowMeans(E, na.rm = TRUE)
        x
    }
    das <- list(proteomics = da(Xs[at(1L), ], bio$standardized_name[at(1L)])[1:115, ], transcriptomics = da(log2(counts + 1), genes),
        lipidomics = da(Xs[at(2L), ], lip), metabolomics = da(Xs[at(3L), ], met))
    for (o in names(das)) utils::write.table(das[[o]], file.path(da_dir, paste0("da-full-", o, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

    # the authors' tables S1 and S2
    hfd <- stored[stored$comparison == "Hospital_free_days_45", , drop = FALSE]
    top <- hfd$biomolecule_id[order(hfd$p_value)][1:40]
    openxlsx::write.xlsx(list(`Supplementary Table 1 readme` = data.frame(readme = "synthetic"),
        `A All pvalues` = data.frame(biomolecule_id = hfd$biomolecule_id, standardized_name = bio$standardized_name, p_value_HFD = hfd$p_value, q_value_HFD = hfd$q_value),
        `B Top important features` = data.frame(biomolecule_id = top, `Elastic_Net_coefficient predicting HFD` = rep(c(-0.5, 0.5, 0, NA), 10L), check.names = FALSE)),
        file.path(dir, "mmc2.xlsx"))
    s2 <- function(terms) data.frame(term = terms, pvalue = 1e-4, fdr_pvalue = 1e-3, n_subset = 5L, n_total = 10L, subset = "withheld", stringsAsFactors = FALSE)
    openxlsx::write.xlsx(list(`Sup Table 2 Description` = data.frame(readme = "synthetic"), `A Enrichment UP COVID-19` = s2("process 1 [GO:0090001]"),
        `G Enrichment UP COVID and HFD` = s2(c("neutrophil degranulation [GO:0043312]", "a term that is not in the reference sets")),
        `H Enrichment DOWN COVID and HFD` = s2("PC")), file.path(dir, "mmc3.xlsx"))

    # association tables of existing fits, two runs, one unit in both
    fit <- function(run, unit, r2, series = "kit428") utils::write.table(data.frame(factor = paste0("Factor", 1:3), r2_percent = r2, p_value = c(0.001, 0.4, 0.6), p_adjusted = c(0.003, 0.6, 0.6),
        status = "ok"), file.path(assoc, series, run, paste0(unit, "-association.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    fit("100", "full-int", c(49, 2, 1)); fit("100", "intnull-01", c(8, 2, 1)); fit("100", "intnull-02", c(5, 2, 1)); fit("200", "intnull-02", c(6, 2, 1))
    fit("100", "intcurve-n20-01", c(40, 2, 1)); fit("100", "intcurve-n6-01", c(30, 2, 1)); fit("100", "intnull-n6-01", c(25, 2, 1)); fit("300", "intnull-01", c(7, 2, 1), "kit442")

    # the sets (term ids of the pre-registered targets on the planted members) and the fake services
    filler <- function(prefix, pool, n) stats::setNames(lapply(seq_len(n), function(i) sample(pool, 8L)), sprintf(prefix, seq_len(n)))
    first <- k447_first_accession(bio$standardized_name[at(1L)])
    sets <- list(
        protein = list(`GO:BP` = c(list(`GO:0006953` = first[15:30]), filler("GO:00910%02d", first[61:119], 12L)),
            KEGG = c(list(`KEGG:04610` = first[1:20], `KEGG:04146` = first[71:76], `KEGG:00970` = first[77]), filler("KEGG:910%02d", first[61:119], 12L)),
            REAC = c(list(`REAC:R-HSA-114608` = first[41:60], `REAC:R-HSA-909733` = first[61:63]), filler("REAC:R-HSA-9100%02d", first[61:119], 12L))),
        rna = list(KEGG = c(list(`KEGG:04660` = genes[41:70], `KEGG:00100` = genes[101:117], `KEGG:00970` = genes[118:140], `KEGG:04146` = genes[141:170]), filler("KEGG:920%02d", genes[91:400], 15L)),
            REAC = c(list(`REAC:R-HSA-6798695` = genes[1:40], `REAC:R-HSA-909733` = genes[71:90]), filler("REAC:R-HSA-9200%02d", genes[91:400], 15L))))
    members_as <- function(version) function(ids, sources) {
        view <- if (all(sources %in% names(sets$rna)) && any(ids %in% genes)) "rna" else "protein"
        s <- lapply(sets[[view]][sources], function(src) { x <- lapply(src, intersect, ids); x[lengths(x) > 0L] })
        list(sets = s, names = stats::setNames(paste("term", unlist(lapply(s, names))), unlist(lapply(s, names))), version = version)
    }
    members_fn <- members_as("synthetic_release")
    list(work = work, da_dir = da_dir, mmc2 = file.path(dir, "mmc2.xlsx"), mmc3 = file.path(dir, "mmc3.xlsx"), assoc_dir = assoc, members_fn = members_fn, members_same_release = members_as(K447_GPROFILER),
        symbols_fn = function(a) stats::setNames(symbols[match(a, first)], a), kegg_fn = function() list(compounds = c("C00078", "C00328", "C03722"), release = "synthetic"),
        samples = samples, protein = list(id = first, E = Xs[at(1L), ]), rna = list(id = genes, E = log2(counts + 1)))
}

#' The runner-only file of job B, synthetic: six factors, the first one carries the ICU difference.
k447_fixture_factor <- function(fx, dir) {
    set.seed(448L)
    s <- fx$samples; n <- nrow(s); bs <- sprintf("bio%03d", seq_len(n))   # the model's own sample names; the design maps them to the patients
    Fm <- matrix(stats::rnorm(n * 6L), n, 6L, dimnames = list(NULL, paste0("Factor", 1:6))); Fm[, 1L] <- Fm[, 1L] + 4 * s$icu
    fv <- cbind(data.frame(biological_sample = bs, group = ifelse(s$icu == 1L, "ICU", "nonICU"), stringsAsFactors = FALSE), as.data.frame(Fm))
    view <- function(v) {
        E <- fx[[v]]$E; ok <- stats::complete.cases(E); y <- E[ok, , drop = FALSE]; rownames(y) <- fx[[v]]$id[ok]; colnames(y) <- bs
        per <- lapply(colnames(Fm), function(f) list(table = data.frame(identifier = rownames(y), value = as.numeric(stats::cor(t(y), Fm[, f], method = "spearman")), feature_id = rownames(y),
            stringsAsFactors = FALSE), direction_sign = 1, correlation_method = "spearman", f = Fm[, f], design = cbind(intercept = 1, factor = Fm[, f]), same_y = TRUE))
        names(per) <- colnames(Fm)
        list(view = v, factors = per, y = y, samples = bs, counts = list(samples = n, universe = nrow(y)))
    }
    views <- list(protein = view("protein"), rna = view("rna"))
    r2 <- vapply(colnames(Fm), function(f) 100 * k447_r2(Fm[, f], s$icu), numeric(1))
    R <- list(model_tag = "model-selftest", scored_factor = "Factor1", scored_orientation = 1, factors = colnames(Fm),
        orientation = data.frame(factor = colnames(Fm), sign_icu_raw = 1, direction_sign = 1, orientation = 1, stringsAsFactors = FALSE), factor_values = fv,
        association = data.frame(factor = colnames(Fm), r2_percent = unname(r2), p_value = 0.01, p_adjusted = 0.02, status = "ok", stringsAsFactors = FALSE),
        model_ids = list(protein = fx$protein$id, rna = fx$rna$id), samples = s[, c("patient", "icu", "sex")], view_names = list(protein = "protein", rna = "rna"),
        variance = data.frame(factor = rep(colnames(Fm), each = 3L), view = rep(c("protein", "rna", "lipid_view"), 6L), r2_percent = 5, stringsAsFactors = FALSE),
        reference = lapply(views, function(v) v$factors$Factor1$table), design = data.frame(biological_sample = bs, run = s$patient, stringsAsFactors = FALSE), views = views)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(R, file.path(dir, "kit447-factor.rds"))
    identity <- data.frame(field = c("factor", "position", "factor_values_sha256", "association_p_adjusted"), value = c("Factor1", "1", "abc", "0.02"), stringsAsFactors = FALSE)
    utils::write.table(identity, file.path(dir, "identity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    list(rds = file.path(dir, "kit447-factor.rds"), identity = file.path(dir, "identity.tsv"))
}

k447_selftest <- function(cfg) {
    S <- new.env()
    expect <- function(label, cond, value = "") k447_check(label, tryCatch(isTRUE(cond), error = function(e) FALSE), value)
    refuses <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")
    dir.create(cfg$tmp, recursive = TRUE, showWarnings = FALSE)

    k447_stage("selftest:statistics", function() {
        set.seed(1L)
        Y <- matrix(stats::rnorm(5L * 40L), 5L, 40L); Y[2L, 3L] <- NA
        d <- data.frame(icu = rep(0:1, 20L), sex = factor(rep(c("M", "F", "F", "M", ""), 8L)), age = stats::rnorm(40L)); d$age[7L] <- NA
        X <- k447_design(~ icu + sex + age, d)
        mine <- k447_ols(Y, X, "icu")
        ref <- t(vapply(1:5, function(i) summary(stats::lm(Y[i, ] ~ icu + sex + age, d))$coefficients["icu", c(1L, 3L, 4L)], numeric(3)))
        expect("k447_ols equals lm (estimate, t, p) with missing values", all.equal(unname(as.matrix(mine[, c("est", "t", "p")])), unname(ref), tolerance = 1e-8))
        out <- stats::rnorm(40L)
        mine <- k447_ols_x(out, Y, k447_design(~ age + sex, d))
        ref <- t(vapply(1:5, function(i) { x <- Y[i, ]; summary(stats::lm(out ~ x + age + sex, d))$coefficients["x", c(1L, 3L, 4L)] }, numeric(3)))
        expect("k447_ols_x equals lm (estimate, t, p)", all.equal(unname(as.matrix(mine[, c("est", "t", "p")])), unname(ref), tolerance = 1e-8))
        expect("Wilson interval of 5 of 10", all.equal(k447_wilson(5, 10), c(0.2366, 0.7634), tolerance = 1e-3))
        expect("exact interval equals binom.test", all.equal(k447_exact(7, 9), as.numeric(stats::binom.test(7, 9)$conf.int)))
        expect("Spearman with its interval", { s <- k447_spearman(1:20, c(2:20, 1)); s[["lo"]] < s[["rho"]] && s[["rho"]] < s[["hi"]] && s[["n"]] == 20 })
        expect("concordance at the top of two equal lists is 1", all(k447_cat(letters, 1:26, 26:1, 1:26, 26:1, ks = c(5L, 10L))$cat == 1))
        expect("overlap table", { o <- k447_overlap(c(TRUE, TRUE, FALSE, FALSE), c(TRUE, FALSE, TRUE, FALSE)); o$both == 1 && o$ours_only == 1 && o$theirs_only == 1 && o$neither == 1 && abs(o$jaccard - 1 / 3) < 1e-12 })
        expect("first accession of a group, isoform suffix removed", identical(k447_first_accession(c("P12345-2;Q9ABC1", "CON__X", NA)), c("P12345", NA, NA)))
        m <- k447_match(c("Abc 1", "x-y", "zz", "dup"), c("abc1", "x-y", "dup", "DUP"))
        expect("matching: exact first, then on a key that is unique on both sides", identical(m$index, c(1L, 2L, NA, 3L)) && identical(m$how, c("key", "exact", NA, "exact")))
        expect("signed z", all.equal(k447_signed_z(c(1, -1), c(0.05, 0.05)), c(1, -1) * stats::qnorm(0.975)))
        rows <- data.frame(method = "gsea", list = "ranked", direction = c("up", NA), p_adj = c(0.01, 0.001), stringsAsFactors = FALSE)
        expect("a target is met by the frozen rule: direction and adjusted p", k447_met(rows, "up") && !k447_met(rows, "down") && k447_met(rows, "nondirectional") && is.na(k447_met(rows, "none")))
        ora <- data.frame(method = "ora", list = c("up", "down", "union"), direction = c("up", "down", "both"), p_adj = c(0.5, 0.01, 0.01), stringsAsFactors = FALSE)
        expect("over-representation: a directional target reads its own list", !k447_met(ora, "up") && k447_met(ora, "down") && k447_met(ora, "nondirectional"))
        expect("decision table", identical(c(k447_decision(2L, 0L, 0L, 0L)$outcome, k447_decision(1L, 1L, 1L, 3L)$outcome, k447_decision(1L, 2L, 0L, 0L)$outcome, k447_decision(0L, 0L, 2L, 0L)$outcome), c("A", "B", "C", "C")))
        expect("term keys of the three sources", identical(k347_term_key(c("REAC:R-HSA-6798695", "KEGG:04610", "GO:0006953")), c("REAC:6798695", "KEGG:04610", "GO:0006953")))
        expect("signed z stays finite at p = 1e-300, 0 and 1", all(is.finite(k447_signed_z(c(1, -1, 1), c(1e-300, 0, 1)))))
        ids <- sprintf("id%03d", 1:200); z <- stats::qnorm((200:1 - 0.5) / 200)
        da <- k447_da_frame(ids, z, 3 * z, 2 * stats::pnorm(-abs(3 * z)))
        sets <- list(`KEGG:00001` = ids[1:15], `KEGG:00002` = ids[seq(7L, 200L, 13L)], `KEGG:00003` = ids[186:200], `KEGG:00004` = ids[c(1:8, 193:200)])
        cell <- k447_cell(da, list(KEGG = sets)); three <- c("ora", "gsea", "camera")
        met <- function(set, method, expected) k447_met(cell[cell$set == set & cell$method == method, , drop = FALSE], expected)
        expect("a planted set meets its threshold under the three methods in its direction and not in the other",
            all(vapply(three, function(m) isTRUE(met("KEGG:00001", m, "up")) && !isTRUE(met("KEGG:00001", m, "down")) && isTRUE(met("KEGG:00003", m, "down")) && !isTRUE(met("KEGG:00003", m, "up")), logical(1))))
        expect("an evenly spread set meets no threshold under the three methods", all(vapply(three, function(m) !isTRUE(met("KEGG:00002", m, "nondirectional")), logical(1))))
        expect("a set at both ends meets the non-directional threshold by the union list", isTRUE(met("KEGG:00004", "ora", "nondirectional")))
        up <- da$id[da$padj < K447$alpha & da$stat > 0]; o <- cell[cell$set == "KEGG:00001" & cell$method == "ora" & cell$list == "up", , drop = FALSE]
        expect("over-representation equals phyper by hand", nrow(o) == 1L && isTRUE(all.equal(o$p, stats::phyper(length(intersect(sets[[1L]], up)) - 1, 15, 185, length(up), lower.tail = FALSE))), length(up))
        g <- rep(0:1, each = 10L); x <- c(stats::rnorm(10L), stats::rnorm(10L) + 3)
        expect("R squared with a group equals lm's", all.equal(k447_r2(x, g), summary(stats::lm(x ~ g))$r.squared))
        nl <- k447_max_r2_null(cbind(a = x, b = rev(x)), g, rep(c("M", "F"), 10L), n = 199L)
        expect("largest R squared under shuffled labels: 199 values between 0 and 1", length(nl$null) == 199L && all(nl$null >= 0 & nl$null <= 1) && length(nl$observed) == 2L)
    })

    k447_stage("selftest:guard", function() {
        sc <- cfg$schema; out <- file.path(cfg$tmp, "guard"); unlink(out, recursive = TRUE)
        k447_add_universe(c("LEAKGENE1", "p001", "P12345", "Some lipid 30:1")); k447_add_terms("a known term")
        row <- function(check = "a check", value = "1", detail = "") data.frame(check = check, value = value, status = "INFO", detail = detail, stringsAsFactors = FALSE)
        tr <- data.frame(row = "name_tryptophan", measured = 1L, sig_bh = 0L, sig_up = 0L, sig_down = 0L, stringsAsFactors = FALSE)
        nt <- data.frame(group = "fig2_higher", side = "ours_matched", direction = "up", term = "a known term", in_list = 1L, in_background = 2L, p = 0.5, fdr = 0.5, stringsAsFactors = FALSE)
        expect("refused: a table that is not in the schema", refuses(k447_write(tr, "not_a_table", out, sc)))
        expect("refused: an fgsea leadingEdge list column", refuses(k447_write(cbind(tr, leadingEdge = I(list(c("LEAKGENE1", "P12345")))), "q1_tryptophan", out, sc)))
        expect("refused: a g:Profiler intersection column", refuses(k447_write(cbind(tr, intersection = "LEAKGENE1,P12345"), "q1_tryptophan", out, sc)))
        expect("refused: the authors' subset column", refuses(k447_write(cbind(tr, subset = "LEAKGENE1;P12345"), "q1_tryptophan", out, sc)))
        expect("refused: a list in a column of the schema", refuses({ x <- tr; x$measured <- I(list(1L)); k447_write(x, "q1_tryptophan", out, sc) }))
        expect("refused: an identifier in a column with a fixed set of values", refuses(k447_write(transform(tr, row = "LEAKGENE1"), "q1_tryptophan", out, sc)))
        expect("refused: text in a number column", refuses(k447_write(transform(tr, measured = "LEAKGENE1"), "q1_tryptophan", out, sc)))
        expect("refused: a term name that is not in the term list", refuses(k447_write(transform(nt, term = "LEAKGENE1"), "q4_named_terms", out, sc)))
        expect("refused: an identifier of the run in instrument text", refuses(k447_write(row(value = "leakgene1"), "instrument_selftest", out, sc)))
        expect("refused: an accession in instrument text", refuses(k447_write(row(detail = "see Q9ABC1 here"), "instrument_selftest", out, sc)))
        expect("refused: a patient key in instrument text", refuses(k447_write(row(detail = "sample p017 failed"), "instrument_selftest", out, sc)))
        expect("nothing was written by a refused call", !length(list.files(out)))
        k447_write(tr, "q1_tryptophan", out, sc); k447_write(nt, "q4_named_terms", out, sc); k447_write(row(), "instrument_selftest", out, sc)
        expect("accepted: three clean tables pass the guard", !length(k447_guard(out, sc)))
        writeLines("feature\tvalue\nLEAKGENE1\t1", file.path(out, "extra.tsv"))
        expect("guard: a file that is not a schema table", any(grepl("extra.tsv", k447_guard(out, sc), fixed = TRUE)))
        unlink(file.path(out, "extra.tsv"))
        writeLines(c("check\tvalue\tstatus\tdetail", "a check\tP12345\tINFO\t"), file.path(out, "instrument_selftest.tsv"))
        expect("guard: an identifier written into a table behind the writer", length(k447_guard(out, sc)) == 1L)
        writeLines(c("row\tmeasured\tsig_bh\tsig_up\tsig_down", "LEAKGENE1\t1\t0\t0\t0"), file.path(out, "q1_tryptophan.tsv"))
        expect("guard: a value outside a fixed set written behind the writer", length(k447_guard(out, sc)) == 2L)
        writeLines("patient p001 was read", file.path(out, "sessionInfo.txt"))
        expect("guard: a patient key in a text file", any(grepl("sessionInfo.txt", k447_guard(out, sc), fixed = TRUE)))
        line <- k447_safe_line("object 'LEAKGENE1' not found for P12345, p001 and Some lipid 30:1 (Q9ABC1)")
        expect("log line: identifiers and their words are replaced", !grepl("LEAKGENE1|P12345|p001|lipid|Q9ABC1", line) && grepl("not found", line, fixed = TRUE))
        unlink(out, recursive = TRUE)
    })

    k447_stage("selftest:omic_pipeline", function() {
        fx <- k447_fixture(file.path(cfg$tmp, "world")); S$fx <- fx
        before <- length(k447_env$instrument); failed <- length(k447_env$failed)
        t <- k447_run_omic(c(fx[c("work", "da_dir", "mmc2", "mmc3", "assoc_dir", "members_fn", "symbols_fn", "kegg_fn")], list(toolkit = cfg$toolkit, harness = cfg$harness)))
        inner <- do.call(rbind, utils::tail(k447_env$instrument, length(k447_env$instrument) - before)); k447_env$instrument <- utils::head(k447_env$instrument, before)
        passed <- function(pattern) { i <- grep(pattern, inner$check, fixed = TRUE); length(i) > 0L && all(inner$status[i] == "PASS") }
        expect("job A on the synthetic study: every stage ran", length(k447_env$failed) == failed, paste(k447_env$failed, collapse = ";"))
        expect("job A: every table of the schema, no other", setequal(names(t), K447_OMIC_TABLES), paste(c(setdiff(K447_OMIC_TABLES, names(t)), setdiff(names(t), K447_OMIC_TABLES)), collapse = ";"))
        out <- file.path(cfg$tmp, "omic-out"); unlink(out, recursive = TRUE)
        written <- vapply(names(t), function(n) !refuses(k447_write(t[[n]], n, out, cfg$schema)), logical(1))
        expect("job A: every table passes the writer", all(written), paste(names(t)[!written], collapse = ";"))
        expect("job A: the written folder passes the guard", !length(k447_guard(out, cfg$schema)), paste(k447_guard(out, cfg$schema), collapse = " | "))
        expect("job A: the analysis set and the direction checks pass", passed("analysis set") && passed("direction of the counted DA table"))
        expect("job A: the stored tests are reproduced by the refits (F and p of lm and anova)", nrow(t$q4_reproduction) == 8L && all(t$q4_reproduction$reproduced), sprintf("%.3f", min(t$q4_reproduction$share)))
        g <- t$q2_met; hit <- function(view, src, method, set) g$met[g$view == view & g$da_source == src & g$method == method & g$set == set]
        expect("job A: the planted protein target is met by every method on every DA source",
            all(vapply(c("d_auth", "d_auth0", "d_std", "d_pkg"), function(s) all(vapply(c("ora", "gsea", "camera"), function(m) isTRUE(hit("protein", s, m, "KEGG:04610")), logical(1))), logical(1))))
        expect("job A: the planted down target is not met as up", isTRUE(hit("protein", "d_auth", "gsea", "REAC:114608")) && isTRUE(g$significant_opposite[g$view == "protein" & g$da_source == "d_auth" & g$method == "gsea" & g$set == "REAC:114608"] == FALSE))
        expect("job A: a set below the size rule is not testable", isFALSE(g$testable[g$view == "protein" & g$da_source == "d_auth" & g$method == "gsea" & g$set == "REAC:909733"]))
        expect("job A: the decision row", nrow(t$q2_decision) == 2L && all(t$q2_decision$outcome %in% c("A", "B", "C")) && t$q2_decision$scored_targets[[1L]] == 3L, paste(t$q2_decision$outcome, collapse = ";"))
        e <- t$q4_effect; e1 <- e[e$omic == "protein" & e$comparison == "T1_stored_icu" & e$our_call == "bh" & e$their_call == "bh_within_omic", , drop = FALSE]
        expect("job A: effects agree with the stored test on the synthetic study", nrow(e1) == 1L && e1$spearman > 0.8 && e1$same_sign_share > 0.95, sprintf("%.3f", e1$spearman))
        expect("job A: matching counts", t$q4_matching$matched[t$q4_matching$omic == "protein"] == 115L && t$q4_matching$matched[t$q4_matching$omic == "rna"] == 400L)
        expect("job A: named transcripts measured on both sides", t$q4_named$measured_both[t$q4_named$group == "named_transcripts"] == 3L)
        expect("job A: named proteins measured on both sides", t$q4_named$measured_both[t$q4_named$group == "named_proteins"] == 10L)
        expect("job A: the two named metabolites as one group", nrow(t$q4_named) == 3L && t$q4_named$measured_both[t$q4_named$group == "named_metabolites"] == 2L)
        expect("job A: the tryptophan pathway row; rows by name carry no direction", t$q1_tryptophan$measured[t$q1_tryptophan$row == "kegg_map00380"] == 3L &&
            all(is.na(t$q1_tryptophan$sig_up[grepl("^name_", t$q1_tryptophan$row)])) && all(t$q1_tryptophan$measured[grepl("^name_", t$q1_tryptophan$row)] == 1L))
        tm <- t$q1_target_members; single <- tm[tm$members == 1L, , drop = FALSE]
        expect("job A: a set with one measured member gets its count only", nrow(single) > 0L && all(is.na(single$sig_up)) && all(is.na(single$median_percentile_signed)), nrow(single))
        expect("job A: lipid classes", { c1 <- t$q4_classes; c1$members[c1$class == "class_TG" & c1$side == "ours"] == 20L && c1$share_higher_in_icu[c1$class == "class_TG" & c1$side == "theirs_T1"] > 0.9 })
        expect("job A: their enrichment on their list returns the planted term", { n <- t$q4_named_terms; any(n$group == "s2_G_higher" & n$side == "theirs_own_background" & grepl("neutrophil", n$term) & !is.na(n$fdr) & n$fdr < 0.05) })
        expect("job A: existing fits, two series, the later run kept", nrow(t$q3_fits) == 7L && sum(t$q3_fits$series == "kit442") == 1L &&
            t$q3_fits$largest_r2_percent[t$q3_fits$series == "kit428" & t$q3_fits$fit == "permuted" & t$q3_fits$per_group == 20L & t$q3_fits$index == 2L] == 6, nrow(t$q3_fits))
    })

    k447_stage("selftest:factor_pipeline", function() {
        ff <- k447_fixture_factor(S$fx, file.path(cfg$tmp, "factor"))
        before <- length(k447_env$instrument); failed <- length(k447_env$failed)
        t <- k447_run_factor(list(rds = ff$rds, harness = cfg$harness, identity_new = ff$identity, identity_stored = ff$identity, members_fn = S$fx$members_fn, ns = cfg$ns_fn()))
        inner <- do.call(rbind, utils::tail(k447_env$instrument, length(k447_env$instrument) - before)); k447_env$instrument <- utils::head(k447_env$instrument, before)
        passed <- function(pattern) { i <- grep(pattern, inner$check, fixed = TRUE); length(i) > 0L && all(inner$status[i] == "PASS") }
        expect("job B on the synthetic model: every stage ran", length(k447_env$failed) == failed, paste(k447_env$failed, collapse = ";"))
        expect("job B: every table of the schema, no other", setequal(names(t), K447_FACTOR_TABLES), paste(c(setdiff(K447_FACTOR_TABLES, names(t)), setdiff(names(t), K447_FACTOR_TABLES)), collapse = ";"))
        out <- file.path(cfg$tmp, "factor-out"); unlink(out, recursive = TRUE)
        written <- vapply(names(t), function(n) !refuses(k447_write(t[[n]], n, out, cfg$schema)), logical(1))
        expect("job B: every table passes the writer", all(written), paste(names(t)[!written], collapse = ";"))
        expect("job B: the written folder passes the guard", !length(k447_guard(out, cfg$schema)), paste(k447_guard(out, cfg$schema), collapse = " | "))
        expect("job B: identity, reference list and value matrix checks pass", passed("identity of the retrained model") && passed("equals with_ranking") && passed("one value matrix"))
        expect("job B: no test of a factor failed", !any(grepl("^test ", inner$check) & inner$status == "FAIL"), sum(grepl("^test ", inner$check)))
        x <- t$q3_factor_tests; one <- function(view, method, set) x[x$view == view & x$factor == 1L & x$method == method & x$set == set, , drop = FALSE]
        expect("job B: the planted targets are met on the first factor by the three tests",
            all(vapply(c("gsea_ranking", "pkg_camera", "pkg_camera_pr"), function(m) isTRUE(one("protein", m, "KEGG:04610")$met) && isTRUE(one("rna", m, "REAC:6798695")$met) && isTRUE(one("rna", m, "KEGG:04660")$met), logical(1))))
        expect("job B: 5 factors, 2 views, 3 tests, 9 sets", nrow(x) == 270L, nrow(x))
        r <- t$q2_factor_route
        expect("job B: the factor route reads the ranking test", nrow(r) == 12L && all(r$reading[r$method == "gsea_ranking" & r$view == "rna"] == "loss_in_string_step"))
        m <- t$q3_max_r2
        expect("job B: the first factor exceeds every shuffled maximum, the others do not", m$null_max_at_or_above[[1L]] == 0L && m$shuffles[[1L]] == K447$shuffles && all(m$p_max_r2[-1L] > 0.001),
            sprintf("%.4f", m$p_max_r2[[1L]]))
        expect("job B: R squared equals the association table's", all.equal(m$r2_percent, m$r2_percent_package))
        co <- t$q3_coexpression
        expect("job B: co-expression rows for the sets of 15 to 500 genes", nrow(co) > 0L && all(co$members >= 15L) && all(co$factors_tested == 5L))
        fm <- t$q3_factor_members
        expect("job B: members of the first factor's ranking, in the model, at both ends", { r <- fm[fm$view == "rna" & fm$set == "REAC:6798695", , drop = FALSE]
            r$members == 40L && r$members_in_model == 40L && r$in_top_tenth_icu >= 15L && r$in_bottom_tenth_icu == 0L && r$median_percentile_icu > 80 })
        expect("job B: variance explained per factor and view", nrow(t$q3_variance) == 18L && sum(t$q3_variance$view == "other") == 6L)
        # the declared stop: member counts that differ from the frozen ones under the benchmark's own release
        before <- length(k447_env$instrument); failed <- length(k447_env$failed)
        t2 <- k447_run_factor(list(rds = ff$rds, harness = cfg$harness, identity_new = ff$identity, identity_stored = ff$identity, members_fn = S$fx$members_same_release, ns = NULL))
        stopped <- length(k447_env$failed) == failed + 1L && identical(utils::tail(k447_env$failed, 1L), "membership")
        k447_env$instrument <- utils::head(k447_env$instrument, before); k447_env$failed <- utils::head(k447_env$failed, failed)
        expect("job B stops when member counts differ from the frozen ones under the benchmark's release", stopped && !"q3_factor_tests" %in% names(t2))
        # the rerun of one stage: the model is loaded, only that stage runs
        before <- length(k447_env$instrument); failed <- length(k447_env$failed)
        t3 <- k447_run_factor(list(rds = ff$rds, harness = cfg$harness, identity_new = ff$identity, identity_stored = ff$identity, members_fn = function(...) stop("no membership call in a rerun of one stage"), ns = NULL, only = "max_r2_null"))
        ran <- length(k447_env$failed) == failed
        k447_env$instrument <- utils::head(k447_env$instrument, before); k447_env$failed <- utils::head(k447_env$failed, failed)
        expect("job B, one stage alone: the null of the largest R squared and nothing else", ran && setequal(names(t3), c("q3_variance", "q3_max_r2", "q3_max_r2_null")) && isTRUE(all.equal(t3$q3_max_r2, t$q3_max_r2)), paste(names(t3), collapse = ";"))
    })

    if (isTRUE(cfg$online)) k447_stage("selftest:services", function() {
        genes <- c("C3", "C5", "F2", "FGA", "FGB", "FGG", "SERPINA1", "SERPINC1", "PLG", "KNG1", "C1QA", "C1QB", "C4A", "C4B", "CFB", "CFH", "F5", "F9", "F10", "VWF", "MPO", "ELANE",
            "LCN2", "CD3E", "CD3D", "LCK", "ZAP70", "IFIT1", "IFIT3", "MX1", "ISG15", "ALB")
        m <- cfg$members_fn(genes, c("KEGG", "REAC"))
        k447_note("g:Profiler release today", m$version, "INFO", paste("the benchmark saw", K447_GPROFILER))
        h <- k447_find_set(m, "KEGG:04610"); n <- k447_find_set(m, "REAC:6798695")
        expect("g:Profiler: members come back as the identifiers sent", !is.null(h) && length(h$genes) >= 15L && all(h$genes %in% genes) && !is.null(n) && all(c("MPO", "ELANE") %in% n$genes), length(h$genes))
        m2 <- k447_gost_members(genes, c("KEGG", "REAC"), chunk = 11L)
        same <- vapply(names(m$sets), function(s) setequal(names(m$sets[[s]]), names(m2$sets[[s]])) && all(vapply(names(m$sets[[s]]), function(k) setequal(m$sets[[s]][[k]], m2$sets[[s]][[k]]), logical(1))), logical(1))
        expect("g:Profiler: sent in blocks, the same sets and members", all(same), sum(lengths(m$sets)))
        # one gene sent under two identifiers: gprofiler2 lists the first input only, which is why each DA source has its own query
        two <- tryCatch(length(intersect(c("P02768", "ALB"), unique(unlist(k447_gost_members(c("P02768", "ALB"), "REAC")$sets)))), error = function(e) NA_integer_)
        k447_note("g:Profiler: inputs listed for one gene sent under two identifiers", two, "INFO", "1: the first input only")
        acc <- c("P01024", "P00734", "P02671", "P02675", "P02679", "P01009", "P01008", "P00747", "P01042", "P02768")
        ma <- cfg$members_fn(acc, "KEGG"); ha <- k447_find_set(ma, "KEGG:04610")
        expect("g:Profiler: UniProt accessions are read", !is.null(ha) && length(ha$genes) >= 5L, length(ha$genes))
        sym <- cfg$symbols_fn(c("P01024", "P02768"))
        expect("g:Profiler: accession to gene symbol", identical(unname(sym[c("P01024", "P02768")]), c("C3", "ALB")))
        k <- cfg$kegg_fn()
        expect("KEGG: the compounds of map00380", "C00078" %in% k$compounds && length(k$compounds) > 20L, length(k$compounds))
        k447_note("KEGG release line", k$release)
    })

    k447_stage("selftest:timing", function() {
        set.seed(2L)
        ids <- paste0("G", 1:13000); da <- data.frame(id = ids, effect = stats::rnorm(13000L), stat = stats::rnorm(13000L), stringsAsFactors = FALSE)
        sets <- stats::setNames(lapply(1:1500, function(i) sample(ids, sample(5:300, 1L))), paste0("S", 1:1500))
        t0 <- proc.time()[["elapsed"]]; r <- k447_gsea(da, sets)
        seconds <- round(proc.time()[["elapsed"]] - t0)
        expect("fgsea, 13,000 identifiers and 1,500 sets, one call inside 900 seconds", seconds < 900, seconds)
        expect("fgsea under a fixed seed gives the same p values twice", identical(r$p, k447_gsea(da, sets)$p))
    })

    list()
}
