# KIT-447 job A: questions 1, 2 (per-omic cells) and 4, and the existing fits of question 3. Post hoc, descriptive.
# k447_run_omic(cfg) reads the per-feature inputs on the runner and writes aggregate tables only, through k447_write().
# cfg: work (the benchmark's work folder: raw/ and derived/), da_dir (the counted da-full-<ome>.tsv), mmc2, mmc3 (the authors' Tables
# S1 and S2), toolkit (the authors' 0_pathway_toolkit.R), assoc_dir (association tables of the existing fits, <run>/<unit>-association.tsv),
# harness (lib.R's folder: targets.tsv, frozen/), out, schema, and three functions that reach a service: members_fn(ids, sources),
# symbols_fn(accessions), kegg_fn().

K447_NAMED <- list(
    named_proteins = c("GSN", "AGT", "FBLN5", "NID1", "SERPINB1", "NRP1", "VWF", "PROC", "SERPINA5", "F2", "F13A1", "F13B", "PLG", "KLKB1", "KNG1",
        "SERPIND1", "GPLD1", "CLEC3B", "S100A8", "S100A9", "SAA1", "SAA2", "ATRN", "SERPINA3", "APOA1", "APOA2", "HRG", "SERPINA4", "SRGN", "FGA",
        "FGB", "TKT", "SFTPB", "CRTAC1", "LCP1", "FN1"),
    named_transcripts = c("PRTN3", "LCN2", "CD24", "BPI", "CTSG", "DEFA1", "DEFA4", "MMP8", "MPO"))
K447_NAMED_METAB <- c(name_kynurenine = "kynuren", name_quinolinic_acid = "^quinolin")
K447_TRYPTOPHAN <- c(name_tryptophan = "tryptophan", name_kynurenine = "kynuren", name_quinolinic_acid = "^quinolin")
K447_CLASSES <- c(class_PC = "pc", class_plasmenyl_PC = "plasmenyl-pc", class_TG = "tg")
K447_FIG2 <- list(
    fig2_higher = c("complement activation, classical pathway", "antimicrobial humoral response", "neutrophil degranulation"),
    fig2_lower = c("response to folic acid", "PC", "Plasmenyl-PC", "high-density lipoprotein particle remodeling"))
K447_DECLARED <- list(protein = c(tested = 737, bh = 117, app = 161), rna = c(tested = 12934, bh = 7165, app = 7165),
    lipid = c(tested = 641, bh = 303, app = 419), metabolite = c(tested = 111, bh = 32, app = 40))
K447_OME_FILE <- c(protein = "proteomics", rna = "transcriptomics", lipid = "lipidomics", metabolite = "metabolomics")
K447_GPROFILER <- "e114_eg62_p19_9dc92ac8"

k447_find_set <- function(mem, key) {
    for (src in names(mem$sets)) {
        i <- match(key, k347_term_key(names(mem$sets[[src]])))
        if (!is.na(i)) return(list(source = src, term = names(mem$sets[[src]])[[i]], genes = mem$sets[[src]][[i]]))
    }
    NULL
}

k447_run_omic <- function(cfg) {
    S <- new.env()
    fread <- function(f) data.table::fread(f, sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "", quote = "")
    targets <- k347_read_tsv(file.path(cfg$harness, "targets.tsv"))
    pairs <- k347_read_tsv(file.path(cfg$harness, "frozen", "pairs.tsv"))
    posthoc <- k347_read_tsv(file.path(cfg$harness, "frozen", "targets-posthoc.tsv"))
    gene_sets <- targets[targets$view != "metabolite", , drop = FALSE]
    scored_in <- function(view) {
        engine <- if (view == "protein") "proteomics_gprofiler" else "integration_string"
        p <- pairs[pairs$view == view & pairs$engine == engine & as.logical(pairs$scored) & pairs$role == "target", , drop = FALSE]
        unique(p$set_id)
    }
    tables <- list()
    add <- function(name, x) { if (!is.null(x) && nrow(x)) tables[[name]] <<- rbind(tables[[name]], x); invisible(NULL) }

    # --- inputs ------------------------------------------------------------------------------------------------------------------
    k447_stage("inputs", function() {
        d <- file.path(cfg$work, "derived")
        s <- k347_read_tsv(file.path(d, "samples.tsv")); s <- s[order(s$patient), , drop = FALSE]
        S$samples <- s
        db <- list.files(file.path(cfg$work, "raw"), "\\.sqlite$", full.names = TRUE)
        if (length(db) != 1L) stop("expected one SQLite file among the raw inputs")
        S$their <- k447_their(db)
        S$pg <- fread(file.path(d, "prot_pg.txt")); S$rna <- fread(file.path(d, "rna.tsv"))
        S$lipid <- fread(file.path(d, "lipid.tsv")); S$metab <- fread(file.path(d, "metab.tsv"))
        S$pkg <- list()
        for (o in names(K447_OME_FILE)) {
            f <- file.path(cfg$da_dir, paste0("da-full-", K447_OME_FILE[[o]], ".tsv"))
            k447_note(paste0("counted DA table sha256: ", o), k347_sha256(f))
            S$pkg[[o]] <- k447_pkg_da(fread(f), protein = identical(o, "protein"))
        }
        bio <- S$their$bio
        k447_add_universe(c(s$patient, s$Sample_label, bio$standardized_name, unlist(strsplit(bio$standardized_name, "[;|,]")),
            unlist(strsplit(S$their$meta$value[S$their$meta$type == "gene_name"], "[;|, ]+")),
            unlist(lapply(S$pkg, function(p) c(p$da$id, p$da$feature_id))), S$rna[[1L]], S$lipid[[1L]], S$metab[[1L]],
            unlist(strsplit(as.character(S$pg[["Majority protein IDs"]]), ";", fixed = TRUE))))
        k447_check("analysis set: 50 ICU and 50 non-ICU patients", sum(s$icu == 1L) == 50L && sum(s$icu == 0L) == 50L, nrow(s))
        for (o in names(S$their$omes)) {
            om <- S$their$omes[[o]]
            k447_note(paste0("their data: ", o), sprintf("%d biomolecules x %d raw files; repeated cells %d; our patients present %d of %d",
                nrow(om$M), ncol(om$M), om$repeated_cells, sum(s$sample_id %in% om$sample_id), nrow(s)))
        }
    })

    # --- DA sources of the protein and the RNA view ----------------------------------------------------------------------------------
    k447_stage("da_sources", function() {
        s <- S$samples; bio <- S$their$bio
        cov <- data.frame(icu = as.numeric(s$icu), sex = factor(s$sex), age = as.numeric(s$age))
        X1 <- k447_design(~ icu + sex + age, cov); X0 <- k447_design(~ icu, cov)
        S$X0 <- X0
        S$da <- list(); S$their_patients <- list()
        for (v in c("protein", "rna")) {
            tp <- k447_their_patients(S$their$omes[[v]], s$sample_id)
            S$their_patients[[v]] <- tp
            nm <- bio$standardized_name[match(as.integer(rownames(tp$M)), bio$biomolecule_id)]
            id <- if (v == "protein") k447_first_accession(nm) else nm
            a <- k447_ols(tp$M, X1, "icu"); a0 <- k447_ols(tp$M, X0, "icu")
            S$da[[v]] <- list(d_auth = k447_da_frame(id, a$est, a$t, a$p), d_auth0 = k447_da_frame(id, a0$est, a0$t, a0$p))
            k447_note(paste0("D-auth ", v), sprintf("%d features of theirs, %d with an identifier and a test", nrow(tp$M), nrow(S$da[[v]]$d_auth)))
        }
        sp <- k447_std_protein(S$pg, s$patient, s$icu)
        S$da$protein$d_std <- sp$da
        k447_note("D-std protein", sprintf("%d groups after the three filters, %d seen in at least 50 patients, %d tested", sp$groups, sp$tested, nrow(sp$da)))
        counts <- as.matrix(S$rna[, s$patient, drop = FALSE]); storage.mode(counts) <- "double"; rownames(counts) <- as.character(S$rna[[1L]])
        sr <- k447_std_rna(counts, s$icu)
        S$da$rna$d_std <- sr$da
        k447_note("D-std RNA", sprintf("%d genes, %d kept by filterByExpr", sr$genes, sr$tested))
        for (v in c("protein", "rna")) {
            S$da[[v]]$d_pkg <- S$pkg[[v]]$da[, c("id", "effect", "stat", "p", "padj")]
            m <- merge(S$da[[v]]$d_pkg[, c("id", "effect")], S$da[[v]]$d_std[, c("id", "effect")], by = "id")
            rho <- k447_spearman(m$effect.x, m$effect.y)
            k447_check(paste0("direction of the counted DA table (", v, "): its fold change rises with the textbook pipeline's ICU effect"),
                isTRUE(rho[["rho"]] > 0.5), sprintf("%.3f", rho[["rho"]]), sprintf("Spearman on %d shared features; contrast %s", rho[["n"]], S$pkg[[v]]$contrasts))
        }
    })

    # --- membership ------------------------------------------------------------------------------------------------------------------
    k447_stage("membership", function() {
        S$mem <- list()
        # Correction pass: one query per DA source (query = background = that source's identifiers, sorted). The first run sent the
        # union of the sources in one query; gprofiler2 lists one input per gene, so a source lost the members another source had
        # already brought under a different accession of the same gene.
        for (v in c("protein", "rna")) {
            S$mem[[v]] <- list(); sent <- list()
            for (src in names(S$da[[v]])) {
                ids <- sort(unique(S$da[[v]][[src]]$id))
                same <- Find(function(o) identical(sent[[o]], ids), names(sent))   # D-auth and D-auth0 carry the same identifiers
                S$mem[[v]][[src]] <- if (!is.null(same)) S$mem[[v]][[same]] else cfg$members_fn(ids, if (v == "protein") c("GO:BP", "KEGG", "REAC") else c("KEGG", "REAC"))
                sent[[src]] <- ids
                k447_add_terms(S$mem[[v]][[src]]$names)
                k447_note(paste0("membership (", v, ", ", src, ")"), sprintf("%d identifiers sent%s; sets returned: %s", length(ids), if (!is.null(same)) paste0(" (the answer of ", same, ")") else "",
                    paste(sprintf("%s %d", names(S$mem[[v]][[src]]$sets), lengths(S$mem[[v]][[src]]$sets)), collapse = ", ")))
            }
            versions <- unique(vapply(S$mem[[v]], function(m) as.character(m$version), character(1)))
            k447_check(paste0("g:Profiler release (", v, ")"), identical(versions, K447_GPROFILER), paste(versions, collapse = ";"), paste("the benchmark saw", K447_GPROFILER))
        }
    })

    # --- question 1 --------------------------------------------------------------------------------------------------------------------
    k447_stage("q1_counts", function() {
        for (o in names(S$pkg)) {
            p <- S$pkg[[o]]; d <- p$da; dec <- K447_DECLARED[[o]]
            add("q1_da_counts", data.frame(omic = o, da_source = "d_pkg", tested = nrow(d), sig_bh = sum(d$padj < K447$alpha),
                sig_up = sum(d$padj < K447$alpha & d$effect > 0), sig_down = sum(d$padj < K447$alpha & d$effect < 0),
                app_call = p$app_rows, rows_in_table = p$rows, sig_bh_all_rows = p$bh_rows, without_identifier = p$no_id,
                p_exactly_zero = p$zero_p, share_tied = p$tied, stringsAsFactors = FALSE))
            k447_check(paste0("counted DA table (", o, "): the figures of the declaration"),
                p$rows == dec[["tested"]] && p$bh_rows == dec[["bh"]] && p$app_rows %in% dec[["app"]],
                sprintf("%d tested, %d at BH < 0.05, app call %s", p$rows, p$bh_rows, p$app_rows),
                sprintf("declared %d, %d, %d (rows with one identifier each: %d)", dec[["tested"]], dec[["bh"]], dec[["app"]], nrow(d)))
        }
        for (v in c("protein", "rna")) for (src in setdiff(names(S$da[[v]]), "d_pkg")) {
            d <- S$da[[v]][[src]]
            add("q1_da_counts", data.frame(omic = v, da_source = src, tested = nrow(d), sig_bh = sum(d$padj < K447$alpha),
                sig_up = sum(d$padj < K447$alpha & d$effect > 0), sig_down = sum(d$padj < K447$alpha & d$effect < 0), app_call = NA_integer_,
                rows_in_table = nrow(d), sig_bh_all_rows = sum(d$padj < K447$alpha), without_identifier = NA_integer_, p_exactly_zero = sum(d$p == 0), share_tied = mean(duplicated(d$stat) | duplicated(d$stat, fromLast = TRUE)),
                stringsAsFactors = FALSE))
        }
    })
    k447_stage("q1_members", function() {
        for (v in c("protein", "rna")) for (src in names(S$da[[v]])) {
            d <- S$da[[v]][[src]]; N <- nrow(d)
            pct <- 100 * (rank(d$stat) - 0.5) / N; top <- d$id[order(d$p, -abs(d$stat), d$id)][seq_len(ceiling(0.1 * N))]
            for (i in seq_len(nrow(gene_sets))) {
                hit <- k447_find_set(S$mem[[v]][[src]], gene_sets$term_key[[i]])
                g <- if (is.null(hit)) character() else intersect(hit$genes, d$id)
                at <- match(g, d$id)
                frozen <- pairs$members_measured[pairs$set_id == gene_sets$set[[i]] & pairs$view == v]
                several <- length(g) >= 2L   # a set with one measured member gets its count only
                add("q1_target_members", data.frame(set = gene_sets$term_key[[i]], role = gene_sets$role[[i]], view = v, da_source = src,
                    scored = gene_sets$set[[i]] %in% scored_in(v), members = length(g), members_frozen = if (length(frozen)) as.integer(frozen[[1L]]) else NA_integer_,
                    sig_up = if (several) sum(d$padj[at] < K447$alpha & d$stat[at] > 0) else NA_integer_, sig_down = if (several) sum(d$padj[at] < K447$alpha & d$stat[at] < 0) else NA_integer_,
                    in_top_tenth_by_p = if (several) sum(g %in% top) else NA_integer_, median_percentile_signed = if (several) stats::median(pct[at]) else NA_real_,
                    features_in_view = N, stringsAsFactors = FALSE))
            }
        }
    })
    k447_stage("q1_tryptophan", function() {
        d <- S$pkg$metabolite$da
        mt <- k447_match(d$id, as.character(S$metab[[1L]]))
        kegg_id <- sub("^cpd:", "", as.character(S$metab[["KEGG"]])[mt$index])
        k <- cfg$kegg_fn()
        k447_note("KEGG map00380", sprintf("%d compounds; release line: %s", length(k$compounds), k$release))
        k447_note("metabolites: counted features matched to the import table", sum(!is.na(mt$index)), "INFO", sprintf("of %d", nrow(d)))
        # a row by name says measured or not and significant or not (as declared); the split by direction is given for the pathway rows only
        row <- function(label, sel, split = TRUE) data.frame(row = label, measured = sum(sel), sig_bh = sum(sel & d$padj < K447$alpha),
            sig_up = if (split) sum(sel & d$padj < K447$alpha & d$effect > 0) else NA_integer_, sig_down = if (split) sum(sel & d$padj < K447$alpha & d$effect < 0) else NA_integer_,
            stringsAsFactors = FALSE)
        add("q1_tryptophan", row("kegg_map00380", !is.na(kegg_id) & kegg_id %in% k$compounds))
        add("q1_tryptophan", row("with_a_kegg_compound_id", !is.na(kegg_id) & grepl("^C[0-9]{5}$", kegg_id)))
        for (n in names(K447_TRYPTOPHAN)) add("q1_tryptophan", row(n, grepl(K447_TRYPTOPHAN[[n]], d$id, ignore.case = TRUE), split = FALSE))
    })

    # --- question 2: the per-omic grid and the decision of the protein view ---------------------------------------------------------------
    k447_stage("q2_grid", function() {
        nd <- posthoc$set[posthoc$expected == "nondirectional"]
        met <- list()
        for (v in c("protein", "rna")) for (src in names(S$da[[v]])) {
            cell <- k447_cell(S$da[[v]][[src]], S$mem[[v]][[src]]$sets)
            if (is.null(cell)) next
            cell$key <- k347_term_key(cell$set)
            fs <- stats::aggregate(data.frame(sets = rep(1L, nrow(cell)), sig = as.integer(!is.na(cell$p_adj) & cell$p_adj < K447$alpha)),
                by = list(source = cell$source, method = cell$method, list = cell$list), FUN = sum)
            add("q2_family", data.frame(view = v, da_source = src, source = fs$source, method = fs$method, list = fs$list, family = as.integer(fs$sets),
                sets_below_0_05 = as.integer(fs$sig), stringsAsFactors = FALSE))
            for (i in seq_len(nrow(gene_sets))) {
                rows <- cell[!is.na(cell$key) & cell$key == gene_sets$term_key[[i]], , drop = FALSE]
                expected <- gene_sets$expected[[i]]; expected_ph <- if (gene_sets$set[[i]] %in% nd) "nondirectional" else expected
                if (nrow(rows)) add("q2_grid", data.frame(view = v, da_source = src, method = rows$method, list = rows$list, set = gene_sets$term_key[[i]],
                    role = gene_sets$role[[i]], expected = expected, members = rows$members, family = rows$family, statistic = rows$statistic,
                    direction = rows$direction, p = rows$p, p_adj = rows$p_adj, stringsAsFactors = FALSE))
                for (m in c("ora", "gsea", "camera")) {
                    r <- rows[rows$method == m, , drop = FALSE]
                    sig <- r[!is.na(r$p_adj) & r$p_adj < K447$alpha & !is.na(r$direction), , drop = FALSE]
                    opposite <- if (expected %in% c("up", "down")) any(sig$direction == setdiff(c("up", "down"), expected)) else NA
                    met[[length(met) + 1L]] <- data.frame(view = v, da_source = src, method = m, set = gene_sets$term_key[[i]], role = gene_sets$role[[i]],
                        expected = expected, expected_posthoc = expected_ph, scored = gene_sets$set[[i]] %in% scored_in(v), testable = nrow(r) > 0L,
                        met = k447_met(r, expected), met_posthoc = k447_met(r, expected_ph), significant_opposite = opposite,
                        any_significant = nrow(sig) > 0L, stringsAsFactors = FALSE)
                }
            }
        }
        S$met <- do.call(rbind, met)
        add("q2_met", S$met)
    })
    k447_stage("q2_decision", function() {
        m <- S$met[S$met$scored & S$met$role == "target", , drop = FALSE]
        n_met <- function(v, src, method, col = "met") sum(m[[col]][m$view == v & m$da_source == src & m$method == method] %in% TRUE)
        for (col in c("met", "met_posthoc")) {
            d <- k447_decision(n_met("protein", "d_auth", "gsea", col), n_met("protein", "d_std", "gsea", col), n_met("protein", "d_pkg", "gsea", col),
                n_met("protein", "d_auth", "ora", col))
            add("q2_decision", cbind(data.frame(view = "protein", scoring = if (col == "met") "pre_registered" else "posthoc_h9",
                scored_targets = length(scored_in("protein")), stringsAsFactors = FALSE), d))
        }
        for (v in c("protein", "rna")) for (src in names(S$da[[v]])) for (method in c("ora", "gsea", "camera"))
            add("q2_counts", data.frame(view = v, da_source = src, method = method, scored_targets = length(scored_in(v)),
                met = n_met(v, src, method), met_posthoc = n_met(v, src, method, "met_posthoc"), stringsAsFactors = FALSE))
    })

    # --- question 4: parity with the authors' own results ----------------------------------------------------------------------------------
    k447_stage("q4_parity", function() {
        s <- S$samples; bio <- S$their$bio; pv <- S$their$pv; cov <- S$their$cov
        sh <- readxl::excel_sheets(cfg$mmc2)
        s1a <- as.data.frame(readxl::read_excel(cfg$mmc2, sheet = grep("^A ", sh)[[1L]], guess_max = 20000))
        s1b <- as.data.frame(readxl::read_excel(cfg$mmc2, sheet = grep("^B ", sh)[[1L]], guess_max = 1000))
        col <- function(x, pat) { i <- grep(pat, names(x)); if (length(i) != 1L) stop("a workbook column was not found exactly once"); suppressWarnings(as.numeric(x[[i]])) }
        s1a <- data.frame(id = as.integer(col(s1a, "^biomolecule_id$")), p = col(s1a, "^p_value_HFD$"), q = col(s1a, "^q_value_HFD$"))
        s1b <- data.frame(id = as.integer(col(s1b, "^biomolecule_id$")), en = col(s1b, "^Elastic_Net"))
        k447_note("Table S1", sprintf("A: %d rows; B: %d rows", nrow(s1a), nrow(s1b)))
        icu <- pv[pv$comparison == "ICU", , drop = FALSE]
        S$parity <- list()
        for (o in c("protein", "rna", "lipid", "metabolite")) {
            ome <- S$their$omes[[o]]; ours <- S$pkg[[o]]$da
            bid <- as.integer(rownames(ome$M))
            nm <- bio$standardized_name[match(bid, bio$biomolecule_id)]
            tid <- if (o == "protein") k447_first_accession(nm) else nm
            mt <- k447_match(ours$id, tid)
            add("q4_matching", data.frame(omic = o, ours = nrow(ours), theirs = length(tid), theirs_with_identifier = sum(!is.na(tid)),
                matched = sum(!is.na(mt$index)), matched_exactly = sum(mt$how %in% "exact"), matched_on_key = sum(mt$how %in% "key"),
                share_of_ours = mean(!is.na(mt$index)), share_of_theirs = sum(!is.na(mt$index)) / length(tid),
                below_90_percent_of_theirs = sum(!is.na(mt$index)) / length(tid) < 0.9, stringsAsFactors = FALSE))
            r1 <- k447_refit_icu(ome, cov); st <- icu[match(bid, icu$biomolecule_id), , drop = FALSE]
            rep1 <- k447_reproduced(r1$F, st$effect_size, "rel")
            r4 <- k447_refit_hfd(ome, cov); pub <- s1a[match(bid, s1a$id), , drop = FALSE]
            rep4 <- k447_reproduced(r4$p, pub$p, "log10")
            tp <- if (!is.null(S$their_patients[[o]])) S$their_patients[[o]] else k447_their_patients(ome, s$sample_id)
            r3 <- k447_ols(tp$M, S$X0, "icu")
            add("q4_reproduction", data.frame(omic = o, comparison = c("T1_stored_icu", "T4_published_hfd"), measure = c("F_within_1_percent", "log10_p_within_0_01"),
                features = c(rep1[["n"]], rep4[["n"]]), within = c(rep1[["within"]], rep4[["within"]]), share = c(rep1[["share"]], rep4[["share"]]),
                reproduced = c(isTRUE(rep1[["share"]] >= 0.95), isTRUE(rep4[["share"]] >= 0.95)),
                rows_used = c(stats::median(r1$n, na.rm = TRUE), stats::median(r4$n, na.rm = TRUE)), our_patients_present = tp$present, stringsAsFactors = FALSE))
            theirs <- list(
                T1_stored_icu = list(effect = r1$est, stat = sign(r1$est) * sqrt(st$effect_size), p = st$p_value,
                    calls = list(stored_q_all_omes = st$q_value < K447$alpha, bh_within_omic = k447_bh(st$p_value) < K447$alpha)),
                T4_published_hfd = list(effect = r4$severity_t, stat = r4$severity_t, p = pub$p,
                    calls = list(published_q_all_omes = pub$q < K447$alpha, bh_within_omic = k447_bh(pub$p) < K447$alpha)),
                T3_their_data_our_design = list(effect = r3$est, stat = r3$t, p = r3$p, calls = list(bh_within_omic = k447_bh(r3$p) < K447$alpha)))
            S$parity[[o]] <- list(bid = bid, tid = tid, match = mt, r1 = r1, r4 = r4, stored = st)
            keep <- !is.na(mt$index)
            our_calls <- list(bh = ours$padj < K447$alpha, app_call = ours$called)
            for (cn in names(theirs)) {
                t <- theirs[[cn]]; j <- mt$index[keep]
                ok <- is.finite(t$p[j]) & is.finite(t$effect[j])
                o2 <- ours[keep, , drop = FALSE][ok, , drop = FALSE]; j <- j[ok]
                sp <- k447_spearman(o2$effect, t$effect[j])
                ct <- k447_cat(o2$id, o2$p, o2$stat, t$p[j], t$stat[j])
                if (nrow(ct)) add("q4_cat", cbind(data.frame(omic = o, comparison = cn, matched = nrow(o2), stringsAsFactors = FALSE), ct))
                for (tc in names(t$calls)) for (oc in names(our_calls)) {
                    theirs_call <- t$calls[[tc]][j] %in% TRUE; ours_call <- our_calls[[oc]][keep][ok] %in% TRUE
                    both <- theirs_call & ours_call
                    agree <- sum(sign(o2$effect[both]) == sign(t$effect[j][both]))
                    ci <- k447_exact(agree, sum(both))
                    add("q4_effect", data.frame(omic = o, comparison = cn, their_call = tc, our_call = oc, matched = nrow(o2), spearman = sp[["rho"]],
                        spearman_lo = sp[["lo"]], spearman_hi = sp[["hi"]], band = k447_band(sp[["rho"]]), both_call = sum(both), same_sign = agree,
                        same_sign_share = if (sum(both)) agree / sum(both) else NA_real_, same_sign_lo = ci[[1L]], same_sign_hi = ci[[2L]],
                        directions_agree = if (sum(both)) agree / sum(both) >= 0.95 else NA, stringsAsFactors = FALSE))
                    add("q4_overlap", cbind(data.frame(omic = o, comparison = cn, their_call = tc, our_call = oc, matched = nrow(o2), stringsAsFactors = FALSE),
                        k447_overlap(ours_call, theirs_call)))
                }
            }
            # the 219 features of Table S1B that belong to this omic
            top <- s1b[s1b$id %in% bid, , drop = FALSE]
            at_their <- match(top$id, bid); at_ours <- match(at_their, mt$index)
            sev <- sign(r4$severity_t[at_their]); en <- ifelse(is.na(top$en) | top$en == 0, NA_real_, -sign(top$en))
            osign <- sign(ours$effect[at_ours]); osig <- ours$padj[at_ours] < K447$alpha
            add("q4_top219", data.frame(omic = o, listed = nrow(top), matched_in_ours = sum(!is.na(at_ours)), significant_in_ours = sum(osig %in% TRUE),
                direction_refit_defined = sum(!is.na(at_ours) & !is.na(sev)), same_direction_refit = sum(osign == sev, na.rm = TRUE),
                significant_same_direction_refit = sum(osig %in% TRUE & osign == sev, na.rm = TRUE),
                direction_elastic_net_defined = sum(!is.na(at_ours) & !is.na(en)), same_direction_elastic_net = sum(osign == en, na.rm = TRUE), stringsAsFactors = FALSE))
        }
        k447_note("Table S1B features found in the four omics compared", sum(tables$q4_top219$listed), "INFO", sprintf("of %d listed", nrow(s1b)))
    })
    k447_stage("q4_named", function() {
        bio <- S$their$bio
        named_row <- function(group, listed, their_hit, our_hit, o) {
            P <- S$parity[[o]]; ours <- S$pkg[[o]]$da
            ti <- their_hit[!is.na(their_hit)]; oi <- our_hit[!is.na(our_hit)]
            both <- !is.na(their_hit) & !is.na(our_hit)
            tsign <- sign(P$r1$est[their_hit[both]]); osign <- sign(ours$effect[our_hit[both]])
            data.frame(group = group, listed = listed, measured_theirs = length(ti), measured_ours = length(oi), measured_both = sum(both),
                significant_theirs = sum(P$stored$q_value[ti] < K447$alpha, na.rm = TRUE), significant_ours = sum(ours$padj[oi] < K447$alpha),
                same_direction = sum(tsign == osign, na.rm = TRUE),
                significant_both_same_direction = sum(P$stored$q_value[their_hit[both]] < K447$alpha & ours$padj[our_hit[both]] < K447$alpha & tsign == osign, na.rm = TRUE),
                stringsAsFactors = FALSE)
        }
        acc <- unique(c(S$parity$protein$tid, S$pkg$protein$da$id)); acc <- acc[!is.na(acc)]
        sym <- cfg$symbols_fn(acc)
        k447_note("protein accessions given a gene symbol", sum(!is.na(sym[acc])), "INFO", sprintf("of %d", length(acc)))
        want <- K447_NAMED$named_proteins
        add("q4_named", named_row("named_proteins", length(want), match(want, sym[S$parity$protein$tid]), match(want, sym[S$pkg$protein$da$id]), "protein"))
        want <- K447_NAMED$named_transcripts
        add("q4_named", named_row("named_transcripts", length(want), match(want, S$parity$rna$tid), match(want, S$pkg$rna$da$id), "rna"))
        first <- function(pat, x) { i <- grep(pat, x, ignore.case = TRUE); if (length(i)) i[[1L]] else NA_integer_ }
        add("q4_named", named_row("named_metabolites", length(K447_NAMED_METAB), vapply(K447_NAMED_METAB, first, integer(1), x = S$parity$metabolite$tid),
            vapply(K447_NAMED_METAB, first, integer(1), x = S$pkg$metabolite$da$id), "metabolite"))
        cit <- grepl("citric|citrate", bio$standardized_name, ignore.case = TRUE)
        k447_note("citrate: names in their database by platform", sprintf("discovery kept %d, targeted kept %d", sum(cit & bio$omics_id == 3L & bio$keep == "1"), sum(cit & bio$omics_id == 4L & bio$keep == "1")))
        # how many named proteins are members of a pre-registered protein target (questions 2 and 4 are not independent)
        tg <- targets$term_key[targets$role == "target" & grepl("protein", targets$view)]
        members <- unique(unlist(lapply(S$mem$protein, function(m) lapply(tg, function(k) { h <- k447_find_set(m, k); if (is.null(h)) character() else h$genes }))))
        named_acc <- names(sym)[sym %in% K447_NAMED$named_proteins]
        k447_note("named proteins that are members of a pre-registered protein target", length(unique(sym[intersect(named_acc, members)])), "INFO",
            sprintf("of %d named proteins measured on either side", length(unique(sym[named_acc]))))
        # the three lipid classes: share of members higher in ICU on each side
        lc <- S$their$meta[S$their$meta$type == "Lipid Class", , drop = FALSE]
        their_class <- tolower(lc$value[match(S$parity$lipid$bid, lc$biomolecule_id)])
        ours <- S$pkg$lipid$da
        our_class <- tolower(as.character(S$lipid[["Lipid.Class"]])[k447_match(ours$id, as.character(S$lipid[[1L]]))$index])
        for (cl in names(K447_CLASSES)) {
            ti <- which(their_class == K447_CLASSES[[cl]]); oi <- which(our_class == K447_CLASSES[[cl]])
            te <- S$parity$lipid$r1$est[ti]; tq <- S$parity$lipid$stored$q_value[ti]
            add("q4_classes", data.frame(class = cl, side = c("theirs_T1", "ours"), members = c(length(ti), length(oi)),
                share_higher_in_icu = c(if (length(ti)) mean(te > 0, na.rm = TRUE) else NA_real_, if (length(oi)) mean(ours$effect[oi] > 0) else NA_real_),
                significant_higher = c(sum(tq < K447$alpha & te > 0, na.rm = TRUE), sum(ours$padj[oi] < K447$alpha & ours$effect[oi] > 0)),
                significant_lower = c(sum(tq < K447$alpha & te < 0, na.rm = TRUE), sum(ours$padj[oi] < K447$alpha & ours$effect[oi] < 0)), stringsAsFactors = FALSE))
        }
    })
    k447_stage("q4_pathways", function() {
        tk <- new.env(); sys.source(cfg$toolkit, envir = tk)
        mv <- S$their$meta[S$their$meta$type %in% c("GO_biological_process", "Larger_class", "Lipid Class") & !is.na(S$their$meta$value) & nzchar(S$their$meta$value), , drop = FALSE]
        ref <- tk$make_reference_sets(mv$value, mv$biomolecule_id)
        k447_add_terms(names(ref))
        k447_note("their reference sets (GO biological process and classes)", length(ref))
        icu <- S$their$pv[S$their$pv$comparison == "ICU", , drop = FALSE]
        sign_of <- rep(NA_real_, nrow(icu))
        for (o in names(S$their$omes)) {
            r <- if (!is.null(S$parity[[o]])) S$parity[[o]]$r1 else k447_refit_icu(S$their$omes[[o]], S$their$cov)
            sign_of[match(as.integer(rownames(S$their$omes[[o]]$M)), icu$biomolecule_id)] <- sign(r$est)
        }
        sig <- !is.na(icu$q_value) & icu$q_value < K447$alpha
        their <- list(up = icu$biomolecule_id[sig & sign_of %in% 1], down = icu$biomolecule_id[sig & sign_of %in% -1])
        matched <- integer(); ours <- list(up = integer(), down = integer())
        for (o in c("protein", "rna", "lipid", "metabolite")) {
            P <- S$parity[[o]]; d <- S$pkg[[o]]$da; keep <- !is.na(P$match$index)
            b <- P$bid[P$match$index[keep]]; matched <- c(matched, b)
            ours$up <- c(ours$up, b[d$padj[keep] < K447$alpha & d$effect[keep] > 0]); ours$down <- c(ours$down, b[d$padj[keep] < K447$alpha & d$effect[keep] < 0])
        }
        run <- function(set, background) {
            e <- tk$enrichment(set, ref, background)
            e <- e[, c("reference", "pvalue", "fdr_pvalue", "n_subset", "n_total")]
            e[!is.na(e$n_total) & e$n_total >= 2, , drop = FALSE]
        }
        res <- list()
        for (dir in c("up", "down")) {
            res[[paste0("theirs_own_background.", dir)]] <- run(their[[dir]], icu$biomolecule_id)
            res[[paste0("theirs_matched.", dir)]] <- run(intersect(their[[dir]], matched), matched)
            res[[paste0("ours_matched.", dir)]] <- run(ours[[dir]], matched)
        }
        sig_terms <- lapply(res, function(e) e$reference[!is.na(e$fdr_pvalue) & e$fdr_pvalue < K447$alpha])
        for (dir in c("up", "down")) {
            a <- sig_terms[[paste0("theirs_matched.", dir)]]; b <- sig_terms[[paste0("ours_matched.", dir)]]; f <- sig_terms[[paste0("theirs_own_background.", dir)]]
            w <- k447_wilson(length(intersect(a, b)), length(a))
            add("q4_pathways", data.frame(direction = dir, list_theirs_own_background = length(their[[dir]]), list_theirs_matched = length(intersect(their[[dir]], matched)),
                list_ours_matched = length(ours[[dir]]), terms_theirs_own_background = length(f), terms_theirs_matched = length(a), terms_ours_matched = length(b),
                terms_both = length(intersect(a, b)), jaccard = if (length(union(a, b))) length(intersect(a, b)) / length(union(a, b)) else NA_real_,
                theirs_found_by_ours = if (length(a)) length(intersect(a, b)) / length(a) else NA_real_, theirs_lo = w[[1L]], theirs_hi = w[[2L]], stringsAsFactors = FALSE))
        }
        # the terms the paper names: Figure 2E/2F (among the 219) and Table S2 G and H at FDR < 0.05
        sh <- readxl::excel_sheets(cfg$mmc3)
        s2 <- function(letter) { x <- as.data.frame(readxl::read_excel(cfg$mmc3, sheet = grep(paste0("^", letter, " "), sh)[[1L]], guess_max = 20000))
            f <- suppressWarnings(as.numeric(x[["fdr_pvalue"]])); as.character(x[["term"]])[!is.na(f) & f < K447$alpha] }
        strip <- function(x) tolower(trimws(sub("\\s*\\[GO:[0-9]+\\]$", "", x)))
        fig <- lapply(K447_FIG2, function(p) names(ref)[strip(names(ref)) %in% tolower(p)])
        named <- list(fig2_higher = list(terms = fig$fig2_higher, dir = "up"), fig2_lower = list(terms = fig$fig2_lower, dir = "down"),
            s2_G_higher = list(terms = s2("G"), dir = "up"), s2_H_lower = list(terms = s2("H"), dir = "down"))
        for (n in names(named)) {
            terms <- named[[n]]$terms; dir <- named[[n]]$dir
            k447_add_terms(terms)
            k447_note(paste0("named terms: ", n), length(terms))
            for (side in c("theirs_own_background", "theirs_matched", "ours_matched")) {
                e <- res[[paste0(side, ".", dir)]]; at <- match(terms, e$reference)
                if (length(terms)) add("q4_named_terms", data.frame(group = n, side = side, direction = dir, term = terms, in_list = e$n_subset[at], in_background = e$n_total[at],
                    p = e$pvalue[at], fdr = e$fdr_pvalue[at], stringsAsFactors = FALSE))
            }
        }
    })

    # --- question 3: the existing permuted and real fits, size by size ---------------------------------------------------------------------
    k447_stage("q3_existing_fits", function() {
        # <assoc_dir>/<series>/<run id>/<unit>-association.tsv; a unit present in two runs of a series is read from the later run
        files <- list.files(cfg$assoc_dir, "-association\\.tsv$", recursive = TRUE, full.names = TRUE)
        if (!length(files)) stop("no association table of an existing fit was found")
        fits <- do.call(rbind, lapply(files, function(f) {
            unit <- sub("-association\\.tsv$", "", basename(f)); run <- suppressWarnings(as.numeric(basename(dirname(f)))); series <- basename(dirname(dirname(f)))
            kind <- if (grepl("^intcurve-n[0-9]+-[0-9]+$", unit)) "real" else if (grepl("^intnull(-n[0-9]+)?-[0-9]+$", unit)) "permuted" else if (unit == "full-int") "real_full" else NA_character_
            if (is.na(kind) || is.na(run) || !series %in% c("kit428", "kit442")) return(NULL)
            n <- if (kind == "real_full") 50L else if (grepl("-n[0-9]+-", unit)) as.integer(sub("^.*-n([0-9]+)-.*$", "\\1", unit)) else 20L
            a <- k347_read_tsv(f)
            if (!all(c("r2_percent", "p_adjusted") %in% names(a)) || !nrow(a) || all(is.na(a$r2_percent))) return(NULL)
            data.frame(series = series, run = run, fit = kind, per_group = n, index = as.integer(sub("^.*-([0-9]+)$", "\\1", sub("^full-int$", "full-int-1", unit))), factors = nrow(a),
                largest_r2_percent = max(a$r2_percent, na.rm = TRUE), smallest_p_adjusted = if (all(is.na(a$p_adjusted))) NA_real_ else min(a$p_adjusted, na.rm = TRUE),
                factors_below_0_05 = sum(a$p_adjusted < K447$alpha, na.rm = TRUE), stringsAsFactors = FALSE)
        }))
        if (is.null(fits)) stop("no association table of a known unit was read")
        k447_note("existing fits: association tables read", nrow(fits), "INFO", sprintf("%d files found", length(files)))
        fits <- fits[order(-fits$run), , drop = FALSE]; dup <- duplicated(paste(fits$series, fits$fit, fits$per_group, fits$index))
        k447_note("existing fits: units present in two runs of a series (the later run kept)", sum(dup))
        fits <- fits[!dup, , drop = FALSE]; fits <- fits[order(fits$series, fits$per_group, fits$fit, fits$index), , drop = FALSE]
        for (se in unique(fits$series)) k447_note(paste0("existing fits of the series ", se), sprintf("permuted %d, real %d", sum(fits$series == se & fits$fit == "permuted"), sum(fits$series == se & fits$fit != "permuted")))
        add("q3_fits", fits)
        for (se in unique(fits$series)) for (n in sort(unique(fits$per_group[fits$series == se]))) {
            perm <- fits[fits$series == se & fits$per_group == n & fits$fit == "permuted", , drop = FALSE]; real <- fits[fits$series == se & fits$per_group == n & fits$fit != "permuted", , drop = FALSE]
            for (part in list(perm, real)) if (nrow(part)) add("q3_sizes", data.frame(series = se, per_group = n, fit = part$fit[[1L]], fits = nrow(part),
                median_largest_r2 = stats::median(part$largest_r2_percent), min_largest_r2 = min(part$largest_r2_percent), max_largest_r2 = max(part$largest_r2_percent),
                median_smallest_p_adjusted = stats::median(part$smallest_p_adjusted, na.rm = TRUE), fits_with_a_factor_below_0_05 = sum(part$factors_below_0_05 > 0L),
                real_above_permuted_max = if (part$fit[[1L]] != "permuted" && nrow(perm)) sum(part$largest_r2_percent > max(perm$largest_r2_percent)) else NA_integer_,
                stringsAsFactors = FALSE))
        }
    })

    tables
}
