# KIT-295: the scorer's plan file, written by the runner (plan-format.md of kit-295-scorer), and the job-level scorer call.
# Option class by route x option (KIT-295 6.1), the plan rows, the key remap, the truth files and `k295ScoreJob`.

#' `none`, `correcting` or `w_in_model` (6.1): the legacy cells of classic proteomics, of lipidomics and of metabolomics, and
#' the limpa correction, correct the matrix; the designs and limpa covariates keep W in the model; every transcriptomics
#' option but `none` keeps the data uncorrected with W in the model.
k295OptionClass <- function(route, option) {
    if (identical(option, "none")) return("none")
    if (identical(option, "batch_in_model")) return("batch_in_model")      # KIT-317 SC-7: the batch is a term of the test model, no W; groups_all_features_batch keeps W (w_in_model, below)
    if (route %in% c("trx_screen")) return("w_in_model")
    if (identical(option, "legacy_correction")) return("correcting")
    if (option %in% c("legacy_automatic", "legacy_manual")) return("correcting")
    "w_in_model"
}

#' KIT-295 restart rule R1: the unit of each exemplar whose PCA sample scores the third run exports (the lowest-seed unit of a multi-unit
#' exemplar: `lipid_full-sp1` has seed 165900, SEQC's first site by the alphabet, R4), for the options `none` and `groups_all_features`, design A, normalisation
#' variant N1, and not on DIA with limpa (its PCA is in the supplement).
K295_PCA_EXPORT_UNITS <- c(p15 = "p15-full", tmt = "R0-full", seqc = "seqc-AGR", quartet_bal = "qbal", A15 = "A15", lipid_full = "lipid_full-sp1")
K295_PCA_EXPORT_OPTIONS <- c("none", "groups_all_features")
k295PcaExport <- function(set, unit, route, option, variant = "N1", design = "A") {
    isTRUE(set %in% names(K295_PCA_EXPORT_UNITS) && identical(unname(K295_PCA_EXPORT_UNITS[set]), unit) && !identical(route, "prot_dia_limpa") &&
           option %in% K295_PCA_EXPORT_OPTIONS && identical(variant, "N1") && identical(design, "A"))
}

#' KIT-435 (accuracy figure, main Figure 4): which cells of a request export their per-feature rows. Active only in a request that sets `K295_FEATURE_EXPORT=1`
#' (the earlier requests and every other use of this writer are unchanged). The default table (VAL-821, VAL-832) is `none` for every set and route except
#' p15 on `prot_dia_limpa` (`groups_all_features`); the second mark is the batch-in-model cell where the study declares a technical batch (VAL-996, VAL-586):
#' R0 (plex) and tmt_tech (mixture), not p15, Cox or IonStar (no batch column) and not SEQC (owner D-Q1: the library index is not a known batch).
#' Value: "FALSE", "TRUE" (every tested feature), "truth_only" (SEQC: the ERCC rows only, the other features are counted) or "aggregate" (Cox: counts in bins,
#' VAL-47). Variant N1 only; design A for the default cells and design BD for `batch_in_model`; the `none` cell of design BD is the baseline and is not exported.
K435_EXPORT_CELLS <- data.frame(
    set = c("p15", "p15", "p15", "cox", "ion1", "tmt", "tmt", "tmt_tech", "tmt_tech", "seqc"),
    unit = c("p15-full", "p15-full", "p15-full", "cox-full", "ion1-full", "R0-full", "R0-full", "tmt_tech-full", "tmt_tech-full", "^seqc-"),
    route = c("prot_dia", "prot_dia_limpa", "prot_dia_limpa", "prot_lfq", "prot_lfq_fragpipe", "prot_tmt", "prot_tmt", "prot_tmt", "prot_tmt", "trx_screen"),
    option = c("none", "none", "groups_all_features", "none", "none", "none", "batch_in_model", "none", "batch_in_model", "none"),
    design = c("A", "A", "A", "A", "A", "A", "BD", "A", "BD", "A"),
    mode = c("TRUE", "TRUE", "TRUE", "aggregate", "TRUE", "TRUE", "TRUE", "TRUE", "TRUE", "truth_only"),
    stringsAsFactors = FALSE)
k295FeatureExport <- function(set, unit, route, option, variant = "N1", design = "A") {
    if (!identical(Sys.getenv("K295_FEATURE_EXPORT"), "1") || !identical(variant, "N1")) return("FALSE")
    t <- K435_EXPORT_CELLS
    unit_hit <- vapply(t$unit, function(u) if (startsWith(u, "^")) grepl(u, unit) else identical(u, unit), logical(1), USE.NAMES = FALSE)
    hit <- t$set == set & t$route == route & t$option == option & t$design == design & unit_hit
    if (any(hit)) t$mode[hit][[1L]] else "FALSE"
}

#' The plan check of KIT-435 (test 4): the rows that carry the flag are exactly the cells of `K435_EXPORT_CELLS`, nothing else. Returns the offending rows
#' (a data frame with `run` and `problem`; zero rows is a pass). Only the cells of the table are listed, so a restricted set (Quartet, Schurch, KC, COVID, lipid,
#' metabolomics) carrying the flag is a "flag outside the export cells" row.
k295FeatureExportCheck <- function(plan) {
    flag <- if ("export_features" %in% names(plan)) plan$export_features else rep("FALSE", nrow(plan))
    variant <- if ("variant" %in% names(plan)) ifelse(nzchar(plan$variant), plan$variant, "N1") else rep("N1", nrow(plan))
    design <- if ("design" %in% names(plan)) ifelse(nzchar(plan$design), plan$design, "A") else rep("A", nrow(plan))
    want <- vapply(seq_len(nrow(plan)), function(i) {
        old <- Sys.getenv("K295_FEATURE_EXPORT", unset = NA); on.exit(if (is.na(old)) Sys.unsetenv("K295_FEATURE_EXPORT") else Sys.setenv(K295_FEATURE_EXPORT = old))
        Sys.setenv(K295_FEATURE_EXPORT = "1")
        k295FeatureExport(plan$set[[i]], plan$unit[[i]], plan$route[[i]], plan$option[[i]], variant[[i]], design[[i]])
    }, "")
    bad <- flag != want
    data.frame(run = plan$run[bad], problem = ifelse(flag[bad] != "FALSE" & want[bad] == "FALSE", "flag outside the export cells",
               ifelse(flag[bad] == "FALSE", "export cell without the flag", "flag value differs from the table")), stringsAsFactors = FALSE)
}

#' KIT-435 D-01 (VAL-47, VAL-995 A1): every per-feature file leaves the job only encrypted to the laptop-only key, whatever its licence, by the KIT-282 scheme: a random
#' passphrase (AES-256-CBC, PBKDF2 200000 iterations, salt) for the files and the passphrase under RSA-OAEP (SHA-256) to the public key. The key is pinned by the SPKI sha256
#' of its public half (`expected_spki`, NULL in a test with its own key). Writes `<name>.enc`, `passphrase.rsa` and `feature-export-encrypted.tsv` (names, row counts, sizes and hashes;
#' no feature value) to `out_dir`, and refuses if a plain `feature-lfc-*.tsv` is in it. Returns the table.
k295EncryptFeatureFiles <- function(features_dir, out_dir, pubkey, expected_spki = NULL, openssl = "openssl") {
    fail <- function(msg) stop(structure(class = c("k435_encrypt_failed", "error", "condition"), list(message = msg, call = NULL)))
    fs <- list.files(features_dir, "^feature-lfc-.*[.]tsv$", full.names = TRUE)
    if (!length(fs)) return(invisible(NULL))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    run <- function(args, what) { st <- suppressWarnings(system2(openssl, args, stdout = FALSE, stderr = FALSE)); if (!identical(as.integer(st), 0L)) fail(paste("openssl", what, "failed")) }
    if (!file.exists(pubkey)) fail("the public key is not there")
    if (!is.null(expected_spki)) {
        der <- tempfile(fileext = ".der")
        run(c("pkey", "-pubin", "-in", shQuote(pubkey), "-outform", "DER", "-out", shQuote(der)), "pkey")
        fp <- digest::digest(file = der, algo = "sha256"); unlink(der)
        if (!identical(fp, expected_spki)) fail("the public key is not the laptop key")
    }
    pass <- tempfile("k435pass")
    on.exit({ if (file.exists(pass)) { writeBin(raw(64L), pass); unlink(pass) } }, add = TRUE)
    run(c("rand", "-out", shQuote(pass), "-hex", "32"), "rand")
    Sys.chmod(pass, "600")
    rows <- lapply(fs, function(f) {
        enc <- file.path(out_dir, paste0(basename(f), ".enc"))
        run(c("enc", "-aes-256-cbc", "-pbkdf2", "-iter", "200000", "-salt", "-pass", shQuote(paste0("file:", pass)), "-in", shQuote(f), "-out", shQuote(enc)), "enc")
        data.frame(file = basename(f), rows = max(0L, length(readLines(f, warn = FALSE)) - 1L), bytes_plain = file.size(f), sha256_plain = digest::digest(file = f, algo = "sha256"),
                   bytes_encrypted = file.size(enc), sha256_encrypted = digest::digest(file = enc, algo = "sha256"), stringsAsFactors = FALSE)
    })
    run(c("pkeyutl", "-encrypt", "-pubin", "-inkey", shQuote(pubkey), "-pkeyopt", "rsa_padding_mode:oaep", "-pkeyopt", "rsa_oaep_md:sha256", "-pkeyopt", "rsa_mgf1_md:sha256",
          "-in", shQuote(pass), "-out", shQuote(file.path(out_dir, "passphrase.rsa"))), "pkeyutl")
    tab <- do.call(rbind, rows)
    k295Write(tab, file.path(out_dir, "feature-export-encrypted.tsv"))
    if (length(list.files(out_dir, "^feature-lfc-.*[.]tsv$"))) fail("a plain per-feature file is in the output folder")
    invisible(tab)
}

k295PlanConfig <- function(path) {
    cfg <- utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "", check.names = FALSE)
    if ("active" %in% names(cfg)) cfg <- cfg[cfg$active != "FALSE", , drop = FALSE]    # one config line per alternative (p15 A or B)
    cfg
}

#' The config row of a unit (the first whose `unit_regex` matches), or NULL.
k295ConfigFor <- function(config, unit) {
    hit <- which(vapply(config$unit_regex, function(r) grepl(r, unit), logical(1)))
    if (length(hit)) config[hit[[1L]], , drop = FALSE] else NULL
}

#' Resolve a comma list of candidate design columns against the design file's columns; the types follow.
k295ResolveNuisance <- function(cands, types, design_cols) {
    cs <- if (nzchar(cands)) trimws(strsplit(cands, ",", fixed = TRUE)[[1L]]) else character()
    ts <- if (nzchar(types)) trimws(strsplit(types, ",", fixed = TRUE)[[1L]]) else character()
    keep <- cs %in% design_cols
    list(cols = cs[keep], types = ts[keep][seq_len(sum(keep))], missing = cs[!keep])
}

#' Is this unit a Schurch draw (`schurch-n6-d<k>`, the preparation's real unit id)? Its truth is the draw's hold-out gold standard.
k295IsSchurchDraw <- function(unit) grepl("^schurch-n6", unit)

#' Normalise the contrast labels of the private DA tables to the scorer's `A-B` form (the transcriptomics app labels them `A_vs_B`). The label is built
#' from the DECLARED group pair, not by string surgery: a label is rewritten only when it equals exactly `<g1>_vs_<g2>` or `<g2>_vs_<g1>` for a declared
#' pair (`pairs`: a list of c(g1, g2)); any other label containing `_vs_` is left unchanged and counted as ambiguous. The originals are kept as
#' `da-label-app.tsv`. Returns list(rewritten = tables rewritten, ambiguous = labels left unchanged).
k295LabelForms <- function(pairs) {
    one <- function(a, b) c(stats::setNames(paste0(a, "-", b), paste0(a, "_vs_", b)), stats::setNames(paste0(a, "-", b), paste0("group", a, "-group", b)))
    unlist(lapply(pairs, function(p) c(one(p[[1L]], p[[2L]]), one(p[[2L]], p[[1L]]))))
}

#' The normalised form of each label (the same declared-pair rule as `k295NormaliseContrastLabels`): a label naming no declared pair is returned unchanged.
k295NormaliseLabels <- function(labels, pairs) {
    forms <- k295LabelForms(pairs)
    hit <- as.character(labels) %in% names(forms)
    out <- as.character(labels)
    out[hit] <- unname(forms[out[hit]])
    out
}

k295NormaliseContrastLabels <- function(cells_dir, runs, pairs = list()) {
    forms <- k295LabelForms(pairs)
    n <- 0L; amb <- 0L
    for (run in runs) {
        p <- file.path(cells_dir, run, "da.tsv")
        if (!file.exists(p)) next
        tb <- utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, quote = "", na.strings = character())
        if (!"contrast" %in% names(tb)) next
        plain <- unique(unlist(lapply(pairs, function(p) c(paste0(p[[1L]], "-", p[[2L]]), paste0(p[[2L]], "-", p[[1L]])))))
        labs <- setdiff(unique(tb$contrast), plain)
        if (!length(labs)) next
        ok <- labs %in% names(forms)
        amb <- amb + sum(!ok)
        if (!any(ok)) next
        file.copy(p, file.path(cells_dir, run, "da-label-app.tsv"), overwrite = TRUE)
        hit <- tb$contrast %in% names(forms)
        tb$contrast[hit] <- unname(forms[tb$contrast[hit]])
        k295Write(tb, p)
        n <- n + 1L
    }
    list(rewritten = n, ambiguous = amb)
}

#' Join the cell specifications (one row per cell: run, unit, option, route, set, variant, design, induced) to the harness's results (`run`, `exit`): the
#' results do not carry the specification, so a plan built from them alone selects no cell.
k295JoinSpecs <- function(specs, results) {
    if (is.null(specs) || !nrow(specs)) return(NULL)
    specs$exit <- as.character(results$exit[match(specs$run, results$run)])
    specs
}

#' The declared level of a unit from the config's `level_rule` (`regex>>replacement` on the unit id; "" when it does not match): the units of
#' a level re-allocate or re-draw the same data (lipid_s0..s3, lipid_full, tl4_c0, tl4_c2, tl4_h, seqc, quartet_pairs, quartet_batch, schurch_n6).
k295LevelOf <- function(rule, unit) {
    if (is.null(rule) || !nzchar(rule)) return("")
    p <- strsplit(rule, ">>", fixed = TRUE)[[1L]]
    if (length(p) != 2L || !grepl(p[[1L]], unit)) return("")
    sub(p[[1L]], p[[2L]], unit)
}

#' The fold-change threshold the input ledger records for a cell (the `treat_lfc_cutoff` line of the record's `treat_ledger`); 0 when none.
k295TreatLfc <- function(record_path) {
    if (is.na(record_path) || !file.exists(record_path)) return("0")
    r <- tryCatch(jsonlite::read_json(record_path, simplifyVector = FALSE), error = function(e) NULL)
    led <- unlist(r$treat_ledger)
    m <- regmatches(led, regexpr("treat_lfc_cutoff +[^ ]+", led))
    if (length(m)) sub("treat_lfc_cutoff +", "", m[[1L]]) else "0"
}

#' One plan row per scored cell. `cells` has run, unit, option, route, set, variant, design, induced; `design_file_of(run)` and
#' `primary_of(run)` give each run's design file and primary groups; `config` is `plan-config.tsv`. R3-04: the row also carries
#' `n_samples`, `primary_contrast` (the app label of the declared primary pair, from `contrast_labels`), `display_assay`,
#' `bootstrap`, `seed` and `treat_lfc` (from `record_of(run)`). The declared primary groups of the config are checked against the
#' cell's own primary (`primary_ok`).
k295BuildPlan <- function(cells, config, design_file_of, primary_of, truth_dir = "", contrast_map = "", records_dir = NULL,
                          contrast_labels = NULL, truth_dir_of = NULL, controls_keys_of = NULL) {
    done <- if ("exit" %in% names(cells)) cells$exit %in% "completed" else rep(TRUE, nrow(cells))
    keep <- cells[!(cells$induced %in% c("failure", "refusal", "trace", "alone")) & done, , drop = FALSE]
    if (!nrow(keep)) return(NULL)
    rows <- lapply(seq_len(nrow(keep)), function(i) {
        r <- keep[i, , drop = FALSE]
        cf <- k295ConfigFor(config, r$unit)
        if (is.null(cf)) return(NULL)
        dfile <- design_file_of(r$run)
        dcols <- if (!is.na(dfile) && file.exists(dfile)) names(utils::read.delim(dfile, nrows = 1L, check.names = FALSE)) else character()
        nz <- k295ResolveNuisance(cf$nuisance_cols, cf$nuisance_types, dcols)
        bm <- if (nzchar(cf$batch_main) && cf$batch_main %in% nz$cols) cf$batch_main else ""
        rep_col <- if (nzchar(cf$rep_col) && cf$rep_col %in% dcols) cf$rep_col else ""
        none_run <- keep$run[keep$unit == r$unit & keep$option == "none" & keep$variant == r$variant & keep$design == r$design][1L]
        n_samples <- if (!is.na(dfile) && file.exists(dfile)) length(readLines(dfile)) - 1L else NA_integer_
        prim <- primary_of(r$run)
        declared <- if (nzchar(cf$primary_groups)) cf$primary_groups else prim
        pc <- ""
        if (is.data.frame(contrast_labels) && nrow(contrast_labels) && nzchar(declared)) {
            dg <- strsplit(declared, ",", fixed = TRUE)[[1L]]
            hit <- contrast_labels$app_label[contrast_labels$declared %in% c(paste(dg, collapse = "|"), paste(rev(dg), collapse = "|"))]
            if (length(hit)) pc <- hit[[1L]]
        }
        data.frame(run = r$run, set = r$set, unit = r$unit, option = r$option, route = r$route,
                   option_class = k295OptionClass(r$route, r$option), baseline_run = if (identical(r$option, "none")) r$run else none_run,
                   design_file = dfile, primary = declared, primary_ok = identical(declared, prim) || !nzchar(prim),
                   key_adapter = if (cf$key_adapter == "featureKey") "identity" else cf$key_adapter,
                   variant = if (r$variant == "N1") "" else r$variant, design = if (r$design == "A") "" else r$design,
                   level = k295LevelOf(cf$level_rule, r$unit),
                   band = cf$band, exemplar_candidate = cf$exemplar_candidate, n_samples = as.character(n_samples),
                   nuisance_cols = paste(nz$cols, collapse = ","), nuisance_types = paste(nz$types, collapse = ","),
                   nuisance_missing = paste(nz$missing, collapse = ","), batch_main = bm,
                   rep_col = rep_col, truth_dir = if (is.function(truth_dir_of)) truth_dir_of(r$unit) else truth_dir, truth_ids = cf$truth_ids, truth_modes = cf$truth_modes,
                   truth_frame_rules = k295FrameRules(r$set, r$option, cf$truth_ids, cf$truth_frame_rules), truth_complete_null = cf$truth_complete_null, contrast_map = contrast_map,
                   primary_contrast = pc, primary_file = file.path(dirname(dfile), "primary.txt"),
                   nuisance_readings = if ("nuisance_readings" %in% names(cf)) k295KeepReadings(cf$nuisance_readings, nz$cols) else "",
                   rep_from = if ("rep_from" %in% names(cf)) cf$rep_from else "", display_assay = cf$display_assay, bootstrap = cf$bootstrap, seed = cf$seed,
                   treat_lfc = k295TreatLfc(if (!is.null(records_dir)) file.path(records_dir, r$run, "record.json") else NA_character_),
                   pair_rule = cf$pair_rule, full_unit = cf$full_unit,
                   # KIT-317 (H-01 a, VAL-553): in every 0.9.2 supplied cell the controls are removed from the test, in every route
                   controls_untested = if (identical(r$option, "supplied_controls")) "TRUE" else "FALSE",
                   controls_tested_label = "FALSE",
                   linear_label = if (identical(cf$linear_label, "TRUE") || r$route == "prot_dia_limpa" || identical(r$design, "B")) "TRUE" else "FALSE",
                   sens_exact = cf$sens_exact,
                   # KIT-317 plan columns (scorer plan-format.md, "KIT-317 additions"): the controls the cell took out of the test, as truth keys;
                   # the null fold-change error summary (5.3) for every cell; the batch held in the test model; the split pair's parent id
                   supplied_controls_file = if (identical(r$option, "supplied_controls") && is.function(controls_keys_of)) controls_keys_of(r$run) else "",
                   null_error_summary = "TRUE",
                   batch_in_model = if (r$option %in% c("batch_in_model", "groups_all_features_batch")) "TRUE" else "FALSE",
                   split_pair = if (identical(cf$pair_rule, "split")) sub("[ab]$", "", r$unit) else "",
                   pca_export = if (k295PcaExport(r$set, r$unit, r$route, r$option, r$variant, r$design)) "TRUE" else "FALSE",      # restart rule R1
                   export_features = k295FeatureExport(r$set, r$unit, r$route, r$option, r$variant, r$design),      # KIT-435: "FALSE" unless the request sets K295_FEATURE_EXPORT=1
                   stringsAsFactors = FALSE)
    })
    rows <- Filter(Negate(is.null), rows)
    if (length(rows)) do.call(rbind, rows) else NULL
}

#' Job-level pairing (R3-04): `pair_group`, `pair_shared_file` (a TSV `unit_a, unit_b, shares`: TRUE where two units share a value of
#' `shared_col` in their design files) and `full_run` (a draw's same-option cell of the `full_unit`). Returns the plan with the
#' columns set and a data frame of safeguard rows (`UNPAIRED` for a pair group of fewer than two units, a draw without a full cell).
k295AddPairing <- function(plan, out_dir, shared_col = "batch") {
    plan$pair_group <- ""; plan$pair_shared_file <- ""; plan$full_run <- ""
    chk <- list()
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    key <- function(r) if (r$pair_rule == "split") sub("[ab]$", "", r$unit) else if (r$pair_rule == "level") r$level else ""
    pg <- vapply(seq_len(nrow(plan)), function(i) key(plan[i, , drop = FALSE]), "")
    plan$pair_group <- ifelse(nzchar(pg), paste0(plan$pair_rule, ":", pg), "")
    for (g in setdiff(unique(plan$pair_group), "")) {
        sel <- plan[plan$pair_group == g, , drop = FALSE]
        units <- unique(sel$unit)
        if (length(units) < 2L) { chk[[length(chk) + 1L]] <- data.frame(item = g, status = "UNPAIRED", detail = sprintf("%d unit", length(units))); next }
        vals <- lapply(units, function(u) {
            f <- sel$design_file[sel$unit == u][1L]
            d <- if (file.exists(f)) utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE) else NULL
            if (!is.null(d) && shared_col %in% names(d)) unique(as.character(d[[shared_col]])) else character()
        })
        prs <- utils::combn(length(units), 2L)
        shared <- data.frame(unit_a = units[prs[1L, ]], unit_b = units[prs[2L, ]],
                             shares = vapply(seq_len(ncol(prs)), function(k) length(intersect(vals[[prs[1L, k]]], vals[[prs[2L, k]]])) > 0L, logical(1)),
                             stringsAsFactors = FALSE)
        f <- file.path(out_dir, paste0("shared-", gsub("[^A-Za-z0-9_.-]", "_", g), ".tsv"))
        k295Write(shared, f)
        plan$pair_shared_file[plan$pair_group == g] <- f
        chk[[length(chk) + 1L]] <- data.frame(item = g, status = "paired", detail = sprintf("%d units, %d pairs, %d sharing", length(units), ncol(prs), sum(shared$shares)))
    }
    for (i in which(nzchar(plan$full_unit) & plan$unit != plan$full_unit)) {
        full <- plan$run[plan$unit == plan$full_unit[[i]] & plan$option == plan$option[[i]] & plan$variant == plan$variant[[i]] & plan$design == plan$design[[i]]]
        if (length(full)) plan$full_run[[i]] <- full[[1L]]
        else chk[[length(chk) + 1L]] <- data.frame(item = plan$run[[i]], status = "UNPAIRED", detail = "no full-design cell of the same option in the job")
    }
    list(plan = plan, check = if (length(chk)) do.call(rbind, chk) else data.frame(item = character(), status = character(), detail = character()))
}

#' Replace the DA's and the feature table's feature ids by the preparation's truth keys (private tables, in the job), keeping the
#' app's files as `*-app.tsv`. `key_of(ids)` returns a data frame (key, status). R3-10: only status `ok` keeps its key; an unmapped or
#' ambiguous id becomes `unmapped:<id>`, which can never equal a truth key. Returns the counts (tables, marked ids).
k295RemapKeys <- function(cells_dir, runs, key_of) {
    n <- 0L; marked <- 0L
    for (run in runs) {
        for (f in c("da.tsv", "features.tsv")) {
            p <- file.path(cells_dir, run, f)
            if (!file.exists(p) || file.exists(file.path(cells_dir, run, sub("[.]tsv$", "-app.tsv", f)))) next
            tb <- utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, quote = "", na.strings = character())
            file.copy(p, file.path(cells_dir, run, sub("[.]tsv$", "-app.tsv", f)))
            ids <- as.character(tb$feature_id)
            kk <- key_of(ids)
            ok <- as.character(kk$status) %in% "ok" & !is.na(kk$key) & nzchar(as.character(kk$key))
            tb$feature_id <- ifelse(ok, as.character(kk$key), paste0("unmapped:", ids))
            marked <- marked + sum(!ok)
            k295Write(tb, p)
            n <- n + 1L
        }
    }
    c(tables = n, marked = marked)
}

#' Write the scorer's truth files `<truth_dir>/<truth_id>/<contrast>.tsv` from a named list of tables (one per contrast); when a
#' species table (`key`, `species`) is given, the tables gain a `species` column (the frame of KIT-160 needs it).
k295WriteTruth <- function(tables, truth_dir, truth_id, species = NULL) {
    n <- 0L
    for (nm in names(tables)) {
        tb <- tables[[nm]]
        if (!is.data.frame(tb) || !"key" %in% names(tb)) next
        if (!is.null(species) && !"species" %in% names(tb)) tb$species <- species$species[match(tb$key, species$key)]
        k295Write(tb, file.path(truth_dir, truth_id, paste0(nm, ".tsv")))
        n <- n + 1L
    }
    n
}

#' The job-level scorer call (SC-10): `mode` is "score" (metrics and the set-level files) or "schema-check" (counts only).
k295ScoreJob <- function(plan, records_dir, cells_dir, out_dir, mode = "score", root = Sys.getenv("K295_ROOT"), truth_fn = NULL, key_fn = NULL, private_dir = NULL, features_dir = NULL) {
    sdir <- file.path(root, "docs/qa/workflow-execution/kit/kit-295/scorer")
    for (f in c("scorer-lib.R", "scorer-cell.R", "scorer-set.R")) source(file.path(sdir, f), local = FALSE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    if (identical(mode, "schema-check")) {
        pl <- if (is.data.frame(plan)) { tf <- tempfile(fileext = ".tsv"); utils::write.table(plan, tf, sep = "\t", quote = FALSE, row.names = FALSE); tf } else plan
        res <- scSchemaCheck(records_dir, cells_dir)
        res <- rbind(res, scPlanChecks(pl, records_dir, cells_dir, key_fn))
        scWriteTsv(res, file.path(out_dir, "scorer-schema-check.tsv"))
        return(invisible(res))
    }
    if (identical(mode, "sealed-score")) {   # P2-07: every measure is computed in a private folder; only counts leave the job
        priv <- if (is.null(private_dir)) file.path(tempdir(), "sealed-score") else private_dir
        unlink(priv, recursive = TRUE); dir.create(priv, recursive = TRUE, showWarnings = FALSE)
        res <- scScoreRuns(plan, records_dir, cells_dir, priv, truth_fn = truth_fn, key_fn = key_fn)
        k295SealedExport(priv, out_dir)
        return(invisible(res))
    }
    scScoreRuns(plan, records_dir, cells_dir, out_dir, truth_fn = truth_fn, key_fn = key_fn, features_dir = features_dir)
}

#' What a sealed-score run exports from its private folder: the count of metric rows per measure and status, the count of scorer errors, the
#' unpaired rows of the set layer (run and partner names only) and the row count of every set-level file. No metric value, no table of values.
k295SealedExport <- function(private_dir, out_dir) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    m <- utils::read.delim(file.path(private_dir, "metrics.tsv"), colClasses = "character", na.strings = character(), quote = "", check.names = FALSE)
    st <- sub(" *[(].*$", "", m$status)       # the status class without any parenthesised detail
    ct <- as.data.frame(table(measure = m$measure, status = st), stringsAsFactors = FALSE)
    ct <- ct[ct$Freq > 0L, , drop = FALSE]; names(ct)[names(ct) == "Freq"] <- "n_rows"
    k295Write(ct, file.path(out_dir, "sealed-counts.tsv"))
    k295Write(data.frame(runs = length(unique(m$run)), metric_rows = nrow(m), scorer_error_rows = sum(m$measure == "scorer_error"),
                         stringsAsFactors = FALSE), file.path(out_dir, "sealed-totals.tsv"))
    fl <- setdiff(list.files(private_dir, "[.]tsv$"), "metrics.tsv")
    nrows <- vapply(fl, function(f) max(0L, length(readLines(file.path(private_dir, f), warn = FALSE)) - 1L), 1L)
    k295Write(data.frame(file = fl, n_rows = unname(nrows), stringsAsFactors = FALSE), file.path(out_dir, "sealed-files.tsv"))
    up <- file.path(private_dir, "set-unpaired.tsv")
    if (file.exists(up)) file.copy(up, file.path(out_dir, "set-unpaired.tsv"), overwrite = TRUE)
    invisible(NULL)
}

#' The truth tables of the pinned ExFold table for the SEQC ERCC truth (R3-08): for each ERCC id and each contrast X-Y of the declared mixes
#' (A = Mix 1 only, B = Mix 2 only, C = 3:1 and D = 1:3 of Mix 1 : Mix 2), the expected log2 ratio of the mix concentrations; class `null`
#' where it is 0 (the ratio-1 subgroup is constant across all four) and `changed` otherwise. The table is read inside the job only.
k295ErccTruth <- function(exfold, contrasts = "A-B", ids = NULL) {   # P2-12: A-B only (the only ERCC contrast declared for the supplied controls and expected ratios)
    tab <- if (is.data.frame(exfold)) exfold else utils::read.delim(exfold, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
    idc <- grep("ERCC.*ID", names(tab), ignore.case = TRUE, value = TRUE)[[1L]]
    m1 <- grep("mix *1", names(tab), ignore.case = TRUE, value = TRUE); m1 <- m1[grepl("conc", m1, ignore.case = TRUE)][[1L]]
    m2 <- grep("mix *2", names(tab), ignore.case = TRUE, value = TRUE); m2 <- m2[grepl("conc", m2, ignore.case = TRUE)][[1L]]
    frac <- list(A = c(1, 0), B = c(0, 1), C = c(0.75, 0.25), D = c(0.25, 0.75))
    conc <- function(g) frac[[g]][[1L]] * as.numeric(tab[[m1]]) + frac[[g]][[2L]] * as.numeric(tab[[m2]])
    out <- lapply(contrasts, function(cn) {
        ends <- strsplit(cn, "-", fixed = TRUE)[[1L]]
        e <- log2(conc(ends[[1L]]) / conc(ends[[2L]]))
        data.frame(key = as.character(tab[[idc]]), class = ifelse(abs(e) < 1e-9, "null", "changed"), expected = e,
                   truth_status = "scored", reason = NA_character_, stringsAsFactors = FALSE)
    })
    out <- stats::setNames(out, contrasts)
    if (!is.null(ids)) out <- lapply(out, function(x) x[x$key %in% ids, , drop = FALSE])
    out
}

#' The scorer's truth files of one unit from a preparation's tables (R3-08), as a list of (id, contrast, table): one file per truth id
#' and contrast name, never every table under the first id. `n` is the ticket number; `unit` the unit id; `dataset` the unit's data set;
#' `holdout` the unit's hold-out gold standard (KIT-163 `gsHoldout`) for a Schurch draw; `ercc` the SEQC ERCC tables.
k295TruthItems <- function(n, tables, unit, dataset = NULL, holdout = NULL, ercc = NULL) {
    items <- list()
    add <- function(id, contrast, tb) if (is.data.frame(tb)) items[[length(items) + 1L]] <<- list(id = id, contrast = contrast, table = tb)
    nm <- names(tables)
    if (n %in% c(160L, 162L, 166L)) {
        id <- paste0("k", n)
        for (x in nm) add(id, x, tables[[x]])
    } else if (n == 161L) {
        for (x in nm) {
            p <- strsplit(x, ":", fixed = TRUE)[[1L]]
            if (length(p) != 3L || !identical(p[[1L]], dataset)) next
            id <- if (identical(dataset, "ion1") || identical(dataset, "ion0")) {
                if (p[[3L]] %in% c("share", "fold")) paste0("k161", p[[3L]]) else NULL
            } else "k161"
            if (!is.null(id)) add(id, p[[2L]], tables[[x]])
        }
    } else if (n == 165L) {
        add("k165", "B-A", tables[["null"]])
    } else if (n == 163L) {
        if (grepl("^q(bal|batch|pair)", unit)) for (x in c("D5-D6", "F7-D6", "M8-D6")) add("k163", x, tables[[x]])
        if (grepl("^seqc", unit)) {
            add("k163qpcr", "A-B", tables[["A-B"]])
            if (!is.null(ercc)) for (x in names(ercc)) add("k163ercc", x, ercc[[x]])
        }
        if (grepl("^schurch", unit)) add("k163", "Snf2-WT", if (grepl("n6", unit) && !is.null(holdout)) holdout else tables[["Snf2-WT"]])
    }
    items
}

#' Write the items of `k295TruthItems` under `<truth_dir>/<id>/<contrast>.tsv`; a species table adds the `species` column. Returns the count.
k295WriteTruthItems <- function(items, truth_dir, species = NULL) {
    for (it in items) {
        target <- file.path(truth_dir, it$id, paste0(it$contrast, ".tsv"))
        if (file.exists(target)) next      # a truth shared by the units of a job is written once (the first unit's file; per-unit truths have per-unit folders)
        tb <- it$table
        if (!is.null(species) && !"species" %in% names(tb) && "key" %in% names(tb)) tb$species <- species$species[match(tb$key, species$key)]
        k295Write(tb, target)
    }
    length(items)
}


#' Resolve control names (the table's spelling) to the data's EXACT identifiers, one-to-one and case-insensitively: a name matching no identifier, or
#' more than one identifier that differs only in case, stays unmatched and is counted; nothing is picked. Names only.
#' @return data.frame(table_spelling, exact_identifier, status) with status `resolved`, `absent` or `ambiguous`.
k295ResolveControls <- function(control_names, ids) {
    ids <- unique(as.character(ids))
    rows <- lapply(as.character(control_names), function(nm) {
        hit <- ids[tolower(ids) == tolower(nm)]
        data.frame(table_spelling = nm, exact_identifier = if (length(hit) == 1L) hit else NA_character_,
                   status = if (length(hit) == 1L) "resolved" else if (length(hit) == 0L) "absent" else "ambiguous", stringsAsFactors = FALSE)
    })
    if (length(rows)) do.call(rbind, rows) else data.frame(table_spelling = character(), exact_identifier = character(), status = character())
}



#' The SEQC supplied controls (KIT-297 3.3): the ratio-1 ERCC subgroup (the ids whose expected log2 ratio of the A and B mixes is 0 in the pinned ExFold table)
#' intersected with the pre-RUV features of the unit. Returns the shape of the preparations' `suppliedControls`: controls, n_matched, share_matched, unmatched.
k295SeqcControls <- function(exfold, ids) {
    ratio1 <- k295ErccTruth(exfold, "A-B")[["A-B"]]
    ratio1 <- ratio1$key[ratio1$class == "null"]
    ids <- as.character(ids)
    ctl <- ids[ids %in% ratio1]
    # P2-11: the declared gate: at least 20 ratio-1 ids must remain after the route's expression filter, else the option is not applicable at that site
    ok <- length(ctl) >= 20L
    list(controls = if (ok) ctl else character(), n_matched = length(ctl), share_matched = length(ctl) / length(ratio1), unmatched = setdiff(ratio1, ids),
         applicable = ok, gate = if (ok) "applicable" else "not applicable: n < 20 ratio-1 ERCC after the expression filter")
}

#' The KIT-163 truth components a request's units need (quartet units, SEQC sites, Schurch draws): building only those keeps a defect in one component from taking the others down.
k295TruthComponents <- function(unit_ids) {
    comps <- c(if (any(grepl("^q(bal|batch|pair)", unit_ids))) "quartet", if (any(grepl("^seqc", unit_ids))) "taqman", if (any(k295IsSchurchDraw(unit_ids) | grepl("^schurch", unit_ids))) "schurch")
    if (length(comps)) comps else c("quartet", "taqman", "primepcr", "schurch")
}

#' The declared nuisance readings (`;`-separated groups of comma-separated columns) whose columns all exist in the design: a reading that names a
#' column the design lacks is dropped (the missing column is already recorded in `nuisance_missing`), so the scorer's check cannot fail on it.
k295KeepReadings <- function(readings, available) {
    g <- if (nzchar(readings)) trimws(strsplit(readings, ";", fixed = TRUE)[[1L]]) else character()
    keep <- vapply(g, function(x) all(trimws(strsplit(x, ",", fixed = TRUE)[[1L]]) %in% available), logical(1))
    paste(g[keep], collapse = ";")
}

#' KIT-317 VAL-589 (a 3.2 exception: rows added, no carried value changed): the Cox `species:human` frame on the Cox rows of the options none, the shipped default
#' (groups_all_features) and legacy_automatic only. The list is positional, one entry per truth id: the entry of the k161 truth is replaced (the uncentred frame is always
#' computed by the scorer as well); no second entry is appended.
K317_COX_FRAME_OPTIONS <- c("none", "groups_all_features", "legacy_automatic")
k295FrameRules <- function(set, option, truth_ids, rules) {
    if (!grepl("^cox", set, ignore.case = TRUE) || !(option %in% K317_COX_FRAME_OPTIONS)) return(rules)
    ids <- trimws(strsplit(truth_ids, ",", fixed = TRUE)[[1L]]); ids <- ids[nzchar(ids)]
    fr <- trimws(strsplit(rules, ",", fixed = TRUE)[[1L]]); fr <- fr[nzchar(fr)]
    fr <- c(fr, rep("uncentred", max(0L, length(ids) - length(fr))))[seq_along(ids)]
    fr[[if ("k161" %in% ids) match("k161", ids) else 1L]] <- "species:human"
    paste(fr, collapse = ",")
}

#' The job's records folder (`<job>/records/<run>/`) takes `record.json` and, when the cell wrote one, `analysis-record.json` from the upload folder (`rec_out/<run>/`). The
#' scorer reads the DA settings of a cell (KIT-435) from the analysis record there. A run without `record.json` gets nothing. Returns the number of runs copied.
k295CopyJobRecords <- function(rec_out, runs, job) {
    n <- 0L
    for (run in runs) {
        src <- file.path(rec_out, run, "record.json")
        if (!file.exists(src)) next
        dir.create(file.path(job, "records", run), recursive = TRUE, showWarnings = FALSE)
        file.copy(src, file.path(job, "records", run, "record.json"), overwrite = TRUE)
        ar <- file.path(rec_out, run, "analysis-record.json")
        if (file.exists(ar)) file.copy(ar, file.path(job, "records", run, "analysis-record.json"), overwrite = TRUE)
        n <- n + 1L
    }
    n
}
