# KIT-314 section 5.2 validation harness: what the three run copies k314_s1.R, k314_s2.R and k314_s3.R share (S4 follows the
# lipid/metab wiring). Evidence tooling only; nothing under R/ changes. The KIT-313 harness (k313_common.R and the run copies
# s1_classic.R, s2_limpa.R, s3_trx.R of docs/qa/workflow-execution/kit/kit-313/sim/) is read, never edited: each k314 run
# copy reads the KIT-313 script, applies the anchored edits listed in its own file (an anchor that is not found exactly once
# stops the run), and evaluates the result. Setting K314_DRYRUN=1 applies the edits and parses the result without running it.
#
# New arms (outside every stream table of the base scripts, which hold 1-43; stream of an arm = seed * 100 + arm number):
#   51  the declared labels in the model, no removal: the package's batch_in_model route, never the harness's own test with a
#       renamed column (S1: declareProtRuvNoFactors, resolveProtRuvModelInput, runProtRuvModelContrasts(batch_column =);
#       S2: differentialAbundanceAnalysis on a state that declares the batch; S3: assertProtRuvBatchEstimable, trxDaFormula,
#       trxDaFit/trxDaApply)
#   52  all features, groups as replicate sets, k = E, W and the declared batch in the model: the package's
#       groups_all_features_batch route (S1: computeProtRuvModelFactors(ruv_batch_column =) then the kernel; S2:
#       diaRuvCovariatesByRuleKernel then differentialAbundanceAnalysis; S3: trxRuvFactors(batch_column =) then trxDaFit).
#       With E = 0 arm 52 returns arm 51's result (no factors to add).
# Arms run in a declaration cell: 1, 2 (informational), 7, 51, 52, and 17 where the generator has a true batch.
# A seed whose realised declaration the rule refuses, or for which k = E is above n - rank([groups, batch]) - 1 (arms 7 and
# 52), is scored as arm 1 for the affected arm (status refused), counted, not redrawn (ticket 5.2, R3-02).
#
# Cells and seed indexes (same in every script): B0 30, BP25 32, BP50 33, BU 34, BC 35, BM 36, BN 37, BA 38, C0-k314 39,
# C3-k314 40, C4-k314 41, S8-k314 42; B1 is the base cell S8 on its own seeds (index 15 in S1 and S3, 18 in S2); 31 unused.
# BN and BA run no arm: the declaration is asserted `aliased` for every seed (<out dir>/k314-declarations-<sim>.tsv).
K314_BASE_DIR <- Sys.getenv("K314_BASE_DIR", file.path("docs", "qa", "workflow-execution", "kit", "kit-313", "sim"))
K314_CELL_INDEX <- c(B0 = 30L, BP25 = 32L, BP50 = 33L, BU = 34L, BC = 35L, BM = 36L, BN = 37L, BA = 38L,
    `C0-k314` = 39L, `C3-k314` = 40L, `C4-k314` = 41L, `S8-k314` = 42L)
K314_SPEC <- list(
    S8 = list(declared = "true", true_batch = TRUE), B0 = list(declared = "decoy", true_batch = FALSE),
    BP25 = list(declared = "flip", share = 0.25, true_batch = TRUE), BP50 = list(declared = "flip", share = 0.50, true_batch = TRUE),
    BU = list(declared = "true", true_batch = TRUE), BC = list(declared = "true", true_batch = TRUE),
    BM = list(declared = "true", true_batch = TRUE), BN = list(declared = "nested", true_batch = FALSE),
    BA = list(declared = "aliased", true_batch = FALSE), `C3-k314` = list(declared = "decoy", true_batch = FALSE),
    `C4-k314` = list(declared = "decoy", true_batch = FALSE))
# Audit F12: C0-k314 (= B0's generator and layout) and S8-k314 (= B1 on other seeds) are not run cells; their indexes 39 and 42 stay unused.
K314_REFUSAL_CELLS <- c("BN", "BA")
K314_RUN_CELLS <- names(K314_SPEC)
K314_REFUSAL_CLASSES <- c("k314_refusal", "prot_ruv_batch_not_estimable", "ruv_k_above_limit", "prot_ruv_factors_unavailable",
    "omics_ruv_no_residual_df", "trx_ruv_k_unavailable")
K314_COLUMNS <- c("decl_class", "decl_levels", "decl_residual_df", "mislabelled", "k_limit", "w_batch_cancor", "direct_diff", "n_untested")

# ---- the anchored edits of a base script ---------------------------------------------------------------------------
k314Splice <- function(text, from, to, all = FALSE) {
    positions <- gregexpr(from, text, fixed = TRUE)[[1L]]
    found <- sum(positions > 0L)
    if (found == 0L || (!all && found != 1L)) {
        stop(sprintf("k314: anchor found %d time(s), expected %s: %s", found, if (all) "1 or more" else "exactly 1", substr(from, 1L, 90L)), call. = FALSE)
    }
    out <- text
    for (i in rev(which(positions > 0L))) {
        out <- paste0(substr(out, 1L, positions[[i]] - 1L), to, substr(out, positions[[i]] + nchar(from), nchar(out)))
    }
    out
}

# Reads the base script, applies the edits (each `list(from, to, all)`), then either parses (K314_DRYRUN) or evaluates it in the
# global environment with the arguments of this command line (`all` cells = every k314 cell; BN and BA are asserted here).
k314Run <- function(simulator, script_name, edits, command_args) {
    base_file <- file.path(K314_BASE_DIR, script_name)
    text <- paste(readLines(base_file, warn = FALSE), collapse = "\n")
    for (edit in edits) text <- k314Splice(text, edit$from, edit$to, isTRUE(edit$all))
    parse(text = text, keep.source = FALSE)
    if (nzchar(Sys.getenv("K314_DRYRUN"))) {
        cat(sprintf("k314 dry run %s: %d edits applied to %s, patched text parses (%d characters)\n", simulator, length(edits), base_file, nchar(text)))
        return(invisible(TRUE))
    }
    if (length(command_args) < 4L) stop("usage: Rscript k314_<s>.R <out dir> <runs per core cell> <runs per stress cell> <cores> [cells = all] [first run = 1]")
    cells <- if (length(command_args) >= 5L && !identical(command_args[[5L]], "all")) strsplit(command_args[[5L]], ",", fixed = TRUE)[[1L]] else K314_RUN_CELLS
    unknown <- setdiff(cells, K314_RUN_CELLS)
    if (length(unknown)) stop("k314: unknown cell(s): ", paste(unknown, collapse = ", "), call. = FALSE)
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
    dir.create(command_args[[1L]], recursive = TRUE, showWarnings = FALSE)
    first_run <- if (length(command_args) >= 6L) as.integer(command_args[[6L]]) else as.integer(Sys.getenv("K124_FIRST_RUN", "1"))
    Sys.setenv(K124_FIRST_RUN = as.character(first_run))  # audit F2: the base scripts that read only the variable honour argument 6
    runs <- first_run - 1L + seq_len(as.integer(command_args[[3L]]))
    for (cell in intersect(cells, K314_REFUSAL_CELLS)) k314AssertRefusal(simulator, cell, runs, command_args[[1L]])
    arms_cells <- setdiff(cells, K314_REFUSAL_CELLS)
    if (!length(arms_cells)) return(invisible(TRUE))
    assign("K314_ARGS", c(command_args[1:4], paste(arms_cells, collapse = ","), command_args[-(1:5)]), envir = globalenv())
    base::eval(parse(text = text, keep.source = FALSE), envir = globalenv())
    # Audit F8: the sha256 of the five base files and of the patched run copy, appended to the run's meta file.
    meta <- file.path(command_args[[1L]], sprintf("%s-runs.meta.txt", tolower(simulator)))
    if (file.exists(meta)) {
        base_files <- c("k313_common.R", "s1_classic.R", "s2_limpa.R", "s3_trx.R", "s4_lipid_metab.R")
        hashes <- vapply(base_files, function(f) if (file.exists(file.path(K314_BASE_DIR, f))) digest::digest(file = file.path(K314_BASE_DIR, f), algo = "sha256") else NA_character_, "")
        cat(c(paste("KIT-314 base ref:", Sys.getenv("K314_BASE_REF", "(not set: files read from K314_BASE_DIR)")),
            paste0("KIT-314 base file sha256 ", base_files, ": ", hashes),
            paste("KIT-314 patched run copy sha256:", digest::digest(text, algo = "sha256", serialize = FALSE))), file = meta, sep = "\n", append = TRUE)
    }
    # VAL-590 (owner, 2026-12-05): the refusal rate per cell and arm is printed beside every outcome (rows of status "refused" over the runs
    # of the cell, full subset; a run with fewer than two declared batch levels is counted as not applicable). A refused seed stays scored as arm 1.
    runs_file <- file.path(command_args[[1L]], sprintf("%s-runs.tsv", tolower(simulator)))
    if (file.exists(runs_file)) {
        table <- utils::read.delim(runs_file, stringsAsFactors = FALSE, check.names = FALSE)
        table <- table[table$subset == "full", , drop = FALSE]
        keys <- unique(table[, c("cell", "arm")])
        rates <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
            rows <- table[table$cell == keys$cell[[i]] & table$arm == keys$arm[[i]], , drop = FALSE]
            data.frame(simulator = simulator, cell = keys$cell[[i]], arm = keys$arm[[i]], runs = nrow(rows), refused = sum(rows$status == "refused"),
                refusal_rate = sum(rows$status == "refused") / nrow(rows), not_applicable_one_batch_level = sum(rows$decl_class %in% "not_applicable_one_batch_level"),
                stringsAsFactors = FALSE)
        }))
        utils::write.table(rates, file.path(command_args[[1L]], sprintf("%s-refusal-rates.tsv", tolower(simulator))), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    invisible(TRUE)
}

# BN and BA: every seed's declaration must be `aliased`; no arm is run (a different class is an instrument finding).
k314AssertRefusal <- function(simulator, cell, runs, out_dir) {
    spec <- K314_SPEC[[cell]]
    design <- k314Layout(rep(c("A", "B"), each = 6L), spec$declared)
    rows <- do.call(rbind, lapply(runs, function(run) {
        declaration <- omicBatchDeclaration(design, "group")
        # Audit F13: the package's own refusal, called for every seed on the layout of the simulator's 12-sample design.
        refusal_class <- tryCatch({
            assertProtRuvBatchEstimable(design, "group")
            "not refused"
        }, prot_ruv_batch_not_estimable = function(e) "prot_ruv_batch_not_estimable")
        data.frame(simulator = simulator, cell = cell, run = run, seed = 100000L + 10000L * K314_CELL_INDEX[[cell]] + run,
            decl_class = declaration$class, decl_levels = declaration$n_levels, decl_residual_df = declaration$residual_df,
            refusal_class = refusal_class, stringsAsFactors = FALSE)
    }))
    path <- file.path(out_dir, sprintf("k314-declarations-%s.tsv", tolower(simulator)))
    utils::write.table(rows, path, sep = "\t", quote = FALSE, row.names = FALSE, append = file.exists(path), col.names = !file.exists(path))
    if (!all(rows$refusal_class == "prot_ruv_batch_not_estimable")) stop(sprintf("k314: %s was not refused by the package in %d seed(s)", cell, sum(rows$refusal_class != "prot_ruv_batch_not_estimable")), call. = FALSE)
    if (!all(rows$decl_class == "aliased")) stop(sprintf("k314: %s declared an estimable batch in %d seed(s): the rule must refuse", cell, sum(rows$decl_class != "aliased")), call. = FALSE)
    invisible(rows)
}

# A two-group, six-per-group design table with the layout of a refusal cell's declared batch.
k314Layout <- function(group, declared) {
    batch <- k314DeclaredLabels(declared, group, NULL, 0L, 0)
    data.frame(Run = sprintf("run_%03d", seq_along(group)), group = group, batch = batch, stringsAsFactors = FALSE)
}

# ---- declared labels -------------------------------------------------------------------------------------------------
# `decoy`: each group split in two halves (a balanced crossing layout, the first half of every group in one batch);
# `nested`: every batch inside one group, two per group; `aliased`: the batch is the group; `true`: the generator's batch;
# `flip`: the generator's batch with exactly ceiling(share * n) samples given a different level (drawn under stream
# seed * 100 + 90, the random state restored, so no arm stream moves).
k314DeclaredLabels <- function(declared, group, true_batch, seed, share) {
    group <- as.character(group)
    halves <- function(prefix) {
        labels <- character(length(group))
        for (level in unique(group)) {
            at <- which(group == level)
            labels[at] <- paste0(if (prefix) level else "d", ifelse(seq_along(at) <= ceiling(length(at) / 2), "1", "2"))
        }
        labels
    }
    switch(declared,
        true = as.character(true_batch),
        decoy = halves(FALSE),
        nested = halves(TRUE),
        aliased = group,
        flip = {
            truth <- as.character(true_batch)
            old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv())
            on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
            set.seed(seed * 100L + 90L)
            count <- ceiling(share * length(truth))
            labels <- truth
            for (i in sample.int(length(truth), count)) labels[[i]] <- sample(setdiff(unique(truth), truth[[i]]), 1L)
            labels
        },
        stop("k314: unknown declaration ", declared, call. = FALSE))
}

# One run's declaration: the design the package routes read (the declared labels in `batch`, the group as text, sample ids as
# row names), the labels, the declaration record, and the columns of the run table. `design` holds Run and group.
k314Setup <- function(cell, design, true_batch, seed) {
    spec <- K314_SPEC[[cell]]
    if (is.null(spec)) return(NULL)
    declared <- k314DeclaredLabels(spec$declared, design$group, true_batch, seed, spec$share %||% 0)
    declared_design <- design
    declared_design$group <- as.character(declared_design$group)
    declared_design$batch <- declared
    rownames(declared_design) <- declared_design$Run
    declaration <- omicBatchDeclaration(declared_design, "group")
    list(design = declared_design, declared = declared, true = true_batch, declaration = declaration,
        info = list(decl_class = if (isTRUE(declaration$declared)) declaration$class else "not_applicable_one_batch_level", decl_levels = declaration$n_levels, decl_residual_df = declaration$residual_df,
            mislabelled = if (is.null(true_batch)) NA_real_ else sum(declared != as.character(true_batch)),
            k_limit = declaration$residual_df - 1L))
}

# Arm 52 takes k = E with the batch in its model; E above n - rank([groups, batch]) - 1 is the extended limit's refusal (R3-02).
# Arm 7 has no batch in its model: its limit is the package's n - groups - 1 and the base scripts' own (audit F1).
k314GuardK <- function(k, setup) {
    # KIT-316 defect: a declaration with fewer than two batch levels has no limit (NA): not applicable, a classed refusal, never an error.
    if (!is.null(setup) && is.na(setup$info$k_limit)) {
        stop(structure(class = c("k314_refusal", "s1_refusal", "s3_refusal", "error", "condition"),
            list(message = "not applicable: one batch level", call = NULL)))
    }
    if (!is.null(setup) && k > setup$info$k_limit) {
        stop(structure(class = c("k314_refusal", "s1_refusal", "s3_refusal", "error", "condition"),
            list(message = sprintf("k = %d is above n - rank([groups, batch]) - 1 = %d", k, setup$info$k_limit), call = NULL)))
    }
    invisible(TRUE)
}

# The lifecycle's forced failure: K314_FORCE_FAIL="<arm>:<run>" makes that arm stop with an error that is not a designed refusal.
k314ForceFail <- function(arm, run) {
    forced <- Sys.getenv("K314_FORCE_FAIL", "")
    if (nzchar(forced) && identical(forced, paste0(arm, ":", run))) stop("forced failure (lifecycle)", call. = FALSE)
    invisible(FALSE)
}

# The largest canonical correlation between W (n by k) and the declared batch indicators (R2-05 v).
k314WBatchCancor <- function(w, labels) {
    indicators <- stats::model.matrix(~ factor(labels))[, -1L, drop = FALSE]
    w <- as.matrix(w)
    if (!NCOL(w) || !NCOL(indicators)) return(NA_real_)
    max(stats::cancor(w, indicators)$cor)
}

# The true batch as columns of a model matrix: a two-level numeric batch stays one column named `batch`.
k314BatchTerms <- function(batch) {
    if (is.factor(batch)) stats::model.matrix(~ batch)[, -1L, drop = FALSE] else matrix(batch, ncol = 1L, dimnames = list(NULL, "batch"))
}

# The arms of a k314 cell (`labels` TRUE for S3's character arm labels), restricted by K124_ARMS where it is set.
k314Arms <- function(cell, wanted, labels = FALSE) {
    arms <- c(1L, 2L, 7L, 51L, 52L, if (K314_SPEC[[cell]]$true_batch) 17L)
    if (nzchar(Sys.getenv("K314_D1")) && K314_SPEC[[cell]]$true_batch) arms <- c(arms, 53L)   # the confirming run D-1 (audit R-04): S2 only, never set for a counted run
    if (labels) arms <- as.character(arms)
    if (is.null(wanted)) arms else intersect(arms, wanted)
}

# The package's table for a limpa DA result (the DA function's contrast table), as the harness reads its own tables.
k314LimpaTable <- function(result, id_column) {
    table <- result$contrasts_results_table
    needed <- c(id_column, "logFC", "raw_pvalue", "fdr_qvalue")
    if (!is.data.frame(table) || !all(needed %in% names(table))) stop("k314: the DA result has no table with ", paste(needed, collapse = ", "), call. = FALSE)
    data.frame(id = as.character(table[[id_column]]), logFC = table$logFC, p = table$raw_pvalue, q = table$fdr_qvalue, stringsAsFactors = FALSE)
}

# The package's DA of a state (limpa route): quiet, one contrast, the settings of the default path.
k314DaResult <- function(object, formula_string, contrast, id_column) {
    result <- NULL
    utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = contrast, stringsAsFactors = FALSE), formula_string = formula_string,
        da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, args_row_id = id_column,
        qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))))
    result
}

# The largest absolute difference between two tables' p-values by id (NA when no id is shared), for the lifecycle's cross-checks.
k314MaxPDiff <- function(a_id, a_p, b_id, b_p) {
    shared <- intersect(a_id, b_id)
    if (!length(shared)) return(NA_real_)
    diff <- abs(a_p[match(shared, a_id)] - b_p[match(shared, b_id)])
    if (all(is.na(diff))) NA_real_ else max(diff, na.rm = TRUE)
}

# Wraps k313Complete (defined by k313_common.R, sourced by the base script) so that every row, crashed runs included, carries the
# k314 columns: the run's declaration record (entry "k314:run" of the arm statistics) on every row, an arm's own fields on
# that arm's rows (entry "k314:<arm>").
k314OverrideComplete <- function() {
    base <- get("k313Complete", envir = globalenv())
    wrapped <- function(rows, stats = list(), info = list()) {
        if (is.null(rows)) return(rows)
        own <- grep("^k314:", names(stats), value = TRUE)
        extra <- stats[own]
        stats[own] <- NULL
        rows <- base(rows, stats, info)
        rows$decl_class <- NA_character_
        for (column in setdiff(K314_COLUMNS, "decl_class")) rows[[column]] <- NA_real_
        for (name in own) {
            if (identical(name, "k314:run")) {
                for (field in names(extra[[name]])) rows[[field]] <- if (is.character(extra[[name]][[field]])) as.character(extra[[name]][[field]]) else as.numeric(extra[[name]][[field]])
            } else {
                at <- as.character(rows$arm) == sub("^k314:", "", name)
                for (field in names(extra[[name]])) rows[[field]][at] <- as.numeric(extra[[name]][[field]])
            }
        }
        rows
    }
    assign("k313Complete", wrapped, envir = globalenv())
    invisible(TRUE)
}

# S1's table for a runProtRuvModelContrasts value, as the harness's own da() reads runTestsContrasts.
k314ProtTable <- function(value) {
    tab <- value$results[[1L]]
    data.frame(id = rownames(tab), p = tab$raw_pvalue, q = tab$fdr_qvalue, estimate = tab$logFC, stringsAsFactors = FALSE)
}

# S2: the carrier's parameters for the two batch designs (arm 52 takes k = E; arm 51's cross-check takes `batch_in_model`),
# and the store the kernel checkpoints into (nothing is kept).
k314LimpaParameters <- function(k, design) {
    list(ruv_control_rule = "all_features", ruv_k_rule = "user", ruv_k = k, ruv_k_seed = 1L, ruv_mode = "covariates",
        ruv_grouping_variable = "group", ruv_design = design, ruv_batch_column = "batch")
}
k314Store <- list(checkpoint = function(state, label, from = NULL) state)

# S3: the 12-run layouts of the true batch (S8's own, BC 5 : 1 per group, BM six batches of two crossing the groups) and the
# unwanted-factor columns of a batch cell: S8's standardised step in column 1; BM one standardised indicator per batch
# contrast (batches 2 to 6); BU a second factor with correlation rho to the group, orthogonal to group and batch.
k314S3Layout <- function(layout) {
    switch(layout %||% "s8", s8 = c(1, 1, 1, 1, 2, 2, 1, 1, 2, 2, 2, 2), bc = c(1, 1, 1, 1, 1, 2, 1, 2, 2, 2, 2, 2),
        bm = rep(1:6, 2L), stop("k314: unknown layout ", layout, call. = FALSE))
}
k314S3Factors <- function(cl, batch, group, W) {
    standardise <- function(v) (v - mean(v)) / stats::sd(v)
    if (identical(cl$layout, "bm")) {
        for (j in 2:nlevels(batch)) W[, j - 1L] <- standardise(as.numeric(batch == as.character(j)))
        return(W)
    }
    W[, 1L] <- standardise(as.numeric(batch == "2"))
    if (ncol(W) >= 2L) {
        z <- qr.resid(qr(cbind(stats::model.matrix(~ group), as.numeric(batch == "2"))), stats::rnorm(length(batch)))
        W[, 2L] <- cl$rho * standardise((group == "B") - (group == "A")) + sqrt(1 - cl$rho^2) * standardise(z)
    }
    W
}
