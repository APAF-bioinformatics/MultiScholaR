# KIT-316 run copy of S3 (transcriptomics): the KIT-313 script s3_trx.R with the edits of KIT-314's run copy k314_s3.R and
# then the edits below, and no others (both are read at the pins of k316_common.R). Usage, from the repository root with
# the package loadable (K124_ARMS names the arm labels; arm 1 must be among them):
#   Rscript docs/qa/workflow-execution/kit/kit-316/sim/k316_s3.R <out dir> <runs per core cell> <runs per stress cell> <cores> <cells> [first run = 1]
# Edits: (1) the k316 columns on every row (the rows are written with every column they carry, so the wrapper of
# k313Complete is the whole change), and the stream numbers of arms 61 to 65; (2) the new cells T025, T05, T1, CR, R6N12
# and the rule cells BN and BA (C0's generator; KIT-314's layouts declared) with their seed indexes. "Strength" in this
# script is the ratio of a factor's loading variance to the median residual variance of the log2 counts (the base's
# RATIOS, 3 at the centre); a cell's `strength` replaces that ratio and no random draw changes. CR's factor scores are
# centred and scaled but not made orthogonal to the group model (the same random draws); (3) the arms of a cell
# (k316Arms; every row of this script is subset `full`, so an arm 61 to 65 writes one row); (4) the run's generator
# record; (5) under K316_REDACT the run's E in s3-timing.tsv is blank and the digits of a refusal's message in
# s3-events.tsv are replaced by "#" (both carry k); (6) arms 61 to 65. The column `se` of the reference arms stays
# blank in this script: the test is edgeR's quasi-likelihood F test, which has no `stdev.unscaled` and no standard
# error of the form ticket 5.1 names (5.4 A3 says so of D7, which is description only here).
# The script builds no state object, so the arms build the package's own (createTranscriptomicsAssayData on the run's
# filtered counts and its design) and read it with ruvDiagnosticsObjectInputs: the values are the package's TMM log-CPM
# of the filtered counts. The after stage is given what trxRuvDiagnosticsRunInputs gives it: that log-CPM as the matrix
# the RUV step read and as the values of the test, the arm's factors, k = E. The control lists are arm 8's and arm 9's
# own (drawn again from their streams, as arm 22 does). The lifecycle's forced "not computable" passes the first 15
# genes of the log-CPM to arm 61. D8's kernel repeats arm 8's estimate (upper-quartile counts, RUVSeq::RUVg) on the
# filtered counts without the held-out genes.
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
source(file.path(dirname(this_file), "k316_common.R"))
edit <- function(from, to, all = FALSE) list(from = from, to = to, all = all)
edits <- list(
    edit('k314OverrideComplete()',
        'k314OverrideComplete()\nk316OverrideComplete(c("n_features", "n_true", "n_calls", "null_p05", "null_p01", "fdp", "power", "bias", "rmse"))'),
    edit('`52` = 52L)', '`52` = 52L, `61` = 61L, `62` = 62L, `63` = 63L, `64` = 64L, `65` = 65L)'),
    edit('names(CELLS) <- vapply(CELLS, `[[`, "", "id")', paste0(
        'CELLS <- c(CELLS, list(c(cell(K316_CELL_INDEX[["T025"]], "T025", "stress"), list(strength = 0.25)),\n',
        '    c(cell(K316_CELL_INDEX[["T05"]], "T05", "stress"), list(strength = 0.5)), c(cell(K316_CELL_INDEX[["T1"]], "T1", "stress"), list(strength = 1)),\n',
        '    c(cell(K316_CELL_INDEX[["CR"]], "CR", "core"), list(random_tie = TRUE)), cell(K316_CELL_INDEX[["R6N12"]], "R6N12", "stress", n = 12L, rho = 0.6),\n',
        '    cell(K314_CELL_INDEX[["BN"]], "BN", "stress"), cell(K314_CELL_INDEX[["BA"]], "BA", "stress")))\n',
        'names(CELLS) <- vapply(CELLS, `[[`, "", "id")')),
    # CR: the factor scores are centred (and scaled by the next line of the base), not made orthogonal to the groups
    edit('z <- qr.resid(qr(stats::model.matrix(~ group)), matrix(stats::rnorm(n * nf), n, nf))',
        'z <- qr.resid(qr(if (isTRUE(cl$random_tie)) matrix(1, n, 1L) else stats::model.matrix(~ group)), matrix(stats::rnorm(n * nf), n, nf))'),
    # T025, T05, T1: the cell sets the ratio of the loading variance to the median residual variance
    edit('alpha <- sweep(e, 2L, sqrt(RATIOS[[as.character(nf)]] * residual_variance), `*`)',
        'alpha <- sweep(e, 2L, sqrt((if (is.null(cl$strength)) RATIOS[[as.character(nf)]] else cl$strength) * residual_variance), `*`)'),
    edit('armsOf <- function(cl) if (cl$id %in% names(K314_SPEC)) k314Arms(cl$id, arms_wanted, labels = TRUE) else armsOfK313(cl)',
        'armsOf <- function(cl) k316Arms(cl$id, if (cl$id %in% names(K314_SPEC)) k314Arms(cl$id, arms_wanted, labels = TRUE) else armsOfK313(cl), arms_wanted, labels = TRUE)'),
    # K316_REDACT: the two other tables of this script that carry k
    edit('message = gsub("[\\t\\n]+", " ", conditionMessage(condition))',
        'message = (function(text) if (identical(status, "refused") && nzchar(Sys.getenv("K316_REDACT"))) gsub("[0-9]+", "#", text) else text)(gsub("[\\t\\n]+", " ", conditionMessage(condition)))'),
    edit('total_seconds = total, E = E))', 'total_seconds = total, E = if (nzchar(Sys.getenv("K316_REDACT"))) NA_integer_ else E))'),
    # the run's generator record: the settings and the first factor's realised correlation with the scored contrast's
    # group indicator and with the decoy layout (features = the genes after the expression filter; none is missing)
    edit('    arm_stats[["k314:run"]] <- k314$info\n', paste0(
        '    arm_stats[["k314:run"]] <- k314$info\n',
        '    arm_stats[["k316:gen"]] <- k316Gen(n = cl$n, groups = cl$groups, factors = cl$nf,\n',
        '        strength = if (cl$nf > 0L) (if (is.null(cl$strength)) RATIOS[[as.character(cl$nf)]][[1L]] else cl$strength) else NA,\n',
        '        rho = cl$rho, missing = 0, features = nrow(y), complete = nrow(y),\n',
        '        factor_group_cor = if (cl$nf > 0L) stats::cor(d$W[, 1L], (design$group == "B") - (design$group == "A")) else NA,\n',
        '        factor_decoy_cor = if (cl$nf > 0L) stats::cor(d$W[, 1L], as.numeric(k316DecoyDesign(design)$batch == "d2")) else NA)\n')),
    edit('    for (label in K313_ARMS) local({ lab <- label; arm(lab, function() k313Arm(lab)) })', paste0(
        '    # KIT-316: the control lists as arms 8 and 9 draw them (their streams; the caller sets its own stream again), the\n',
        '    # inputs the package reads of its own object for the run, and the factors of an estimate with the runs as row names\n',
        '    k316Lists <- function() {\n',
        '        nulls <- genes[all_null]\n',
        '        if (length(nulls) < 50L) refuse("fewer than 50 null genes pass the filter")\n',
        '        set.seed(seed * 100L + ARM_STREAM[["8"]])\n',
        '        oracle_ids <- sample(nulls, 50L)\n',
        '        effects <- genes[truth != 0]\n',
        '        n_bad <- min(10L, length(effects))\n',
        '        set.seed(seed * 100L + ARM_STREAM[["9"]])\n',
        '        list(oracle = oracle_ids, degraded = if (n_bad) c(sample(genes[all_null], 50L - n_bad), sample(effects, n_bad)))\n',
        '    }\n',
        '    k316Inputs <- function(dsn) ruvDiagnosticsObjectInputs(createTranscriptomicsAssayData(list(counts = data.frame(GeneID = genes,\n',
        '        GeneName = genes, y, check.names = FALSE, stringsAsFactors = FALSE)), dsn, levels(design$group)))\n',
        '    k316Named <- function(W) { W <- as.matrix(W); rownames(W) <- colnames(y); W }\n',
        '    arm("61", function() {\n',
        '        k316ForceFail(61L, run)\n',
        '        k316PeakReset()\n',
        '        lists <- k316Lists()\n',
        '        set.seed(seed * 100L + ARM_STREAM[["61"]])\n',
        '        declared <- if (is.null(k314)) design else k314$design\n',
        '        inputsOf <- function(dsn) {\n',
        '            inputs <- k316Inputs(dsn)\n',
        '            inputs$assays$genes$values <- k316ForcedRows(inputs$assays$genes$values, run)\n',
        '            inputs\n',
        '        }\n',
        '        inputs <- inputsOf(declared)\n',
        '        pieces <- list(k316Before(inputs, lists$oracle))\n',
        '        if (cl$id %in% K316_DECOY_CELLS) pieces <- c(pieces, list(k316Before(inputsOf(k316DecoyDesign(design)), lists$oracle, "decoy.")))\n',
        '        if (!is.null(lists$degraded)) pieces <- c(pieces, list(k316Before(inputs, lists$degraded, "degraded.", parts = "cheap")))\n',
        '        direct <- NULL\n',
        '        if (nzchar(Sys.getenv("K316_LIFECYCLE"))) {   # tmm_log_cpm: the matrix is on the diagnostic scale as it is\n',
        '            direct <- k316Same(pieces[[1L]]$leaves, k316DirectBefore(inputs$assays$genes$values, declared, lists$oracle, "genes"), "genes", c("d2", "d5"))\n',
        '        }\n',
        '        arm_stats[["k316:61"]] <<- k316Pack(pieces, direct, k316PeakMb())\n',
        '        noRuv()\n',
        '    })\n',
        '    arm("62", function() {                                   # the factors of arm 7 (all genes, RUVs, k = E)\n',
        '        k316ForceFail(62L, run)\n',
        '        k316PeakReset()\n',
        '        lists <- k316Lists()\n',
        '        set.seed(seed * 100L + ARM_STREAM[["62"]])\n',
        '        declared <- if (is.null(k314)) design else k314$design\n',
        '        W <- if (E > 0L) k316Named(RUVSeq::RUVs(uq, genes, E, by_group)$W)\n',
        '        inputs <- k316Inputs(declared)\n',
        '        values <- inputs$assays$genes$values\n',
        '        inputs$assays$genes$run <- k316RunOf(values, W, E, all_features = TRUE)\n',
        '        piece <- k316After(inputs, lists$oracle)\n',
        '        direct <- if (nzchar(Sys.getenv("K316_LIFECYCLE")) && E > 0L) k316Same(piece$leaves, k316DirectAfter(values, declared, W, "genes"), "genes", c("d6", "d7"))\n',
        '        arm_stats[["k316:62"]] <<- k316Pack(list(piece), direct, k316PeakMb())\n',
        '        noRuv()\n',
        '    })\n',
        '    arm("63", function() {                                   # the factors of arm 8 (oracle genes) and of arm 9 (degraded), RUVg, k = E\n',
        '        k316ForceFail(63L, run)\n',
        '        k316PeakReset()\n',
        '        lists <- k316Lists()\n',
        '        set.seed(seed * 100L + ARM_STREAM[["63"]])\n',
        '        oneList <- function(controls, label) {\n',
        '            W <- if (E > 0L) k316Named(RUVSeq::RUVg(uq, controls, E)$W)\n',
        '            kernel <- function(control_ids, excluded_ids) {   # the same estimate without the held-out genes\n',
        '                keep <- !genes %in% excluded_ids\n',
        '                tryCatch({\n',
        '                    kept <- EDASeq::betweenLaneNormalization(y[keep, , drop = FALSE], which = "upper", round = TRUE)\n',
        '                    list(status = "ok", reason = NA_character_, W = k316Named(RUVSeq::RUVg(kept, genes[keep & genes %in% control_ids], E)$W))\n',
        '                }, error = function(e) list(status = "refused", reason = conditionMessage(e), W = NULL))\n',
        '            }\n',
        '            inputs <- k316Inputs(design)\n',
        '            inputs$assays$genes$run <- k316RunOf(inputs$assays$genes$values, W, E, all_features = FALSE, supplied = TRUE, kernel = kernel)\n',
        '            k316After(inputs, controls, label, d8 = TRUE)\n',
        '        }\n',
        '        pieces <- list(oneList(lists$oracle, ""))\n',
        '        if (!is.null(lists$degraded)) pieces <- c(pieces, list(tryCatch(oneList(lists$degraded, "degraded."),\n',
        '            error = function(e) list(leaves = list(degraded.refused = gsub("[\\r\\n\\t]+", " ", conditionMessage(e))), seconds = numeric()))))\n',
        '        arm_stats[["k316:63"]] <<- k316Pack(pieces, NULL, k316PeakMb())\n',
        '        noRuv()\n',
        '    })\n',
        '    arm("64", function() {                                   # the factors of arm 31 (first pass, share 0.75, RUVs, k = E)\n',
        '        k316ForceFail(64L, run)\n',
        '        k316PeakReset()\n',
        '        lists <- k316Lists()\n',
        '        set.seed(seed * 100L + ARM_STREAM[["64"]])\n',
        '        keep <- ruvFirstPassKeepCount(length(genes), k313Share("31"), k313Floor("31"), "complement")\n',
        '        controls <- genes[utils::tail(order(prep$first_p), keep)]\n',
        '        W <- if (E > 0L) k316Named(trxRuvs(y, n$log_cpm_tmm, design, controls, E)$W)\n',
        '        inputs <- k316Inputs(design)\n',
        '        inputs$assays$genes$run <- k316RunOf(inputs$assays$genes$values, W, E, all_features = FALSE)\n',
        '        arm_stats[["k316:64"]] <<- k316Pack(list(k316After(inputs, lists$oracle)), NULL, k316PeakMb())\n',
        '        noRuv()\n',
        '    })\n',
        '    arm("65", function() {                                   # arms 51 and 52: the declared batch in the model, alone and with the factors\n',
        '        k316ForceFail(65L, run)\n',
        '        k316PeakReset()\n',
        '        lists <- k316Lists()\n',
        '        set.seed(seed * 100L + ARM_STREAM[["65"]])\n',
        '        after <- function(W, k_used, label) {\n',
        '            inputs <- k316Inputs(k314$design)\n',
        '            inputs$assays$genes$run <- k316BatchRunOf(inputs$assays$genes$values, W, k_used)\n',
        '            k316After(inputs, lists$oracle, label)\n',
        '        }\n',
        '        pieces <- k316BatchPieces(k314$design, "group", E, function() after(NULL, 0L, "a51."), function() {\n',
        '            k314GuardK(E, k314)                               # as arm 52\n',
        '            s <- trxRuvFactors(y, n$log_cpm_tmm, k314$design, genes, E, "RUVs", batch_column = "batch")\n',
        '            after(k316Named(s$W), ncol(s$W), "a52.")\n',
        '        }, function(e) inherits(e, c("trx_error", "s3_refusal", K314_REFUSAL_CLASSES)))\n',
        '        arm_stats[["k316:65"]] <<- k316Pack(pieces, NULL, k316PeakMb())\n',
        '        noRuv()\n',
        '    })\n',
        '    for (label in K313_ARMS) local({ lab <- label; arm(lab, function() k313Arm(lab)) })'))
)
k316Run("S3", "s3_trx.R", "k314_s3.R", edits, commandArgs(TRUE))
