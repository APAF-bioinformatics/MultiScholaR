# KIT-318 section 6: the paired check of the legacy transcriptomics RUV step's estimation input (VAL-597, VAL-600, VAL-602).
# Evidence only: nothing under R/, tests/ or tools/ changes. Runs on GitHub runners (run-tests `scripts`), never on the laptop.
#
# Usage (repository root, the package installed or loadable by pkgload, edgeR, RUVSeq, EDASeq installed):
#   Rscript k318_paired.R run <out dir> <mode> <first> <last> <cores> [cells = a,b,c,d] [s0 = 318000]
#       mode: pilot (seed 9000 + i, every cell), confirm (seed s0 + 1000 c + i; c = 1..4 for a..d), lifecycle (run 1 of each
#       cell, then the planted failure: k = 99, which the current rule refuses and the earlier kernel cannot fit)
#   Rscript k318_paired.R summary <dir holding paired-runs-*.tsv> <out dir>
#
# Data model: KIT-124 S3's (docs/qa/workflow-execution/kit/kit-124/sim/s3_trx.R), copied for the one cell shape used here:
# 5,000 genes, 2 groups of 6 runs, 20 percent of genes with +-1 log2 (half up), one unwanted factor of strength ratio 3
# (sample mean 0, variance 1, correlation rho with the group score), counts NB(mean = depth * lambda * 2^(beta + alpha W)).
# Cells (VAL-600): a depth varied (log-uniform on [0.5, 2]) | b equal depth | c global null, depth varied | d confounded
# (rho 0.3), depth varied.
# Per run: one trxRuvGrid with the shipped automatic defaults (percentage 5..30 by 5, k penalty 0.05), k = grid$best$best_k,
# controls = grid$control_genes; then two arms on the same data, grid, k and controls:
#   B (the earlier rule, base's call)  trxRuvs(counts, log_cpm, design, controls, k)
#   H (the current rule)               trxRuvFactors(counts, log_cpm, design, controls, k, "RUVs")
# each followed by the same trxDaFit and trxDaApply on the filtered counts with W_1..W_k. A call is FDR < 0.05.

args <- commandArgs(trailingOnly = TRUE)
ENTRY <- "B_vs_A=groupB-groupA"
G <- 5000L
CELLS <- list(
    a = list(idx = 1L, depth = "varied", pi = 0.2, rho = 0),
    b = list(idx = 2L, depth = "equal", pi = 0.2, rho = 0),
    c = list(idx = 3L, depth = "varied", pi = 0, rho = 0),
    d = list(idx = 4L, depth = "varied", pi = 0.2, rho = 0.3))
standardise <- function(v) (v - mean(v)) / stats::sd(v)

generate <- function(cl, seed) {
    set.seed(seed)
    n_per <- 6L
    group <- factor(rep(c("A", "B"), each = n_per), levels = c("A", "B"))
    n <- length(group)
    log2_lambda <- stats::rnorm(G, 6.5, 2)
    lambda <- 2^log2_lambda
    phi <- (0.2 + 1 / sqrt(lambda))^2 * 40 / stats::rchisq(G, 40)
    n_eff <- round(cl$pi * G)
    signs <- rep(c(1, -1), c(round(0.5 * n_eff), n_eff - round(0.5 * n_eff)))
    beta <- numeric(G)
    beta[seq_len(n_eff)] <- signs
    depth <- if (identical(cl$depth, "varied")) exp(stats::runif(n, log(0.5), log(2))) else rep(1, n)
    z <- qr.resid(qr(stats::model.matrix(~ group)), matrix(stats::rnorm(n), n, 1L))
    z <- qr.Q(qr(z)) * sqrt(n - 1)
    W <- cl$rho * standardise((group == "B") - (group == "A")) + sqrt(1 - cl$rho^2) * z[, 1L]
    residual_variance <- stats::median((phi + 1 / lambda) / log(2)^2)
    alpha <- stats::rnorm(G) * sqrt(3 * residual_variance)
    perm <- sample.int(G)
    lambda <- lambda[perm]; phi <- phi[perm]; beta <- beta[perm]; alpha <- alpha[perm]
    mu <- outer(lambda, depth) * 2^(outer(beta, as.numeric(group == "B")) + outer(alpha, W))
    counts <- matrix(as.double(stats::rnbinom(G * n, mu = mu, size = 1 / phi)), G, n)
    runs <- sprintf("%s_%02d", group, stats::ave(seq_len(n), group, FUN = seq_along))
    dimnames(counts) <- list(sprintf("g%05d", seq_len(G)), runs)
    list(counts = counts, design = data.frame(Run = runs, group = group, stringsAsFactors = FALSE),
        truth = stats::setNames(beta, rownames(counts)))
}

daTest <- function(counts, design, W) {
    pdata <- data.frame(design, row.names = design$Run)
    W <- as.matrix(W)
    colnames(W) <- paste0("W_", seq_len(ncol(W)))
    pdata <- cbind(pdata, W)
    table <- trxDaApply(trxDaFit(counts, pdata, trxDaFormula(pdata)), ENTRY)$results[[1L]]$top_table
    table[rownames(counts), c("logFC", "PValue", "FDR")]
}

scoreArm <- function(table, truth, W, libsize) {
    effect <- truth != 0
    called <- table$FDR < 0.05
    data.frame(status = "ok", k = ncol(as.matrix(W)), n_calls = sum(called), any_call = as.integer(any(called)),
        fdp = if (any(called)) sum(called & !effect) / sum(called) else 0,
        tpr = if (any(effect)) mean(called[effect]) else NA_real_,
        r_w1 = stats::cor(as.matrix(W)[, 1L], log(libsize)), stringsAsFactors = FALSE)
}
failed <- function(status) data.frame(status = status, k = NA_integer_, n_calls = NA_integer_, any_call = NA_integer_, fdp = NA_real_,
    tpr = NA_real_, r_w1 = NA_real_, stringsAsFactors = FALSE)

oneRun <- function(cell, run, seed, k_override = NULL) {
    cl <- CELLS[[cell]]
    d <- generate(cl, seed)
    f <- trxExpressionFilter(d$counts, d$design$group)
    y <- f$filtered_counts
    log_cpm <- trxTmmLogCpm(y, d$design$group)$log_cpm_tmm
    truth <- d$truth[rownames(y)]
    grid <- trxRuvGrid(y, log_cpm, d$design)
    k <- if (is.null(k_override)) grid$best$best_k else k_override
    controls <- grid$control_genes
    events <- list()
    arm <- function(label, body) {
        result <- tryCatch(suppressWarnings(suppressMessages(body())), error = function(e) e)
        if (inherits(result, "error")) {
            designed <- inherits(result, "trx_error")
            events[[length(events) + 1L]] <<- data.frame(cell = cell, run = run, seed = seed, arm = label,
                status = if (designed) "refused" else "crashed", condition_class = class(result)[[1L]],
                message = gsub("[\t\n]+", " ", conditionMessage(result)), stringsAsFactors = FALSE)
            return(failed(if (designed) "refused" else "crashed"))
        }
        result
    }
    libsize <- colSums(y)
    one <- function(make) {
        s <- make()
        scoreArm(daTest(y, d$design, s$W), truth, s$W, libsize)
    }
    rows <- rbind(
        cbind(arm = "B", arm("B", function() one(function() trxRuvs(y, log_cpm, d$design, controls, k)))),
        cbind(arm = "H", arm("H", function() one(function() trxRuvFactors(y, log_cpm, d$design, controls, k, "RUVs")))))
    common <- data.frame(cell = cell, run = run, seed = seed, n_features = nrow(y), n_true = sum(truth != 0), k_grid = grid$best$best_k,
        n_controls = length(controls), controls_sha = digest::digest(controls, algo = "sha256"), stringsAsFactors = FALSE)
    list(rows = cbind(common[rep(1L, nrow(rows)), ], rows), events = if (length(events)) do.call(rbind, events))
}

runCells <- function(out_dir, mode, first, last, cores, cells, s0) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    jobs <- list()
    for (cell in cells) {
        runs <- if (identical(mode, "lifecycle")) 1L else seq.int(first, last)
        for (run in runs) {
            seed <- if (mode %in% c("pilot", "lifecycle")) 9000L + run else as.integer(s0 + 1000L * CELLS[[cell]]$idx + run)
            jobs[[length(jobs) + 1L]] <- list(cell = cell, run = run, seed = seed)
        }
    }
    started <- Sys.time()
    results <- parallel::mclapply(jobs, function(job) tryCatch(oneRun(job$cell, job$run, job$seed), error = function(e) e),
        mc.cores = cores, mc.preschedule = FALSE)
    bad <- vapply(results, inherits, logical(1), "error")
    rows <- do.call(rbind, lapply(results[!bad], `[[`, "rows"))
    events <- do.call(rbind, c(lapply(results[!bad], `[[`, "events"), lapply(which(bad), function(i) data.frame(cell = jobs[[i]]$cell,
        run = jobs[[i]]$run, seed = jobs[[i]]$seed, arm = "both", status = "crashed", condition_class = class(results[[i]])[[1L]],
        message = gsub("[\t\n]+", " ", conditionMessage(results[[i]])), stringsAsFactors = FALSE))))
    label <- sprintf("%s-%s-%d-%d", mode, paste(cells, collapse = ""), first, last)
    utils::write.table(rows, file.path(out_dir, sprintf("paired-runs-%s.tsv", label)), sep = "\t", quote = FALSE, row.names = FALSE)
    if (length(events)) utils::write.table(events, file.path(out_dir, sprintf("paired-events-%s.tsv", label)), sep = "\t", quote = FALSE,
        row.names = FALSE)
    if (identical(mode, "lifecycle")) {
        # the planted failure: k = 99 is refused by the current rule (class trx_ruv_k_unavailable) and cannot be fitted by the
        # earlier kernel; both arms must be observed as events, with the table still written
        planted <- oneRun("a", 1L, 9001L, k_override = 99L)
        utils::write.table(planted$rows, file.path(out_dir, "paired-runs-planted-failure.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        utils::write.table(planted$events, file.path(out_dir, "paired-events-planted-failure.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    writeLines(c(sprintf("mode %s cells %s runs %d-%d cores %d s0 %s", mode, paste(cells, collapse = ","), first, last, cores, s0),
        sprintf("jobs %d, instrument errors %d, seconds %.0f (wall)", length(jobs), sum(bad), as.numeric(difftime(Sys.time(), started, units = "secs"))),
        sprintf("package %s", as.character(utils::packageVersion("MultiScholaR")))), file.path(out_dir, sprintf("paired-meta-%s.txt", label)))
}

# Paired differences H minus B on the runs where both arms completed; intervals as VAL-602 (2): paired t 95 percent for means,
# Clopper-Pearson exact 95 percent for single proportions.
summariseCells <- function(dir, out_dir) {
    # VAL-619: decision-run files only (never pilot or lifecycle files); each cell must hold exactly 500 distinct seeds, in one B row and
    # one H row per seed; a duplicate or a missing seed is refused, never double-counted.
    files <- list.files(dir, "^paired-runs-confirm-.*[.]tsv$", full.names = TRUE, recursive = TRUE)
    if (!length(files)) stop("no decision-run files (paired-runs-confirm-*.tsv) in ", dir)
    all <- do.call(rbind, lapply(files, utils::read.delim, stringsAsFactors = FALSE))
    event_files <- list.files(dir, "^paired-events-confirm-.*[.]tsv$", full.names = TRUE, recursive = TRUE)
    events <- if (length(event_files)) do.call(rbind, lapply(event_files, utils::read.delim, stringsAsFactors = FALSE))
    if (!setequal(unique(all$cell), names(CELLS))) stop("the decision files do not hold exactly the cells ", paste(names(CELLS), collapse = ", "))
    for (cell in names(CELLS)) for (arm in c("B", "H")) {
        seeds <- all$seed[all$cell == cell & all$arm == arm]
        if (length(seeds) != 500L || length(unique(seeds)) != 500L) {
            stop(sprintf("cell %s arm %s: %d rows and %d distinct seeds, exactly 500 of each are required", cell, arm, length(seeds), length(unique(seeds))))
        }
    }
    cat("files summarised:", paste(basename(files), collapse = ", "), "\n")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    out <- do.call(rbind, lapply(split(all, all$cell), function(x) {
        b <- x[x$arm == "B", ]; h <- x[x$arm == "H", ]; h <- h[match(b$seed, h$seed), ]
        both <- b$status == "ok" & h$status == "ok"
        diff <- function(col) h[[col]][both] - b[[col]][both]
        tci <- function(v) if (length(v) > 2L && stats::sd(v) > 0) stats::t.test(v)$conf.int else c(NA_real_, NA_real_)
        cp <- function(s, n) if (n > 0) stats::binom.test(s, n)$conf.int else c(NA_real_, NA_real_)
        share <- sum(abs(h$r_w1[both]) < abs(b$r_w1[both]))
        # P5 (VAL-619): every H failure where B completes, refused or crashed, from the runs and from the events
        h_events <- if (is.null(events)) 0L else sum(events$cell == x$cell[[1L]] & events$arm == "H" & events$seed %in% b$seed[b$status == "ok"])
        data.frame(cell = x$cell[[1L]], runs = nrow(b), distinct_seeds = length(unique(b$seed)), both_ok = sum(both),
            h_refused_b_ok = sum(h$status == "refused" & b$status == "ok"), h_crashed_b_ok = sum(h$status == "crashed" & b$status == "ok"),
            h_events_b_ok = h_events, p5_stop = sum(h$status != "ok" & b$status == "ok") > 0L || h_events > 0L,
            both_failed = sum(b$status != "ok" & h$status != "ok"), b_failed_h_ok = sum(b$status != "ok" & h$status == "ok"), b_refused = sum(b$status == "refused"), h_refused = sum(h$status == "refused"),
            mean_fdp_b = mean(b$fdp[both]), mean_fdp_h = mean(h$fdp[both]), mean_tpr_b = mean(b$tpr[both], na.rm = TRUE),
            mean_tpr_h = mean(h$tpr[both], na.rm = TRUE), diff_fdp = mean(diff("fdp")), fdp_lo = tci(diff("fdp"))[1L], fdp_hi = tci(diff("fdp"))[2L],
            diff_tpr = mean(diff("tpr"), na.rm = TRUE), tpr_lo = tci(diff("tpr")[!is.na(diff("tpr"))])[1L], tpr_hi = tci(diff("tpr")[!is.na(diff("tpr"))])[2L],
            diff_any_call = mean(diff("any_call")), any_lo = tci(diff("any_call"))[1L], any_hi = tci(diff("any_call"))[2L],
            share_b_any_call = mean(b$any_call[both]), share_h_any_call = mean(h$any_call[both]),
            p1_share = share / max(sum(both), 1L), p1_lo = cp(share, sum(both))[1L], p1_hi = cp(share, sum(both))[2L],
            median_abs_r_h = stats::median(abs(h$r_w1[both])), median_abs_r_b = stats::median(abs(b$r_w1[both])),
            p4_k_controls_identical = all(b$k_grid == h$k_grid & b$controls_sha == h$controls_sha), stringsAsFactors = FALSE)
    }))
    utils::write.table(out, file.path(out_dir, "paired-summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    print(out)
    if (any(out$p5_stop)) cat("P5 STOP: an H failure with B complete in cell(s)", paste(out$cell[out$p5_stop], collapse = ", "), "\n")
}

if (identical(args[[1L]], "summary")) {
    summariseCells(args[[2L]], args[[3L]])
} else if (identical(args[[1L]], "run")) {
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
    for (package in c("edgeR", "RUVSeq", "EDASeq")) requireNamespace(package)
    cells <- if (length(args) >= 7L) strsplit(args[[7L]], ",")[[1L]] else names(CELLS)
    s0 <- if (length(args) >= 8L) as.integer(args[[8L]]) else 318000L
    runCells(args[[2L]], args[[3L]], as.integer(args[[4L]]), as.integer(args[[5L]]), as.integer(args[[6L]]), cells, s0)
} else stop("usage: k318_paired.R run|summary ...")
