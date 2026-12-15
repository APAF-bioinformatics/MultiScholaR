# KIT-349 (A4, VAL-864): the integration model step run through the managed worker (the plain launcher, the production
# policy and its 1,800 s worker deadline) with the support check on, timed. Run from the MOFA2 lane's test files
# tests/testthat/test-kit349-worker-lifecycle.R and -worst.R (MOFA2 and the bundle's Python are needed), which set
# `kit349_args <- c(<mode>, <out directory>)` and source this file; it also runs with Rscript (<mode> <out directory>).
#   lifecycle  a small study (8 samples, 2 views); proves the instrumentation sees the step start, finish and read back.
#   worst      the worst case of the shipped settings: 24 samples (the most units before the check folds), 6 views (four
#              omics, as many views as the omics' writers give), 1,100 features per view (above the 1,000 cap, so the
#              selection runs), slow convergence, five seeds and 24 leave-out refits.
#   large      a large study (F1): 200 samples (the leave-out units are folded: ten refits, each on 180 samples), the same
#              6 views, 1,100 features per view, cap 1,000, slow convergence and five seeds.
# Writes <out>/worker-run.tsv and <out>/worker-run-handoff.txt.

args <- if (exists("kit349_args", inherits = FALSE)) kit349_args else commandArgs(TRUE)
mode <- if (length(args) >= 1L) args[[1L]] else "lifecycle"
out <- if (length(args) >= 2L) args[[2L]] else "kit349-worker-out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/")
suppressPackageStartupMessages(library(MultiScholaR))
g <- function(name) get(name, envir = asNamespace("MultiScholaR"))

config <- switch(mode,
    lifecycle = list(n = 8L, features = 150L, cap = 100L, convergence = "fast", maxiter = 500L, seeds = 2L),
    worst = list(n = 24L, features = 1100L, cap = 1000L, convergence = "slow", maxiter = 10000L, seeds = 5L),
    large = list(n = 200L, features = 1100L, cap = 1000L, convergence = "slow", maxiter = 10000L, seeds = 5L),
    stop("mode must be lifecycle, worst or large"))
views <- list(proteomics = "proteomics", transcriptomics = "transcriptomics",
    lipidomics = c("lipidomics_LCMS_Pos", "lipidomics_LCMS_Neg"), metabolomics = c("metabolomics_GCMS", "metabolomics_LCMS_Pos"))
if (identical(mode, "lifecycle")) views <- views[c("proteomics", "transcriptomics")]

# --- synthetic inputs: a group effect (15% of features) and two continuous factors (10% each), noise sd 1 ---
set.seed(349L)
n <- config$n
biological <- sprintf("%s_%d", rep(c("A", "B"), each = n / 2L), rep(seq_len(n / 2L), 2L))
scores <- cbind(rep(c(-0.5, 0.5), each = n / 2L), as.numeric(scale(stats::rnorm(n))), as.numeric(scale(stats::rnorm(n))))
view_matrix <- function(p, centre) {
    loadings <- matrix(0, p, 3L)
    loadings[sample.int(p, round(0.15 * p)), 1L] <- stats::runif(round(0.15 * p), 1, 2) * sample(c(-1, 1), round(0.15 * p), TRUE)
    for (k in 2:3) loadings[sample.int(p, round(0.10 * p)), k] <- stats::runif(round(0.10 * p), 0.5, 1) * sample(c(-1, 1), round(0.10 * p), TRUE)
    stats::rnorm(p, centre, 2) + loadings %*% t(scores) + matrix(stats::rnorm(p * n), p, n)
}
root <- file.path(out, "work")
dirs <- character()
# KIT-363: SHA-256 of each input matrix (serialised without compression, version 2); it draws no random number.
sha256_of <- function(x) {
    f <- tempfile()
    on.exit(unlink(f))
    saveRDS(x, f, compress = FALSE, version = 2L)
    unname(tools::sha256sum(f))
}
input_hashes <- list()
for (omic in names(views)) {
    runs <- sprintf("%s%02d", substr(omic, 1L, 1L), seq_len(n))
    matrices <- list()
    features <- list()
    for (view in views[[omic]]) {
        values <- view_matrix(config$features, if (identical(omic, "transcriptomics")) 6 else 12)
        ids <- sprintf("%s_f%04d", view, seq_len(config$features))
        dimnames(values) <- list(ids, runs)
        input_hashes[[view]] <- sha256_of(values)
        matrices[[view]] <- data.frame(feature_id = ids, values, check.names = FALSE, stringsAsFactors = FALSE)
        features[[view]] <- data.frame(feature_id = ids, display_name = tolower(ids), stringsAsFactors = FALSE)
    }
    samples <- data.frame(Run = runs, group = sub("_.*$", "", biological), replicates = 1L, tech_rep_group = biological,
        stringsAsFactors = FALSE)
    manifest <- list(omic_type = omic, workflow = "TEST", matrix_role = "normalised", scale = "log2", correction = NULL,
        source_state = list(name = "kit349-worker-run", synthetic = TRUE), sample_id_column = "Run", group_column = "group",
        technical_replicate_column = "tech_rep_group", biological_sample_column = "tech_rep_group")
    dir <- file.path(root, "inputs", omic)
    g("writeIntegrationInput")(dir, manifest, samples, matrices, features)
    dirs <- c(dirs, dir)
}

# --- the project, a plain managed application with the production policy, and the step through the worker ---
manager <- g("newIntegrationStateOwner")(file.path(root, "project"))
g("importIntegrationInputs")(manager, dirs)
app_dir <- file.path(root, "application")
dir.create(app_dir, recursive = TRUE)
application <- g("WorkflowExecutionApplication")$new()
application$config <- g("workflowProcessApplicationConfig")(app_dir, diagnostic = FALSE, port = 0L)
application$pid <- Sys.getpid()
stopifnot(g("checkWorkflowApplication")(application))
deadline <- g("workflowActionWorkerDeadline")(g("INTEGRATION_MODEL_OPERATION"), application$config$policy)
owner <- g("newWorkflowExecutionController")(manager, application)
checked <- g("integrationModelPrecheck")(manager, list(features_per_view = config$cap, convergence_mode = config$convergence,
    maxiter = config$maxiter, training_seeds = config$seeds, support_check = TRUE), g("integrationMofaCapability"))

started <- proc.time()[["elapsed"]]
id <- g("runWorkflowAction")(g("INTEGRATION_MODEL_OPERATION"), list(state = checked$source), checked$request, owner)
paths <- owner$job$paths
repeat {
    done <- g("pollWorkflowAction")(owner)
    if (!done$status %in% c("admitting", "running")) break
    if (proc.time()[["elapsed"]] - started > deadline + 600) stop("the step outlived its deadline by 600 s without ending")
    Sys.sleep(1)
}
wall <- proc.time()[["elapsed"]] - started

# --- what the worker handed back: the status, the step's own start and end, and the model it saved ---
result_file <- file.path(paths$request_dir, "worker-result.rds")
started_file <- file.path(paths$request_dir, "worker-started.rds")
handoff <- if (file.exists(result_file)) readRDS(result_file)
worker_seconds <- if (file.exists(result_file) && file.exists(started_file)) {
    as.numeric(difftime(file.mtime(result_file), file.mtime(started_file), units = "secs"))
} else NA_real_
sink(file.path(out, "worker-run-handoff.txt"))
cat("poll result\n")
utils::str(done, max.level = 2L)
cat("\nhandoff\n")
utils::str(handoff, max.level = 3L)
sink()
find_reference <- function(x) {
    if (!is.list(x)) return(NULL)
    if (!is.null(x$reference) && g("isSavedWorkflowReference")(x$reference)) return(x$reference)
    for (item in x) {
        found <- find_reference(item)
        if (!is.null(found)) return(found)
    }
    NULL
}
reference <- find_reference(handoff)
value <- if (!is.null(reference)) tryCatch(g("hydrateSavedWorkflowEntity")(manager$.context$store, reference)$value, error = function(e) NULL)
support <- value$support
row <- data.frame(mode = mode, samples = n, views = sum(lengths(views)), features_per_view = config$cap,
    convergence = config$convergence, training_seeds = config$seeds, deadline_seconds = deadline,
    status = done$status, worker_result = as.character(done$worker$Result %||% NA), wall_seconds = round(wall, 1),
    worker_seconds = round(worker_seconds, 1), model_read = !is.null(value),
    iterations = if (is.null(value)) NA_integer_ else as.integer(value$elbo$iterations),
    support_unit = if (is.null(support)) NA_character_ else support$unit,
    support_refits = if (is.null(support)) NA_integer_ else support$refits,
    support_failed = if (is.null(support)) NA_integer_ else support$failed,
    factors_supported = if (is.null(support)) NA_integer_ else sum(support$table$status == "supported"),
    share_of_deadline = round(wall / deadline, 3), stringsAsFactors = FALSE)
utils::write.table(row, file.path(out, "worker-run.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(row)

# --- KIT-363 (KIT-349 O1): which planted score each trained factor recovers (new files; worker-run.tsv is unchanged) ---
planted <- scores
dimnames(planted) <- list(biological, c("group", "continuous_1", "continuous_2"))
utils::write.table(data.frame(item = c(names(input_hashes), "planted_scores"), sha256 = c(unlist(input_hashes), sha256_of(planted))),
    file.path(out, "input-hashes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
matching_file <- if (exists("kit363_matcher", inherits = FALSE)) kit363_matcher else {
    candidates <- c(file.path(testthat::test_path("..", "testdata", "integration"), "factor_matching.R"),
        file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "factor_matching.R"))
    candidates[file.exists(candidates)][1L]
}
source(matching_file, local = TRUE)
kit363_threshold <- 0.95
mapping <- NULL
if (!is.null(value) && !is.null(support) && is.data.frame(value$factors)) {
    trained <- as.matrix(value$factors[setdiff(names(value$factors), "biological_sample")])
    rownames(trained) <- value$factors$biological_sample
    matched <- matchFactorsToScores(planted, trained, kit363_threshold)
    r <- matched$r
    common <- rownames(trained)[rownames(trained) %in% rownames(planted)]
    common <- common[stats::complete.cases(trained[common, , drop = FALSE])]
    continuous <- planted[common, c("continuous_1", "continuous_2"), drop = FALSE]
    canonical <- stats::cancor(trained[common, , drop = FALSE], continuous)$cor
    subspace_r <- vapply(colnames(trained), function(f) sqrt(summary(stats::lm(trained[common, f] ~ continuous))$r.squared), numeric(1))
    best_continuous <- matched$table$best_factor[matched$table$score %in% c("continuous_1", "continuous_2")]
    trigger <- length(unique(best_continuous)) == 1L || any(r["continuous_1", ] > 0.5 & r["continuous_2", ] > 0.5)
    table <- support$table
    owner_of <- stats::setNames(matched$table$score[matched$table$matched], matched$table$factor[matched$table$matched])
    mapping <- data.frame(mode = mode, factor = table$factor,
        abs_r_group = unname(r["group", table$factor]), abs_r_continuous_1 = unname(r["continuous_1", table$factor]),
        abs_r_continuous_2 = unname(r["continuous_2", table$factor]),
        matched_score = unname(owner_of[table$factor]), status = table$status, reason = table$reason,
        median_correlation = table$median_correlation, lowest_correlation = table$lowest_correlation,
        largest_sample = table$largest_sample, largest_sample_share = table$largest_sample_share,
        largest_sample_limit = table$largest_sample_limit, subspace_r = unname(subspace_r[table$factor]),
        canonical_r1 = canonical[[1L]], canonical_r2 = canonical[[2L]], subspace_trigger = trigger,
        threshold = kit363_threshold, stringsAsFactors = FALSE)
    utils::write.table(mapping, file.path(out, "factor-mapping.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    utils::write.table(cbind(mode = mode, matched$table, threshold = kit363_threshold), file.path(out, "score-mapping.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    print(mapping)
    print(matched$table)
}
g("closeWorkflowExecutionController")(owner)
invisible(row)
