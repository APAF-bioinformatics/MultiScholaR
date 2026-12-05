# KIT-313 section 5.1: the simulator lifecycle probe. One invocation per simulator (and one for the deliberate failure):
#   Rscript docs/qa/workflow-execution/kit/kit-313/sim/k313_lifecycle.R <s1|s2|s3|s4|failure> <out dir> <cores>
# From the package root, after the package commit is installed (the run-tests `scripts` mechanism), with the branch sim-k124-exact
# fetched (`fetch_refs`) so that the base scripts of commit 35e5a25a can be read with `git show`.
# It runs the run copy on the five new cells (5 runs each, 9001-9005, arms 1, 2, 7, 23, 31-34, 41-43), checks the instrument's
# observations (every check is a row of lifecycle-<sim>-checks.tsv: check, pass, detail), and runs the base script and the run
# copy on C0, C7 and S1 (2 runs, arm 1) to compare every measure. It sends no pilot, setting or acceptance run. A failing check is
# an instrument finding, recorded; the script itself exits 0 unless it crashed.
# `failure`: the run copy asked for an unknown cell; the check is that the failure is observed (a non-zero exit status and the
# message in the log), i.e. that the instrumentation sees a failure through to its end and not only a start.
args <- commandArgs(TRUE)
sim <- args[[1L]]; out <- args[[2L]]; cores <- args[[3L]]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source(file.path(here, "k313_common.R"))

SPEC <- list(
    s1 = list(file = "s1_classic.R", runs = "s1-runs.tsv", base_sha = "aa663f768d154ba8c127b93804963ac9975a188e1bd36770804529b3354befda", shift = 0L, ceiling = TRUE),
    s2 = list(file = "s2_limpa.R", runs = "s2-runs.tsv", base_sha = "ae156c62612f0c69453f547addfefb0d6a543952ce89026d7b09e351cc529726", shift = 3L, ceiling = TRUE),
    s3 = list(file = "s3_trx.R", runs = "s3-runs.tsv", base_sha = "70d798508b659395e6b9d200efee27a9f219b56a13be2784dab69f66b27afc38", shift = 0L, ceiling = FALSE),
    s4 = list(file = "s4_lipid_metab.R", runs = "s4-runs.tsv", base_sha = "f4b60a69ac8446780517f2c65bcf3b3362124f306c44678bb882e231bd6109ac", shift = 0L, ceiling = TRUE))
NEW_CELLS <- names(K313_NEW_CELL_INDEX)
DECLARED_SHARE <- c(H65 = 0.65, G4 = 0.20, G6 = 0.20, `G4-H65` = 0.65, `G6-H65` = 0.65)
ARMS <- "1,2,7,23,31,32,33,34,41,42,43"
MEASURES <- c("k", "n_features", "n_true", "n_calls", "null_p05", "null_p01", "fdp", "power", "bias", "rmse")

checks <- data.frame(check = character(), pass = logical(), detail = character(), stringsAsFactors = FALSE)
add <- function(name, pass, detail = "") {
    checks[nrow(checks) + 1L, ] <<- list(name, isTRUE(pass), as.character(detail)[[1L]])
    cat(sprintf("%s: %s %s\n", if (isTRUE(pass)) "PASS" else "FAIL", name, detail))
}
guard <- function(name, expr) tryCatch(expr, error = function(e) add(name, FALSE, paste("error:", conditionMessage(e))))
# the script's own arguments take the first run as the 6th argument (S1, S3, S4); S2 reads K124_FIRST_RUN
runWith <- function(script, dir, runs, cells, first_run, arms) {
    log <- file.path(dir, "console.log")
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    status <- suppressWarnings(system2("Rscript", c(script, dir, runs, runs, cores, cells, first_run), stdout = log, stderr = log,
        env = c(sprintf("K124_ARMS=%s", arms), sprintf("K124_FIRST_RUN=%s", first_run))))
    list(status = status, log = log)
}
finish <- function() {
    utils::write.table(checks, file.path(out, sprintf("lifecycle-%s-checks.tsv", sim)), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("%d checks, %d failed\n", nrow(checks), sum(!checks$pass)))
    quit(save = "no", status = 0L)
}

if (sim == "failure") {
    r <- runWith(file.path(here, "s1_classic.R"), file.path(out, "failure"), 1L, "ZZ_UNKNOWN_CELL", 9001L, "1")
    text <- if (file.exists(r$log)) paste(readLines(r$log, warn = FALSE), collapse = "\n") else ""
    add("the deliberate failure ends with a non-zero exit status", !identical(r$status, 0L), sprintf("exit status %s", r$status))
    add("the failure's message is in the log", grepl("cell_names|not TRUE|unknown|Error", text), substr(gsub("\n", " | ", text), 1L, 300L))
    add("no result table was written for the failed request", !file.exists(file.path(out, "failure", "s1-runs.tsv")))
    finish()
}

spec <- SPEC[[sim]]
script <- file.path(here, spec$file)
# ---- A: the five new cells -------------------------------------------------------------------------------------------------
new_dir <- file.path(out, "new-cells")
r <- runWith(script, new_dir, 5L, paste(NEW_CELLS, collapse = ","), 9001L, ARMS)
add("the run copy on the five new cells exits 0", identical(r$status, 0L), sprintf("exit status %s", r$status))
runs_file <- file.path(new_dir, spec$runs)
add("the result table exists", file.exists(runs_file))
if (file.exists(runs_file)) guard("new cells", {
    d <- utils::read.delim(runs_file, stringsAsFactors = FALSE, check.names = FALSE)
    add("the K313 columns are present", all(K313_COLUMNS %in% names(d)), paste(setdiff(K313_COLUMNS, names(d)), collapse = ","))
    add("every new cell has 5 runs numbered 9001-9005", all(vapply(NEW_CELLS, function(cl) setequal(unique(d$run[d$cell == cl]), 9001:9005), TRUE)))
    arms <- strsplit(ARMS, ",")[[1L]]
    present <- vapply(NEW_CELLS, function(cl) all(vapply(9001:9005, function(rn) all(arms %in% as.character(d$arm[d$cell == cl & d$run == rn])), TRUE)), TRUE)
    add("every requested arm (including arm 23 and every new arm) has a row in every run", all(present), paste(names(present)[!present], collapse = ","))
    add("every row has a status", !anyNA(d$status) && all(nzchar(d$status)), paste(names(table(d$status)), table(d$status), collapse = "; "))
    add("no arm crashed", !any(d$status == "crashed"), sprintf("%d crashed rows", sum(d$status == "crashed")))
    expected_seed <- 100000L + 10000L * (K313_NEW_CELL_INDEX[d$cell] + spec$shift) + d$run
    add("seeds equal the rule 100000 + 10000 x cell index + run", all(d$seed == expected_seed), sprintf("%d rows differ", sum(d$seed != expected_seed)))
    cells <- unique(d[, c("cell", "run", "generated_share", "tested_share", "generated_true_ba", "fingerprint")])
    utils::write.table(cells, file.path(out, sprintf("lifecycle-%s-cellinfo.tsv", sim)), sep = "\t", quote = FALSE, row.names = FALSE)
    add("the generated overall share is within 0.02 of the declared share", all(abs(cells$generated_share - DECLARED_SHARE[cells$cell]) <= 0.02),
        paste(sprintf("%s run %d: %.3f", cells$cell, cells$run, cells$generated_share)[abs(cells$generated_share - DECLARED_SHARE[cells$cell]) > 0.02], collapse = "; "))
    add("a B - A true-effect count is reported for every cell and run", !anyNA(cells$generated_true_ba) && all(cells$generated_true_ba > 0),
        paste(sprintf("%s=%s", cells$cell, cells$generated_true_ba)[seq_len(min(10L, nrow(cells)))], collapse = " "))
    ok_new <- d[d$arm %in% c(names(K313_SHARE_ARMS), names(K313_FLOOR_ARMS), "23") & d$status == "ok" & d$k > 0 & !is.na(d$k), , drop = FALSE]
    add("the joint statistic is recorded for every ok arm with k > 0", nrow(ok_new) > 0 && all(is.finite(ok_new$joint_corr) & ok_new$joint_corr >= 0 & ok_new$joint_corr <= 1 + 1e-9),
        sprintf("%d rows; %d without a value", nrow(ok_new), sum(!is.finite(ok_new$joint_corr))))
    add("the control count is recorded for every ok arm", all(is.finite(d$n_controls[d$arm %in% c(names(K313_SHARE_ARMS), names(K313_FLOOR_ARMS)) & d$status == "ok"])))
    full <- d[d$arm %in% names(K313_SHARE_ARMS) & d$status == "ok" & (d$subset == "full"), , drop = FALSE]
    if (sim != "s4" && nrow(full)) {
        keep <- mapply(function(n, share, floor) ruvFirstPassKeepCount(n, share, floor, if (spec$ceiling) "ceiling" else "complement"),
            full$n_features, full$share, full$floor)
        add("the recorded control count equals the package's keep count of the share (the tested features)", all(full$n_controls == keep),
            paste(utils::head(sprintf("%s run %d arm %s: %s vs %s", full$cell, full$run, full$arm, full$n_controls, keep)[full$n_controls != keep], 3L), collapse = "; "))
    } else add("the recorded control count equals the package's keep count (not applicable: S4 counts complete controls per assay)", TRUE, sim)
    monotone <- vapply(split(full, paste(full$cell, full$run)), function(x) {
        x <- x[order(-x$share), ]
        !is.unsorted(rev(x$n_controls), strictly = FALSE)
    }, TRUE)
    add("controls fall with the share within a run", all(monotone), sprintf("%d of %d runs", sum(monotone), length(monotone)))
    floors <- d[d$arm %in% names(K313_FLOOR_ARMS) & d$status == "ok" & d$subset == "full", , drop = FALSE]
    if (sim != "s4" && nrow(floors)) add("a floor arm keeps at least the floor (or all tested features)", all(floors$n_controls >= pmin(floors$floor, floors$n_features)))
    add("arm 23 is present with the earlier share 0.75", all(d$share[d$arm == "23" & d$status == "ok"] == 0.75))
})

# ---- B: byte identity of the existing cells against the base script --------------------------------------------------------
base_file <- file.path(out, paste0("base-", spec$file))
system2("git", c("show", sprintf("35e5a25a:docs/qa/workflow-execution/kit/kit-124/sim/%s", spec$file)), stdout = base_file)
add("the base script of commit 35e5a25a has its declared sha256", identical(digest::digest(file = base_file, algo = "sha256"), spec$base_sha), digest::digest(file = base_file, algo = "sha256"))
# A1: at the package head the base script's own sharing check fails (it predates KIT-303, VAL-499), so the base could never reach
# its cells. For the identity comparison only, the temporary copy of the base skips that one call (its sha256 was checked above);
# the check is kept in the run copy, where it follows the contract.
if (sim == "s4") {
    text <- readLines(base_file, warn = FALSE)
    at <- grep("^\\s*checks <- checkSharedKernels\\(\\)\\s*$", text)
    add("the base's sharing-check call is found once in the temporary copy", length(at) == 1L, sprintf("%d lines", length(at)))
    if (length(at) == 1L) text[[at]] <- "    checks <- list(skipped_in_the_identity_copy = TRUE)"
    writeLines(text, base_file)
}
guard("identity", {
    old <- runWith(base_file, file.path(out, "identity-base"), 2L, "C0,C7,S1", 9001L, "1")
    new <- runWith(script, file.path(out, "identity-copy"), 2L, "C0,C7,S1", 9001L, "1")
    add("the base script and the run copy on C0, C7 and S1 both exit 0", identical(old$status, 0L) && identical(new$status, 0L), sprintf("base %s, copy %s", old$status, new$status))
    b <- utils::read.delim(file.path(out, "identity-base", spec$runs), stringsAsFactors = FALSE, colClasses = "character")
    n <- utils::read.delim(file.path(out, "identity-copy", spec$runs), stringsAsFactors = FALSE, colClasses = "character")
    key <- function(x) paste(x$cell, x$run, x$arm, x$subset)
    add("the same rows exist in both", setequal(key(b), key(n)) && nrow(b) == nrow(n), sprintf("%d base, %d copy", nrow(b), nrow(n)))
    m <- match(key(b), key(n))
    same <- vapply(intersect(MEASURES, names(b)), function(col) identical(b[[col]], n[[col]][m]), TRUE)
    add("every measure of arm 1 is identical (the data generation of C0, C7 and S1 is unchanged)", all(same), paste(names(same)[!same], collapse = ","))
    add("the run copy records a data fingerprint for C0, C7 and S1", all(nzchar(n$fingerprint) & n$fingerprint != "NA"))
})
finish()
