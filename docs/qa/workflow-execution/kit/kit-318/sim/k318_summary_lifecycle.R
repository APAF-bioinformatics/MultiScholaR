# KIT-318 section 6 (VAL-619): lifecycle of the decision summary in k318_paired.R. Plants synthetic decision files (four cells, 500
# distinct seeds each, seeds 318000 + 1000 c + i) and checks the summary on: the clean folder; a pilot file added to it (ignored);
# an H-only crash (flagged as P5 from the runs and the events); a duplicate seed (refused); a missing seed (refused).
# Usage (repository root): Rscript k318_summary_lifecycle.R <work dir>
args <- commandArgs(trailingOnly = TRUE)
work <- args[[1L]]
script <- "docs/qa/workflow-execution/kit/kit-318/sim/k318_paired.R"
cells <- c(a = 1L, b = 2L, c = 3L, d = 4L)
set.seed(1L)
makeRuns <- function(cell, seeds) {
    rows <- lapply(c("B", "H"), function(arm) data.frame(cell = cell, run = seq_along(seeds), seed = seeds, n_features = 4690L, n_true = 900L,
        k_grid = 2L, n_controls = 1400L, controls_sha = "x", arm = arm, status = "ok", k = 2L, n_calls = 600L,
        any_call = rbinom(length(seeds), 1L, 0.1), fdp = runif(length(seeds), 0.03, 0.07), tpr = runif(length(seeds), 0.6, 0.8),
        r_w1 = rnorm(length(seeds), 0.2, 0.1), stringsAsFactors = FALSE))
    do.call(rbind, rows)
}
write <- function(dir, name, x) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.table(x, file.path(dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
decision <- function(dir) { set.seed(1L); for (cell in names(cells)) {
    seeds <- 318000L + 1000L * cells[[cell]] + 1:500
    write(dir, sprintf("paired-runs-confirm-%s-1-250.tsv", cell), makeRuns(cell, seeds[1:250]))
    write(dir, sprintf("paired-runs-confirm-%s-251-500.tsv", cell), makeRuns(cell, seeds[251:500]))
} }
summarise <- function(dir, out) {
    log <- suppressWarnings(system2("Rscript", c(script, "summary", dir, out), stdout = TRUE, stderr = TRUE))
    list(status = attr(log, "status") %||% 0L, log = log, table = if (file.exists(file.path(out, "paired-summary.tsv")))
        utils::read.delim(file.path(out, "paired-summary.tsv"), stringsAsFactors = FALSE))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
rows <- list()
note <- function(case, expected, observed, pass) {
    rows[[length(rows) + 1L]] <<- data.frame(case = case, expected = expected, observed = observed, pass = pass)
    cat(sprintf("%s | expected: %s | observed: %s | %s\n", case, expected, observed, if (pass) "PASS" else "FAIL"))
}

clean <- file.path(work, "clean"); decision(clean)
r0 <- summarise(clean, file.path(work, "out-clean"))
note("clean folder", "exit 0, 4 cells x 500 seeds, no P5", sprintf("exit %d, cells %d, seeds %s, p5 %s", r0$status, nrow(r0$table),
    paste(r0$table$distinct_seeds, collapse = "/"), paste(r0$table$p5_stop, collapse = "/")),
    r0$status == 0L && nrow(r0$table) == 4L && all(r0$table$distinct_seeds == 500L) && !any(r0$table$p5_stop))

withpilot <- file.path(work, "with-pilot"); decision(withpilot)
write(withpilot, "paired-runs-pilot-a-1-20.tsv", makeRuns("a", 9001:9020))
write(withpilot, "paired-runs-lifecycle-abcd-1-1.tsv", makeRuns("a", 9001L))
r1 <- summarise(withpilot, file.path(work, "out-pilot"))
note("pilot and lifecycle files in the folder", "ignored: same table as the clean folder", sprintf("exit %d, same table %s", r1$status,
    isTRUE(all.equal(r1$table, r0$table))), r1$status == 0L && isTRUE(all.equal(r1$table, r0$table)) &&
    !any(grepl("pilot|lifecycle", r1$log[grepl("files summarised", r1$log)])))

crash <- file.path(work, "h-crash"); decision(crash)
x <- utils::read.delim(file.path(crash, "paired-runs-confirm-a-1-250.tsv"), stringsAsFactors = FALSE)
victim <- x$seed[[1L]]
x$status[x$arm == "H" & x$seed == victim] <- "crashed"
x[x$arm == "H" & x$seed == victim, c("k", "n_calls", "any_call", "fdp", "tpr", "r_w1")] <- NA
write(crash, "paired-runs-confirm-a-1-250.tsv", x)
write(crash, "paired-events-confirm-a-1-250.tsv", data.frame(cell = "a", run = 1L, seed = victim, arm = "H", status = "crashed",
    condition_class = "simpleError", message = "planted", stringsAsFactors = FALSE))
r2 <- summarise(crash, file.path(work, "out-crash"))
a <- r2$table[r2$table$cell == "a", ]
note("H-only crash with B complete", "cell a: h_crashed_b_ok 1, h_events_b_ok 1, p5_stop TRUE, printed P5 STOP; other cells clean",
    sprintf("exit %d, crashed %s, events %s, p5 %s, printed %s, others p5 %s", r2$status, a$h_crashed_b_ok, a$h_events_b_ok, a$p5_stop,
        any(grepl("P5 STOP", r2$log)), paste(r2$table$p5_stop[r2$table$cell != "a"], collapse = "/")),
    r2$status == 0L && a$h_crashed_b_ok == 1L && a$h_events_b_ok == 1L && isTRUE(a$p5_stop) && any(grepl("P5 STOP", r2$log)) &&
        !any(r2$table$p5_stop[r2$table$cell != "a"]))

dup <- file.path(work, "duplicate"); decision(dup)
write(dup, "paired-runs-confirm-a-resend.tsv", makeRuns("a", (318000L + 1000L + 1:5)))
r3 <- summarise(dup, file.path(work, "out-dup"))
note("duplicate seeds (a re-sent file overlapping)", "refused: non-zero exit, no summary table written", sprintf("exit %d, table written %s, message %s",
    r3$status, !is.null(r3$table), substr(paste(grep("exactly 500", r3$log, value = TRUE), collapse = " "), 1, 120)),
    r3$status != 0L && is.null(r3$table) && any(grepl("exactly 500", r3$log)))

short <- file.path(work, "missing"); decision(short)
file.remove(file.path(short, "paired-runs-confirm-d-251-500.tsv"))
r4 <- summarise(short, file.path(work, "out-missing"))
note("a cell short of 500 seeds", "refused: non-zero exit, no summary table written", sprintf("exit %d, table written %s", r4$status, !is.null(r4$table)),
    r4$status != 0L && is.null(r4$table))

result <- do.call(rbind, rows)
dir.create(file.path(work, "report"), showWarnings = FALSE)
utils::write.table(result, file.path(work, "report", "summary-lifecycle.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!all(result$pass)) stop("summary lifecycle: ", sum(!result$pass), " case(s) failed")
