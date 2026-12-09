# KIT-347: the null gate reads 12 of 100 permutations with a discovery as FAIL and 11 as PASS (run: Rscript test-aggregate.R).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
t <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k347-agg-test"); unlink(t, recursive = TRUE); dir.create(file.path(t, "j1", "measure"), recursive = TRUE)
verdict <- function(k) {
    u <- data.frame(unit = sprintf("null-proteomics-%03d", 1:100), ome = "proteomics", exit = "completed", n_tested = 2000L,
        n_bh_sig = c(rep(1L, k), rep(0L, 100L - k)), share_p05 = 0.05, top20 = "a;b")
    k347_write_tsv(u, file.path(t, "j1", "unit-results.tsv"))
    k347_write_tsv(data.frame(unit = u$unit, kind = "perm", n = 0L, index = 1:100, arm = "primary", status = "completed"), file.path(t, "j1", "units-status.tsv"))
    system2("Rscript", c(file.path(here, "aggregate.R"), "report", "--in", t, "--out", file.path(t, "out")), stdout = FALSE)
    k347_read_tsv(file.path(t, "out", "gate-null-discovery.tsv"))$verdict
}
ok <- identical(verdict(11L), "PASS") && identical(verdict(12L), "FAIL")
cat(if (ok) "ok    gate verdicts: 11 PASS, 12 FAIL\n" else "FAIL  gate verdicts\n"); quit(status = if (ok) 0L else 1L)
