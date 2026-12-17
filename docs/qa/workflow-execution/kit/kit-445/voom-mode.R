# KIT-445 (VAL-1103): the `voomrerun` mode of KIT-406's driver (kit406.R), sourced by the patched copy that voom-rerun.R builds. It runs in the
# driver's global environment: its functions (process_unit, unit_perm, unit_k347_perm, fit_one, filt, compare_row, add_check, wr, run_spec,
# finish) and tables (stored_other, ACC, K347) are KIT-406's own.
# 1. Instrument checks (failure paths included): the arm as KIT-406 ran it (voom, eBayes defaults) reproduces KIT-362's stored rows of permutations
#    1 and 2; a wrong seed is a mismatch with its row present; a failing unit writes an error row; the new arm differs from the old on a real unit;
#    the package's shipped limma-voom equals the new arm on part A units 1 to 3.
# 2. The 200 permutations of part A (kind 1 seeds), the new arm only.
# 3. The count: permutations with any gene at BH < 0.05, the limit and the exact interval, written as A3-voom-trend-robust.tsv.

# --- 1. the instrument checks ---------------------------------------------------------------------------------------------------------
ONLY_TESTS <- "voom"   # A4a, eBayes defaults: the arm as KIT-406 ran it
for (i in 1:2) process_unit(unit_k347_perm(i), "S")
process_unit(unit_k347_perm(1L, wrong = TRUE), "S")
u <- do.call(rbind, ACC$units); u <- u[u$part == "S", ]
ok <- vapply(1:2, function(i) {
    r <- u[u$test == "voom" & u$unit == sprintf("R-perm-%03d", i), ]
    s <- stored_other[stored_other$arm == "A4a" & stored_other$perm == i, ]
    nrow(r) == 1L && nrow(s) == 1L && all(compare_row(r, s))
}, NA)
add_check("smoke: the arm as KIT-406 ran it (voom, eBayes defaults) reproduces KIT-362's stored rows of permutations 1 and 2", all(ok), paste(ok, collapse = "/"))
w <- u[u$test == "voom" & u$unit == "S-wrongseed-001", ]
cw <- compare_row(w, stored_other[stored_other$arm == "A4a" & stored_other$perm == 1L, ])
add_check("smoke: a deliberately wrong seed is reported as a mismatch, not a missing row (failure path)", nrow(w) == 1L && !all(cw),
    paste("wrong-seed n_bh_sig", w$n_bh_sig, "vs stored", stored_other$n_bh_sig[stored_other$arm == "A4a" & stored_other$perm == 1L]))
ONLY_TESTS <- "voom_tr"
bad <- unit_perm(1L, "E-error-001"); bad$cnt[1L, 1L] <- -1   # a negative count: the filter refuses it
process_unit(bad, "E")
ux <- do.call(rbind, ACC$units); ux <- ux[ux$unit == "E-error-001", ]
add_check("the deliberately failing unit writes one error row, not a missing row", nrow(ux) == 1L && startsWith(ux$status, "error: "), paste(ux$test, ux$status))
# the new arm against the old and against the package's shipped limma-voom (part A units 1 to 3)
same <- NULL; differs <- NULL
for (i in 1:3) {
    un <- unit_perm(i); f0 <- filt(un$cnt, un$group)
    if (!is.null(f0$err)) { same <- c(same, FALSE); next }
    old <- fit_one("voom", f0$fc, un$group); new <- fit_one("voom_tr", f0$fc, un$group); pkg <- fit_one("pkg_voom", f0$fc, un$group)
    if (!all(c(old$status, new$status, pkg$status) == "ok")) { same <- c(same, FALSE); next }
    genes <- new$d$gene
    pv <- function(r) r$d$p[match(genes, r$d$gene)]
    same <- c(same, isTRUE(all.equal(pv(new), pv(pkg), tolerance = 1e-10)))
    differs <- c(differs, !isTRUE(all.equal(pv(new), pv(old), tolerance = 1e-10)))
}
add_check("the new arm (A4a with trend and robust) equals the package's shipped limma-voom on part A units 1 to 3", length(same) == 3L && all(same), paste(same, collapse = "/"))
add_check("the new arm differs from the arm with eBayes' defaults on part A units 1 to 3 (the change acts)", length(differs) == 3L && all(differs), paste(differs, collapse = "/"))

# --- 2. the 200 permutations -----------------------------------------------------------------------------------------------------------
ACC$units <- Filter(function(x) !x$part[[1L]] %in% c("S", "E"), ACC$units)   # the instrument units are not part of the count
smoke_rows <- do.call(rbind, c(list(u, ux)))
wr(smoke_rows, "instrument-units.tsv")
ACC$grp <- list(); ACC$secs <- list()
ONLY_TESTS <- "voom_tr"
done <- NULL
t_units <- proc.time()[["elapsed"]]
done <- run_spec(parse_spec("A:0:1-200"))
add_check("the job ran every unit of part A (1 to 200) before the ceiling", isTRUE(done), paste(round(proc.time()[["elapsed"]] - t_units), "s"))

# --- 3. the count ----------------------------------------------------------------------------------------------------------------------
all_units <- do.call(rbind, ACC$units)
v <- all_units[all_units$part == "A" & all_units$test == "voom_tr", ]
n_perm <- length(unique(v$unit)); n_err <- sum(v$status != "ok"); n_any <- sum(v$n_bh_sig > 0, na.rm = TRUE)
add_check("200 permutations, one row each, none an error row", n_perm == 200L && nrow(v) == 200L && n_err == 0L, paste(n_perm, "units,", n_err, "error rows"))
limit <- as.integer(stats::qbinom(0.99, 200L, K347$alpha))
ci <- stats::binom.test(n_any, n_perm)$conf.int
a3 <- data.frame(test = "limma-voom, eBayes(trend = TRUE, robust = TRUE)", permutations = n_perm, with_discovery = n_any, limit = limit,
    pass = n_any <= limit, ci_low = ci[[1L]], ci_high = ci[[2L]], kit406_voom_defaults = 7L, kit406_default_test = 175L, kit406_rank = 5L)
wr(a3, "A3-voom-trend-robust.tsv")
cat("A3 (limma-voom, trend = TRUE, robust = TRUE):", n_any, "of", n_perm, "permutations with a discovery; limit", limit, if (n_any <= limit) "pass" else "fail",
    sprintf("; exact interval %.4f to %.4f", ci[[1L]], ci[[2L]]), "; KIT-406 with eBayes defaults: 7 of 200\n")
finish()
