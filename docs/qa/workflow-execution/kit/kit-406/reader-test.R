# KIT-406: the reader (reader.R) on synthetic tables that hit each reading and each terminal outcome. Base R only.
# Rscript reader-test.R   (exit status 1 when an assertion fails)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "rules.R")); source(file.path(here, "reader.R"))
idx <- function(unit) as.integer(sub("^.*-([0-9]+)$", "\\1", unit))
size_of <- function(unit) ifelse(startsWith(unit, "A-perm"), 50L, as.integer(sub("^B-n([0-9]+)-.*$", "\\1", unit)))

#' Synthetic job tables for the counted layout (a, b, c, d units). rate_def / rate_oth: raw p < 0.05 rate per share group of the default test and of the others;
#' a3_k: permutations (of the first ones) with a discovery per test; b_disc: draws with a discovery per size and test; det: detection at 1.5-fold per test.
synth <- function(a = 200L, b = 100L, c = 100L, d = 100L, rate_def = c(.05, .10, .15, .30, .60), rate_oth = rep(.05, 5), ngenes = c(7540L, 3564L, 1478L, 284L, 68L),
                  a3_k = c(default = 60L, voom = 2L, weighted = 8L, rank = 2L), dec = c(weighted = .05, rank = .05, default = .05, voom = .05),
                  b_disc = list(`6` = c(default = 3L, voom = 2L, weighted = 1L), `10` = c(default = 4L, voom = 4L, weighted = 2L, rank = 2L), `20` = c(default = 12L, voom = 2L, weighted = 5L, rank = 3L)),
                  det = c(default = .60, voom = .58, rank = .30, weighted = .55), d_split_k = 5L, rej_fun = NULL, seed = 1L) {
    set.seed(seed)
    ex <- k406_expected(a, b, c, d); ex$status <- "ok"; ex$n_bh_sig <- 0L; ex$n_calls <- NA_integer_; ex$calls_unchanged <- NA_integer_
    i <- idx(ex$unit)
    pa <- ex$part == "A"; ex$n_bh_sig[pa] <- as.integer(i[pa] <= a3_k[ex$test[pa]])
    pb <- ex$part == "B" & ex$variant == "plain"
    ex$n_bh_sig[pb] <- mapply(function(sz, t, k) as.integer(k <= b_disc[[as.character(sz)]][[t]]), size_of(ex$unit[pb]), ex$test[pb], i[pb])
    pd <- ex$part == "D" & startsWith(ex$unit, "D-split"); ex$n_bh_sig[pd] <- as.integer(i[pd] <= d_split_k)
    ad <- ex$part == "B" & ex$variant == "added"; ex$n_calls[ad] <- 100L; ex$calls_unchanged[ad] <- 5L
    units <- ex[, c("part", "unit", "variant", "test", "status", "n_bh_sig", "n_calls", "calls_unchanged")]
    gr <- function(part, unit, test, set, ngr, nge, rate) data.frame(part = part, unit = unit, test = test, set = set, group = seq_len(ngr), isA = FALSE, n_genes = nge,
        rej05 = if (is.null(rej_fun)) stats::rbinom(ngr, nge, rate) else rej_fun(test, idx(unit), set, seq_len(ngr), nge), n_unmatched = 0L, stringsAsFactors = FALSE)
    grp <- list()
    for (k in seq_len(a)) for (t in K406_TESTS) {
        u <- sprintf("A-perm-%03d", k)
        grp[[length(grp) + 1L]] <- gr("A", u, t, "share", 5L, ngenes, if (t == "default") rate_def else rate_oth)
        grp[[length(grp) + 1L]] <- gr("A", u, t, "decile", 10L, 1000L, dec[[t]])
    }
    for (u in unique(ex$unit[ex$part == "D"])) for (t in unique(ex$test[ex$unit == u])) grp[[length(grp) + 1L]] <- gr("D", u, t, "share", 5L, ngenes, rate_oth)
    grp <- do.call(rbind, grp)
    bu <- unique(ex[ex$part == "B" & ex$variant == "added", c("unit", "test")])
    chg <- do.call(rbind, lapply(seq_len(nrow(bu)), function(r) data.frame(part = "B", unit = bu$unit[r], test = bu$test[r], fc = c(1.25, 1.5, 2), n_declared = 400L, n_in_filter = 395L,
        n_called = as.integer(round(400 * det[[bu$test[r]]] * c(.5, 1, 1.4))))))
    curve <- data.frame(unit = unique(ex$unit[ex$part == "C"]), calls_default = 10L, n_common = 5L, n_default_only = 3L, n_default_only_flag = 1L)
    nm <- c("reproduction: the default test reproduces the stored counts of the first 100 permutations exactly (83 of 100 with a discovery)", "reproduction: the KIT-347 curve draws use KIT-347's stored seeds (400)",
        "reproduction: the default test reproduces the stored n_bh_sig and n_tested of every curve draw exactly (400)", "reproduction: the full-size real-label count is 6,987 of 12,934", "selftest: x")
    checks <- data.frame(check = nm, ok = TRUE, detail = "", stringsAsFactors = FALSE)
    list(units = units, grp = grp, chg = chg, curve = curve, checks = checks)
}
write_scn <- function(L, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    nm <- c(units = "units.tsv", grp = "grp-counts.tsv", chg = "changed.tsv", curve = "curve.tsv", checks = "checks.tsv")
    for (k in names(nm)) if (!is.null(L[[k]])) utils::write.table(L[[k]], file.path(dir, nm[[k]]), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    dir
}
run <- function(L, dir, a, b, c, d) { write_scn(L, dir); k406_read(dir, c(a = a, b = b, c = c, d = d)) }
oc <- function(res, rule, pat, test = NULL, size = NULL) { x <- res$decision; x <- x[x$rule == rule & grepl(pat, x$clause, fixed = TRUE), ]
    if (!is.null(test)) x <- x[x$test == test, ]; if (!is.null(size)) x <- x[!is.na(x$size) & x$size == size, ]; if (nrow(x)) x$outcome[[1L]] else NA_character_ }
tmp <- file.path(tempdir(), "k406-reader-test")
CK <- list(); chk <- function(name, ok, detail = "") { CK[[length(CK) + 1L]] <<- data.frame(check = name, ok = isTRUE(ok), detail = as.character(detail), stringsAsFactors = FALSE) }

# S1: the gradient present, alternatives flat, a default test that fails A3, the weighted fit admitted, a boundary at 20 per group
L1 <- synth(); r1 <- run(L1, file.path(tmp, "s1"), 200, 100, 100, 100)
chk("S1: A1 met", identical(oc(r1, "A1", "all clauses"), "met"), oc(r1, "A1", "all clauses"))
chk("S1: A2 met", identical(oc(r1, "A2", "all clauses"), "met"), oc(r1, "A2", "all clauses"))
chk("S1: A3 default fail, the others pass", identical(c(oc(r1, "A3", "permutations", "default"), oc(r1, "A3", "permutations", "voom"), oc(r1, "A3", "permutations", "weighted"), oc(r1, "A3", "permutations", "rank")), c("fail", "pass", "pass", "pass")))
chk("S1: B2 met (weighted admitted)", identical(oc(r1, "B2", "all clauses"), "met"), oc(r1, "B2", "all clauses"))
chk("S1: B1 default at 6 and 10, limma-voom at 20 and 50, boundary 20", identical(c(oc(r1, "B1", "pre-selected", size = 6), oc(r1, "B1", "pre-selected", size = 10), oc(r1, "B1", "pre-selected", size = 20), oc(r1, "B1", "pre-selected", size = 50), oc(r1, "B1", "boundary")),
    c("default", "default", "voom", "voom", "20")), paste(r1$decision$outcome[r1$decision$rule == "B1"], collapse = ","))
chk("S1: D1 pass; part C printed; the default test's rows held (it fails A3), the others released", identical(oc(r1, "D1", "splits", "default"), "pass") && identical(oc(r1, "C", "calls"), "printed") && all(r1$tables$C$held_default) && !any(r1$tables$C$held_voom), oc(r1, "D1", "splits", "default"))
chk("S1: terminal T1", identical(r1$terminal$terminal, "T1"), r1$terminal$reason)
# S2: no gradient (A1 not met), no useful alternative (B1 back to the owner), D1 fail
L2 <- synth(det = c(default = .60, voom = .30, rank = .30, weighted = .30), d_split_k = 20L, seed = 2L,
    rej_fun = function(test, i, set, groups, nge) as.integer(round(nge * .05)))   # every test rejects the same genes: no gradient, no gap
r2 <- run(L2, file.path(tmp, "s2"), 200, 100, 100, 100)
chk("S2: A1 not met", identical(oc(r2, "A1", "all clauses"), "not met"), oc(r2, "A1", "all clauses"))
chk("S2: A2 closure not decided when no group has a gap of 0.005", identical(oc(r2, "A2", "closure of the gap by voom", "voom"), "not decided"), oc(r2, "A2", "closure of the gap by voom", "voom"))
chk("S2: B1 back to the owner at 20 per group", identical(oc(r2, "B1", "pre-selected", size = 20), "back to the owner"), oc(r2, "B1", "pre-selected", size = 20))
chk("S2: D1 fail", identical(oc(r2, "D1", "splits", "default"), "fail"), oc(r2, "D1", "splits", "default"))
# S3: a borderline gap in a small table: not decided
L3 <- synth(a = 8L, b = 2L, c = 1L, d = 2L, ngenes = rep(1000L, 5), a3_k = c(default = 0L, voom = 0L, weighted = 0L, rank = 0L), b_disc = list(`6` = c(default = 0L, voom = 0L, weighted = 0L), `10` = c(default = 0L, voom = 0L, weighted = 0L, rank = 0L), `20` = c(default = 0L, voom = 0L, weighted = 0L, rank = 0L)),
    rej_fun = function(test, i, set, groups, nge) { if (set == "decile") return(rep(50L, length(groups))); r <- rep(50L, 5L); if (test == "default") r[3L] <- if (i %% 2L == 0L) 150L else 50L; r })
r3 <- run(L3, file.path(tmp, "s3"), 8, 2, 1, 2)
chk("S3: the group-3 gap clause is not decided (estimate 0.05 above 0.04, interval crossing)", identical(oc(r3, "A1", "group 3 at least 0.04"), "not decided"), oc(r3, "A1", "group 3 at least 0.04"))
# terminal outcomes
L <- L1; L$units <- L$units[!(L$units$part == "B" & L$units$test == "voom" & startsWith(L$units$unit, "B-n06")), ]
r <- run(L, file.path(tmp, "t2a"), 200, 100, 100, 100)
chk("T2: missing rows (limma-voom at 6 per group) leave B1 not read, the rest read", identical(r$terminal$terminal, "T2") && identical(oc(r, "B1", "size 6"), "not read") && identical(oc(r, "A1", "all clauses"), "met"), r$terminal$reason)
L <- L1; k <- which(L$units$part == "C")[1:3]; L$units$status[k] <- "error: boom"
r <- run(L, file.path(tmp, "t2b"), 200, 100, 100, 100)
chk("T2: error rows in part C are listed and part C is not read; A, B and D1 stay read", identical(r$terminal$terminal, "T2") && nrow(r$tables$errors) == 3L && identical(oc(r, "C", "calls"), "not read") && identical(oc(r, "D1", "splits", "default"), "pass"), r$terminal$reason)
L <- L1; L$checks$ok[L$checks$check == "reproduction: the full-size real-label count is 6,987 of 12,934"] <- FALSE
r <- run(L, file.path(tmp, "t2c"), 200, 100, 100, 100)
chk("T2: a failed full-size reproduction affects part C only", identical(r$terminal$terminal, "T2") && identical(oc(r, "A1", "all clauses"), "met") && identical(oc(r, "C", "calls"), "not read"), r$terminal$reason)
L <- L1; L$checks$ok[1L] <- FALSE
r <- run(L, file.path(tmp, "t3"), 200, 100, 100, 100)
chk("T3: the first-100 reproduction fails; no part is read", identical(r$terminal$terminal, "T3") && !any(r$decision$rule %in% c("A1", "A2", "A3", "B1", "B2", "D1")), r$terminal$reason)
L <- list(units = NULL, grp = NULL, chg = NULL, curve = NULL, checks = L1$checks)
r <- run(L, file.path(tmp, "t4"), 200, 100, 100, 100)
chk("no budget failure and nothing read: terminal none (instrument failure, back to the owner), not T4", identical(r$terminal$terminal, "none"), r$terminal$reason)
L <- list(units = NULL, grp = NULL, chg = NULL, curve = NULL, checks = rbind(L1$checks, data.frame(check = "the job ran every unit of its spec before the ceiling", ok = FALSE, detail = "")))
r <- run(L, file.path(tmp, "t4b"), 200, 100, 100, 100)
chk("T4: nothing could be read and a job stopped at its ceiling", identical(r$terminal$terminal, "T4"), r$terminal$reason)
L <- L1; L$checks$ok[1L] <- FALSE; L$checks <- rbind(L$checks, data.frame(check = "the job ran every unit of its spec before the ceiling", ok = FALSE, detail = ""))
r <- run(L, file.path(tmp, "t4c"), 200, 100, 100, 100)
chk("a ceiling stop of the check job before the reproduction reads T4 (back to the owner), not T3", identical(r$terminal$terminal, "T4"), r$terminal$reason)
L <- L1; L$checks <- rbind(L$checks, data.frame(check = "the job ran every unit of its spec before the ceiling", ok = FALSE, detail = ""))
r <- run(L, file.path(tmp, "t2d"), 200, 100, 100, 100)
chk("T2: a job that stopped at its ceiling", identical(r$terminal$terminal, "T2"), r$terminal$reason)
# B1 tie rule (owner, VAL-946): the default among the tied best stays; a tie among other tests only is not decided
tied_L <- function(det) synth(b_disc = list(`6` = c(default = 3L, voom = 2L, weighted = 1L), `10` = c(default = 4L, voom = 4L, weighted = 2L, rank = 2L), `20` = c(default = 11L, voom = 2L, weighted = 5L, rank = 3L)), det = det, a3_k = c(default = 60L, voom = 2L, weighted = 8L, rank = 2L))
r <- run(tied_L(c(default = .60, voom = .60, rank = .30, weighted = .55)), file.path(tmp, "tie1"), 200, 100, 100, 100)
chk("B1 tie with the default among the tied best at 20: the default stays", identical(oc(r, "B1", "pre-selected", size = 20), "default"), paste(oc(r, "B1", "pre-selected", size = 20), oc(r, "B1", "boundary")))
r <- run(tied_L(c(default = .50, voom = .60, rank = .30, weighted = .60)), file.path(tmp, "tie2"), 200, 100, 100, 100)
chk("B1 tie among other tests only (voom and weighted) at 20: not decided, back to the owner", identical(oc(r, "B1", "pre-selected", size = 20), "not decided") && any(grepl("owner", r$decision$note[which(r$decision$rule == "B1" & grepl("pre-selected", r$decision$clause, fixed = TRUE) & r$decision$size %in% 20L)], fixed = TRUE)), oc(r, "B1", "pre-selected", size = 20))
# I406-02: an error row of the weighted fit in part A: B2 not read, B1 read without the weighted fit; an error row of a 6-per-group yeast draw: D1 still read
L <- L1; k <- which(L$units$part == "A" & L$units$test == "weighted" & L$units$unit == "A-perm-005"); L$units$status[k] <- "error: boom"
r <- run(L, file.path(tmp, "w1"), 200, 100, 100, 100)
chk("an error row of the weighted fit in part A: B2 not read, B1 read without the weighted fit, T2", identical(oc(r, "B2", "all clauses"), "not read") && !is.na(oc(r, "B1", "pre-selected", size = 20)) && !identical(oc(r, "B1", "pre-selected", size = 20), "not read") && !("weighted" %in% r$tables$B$test) && identical(r$terminal$terminal, "T2"), paste(oc(r, "B2", "all clauses"), oc(r, "B1", "pre-selected", size = 20), r$terminal$terminal))
L <- L1; k <- which(L$units$unit == "D-n06-draw-003" & L$units$test == "default"); L$units$status[k] <- "error: boom"
r <- run(L, file.path(tmp, "d6"), 200, 100, 100, 100)
chk("an error row in a 6-per-group yeast draw leaves D1 read, T2", identical(oc(r, "D1", "splits", "default"), "pass") && identical(r$terminal$terminal, "T2"), r$terminal$reason)
# I406-07: a failed smoke check of a test: the rules that use the test are not read
L <- L1; L$checks <- rbind(L$checks, data.frame(check = "smoke: voom reproduces KIT-362's stored rows of permutations 1 and 2", ok = FALSE, detail = "x"))
r <- run(L, file.path(tmp, "smoke"), 200, 100, 100, 100)
chk("a failed smoke check of limma-voom: A1, A3 of voom and B1 are not read, T2", identical(oc(r, "A1", "all clauses"), "not read") && identical(oc(r, "A3", "permutations", "voom"), "not read") && identical(oc(r, "B1", "size 20"), "not read") && identical(r$terminal$terminal, "T2"), r$terminal$reason)
# I406-01: two runs for one job: only the last run's folder is read; a superseded complete result stops the reading
two <- file.path(tmp, "two"); dir.create(two, recursive = TRUE, showWarnings = FALSE)
L <- L1; L$units$status[which(L$units$part == "C")[1:4]] <- "error: boom"; L$checks$ok[2L] <- FALSE
write_scn(L, file.path(two, "100", "k406-all")); writeLines("driver exit 1 after 100 s from job start", file.path(two, "100", "k406-all", "driver-exit.txt"))
write_scn(L1, file.path(two, "200", "k406-all")); writeLines("driver exit 0 after 100 s from job start", file.path(two, "200", "k406-all", "driver-exit.txt"))
dirs2 <- file.path(two, c("100", "200"), "k406-all")
sel <- k406_select(dirs2, c("100", "200")); r <- k406_read(sel$keep, c(a = 200, b = 100, c = 100, d = 100))
chk("two runs for one job: the first (error rows, a failed check) is superseded and not read; the second alone gives T1 without double counting",
    identical(sel$keep, dirs2[2L]) && nrow(sel$superseded) == 1L && !sel$superseded$complete_result && nrow(r$tables$errors) == 0L && identical(r$terminal$terminal, "T1"), r$terminal$reason)
write_scn(L1, file.path(two, "100", "k406-all")); writeLines("driver exit 0 after 100 s from job start", file.path(two, "100", "k406-all", "driver-exit.txt"))
msg <- tryCatch({ k406_select(dirs2, c("100", "200")); "" }, error = function(e) conditionMessage(e))
chk("a superseded folder that was a complete result stops with two complete results for the job", grepl("two complete results for job k406-all", msg, fixed = TRUE), msg)
k406_write(r1, file.path(tmp, "out")); chk("the decision files are written", all(file.exists(file.path(tmp, "out", c("decision.tsv", "terminal.tsv", "table-B.tsv", "table-C.tsv", "table-D_counts.tsv", "table-completeness.tsv")))))
ck <- do.call(rbind, CK); print(ck[, c("check", "ok", "detail")], right = FALSE)
if (!all(ck$ok)) { cat("READER TEST FAILED\n"); quit(status = 1L) }
cat("reader test ok:", nrow(ck), "checks\n")
