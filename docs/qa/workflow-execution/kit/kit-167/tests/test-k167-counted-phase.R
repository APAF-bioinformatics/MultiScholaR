# The counted analogue of T-LP-1 (K167D-06): the harness's real valRunPhase(phase = "counted") runs the nine invocations of
# the draft plan on synthetic cells (the real draft declaration, the pinned code files, the real `unitTruth`; only the
# data-touching entry points are stubbed), then the counted reader decides from the published tables. Refusals are asserted
# on behaviour: a run with another commit expectation, and a run that lacks a cell, give no result.

STUB_COUNTED <- '
K167_STUB_ORDER <- k167AccOrder()   # the arm own accession order: the installed package (K167D-20)
k167StubDummy <- function() "%s"
K167_STUB_CHK <- readRDS("%s")
prepareInputs <- function(data_dir, work_dir) {
    cons <- unique(K167_CONSTRUCTIONS[, c("unit", "reference", "kind", "n_keys")])
    units <- lapply(stats::setNames(cons$unit, cons$unit), function(u)
        list(files = list(fasta = k167StubDummy()), contrasts = c(map = "map")))
    feats <- do.call(rbind, lapply(seq_len(nrow(cons)), function(i) {
        prefix <- if (cons$kind[[i]] == "main") "M" else "D"
        data.frame(assay = "all", feature_id = k167UnitKey(cons$unit[[i]], sprintf("%%s%%06d", prefix, seq_len(cons$n_keys[[i]]))),
                   stringsAsFactors = FALSE)
    }))
    ck <- k167CheckUnits(K167_CHECK_SET)
    for (u in ck$unit) units[[u]] <- list(files = list(fasta = k167StubDummy()), contrasts = c(map = "map"))
    feats <- rbind(feats, data.frame(assay = "all", feature_id = paste0(ck$unit, "|result"), stringsAsFactors = FALSE))
    list(units = units, features = feats)
}
k167StubTruth <- function(unit) {
    row <- unique(K167_CONSTRUCTIONS[K167_CONSTRUCTIONS$unit == unit, c("kind", "n_keys")])
    n <- row$n_keys[[1L]]
    set.seed(nchar(unit) * 1000 + n)
    src <- sample(K167_STUB_ORDER, n)
    if (row$kind[[1L]] == "main") {
        kind <- sample(c("a", "c_orig", "c_copy", "b", "d", "e", "f", "grp"), n, replace = TRUE,
                       prob = c(0.55, 0.05, 0.03, 0.11, 0.05, 0.05, 0.05, 0.11))
        rate <- ifelse(kind %%in%% c("a", "c_orig", "c_copy", "d", "e", "f"), sample(c(0.02, 0.05, 0.1, 0.2), n, TRUE), NA)
        indel <- ifelse(is.na(rate), NA, sample(0:1, n, TRUE))
        cls <- k167ClassOf(kind, src, rate, indel)
        keys <- k167UnitKey(unit, sprintf("M%%06d", seq_len(n)))
    } else {
        kind <- ifelse(runif(n) < 0.1, "grp", "h1")
        cls <- paste0(kind, "|", src)
        keys <- k167UnitKey(unit, sprintf("D%%06d", seq_len(n)))
    }
    data.frame(key = keys, class = cls, expected = NA_real_, truth_status = ifelse(kind == "grp", "excluded", "scored"),
               kind = kind, src = src, stringsAsFactors = FALSE)
}
k167VerifiedUnit <- function(unit, fasta) unit
k167UnitTruth <- function(con, unit) k167StubTruth(unit)
mapArm <- function(unit, inputs) {
    t <- k167StubTruth(unit)
    n <- nrow(t)
    status <- ifelse(t$kind %%in%% c("a", "c_orig"), sample(c("one_to_one", "one_to_one", "no_hit"), n, TRUE),
              ifelse(t$kind == "c_copy", "many_to_one", ifelse(t$kind %%in%% c("d", "e", "f"), "below_threshold",
                     sample(c("one_to_one", "no_hit"), n, TRUE))))
    one <- status == "one_to_one"
    partner <- ifelse(one, ifelse(runif(n) < 0.995, t$src, sample(K167_STUB_ORDER, n, TRUE)), NA_character_)
    da <- data.frame(feature_id = t$key, assay = "all", contrast = "map",
                     log2fc = ifelse(one, match(partner, k167AccOrder()), NA_integer_),
                     p = ifelse(one, runif(n, 0.3, 1), 1), s_own = ifelse(one, 0, 1),
                     call_statistic = status, called_own = one, mean_expression = NA_real_, stringsAsFactors = FALSE)
    k167EncodeDa(da)
}
chkArm <- function(unit, inputs) k167ChkRow(unit, K167_STUB_CHK[[unit]])
'

test_that("T-CP-1: the nine counted invocations run through valRunPhase on synthetic cells and the counted reader decides from the published tables", {
    skip_if_not_installed("msrval")
    skip_if_not_installed("MultiScholaR")
    D <- file.path(k167Dir(), "evidence", "counted-draft")
    skip_if_not(file.exists(file.path(k167Dir(), "constructions-counted.R")), "constructions-counted.R is not generated yet")
    decl <- msrval:::valReadDeclaration(file.path(D, "declaration.json"))
    root <- withr::local_tempdir()
    withr::local_envvar(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    rdr <- k167Source("counted-reader.R")
    for (f in c("plan-reader.R", "gate-f7.R", "gate-v9.R", "checks.R", "arms-k167.R", "construct-v8.R", "score-k167.R")) {
        e <- k167Source(f)
        for (n in ls(e, all.names = TRUE)) assign(n, get(n, e), rdr)
    }
    plan <- utils::read.delim(file.path(D, "design-invocations.tsv"), colClasses = "character")
    exp <- utils::read.delim(file.path(D, "expected-cells.tsv"), colClasses = "character")
    chk_units <- exp$unit[exp$arm == "chk"]
    texts <- stats::setNames(vapply(chk_units, function(u) {
        s <- rdr$k167UnitStrain(u)
        v <- function(...) rdr$k167ChkText(...)
        switch(sub("_.*$", "", u),
               v1 = v(0L, list(self_missing = 0L, group_not_tie = 0L, unlisted_long = 0L)),
               v2 = v(0L, list(rows = 10L)), v3 = v(5L, list(rows = 10L)), v5 = v(10L, list(evaluable = 1L, resolved_share = "1.000000", same_share = "0.800000", ci_low = "0.5", ci_high = "0.9",
                            cat_same_partner = 8L, cat_different_partner = 2L,
                            protein_categories = rdr$k167PackList(sprintf("WP_%03d.1", 1:10), rep(c("same_partner", "different_partner"), c(8, 2))))),
               v4 = {
                   e4 <- rbind(utils::read.delim(file.path(k167Dir(), "expected-v4.tsv"), colClasses = "character"),
                               utils::read.delim(file.path(k167Dir(), "v4-retrieval", "expected-v4b.tsv"), colClasses = "character"))
                   e4 <- e4[startsWith(e4$item, paste0(s, ".")), ]
                   v(nrow(e4), stats::setNames(as.list(e4$expected), e4$item))
               },
               v6 = v(900L, list(rows = 1000L, decision_sha256 = paste0("d", s, if (grepl("tantan", u)) "T" else ""), full_sha256 = paste0("f", s),
                                 status_counts = "one_to_one=900,no_hit=100", cpu_model = "TestCPU", avx512f = "FALSE")),
               v9 = v(800L, c(list(share = "0.9", control = "0.01", supported = 797L, v9b_equal = 8L, v9b_n = 10L, decision_sha256 = paste0("d", s)),
                              stats::setNames(as.list(sprintf("%.17g", 0.90 + 0.001 * (1:20))), sprintf("del_%02d", 1:20)),
                              list(unsupported = rdr$k167PackList(sprintf("WP_%03d.1", 1:3), sprintf("R%03d", 1:3)),
                                   v9b_diff = rdr$k167PackList(sprintf("WP_%03d.1", 4:5), sprintf("R%03d", 4:5), c("abc", "xyz"), c("ABD", "xyw"))))),
               v10 = v(500L, list(reproduced = 490L)))
    }, ""), chk_units)
    rds <- file.path(root, "chk.rds"); saveRDS(as.list(texts), rds)
    dummy <- file.path(root, "dummy.txt"); writeLines("x", dummy)
    writeLines(sprintf(STUB_COUNTED, dummy, rds), file.path(root, "stub-ticket.R"))
    regimes <- msrval::valClassifierRegimes(msrval:::valReadDeclaration(file.path(k167Dir(), "evidence", "lifecycle", "declaration.json")),
                                            file.path(k167Dir(), "evidence"))
    manifest <- msrval::valReadManifest(file.path(k167Dir(), "evidence", "lifecycle", "inputs.tsv"))
    where <- function(p) { c(file.path(D, p), file.path(k167Dir(), p), file.path(k167Dir(), "v4-retrieval", p),
                             file.path(k167Dir(), "evidence", "lifecycle", p))[file.exists(c(file.path(D, p), file.path(k167Dir(), p),
                                                                                           file.path(k167Dir(), "v4-retrieval", p),
                                                                                           file.path(k167Dir(), "evidence", "lifecycle", p)))][1L] }
    code_paths <- normalizePath(vapply(decl$code, function(x) where(x$path), ""))
    sha <- function(p) msrval:::valSha256(p)
    hex40 <- strrep("a", 40L)
    code <- list(package_commit = hex40, release_commit = decl$release_commit, product_tree_identical = TRUE,
                 harness = list(commit = hex40, tree = strrep("b", 40L)),
                 declaration = list(stage = "counted", commit = strrep("c", 40L), sha256_md = sha(file.path(D, "declaration.md")),
                                    sha256_json = sha(file.path(D, "declaration.json"))),
                 code_files = lapply(code_paths, function(p) list(path = p, sha256 = sha(p))),
                 helpers_extracted = list(), environment_check = list())
    stub <- file.path(root, "stub-ticket.R")
    runs <- file.path(root, "val-out", "runs")
    data_dir <- file.path(root, "val-data"); dir.create(data_dir)
    status <- vapply(seq_len(nrow(plan)), function(i) {
        ds <- Filter(function(d) identical(d$id, plan$dataset[[i]]), decl$datasets)[[1L]]
        units <- msrval::valUnits(file.path(D, ds$units$table))
        work <- file.path(root, paste0("work-", plan$request[[i]])); dir.create(work)
        tryCatch({
            msrval::valRunPhase(phase = "counted", decl = decl, dataset = plan$dataset[[i]], units = units, label = plan$request[[i]],
                                code_files = c(code_paths, stub), data_dir = data_dir, work_dir = normalizePath(work),
                                out_dir = file.path(root, "val-out"), chunks = 2L, arms = plan$arms[[i]], unit_ids = NULL,
                                manifest = manifest, code = code, pkg_root = ".", regimes = regimes,
                                ticket_coverage = attr(regimes, "ticket_coverage"))
            "completed"
        }, error = function(e) paste0(class(e)[[1L]], ": ", conditionMessage(e)))
    }, "")
    expect_true(all(status == "completed"), info = paste(plan$request, status, collapse = "\n"))
    skip_if_not(all(status == "completed"), "an invocation was refused; reported above")
    read_runs <- stats::setNames(lapply(plan$request, function(r) rdr$k167ReadRun(file.path(runs, r))), plan$request)
    v8 <- do.call(rbind, lapply(c("UP000000625", "UP000008816", "UP000000265", "UP000000750"), function(r)
        data.frame(unit = utils::read.delim(file.path(D, sprintf("units-v8_%s.tsv", r)), colClasses = "character")$unit, reference = r)))
    e4 <- rbind(utils::read.delim(file.path(k167Dir(), "expected-v4.tsv"), colClasses = "character"),
                utils::read.delim(file.path(k167Dir(), "v4-retrieval", "expected-v4b.tsv"), colClasses = "character"))
    lin <- rdr$k167V7LinuxLines(do.call(rbind, lapply(read_runs, function(r) r$calls[, c("unit", "call_statistic")])))
    win <- sub("^KIT167 linux", "KIT167 win", lin)
    pv <- read_runs[[1L]]$provenance
    expect <- list(phase = "counted", package_commit = pv$package_commit, harness_tree = pv$harness_tree, declaration_commit = pv$declaration_commit)
    res <- rdr$k167CountedDecide(read_runs, plan, exp, expect, e4, regimes, win, v8)
    expect_true(res$ok)
    expect_identical(res$v7$result, "identical")
    expect_identical(nrow(res$v4), 76L)
    expect_identical(sort(names(res$e8)), sort(c("UP000000625", "UP000008816", "UP000000265", "UP000000750")))
    expect_match(paste(res$lines, collapse = "\n"), "E8A per-seed rate limit 0.01", fixed = TRUE)
    # refusals on behaviour
    expect_error(rdr$k167CountedDecide(read_runs, plan, exp, modifyList(expect, list(declaration_commit = "other")), e4, regimes, win, v8), "no result")
    short <- read_runs
    short[["c-checks_det"]]$cells <- short[["c-checks_det"]]$cells[-1L, ]
    expect_error(rdr$k167CountedDecide(short, plan, exp, expect, e4, regimes, win, v8), "no result")
    expect_identical(rdr$k167CountedDecide(read_runs, plan, exp, expect, e4, regimes, win[-1L], v8)$v7$result, "no_result")

    # K167D-14: the pinned command line, run on the published folders laid out as the frozen stage (`evidence/counted` beside
    # `evidence/lifecycle`), gives V9 `pass` and a clean exit; with the regimes evidence missing it stops instead of reporting no_decision.
    stage <- file.path(root, "evidence", "counted")
    dir.create(stage, recursive = TRUE)
    dir.create(file.path(root, "evidence", "lifecycle"))
    for (f in c("declaration.json", "declaration.md", "design-invocations.tsv", "expected-cells.tsv")) file.copy(file.path(D, f), stage)
    for (x in decl$code) file.copy(where(x$path), file.path(stage, x$path))
    for (f in c("ticket-coverage.tsv", "ticket-coverage-cells.tsv")) file.copy(file.path(k167Dir(), "evidence", "lifecycle", f), file.path(root, "evidence", "lifecycle", f))
    winlog <- file.path(root, "win.log")
    writeLines(paste0("2026-12-18T03:00:00.0000000Z ", win), winlog)
    cli <- function(..., at = stage, runs_dir = runs) {
        out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(file.path(at, "counted-reader.R"), runs_dir, at, pv$package_commit,
                                       pv$harness_tree, pv$declaration_commit, winlog, ...), stdout = TRUE, stderr = TRUE,
                                       env = paste0("R_LIBS=", paste(.libPaths(), collapse = .Platform$path.sep))))
        list(out = out, status = attr(out, "status") %||% 0L)
    }
    `%||%` <- function(a, b) if (is.null(a)) b else a
    ok <- cli(file.path(root, "lists"))
    expect_identical(ok$status, 0L, info = paste(utils::tail(ok$out, 5L), collapse = "\n"))
    expect_true(any(grepl("^v9_B36: .*: pass$", ok$out)), info = paste(utils::tail(ok$out, 12L), collapse = "\n"))
    expect_false(any(grepl("no_decision", ok$out)))
    expect_true(file.exists(file.path(root, "lists", "e8h_false_pairs_UP000000625.tsv")))
    # K167D-20: the arms ran with the installed package's accession order, so the reader's lists reproduce metrics.tsv
    m_all <- do.call(rbind, lapply(read_runs, `[[`, "metrics"))
    u625 <- v8$unit[v8$reference == "UP000000625"]
    pub_wrong <- sum(vapply(m_all$status[m_all$metric == "e8a" & m_all$unit %in% u625], function(x) rdr$k167E8ParseStatus(x)[["wrong"]], 1))
    listed <- utils::read.delim(file.path(root, "lists", "e8a_wrong_pairs_UP000000625.tsv"), colClasses = "character")
    expect_identical(nrow(listed), as.integer(pub_wrong))
    expect_gt(nrow(listed), 0L)
    expect_true(file.exists(file.path(root, "lists", "v9_unsupported_pairs_B36.tsv")))
    expect_true(file.exists(file.path(root, "lists", "v5_protein_categories_KPC2.tsv")))
    # a reader whose accession order is not the arms' must stop, not publish a contradicting list
    other <- file.path(root, "evidence", "counted-other-order")
    dir.create(other)
    file.copy(list.files(stage, full.names = TRUE), other)
    cat("\nK167_ACC_ORDER <- rev(k167AccOrder())\n", file = file.path(other, "score-k167.R"), append = TRUE)
    wrong_order <- cli(file.path(root, "lists-other"), at = other)
    expect_false(identical(wrong_order$status, 0L))
    expect_true(any(grepl("metrics.tsv gives", wrong_order$out)), info = paste(utils::tail(wrong_order$out, 5L), collapse = "\n"))
    # K167D-22: the verdicts are printed first; only the V8 lists are "no result" and no V8 list file is written
    expect_true(any(grepl("^v9_B36: .*: pass$", wrong_order$out)) && any(grepl("^V1 ", wrong_order$out)))
    expect_true(any(grepl("^V8 lists: no result \\(", wrong_order$out)))
    expect_false(file.exists(file.path(root, "lists-other", "e8a_wrong_pairs_UP000000625.tsv")))
    expect_true(file.exists(file.path(root, "lists-other", "v9_unsupported_pairs_B36.tsv")))
    # one V8 scored table removed (as when the harness withholds an oversized one): verdicts, no E8 lists, non-zero exit
    held <- file.path(root, "runs-held")
    dir.create(held)
    file.copy(list.files(runs, full.names = TRUE), held, recursive = TRUE)
    unlink(grep("v8", list.files(held, "scored.tsv.gz", recursive = TRUE, full.names = TRUE), value = TRUE)[[1L]])
    no_scored <- cli(file.path(root, "lists-held"), runs_dir = held)
    expect_false(identical(no_scored$status, 0L))
    expect_true(any(grepl("^v9_B36: .*: pass$", no_scored$out)))
    expect_true(any(grepl("^V8 lists: no result", no_scored$out)))
    # a changed V9 decision hash: verdicts printed, the V9 lists "no result"
    hashed <- file.path(root, "runs-hash")
    dir.create(hashed)
    file.copy(list.files(runs, full.names = TRUE), hashed, recursive = TRUE)
    cf <- file.path(hashed, "c-checks_core", "calls.tsv")
    ct <- readLines(cf)
    ct[grepl("^v9_B36\\t", ct)] <- sub("decision_sha256=dB36", "decision_sha256=other", ct[grepl("^v9_B36\\t", ct)])
    writeLines(ct, cf)
    bad_hash <- cli(file.path(root, "lists-hash"), runs_dir = hashed)
    expect_false(identical(bad_hash$status, 0L))
    expect_true(any(grepl("^v9_B36: .*: pass$", bad_hash$out)))
    expect_true(any(grepl("^V9 and V9b lists: no result", bad_hash$out)))
    expect_false(file.exists(file.path(root, "lists-hash", "v9_unsupported_pairs_B36.tsv")))
    file.remove(file.path(root, "evidence", "lifecycle", "ticket-coverage.tsv"))
    bad <- cli()
    expect_false(identical(bad$status, 0L))
    expect_false(any(grepl("no_decision", bad$out)))
})
