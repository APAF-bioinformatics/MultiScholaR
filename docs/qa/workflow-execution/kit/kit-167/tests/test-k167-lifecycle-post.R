# Lifecycle rerun 4 audit (K167S-10): the post-cell stage of the lifecycle was never reached. This test runs the harness's real
# valRunPhase(phase = "lifecycle") for both invocations (v8 map, checks chk) on synthetic cells with the real declaration and the
# pinned code files; only the data-touching entry points are replaced by a stub sourced last (the construction and its truth
# table, the mapping and the check arms). The real `unitTruth` runs. At r1.3 the v8 invocation is refused val_publish_forbidden
# ("coverage.tsv has an undeclared class": the v8 truth is `scored` and every class carries the key's accession).

STUB_TEXT <- '
K167_ACC_ORDER <- sprintf("P%%05d", 1:3000)
k167StubDummy <- function() "%s"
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
    src <- sample(K167_ACC_ORDER, n)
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
    partner <- ifelse(one, ifelse(runif(n) < 0.98, t$src, sample(K167_ACC_ORDER, n, TRUE)), NA_character_)
    cand <- runif(n) < 0.3
    da <- data.frame(feature_id = t$key, assay = "all", contrast = "map",
                     log2fc = ifelse(one, match(partner, k167AccOrder()), NA_integer_),
                     p = ifelse(one, runif(n, 0.3, 1), 1), s_own = ifelse(one, 0, 1),
                     call_statistic = paste0(status, ifelse(cand, "|cand", "")), called_own = one,
                     mean_expression = NA_real_, stringsAsFactors = FALSE)
    k167EncodeDa(da)
}
chkArm <- function(unit, inputs) {
    prim <- c(v1_UP000000750 = 0, v2_shuffle_s0 = 0, v2_reverse_s0 = 0, v3_cross_s0 = 393, v4_toy = 0, v5_toy = 1246,
              v6_HKU419_map_t4 = 1574, v6_HKU419_map_t1 = 1574, v6_HKU419_tantan_t4 = 1574, v9_toy = 12, v10_s0 = 1245,
              v7_s0 = 1)[[unit]]
    k167ChkRow(unit, k167ChkText(prim, list(n_tested = 1600, decision_sha256 = "abc123")))
}
'

runLifecycleInvocation <- function(inv, root, lc_dir, decl, regimes, manifest) {
    ds <- Filter(function(d) identical(d$id, inv$dataset), decl$datasets)[[1L]]
    units <- msrval::valUnits(file.path(lc_dir, ds$units$table))
    work <- file.path(root, paste0("work-", inv$label))
    dir.create(work)
    data_dir <- file.path(root, "val-data")
    dir.create(data_dir, showWarnings = FALSE)
    stub <- file.path(root, "stub-ticket.R")
    code_paths <- normalizePath(file.path(lc_dir, vapply(decl$code, function(x) x$path, character(1))))
    sha <- function(p) msrval:::valSha256(p)
    hex40 <- strrep("a", 40L)
    code <- list(package_commit = hex40, release_commit = decl$release_commit, product_tree_identical = TRUE,
                 harness = list(commit = hex40, tree = hex40),
                 declaration = list(stage = "lifecycle", commit = hex40, sha256_md = sha(file.path(lc_dir, "declaration.md")),
                                    sha256_json = sha(file.path(lc_dir, "declaration.json"))),
                 code_files = lapply(code_paths, function(p) list(path = p, sha256 = sha(p))),
                 helpers_extracted = list(), environment_check = list())
    tryCatch({
        msrval::valRunPhase(phase = "lifecycle", decl = decl, dataset = inv$dataset, units = units, label = inv$label,
                            code_files = c(code_paths, stub), data_dir = data_dir, work_dir = normalizePath(work),
                            out_dir = file.path(root, "val-out"), chunks = 2L, arms = inv$arms, unit_ids = NULL,
                            manifest = manifest, code = code, pkg_root = ".", regimes = regimes,
                            ticket_coverage = attr(regimes, "ticket_coverage"))
        "completed"
    }, error = function(e) paste0(class(e)[[1L]], ": ", conditionMessage(e)))
}

test_that("T-LP-1: both lifecycle invocations of the declaration run to the end on synthetic cells, with provenance and hashes", {
    skip_if_not_installed("msrval")
    lc_dir <- file.path(k167Dir(), "evidence", "lifecycle")
    if (!file.exists(file.path(lc_dir, "declaration.json"))) stop("no lifecycle declaration in this tree", call. = FALSE)
    decl <- msrval:::valReadDeclaration(file.path(lc_dir, "declaration.json"))
    root <- withr::local_tempdir()
    withr::local_envvar(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))   # the chunk processes load msrval from here
    dummy <- file.path(root, "dummy.txt")
    writeLines("x", dummy)
    writeLines(sprintf(STUB_TEXT, dummy), file.path(root, "stub-ticket.R"))
    regimes <- msrval::valClassifierRegimes(decl, file.path(k167Dir(), "evidence"))
    manifest <- msrval::valReadManifest(file.path(lc_dir, decl$inputs$path))
    v8 <- runLifecycleInvocation(list(label = "k167-lc-v8", dataset = "v8_UP000000750", arms = "map"), root, lc_dir, decl,
                                 regimes, manifest)
    expect_identical(v8, "completed", info = v8)
    chk <- runLifecycleInvocation(list(label = "k167-lc-chk", dataset = "checks", arms = "chk"), root, lc_dir, decl,
                                  regimes, manifest)
    expect_identical(chk, "completed", info = chk)
    skip_if_not(identical(v8, "completed") && identical(chk, "completed"), "an invocation was refused; reported above")
    runs <- file.path(root, "val-out", "runs")
    for (lab in c("k167-lc-v8", "k167-lc-chk")) {
        rd <- file.path(runs, lab)
        expect_true(all(file.exists(file.path(rd, c("provenance.json", "outputs.sha256", "metrics.tsv", "cells.tsv")))))
        expect_false(file.exists(file.path(rd, "scored.tsv.gz")))
        o <- utils::read.table(file.path(rd, "outputs.sha256"), stringsAsFactors = FALSE)
        bad <- vapply(seq_len(nrow(o)), function(i) msrval:::valSha256(file.path(rd, o[i, 2L])) != o[i, 1L], NA)
        expect_false(any(bad))
        expect_true(all(utils::read.delim(file.path(rd, "metrics.tsv"))$blinded))
    }
    # K167S-12: the cells completed (an arm error would still leave arm_not_completed metric rows), the run-level
    # comparisons are four blinded paired_t rows, and the per-seed E8 rows are accepted by the kit's k167E8Decide
    cells8 <- utils::read.delim(file.path(runs, "k167-lc-v8", "cells.tsv"), stringsAsFactors = FALSE)
    expect_identical(sort(cells8$unit), c("UP000000750_s0_disjoint", "UP000000750_s0_main"))
    expect_true(all(cells8$arm == "map" & cells8$exit == "completed"))
    cellsc <- utils::read.delim(file.path(runs, "k167-lc-chk", "cells.tsv"), stringsAsFactors = FALSE)
    expect_identical(nrow(cellsc), 12L)
    expect_true(all(cellsc$arm == "chk" & cellsc$exit == "completed"))
    for (lab in c("k167-lc-v8", "k167-lc-chk")) {
        cmp <- utils::read.delim(file.path(runs, lab, "comparisons.tsv"), stringsAsFactors = FALSE)
        expect_identical(nrow(cmp), 4L)
        expect_true(all(cmp$method == "paired_t" & cmp$scope == "run_level" & cmp$outcome == "blinded"))
    }
    f7 <- k167Source("gate-f7.R")
    decided <- tryCatch(f7$k167E8Decide(file.path(runs, "k167-lc-v8", "metrics.tsv"),
                                        c("UP000000750_s0_main", "UP000000750_s0_disjoint")),
                        error = function(e) conditionMessage(e))
    expect_false(is.character(decided), info = if (is.character(decided)) decided else "")
    cov <- utils::read.delim(file.path(runs, "k167-lc-v8", "coverage.tsv"))
    expect_identical(nrow(cov), 0L)
    m <- utils::read.delim(file.path(runs, "k167-lc-v8", "metrics.tsv"), stringsAsFactors = FALSE)
    m <- m[m$arm == "map", ]
    expect_identical(sort(unique(m$metric)), c("e8a", "e8b", "e8c"))
    expect_identical(sort(unique(m$unit)), c("UP000000750_s0_disjoint", "UP000000750_s0_main"))
    mc <- utils::read.delim(file.path(runs, "k167-lc-chk", "metrics.tsv"), stringsAsFactors = FALSE)
    mc <- mc[mc$arm == "chk", ]
    expect_identical(nrow(mc), 12L)
    expect_true(all(is.finite(mc$value)))
    expect_true(all(grepl("^primary=", mc$status)))
})
