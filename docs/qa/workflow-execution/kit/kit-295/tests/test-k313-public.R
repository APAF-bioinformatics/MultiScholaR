# KIT-313 section 5.1 (public harness changes): the option ids first_pass_nulls_s075, _s050, _s025, _s010 and _legacy, the arm
# override of the share, the route readers' check fields and the sidecar ruv-check.json, and the scorer pin check. Synthetic
# fixtures only (the package's own e2e fixtures); no public data, no lifecycle send. Run from the package root by
# `fixture-test.R <out dir> test-k313-public.R` (K295_ROOT is set by it).
root <- Sys.getenv("K295_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
fixtureCell <- utils::getFromNamespace("valFixtureCell", "msrval")

SHARE_IDS <- c(first_pass_nulls_s075 = 0.75, first_pass_nulls_s050 = 0.50, first_pass_nulls_s025 = 0.25, first_pass_nulls_s010 = 0.10)
ROUTES <- c("prot_lfq", "prot_dia_limpa", "trx_screen", "lipid_canonical", "metab_lc")

test_that("K313-1: each share id is the design first_pass_nulls with the share carried by the arm; the legacy id sets the earlier markers", {
    for (route in ROUTES) {
        prefix <- if (startsWith(route, "prot")) "normalization-" else "norm-"
        for (id in names(SHARE_IDS)) {
            b <- k295Arm(id, route)
            expect_identical(b$share, SHARE_IDS[[id]], info = paste(route, id))
            expect_identical(b$arm$first_pass_share, SHARE_IDS[[id]], info = paste(route, id))
            inp <- msrval::valArmInputs(b$arm, route)
            expect_identical(inp$overrides[[paste0(prefix, "ruv_design")]], "first_pass_nulls", info = paste(route, id))
            expect_true(isTRUE(inp$options$MultiScholaR.ruv_design_panel), info = paste(route, id))
            expect_identical(b$ruv, k295Arm("first_pass_nulls", route)$ruv, info = paste(route, id))
        }
        legacy <- k295Arm("first_pass_nulls_legacy", route)
        expect_null(legacy$share, info = route)
        expect_identical(legacy$arm$options$MultiScholaR.ruv_first_pass_controls, "drop_top_25", info = route)
        expect_identical(legacy$arm$options$MultiScholaR.ruv_first_pass_estimator, "ruvg", info = route)
        expect_true(isTRUE(legacy$arm$options$MultiScholaR.ruv_design_panel), info = route)
        expect_identical(legacy$arm$overrides[[paste0(prefix, "ruv_design")]], "first_pass_nulls", info = route)
        expect_null(k295Arm("first_pass_nulls", route)$share, info = route)       # the counted option is unchanged
        for (id in names(K313_FIRST_PASS_SHARES)) {
            expect_identical(k295CellRuv(route, id), k295CellRuv(route, "first_pass_nulls"), info = paste(route, id))
        }
        expect_identical(k295CellRuv(route, "first_pass_nulls_legacy"), k295CellRuv(route, "first_pass_nulls"), info = route)
    }
    for (tag in c("proteomics", "transcriptomics", "other")) {
        for (id in K313_FIRST_PASS_OPTIONS) {
            expect_identical(k295WantsWFromDesign(tag, id), k295WantsWFromDesign(tag, "first_pass_nulls"), info = paste(tag, id))
        }
    }
    expect_error(k295Arm("first_pass_nulls_s099", "trx_screen"), "unknown option")
})

test_that("K313-2: the share override reaches every omic's default row for the run and is restored, also after an error", {
    ns <- asNamespace("MultiScholaR")
    before <- ns$ruvFirstPassDefaults()
    expect_true(all(before$share == 0.75))
    inside <- k313WithFirstPassShare(0.25, ns$ruvFirstPassDefaults())
    expect_true(all(inside$share == 0.25))
    expect_identical(inside$min, before$min)
    expect_identical(inside$omic, before$omic)
    expect_identical(ns$ruvFirstPassDefaults(), before)
    expect_error(k313WithFirstPassShare(0.10, stop("boom")), "boom")
    expect_identical(ns$ruvFirstPassDefaults(), before)
    expect_identical(k313WithFirstPassShare(NULL, ns$ruvFirstPassDefaults()), before)
    expect_identical(k313WithFirstPassShare(NULL, 7L), 7L)
})

test_that("K313-3: the check fields are read from a step record; the sidecar is at most 2 KB and valid JSON", {
    step <- list(ruv_design = "first_pass_nulls", ruv_first_pass_control_share = 0.5, ruv_first_pass_control_min = 0L,
                 ruv_first_pass_estimator = "RUVs", ruv_first_pass_variant = "least_changed", ruv_design_correlation = 0.31,
                 ruv_design_correlation_outcome = "below_bound", ruv_design_correlation_refusal_domain = "outside")
    f <- k313CheckFields(step)
    expect_identical(names(f), c("ruv_first_pass_control_share", "ruv_first_pass_control_min", "ruv_first_pass_estimator",
                                 "ruv_first_pass_variant", "ruv_design_correlation", "ruv_design_correlation_outcome",
                                 "ruv_design_correlation_refusal_domain"))
    expect_identical(f$ruv_first_pass_control_share, "0.5")
    expect_identical(f$ruv_design_correlation_outcome, "below_bound")
    expect_null(k313CheckFields(list(ruv_design = "groups_all_features", ruv_control_count = 10L)))
    expect_null(k313CheckFields(NULL))
    arec <- list(steps = list(list(state = "norm", outcomes = list(ruv_control_count = 3L)),
                              list(state = "ruvs", outcomes = step)))
    r <- k313CheckFromRecord(arec)
    expect_identical(names(r), "ruvs")
    expect_identical(r$ruvs$ruv_first_pass_control_share, "0.5")
    expect_null(k313CheckFromRecord(list(steps = list(list(state = "a", outcomes = list(x = 1))))))
    path <- withr::local_tempfile(fileext = ".json")
    k313WriteCheckSidecar(path, list(trx = f), r)
    expect_lte(file.size(path), 2048L)
    j <- jsonlite::read_json(path)
    expect_identical(j$reader$trx$ruv_first_pass_control_share, "0.5")
    expect_identical(j$step_record$ruvs$ruv_design_correlation_outcome, "below_bound")
    big <- stats::setNames(rep(list(f), 40L), sprintf("step_%02d", 1:40))     # the step record alone exceeds 2 KB: it is dropped, the reader's fields stay
    k313WriteCheckSidecar(path, list(trx = f), big)
    expect_lte(file.size(path), 2048L)
    j <- jsonlite::read_json(path)
    expect_null(j$step_record)
    expect_identical(j$reader$trx$ruv_first_pass_control_share, "0.5")
    huge <- list(trx = stats::setNames(rep(list(f), 40L), sprintf("a%02d", 1:40)))     # the reader's fields alone exceed it: only the share and outcome stay
    k313WriteCheckSidecar(path, huge, NULL)
    expect_lte(file.size(path), 2048L)
    expect_true(jsonlite::validate(paste(readLines(path, warn = FALSE), collapse = "\n")))
})

test_that("K313-4: the scorer pin check passes on the kit-295 scorer and stops on a changed, missing or unlisted pin", {
    tab <- k313CheckScorerPins(root)
    pins <- readLines(file.path(root, "docs/qa/workflow-execution/kit/kit-313-public/scorer-pins.sha256"))
    expect_identical(nrow(tab), length(pins[nzchar(pins)]))
    expect_true(all(tab$status == "ok"))
    expect_true(all(c("scorer/scorer-cell.R", "scorer/scorer-lib.R", "scorer/scorer-run.R", "scorer/scorer-set.R") %in% tab$file))
    expect_true(all(c("../kit-159/harness/msrval/R/arms.R", "../kit-159/harness/msrval/R/driver.R", "../kit-159/harness/msrval/R/scripts.R",
                      "plan-writer.R", "plan-config.tsv") %in% tab$file))          # the msrval arms and the plan layer are pinned too (audit P-04, P-05)
    copy <- withr::local_tempdir()
    pin_rel <- "docs/qa/workflow-execution/kit/kit-313-public/scorer-pins.sha256"
    dir.create(file.path(copy, dirname(pin_rel)), recursive = TRUE)
    file.copy(file.path(root, pin_rel), file.path(copy, pin_rel))
    for (f in tab$file) {
        dest <- file.path(copy, K295_DIR, f)
        dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
        file.copy(file.path(root, K295_DIR, f), dest)
    }
    expect_true(all(k313CheckScorerPins(copy)$status == "ok"))
    cell <- file.path(copy, K295_DIR, "scorer/scorer-cell.R")
    cat("# changed\n", file = cell, append = TRUE)
    expect_error(k313CheckScorerPins(copy), class = "k313_scorer_pin")
    expect_error(k313CheckScorerPins(copy), "scorer-cell[.]R differs")
    file.copy(file.path(root, K295_DIR, "scorer/scorer-cell.R"), cell, overwrite = TRUE)
    unlink(file.path(copy, K295_DIR, "scorer/scorer-set.R"))
    expect_error(k313CheckScorerPins(copy), "scorer-set[.]R missing", class = "k313_scorer_pin")
    expect_error(k313CheckScorerPins(copy, pins = file.path(copy, "no-such-pins")), class = "k313_scorer_pin")
})

# One run of a fixture cell through the harness' own cell path: the arm, the share override and the completion hook with a record folder.
runShare <- function(route, option, env, forced = list()) {   # `env`: the test block's environment, which owns the folder until the block ends
    cell <- fixtureCell(route, root)
    built <- k295Arm(option, route)
    cell$script <- k295AdjustScript(cell$script, route, option)
    out <- withr::local_tempdir(.local_envir = env)
    rec <- file.path(out, "rec"); dir.create(rec)
    res <- k313WithFirstPassShare(built$share, msrval::valRunWorkflow(
        cell$script, cell$files, cell$design, arm = built$arm, helpers = msrval::valGuiHelpers(root),
        forced_inputs = utils::modifyList(cell$forced_inputs, forced), uniprot_cache = cell$uniprot_cache,
        annotation = if (identical(cell$omic, "proteomics")) list(expected = "none"),
        tables_dir = NULL, work_dir = file.path(out, "work"), roles = list(), pkg_root = root,
        on_complete = function(ctx) k295Hook(ctx, route, option, out, rec), record_messages = TRUE))
    list(res = res, out = out, rec = rec)
}
steps_text <- function(r) paste(r$res$steps$step, r$res$steps$outcome, r$res$steps$message, collapse = "; ")

test_that("K313-5: transcriptomics fixture: the share reaches the app, the controls follow it, the check fields are read; the legacy cell runs the earlier rule", {
    options <- c("first_pass_nulls_s075", "first_pass_nulls_s050", "first_pass_nulls_legacy", "first_pass_nulls")   # four cells: the run is budgeted (3 core-h for the pair)
    here <- environment()
    got <- lapply(options, function(option) runShare("trx_screen", option, here))
    names(got) <- options
    for (option in names(got)) expect_identical(got[[option]]$res$exit, "completed", info = paste(option, steps_text(got[[option]])))
    check <- function(option) got[[option]]$res$value$k_trx$ruv_check
    count <- function(option) suppressWarnings(as.integer(got[[option]]$res$value$k_trx$ruv_control_count))
    for (id in c("first_pass_nulls_s075", "first_pass_nulls_s050")) {
        expect_identical(check(id)$ruv_first_pass_control_share, format(SHARE_IDS[[id]]), info = id)
        expect_false(is.null(check(id)$ruv_design_correlation_outcome), info = id)
        expect_false(is.null(check(id)$ruv_first_pass_estimator), info = id)
        expect_false(is.na(count(id)), info = id)
    }
    expect_identical(check("first_pass_nulls")$ruv_first_pass_control_share, "0.75")       # the counted option: the default row
    expect_identical(count("first_pass_nulls_s075"), count("first_pass_nulls"))
    expect_true(count("first_pass_nulls_s050") < count("first_pass_nulls_s075"))
    n_genes <- length(readLines(file.path(got$first_pass_nulls_s050$out, "matrix_pre_ruv.tsv"))) - 1L
    message("K313-5 trx fixture genes in matrix_pre_ruv: ", n_genes, "; controls by share: ",
            paste(sprintf("%s=%d", names(got), vapply(names(got), count, 1L)), collapse = ", "))
    expect_null(check("first_pass_nulls_legacy"))      # the earlier rule records no check fields (VAL-592)
    expect_identical(got$first_pass_nulls_legacy$res$value$k_trx$ruv_design, "first_pass_nulls")
    expect_identical(count("first_pass_nulls_legacy"), count("first_pass_nulls_s075"))
    expect_true(file.exists(file.path(got$first_pass_nulls_s050$rec, "ruv-check.json")))
    sc <- file.path(got$first_pass_nulls_s050$rec, "ruv-check.json")
    expect_lte(file.size(sc), 2048L)
    expect_identical(jsonlite::read_json(sc)$reader$trx$ruv_first_pass_control_share, "0.5")
    lsc <- file.path(got$first_pass_nulls_legacy$rec, "ruv-check.json")
    if (file.exists(lsc)) expect_null(jsonlite::read_json(lsc)$reader$trx)       # nothing to read under the earlier rule
})

test_that("K313-6: proteomics fixture: the share reaches the app, the saved step value's check fields are read, the control set follows the share where RUV was applied", {
    here <- environment()
    r050 <- runShare("prot_lfq", "first_pass_nulls_s050", here)
    expect_identical(r050$res$exit, "completed", info = steps_text(r050))
    ck <- r050$res$value$k_proteomics$ruv_check
    expect_identical(ck$ruv_first_pass_control_share, "0.5")
    expect_false(is.null(ck$ruv_design_correlation_outcome))
    r075 <- runShare("prot_lfq", "first_pass_nulls_s075", here)
    expect_identical(r075$res$exit, "completed", info = steps_text(r075))
    expect_identical(r075$res$value$k_proteomics$ruv_check$ruv_first_pass_control_share, "0.75")
    # the control set the step used (a logical over the proteins in the saved value): present only where RUV was applied
    kp <- list(s050 = r050$res$value$k_proteomics, s075 = r075$res$value$k_proteomics)
    n <- lapply(kp, function(k) suppressWarnings(as.integer(k$control_set_n)))
    m <- lapply(kp, function(k) suppressWarnings(as.integer(k$control_set_features)))
    message("K313-6 prot fixture: ruv_applied s050=", kp$s050$ruv_applied, " s075=", kp$s075$ruv_applied, "; control set n=", n$s050, "/", n$s075,
            " of features ", m$s050, "/", m$s075)
    applied <- identical(kp$s050$ruv_applied, "TRUE") && identical(kp$s075$ruv_applied, "TRUE")   # a step that applied no RUV holds no control set (a placeholder of length 1)
    if (applied && !anyNA(c(n$s050, n$s075, m$s050, m$s075))) {
        expect_true(n$s050 < n$s075)
        keep <- utils::getFromNamespace("ruvFirstPassKeepCount", "MultiScholaR")
        expect_lte(n$s050, keep(m$s050, 0.5, 0L, "ceiling"))
        expect_lte(n$s075, keep(m$s075, 0.75, 0L, "ceiling"))
        expect_gt(n$s075, 0L)
    } else {
        message("K313-6: share recorded, control count not observable on the classic proteomics route (RUV is not applied on this fixture: the saved value holds no control set; K313-9 runs the control-set check with k typed)")
    }
})

test_that("K313-9: proteomics, classic and DIA with limpa, RUV applied (k typed as 1): the control set follows the share by ruvFirstPassKeepCount (audit P-03)", {
    keep <- utils::getFromNamespace("ruvFirstPassKeepCount", "MultiScholaR")
    here <- environment()
    for (route in c("prot_lfq", "prot_dia_limpa")) {
        got <- lapply(c(first_pass_nulls_s050 = "first_pass_nulls_s050", first_pass_nulls_s075 = "first_pass_nulls_s075"),
                      function(o) runShare(route, o, here, forced = list(ruv_k_rule = "user", ruv_k_user = 1)))
        kp <- lapply(got, function(g) g$res$value$k_proteomics)
        for (o in names(got)) expect_identical(got[[o]]$res$exit, "completed", info = paste(route, o, steps_text(got[[o]])))
        message("K313-9 ", route, ": ruv_applied ", paste(vapply(kp, function(k) as.character(k$ruv_applied), ""), collapse = "/"), "; reason ",
                paste(vapply(kp, function(k) as.character(k$ruv_not_applied_reason), ""), collapse = "/"), "; control set n ",
                paste(vapply(kp, function(k) as.character(k$control_set_n), ""), collapse = "/"), " of features ",
                paste(vapply(kp, function(k) as.character(k$control_set_features), ""), collapse = "/"))
        for (o in names(kp)) expect_identical(kp[[o]]$ruv_applied, "TRUE", info = paste(route, o, "RUV applied"))
        n <- vapply(kp, function(k) suppressWarnings(as.integer(k$control_set_n)), 0L)
        m <- vapply(kp, function(k) suppressWarnings(as.integer(k$control_set_features)), 0L)
        if (!anyNA(c(n, m))) {
            expect_identical(m[[1L]], m[[2L]], info = route)
            # the tested proteins T (those with a first-pass p-value) are not observable; both counts must come from one T not above the features,
            # and T equal to the features is the complete case
            tested <- seq_len(m[[1L]])
            fits <- tested[vapply(tested, function(t) keep(t, 0.5, 0L, "ceiling") == n[["first_pass_nulls_s050"]] && keep(t, 0.75, 0L, "ceiling") == n[["first_pass_nulls_s075"]], NA)]
            message("K313-9 ", route, ": tested proteins consistent with both counts: ", if (length(fits)) paste(range(fits), collapse = " to ") else "none",
                    "; features ", m[[1L]], "; complete case ", m[[1L]] %in% fits)
            expect_true(length(fits) > 0L, info = route)
            expect_gt(n[["first_pass_nulls_s075"]], n[["first_pass_nulls_s050"]])
        }
    }
})

test_that("K313-7: metabolomics fixture: the per-assay record carries the check fields when the kernel gives factors", {
    r <- runShare("metab_lc", "first_pass_nulls_s050", environment())
    expect_true(r$res$exit %in% c("completed", "refused"), info = steps_text(r))
    if (identical(r$res$exit, "completed") && !isTRUE(r$res$value$assay_without_factors)) {
        fa <- r$res$value$k_omics$factors
        shares <- unlist(lapply(fa, function(a) a$ruv_check$ruv_first_pass_control_share))
        message("K313-7 metab fixture: assays with factors ", length(fa), ", assays with check fields ", length(shares))
        expect_true(length(shares) > 0L)
        expect_true(all(shares == "0.5"))
    } else {
        message("K313-7 metab fixture: no assay with factors on this fixture (", r$res$exit, "): the omics reader is not exercised")
    }
})

test_that("K313-8: the lifecycle checker reads counts, check fields, refusals, the legacy metrics, the pre-RUV state and the pins; each fault is a FAIL", {
    source(file.path(root, "docs/qa/workflow-execution/kit/kit-313-public/lifecycle-check-lib.R"))
    unit <- "qbatch-X"; n <- 200L
    dir <- withr::local_tempdir()
    cd <- file.path(dir, "count"); sd <- file.path(dir, "score"); rd <- file.path(dir, "ref")
    for (d in c(cd, sd, rd)) dir.create(d)
    counts <- c(first_pass_nulls_s075 = 150L, first_pass_nulls_s050 = 100L, first_pass_nulls_s025 = 50L, first_pass_nulls_s010 = 20L,
                first_pass_nulls_legacy = 150L, none = NA_integer_)
    mk <- function(option, count, check, outcome = "completed", stat = "0.01", pre = "m1") {
        d <- file.path(cd, unit, "records", k313LcRunName(unit, option)); dir.create(d, recursive = TRUE)
        ck <- if (check) list(ruv_first_pass_control_share = format(K313_LC_SHARES[[option]]), ruv_design_correlation_outcome = "below_bound", ruv_design_correlation = stat)
        rec <- list(run = option, option = option, outcome = outcome, refusal_class = if (identical(outcome, "completed")) "NA" else "omics_ruv_factors_refused",
                    matrix_pre_ruv_sha256 = pre, pre_ruv = list(sha256 = "p1"), tables = list(list(table = "matrix_pre_ruv.tsv", rows = n)),
                    ruv_record = list(k_trx = list(k = "2", ruv_applied = "TRUE", ruv_control_count = if (!is.na(count)) as.character(count), ruv_check = ck)))
        jsonlite::write_json(rec, file.path(d, "record.json"), auto_unbox = TRUE, null = "null", na = "string")
        if (check) writeLines("{}", file.path(d, "ruv-check.json"))
    }
    build <- function(counts, checks, outcomes = list(), stats = list(), pres = list()) {
        unlink(file.path(cd, unit), recursive = TRUE)
        for (o in names(counts)) mk(o, counts[[o]], checks[[o]], outcomes[[o]] %||% "completed", stats[[o]] %||% "0.01", pres[[o]] %||% "m1")
    }
    checks <- stats::setNames(c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE), names(counts))
    build(counts, checks)
    met <- function(run, v) data.frame(run = run, set = "s", unit = unit, level = "q", option = "o", variant = "", design = "", measure = c("calls_calls", "truth_tpr", "seconds"),
                                       assay = "", contrast = "", detail = "", value = c(v, "0.5", "12.5"), status = "computed", stringsAsFactors = FALSE)
    ref <- rbind(met(k313LcRunName(unit, "first_pass_nulls"), "100"), met(k313LcRunName(unit, "none"), "90"))
    utils::write.table(ref, file.path(rd, sprintf("metrics-%s.tsv", unit)), sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(data.frame(run = "r", option = "first_pass_nulls", pre_sha256 = "p1", matrix_pre_sha256 = "m1", stringsAsFactors = FALSE),
                       file.path(rd, sprintf("records-summary-%s.tsv", unit)), sep = "\t", quote = FALSE, row.names = FALSE)
    src <- data.frame(file = c(sprintf("metrics-%s.tsv", unit), sprintf("records-summary-%s.tsv", unit)), source = "x", source_sha256 = "s",
                      copy_sha256 = vapply(c(sprintf("metrics-%s.tsv", unit), sprintf("records-summary-%s.tsv", unit)), function(f) digest::digest(file = file.path(rd, f), algo = "sha256"), ""),
                      stringsAsFactors = FALSE)
    utils::write.table(src, file.path(rd, "reference-sources.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    writeNew <- function(legacy_value, none_value = "90") {
        new <- rbind(met(k313LcRunName(unit, "first_pass_nulls_legacy"), legacy_value), met(k313LcRunName(unit, "none"), none_value))
        new$value[new$measure == "seconds"] <- "99"      # a measurement of the runner: never compared
        utils::write.table(new, file.path(sd, "metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    writeNew("100")
    for (d in c(cd, sd)) utils::write.table(data.frame(file = "scorer/scorer-lib.R", sha256 = "x", status = "ok"), file.path(d, "scorer-pins.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    verdicts <- function() { r <- k313LifecycleCheck(cd, sd, rd, unit); r$verdict[r$verdict == "FAIL"] <- paste0("FAIL:", r$check[r$verdict == "FAIL"], ":", r$item[r$verdict == "FAIL"]); r }
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_true(all(r$verdict == "PASS"), info = paste(r$check[r$verdict != "PASS"], r$item[r$verdict != "PASS"], collapse = "; "))
    expect_true(all(c("control_count_equals_expected", "check_fields_present", "no_refusal", "legacy_metrics_exact", "pre_ruv_equals_counted", "scorer_pins_ok", "reference_hash") %in% r$check))
    expect_identical(sum(attr(r, "metrics")$equal), 2L)       # calls_calls and truth_tpr; seconds is left out
    bad <- counts; bad[["first_pass_nulls_s050"]] <- 99L; build(bad, checks)
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_identical(r$item[r$verdict == "FAIL"], "first_pass_nulls_s050")
    expect_identical(r$check[r$verdict == "FAIL"], "control_count_equals_expected")
    build(counts, replace(checks, "first_pass_nulls_s025", FALSE))
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_true(all(r$check[r$verdict == "FAIL"] %in% c("check_fields_present", "sidecar_present")) && any(r$verdict == "FAIL"))
    build(counts, checks, list(first_pass_nulls_s010 = "refused"))
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_identical(r$check[r$verdict == "FAIL"], "no_refusal")
    build(counts, checks); writeNew("101")
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_identical(r$check[r$verdict == "FAIL"], "legacy_metrics_exact")
    expect_identical(sum(!attr(r, "metrics")$equal), 1L)
    writeNew("100")
    # audit P-07: a share cell without the joint-check statistic (no factor estimated) is a FAIL, and k is reported
    build(counts, checks, stats = list(first_pass_nulls_s025 = "NA"))
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_identical(r$check[r$verdict == "FAIL"], "check_fields_present")
    expect_identical(r$item[r$verdict == "FAIL"], "first_pass_nulls_s025")
    build(counts, checks)
    expect_true(grepl("k=2 applied=TRUE", k313LifecycleCheck(cd, sd, rd, unit)$detail[k313LifecycleCheck(cd, sd, rd, unit)$check == "check_fields_present"][1L], fixed = TRUE))
    # audit P-08: the none comparison is a FAIL when its metrics differ, and its per-metric table is returned
    writeNew("100", "91")
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_identical(r$check[r$verdict == "FAIL"], "none_metrics_exact")
    expect_identical(sum(!attr(r, "metrics_none")$equal), 1L)
    expect_identical(nrow(attr(r, "metrics_none")), 2L)
    writeNew("100")
    expect_identical(sum(attr(k313LifecycleCheck(cd, sd, rd, unit), "metrics_none")$equal), 2L)
    # the pre-RUV state of a cell that differs from the counted one is a FAIL
    build(counts, checks, pres = list(first_pass_nulls_s010 = "m2"))
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_identical(r$check[r$verdict == "FAIL"], "pre_ruv_equals_counted")
    expect_identical(r$item[r$verdict == "FAIL"], "first_pass_nulls_s010")
    build(counts, checks)
    # a pin that differs in the score job is a FAIL
    utils::write.table(data.frame(file = "scorer/scorer-lib.R", sha256 = "x", status = "differs"), file.path(sd, "scorer-pins.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_identical(r$check[r$verdict == "FAIL"], "scorer_pins_ok")
    expect_identical(r$item[r$verdict == "FAIL"], "score")
    utils::write.table(data.frame(file = "scorer/scorer-lib.R", sha256 = "x", status = "ok"), file.path(sd, "scorer-pins.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    unlink(file.path(cd, unit, "records", k313LcRunName(unit, "none"), "record.json"))
    r <- k313LifecycleCheck(cd, sd, rd, unit)
    expect_true(any(r$check == "cell_present" & r$verdict == "FAIL"))
    cat("changed\n", file = file.path(rd, sprintf("metrics-%s.tsv", unit)), append = TRUE)
    expect_true(any(k313LifecycleCheck(cd, sd, rd, unit)$check == "reference_hash" & k313LifecycleCheck(cd, sd, rd, unit)$verdict == "FAIL"))
})
