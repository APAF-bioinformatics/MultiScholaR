# KIT-295 blind lifecycle (7.1 L): one omic family on its smallest set, every option through
# completion, one induced failure (a contrast naming an absent group) and, for lipidomics, one induced
# refusal (an assay left with too few features for the factor count, class omics_ruv_factors_refused,
# reason ruv_k_not_estimated). Numeric content is not read: records carry outcome classes, k, rule,
# controls, hashes, counts and column names. Tables stay in RUNNER_TEMP.
# Usage: Rscript lifecycle.R <family> <ticket> <route> <unit> <dataset args as key=value;...> <out dir>
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
source("docs/qa/workflow-execution/kit/kit-295/k295-cell.R")    # the cell functions the blind checks below use (FT-10: they were not sourced here before)
source("docs/qa/workflow-execution/kit/kit-295/plan-writer.R")
k295Prelude()
source(file.path(K317_DIR, "k317-cache-lib.R"))
source(file.path(K317_DIR, "harness", "k317-harness-lib.R"))
# LC-10: the app's console output goes to a private file; only the summary at the end is printed
k295_private_log <- file.path(k295Tmp(), "val-private", "console.log")
dir.create(dirname(k295_private_log), recursive = TRUE, showWarnings = FALSE)
k295_sink <- file(k295_private_log, open = "wt")
sink(k295_sink, type = "output"); sink(k295_sink, type = "message")
options(error = function() {      # a failed script still says what failed (the error line only, masked to 300 characters)
    try(sink(type = "message"), silent = TRUE); try(sink(type = "output"), silent = TRUE)
    if (k317L0Mode()) {       # KIT-317 8.1 (i): nothing of the failure leaves the job but the class; the allowlist and the guard still run
        cls <- regmatches(geterrmessage(), regexpr("k317_[A-Za-z0-9_]+", geterrmessage()))
        if (!length(cls)) cls <- "script_error"
        if (!identical(cls, "k317_export_violation")) {   # a guard violation is not repopulated: the allowlist copy has already refused
            pub <- get0("out_public"); if (is.null(pub)) pub <- commandArgs(trailingOnly = TRUE)[[6L]]
            try(k317L0Finish(get0("out_root"), pub, failed = TRUE, error_class = cls), silent = TRUE)
        }
        cat("L0 script failed:", cls, "\n")
        quit(status = 1L)
    }
    all_ln <- readLines(k295_private_log, warn = FALSE)
    at <- grep("^Error|rror in|rror:", all_ln)
    ln <- if (length(at)) all_ln[unique(pmin(length(all_ln), c(at, at + 1L)))] else character()
    # the error lines only; written to the output too for the data sets whose inputs may be shown (KIT-160, 162, 168)
    msg <- substr(utils::tail(ln, 6L), 1L, 400L)
    cat(msg, sep = "\n")
    if (n %in% c(160L, 162L, 168L)) {
        writeLines(msg, file.path(out, "error-lines.txt"))
        writeLines(substr(utils::tail(readLines(k295_private_log, warn = FALSE), 40L), 1L, 300L), file.path(out, "console-tail.txt"))
    }
    quit(status = 1L)
})
k317SetupCheck()   # KIT-317 F-02 (L-01: after the error handler, so a refusal here is classed in L0): a missed or incomplete cache restore refuses (k317_cache_absent); no silent download
a <- commandArgs(trailingOnly = TRUE)
family <- a[[1L]]; n <- as.integer(a[[2L]]); route <- a[[3L]]; unit_id <- a[[4L]]; extra_s <- a[[5L]]; out <- a[[6L]]
only <- if (length(a) >= 7L) a[[7L]] else ""
k317CheckOnlyTokens(only)   # KIT-317 M-04: a token this script does not parse refuses (k317_unknown_token); it never runs as a different request
counted <- "counted" %in% strsplit(only, ";", fixed = TRUE)[[1L]]   # a counted unit: no alone, induced failure, induced refusal or trace cell   # "supplied": none and the supplied-controls arm only (a re-send of wave 2)
l0 <- k317L0Mode()      # KIT-317 8.1 (i): L0 export mode: every per-cell file stays under RUNNER_TEMP/val-private; only the allowlist is copied to `out_public` at the end
out_public <- out
if (l0) { out <- k317L0Private(out_public); options(warn = -1L) }   # KIT-317 M-01: the console of an L0 job carries no warning text
dir.create(out, recursive = TRUE, showWarnings = FALSE)
writeLines(c(k295Now(), commandArgs(trailingOnly = TRUE)), file.path(out, "started.txt"))
root <- normalizePath(".")
kit <- file.path(root, K295_KIT, sprintf("kit-%d", n))
t_start <- Sys.time()
twin_seed <- paste0(Sys.getenv("K434_TWIN_SEED"), Sys.getenv("K434_TWIN_SEEDS"))      # KIT-434 (a): a simulated twin of tmt_tech replaces the preparation's data and truth; nothing else changes
prep_file <- if (nzchar(twin_seed)) file.path(root, "docs/qa/workflow-execution/kit/kit-434/twin-prepare.R") else file.path(kit, "prepare.R")
env <- msrval::valTicketEnv(prep_file)
if (n == 160L) {
    # Lifecycle read 2, point 3: the run names of the deposited DIA-NN log (CC0, names only) are parsed with the
    # preparation's own parser before the 1.2 GB report is fetched or any cell runs; a refused name stops the job here
    d0 <- k295FetchTicket(160L, roles = "diann_log")
    log_file <- list.files(d0, "log[.]txt$", recursive = TRUE, full.names = TRUE)[[1L]]
    txt <- paste(readLines(log_file, warn = FALSE), collapse = "\n")
    nm <- unique(regmatches(txt, gregexpr("T20240509_LS_QPT015_4_[A-Za-z0-9_-]+", txt, perl = TRUE))[[1L]])
    nm <- unique(sub("_d$", "", nm))   # the log also writes each run with its ".d" turned into "_d": fold to the run name
    got <- tryCatch(env$parseRunNames(nm), error = function(e) e)
    k295Write(data.frame(names_in_log = length(nm), parsed = if (inherits(got, "error")) 0L else nrow(got),
                         refused = inherits(got, "error"), first_refused = if (inherits(got, "error")) substr(conditionMessage(got), 1L, 200L) else ""),
              file.path(out, "run-names-check.tsv"))
    if (inherits(got, "error") || !length(nm)) stop("run-name check failed before any cell: ", if (inherits(got, "error")) conditionMessage(got) else "no names in the log")
}
data_dir <- if (nzchar(twin_seed)) { d <- file.path(k295Tmp(), "val-private", "twin-data"); dir.create(d, recursive = TRUE, showWarnings = FALSE); d } else k295FetchTicket(n)
work_prep <- file.path(k295Tmp(), "val-private", sprintf("prep-%d", n))
extra <- list()
if (nzchar(extra_s) && extra_s != "-") {
    for (kv in strsplit(extra_s, ";", fixed = TRUE)[[1L]]) {
        p <- strsplit(kv, "=", fixed = TRUE)[[1L]]
        extra[[p[[1L]]]] <- k295ParseExtraValue(p[[2L]])
    }
}
if (n == 165L && !counted) extra <- list(datasets = "lipid_s0", unit_indices = list(lipid_s0 = 921L))  # the lifecycle's own index (KIT-299 3.1)
utils::capture.output(prep <- do.call(env$prepareInputs, c(list(data_dir, work_prep), extra)))
if (nzchar(twin_seed)) for (f in c("twin-draw.tsv", "draw-record.json")) for (src in list.files(work_prep, f, recursive = TRUE, full.names = TRUE)) file.copy(src, file.path(out, paste0(basename(dirname(src)), "-", f)), overwrite = TRUE)
if (nzchar(twin_seed) && file.exists(file.path(k295Tmp(), "k434-plumbing-failed"))) stop("k434_plumbing_check_failed: the two-seed check of this request failed; no cell runs", call. = FALSE)
units <- prep$units
# counted: the units of this request, from the `units=` token of `only`
unit_tok <- { t <- strsplit(only, ";", fixed = TRUE)[[1L]]; t <- t[startsWith(t, "units=")]; if (length(t)) sub("^units=", "", t[[1L]]) else "" }
unit_ids <- if (startsWith(unit_tok, "re:")) grep(sub("^re:", "", unit_tok), names(units), value = TRUE) else if (nzchar(unit_tok)) strsplit(unit_tok, ",", fixed = TRUE)[[1L]] else unit_id
if (!length(unit_ids)) stop("no unit of the request is prepared: ", unit_tok, call. = FALSE)
k295Write(data.frame(unit = unit_ids), file.path(out, "units-of-request.tsv"))
out_root <- out
for (unit_id in unit_ids) {
    out <- file.path(out_root, gsub("[^A-Za-z0-9_.-]", "_", unit_id)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
    if (is.null(units[[unit_id]])) stop(sprintf("unit %s not prepared", unit_id), call. = FALSE)
    unit <- units[[unit_id]]
    # the induced-refusal variant (lipidomics): the first assay cut to 15 features
    if (FALSE) {   # the 15-feature cut did not refuse (L-lipid-5); replaced by the fixture-proven two-id supplied list (wave 2)
        few <- unit
        f1 <- unit$files[["assay1"]]
        tab <- utils::read.delim(f1, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(),
                                 quote = "")
        cut <- file.path(k295Tmp(), "val-private", "few-assay1.tsv")
        utils::write.table(tab[seq_len(15L), ], cut, sep = "\t", quote = FALSE, row.names = FALSE)
        few$files[["assay1"]] <- cut
        few$unit <- paste0(unit_id, "-few")
        units[[few$unit]] <- few
    }
    units_rds <- file.path(k295Tmp(), "val-private", "units.rds")
    saveRDS(units, units_rds)
    cells_work <- file.path(k295Tmp(), "val-private", "cells")
    rec_out <- file.path(out, "records")
    Sys.setenv(K295_ROOT = root, K295_UNITS = units_rds, K295_PREP = prep_file,
               K295_WORK = cells_work, K295_OUT = rec_out)
    # the pure tests of the guard's evidence rule, the limpa record read and the record check run before any cell (FT is spent)
    if (!exists(".k295_pure_done", inherits = TRUE)) {     # once per process (a counted request loops over many units)
        pt <- testthat::test_file(file.path(root, K295_DIR, "tests", "test-k295-pure.R"), reporter = "silent", stop_on_failure = FALSE)
        ptd <- as.data.frame(pt)
        k295Write(ptd[, intersect(c("test", "nb", "failed", "skipped", "error", "warning"), names(ptd))], file.path(out, "pure-tests.tsv"))
        if (any(ptd$failed > 0L) || any(ptd$error)) stop("the pure tests failed before any cell: see pure-tests.tsv", call. = FALSE)
        .k295_pure_done <- TRUE
    }
    if (family == "lipidomics") Sys.setenv(K295_MESSAGES = "1")   # diagnostic: masked step messages in the record
    set_id <- if (!is.null(unit$dataset)) as.character(unit$dataset) else unit_id
    opts <- switch(family,
        proteomics = c("legacy_automatic", "legacy_manual", "groups_all_features", "first_pass_nulls", "none"),
        transcriptomics = c("legacy_automatic", "legacy_manual", "groups_all_features", "first_pass_nulls", "none"),
        c("legacy_automatic", "legacy_manual", "groups_all_features", "first_pass_nulls", "none"))
    # `only`: "core", "supplied", or ";"-separated tokens: opts=<design A options>, n2=<options under N2>, designb=<options with
    # technical replicates declared> (the owner's lipidomics and metabolomics sends of 2026-12-02)
    tok <- strsplit(only, ";", fixed = TRUE)[[1L]]
    tokval <- function(key) { t <- tok[startsWith(tok, paste0(key, "="))]; if (length(t)) strsplit(sub("^[a-z0-9]+=", "", t[[1L]]), ",", fixed = TRUE)[[1L]] else character() }
    if (length(tokval("opts"))) opts <- tokval("opts")
    n2_opts <- tokval("n2")
    designb_opts <- tokval("designb")
    bd_opts <- tokval("bd")        # KIT-317 S3 (provisional until KIT-314 lands): the options under design BD (the declared batch), variant N1
    bdn2_opts <- tokval("bdn2")    # the same, variant N2
    wx_opts <- tokval("wx")        # KIT-295 restart D5 (VAL-967): the supplementary cells that run the Wilcoxon rank-sum test (variant WX; `qbal` and `schurch-full` only, `k295DaTestFor`)
    replica_opts <- tokval("replica")   # KIT-317 L-05: the options of job b that job a also runs (their pre-RUV state must be identical across the two jobs)
    wants_supplied <- (family %in% c("proteomics", "lipidomics", "metabolomics") || grepl("^seqc", unit_id)) && !identical(only, "core")   # SEQC (transcriptomics) has supplied controls: the ratio-1 ERCC subgroup (KIT-297 3.3)
    if (identical(only, "core")) opts <- c("legacy_automatic", "groups_all_features", "none")   # none, a legacy and a design cell: the k reader
    if (length(tokval("opts")) && !("supplied_controls" %in% opts)) wants_supplied <- FALSE
    opts <- setdiff(opts, "supplied_controls")
    seed <- 20261201L
    runname <- function(u, o, induced = "", variant = "N1", design = "A") {
        gsub("[^A-Za-z0-9_.-]", "_", paste0(u, "@", o, ifelse(nzchar(induced), paste0("@", induced), ""),
                                             ifelse(variant == "N1", "", paste0("@", variant)),
                                             ifelse(design == "A", "", paste0("@design", design))))
    }
    mk <- function(u, o, induced = "", absent = "", ctl = "", variant = "N1", design = "A") {
        run <- runname(u, o, induced, variant, design)
        data.frame(cell = run, unit = u, run = run, arm = o, seed = seed, set = set_id, option = o, route = route,
                   controls_file = ctl, absent_group = absent, induced = induced, variant = variant, design = design,
                   da_test = k295DaTestFor(route, u, variant), stringsAsFactors = FALSE)
    }
    K295_SPECS <- NULL
    run_cells <- function(cells, k, tag) {
        K295_SPECS <<- rbind(K295_SPECS, cells)      # the cell specification (option, route, set, variant, design, induced) the results do not carry
        t0 <- Sys.time()
        res <- msrval::valRunCells(cells, file.path(root, K295_DIR, "k295-cell.R"), k = k, cell_minutes = 60,
                                   work_dir = file.path(k295Tmp(), "val-private", paste0("chunks-", gsub("[^A-Za-z0-9_.-]", "_", unit_id), "-", tag)),
                                   chunk_minutes = 200)
        attr(res, "wall") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        res
    }
    # A alone (one process) for f, then wave 1 in four chunks
    if (identical(only, "supplied")) {
        alone <- NULL
        wave1 <- run_cells(mk(unit_id, "none"), 1L, "wave1")
    } else if (identical(only, "core")) {      # the failure path and the k reader (lifecycle read 1, LC-03, LC-05)
        alone <- NULL
        wave1 <- run_cells(rbind(mk(unit_id, opts), mk(unit_id, "none", induced = "failure", absent = "ZZ")), 4L, "wave1")
    } else if (counted && "bdonly" %in% tok) {  # KIT-434: only the design-BD cells (batch_in_model and its `none` baseline); no design-A cells
        alone <- NULL
        wave1 <- run_cells(mk(unit_id, bd_opts, design = "BD"), 4L, "wave1")
    } else if (counted) {                       # a counted unit: every option, the variants and the designs; no induced cell
        alone <- NULL
        wave1 <- run_cells(rbind(mk(unit_id, opts[opts != "none"]), mk(unit_id, "none"),
                                 if (length(n2_opts)) mk(unit_id, n2_opts, variant = "N2"),
                                 if (length(designb_opts)) mk(unit_id, designb_opts, design = "B"),
                                 if (length(bd_opts)) mk(unit_id, bd_opts, design = "BD"),
                                 if (length(bdn2_opts)) mk(unit_id, bdn2_opts, variant = "N2", design = "BD"),
                                 if (length(wx_opts)) mk(unit_id, wx_opts, variant = "WX")),
                           4L, "wave1")
    } else {
        alone <- run_cells(mk(unit_id, "none", induced = "alone"), 1L, "alone")
        wave1 <- run_cells(rbind(mk(unit_id, opts[opts != "none"]), mk(unit_id, "none"),
                                 mk(unit_id, "none", induced = "failure", absent = "ZZ"),
                                 if (length(n2_opts)) mk(unit_id, n2_opts, variant = "N2"),
                                 if (length(designb_opts)) mk(unit_id, designb_opts, design = "B"),
                                 if (length(bd_opts)) mk(unit_id, bd_opts, design = "BD"),
                                 if (length(bdn2_opts)) mk(unit_id, bdn2_opts, variant = "N2", design = "BD")),
                           4L, "wave1")
    }
    # KIT-317 S3 (T-04 of the report filter, audit A5.4): the replica cells are the cells of the replica options in every design and variant
    # (design BD's `none` is a replica like design A's), not the design-A run name of each
    ropts <- if (length(replica_opts)) unique(c("none", replica_opts)) else character()
    if (length(ropts)) k295Write(data.frame(unit = unit_id, run = K295_SPECS$run[K295_SPECS$option %in% ropts & !nzchar(K295_SPECS$induced)], stringsAsFactors = FALSE), file.path(out, "replica-cells.tsv"))
    # wave 2: supplied controls from the pre-RUV matrix of wave 1's none
    wave2 <- NULL
    import_ids_absent <- FALSE
    ctl_file <- ""
    cells2 <- NULL
    if (wants_supplied) {
        # KIT-317 S5 (VAL-588): the list is built from the import-time identifiers of the none cell, not from the post-QC matrix
        pre <- file.path(cells_work, runname(unit_id, "none"), "private", "import-ids.tsv")
        if (file.exists(pre)) {
            imp <- utils::read.delim(pre, check.names = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = "character")
            ids <- unique(imp$id)
            sc <- tryCatch({
                if (grepl("^seqc", unit_id)) {      # KIT-297 3.3: the ratio-1 ERCC subgroup of the pinned ExFold table, intersected with the unit's pre-RUV features
                    ex <- file.path(k295Tmp(), "val-private", "exfold.txt")
                    if (!file.exists(ex)) {
                        options(k295.expected = NULL)
                        k317Download()("https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_095046.txt", ex)   # KIT-317 F-02: from the cache (manifest row ercc_exfold), size and SHA-256 checked
                        if (!identical(k295Sha256(ex), "5151b394332477301851404d37b907cb6f27c9aaa2569e288531a839d6ca2b3b")) stop("the ExFold table's SHA-256 differs from the pin", call. = FALSE)
                    }
                    k295SeqcControls(ex, ids)
                } else {
                    f <- env$suppliedControls
                    if ("dataset" %in% names(formals(f))) f(ids, set_id) else if ("unit" %in% names(formals(f))) f(ids, unit) else f(ids)
                }
            }, error = function(e) e)
            ctl <- if (inherits(sc, "error")) NULL else sc$controls
            if (length(ctl)) {
                ctl_file <- file.path(k295Tmp(), "val-private", "controls.txt")
                writeLines(as.character(ctl), ctl_file)
                k295Write(data.frame(level = "import", n_import_ids = length(ids), matched = length(ctl), share = sc$share_matched %||% NA_real_,
                                     n_unmatched = length(unlist(sc$unmatched %||% character())), list_sha256 = k295Sha256(ctl_file)), file.path(out, "controls-record.tsv"))
                # KIT-295 4.6: unmatched controls are named, never dropped silently (the names are the ticket's public tables')
                un <- as.character(unlist(sc$unmatched %||% character()))
                # coordinator ruling (provisional): the unmatched names are resolved one-to-one and case-insensitively to the data's EXACT identifiers;
                # no match or an ambiguous one stays unmatched and is counted; the mapping is names only
                rs <- k295ResolveControls(un, ids)
                k295Write(rbind(data.frame(table_spelling = as.character(ctl), exact_identifier = as.character(ctl), status = "matched by the preparation", stringsAsFactors = FALSE), rs),
                          file.path(out, "controls-mapping.tsv"))
                ctl <- unique(c(as.character(ctl), rs$exact_identifier[rs$status == "resolved"]))
                un <- rs$table_spelling[rs$status != "resolved"]
                writeLines(as.character(ctl), ctl_file)
                k295Write(data.frame(unmatched = if (length(un)) un else NA_character_, resolved = sum(rs$status == "resolved"), absent = sum(rs$status == "absent"), ambiguous = sum(rs$status == "ambiguous")), file.path(out, "controls-unmatched.tsv"))
                cells2 <- mk(unit_id, "supplied_controls", ctl = ctl_file)
                if (counted && length(n2_opts)) cells2 <- rbind(cells2, mk(unit_id, "supplied_controls", ctl = ctl_file, variant = "N2"))   # KIT-299: every option under N2 too
                if (identical(route, "metab_lc") && !counted) {   # the names-only trace of the 11 names (the matched and the unmatched) through the states
                    all_file <- file.path(k295Tmp(), "val-private", "controls-all.txt")
                    writeLines(unique(c(as.character(ctl), un)), all_file)
                    cells2 <- rbind(cells2, mk(unit_id, "none", induced = "trace", ctl = all_file))
                }
            } else {
                k295Write(data.frame(level = "import", n_import_ids = length(ids), note = if (inherits(sc, "error")) paste("error:", class(sc)[[1L]]) else if (!is.null(sc$gate) && !identical(sc$gate, "applicable")) sc$gate else "no controls matched",
                                     n_ratio1_after_filter = if (inherits(sc, "error")) NA_integer_ else sc$n_matched %||% NA_integer_),
                          file.path(out, "controls-record.tsv"))
            }
            # the induced refusal (lifecycle read 5, point 5): a two-id supplied list, which the kernel refuses (fixture-proven, LC-02)
            if (family %in% c("lipidomics", "metabolomics") && !counted) {
                ctl2_file <- file.path(k295Tmp(), "val-private", "controls-two.txt")
                writeLines(if (identical(route, "metab_lc")) c("k295_absent_control_1", "k295_absent_control_2") else as.character(unique(ids)[1:2]), ctl2_file)   # metabolomics: refused by construction (absent identifiers), a declaration change before the freeze
                cells2 <- rbind(cells2, mk(unit_id, "supplied_controls", induced = "refusal", ctl = ctl2_file))
            }
            if (!is.null(cells2)) wave2 <- run_cells(cells2, 2L, "wave2")
        } else {      # KIT-317 N-06: no import ids (the hook failed, or the none cell did): the supplied arm does not vanish silently
            import_ids_absent <- TRUE
            k295Write(data.frame(level = "import", n_import_ids = NA_integer_, note = "import ids absent"), file.path(out, "controls-record.tsv"))
        }
    }
    # KIT-317 N-01: the count and level of the import state of the none cell (counts only; private in L0)
    ist <- file.path(cells_work, runname(unit_id, "none"), "private", "import-state.tsv")
    if (file.exists(ist)) file.copy(ist, file.path(out, "import-state.tsv"), overwrite = TRUE)
    allc <- rbind(alone, wave1, wave2)
    allx <- k295JoinSpecs(K295_SPECS, allc)
    k295Write(allc[, setdiff(names(allc), c("message_sha256"))], file.path(out, "cells.tsv"))
    # checks: identity of the pre-RUV state across completed options, columns, files
    recs <- lapply(list.files(rec_out, "^record[.]json$", recursive = TRUE, full.names = TRUE), jsonlite::read_json,
                   simplifyVector = FALSE)
    one <- function(x, default = NA) if (is.null(x) || !length(x)) default else unlist(x)[[1L]]   # a field of any length becomes one value
    rt <- do.call(rbind, c(list(data.frame(run = character(), option = character(), induced = character(), variant = character(), design = character(),
                                           outcome = character(), pre_state = character(), pre_sha256 = character(),
                                           matrix_pre_sha256 = character(), samples_retained = integer(),
                                           seconds = numeric())), lapply(recs, function(r) data.frame(
        run = one(r$run), option = one(r$option), induced = one(r$induced, ""), variant = one(r$variant, "N1"),
        design = one(r$design, "A"), outcome = one(r$outcome),
        pre_state = one(r$pre_ruv$state), pre_sha256 = one(r$pre_ruv$sha256),
        matrix_pre_sha256 = one(r$matrix_pre_ruv_sha256), samples_retained = one(r$samples_retained),
        seconds = one(r$seconds), stringsAsFactors = FALSE))))
    k295Write(rt, file.path(out, "records-summary.tsv"))
    main <- rt[rt$induced %in% c("", "alone") & rt$outcome == "completed" & rt$variant == "N1" & rt$design == "A", ]
    # the state's per-component hashes (kitFingerprintState parts), so a differing component can be named (limpa none, lifecycle read 6)
    parts_rows <- do.call(rbind, c(list(data.frame(run = character(), part = character(), sha256 = character(), stringsAsFactors = FALSE)),
        lapply(recs, function(r) {
            p <- r$pre_ruv$parts
            if (!length(p)) return(NULL)
            data.frame(run = one(r$run), part = names(p), sha256 = vapply(p, function(x) paste(unlist(x), collapse = ","), ""), stringsAsFactors = FALSE)
        })))
    k295Write(parts_rows, file.path(out, "pre-ruv-parts.tsv"))
    # limpa (KIT-295 4.2 (a), amended): the state is identical across the options that apply RUV; `none` must match on the matrix
    # and may differ only in the component(s) named here
    main_state <- if (route == "prot_dia_limpa") main[main$option != "none", ] else main
    none_parts <- if (route == "prot_dia_limpa" && nrow(parts_rows)) {
        nr <- rt$run[rt$option == "none" & rt$induced == "" & rt$outcome == "completed" & rt$variant == "N1" & rt$design == "A"]
        rr <- rt$run[rt$option != "none" & rt$induced == "" & rt$outcome == "completed" & rt$variant == "N1" & rt$design == "A"]
        if (length(nr) && length(rr)) {
            a <- parts_rows[parts_rows$run == nr[[1L]], ]; b <- parts_rows[parts_rows$run == rr[[1L]], ]
            m <- merge(a, b, by = "part", all = TRUE, suffixes = c(".none", ".ruv"))
            paste(m$part[is.na(m$sha256.none) | is.na(m$sha256.ruv) | m$sha256.none != m$sha256.ruv], collapse = ";")
        } else NA_character_
    } else NA_character_
    checks <- data.frame(
        check = c("pre_ruv_state_identical_across_completed_options", "matrix_pre_ruv_identical_across_completed_options",
                  "induced_failure_recorded_failed", "induced_refusal_ends_at_norm_with_class"),
        result = c(if (nrow(main_state) < 2L) NA else length(unique(main_state$pre_sha256[!is.na(main_state$pre_sha256)])) <= 1L,
                   if (nrow(main) < 2L) NA else length(unique(main$matrix_pre_sha256[!is.na(main$matrix_pre_sha256)])) <= 1L,
                   if (counted) NA else any(allc$cell %in% runname(unit_id, "none", "failure") &
                       allc$exit != "completed"),
                   # lifecycle read 7: the two-id supplied list ends at norm with a mapped class and no later step ran
                   if (!counted && family %in% c("lipidomics", "metabolomics")) any(vapply(recs, function(r) identical(r$induced, "refusal") &&
                       identical(r$outcome, "refused") && identical(as.character(r$refusal_step), "norm") &&
                       !(as.character(r$refusal_class) %in% c("NA", NA_character_, "")) && {
                           st <- vapply(r$steps, function(s) as.character(s$step), ""); oc <- vapply(r$steps, function(s) as.character(s$outcome), "")
                           !any(oc[seq_along(st) > match("norm", st)] %in% c("ok", "refused"))
                       }, logical(1))) else NA),
        n_cells_compared = c(nrow(main_state), nrow(main), NA, NA), stringsAsFactors = FALSE)
    # KIT-295 restart D5 (VAL-967): the test the app recorded equals the test the cell asked for, on every completed cell that asked for one
    dt <- vapply(recs, function(r) { q <- as.character(one(r$da_test_requested, "")); if (!nzchar(q) || !identical(as.character(one(r$outcome)), "completed")) NA else identical(as.character(one(r$da_test_applied, NA)), q) }, NA)
    checks <- rbind(checks, data.frame(check = "da_test_applied_equals_requested", result = if (all(is.na(dt))) NA else all(dt, na.rm = TRUE), n_cells_compared = sum(!is.na(dt))))
    if (isTRUE(get0("import_ids_absent"))) checks <- rbind(checks, data.frame(check = "import_ids_present_for_supplied_arm", result = FALSE, n_cells_compared = NA))
    if (route == "prot_dia_limpa") {
        checks <- rbind(checks, data.frame(check = paste0("limpa_none_state_differs_only_in:", none_parts), result = !is.na(none_parts), n_cells_compared = NA))
    }
    # identity inside each other (variant, design) group: N2 and design B differ from N1 and A by design
    grp <- rt[rt$induced %in% c("", "alone") & rt$outcome == "completed" & !(rt$variant == "N1" & rt$design == "A"), ]
    for (g in unique(paste(grp$variant, grp$design))) {
        gg <- grp[paste(grp$variant, grp$design) == g, ]
        checks <- rbind(checks, data.frame(
            check = sprintf("pre_ruv_state_identical_within_%s", gsub(" ", "_", g)),
            result = if (nrow(gg) < 2L) NA else length(unique(gg$pre_sha256[!is.na(gg$pre_sha256)])) <= 1L,
            n_cells_compared = nrow(gg)))
    }
    tr_files <- list.files(rec_out, "^controls-trace[.]tsv$", recursive = TRUE, full.names = TRUE)
    if (length(tr_files)) {
        tr <- utils::read.delim(tr_files[[1L]], stringsAsFactors = FALSE, colClasses = c("character", "character", "logical"))
        k295Write(tr, file.path(out, "controls-trace.tsv"))
        last_present <- vapply(split(tr, tr$control), function(d) { p <- d$state[d$present]; if (length(p)) p[[length(p)]] else NA_character_ }, "")
        first_absent <- vapply(split(tr, tr$control), function(d) { a <- d$state[!d$present]; if (length(a)) a[[1L]] else NA_character_ }, "")
        k295Write(data.frame(control = names(last_present), last_state_present = unname(last_present),
                             first_state_absent = unname(first_absent[names(last_present)])), file.path(out, "controls-dropout.tsv"))
    }
    # the owner's aggregate table: every completed cell's counts of tested and called features, up and down, and k (counts only)
    dac <- lapply(list.files(rec_out, "^da-counts[.]tsv$", recursive = TRUE, full.names = TRUE), utils::read.delim,
                  stringsAsFactors = FALSE, colClasses = "character")
    if (length(dac) && identical(Sys.getenv("K295_SCORER"), "score")) k295Write(do.call(rbind, dac), file.path(out, "da-counts.tsv"))   # R3-12: sealed outside score mode
    # Declaration read 2 (blind schema check): design samples against matrix columns, matrix against matrix_pre_ruv by hash, the
    # contrast labels, and the truth-key coverage (counts only)
    sc_rows <- lapply(recs, function(r) {
        s <- r$schema_check
        if (is.null(s) || !is.null(s$note) || !identical(as.character(r$outcome), "completed")) return(NULL)
        data.frame(run = as.character(r$run), design_n = one(s$design_n), matrix_n = one(s$matrix_n), matched_exact = one(s$matched_exact),
                   matched_lowercased = one(s$matched_lowercased), unmatched_design = one(s$unmatched_design),
                   unmatched_matrix = one(s$unmatched_matrix), case_only = one(s$case_only),
                   matched_after_collapse = one(s$matched_after_collapse), unmatched_after_collapse = one(s$unmatched_after_collapse),
                   unmatched_matrix_after_collapse = one(s$unmatched_matrix_after_collapse), key_collisions = one(s$key_collisions),
                   nonconstant_units = one(s$nonconstant_units), na_cells = one(s$na_cells), collapse_refused = one(s$collapse_refused), stringsAsFactors = FALSE)
    })
    sc <- do.call(rbind, Filter(Negate(is.null), sc_rows))
    if (!is.null(sc) && nrow(sc)) {
        k295Write(sc, file.path(out, "schema-check.tsv"))
        checks <- rbind(checks, data.frame(check = "design_samples_match_matrix_columns", result = all(as.integer(sc$unmatched_after_collapse) == 0L) && !any(as.logical(sc$collapse_refused), na.rm = TRUE),
                                           n_cells_compared = nrow(sc)))
    }
    mv_rows <- lapply(recs, function(r) {
        if (!identical(as.character(r$outcome), "completed") || is.null(r$tables)) return(NULL)
        tb <- do.call(rbind, lapply(r$tables, function(x) data.frame(table = one(x$table), sha256 = one(x$sha256), stringsAsFactors = FALSE)))
        m <- tb$sha256[tb$table == "matrix.tsv"]; p <- tb$sha256[tb$table == "matrix_pre_ruv.tsv"]
        if (!length(m) || !length(p)) return(NULL)
        data.frame(run = as.character(r$run), option = as.character(r$option), read_as = one(r$ruv_record$ruv_read_as, NA),
                   differs = !identical(m[[1L]], p[[1L]]), stringsAsFactors = FALSE)
    })
    mv <- do.call(rbind, Filter(Negate(is.null), mv_rows))
    if (!is.null(mv) && nrow(mv)) {
        k295Write(mv, file.path(out, "matrix-vs-pre.tsv"))
        corr <- mv[mv$read_as %in% "correction", ]
        checks <- rbind(checks, data.frame(check = "matrix_differs_from_pre_ruv_for_correcting_cells",
                                           result = if (nrow(corr)) all(corr$differs) else NA, n_cells_compared = nrow(corr)))
    }
    if (exists("cl", inherits = FALSE)) rm(cl)       # a counted request loops over units: never read the previous unit's contrast labels
    cl_files <- list.files(rec_out, "^contrast-labels[.]tsv$", recursive = TRUE, full.names = TRUE)
    if (length(cl_files)) {
        cl <- do.call(rbind, lapply(cl_files, utils::read.delim, stringsAsFactors = FALSE))
        k295Write(cl, file.path(out, "contrast-labels.tsv"))
        checks <- rbind(checks, data.frame(check = "contrast_labels_all_mapped", result = all(as.logical(cl$matched)), n_cells_compared = nrow(cl)))
    }
    tc_run <- runname(unit_id, "none")
    tc_da <- file.path(cells_work, tc_run, "da.tsv")
    if (file.exists(tc_da)) {
        ids_t <- unique(utils::read.delim(tc_da, check.names = FALSE, stringsAsFactors = FALSE, quote = "")$feature_id)
        cov <- k295TruthCoverage(env, ids_t, if (!is.null(unit$dataset)) as.character(unit$dataset) else NULL)
        k295Write(data.frame(run = tc_run, n_tested = cov$n_tested, ok = cov$ok, unmapped = cov$unmapped, ambiguous = cov$ambiguous,
                             note = cov$note, stringsAsFactors = FALSE), file.path(out, "truth-coverage.tsv"))
    }
    # the scorer wiring (SC-10; lifecycle read 7 and the scorer's plan-format.md): `K295_SCORER` is "" (not wired), "schema-check" (the redo:
    # blind, counts only) or "score" (the counted jobs). The unit's plan rows, records, truth files and key-remapped private tables go to
    # the job folder; the request's last script, `score-job.R`, scores the job (all options of a set, a draw with its full design, the units
    # of a pair group are in the same job: `job-plan.tsv`).
    scorer_mode <- Sys.getenv("K295_SCORER")
    if (nzchar(scorer_mode)) {
        sres <- tryCatch({
            job <- file.path(k295Tmp(), "val-private", "job")
            dir.create(file.path(job, "records"), recursive = TRUE, showWarnings = FALSE)
            config <- k295PlanConfig(file.path(root, K295_DIR, "plan-config.tsv"))
            cfu <- k295ConfigFor(config, unit_id)
            if (is.null(cfu)) stop("no plan-config row for unit ", unit_id, call. = FALSE)
            truth_dir <- file.path(job, "truth")
            ids <- strsplit(cfu$truth_ids, ",", fixed = TRUE)[[1L]]
            # R3-08: one truth file per truth id and contrast name, from each preparation's tables; the Schurch draw's hold-out gold standard
            # and the SEQC ERCC truth (built from the pinned ExFold table, inside the job only) are written under their own ids
            sp_res <- k317LoadSpecies(env$loadKeyState, data_dir, if (!is.null(unit$dataset)) as.character(unit$dataset) else NULL, declared = grepl("^cox", set_id, ignore.case = TRUE))   # KIT-317 amendment (R-02): the data set is passed; the declared (Cox) reading fails loudly
            sp <- sp_res$species
            if (!is.null(sp_res$error)) writeLines(sp_res$error, file.path(out, "species-error.txt"))
            truth_dir_of <- function(u) if (k295IsSchurchDraw(u)) file.path(truth_dir, "holdout", gsub("[^A-Za-z0-9_.-]", "_", u)) else if (grepl("^seqc", u)) file.path(truth_dir, "site", gsub("[^A-Za-z0-9_.-]", "_", u)) else truth_dir   # per-unit truth folders where the truth differs by unit (Schurch hold-out, SEQC ERCC ids)
            n_truth <- tryCatch({
                if (!exists("K295_TRUTH", inherits = TRUE)) K295_TRUTH <<- if (n == 163L) env$buildTruth(data_dir, components = k295TruthComponents(if (exists("unit_ids")) unit_ids else unit_id)) else env$buildTruth(data_dir)       # built once per process; KIT-163 builds only the components the request needs, so one component cannot take the others down (a counted request loops over units)
                tbl <- K295_TRUTH
                ds <- if (!is.null(unit$dataset)) as.character(unit$dataset) else NULL
                hold <- if (k295IsSchurchDraw(unit_id) && is.function(env$gsHoldout)) env$gsHoldout(unit) else NULL
                ercc <- NULL
                if (grepl("^seqc", unit_id)) {
                    ex <- file.path(k295Tmp(), "val-private", "exfold.txt")
                    options(k295.expected = NULL)
                    k317Download()("https://assets.thermofisher.com/TFS-Assets/LSG/manuals/cms_095046.txt", ex)   # KIT-317 F-02: from the cache
                    if (!identical(k295Sha256(ex), "5151b394332477301851404d37b907cb6f27c9aaa2569e288531a839d6ca2b3b")) stop("the ExFold table's SHA-256 differs from the pin", call. = FALSE)
                    ercc <- k295ErccTruth(ex, ids = unit$ercc_ids)
                }
                items <- k295TruthItems(n, tbl, unit_id, ds, hold, ercc)
                k295WriteTruthItems(items, truth_dir_of(unit_id), sp)
            }, error = function(e) { writeLines(c(paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 200L)), paste("call:", substr(paste(deparse(conditionCall(e)), collapse = " "), 1L, 200L))), file.path(out, "truth-error.txt")); NA_integer_ })
            cdone <- allx[allx$exit %in% "completed" & !(allx$induced %in% c("failure", "refusal", "trace", "alone")), , drop = FALSE]
            n_keys <- c(tables = NA_integer_, marked = NA_integer_)
            if (identical(cfu$key_adapter, "featureKey") && is.function(env$featureKey) && nrow(cdone)) {
                ds <- if (!is.null(unit$dataset)) as.character(unit$dataset) else NULL
                key_of <- function(x) { f <- env$featureKey; if (!is.null(ds) && "dataset" %in% names(formals(f))) f(x, "app", ds) else f(x, "app") }
                n_keys <- k295RemapKeys(cells_work, cdone$run, key_of)
            }
            pairs_decl <- if (exists("cl") && is.data.frame(cl) && nrow(cl)) lapply(strsplit(unique(stats::na.omit(cl$declared)), "|", fixed = TRUE), identity) else list()
            norm_res <- k295NormaliseContrastLabels(cells_work, cdone$run, pairs_decl)
            gdes <- file.path(cells_work, cdone$run[1L], "design.tsv")
            gnames <- if (file.exists(gdes)) unique(as.character(utils::read.delim(gdes, check.names = FALSE, colClasses = "character")$group)) else character()
            cln <- if (exists("cl")) { z <- cl; z$app_label <- k295NormaliseLabels(z$app_label, pairs_decl); z } else NULL
            cmap <- file.path(job, paste0("contrast-map-", gsub("[^A-Za-z0-9_.-]", "_", unit_id), ".tsv"))
            if (!is.null(cln) && is.data.frame(cln) && nrow(cln)) {
                # R3-11 (writer): the map carries the orientation of each app label against the declared pair; the scorer reads `orientation`
                k295Write(unique(data.frame(set = set_id, app_contrast = cln$app_label, truth_contrast = gsub("|", "-", cln$declared, fixed = TRUE),
                                     orientation = if ("orientation" %in% names(cln)) cln$orientation else NA_character_, stringsAsFactors = FALSE)), cmap)
            } else cmap <- ""
            # KIT-317 S5 (provisional): the supplied list at truth-key level. A featureKey route maps the runner's list through the preparation's
            # featureKey (keys with status ok only); an identity route is the list itself; other adapters write none (lipid and metabolomics leave the list untested)
            controls_keys_of <- function(run) {
                f <- as.character(allx$controls_file[allx$run == run][1L])
                if (is.na(f) || !nzchar(f) || !file.exists(f)) return("")
                ids <- readLines(f, warn = FALSE)
                keys <- if (identical(cfu$key_adapter, "featureKey") && exists("key_of")) { kk <- key_of(ids); as.character(kk$key[as.character(kk$status) %in% "ok"]) }
                        else if (identical(cfu$key_adapter, "identity")) ids
                        else if (identical(cfu$key_adapter, "assay_feature")) {      # H-01 f: <assay>:<feature_id> from the import-time rows of the none cell
                            ip <- file.path(cells_work, runname(unit_id, "none"), "private", "import-ids.tsv")
                            if (!file.exists(ip)) return("")
                            ii <- utils::read.delim(ip, check.names = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = "character")
                            ii <- ii[ii$id %in% ids, , drop = FALSE]
                            paste(ii$assay, ii$id, sep = ":")
                        } else return("")
                kf <- file.path(job, paste0("controls-keys-", gsub("[^A-Za-z0-9_.-]", "_", run), ".txt"))
                writeLines(unique(keys[!is.na(keys) & nzchar(keys)]), kf)
                kf
            }
            plan <- k295BuildPlan(allx, config,
                design_file_of = function(run) file.path(cells_work, run, "design.tsv"),
                primary_of = function(run) { p <- file.path(cells_work, run, "primary-groups.txt"); if (file.exists(p)) readLines(p, n = 1L) else "" },
                truth_dir = truth_dir, contrast_map = cmap, records_dir = rec_out, contrast_labels = cln, truth_dir_of = truth_dir_of, controls_keys_of = controls_keys_of)
            n_drop <- 0L
            if (!is.null(plan)) {
                ok2 <- vapply(strsplit(plan$primary, ",", fixed = TRUE), length, 1L) == 2L
                n_drop <- sum(!ok2); plan <- plan[ok2, , drop = FALSE]
                if (length(ropts)) plan$replica <- plan$option %in% ropts   # KIT-317 L-05: job b's replica rows are marked by option (every design and variant); the report leaves them out
                k295Write(plan, file.path(job, paste0("plan-", gsub("[^A-Za-z0-9_.-]", "_", unit_id), ".tsv")))
                # KIT-317 H-01 (e): the scorer's plan check with --files semantics, inside the job where the files exist; classes and columns only.
                pc <- tryCatch(k317InJobPlanCheck(plan), error = function(e) data.frame(class = paste0("plan_check_error:", class(e)[[1L]]), column = NA_character_))
                k295Write(pc, file.path(out, "plan-check.tsv"))
                k295Write(pc, file.path(job, paste0("plan-check-", gsub("[^A-Za-z0-9_.-]", "_", unit_id), ".tsv")))      # N-03: score-job.R refuses a job whose file has rows
                checks <- rbind(checks, data.frame(check = "plan_check_files_clean", result = nrow(pc) == 0L, n_cells_compared = nrow(pc)))
                for (run in plan$run) {
                    src <- file.path(rec_out, run, "record.json")
                    if (file.exists(src)) { dir.create(file.path(job, "records", run), showWarnings = FALSE); file.copy(src, file.path(job, "records", run, "record.json"), overwrite = TRUE) }
                }
            }
            k295Write(data.frame(mode = scorer_mode, plan_rows = if (is.null(plan)) 0L else nrow(plan), dropped_no_primary = n_drop,
                                 truth_files = n_truth, key_remapped_tables = n_keys[["tables"]], unmapped_ids_marked = n_keys[["marked"]],
                                 reversed_labels = if (exists("cl") && "orientation" %in% names(cl)) sum(cl$orientation %in% "reversed") else NA_integer_,
                                 label_rewrite_ambiguous = norm_res$ambiguous, groups_with_hyphen = sum(grepl("-", gnames, fixed = TRUE)), groups_with_vs = sum(grepl("_vs_", gnames, fixed = TRUE)), stringsAsFactors = FALSE), file.path(out, "scorer-wiring.tsv"))
            n_plan <- if (is.null(plan)) 0L else nrow(plan)
            checks <- rbind(checks, data.frame(check = "plan_rows_equal_completed_cells", result = identical(n_plan, nrow(cdone)), n_cells_compared = nrow(cdone)))   # P2-01: no completed non-induced cell may be left out of the plan
            if (!identical(n_plan, nrow(cdone))) message("PLAN ROWS DO NOT EQUAL COMPLETED CELLS: ", n_plan, " plan rows, ", nrow(cdone), " completed non-induced cells")
            "plan written"
        }, error = function(e) { writeLines(paste(class(e)[[1L]], substr(conditionMessage(e), 1L, 300L)), file.path(out, "scorer-error.txt")); "error" })
        writeLines(sres, file.path(out, "scorer-status.txt"))
    } else {
        writeLines("scorer: not wired (K295_SCORER unset)", file.path(out, "scorer-status.txt"))
    }
    guard <- file.path(rec_out, "guard-stop.txt")
    # lifecycle read 7: on every supplied cell the app's listed count equals the runner's list (an unequal count is the app splitting or
    # dropping entries); a cell whose record carries no app count is listed as not recorded, not as a mismatch
    sup <- Filter(function(r) identical(r$option, "supplied_controls"), recs)
    if (length(sup)) {
        pair <- lapply(sup, function(r) k317ControlsPair(r$controls_check))
        # KIT-317 amendment (R-01): the found count against the count it should have (listed less what the record says it could not match)
        fo <- vapply(pair, function(p) k317FoundCheck(p$app, p$found, p$unmatched, p$reasons, reasons_required = grepl("^cox", set_id, ignore.case = TRUE)), NA)
        ko <- vapply(pair, function(p) k317KeptCheck(p$kept, p$last_kept), NA)      # C5 (M8)
        fh <- !is.na(fo)
        has <- vapply(pair, function(p) length(p$app) == 1L && !is.na(p$app), logical(1))
        eq <- vapply(pair[has], function(p) identical(p$runner, p$app), logical(1))
        checks <- rbind(checks, data.frame(check = "supplied_listed_count_equals_app_listed", result = if (any(has)) all(eq) else NA,
                                           n_cells_compared = sum(has)))
        checks <- rbind(checks, data.frame(check = "supplied_kept_equals_last_protected_kept", result = if (any(!is.na(ko))) all(ko[!is.na(ko)]) else NA, n_cells_compared = sum(!is.na(ko))))
        checks <- rbind(checks, data.frame(check = "supplied_found_count_as_expected", result = if (any(fh)) all(fo[fh]) else NA, n_cells_compared = sum(fh)))
        k295Write(data.frame(run = vapply(sup, function(r) as.character(r$run), ""),
            runner_listed = vapply(pair, function(p) as.character(if (length(p$runner)) p$runner else NA), ""),
            app_listed = vapply(pair, function(p) as.character(if (length(p$app)) p$app else "not recorded"), ""),
            app_found = vapply(pair, function(p) as.character(if (length(p$found)) p$found else "not recorded"), ""),
            expected_found = vapply(pair, function(p) as.character(k317ExpectedFound(p$app, p$unmatched, p$reasons)$expected), ""),
            not_found_reasons = vapply(pair, function(p) if (length(p$reasons)) paste0(names(unlist(p$reasons)), "=", unlist(p$reasons), collapse = ";") else "not recorded", ""),
            left_out_merged = vapply(pair, function(p) as.character(if (length(p$left_out_merged)) p$left_out_merged else "not recorded"), ""),
            left_out_were_controls = vapply(pair, function(p) as.character(if (length(p$left_out_were_controls)) p$left_out_were_controls else "not recorded"), ""),
            kept_by_exemption = vapply(pair, function(p) as.character(if (length(p$kept)) p$kept else "not recorded"), ""),
            last_protected_kept = vapply(pair, function(p) as.character(if (length(p$last_kept)) p$last_kept else "not recorded"), "")),
            file.path(out, "controls-app-count.tsv"))
    }
    checks <- rbind(checks, data.frame(check = "k_guard_not_triggered", result = !file.exists(guard), n_cells_compared = NA))
    if (file.exists(guard)) file.copy(guard, file.path(out, "guard-stop.txt"), overwrite = TRUE)
    k295Write(checks, file.path(out, "checks.tsv"))
    if (l0 && nzchar(ctl_file) && file.exists(ctl_file)) file.copy(ctl_file, file.path(out, "controls-list.txt"), overwrite = TRUE)   # private; the supplied checks (a) and (b) of 1.4 read it
    a_s <- if (is.null(alone)) NA_real_ else alone$seconds[[1L]]
    w1 <- attr(wave1, "wall")
    k295Write(data.frame(family = family, unit = unit_id, A_alone_seconds = a_s, wave1_cells = nrow(wave1),
                         wave1_wall_seconds = w1, f_estimate = nrow(wave1) * a_s / w1,
                         wave1_max_vmhwm_mib = max(wave1$vmhwm_mib, na.rm = TRUE),
                         job_seconds = as.numeric(difftime(Sys.time(), t_start, units = "secs"))),
              file.path(out, "journey-seconds.tsv"))
}
sink(type = "message"); sink(type = "output")
if (l0) k317L0Finish(out_root, out_public)     # the allowlist to the uploaded folder, the identity rows to the private file, then the fail-closed guard (8.1 (i))
if (l0) cat("L0 request complete\n") else cat(sprintf("counted request: %d unit(s)\n", length(unit_ids)))   # KIT-317 M-01: an L0 console carries no count
