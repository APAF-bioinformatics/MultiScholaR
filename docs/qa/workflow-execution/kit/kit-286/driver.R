# KIT-286: the run orchestrator (one series per run-tests script). PROVENANCE: copied from origin/kit-283 (commit
# 4a5d38be, docs/qa/workflow-execution/kit/kit-283/driver.R) and extended: the store catalogue is the V-cases of the
# ticket (section 6.3), the series are the jobs J0 to J3 (section 10), and the op `chain` runs chain.R (the steps from
# the Q-value step). WRITTEN, NOT RUN. The M0 planted checks of KIT-283 are not carried over: the instrument proof here
# is the series `proof` (a small store through the chain in both launches and one refused step).
# Every input store is built by gen-store.R in its own process; every measured run gets a FRESH copy of its store and
# its own R process in its own cgroup scope (run-scoped.sh).
# Usage: Rscript docs/qa/workflow-execution/kit/kit-286/driver.R series=<proof|j0|j1|j2|j2c|j3|mc1|mc2|mc3|mcpa|mcpb|mcr|m07a|m07b|m07c|m07d> out=<dir>
# Results: <out>/results.tsv (one row per measured run, rewritten after every run), <out>/runs/*.json,
# <out>/stores.tsv (generation seconds per store), <out>/chain-steps.tsv (one row per chain step), <out>/env.txt.
source("docs/qa/workflow-execution/kit/kit-286/common.R")
KIT286_SCRIPTS <- c(gen = file.path(KIT286_DIR, "gen-store.R"), measure = file.path(KIT286_DIR, "measure.R"),
    wrapper = file.path(KIT286_DIR, "run-scoped.sh"))
ROUTES <- c(reference = "legacy", native = "P14")

# Store catalogue (ticket section 6.3). Rows per protein and sample = peptides x 2 forms. Columns: id, samples,
# proteins (groups), peptides per group, order, style, stage, varyids. V5 and the ladder use style=diann (DIA-NN-length
# strings). "P0" is a small store for the instrument proof (8 samples, 140 groups: KIT-283's S1 shape).
# Columns after stage: varyids, entrylen (0 = the generator's own), fasta (1 = write <store>.fasta.RDS for the accession
# steps). P0r is the planted refusal store: 40,001 groups (one more than the ceiling), 8 runs, 1 peptide, 640,016 rows.
# V4L: V4 with Protein.Ids entries of about 40 characters (K286-28).
STORES <- do.call(rbind, lapply(list(
    list("P0", 8, 140, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA"), list("P0r", 8, 40001, 1, "run", "plain", "input", 0L, 0L, 0L, 0L, "DIA"),
    list("P0d", 8, 140, 4, "run", "plain", "input", 0L, 0L, 1L, 1L, "DIA"), list("P0e", 8, 140, 1, "run", "plain", "input", 0L, 40000L, 0L, 0L, "DIA"),
    list("V0", 12, 5000, 8, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA"),
    list("V1", 12, 10000, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA"), list("V2", 12, 12000, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA"),
    list("V3", 12, 20000, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA"), list("V4", 12, 40000, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA"),
    list("V4L", 12, 40000, 4, "run", "plain", "input", 0L, 40L, 1L, 0L, "DIA"),
    list("V5", 12, 40000, 12, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA"), list("V6", 100, 12000, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA"),
    list("V7", 12, 12000, 4, "run", "plain", "input", 1L, 0L, 1L, 0L, "DIA"), list("V5a", 12, 40000, 6, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA"),
    list("V5c", 12, 40000, 18, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA"),
    # The DIA with limpa copies (K286-43): the same recipes, the owner typed DIA_LIMPA before the first save.
    list("P0L", 8, 140, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA_LIMPA"),
    list("V4DL", 12, 40000, 4, "run", "plain", "input", 0L, 0L, 1L, 0L, "DIA_LIMPA"),
    list("V5DL", 12, 40000, 12, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA_LIMPA"),
    list("V5aDL", 12, 40000, 6, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA_LIMPA"),
    list("V5cDL", 12, 40000, 18, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA_LIMPA"),
    # M-07: the V5a recipe with a declared share (the 13th field) of the protein-run cells removed (gen-store.R `missing=`).
    list("V5aM", 12, 40000, 6, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA", 0.10),
    list("V5aMDL", 12, 40000, 6, "run", "diann", "input", 0L, 0L, 1L, 0L, "DIA_LIMPA", 0.10)),
    function(x) data.frame(id = x[[1L]], samples = x[[2L]], proteins = x[[3L]], peptides = x[[4L]], order = x[[5L]],
        style = x[[6L]], stage = x[[7L]], varyids = x[[8L]], entrylen = x[[9L]], fasta = x[[10L]], dupprecursor = x[[11L]], type = x[[12L]], missing = if (length(x) >= 13L) x[[13L]] else 0, stringsAsFactors = FALSE)))

stamp <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n", sep = " ")
rscript <- file.path(R.home("bin"), "Rscript")

series <- function(name) {
    rows <- function(store, op, reps, route = NULL, launch = NA_character_, label = name, stop_after = NA_character_,
        plant = "none", ruv = "skip", publish_da = 0L) {
        grid <- expand.grid(rep = seq_len(reps), route = route, launch = launch, stringsAsFactors = FALSE)
        data.frame(series = label, store = store, op = op, rep = grid$rep, route = grid$route, launch = grid$launch,
            stop_after = stop_after, plant = plant, ruv = ruv, publish_da = publish_da, stringsAsFactors = FALSE)
    }
    r <- function(store, reps) rows(store, "rollup", reps, names(ROUTES))
    rn <- function(store, reps) rows(store, "rollup", reps, "native")
    # ruv = "default": the GUI's default RUV (chain.R header); publish_da = 1: the DA with publish = TRUE in process.
    # A DIA_LIMPA chain runs on the limpa-typed copy of its store (K286-43): P0 becomes P0L, V4 V4DL, and so on.
    limpa_store <- function(store) if (store == "P0") "P0L" else paste0(store, "DL")
    ch <- function(store, route, launch, stop_after = NA_character_, plant = "none", ruv = "skip", publish_da = 0L)
        rows(if (route == "DIA_LIMPA") limpa_store(store) else store, "chain", 1L, route, launch, stop_after = stop_after,
            plant = plant, ruv = ruv, publish_da = publish_da)
    # The ladder rungs stop at the protein rollup: nothing after it grows with distinct peptides (chain.R header).
    iq <- function(route) if (route == "DIA") "protein_iq_rollup" else "protein_dpc_quant"
    plant_op <- function(op) rows("P0", op, 1L, NA_character_)
    switch(name,
        # The proof (instrument only; it states no size): planted checks that can fail, then the whole chain on a small
        # store on both launches and both routes. Predictions: predictions-proof.md, committed before the request.
        "proof" = rbind(plant_op("plant_heap"), plant_op("plant_extern"),
            ch("P0", "DIA", "inprocess", plant = "failure"), ch("P0", "DIA", "managed", plant = "failure"),
            ch("P0d", "DIA", "inprocess"), ch("P0d", "DIA", "managed"),
            ch("P0e", "DIA", "inprocess"), ch("P0e", "DIA", "managed"),
            ch("P0r", "DIA", "inprocess"), ch("P0r", "DIA", "managed"),
            ch("P0", "DIA", "inprocess"), ch("P0", "DIA", "managed"),
            ch("P0", "DIA_LIMPA", "inprocess"), ch("P0", "DIA_LIMPA", "managed"),
            ch("P0", "DIA", "inprocess", ruv = "default", publish_da = 1L),
            ch("P0", "DIA_LIMPA", "inprocess", ruv = "default", publish_da = 1L), r("P0", 1)),
        # Send 5 of the proof: only the six P0 chains of rows 11 to 16 (rows 1 to 10 and 17 stand as read in sends 1 to 4).
        "proof-rest" = rbind(ch("P0", "DIA", "inprocess"), ch("P0", "DIA", "managed"),
            ch("P0", "DIA_LIMPA", "inprocess"), ch("P0", "DIA_LIMPA", "managed"),
            ch("P0", "DIA", "inprocess", ruv = "default", publish_da = 1L),
            ch("P0", "DIA_LIMPA", "inprocess", ruv = "default", publish_da = 1L)),
        # Send 6 of the proof: the six P0 chains of rows 11 to 16, and the P0e MANAGED chain alone (row 8: the worker log of the
        # application folder is now scanned and uploaded).
        "proof-send6" = rbind(ch("P0", "DIA", "inprocess"), ch("P0", "DIA", "managed"),
            ch("P0", "DIA_LIMPA", "inprocess"), ch("P0", "DIA_LIMPA", "managed"),
            ch("P0", "DIA", "inprocess", ruv = "default", publish_da = 1L),
            ch("P0", "DIA_LIMPA", "inprocess", ruv = "default", publish_da = 1L), ch("P0e", "DIA", "managed")),
        # Send 7 (prepared, NOT sent; waits for the auditor's ruling on the in-process correlation): rows 11, 12, 15 on a DIA-typed
        # owner, and the default RUV with the DA published on the managed launch (both routes). Rows 8 and 14 stand.
        "proof-send7" = rbind(ch("P0", "DIA", "inprocess"), ch("P0", "DIA", "managed"),
            ch("P0", "DIA", "inprocess", ruv = "default", publish_da = 1L),
            ch("P0", "DIA", "managed", ruv = "default", publish_da = 1L),
            ch("P0", "DIA_LIMPA", "managed", ruv = "default", publish_da = 1L),
            ch("P0", "DIA_LIMPA", "inprocess"), ch("P0", "DIA_LIMPA", "inprocess", ruv = "default", publish_da = 1L)),
        # Send 8 (K286-50): rows 7 and 8 (P0e on both launches, for KIT-290's changed path) and rows 11 to 16 (the six P0 chains), on
        # the tree with staging 12f6b865 and kit-285 58780472 merged.
        "proof-send8" = rbind(ch("P0e", "DIA", "inprocess"), ch("P0e", "DIA", "managed"),
            ch("P0", "DIA", "inprocess"), ch("P0", "DIA", "managed"),
            ch("P0", "DIA_LIMPA", "inprocess"), ch("P0", "DIA_LIMPA", "managed"),
            ch("P0", "DIA", "inprocess", ruv = "default", publish_da = 1L),
            ch("P0", "DIA_LIMPA", "inprocess", ruv = "default", publish_da = 1L)),
        # The combined request (after the V4L repair and the limits): the V4L chain in process, default RUV, DA not published (15 steps; 40,000
        # groups with Protein.Ids entries of about 40 characters) and the V1 chain, skip RUV (its steps 1 to 12 compared with J0's by hash).
        "jcomb" = rbind(ch("V4L", "DIA", "inprocess", ruv = "default"), ch("V1", "DIA", "inprocess")),
        # J0: the base control (run on the base build): V0 to V2 direct rollups (V2 refuses on both routes, the native
        # one unclassed at L2) and the chain from the Q-value step (V2 refuses at the Q-value step, classed).
        "j0" = rbind(r("V0", 1), r("V1", 1), r("V2", 1), ch("V0", "DIA", "inprocess"), ch("V1", "DIA", "inprocess"),
            ch("V2", "DIA", "inprocess")),
        # J1: the changed build in process: V0 to V3, V6, V7; the reference route at V0 to V3 and V7 only; V1's chain
        # (its identity is compared with j0's along the whole chain); a V4 DIA chain with the default RUV and the DA
        # published, the anchor of the re-cost gate, which is evaluated AFTER j1 and before j2 and j3.
        "j1" = rbind(r("V0", 1), r("V1", 1), r("V2", 1), r("V3", 1), rn("V6", 1), r("V7", 1),
            ch("V0", "DIA", "inprocess"), ch("V1", "DIA", "inprocess"), ch("V2", "DIA", "inprocess"), ch("V3", "DIA", "inprocess"),
            ch("V6", "DIA", "inprocess"), ch("V7", "DIA", "inprocess"),
            ch("V4", "DIA", "inprocess", ruv = "default", publish_da = 1L),
            ch("V4", "DIA_LIMPA", "inprocess", ruv = "default", publish_da = 1L)),
        # J2: the top cases (through differential analysis, default RUV) and the ladder (to IQ / DPC) in process; V4L is
        # the realistic entry length case (K286-28). V5c is its own series, only after V5 passes and the gate allows.
        "j2" = rbind(ch("V4L", "DIA", "inprocess", ruv = "default"), ch("V5", "DIA", "inprocess", ruv = "default"),
            ch("V5", "DIA_LIMPA", "inprocess", ruv = "default"),
            ch("V5a", "DIA", "inprocess", iq("DIA")), ch("V5a", "DIA_LIMPA", "inprocess", iq("DIA_LIMPA"))),
        "j2c" = rbind(ch("V5c", "DIA", "inprocess", iq("DIA")), ch("V5c", "DIA_LIMPA", "inprocess", iq("DIA_LIMPA"))),
        # J3 (re-targeted, K286-60): the managed worker path (the plain launcher), default RUV, through the DA (in the controller process,
        # not published): V4 and V5a on both routes. V5 is not run here: V5 DIA_LIMPA would meet the 1,800 s worker deadline and V5 is refused
        # on the final build (M = 240,000).
        "j3" = rbind(ch("V4", "DIA", "managed", ruv = "default"), ch("V5a", "DIA", "managed", ruv = "default"),
            ch("V4", "DIA_LIMPA", "managed", ruv = "default"), ch("V5a", "DIA_LIMPA", "managed", ruv = "default")),
        # The merge-check line (KIT-286 after the KIT-285 merge, CK-04): the correlation-step rows re-run with the J1, combined-request and J3 arguments,
        # unchanged, in three scripts so that no script runs longer than one runner job allows. mc1 = J1's V4 chains (default RUV, DA published) and
        # the combined request's V4L chain; mc2 = J3's V4 and V5a on DIA; mc3 = J3's V4 and V5a on DIA_LIMPA (managed, default RUV).
        "mc1" = rbind(ch("V4", "DIA", "inprocess", ruv = "default", publish_da = 1L),
            ch("V4", "DIA_LIMPA", "inprocess", ruv = "default", publish_da = 1L), ch("V4L", "DIA", "inprocess", ruv = "default")),
        "mc2" = rbind(ch("V4", "DIA", "managed", ruv = "default"), ch("V5a", "DIA", "managed", ruv = "default")),
        "mc3" = rbind(ch("V4", "DIA_LIMPA", "managed", ruv = "default"), ch("V5a", "DIA_LIMPA", "managed", ruv = "default")),
        # The paired check of the correlation-step repair (paired-arms.R): the V4 DIA chain of J1 to the correlation step, in process, default RUV; the same rows
        # under two names, one per arm, so that no store is reused between the arms.
        "mcpa" = ch("V4", "DIA", "inprocess", stop_after = "correlation", ruv = "default"),
        "mcpb" = ch("V4", "DIA", "inprocess", stop_after = "correlation", ruv = "default"),
        # M-02 (b): the V4 DIA chain of J1 to the RUV step on the head that carries KIT-301 (predictions-ruv.md).
        "mcr" = ch("V4", "DIA", "inprocess", stop_after = "normalization-ruv", ruv = "default"),
        # M-07 (the RUV step at the VAL-456 sizes with scattered missing values, on the build users get): the V5a-size store with 10 percent of the
        # protein-run cells removed (V5aM, V5aMDL), peptide imputation skipped, to the RUV step. m07a: the shipped default design (groups_all_features),
        # DIA; m07b: the same on DIA with limpa (covariates step, control rule all_features); m07c: today's automatic RUV (legacy), DIA; m07d: today's
        # sweep covariates, DIA with limpa.
        "m07a" = ch("V5aM", "DIA", "inprocess", stop_after = "normalization-ruv", ruv = "design_na"),
        "m07b" = ch("V5aM", "DIA_LIMPA", "inprocess", stop_after = "protein_ruv_covariates", ruv = "design_na"),
        "m07c" = ch("V5aM", "DIA", "inprocess", stop_after = "normalization-ruv", ruv = "default_na"),
        "m07d" = ch("V5aM", "DIA_LIMPA", "inprocess", stop_after = "protein_ruv_covariates", ruv = "default_na"),
        stop("unknown series"))
}

# Counterbalanced order inside one pair: odd repetitions reference first, even repetitions native first
# (three repetitions give R N | N R | R N, the audit's six slots).
orderRows <- function(plan) {
    first <- plan$route == ifelse(plan$op == "rollup", "reference", "legacy")
    plan$slot <- ifelse(xor(first, plan$rep %% 2L == 0L), 1L, 2L)
    plan[order(match(plan$store, unique(plan$store)), plan$rep, plan$slot), ]
}

buildStore <- function(spec, work) {
    out <- file.path(work, spec$id)
    if (dir.exists(out)) return(out)
    started <- proc.time()[["elapsed"]]
    log <- paste0(out, ".gen.log")
    status <- system2(rscript, c("--vanilla", KIT286_SCRIPTS[["gen"]], paste0("out=", out), paste0("samples=", spec$samples),
        paste0("proteins=", spec$proteins), paste0("peptides=", spec$peptides), paste0("order=", spec$order), paste0("style=", spec$style),
        paste0("stage=", spec$stage), paste0("varyids=", spec$varyids), paste0("entrylen=", spec$entrylen), paste0("fasta=", spec$fasta), paste0("dupprecursor=", spec$dupprecursor), paste0("type=", spec$type), paste0("missing=", spec$missing)), stdout = log, stderr = log)
    seconds <- proc.time()[["elapsed"]] - started
    cat(utils::tail(readLines(log, warn = FALSE), 3L), sep = "\n")
    stamp("store %s: exit %s in %.0fs", spec$id, status, seconds)
    # A failed generation is never measured: the directory is renamed away and its rows are `no_store`.
    if (!identical(status, 0L) && dir.exists(out)) file.rename(out, paste0(out, ".failed"))
    attr(out, "status") <- status
    attr(out, "seconds") <- seconds
    out
}

measureOne <- function(row, source_store, out_dir, work, scope) {
    id <- sprintf("%s_%s_%s_%s%d", row$series, row$store, row$op, row$route, row$rep)
    copy <- file.path(work, paste0("run-", id))
    json <- file.path(out_dir, "runs", paste0(id, ".json"))
    log <- file.path(out_dir, "runs", paste0(id, ".log"))
    unlink(copy, recursive = TRUE)
    status <- system2("cp", c("-a", "--reflink=auto", shQuote(source_store), shQuote(copy)))
    stopifnot(identical(status, 0L), dir.exists(copy))
    args <- c(KIT286_SCRIPTS[["measure"]], paste0("op=", row$op), paste0("store=", copy), paste0("out=", json),
        if (row$op == "rollup") paste0("backend=", ROUTES[[row$route]]) else paste0("mode=", row$route))
    started <- proc.time()[["elapsed"]]
    status <- system2("bash", c(KIT286_SCRIPTS[["wrapper"]], rscript, "--vanilla", args), stdout = log, stderr = log,
        env = paste0("KIT286_SCOPE=", scope))
    wall <- proc.time()[["elapsed"]] - started
    unlink(copy, recursive = TRUE)
    cat(grep("^(measure|baseline|events|condition)", readLines(log, warn = FALSE), value = TRUE), sep = "\n")
    result <- if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
    list(id = id, row = row, exit = status, wall = wall, result = result)
}

# A planted memory check: measure.R op=plant_heap / plant_extern (1 GiB) in a fresh process in its own scope. The 6 GiB
# criterion rests on this reading; the proof expects at least 0.9 GiB above baseline (and, for the external plant, an
# R heap peak below 100 MiB).
plantOne <- function(row, out_dir, scope) {
    id <- sprintf("%s_%s", row$series, row$op)
    json <- file.path(out_dir, "runs", paste0(id, ".json"))
    log <- file.path(out_dir, "runs", paste0(id, ".log"))
    status <- system2("bash", c(KIT286_SCRIPTS[["wrapper"]], rscript, "--vanilla", KIT286_SCRIPTS[["measure"]],
        paste0("op=", row$op), paste0("out=", json)), stdout = log, stderr = log, env = paste0("KIT286_SCOPE=", scope))
    cat(grep("^(measure|baseline)", readLines(log, warn = FALSE), value = TRUE), sep = "\n")
    m <- if (file.exists(json)) jsonlite::read_json(json, simplifyVector = TRUE) else NULL
    list(id = id, row = row, exit = status, plant = m)
}

cell <- function(x) if (is.null(x) || !length(x)) NA else x[[1L]]

# Within (store, op, rep) the two routes' page hashes must be equal (the report's identity rule; check b proves it).
markPartners <- function(table) {
    key <- paste(table$store, table$op)
    vapply(seq_len(nrow(table)), function(i) {
        same <- table[key == key[i] & table$rep == table$rep[i] & table$route != table$route[i], ]
        if (!nrow(same) || is.na(table$page_hash_sha256[i]) || is.na(same$page_hash_sha256[1L])) NA else
            identical(table$page_hash_sha256[i], same$page_hash_sha256[1L])
    }, logical(1))
}

tabulateRuns <- function(done, gens, out_dir) {
    lines <- lapply(done, function(d) {
        m <- d$result
        g <- gens[[d$row$store]]
        data.frame(id = d$id, series = d$row$series, store = d$row$store, op = d$row$op, route = d$row$route,
            rep = d$row$rep, exit = d$exit, status = if (!is.null(d$override)) d$override else cell(m$status),
            peak_kind = cell(m$peak_kind), condition_class = cell(m$condition$class),
            condition_message = cell(m$condition$message),
            rows_in = cell(g$rows), samples = cell(g$samples), proteins = cell(g$proteins),
            rows_per_sample_max = cell(g$rows_per_sample_max), bytes_per_row = cell(g$bytes_per_row_largest_group),
            rows_out = cell(m$rows_out), seconds = cell(m$seconds), wall_seconds = round(d$wall, 1),
            overhead_seconds = round(d$wall - cell(m$seconds), 1),
            vmhwm_gib = cell(m$vmhwm_bytes) / GiB, baseline_vmrss_gib = cell(m$baseline_vmrss_bytes) / GiB,
            peak_above_baseline_gib = cell(m$peak_above_baseline_bytes) / GiB,
            end_rss_anon_gib = cell(m$end_of_run_rss_anon_bytes) / GiB, end_rss_file_gib = cell(m$end_of_run_rss_file_bytes) / GiB,
            r_heap_peak_above_baseline_gib = cell(m$r_heap_peak_above_baseline_mib) / 1024,
            cgroup_memory_peak_gib = cell(m$cgroup_memory_peak_bytes) / GiB, cgroup_reason = cell(m$cgroup_reason),
            sample_cursor_path = cell(m$sample_cursor_path), protein_cursor_path = cell(m$protein_cursor_path),
            sample_cursor_view_null = cell(m$sample_cursor_view_null),
            events = paste(m$events, collapse = " "), pages = cell(m$pages),
            page_hash_sha256 = if (is.null(m$page_hashes)) NA else digest::digest(m$page_hashes, algo = "sha256"),
            summary_sha256 = cell(m$summary_sha256), counts_sha256 = cell(m$counts_sha256), stringsAsFactors = FALSE)
    })
    table <- do.call(rbind, lines)
    table$status[is.na(table$status)] <- "no_result"
    table$identical_to_partner <- markPartners(table)
    # B-8: a refused or failed run's peak is the peak BEFORE it stopped: its own columns, never the route columns.
    stopped <- table$status %in% c("refused", "failed")
    table$peak_before_stop_gib <- ifelse(stopped, table$peak_above_baseline_gib, NA_real_)
    table$vmhwm_before_stop_gib <- ifelse(stopped, table$vmhwm_gib, NA_real_)
    table$peak_above_baseline_gib[stopped] <- NA_real_
    table$vmhwm_gib[stopped] <- NA_real_
    utils::write.table(table, file.path(out_dir, "results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    table
}

# The SHA only: the upload scan withholds any file that names the internal repositories.
remoteSha <- function(package) tryCatch(as.character(utils::packageDescription(package)$RemoteSha %||% NA), error = function(e) NA)

# Environment gate (audit B-3, E-1): a native rollup or fast writer refused by the environment is an instrument failure.
environmentGate <- function() {
    ns <- asNamespace("MultiScholaR")
    for (f in c("diaRollupNativeInfo", "workflowFastWriterInfo")) tryCatch(get(f, ns)(), error = function(e)
        stop(sprintf("INSTRUMENT FAILURE (environment gate): %s() refused: %s", f, conditionMessage(e)), call. = FALSE))
    invisible(TRUE)
}

hostFacts <- function(out_dir) {
    text <- c(paste("date", format(Sys.time(), tz = "UTC", usetz = TRUE)), paste("R", R.version.string),
        paste("kernel", Sys.info()[["release"]]), paste("machine", Sys.info()[["machine"]]),
        paste("nproc", parallel::detectCores()), grep("^(MemTotal|MemAvailable|SwapTotal):", readLines("/proc/meminfo"), value = TRUE),
        grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1L],
        paste("MultiScholaR", as.character(utils::packageVersion("MultiScholaR"))),
        paste("arrow", as.character(utils::packageVersion("arrow"))), paste("duckdb", as.character(utils::packageVersion("duckdb"))),
        paste("fastduckdb", as.character(utils::packageVersion("fastduckdb"))),
        paste("fastduckdb RemoteSha", remoteSha("fastduckdb")), paste("fastlimpadpc RemoteSha", remoteSha("fastlimpadpc")),
        paste("glibc", system2("ldd", "--version", stdout = TRUE)[1L]),
        paste("blas", paste(La_library(), extSoftVersion()[["BLAS"]])),
        paste("disk free (work, GiB)", system2("df", c("-BG", "--output=avail", shQuote(Sys.getenv("RUNNER_TEMP", tempdir()))), stdout = TRUE)[2L]),
        paste("git", system2("git", c("rev-parse", "HEAD"), stdout = TRUE)))
    native <- tryCatch({ asNamespace("MultiScholaR")$diaRollupNativeInfo(); "native rollup: available" },
        error = function(e) paste("native rollup: REFUSED", conditionMessage(e)))
    writeLines(c(text, native), file.path(out_dir, "env.txt"))
    cat(text, native, sep = "\n")
}

scopeProbe <- function() {
    probe <- system2("bash", c(KIT286_SCRIPTS[["wrapper"]], "bash", "-c",
        shQuote("cat /sys/fs/cgroup/$(sed -n 's/^0:://p' /proc/self/cgroup)/memory.peak")),
        stdout = TRUE, stderr = TRUE, env = "KIT286_SCOPE=1")
    ok <- is.null(attr(probe, "status")) && length(probe) >= 1L && grepl("^[0-9]+$", utils::tail(probe, 1L))
    stamp("cgroup scope probe: %s (%s)", if (ok) "per-run scope works" else "NOT available, runs are plain",
        paste(utils::tail(probe, 2L), collapse = " | "))
    if (ok) "1" else "0"
}

# One chain (chain.R, role=driver) on a store; the chain keeps its own per-step table under <out>/chain/<id>/.
chainOne <- function(row, source_store, out_dir, work, scope) {
    id <- sprintf("%s_%s_%s_%s_%s_%s%d", row$series, row$store, row$route, row$launch, row$plant, row$ruv, row$publish_da)
    out <- file.path(out_dir, "chain", id)
    log <- file.path(out_dir, "runs", paste0(id, ".log"))
    status <- system2(rscript, c("--vanilla", file.path(KIT286_DIR, "chain.R"), "role=driver", paste0("route=", row$route),
        paste0("launch=", row$launch), paste0("store=", source_store), paste0("out=", out), paste0("work=", work), paste0("plant=", row$plant), paste0("ruv=", row$ruv), paste0("publish_da=", row$publish_da),
        paste0("diag=", if (grepl("^proof", row$series)) "1" else "0"),
        if (!is.na(row$stop_after)) paste0("stop_after=", row$stop_after)),
        stdout = log, stderr = log, env = paste0("KIT286_SCOPE=", scope))
    cat(grep("^(chain-step|condition)", readLines(log, warn = FALSE), value = TRUE), sep = "\n")
    steps <- file.path(out, "steps.tsv")
    list(id = id, row = row, exit = status,
        steps = if (file.exists(steps)) utils::read.delim(steps, stringsAsFactors = FALSE) else NULL)
}

main <- function() {
    a <- kitArgs()
    name <- a[["series"]]
    out_dir <- a[["out"]]
    dir.create(file.path(out_dir, "runs"), recursive = TRUE)
    work <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), paste0("kit286-", name))
    dir.create(work, recursive = TRUE, showWarnings = FALSE)
    environmentGate()
    hostFacts(out_dir)
    dir.create(file.path(out_dir, "stores"))
    scope <- scopeProbe()
    plan <- orderRows(series(name))
    needed <- unique(plan$store)
    gens <- list()
    store_log <- data.frame()
    done <- list()
    chains <- list()
    plants <- list()
    table <- NULL
    for (id in needed) {
        spec <- STORES[STORES$id == id, ]
        stopifnot(nrow(spec) == 1L)
        # Disk: only the stores of one series are kept; a run's copy is deleted after the run.
        path <- buildStore(spec, work)
        gens[[id]] <- if (file.exists(paste0(path, ".gen.json"))) jsonlite::read_json(paste0(path, ".gen.json"), simplifyVector = TRUE) else list()
        if (file.exists(paste0(path, ".gen.json"))) file.copy(paste0(path, ".gen.json"), file.path(out_dir, "stores", paste0(id, ".gen.json")))
        store_log <- rbind(store_log, data.frame(store = id, exit = attr(path, "status") %||% 0L, seconds = attr(path, "seconds") %||% NA,
            rows = gens[[id]]$rows %||% NA, rows_after_rollup = gens[[id]]$rows_after_rollup %||% NA, input_sha256 = gens[[id]]$input_sha256 %||% NA))
        utils::write.table(store_log, file.path(out_dir, "stores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    }
    for (i in seq_len(nrow(plan))) {
        row <- plan[i, ]
        source_store <- file.path(work, row$store)
        if (!dir.exists(source_store)) {
            stamp("%s: no_store (generation failed; recorded in stores.tsv)", row$store)
            done[[length(done) + 1L]] <- list(id = sprintf("%s_%s_%s_%s%d", row$series, row$store, row$op, row$route, row$rep),
                row = row, exit = NA_integer_, wall = 0, result = NULL, override = "no_store")
            table <- tabulateRuns(done, gens, out_dir)
            next
        }
        stamp("run %d of %d: %s %s %s rep %d %s", i, nrow(plan), row$store, row$op, row$route, row$rep, row$launch)
        if (row$op %in% c("plant_heap", "plant_extern")) {
            plants[[length(plants) + 1L]] <- plantOne(row, out_dir, scope)
            utils::write.table(do.call(rbind, lapply(plants, function(p) data.frame(id = p$id, exit = p$exit,
                peak_above_baseline_gib = cell(p$plant$peak_above_baseline_bytes) / GiB,
                r_heap_peak_above_baseline_mib = cell(p$plant$r_heap_peak_above_baseline_mib),
                cgroup_memory_peak_gib = cell(p$plant$cgroup_memory_peak_bytes) / GiB,
                cgroup_reason = cell(p$plant$cgroup_reason), planted_bytes = cell(p$plant$planted$allocated_bytes)))),
                file.path(out_dir, "plants.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
            next
        }
        if (row$op == "chain") {
            chains[[length(chains) + 1L]] <- chainOne(row, source_store, out_dir, work, scope)
            all_steps <- do.call(rbind, lapply(chains, function(c) if (is.null(c$steps)) NULL else
                cbind(chain = c$id, store = c$row$store, c$steps)))
            if (!is.null(all_steps)) utils::write.table(all_steps, file.path(out_dir, "chain-steps.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE)
            next
        }
        done[[length(done) + 1L]] <- measureOne(row, source_store, out_dir, work, scope)
        table <- tabulateRuns(done, gens, out_dir)
    }
    stamp("series %s finished: %d rollup runs, %d chains%s", name, length(done), length(chains),
        if (is.null(table)) "" else paste0("; status counts: ", paste(names(table(table$status, useNA = "ifany")),
            table(table$status, useNA = "ifany"), collapse = ", ")))
}
`%||%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x)) y else x
main()
