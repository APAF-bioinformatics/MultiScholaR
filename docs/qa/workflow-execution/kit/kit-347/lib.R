# KIT-347: shared helpers of the Overmyer 2021 benchmark. Base R plus digest and jsonlite only, so the pure parts (join
# rules, size rule, draws, calibration bounds) are tested without installing MultiScholaR (test-lib.R).
# Benchmark code only: nothing here is part of the package.

if (!exists("%||%", envir = baseenv())) `%||%` <- function(a, b) if (is.null(a)) b else a

K347 <- list(
    base_seed = 20261210L,
    # KIT-442 D5: fresh seeds for the four label-permutation kinds (an offset on their seeds; 0L reproduces every KIT-428 seed).
    null_seed_offset = 50021L,
    null_seed_kinds = c("perm", "perm_rel", "integration_perm", "integration_enrich_null"),
    alpha = 0.05,
    # Binomial 99% bound of the null gate (ticket section 6): the largest count of permutations with any discovery that
    # still passes is qbinom(0.99, n_perm, 0.05).
    gate_level = 0.99,
    # age_band cut-points (revision 3, engineering choice recorded in the ticket): years, the SQLite top-codes at 90.
    age_breaks = c(-Inf, 50, 65, Inf),
    age_labels = c("lt50", "50to64", "ge65"),
    min_set_size = 5L,
    spacing_seconds = 2
)

k347_stop <- function(...) stop(structure(class = c("k347_stop", "error", "condition"),
    list(message = paste0("KIT-347 STOP: ", ...), call = NULL)))

k347_sha256 <- function(path) digest::digest(file = path, algo = "sha256")

# --- Joins (N4, M2) ------------------------------------------------------------------------------------------------

#' The MaxQuant experiment name of a SQLite rawfile: the documented prefix rule (the leading "202005" of the file date is
#' not in the experiment name: "20200514_ES_Albany_..." is "14_ES_Albany_...", "202005010_ES_..." is "010_ES_...").
k347_prot_experiment <- function(rawfile_name) sub("^202005", "", rawfile_name)

#' The LipiDex column of a rawfile: rawfile_name + ".raw (F<n>)"; the key of a column is the name without the suffix.
k347_lipid_key <- function(column) sub("\\.raw$", "", sub(" \\(F[0-9]+\\)$", "", column))

#' One-to-one join of file columns to SQLite rawfiles; stops unless every column is found exactly once.
#' @param keys the file's run names after the rule (one per column)
#' @param rawfile_name the SQLite rawfile names of that ome, already passed through the same rule
#' @param expected_n the number of columns that must match (129 + 7 for proteomics, 183 for lipids)
k347_join_runs <- function(keys, rawfile_key, expected_n, label) {
    if (anyDuplicated(keys) || anyDuplicated(rawfile_key)) k347_stop(label, ": a run name is not unique")
    hit <- match(keys, rawfile_key)
    if (anyNA(hit)) k347_stop(label, ": ", sum(is.na(hit)), " of ", length(keys), " columns have no rawfile, first: ",
        paste(utils::head(keys[is.na(hit)], 3L), collapse = ", "))
    if (length(keys) != expected_n) k347_stop(label, ": ", length(keys), " columns, expected ", expected_n)
    hit
}

#' GEO count-file column ("C12", "NC3") to the SQLite Sample_label ("COVID_12", "NONCOVID_03"; the series matrix titles
#' start with the same label).
k347_geo_label <- function(column) {
    m <- regmatches(column, regexec("^(NC|C)([0-9]+)$", column))
    vapply(m, function(x) if (length(x) == 3L) sprintf("%s_%02d", if (x[[2L]] == "NC") "NONCOVID" else "COVID",
        as.integer(x[[3L]])) else NA_character_, character(1))
}

# lower case: the lipid and metabolite imports sanitise sample names to lower case (F11), so P001 would not match p001 across omes
k347_patient_key <- function(sample_id) sprintf("p%03d", as.integer(sample_id))

k347_age_band <- function(age) {
    as.character(cut(as.numeric(age), K347$age_breaks, labels = K347$age_labels, right = FALSE))
}

# --- Draws and permutations (section 7) ----------------------------------------------------------------------------

#' Per-sex allocation of n patients of one group, proportional to the pool's sex mix (largest remainder).
k347_allocate_sex <- function(sex, n) {
    tab <- table(sex)
    if (n > length(sex)) k347_stop("n = ", n, " exceeds the pool of ", length(sex))
    exact <- n * tab / sum(tab)
    take <- floor(exact)
    left <- n - sum(take)
    if (left > 0L) {
        order_rem <- order(-(exact - take), names(tab))
        take[order_rem[seq_len(left)]] <- take[order_rem[seq_len(left)]] + 1L
    }
    take <- pmin(take, tab)
    while (sum(take) < n) { # a stratum smaller than its allocation hands the remainder on
        room <- which(take < tab)
        take[room[[1L]]] <- take[room[[1L]]] + 1L
    }
    take
}

#' A seeded draw of n patients per ICU group, stratified by sex. `samples` has patient, icu (0/1), sex.
k347_draw <- function(samples, n, seed) {
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    picked <- unlist(lapply(split(samples, samples$icu), function(g) {
        take <- k347_allocate_sex(g$sex, n)
        unlist(lapply(names(take), function(s) {
            pool <- g$patient[g$sex == s]
            if (take[[s]] == 0L) character() else pool[sample.int(length(pool), take[[s]])]
        }))
    }), use.names = FALSE)
    sort(picked)
}

#' ICU labels permuted among patients inside each sex stratum (covariates stay with their patients; the group sizes are
#' kept per stratum). Returns the permuted icu vector aligned to `samples`.
k347_permute_labels <- function(samples, seed) {
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    out <- samples$icu
    for (s in unique(samples$sex)) {
        idx <- which(samples$sex == s)
        out[idx] <- samples$icu[idx][sample.int(length(idx))]
    }
    out
}

#' Mean pairwise overlap (share of the n patients per draw shared) of a list of draws.
k347_mean_overlap <- function(draws) {
    if (length(draws) < 2L) return(NA_real_)
    pairs <- utils::combn(length(draws), 2L)
    mean(apply(pairs, 2L, function(p) length(intersect(draws[[p[[1L]]]], draws[[p[[2L]]]])) / length(draws[[1L]])))
}

#' The seed of a unit: a fixed function of the base seed, the ome, the kind and the index (recorded in the manifest).
k347_unit_seed <- function(kind, n, index, offset = 0L) {
    # KIT-428: integration_enrich_null (the permuted-factor enrichment null, H7) and perm_rel (the RNA null on the release build with fresh
    # seeds, H12) have their own kinds, so that no seed of the KIT-347 kinds is reused (the kind spacing 100,003 keeps them apart).
    kinds <- c(draw = 1L, perm = 2L, full = 3L, integration_draw = 4L, integration_perm = 5L, integration_enrich_null = 6L, perm_rel = 7L)
    as.integer((K347$base_seed + 100003L * kinds[[kind]] + 1009L * as.integer(n) + as.integer(index) + as.integer(offset)) %% 2147483647L)
}

#' KIT-442 D5: the seed of a unit's kind, with the declared offset for the four label-permutation kinds. The lifecycle instrument units
#' `lc-nullarm-*` (K428-R1-11, KIT-347's own perm seeds 1, 2, 37 and their hard-coded call counts) keep offset 0. Called from both places of
#' run-job.R that compute a unit's seed, so `unit-seeds.tsv` and the permutation actually used cannot disagree.
k347_unit_seed_for <- function(unit, kind, n, index) {
    offset <- if (kind %in% K347$null_seed_kinds && !grepl("^lc-nullarm-", unit)) K347$null_seed_offset else 0L
    k347_unit_seed(kind, n, index, offset = offset)
}

# --- Decision rule (section 6) -------------------------------------------------------------------------------------

#' The null gate's largest passing count: the binomial upper bound of the number of permutations with any discovery.
k347_gate_max <- function(n_perm, p = K347$alpha, level = K347$gate_level) as.integer(stats::qbinom(level, n_perm, p))

#' Descriptive calibration (Re-audit 1, R3.2): the mean share of unadjusted p < 0.05 over permutations, with the 0.05 +/-
#' binomial 99% band for the number of tested features of one permutation. Features are correlated, so the band is a
#' reference width, not a test; the measure is reported, never gating.
k347_share_band <- function(n_features, p = K347$alpha, level = K347$gate_level) {
    q <- stats::qbinom(c((1 - level) / 2, 1 - (1 - level) / 2), n_features, p) / n_features
    c(lower = q[[1L]], upper = q[[2L]])
}

k347_share_summary <- function(shares, n_features) {
    band <- k347_share_band(n_features)
    data.frame(mean_share_p05 = mean(shares), n_permutations = length(shares), n_features = n_features,
        band_lower = band[["lower"]], band_upper = band[["upper"]],
        within_band = mean(shares) >= band[["lower"]] && mean(shares) <= band[["upper"]])
}

# --- Size rule (N7) ------------------------------------------------------------------------------------------------

#' The scored (set, view) pairs. `terms` is a FULL membership table of one view (every annotated set, not only the
#' significant ones; F12): columns set, term_size_in_background (members among the measured features). Sets absent from it
#' are "not scored" (never "not recovered"). Reads no p-value and no outcome; a table without the size column stops.
k347_size_rule <- function(sets, view, terms, min_size = K347$min_set_size) {
    if (!all(c("set", "term_size_in_background") %in% names(terms))) k347_stop("size rule: the membership table needs the columns set and term_size_in_background")
    got <- terms$term_size_in_background[match(sets, terms$set)]
    data.frame(set = sets, view = view, members_measured = got,
        scored = !is.na(got) & got >= min_size,
        reason = ifelse(is.na(got), "not in the annotation of the measured features (not scored)",
            ifelse(got >= min_size, "scored", sprintf("%d measured members < %d (not scored)", as.integer(got), min_size))),
        stringsAsFactors = FALSE)
}

# --- Measurement (section 8; M7, M8) -------------------------------------------------------------------------------

k347_status_mib <- function(field) {
    line <- grep(paste0("^", field, ":"), readLines("/proc/self/status"), value = TRUE)
    if (length(line) != 1L) return(NA_real_)
    round(as.numeric(sub("^[^0-9]*([0-9]+).*$", "\\1", line)) / 1024, 1)
}

#' A recorder: step rows appended to a TSV as each step ends (so a killed job leaves its record), the current step label
#' in a file the 1 s sampler reads. Per-step figures: wall seconds (online-call spacing excluded and logged apart),
#' VmHWM after /proc/self/clear_refs (this process only; it still carries the memory earlier steps left resident, so a
#' step's figure is the process peak during the step, not the step's own need), R `gc()` max used since the step's
#' start, and the tree peak from the sampler (children included). The run is in process, not in the managed worker.
k347_recorder <- function(dir, job) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    rec <- new.env(parent = emptyenv())
    rec$steps_file <- file.path(dir, "steps.tsv")
    rec$label_file <- file.path(dir, "current-step.txt")
    rec$job <- job
    rec$spacing <- 0
    rec$last_call <- -Inf
    rec$context <- ""
    writeLines("idle", rec$label_file)
    rec
}

k347_set_context <- function(rec, context) rec$context <- context

k347_write_row <- function(rec, row) {
    first <- !file.exists(rec$steps_file)
    utils::write.table(row, rec$steps_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = first,
        append = !first, na = "NA")
}

#' An online call, spaced (1 per 2 s per job); the waiting is added to the recorder's spacing, not to the step's wall.
k347_online <- function(rec, fn) {
    wait <- K347$spacing_seconds - (proc.time()[["elapsed"]] - rec$last_call)
    if (wait > 0) {
        Sys.sleep(wait)
        rec$spacing <- rec$spacing + wait
    }
    on.exit(rec$last_call <- proc.time()[["elapsed"]])
    fn()
}

#' Run one measured step. `fn` runs; an error is recorded (status error:<class>) and re-raised unless `reraise` is FALSE.
k347_step <- function(rec, id, fn, reraise = TRUE) {
    writeLines(paste0(rec$context, "|", id), rec$label_file)
    invisible(gc(reset = TRUE, full = TRUE))
    try(writeLines("5", "/proc/self/clear_refs"), silent = TRUE)
    rec$spacing <- 0
    started <- proc.time()[["elapsed"]]
    started_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC")
    err <- NULL
    where <- character()
    value <- tryCatch(withCallingHandlers(fn(), error = function(e) {
        # the functions on the stack when the error was raised (names only; printed for a tolerated failure)
        where <<- unique(vapply(utils::tail(sys.calls(), 40L), function(cl) substr(paste(deparse(cl[[1L]], nlines = 1L), collapse = ""), 1L, 60L), character(1)))
    }), error = function(e) {
        err <<- e
        NULL
    })
    wall <- proc.time()[["elapsed"]] - started
    mem <- gc()
    heap_max_mib <- round(sum(mem[, ncol(mem)]) , 1) # "max used" (Mb) of Ncells + Vcells, since gc(reset = TRUE)
    status <- if (is.null(err)) "ok" else paste0("error:", class(err)[[1L]])
    k347_write_row(rec, data.frame(job = rec$job, context = rec$context, step = id, status = status,
        started_utc = started_utc, wall_s_total = round(wall, 3), spacing_s = round(rec$spacing, 3),
        wall_s_excl_spacing = round(wall - rec$spacing, 3), vmhwm_mib = k347_status_mib("VmHWM"),
        vmrss_mib = k347_status_mib("VmRSS"), gc_max_used_mib = heap_max_mib, stringsAsFactors = FALSE))
    writeLines("idle", rec$label_file)
    if (!is.null(err) && reraise) stop(err)
    # a step that is allowed to fail still says why in the log (capped; the message carries no sample data)
    if (!is.null(err)) message("KIT-347 step ", id, " failed (", class(err)[[1L]], "): ", substr(gsub("[\r\n]+", " ", conditionMessage(err)), 1L, 300L), "\n  raised in: ", paste(utils::tail(where, 14L), collapse = " > "))
    invisible(value)
}

# --- Small helpers -------------------------------------------------------------------------------------------------

#' Written to a temporary file and renamed, so a job killed during the write leaves the old file whole, never a truncated one (P-D8, W1).
k347_write_tsv <- function(x, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(path, ".part")
    utils::write.table(x, tmp, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    if (!file.rename(tmp, path)) { file.copy(tmp, path, overwrite = TRUE); unlink(tmp) }
    invisible(path)
}

#' A message safe to keep in a status table: no tab, line break or double quote (a quote would swallow the rows that follow it), the names
#' of the internal engines masked (the upload filter would otherwise withhold the table), at most `n` characters (O-D9, W5).
k347_clean_message <- function(x, n = 200L) substr(gsub("fast_?(duckdb|limpa_?dpc)", "[engine]", gsub("[\t\r\n\"]+", " ", as.character(x)), ignore.case = TRUE), 1L, n)

k347_read_tsv <- function(path) utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)

k347_args <- function(args = commandArgs(trailingOnly = TRUE)) {
    stopifnot(length(args) %% 2L == 0L)
    stats::setNames(as.list(args[seq(2L, length(args), 2L)]), sub("^--", "", args[seq(1L, length(args), 2L)]))
}

# --- Term ids across engines (N6.4) --------------------------------------------------------------------------------

#' One key for a pathway across the engines: g:Profiler "KEGG:04610" / "REAC:R-HSA-6798695" / "GO:0006953", STRING
#' "hsa04610" / "HSA-6798695" / "GO:0006953", KEGG REST "path:hsa04610", Reactome "R-HSA-6798695".
k347_term_key <- function(id) {
    id <- sub("^path:", "", as.character(id))
    out <- rep(NA_character_, length(id))
    go <- grepl("^GO:[0-9]+$", id); out[go] <- id[go]
    kegg <- grepl("^(KEGG:|hsa|map)[0-9]+$", id, ignore.case = TRUE) | grepl("^KEGG:[0-9]+$", id)
    out[kegg] <- paste0("KEGG:", sprintf("%05d", as.integer(sub("^[^0-9]*", "", id[kegg]))))
    reac <- grepl("^(REAC:)?(R-)?HSA-[0-9]+$", id, ignore.case = TRUE) | grepl("^REAC:[0-9]+$", id)
    out[reac] <- paste0("REAC:", sub("^.*[^0-9]", "", id[reac]))
    out
}

# --- Scoring helpers (decision rule, section 6) --------------------------------------------------------------------------

#' Benjamini-Hochberg adjusted p-values within each (contrast, assay): the declared gate statistic, not msrval's `s_own`
#' (Storey's q-value for proteomics, lipids and metabolites; F13).
k347_bh_by <- function(p, contrast, assay) {
    ave(p, paste(contrast, assay, sep = "\r"), FUN = function(x) stats::p.adjust(x, "BH"))
}

#' Is a term recovered: adjusted p < 0.05 and, for a directional target, in the expected direction ("up" = higher in ICU).
k347_recovered <- function(p_adjusted, direction_icu, expected, alpha = K347$alpha) {
    sig <- !is.na(p_adjusted) & p_adjusted < alpha
    if (identical(expected, "nondirectional")) return(sig)
    if (!expected %in% c("up", "down")) k347_stop("no recovery rule for expected = ", expected)
    sig & !is.na(direction_icu) & direction_icu == expected
}

#' Direction of an enrichment row relative to ICU. `raw` is the engine's own direction word or score (STRING: "top" or
#' "bottom", else the sign of enrichmentScore; camera: "Up" or "Down"; "both ends" is "both" and never recovers a
#' directional target); `orientation` is +1 when a high factor value, after the app's own direction sign, means higher in
#' ICU and -1 otherwise. Stops on a value it cannot read (no silent default).
k347_direction_icu <- function(raw, orientation) {
    if (is.na(orientation)) return(rep("unoriented", length(raw)))
    r <- tolower(trimws(as.character(raw)))
    d <- ifelse(r %in% c("up", "top"), "up", ifelse(r %in% c("down", "bottom"), "down", ifelse(r %in% c("both", "both ends"), "both", NA_character_)))
    num <- suppressWarnings(as.numeric(r))
    fill <- is.na(d) & !is.na(num)
    d[fill] <- ifelse(num[fill] > 0, "up", "down")
    if (anyNA(d)) k347_stop("an enrichment direction could not be read: ", paste(utils::head(unique(raw[is.na(d)]), 3L), collapse = ", "))
    if (orientation < 0) d <- ifelse(d == "up", "down", ifelse(d == "down", "up", d))
    d
}

#' The rows of one enrichment term table in one shape, by the engine's own column names (no tolerant matching: a missing
#' column stops). engine: "string" (termID, falseDiscoveryRate, direction or enrichmentScore, the app's own names), "camera" (KEGG and
#' Reactome over-representation: ID, p.adjust, Direction, setSize) or "gprofiler" (term_id, p_value, term_size).
#' @return data.frame(key, p_adjusted, direction_raw, size, rank, n_terms), ordered by p_adjusted.
k347_enrich_rows <- function(t, engine) {
    spec <- switch(engine,
        string = c(id = "termID", p = "falseDiscoveryRate"),
        camera = c(id = "ID", p = "p.adjust", dir = "Direction", size = "setSize"),
        gprofiler = c(id = "term_id", p = "p_value", size = "term_size"),
        k347_stop("unknown enrichment engine ", engine))
    # an answer with no term at all is a result with 0 rows (VAL-845 (7)); a 0 x 0 table is the same answer without its header (I-D1, O-D1)
    if (!length(names(t))) return(data.frame(key = character(), p_adjusted = numeric(), direction_raw = character(), size = numeric(), rank = integer(), n_terms = integer(), stringsAsFactors = FALSE))
    need <- setdiff(spec[c("id", "p")], names(t))
    if (length(need)) k347_stop(engine, " term table lacks the column(s) ", paste(need, collapse = ", "), "; it has ", paste(names(t), collapse = ", "))
    dir_raw <- if (engine == "camera") { if (!"Direction" %in% names(t)) k347_stop("camera term table lacks Direction"); t[["Direction"]] }
        else if (engine == "string") { if ("direction" %in% names(t)) t[["direction"]] else if ("enrichmentScore" %in% names(t)) t[["enrichmentScore"]] else k347_stop("STRING term table lacks direction and enrichmentScore") }
        else rep(NA_character_, nrow(t))
    size <- if (!is.na(spec["size"]) && spec[["size"]] %in% names(t)) as.numeric(t[[spec[["size"]]]]) else rep(NA_real_, nrow(t))
    out <- data.frame(key = k347_term_key(t[[spec[["id"]]]]), p_adjusted = as.numeric(t[[spec[["p"]]]]), direction_raw = as.character(dir_raw),
        size = size, stringsAsFactors = FALSE)
    out <- out[order(out$p_adjusted), , drop = FALSE]
    out$rank <- seq_len(nrow(out)); out$n_terms <- rep(nrow(out), nrow(out))   # a length-1 value cannot be assigned to a 0-row frame
    out
}

#' Recovery of one (key, expected direction) among the enrichment rows of one unit and view: `rows` has key, p_adjusted,
#' direction_icu ("up"/"down" in ICU space, "both", "unoriented", or NA) and rank. An absent key is "not recovered" (the
#' pair was scored by the frozen size rule before any p-value was read). A decoy (expected "none") is "flagged" when it is
#' significant in either direction.
k347_recovery <- function(rows, key, expected) {
    r <- rows[!is.na(rows$key) & rows$key == key, , drop = FALSE]
    mode <- if (expected %in% c("none", "nondirectional")) "nondirectional" else expected
    hit <- k347_recovered(r$p_adjusted, r$direction_icu, mode)
    data.frame(present = nrow(r) > 0L, recovered = any(hit), best_rank = if (any(hit)) min(r$rank[hit]) else NA_integer_,
        n_terms = if (nrow(r)) r$n_terms[[1L]] else NA_integer_)
}

#' The correctness gate per view and engine: PASS if at least half of the scored targets are recovered; a view with no
#' scored target has no gate. `rec` has view, engine, role, scored, recovered (one row per scored-or-not pair).
k347_gate_correctness <- function(rec) {
    sub <- rec[rec$role == "target", , drop = FALSE]
    keys <- unique(sub[c("view", "engine")])
    if (!nrow(keys)) return(data.frame(view = character(), engine = character(), n_targets = integer(), n_scored = integer(),
        n_recovered = integer(), verdict = character()))
    do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
        g <- sub[sub$view == keys$view[[i]] & sub$engine == keys$engine[[i]], , drop = FALSE]
        sc <- g[g$scored, , drop = FALSE]
        data.frame(view = keys$view[[i]], engine = keys$engine[[i]], n_targets = nrow(g), n_scored = nrow(sc), n_recovered = sum(sc$recovered),
            verdict = if (!nrow(sc)) "NO GATE (no scored target)" else if (sum(sc$recovered) / nrow(sc) >= 0.5) "PASS" else "FAIL")
    }))
}

#' The integration gate: PASS if a factor associated with ICU at BH < 0.05 has an enrichment that recovers at least one
#' scored target. `rec` has the integration pairs' scored and recovered (restricted to associated factors by the caller).
k347_gate_integration <- function(rec, any_associated) {
    if (!isTRUE(any_associated)) return("FAIL (no factor associated with ICU at BH < 0.05)")
    sc <- rec[rec$role == "target" & rec$scored, , drop = FALSE]
    if (!nrow(sc)) return("NO GATE (no scored target)")
    if (any(sc$recovered)) "PASS" else "FAIL"
}


# --- KIT-428 (Figure 4 re-run): pure helpers of the new exports, the permuted-factor enrichment null and its rule -----------------
# Each is called by run-job.R or aggregate.R and tested here and in test-aggregate.R without MultiScholaR.
K347$enrich_perms <- 99L           # H7: permuted-factor answers per view (FD-5)
K347$enrich_chunk <- 5L            # H7: permutations per job (the worst-case bound with KIT-429's look-up is recorded in KIT-428.md)
K347$calibration_seed <- 20261216L # H10: the seed of the planted-set noise
K347$calibration_spread <- 0.01    # H10: standard deviation of the noise
K347$rule_alpha <- 0.05            # H8

#' The test the app pre-selects for the RNA design of a unit (K428-12): the rank test with 20 or more per group, edgeR below.
#' `n_group` is the smaller group's size (all 50 for a full-n unit).
k347_expected_da_test <- function(n_group) if (as.integer(n_group) >= 20L) "wilcoxon" else "edgeR_QL"

#' Values permuted among patients inside strata (sex); covariates stay with their patients. Returns the permuted vector.
k347_permute_within <- function(x, strata, seed) {
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    out <- x
    for (s in unique(strata)) {
        idx <- which(strata == s)
        out[idx] <- x[idx][sample.int(length(idx))]
    }
    out
}

#' H1: the feature id that the direction sentence names is replaced, in every sentence, by "[feature]" (the view and the sign stay).
k347_redact_summary <- function(lines, ids) {
    lines <- as.character(lines)
    for (id in unique(ids[!is.na(ids) & nzchar(ids)])) lines <- gsub(id, "[feature]", lines, fixed = TRUE)
    lines
}

#' H4 (K428-07): counts of one ranked list, no identifier: ranked; ranked and in the model; ranked and observed in fewer than half
#' the patients; of those how many fall in the top and bottom `top` ranks by correlation (rank 1 = highest).
k347_rank_counts <- function(ranking, samples, model_ids, top = 50L) {
    r <- ranking[ranking$status == "ranked", , drop = FALSE]
    n <- nrow(r)
    pos <- integer(n); pos[order(-r$correlation, r$feature_id)] <- seq_len(n)
    low <- !is.na(r$n_samples) & r$n_samples < 0.5 * samples
    data.frame(ranked = n, ranked_in_model = sum(r$feature_id %in% model_ids), observed_below_half = sum(low),
        low_in_top = sum(low & pos <= top), low_in_bottom = sum(low & pos > n - top), samples = as.integer(samples))
}

#' H4: STRING's name look-up counts of one call (the fields KIT-429 adds to the product), one row.
k347_lookup_row <- function(lookup) {
    n <- function(x) if (is.null(x) || !length(x)) NA_integer_ else as.integer(x[[1L]])
    data.frame(state = as.character(lookup$state %||% NA_character_), sent = n(lookup$sent), recognised = n(lookup$recognised),
        unrecognised = n(lookup$unrecognised), stringsAsFactors = FALSE)
}

#' H5: terms returned per STRING category and the largest `genesInSet` of each (no gene-level row).
k347_term_sizes <- function(terms) {
    empty <- data.frame(category = character(), n_terms = integer(), max_genes_in_set = numeric(), stringsAsFactors = FALSE)
    if (!is.data.frame(terms) || !nrow(terms)) return(empty)
    if (!all(c("category", "genesInSet") %in% names(terms))) k347_stop("the STRING answer lacks category or genesInSet; it has ", paste(names(terms), collapse = ", "))
    g <- split(terms, as.character(terms$category))
    data.frame(category = names(g), n_terms = vapply(g, nrow, 1L),
        max_genes_in_set = vapply(g, function(x) suppressWarnings(max(as.numeric(x$genesInSet), na.rm = TRUE)), 1), row.names = NULL, stringsAsFactors = FALSE)
}

#' H5: the rows of the scored sets and decoys (term keys) of one STRING answer: genes mapped, genes in the set, the method, the score.
k347_target_detail <- function(terms, keys) {
    cols <- c("category", "genesMapped", "genesInSet", "method", "enrichmentScore", "direction", "falseDiscoveryRate")
    if (!is.data.frame(terms) || !nrow(terms) || !"termID" %in% names(terms)) return(NULL)
    key <- k347_term_key(terms$termID)
    t <- terms[!is.na(key) & key %in% keys, , drop = FALSE]
    if (!nrow(t)) return(NULL)
    out <- data.frame(key = key[!is.na(key) & key %in% keys], stringsAsFactors = FALSE)
    for (cn in cols) out[[cn]] <- if (cn %in% names(t)) t[[cn]] else NA
    out
}

#' H3: the support table with the leave-out correlations (one row per factor; no sample identifier).
k347_support_frame <- function(sup) {
    t <- if (!is.null(sup) && is.data.frame(sup$table) && nrow(sup$table)) sup$table else NULL
    if (is.null(t)) return(data.frame(factor = NA_character_, status = "not_assessed", reason = NA_character_, refits = as.integer(sup$refits %||% 0L),
        lowest_correlation = NA_real_, median_correlation = NA_real_, largest_sample_share = NA_real_, largest_sample_limit = NA_real_, stringsAsFactors = FALSE))
    col <- function(n) if (n %in% names(t)) t[[n]] else rep(NA, nrow(t))
    data.frame(factor = t$factor, status = t$status, reason = k347_clean_message(col("reason")), refits = as.integer(sup$refits %||% NA),
        lowest_correlation = as.numeric(col("lowest_correlation")), median_correlation = as.numeric(col("median_correlation")),
        largest_sample_share = as.numeric(col("largest_sample_share")), largest_sample_limit = as.numeric(col("largest_sample_limit")), stringsAsFactors = FALSE)
}

#' H2: variance explained, one row per factor and view.
k347_variance_frame <- function(v) {
    if (!is.data.frame(v) || !all(c("factor", "view", "r2_percent") %in% names(v))) k347_stop("the variance table lacks factor, view or r2_percent")
    data.frame(factor = as.character(v$factor), view = as.character(v$view), r2_percent = as.numeric(v$r2_percent), stringsAsFactors = FALSE)
}

#' H15: features that entered the model, per view.
k347_model_counts <- function(weights) {
    if (!is.data.frame(weights) || !all(c("view", "feature_id") %in% names(weights))) k347_stop("the weights table lacks view or feature_id")
    g <- split(as.character(weights$feature_id), as.character(weights$view))
    data.frame(view = names(g), features = vapply(g, function(x) length(unique(x)), 1L), row.names = NULL, stringsAsFactors = FALSE)
}

#' H7: the identity record of the scored factor (long form): its position, a hash of its values, variance explained per view and the
#' ICU association. `fv` has biological_sample and one column per factor.
k347_identity <- function(fv, factor, fcols, variance, assoc) {
    x <- fv[order(as.character(fv$biological_sample)), , drop = FALSE]
    sha <- digest::digest(paste(sprintf("%s:%.10g", x$biological_sample, x[[factor]]), collapse = "|"), algo = "sha256", serialize = FALSE)
    v <- variance[variance$factor == factor, , drop = FALSE]
    data.frame(field = c("factor", "position", "factor_values_sha256", paste0("variance:", v$view), "association_p_adjusted"),
        value = c(factor, match(factor, fcols), sha, sprintf("%.6f", v$r2_percent), sprintf("%.6g", assoc$p_adjusted[match(factor, assoc$factor)])), stringsAsFactors = FALSE)
}

#' H7 (K428-R1-01): two identity records equal (hash) or within the declared tolerance (position equal; variance within 0.5 points; the
#' association p within a factor of 2), otherwise invalid. Returns "equal", "within_tolerance" or "invalid".
k347_identity_compare <- function(a, b) {
    g <- function(x, f) { v <- x$value[x$field == f]; if (length(v)) v[[1L]] else NA_character_ }
    ha <- g(a, "factor_values_sha256"); hb <- g(b, "factor_values_sha256")
    if (!is.na(ha) && identical(ha, hb)) return("equal")
    if (is.na(g(a, "position")) || !identical(g(a, "position"), g(b, "position"))) return("invalid")
    vf <- union(grep("^variance:", a$field, value = TRUE), grep("^variance:", b$field, value = TRUE))
    for (f in vf) { x <- suppressWarnings(as.numeric(g(a, f))); y <- suppressWarnings(as.numeric(g(b, f))); if (is.na(x) || is.na(y) || abs(x - y) > 0.5) return("invalid") }
    pa <- suppressWarnings(as.numeric(g(a, "association_p_adjusted"))); pb <- suppressWarnings(as.numeric(g(b, "association_p_adjusted")))
    if (is.na(pa) || is.na(pb)) return("invalid")
    if (!(pa / pb <= 2 && pa / pb >= 0.5)) return("invalid")
    "within_tolerance"
}

#' H8: e of one pathway in one answer: -log10 of STRING's FDR for the pathway in the expected direction (non-directional: any row,
#' "both ends" included); a pathway not returned, or returned only in the unexpected direction, has e = 0. `rows`: key, p_adjusted,
#' direction_icu. A pathway in several rows takes the largest e among the rows that count.
k347_enrich_e <- function(rows, key, expected) {
    r <- rows[!is.na(rows$key) & rows$key == key, , drop = FALSE]
    if (!nrow(r)) return(0)
    if (!expected %in% c("up", "down")) count <- rep(TRUE, nrow(r)) else count <- !is.na(r$direction_icu) & r$direction_icu == expected
    p <- as.numeric(r$p_adjusted[count])
    p <- p[!is.na(p)]
    if (!length(p)) return(0)
    max(-log10(pmax(p, 1e-300)))
}

#' H8: the rule. e0 of the real factor; `eb` the permuted values (one per valid permutation); ties count as reaching e0. p = (1 + k) / (B + 1).
#' With fewer than `n_perm` valid permutations the rule is INCOMPLETE, never computed with a smaller B.
k347_pathway_rule <- function(e0, eb, n_perm = K347$enrich_perms, alpha = K347$rule_alpha) {
    if (length(eb) < n_perm) return(data.frame(e0 = e0, valid_permutations = length(eb), k = NA_integer_, p = NA_real_, above_base_rate = NA, status = "INCOMPLETE"))
    k <- sum(eb >= e0 - 1e-12)
    data.frame(e0 = e0, valid_permutations = length(eb), k = as.integer(k), p = (1 + k) / (n_perm + 1),
        above_base_rate = (1 + k) <= alpha * (n_perm + 1) + 1e-9, status = "computed")
}

#' H9: the post hoc expected direction. `tp` (frozen/targets-posthoc.tsv) names the sets scored without direction in the new scoring only.
k347_apply_posthoc <- function(pairs, tp) {
    nd <- tp$set[tp$expected == "nondirectional"]
    pairs$expected[pairs$set_id %in% nd] <- "nondirectional"
    pairs
}

#' H10: the planted-set values: the identifiers sorted, members 1 + z, the others z, z normal with the declared spread and seed.
k347_calibration_values <- function(ids, members, seed = K347$calibration_seed, spread = K347$calibration_spread) {
    ids <- sort(unique(ids))
    set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
    z <- stats::rnorm(length(ids), 0, spread)
    data.frame(identifier = ids, value = z + as.numeric(ids %in% members), stringsAsFactors = FALSE)
}

#' H10: one calibration row: can STRING return the planted set (FDR below 0.05 in the top direction)?
k347_calibration_row <- function(view, set_id, key, members_measured, terms, alpha = K347$alpha) {
    r <- if (is.data.frame(terms) && nrow(terms)) k347_enrich_rows(terms, "string") else NULL
    r <- if (is.null(r)) r else r[!is.na(r$key) & r$key == key, , drop = FALSE]
    top <- if (!is.null(r) && nrow(r)) k347_direction_icu(r$direction_raw, 1) == "up" & !is.na(r$p_adjusted) & r$p_adjusted < alpha else logical()
    data.frame(view = view, set_id = set_id, key = key, members_measured = as.integer(members_measured), returned = !is.null(r) && nrow(r) > 0L,
        fdr = if (length(top) && any(top)) min(r$p_adjusted[top]) else NA_real_, can_return = length(top) > 0L && any(top), outcome = "answered", stringsAsFactors = FALSE)
}

#' VAL-994: the outcome of one calibration set. A set STRING does not answer within the app's own limit (90 polls over 920 s: the step's
#' service-timeout class) is a recorded outcome, not a harness failure; any other failure has no outcome (NA) and stops the unit.
k347_calibration_outcome <- function(answered, step_status) {
    if (isTRUE(answered)) "answered" else if (identical(step_status, "error:integration_enrichment_service_timeout")) "not_answered_within_limit" else NA_character_
}

#' The last step status the recorder wrote (NA before any step).
k347_last_step_status <- function(rec) { x <- if (file.exists(rec$steps_file)) k347_read_tsv(rec$steps_file); if (is.data.frame(x) && nrow(x)) as.character(x$status[[nrow(x)]]) else NA_character_ }

#' VAL-994: per view, the sets answered, answered with can_return TRUE and FALSE, not answered within the app's limit, and not scored (size rule).
k347_calibration_counts <- function(cal) {
    if (!"outcome" %in% names(cal)) cal$outcome <- ifelse(is.na(cal$can_return), "not_scored_size", "answered")
    do.call(rbind, lapply(split(cal, cal$view), function(x) data.frame(view = x$view[[1L]], sets = nrow(x), answered = sum(x$outcome == "answered"),
        can_return_true = sum(x$outcome == "answered" & x$can_return %in% c(TRUE, "TRUE")), can_return_false = sum(x$outcome == "answered" & x$can_return %in% c(FALSE, "FALSE")),
        not_answered = sum(x$outcome == "not_answered_within_limit"), not_scored_size = sum(x$outcome == "not_scored_size"), row.names = NULL, stringsAsFactors = FALSE)))
}

#' I428-09: the STRING version of one answer (the product's `version$string_version`), NA when the answer does not carry it.
k347_string_version <- function(x) {
    v <- tryCatch(x$version$string_version, error = function(e) NULL)
    if (length(v) && !is.null(v) && !is.na(v[[1L]])) as.character(v[[1L]]) else NA_character_
}

#' H8 (descriptive, VAL-975): the STRING category label to the g:Profiler source that holds its testable sets.
K347_CATEGORY_SOURCE <- c(KEGG = "KEGG", Reactome = "REAC", RCTM = "REAC", Process = "GO:BP", Function = "GO:MF", Component = "GO:CC")

#' H14: the files of a summary folder that are not aggregate: an inventory file (feature-level job output) or a table with a top20 column.
#' Returns their names (empty when the folder is aggregate-only).
k347_assert_aggregate_only <- function(dir) {
    bad <- list.files(dir, "^(da-full|da-fullbatch|membership-|uniprot-cache|driver-console|steps-app)", full.names = FALSE)
    for (f in list.files(dir, "\\.tsv$", full.names = TRUE)) {
        h <- tryCatch(readLines(f, n = 1L, warn = FALSE), error = function(e) "")
        if (length(h) && grepl("(^|\t)top20(\t|$)", h)) bad <- c(bad, basename(f))
    }
    bad
}

#' H6 (K428-18): the sizes of the lists the app flagged as small (KIT-429: 1 to 4 proteins it can test), "" when none. `small` is the run's
#' `small_list` (comparison, direction, proteins) or NULL.
k347_small_sizes <- function(small) if (NROW(small)) paste(sort(as.integer(small$proteins)), collapse = ";") else ""
