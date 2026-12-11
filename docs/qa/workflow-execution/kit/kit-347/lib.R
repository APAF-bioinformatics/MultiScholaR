# KIT-347: shared helpers of the Overmyer 2021 benchmark. Base R plus digest and jsonlite only, so the pure parts (join
# rules, size rule, draws, calibration bounds) are tested without installing MultiScholaR (test-lib.R).
# Benchmark code only: nothing here is part of the package.

if (!exists("%||%", envir = baseenv())) `%||%` <- function(a, b) if (is.null(a)) b else a

K347 <- list(
    base_seed = 20261210L,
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
k347_unit_seed <- function(kind, n, index) {
    kinds <- c(draw = 1L, perm = 2L, full = 3L, integration_draw = 4L, integration_perm = 5L)
    as.integer((K347$base_seed + 100003L * kinds[[kind]] + 1009L * as.integer(n) + as.integer(index)) %% 2147483647L)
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
