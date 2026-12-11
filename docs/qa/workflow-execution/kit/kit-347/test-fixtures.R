# KIT-347 test fixtures: synthetic job folders in the shapes run-job.R writes (units-status.tsv, unit-results.tsv,
# prot-enrichment-status/terms.tsv, membership-<ome>.tsv, integration/<tag>-*.tsv, measure/steps.tsv, hook-errors.tsv, units.tsv),
# after the artifacts of lifecycle run 48706020728. Sourced by test-aggregate.R and test-aggregate-states.R (after lib.R).
OMES <- c("proteomics", "transcriptomics", "lipidomics", "metabolomics")
INT_OMICS <- c("Lipidomics", "Metabolomics", "Proteomics", "Transcriptomics")
PROT_MEM <- data.frame(tag = "full-proteomics", view = "proteomics", n_background = 5000L, gprofiler_version = "e114",
    set = c("KEGG:04610", "GO:0006953", "REAC:114608", "REAC:909733", "KEGG:00100", "KEGG:00970", "KEGG:04146"),
    term_size_in_background = c(60L, 90L, 4L, 30L, 20L, 25L, 15L), source = "KEGG", stringsAsFactors = FALSE)
TRX_MEM <- data.frame(tag = "full-transcriptomics", view = "transcriptomics", n_background = 15000L, gprofiler_version = "e114",
    set = c("KEGG:04660", "REAC:6798695", "REAC:909733", "KEGG:00100", "KEGG:00970", "KEGG:04146"),
    term_size_in_background = c(80L, 400L, 60L, 40L, 70L, 60L), source = "KEGG", stringsAsFactors = FALSE)
unit_type <- function(u) if (grepl("^null-", u)) "perm" else if (grepl("^curve-", u)) "curve" else if (grepl("^intnull-", u)) "intnull" else
    if (grepl("^intcurve-", u)) "intcurve" else if (grepl("^fullbatch-", u)) "fullbatch" else
    switch(u, "full-proteomics" = "fullprot", "full-transcriptomics" = "fulltrx", "full-lipidomics" = "fullother", "full-metabolomics" = "fullother", "full-int" = "fullint")
unit_ome <- function(u) if (grepl("^(null|curve|fullbatch)-", u)) sub("^(null|curve|fullbatch)-([a-z]+).*$", "\\2", u) else
    if (grepl("^full-[a-z]+$", u) && u != "full-int") sub("^full-", "", u) else NA_character_
is_int <- function(u) unit_type(u) %in% c("intnull", "intcurve", "fullint")
res_row <- function(unit, ome, exit = "completed", n_bh = 0L, na = FALSE, partial = FALSE) {
    done <- identical(exit, "completed") && !na
    data.frame(unit = unit, ome = ome, exit = exit, n_tested = if (done) 2000L else NA_integer_, n_bh_sig = if (done && !partial) as.integer(n_bh) else NA_integer_,
        n_s_own_sig = if (done) 0L else NA_integer_, share_p05 = if (done) 0.05 else NA_real_, top20 = if (done) "a;b" else NA_character_, stringsAsFactors = FALSE)
}
step_rows <- function(unit, steps, status = rep("ok", length(steps))) data.frame(job = "k347-x", context = unit, step = steps, status = status,
    started_utc = "2026-12-11T00:00:00.000Z", wall_s_total = 1, spacing_s = 0, wall_s_excl_spacing = 1, vmhwm_mib = 100, vmrss_mib = 100,
    gc_max_used_mib = 50, stringsAsFactors = FALSE)
terms_rows <- function(tag, keys, p, direction = "up") data.frame(tag = tag, contrast = "groupICU-groupnonICU", direction = direction, key = keys, p_adjusted = p,
    direction_raw = NA, size = 10, rank = seq_along(keys), n_terms = length(keys), stringsAsFactors = FALSE)
pstat_row <- function(unit, lists, not_tested = 0L, status = "ran", empty = 0L) data.frame(unit = unit, status = status, lists_with_terms = as.integer(lists), lists_not_tested = as.integer(not_tested),
    lists_not_tested_empty = as.integer(empty), lists_no_list = 0L, test_mode = FALSE, service = "gprofiler2:e114", stringsAsFactors = FALSE)
assoc_rows <- function(p1, p2) data.frame(factor = c("Factor1", "Factor2"), p_value = c(p1, p2), p_adjusted = c(p1, p2), status = "tested", stringsAsFactors = FALSE)
omics_rows <- function(omes = INT_OMICS) data.frame(Omic = omes, `Data type` = toupper(omes), Values = "normalised, not corrected", Status = "ready", check.names = FALSE, stringsAsFactors = FALSE)
target_rows <- function(tag, set, engine, keys, raw, p, factor = "Factor1") { n <- length(keys)
    data.frame(tag = rep(tag, n), factor = rep(factor, n), set = rep(set, n), engine = rep(engine, n), key = keys, p_adjusted = rep(p, n),
        direction_raw = raw, size = rep(NA_real_, n), rank = seq_len(n), n_terms = rep(100L, n), stringsAsFactors = FALSE) }
steps_for <- function(u) switch(unit_type(u),
    perm = , curve = paste0(unit_ome(u), ":", c("import", "design", "norm", "da", if (unit_ome(u) == "proteomics") "enrichment")),
    fullother = paste0(unit_ome(u), ":", c("import", "design", "norm", "da")),
    intnull = c(paste0(OMES, ":da"), "int:find_inputs", "int:open_project", "int:match_samples", "int:confirm_match", "int:train_model", "int:results"),
    fullprot = , fullbatch = c("proteomics:import", "proteomics:design", "proteomics:da", "proteomics:enrichment", "membership:proteomics"),
    fulltrx = c("transcriptomics:import", "transcriptomics:design", "transcriptomics:da", "membership:transcriptomics"),
    fullint = , intcurve = c(paste0(OMES, ":da"), "int:find_inputs", "int:open_project", "int:match_samples", "int:confirm_match", "int:train_model", "int:results", "int:enrich:Factor1"))

# The output files of a unit. payload: "sig"/"nosig" (permutations: one discovery or none), "pos"/"null" (full-n and draws: targets
# recovered or nothing significant). variant: "ok", "na" (NA values), "hook" (what is left when the post-cell hook errors), "partial"
# (rows missing or NA in part), "template" (every file the unit can write, for the empty and header-only states).
files_for <- function(u, payload, variant = "ok") {
    t <- unit_type(u); o <- unit_ome(u)
    if (variant == "untested" && !(t %in% c("perm", "curve", "fullprot") && identical(o, "proteomics"))) variant <- "partial"   # a list the app did not send (W13)
    if (variant == "enrich_dnr" && !(t %in% c("perm", "curve") && identical(o, "proteomics"))) variant <- "partial"   # the DA ran, the enrichment did not (NEW-1a)
    if (variant == "threeome" && !is_int(u)) variant <- "partial"   # an integration model fitted on three omes (I-D2)
    if (variant == "refused_other" && !t %in% c("fullint", "intcurve")) variant <- "ok"   # a refusal on a factor that is not associated: a valid copy (W3)
    if (variant == "empty_not_tested" && !(t %in% c("perm", "curve", "fullprot") && identical(o, "proteomics"))) variant <- "ok"   # a list with 0 features recorded as not sent: a valid empty result
    na <- variant == "na"; part <- variant == "partial"; nt <- if (variant %in% c("untested", "empty_not_tested")) 1L else 0L; emp <- if (variant == "empty_not_tested") 1L else 0L; f <- list()
    pos_terms <- function() terms_rows(u, c("KEGG:04610", "GO:0006953", "REAC:909733"), if (na) NA_real_ else 0.01)
    if (t == "perm") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = if (payload == "sig") 1L else 0L, na = na, partial = part)
        if (o == "proteomics" && variant == "enrich_dnr") f[["prot-enrichment-status.tsv"]] <- pstat_row(u, NA, NA, "did_not_run") else
        if (o == "proteomics" && variant != "hook") {   # the hook runs the enrichment: a hook error before it leaves no status row
            lw <- if (payload == "sig") 1L else 0L
            f[["prot-enrichment-status.tsv"]] <- pstat_row(u, lw + part, nt, empty = emp)
            if (payload == "sig" || variant == "template") f[["prot-enrichment-terms.tsv"]] <- terms_rows(u, "GO:0000001", if (na) NA_real_ else 0.01)
        }
    } else if (t == "curve") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = 5L, na = na, partial = part)
        if (variant == "enrich_dnr") f[["prot-enrichment-status.tsv"]] <- pstat_row(u, NA, NA, "did_not_run") else if (variant != "hook") {
            f[["prot-enrichment-status.tsv"]] <- pstat_row(u, (if (payload == "pos") 1L else 0L) + part, nt, empty = emp)
            if (payload == "pos" || variant == "template") f[["prot-enrichment-terms.tsv"]] <- pos_terms()
        }
    } else if (t == "intnull") {
        f[[file.path("integration", paste0(u, "-association.tsv"))]] <- if (na) assoc_rows(NA_real_, NA_real_) else assoc_rows(if (payload == "sig") 0.01 else 0.6, 0.7)
        f[[file.path("integration", paste0(u, "-omics.tsv"))]] <- omics_rows(if (variant == "threeome") INT_OMICS[-4L] else INT_OMICS)
        f[["unit-results.tsv"]] <- do.call(rbind, lapply(if (part) OMES[-4L] else OMES, function(x) res_row(u, x)))
    } else if (t == "fullprot") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = 100L, na = na, partial = part)
        # a hook error raised in run_membership comes after the status row "ran" was appended: no terms, no membership (T1 class)
        f[["prot-enrichment-status.tsv"]] <- pstat_row(u, (if (payload == "pos") 2L else 0L) + part, nt, empty = emp)
        if (variant != "hook") {
            if (payload == "pos" || variant == "template") f[["prot-enrichment-terms.tsv"]] <- terms_rows(u, c("KEGG:04610", "GO:0006953", "REAC:909733"), if (na) NA_real_ else 0.01, c("up", "up", "down"))
            m <- PROT_MEM; if (na) m$term_size_in_background <- NA_integer_; f[["membership-proteomics.tsv"]] <- m
        }
    } else if (t == "fulltrx") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = 100L)
        m <- TRX_MEM; if (na) m$term_size_in_background <- NA_integer_; if (part) m$term_size_in_background[[2L]] <- NA_integer_; f[["membership-transcriptomics.tsv"]] <- m
    } else if (t == "fullother") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = 100L, na = na, partial = part)
    } else if (t == "fullbatch") {
        f[["unit-results.tsv"]] <- res_row(u, o, n_bh = 100L)
        m <- PROT_MEM; m$tag <- u; f[["membership-proteomics.tsv"]] <- m   # the batch arm writes the same file name (F03)
    } else {   # fullint, intcurve
        I <- function(x) file.path("integration", paste0(u, "-", x))
        pos <- payload == "pos" || variant == "template"; p <- if (na) NA_real_ else 0.001
        f[[I("association.tsv")]] <- assoc_rows(0.001, 0.6)
        f[[I("orientation.tsv")]] <- data.frame(factor = c("Factor1", "Factor2"), sign_icu_raw = 1, direction_sign = 1, orientation = 1)
        f[[I("omics.tsv")]] <- omics_rows(if (variant == "threeome") INT_OMICS[-4L] else INT_OMICS)
        if (variant == "refused_other") f[[I("Factor2-skipped.txt")]] <- list(lines = "proteomics_LFQ, string: the service refused the data set (httr2_failure)")
        f[[I("Factor1-skipped.txt")]] <- list(lines = "none")
        f[[I("Factor1-proteomics_string-targets.tsv")]] <- target_rows(u, "proteomics string", "string",
            if (pos) c("KEGG:04610", "GO:0006953", "REAC:909733") else character(), if (pos) c("top", "top", "top") else character(), p)
        f[[I("Factor1-transcriptomics_string-targets.tsv")]] <- target_rows(u, "transcriptomics string", "string",
            if (pos) c("REAC:6798695", "KEGG:04660", "REAC:909733") else character(), if (pos) c("top", "bottom", "top") else character(), p)
        f[[I("Factor1-metabolomics_x_kegg-targets.tsv")]] <- target_rows(u, "metabolomics_x kegg", "camera", if (pos) "KEGG:00380" else character(), if (pos) "Up" else character(), p)
        f[[I("Factor1-metabolomics_x_kegg-sizes.tsv")]] <- data.frame(set = "metabolomics_x kegg", key = c("KEGG:00380", "KEGG:00100"), size = if (na) NA_integer_ else c(7L, 3L))
        f[["unit-results.tsv"]] <- do.call(rbind, lapply(if (part) OMES[-4L] else OMES, function(x) res_row(u, x, n_bh = 10L)))
    }
    f
}

# One copy of a unit in one state: status row, planned row, step rows, hook row, output files.
STATES <- c("ok", "absent", "failed", "hook_error", "steps_no_output", "killed", "empty", "header", "na", "partial", "untested", "threeome", "refused_other", "empty_not_tested", "enrich_dnr")
VALID_STATES <- c("ok", "refused_other", "empty_not_tested")   # copies that carry a valid result
gen <- function(u, state, payload) {
    t <- unit_type(u); o <- unit_ome(u); st <- steps_for(u)
    kind <- c(perm = "perm", curve = "draw", intnull = "integration_perm", intcurve = "integration", fullprot = "full", fulltrx = "full", fullother = "full",
        fullbatch = "full", fullint = "integration")[[t]]
    idx <- if (grepl("-[0-9]+$", u)) as.integer(sub("^.*-", "", u)) else 1L
    n <- switch(t, intnull = 20L, curve = 3L, intcurve = 6L, 0L)
    arm <- if (t == "fullbatch") "batch" else "primary"
    srow <- function(s) data.frame(unit = u, kind = kind, n = n, index = idx, arm = arm, status = s, stringsAsFactors = FALSE)
    g <- list(plan = data.frame(unit = u, kind = kind, n = n, index = idx, arm = arm, enrich = if (identical(o, "proteomics")) "true" else "false",
        omes = if (is.na(o)) paste(OMES, collapse = ",") else o, stringsAsFactors = FALSE), files = list())
    if (state == "absent") return(list(files = list()))
    if (state == "killed") { g$steps <- step_rows(u, st[1:2]); return(g) }
    if (state == "failed") {
        k <- if (is_int(u)) match("int:train_model", st) else grep(":da$", st)[[1L]]
        g$steps <- step_rows(u, st[seq_len(k)], c(rep("ok", k - 1L), "error:simpleError"))
        g$status <- srow(switch(t, intnull = "ome_not_completed:proteomics", fullint = , intcurve = "driver_error:simpleError:out of memory", "did_not_complete"))
        g$files[["unit-results.tsv"]] <- switch(t, fullint = , intcurve = do.call(rbind, lapply(OMES, function(x) res_row(u, x, n_bh = 10L))),
            intnull = res_row(u, "proteomics", "did_not_complete"), res_row(u, o, "did_not_complete"))
        return(g)
    }
    g$status <- srow("completed"); g$steps <- step_rows(u, st)
    if (state == "ok") g$files <- files_for(u, payload)
    else if (state %in% c("na", "partial", "untested", "threeome", "refused_other", "empty_not_tested", "enrich_dnr")) g$files <- files_for(u, payload, state)
    else if (state == "hook_error") {
        g$files <- files_for(u, payload, "hook")
        g$hook <- data.frame(unit = u, ome = if (is.na(o)) "lipidomics" else o, hook = "error", class = "simpleError", stringsAsFactors = FALSE)
        if (t == "fullprot") g$steps$status[g$steps$step == "membership:proteomics"] <- "error:k347_stop"
        if (t %in% c("perm", "curve") && o == "proteomics") g$steps <- g$steps[g$steps$step != "proteomics:enrichment", , drop = FALSE]
    } else if (state == "steps_no_output") g$files <- list()
    else if (state %in% c("empty", "header")) {
        tf <- files_for(u, if (t %in% c("perm", "intnull")) "sig" else "pos", "template")
        g$files <- lapply(tf, function(x) if (state == "empty") "EMPTY" else if (is.data.frame(x)) x[0, , drop = FALSE] else x)
    } else stop("unknown state ", state)
    g
}

# a membership table is overwritten by the unit that writes it last (the batch arm first, the primary arm last); every other file accumulates
write_folder <- function(d, gens) {
    dir.create(file.path(d, "integration"), recursive = TRUE, showWarnings = FALSE)
    where <- c(status = "units-status.tsv", plan = "units.tsv", steps = "measure/steps.tsv", hook = "hook-errors.tsv")
    for (k in names(where)) {
        x <- Filter(Negate(is.null), lapply(gens, function(g) g[[k]]))
        if (length(x)) k347_write_tsv(do.call(rbind, x), file.path(d, where[[k]]))
    }
    files <- list()
    for (g in gens) for (p in names(g$files)) files[[p]] <- if (grepl("^membership-", p)) list(g$files[[p]]) else c(files[[p]], list(g$files[[p]]))
    for (p in names(files)) {
        path <- file.path(d, p); dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); xs <- files[[p]]
        if (any(vapply(xs, identical, logical(1), "EMPTY"))) file.create(path)
        else if (is.data.frame(xs[[1L]])) k347_write_tsv(do.call(rbind, xs), path)
        else writeLines(unlist(lapply(xs, function(x) x$lines)), path)
    }
}
