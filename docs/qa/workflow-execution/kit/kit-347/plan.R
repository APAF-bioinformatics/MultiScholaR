# KIT-347 plan: the job matrix and the units tables of a mode (lifecycle | counted) and stage (freeze | matrix).
# Rscript plan.R --mode lifecycle|counted --stage freeze|matrix --out <dir> [--chunk 50] [--int-chunk 1] [--units "id,id"]
# Writes <out>/jobs.json (the workflow matrix: name, units file, timeout minutes) and <out>/units/<job>.tsv.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
chunk <- as.integer(a$chunk %||% 50L); int_chunk <- as.integer(a[["int-chunk"]] %||% 1L)   # integration curve draws per job: one, so that a draw with every STRING call at its 90-poll ceiling still fits 230 minutes (VAL-878, ticket section 8)
OMES <- c("proteomics", "transcriptomics", "lipidomics", "metabolomics")
unit_row <- function(unit, kind, n, index, arm = "primary", enrich = "true", omes) data.frame(unit = unit, kind = kind, n = n, index = index, arm = arm, enrich = enrich, omes = omes, stringsAsFactors = FALSE)
jobs <- list()
# `--units "id1,id2"` keeps only those units (a split re-dispatch of the unfinished units of a job: VAL-54); jobs left with no
# unit are dropped. `fresh` runs each unit in its own R process (measurement of sizes; F22). The driver gets 230 minutes at
# most: the job limit of 300 minutes leaves the rest for the library, step 0 and the upload.
keep_units <- if (nzchar(a$units %||% "")) trimws(strsplit(a$units, "[,[:space:]]+")[[1L]]) else NULL
add <- function(name, units, timeout = 230L, fresh = FALSE) {
    if (!is.null(keep_units)) units <- units[units$unit %in% keep_units, , drop = FALSE]
    if (!nrow(units)) return(invisible(NULL))
    dir.create(file.path(a$out, "units"), recursive = TRUE, showWarnings = FALSE)
    k347_write_tsv(units, file.path(a$out, "units", paste0(name, ".tsv")))
    jobs[[length(jobs) + 1L]] <<- list(name = name, units = paste0("units/", name, ".tsv"), timeout = timeout, units_n = nrow(units), fresh = fresh,
        integration = any(grepl("^integration", units$kind)))
}
chunks <- function(idx, size) split(idx, ceiling(seq_along(idx) / size))

if (a$mode == "lifecycle") {
    # Every job runs the controls (1 GiB, child process, failing step, a spaced online call). Per ome, in fresh processes: n = 12
    # with enrichment (proteomics), a full-n batch-arm unit (the three MS omes), a full-n unit (enrichment and membership) and a
    # full-n permuted unit (times the null jobs). One integration at n = 20 per group, one MOFA2 null unit at the same size.
    for (o in OMES) {
        rows <- list(unit_row(paste0("lc-", o, "-draw6"), "draw", 6L, 1L, omes = o))
        if (o != "transcriptomics") rows[[length(rows) + 1L]] <- unit_row(paste0("lc-fullbatch-", o), "full", 0L, 1L, "batch", "false", o)   # full n, as the counted batch arm (a small draw can alias a batch with a group)
        rows[[length(rows) + 1L]] <- unit_row(paste0("lc-full-", o), "full", 0L, 1L, enrich = "false", omes = o)   # tester build 3: no enrichment (no STRING key; the DA counts are the aim)
        rows[[length(rows) + 1L]] <- unit_row(paste0("lc-null-", o), "perm", 0L, 1L, enrich = if (o == "proteomics") "true" else "false", omes = o)
        # KIT-428 (K428-R1-11): the three-permutation instrument check of the three RNA arms on KIT-347's own `perm` seeds 1, 2 and 37
        if (o == "transcriptomics") for (arm in c("primary", "trx_limma_voom", "trx_edger_QL")) for (i in c(1L, 2L, 37L))
            rows[[length(rows) + 1L]] <- unit_row(sprintf("lc-nullarm-%s-%03d", c(primary = "rank", trx_limma_voom = "voom", trx_edger_QL = "edger")[[arm]], i), "perm", 0L, i, arm, "false", o)
        add(paste0("lc-", o), do.call(rbind, rows), 230L, fresh = TRUE)
    }
    add("lc-integration", rbind(unit_row("lc-int-draw20", "integration", 20L, 1L, enrich = "false", omes = paste(OMES, collapse = ",")),
        unit_row("lc-intnull-20", "integration_perm", 20L, 1L, enrich = "false", omes = paste(OMES, collapse = ","))), 230L)
    # KIT-428: one full-n integration unit (the identity reference and the typical look-up time of the 12,934 RNA identifiers), one H7
    # permutation (both views) in its own job that retrains the full-n model, and the two calibration jobs (H10)
    add("lc-int-full", unit_row("lc-full-int", "integration", 0L, 1L, enrich = "false", omes = paste(OMES, collapse = ",")), 230L)
    add("lc-enrichnull", unit_row("lc-enrichnull-001", "integration_enrich_null", 0L, 1L, enrich = "false", omes = paste(OMES, collapse = ",")), 230L)
    for (v in c("rna", "protein")) add(paste0("lc-calibration-", v), unit_row(paste0("lc-calib-", v), "integration_calibration", 0L, 1L, v, "false", paste(OMES, collapse = ",")), 230L)
} else if (a$stage == "freeze") {
    rows <- list()
    for (o in OMES) {
        # the batch arm first, as in the lifecycle: the primary arm runs last and its membership table is the one kept (F03)
        if (o != "transcriptomics") rows[[length(rows) + 1L]] <- unit_row(paste0("fullbatch-", o), "full", 0L, 1L, "batch", "false", o)
        rows[[length(rows) + 1L]] <- unit_row(paste0("full-", o), "full", 0L, 1L, omes = o)
        for (n in c(6L, 12L, 24L)) rows[[length(rows) + 1L]] <- unit_row(sprintf("size%d-%s", 2L * n, o), "draw", n, 1L, enrich = "false", omes = o)
        rows[[length(rows) + 1L]] <- unit_row(paste0("size48rep-", o), "draw", 24L, 1L, enrich = "false", omes = o)  # repeat of one size: the noise
    }
    add("freeze-omes", do.call(rbind, rows), 230L, fresh = TRUE)
    add("freeze-integration", unit_row("full-int", "integration", 0L, 1L, enrich = "false", omes = paste(OMES, collapse = ",")), 230L)
    # KIT-428 H10: the STRING calibration, two jobs split by view (each rebuilds the integration inputs and the full-n model)
    for (v in c("rna", "protein")) add(paste0("freeze-calibration-", v), unit_row(paste0("calib-", v), "integration_calibration", 0L, 1L, v, "false", paste(OMES, collapse = ",")), 230L)
} else {
    for (o in OMES) {
        for (n in c(3L, 6L, 10L, 20L)) for (k in seq_along(ch <- chunks(1:100, chunk)))
            add(sprintf("curve-%s-n%d-c%d", o, n, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("curve-%s-n%d-%03d", o, n, i), "draw", n, i, enrich = if (o == "proteomics") "true" else "false", omes = o))))
        # a full-n permutation of proteomics (with enrichment) is the slowest unit: 20 per job; the other omes use `chunk`
        # KIT-428 H12: the transcriptomics null runs on the release build with fresh seeds (kind perm_rel), in the three arms below
        if (o != "transcriptomics") for (k in seq_along(ch <- chunks(1:100, if (o == "proteomics") min(chunk, 20L) else chunk)))
            add(sprintf("null-%s-c%d", o, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("null-%s-%03d", o, i), "perm", 0L, i, enrich = if (o == "proteomics") "true" else "false", omes = o))))
    }
    # H12: 100 fresh permutations, each in the app's selected test (the rank test at 50 against 50), limma-voom and edgeR (descriptive)
    for (an in c("app", "limma", "edger")) for (k in seq_along(ch <- chunks(1:100, chunk)))
        add(sprintf("nullrel-%s-c%d", an, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("nullrel-%s-%03d", an, i), "perm_rel", 0L, i,
            c(app = "primary", limma = "trx_limma_voom", edger = "trx_edger_QL")[[an]], "false", "transcriptomics"))))
    # H13: one extra full-n RNA unit with edgeR, comparable with the original full-n row (the curve and the full-n unit run the app's own test)
    add("full-edger", unit_row("full-transcriptomics-edgeR", "full", 0L, 1L, "trx_edger_QL", "false", "transcriptomics"))
    # H7: the permuted-factor enrichment null, 99 permutations (both views each), `K347$enrich_chunk` per job; every job retrains the full-n model
    for (k in seq_along(ch <- chunks(seq_len(K347$enrich_perms), K347$enrich_chunk)))
        add(sprintf("enrichnull-c%d", k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("enrichnull-%03d", i), "integration_enrich_null", 0L, i, enrich = "false", omes = paste(OMES, collapse = ",")))), 230L)
    for (n in c(6L, 10L, 20L)) for (k in seq_along(ch <- chunks(1:20, int_chunk)))
        add(sprintf("intcurve-n%d-c%d", n, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("intcurve-n%d-%02d", n, i), "integration", n, i, enrich = "false", omes = paste(OMES, collapse = ",")))), 230L)
    # the MOFA2 null: 20 permutations at n = 20 per group, retrained each time
    for (k in seq_along(ch <- chunks(1:20, 8L)))   # no enrichment in the null: the chain is the model only
        add(sprintf("intnull-c%d", k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("intnull-%02d", i), "integration_perm", 20L, i, enrich = "false", omes = paste(OMES, collapse = ",")))), 230L)
    # KIT-428 H11: the same null at 6 and 10 per group (their patient sets are those of the curve draws; own permutation seeds)
    for (n in c(6L, 10L)) for (k in seq_along(ch <- chunks(1:20, 8L)))
        add(sprintf("intnull%d-c%d", n, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("intnull-n%d-%02d", n, i), "integration_perm", n, i, enrich = "false", omes = paste(OMES, collapse = ",")))), 230L)
}
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(jobs, file.path(a$out, "jobs.json"), auto_unbox = TRUE)
cat(length(jobs), "jobs,", sum(vapply(jobs, function(j) j$units_n, 1L)), "units\n")
