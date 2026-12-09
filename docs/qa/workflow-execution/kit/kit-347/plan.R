# KIT-347 plan: the job matrix and the units tables of a mode (lifecycle | counted) and stage (freeze | matrix).
# Rscript plan.R --mode lifecycle|counted --stage freeze|matrix --out <dir> [--chunk 50] [--int-chunk 8]
# Writes <out>/jobs.json (the workflow matrix: name, units file, timeout minutes) and <out>/units/<job>.tsv.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
chunk <- as.integer(a$chunk %||% 50L); int_chunk <- as.integer(a[["int-chunk"]] %||% 8L)
OMES <- c("proteomics", "transcriptomics", "lipidomics", "metabolomics")
unit_row <- function(unit, kind, n, index, arm = "primary", enrich = "true", omes) data.frame(unit = unit, kind = kind, n = n, index = index, arm = arm, enrich = enrich, omes = omes, stringsAsFactors = FALSE)
jobs <- list()
add <- function(name, units, timeout = 230L) {
    dir.create(file.path(a$out, "units"), recursive = TRUE, showWarnings = FALSE)
    k347_write_tsv(units, file.path(a$out, "units", paste0(name, ".tsv")))
    jobs[[length(jobs) + 1L]] <<- list(name = name, units = paste0("units/", name, ".tsv"), timeout = timeout, units_n = nrow(units))
}
chunks <- function(idx, size) split(idx, ceiling(seq_along(idx) / size))

if (a$mode == "lifecycle") {
    # n = 12 (6 per group), every ome, one integration; the controls (1 GiB, child process, failing step) run in every job.
    for (o in OMES) add(paste0("lc-", o), unit_row(paste0("lc-", o, "-draw6"), "draw", 6L, 1L, omes = o))
    add("lc-integration", unit_row("lc-int-draw6", "integration", 6L, 1L, omes = paste(OMES, collapse = ",")), 120L)
} else if (a$stage == "freeze") {
    rows <- list()
    for (o in OMES) {
        rows[[length(rows) + 1L]] <- unit_row(paste0("full-", o), "full", 0L, 1L, omes = o)
        if (o != "transcriptomics") rows[[length(rows) + 1L]] <- unit_row(paste0("fullbatch-", o), "full", 0L, 1L, "batch", "false", o)
        for (n in c(6L, 12L, 24L)) rows[[length(rows) + 1L]] <- unit_row(sprintf("size%d-%s", 2L * n, o), "draw", n, 1L, enrich = "false", omes = o)
        rows[[length(rows) + 1L]] <- unit_row(paste0("size48rep-", o), "draw", 24L, 1L, enrich = "false", omes = o)  # repeat of one size: the noise
    }
    add("freeze-omes", do.call(rbind, rows), 240L)
    add("freeze-integration", unit_row("full-int", "integration", 0L, 1L, omes = paste(OMES, collapse = ",")), 240L)
} else {
    for (o in OMES) {
        for (n in c(3L, 6L, 10L, 20L)) for (k in seq_along(ch <- chunks(1:100, chunk)))
            add(sprintf("curve-%s-n%d-c%d", o, n, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("curve-%s-n%d-%03d", o, n, i), "draw", n, i, enrich = if (o == "proteomics") "true" else "false", omes = o))))
        for (k in seq_along(ch <- chunks(1:100, chunk)))
            add(sprintf("null-%s-c%d", o, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("null-%s-%03d", o, i), "perm", 0L, i, enrich = if (o == "proteomics") "true" else "false", omes = o))))
    }
    for (n in c(6L, 10L, 20L)) for (k in seq_along(ch <- chunks(1:20, int_chunk)))
        add(sprintf("intcurve-n%d-c%d", n, k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("intcurve-n%d-%02d", n, i), "integration", n, i, omes = paste(OMES, collapse = ",")))), 240L)
    # the MOFA2 null: 20 permutations at n = 20 per group, retrained each time
    for (k in seq_along(ch <- chunks(1:20, int_chunk)))
        add(sprintf("intnull-c%d", k), do.call(rbind, lapply(ch[[k]], function(i) unit_row(sprintf("intnull-%02d", i), "integration_perm", 20L, i, omes = paste(OMES, collapse = ",")))), 240L)
}
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(jobs, file.path(a$out, "jobs.json"), auto_unbox = TRUE)
cat(length(jobs), "jobs,", sum(vapply(jobs, function(j) j$units_n, 1L)), "units\n")
