# KIT-437 Series C plan: the job matrix and the units tables (replaces KIT-347's plan, which this copy does not use).
# Rscript plan.R --mode lifecycle|counted --out <dir> [--units "id,id"]
# Writes <out>/jobs.json (the workflow matrix: name, units file, timeout minutes) and <out>/units/<job>.tsv.
# Units: one ome, one size, enrichment off, in its own R process (fresh). Sizes: 12, 24, 48, 100 are draws of 6, 12, 24, 50 per ICU group
# (KIT-347's own draw seeds, index 1: the same patients in every repeat); "all" is every kept Sample run with a known COVID status.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
OMES <- c("proteomics", "transcriptomics", "lipidomics", "metabolomics")
SIZES <- c(`12` = 6L, `24` = 12L, `48` = 24L, `100` = 50L, all = 0L)   # label -> patients per ICU group (0: the all set)
LIMIT_S <- 900L                                                       # the per-run limit of a counted run (at least 3.75 times the upper predicted wall)
unit_row <- function(id, ome, size, limit_s = LIMIT_S) data.frame(unit = id, kind = if (size == "all") "all" else "draw", n = SIZES[[size]], index = 1L,
    arm = "primary", enrich = "false", omes = ome, limit_s = limit_s, stringsAsFactors = FALSE)
keep_units <- if (nzchar(a$units %||% "")) trimws(strsplit(a$units, "[,[:space:]]+")[[1L]]) else NULL
jobs <- list()
add <- function(name, units, timeout = 230L) {
    if (!is.null(keep_units)) units <- units[units$unit %in% keep_units, , drop = FALSE]
    if (!nrow(units)) return(invisible(NULL))
    dir.create(file.path(a$out, "units"), recursive = TRUE, showWarnings = FALSE)
    k347_write_tsv(units, file.path(a$out, "units", paste0(name, ".tsv")))
    jobs[[length(jobs) + 1L]] <<- list(name = name, units = paste0("units/", name, ".tsv"), timeout = timeout, units_n = nrow(units), fresh = TRUE, integration = FALSE)
}
if (a$mode == "lifecycle") {
    # L6: (i) proteomics 12 and "all"; (ii) "all" for the four omes; (iii) n = 100 for the four omes; (v) proteomics "all" with a 60 s limit
    rows <- list(unit_row("l6-proteomics-12", "proteomics", "12"))
    for (o in OMES) rows[[length(rows) + 1L]] <- unit_row(paste0("l6-", o, "-all"), o, "all")
    for (o in OMES) rows[[length(rows) + 1L]] <- unit_row(paste0("l6-", o, "-100"), o, "100")
    rows[[length(rows) + 1L]] <- unit_row("l6-proteomics-all-60s", "proteomics", "all", limit_s = 60L)
    add("l6", do.call(rbind, rows))
} else {
    # five repeats, one job each: the repeats spread over hosts (different processors can show); 20 units per job
    for (r in 1:5) {
        rows <- list()
        for (o in OMES) for (sz in names(SIZES)) rows[[length(rows) + 1L]] <- unit_row(sprintf("c-%s-%s-r%d", o, sz, r), o, sz)
        add(sprintf("c-r%d", r), do.call(rbind, rows))
    }
}
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(jobs, file.path(a$out, "jobs.json"), auto_unbox = TRUE)
cat(length(jobs), "jobs,", sum(vapply(jobs, function(j) j$units_n, 1L)), "units\n")
