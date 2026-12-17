# KIT-450: the entry point of the post hoc, descriptive checks B and C of the KIT-447 results audit. Diagnostic code only.
# Rscript main.R <selftest|b|c|m> --harness <kit-347 folder> --out <upload folder> --private <runner-only folder> [mode arguments]
#   selftest: [--fixture true|false] [--engines true|false] [--patched <patched run-job.R>]
#   m:        (arm M, median centring in the harness) --work <benchmark work folder> --da <folder of the counted tables, design-record.tsv, uniprot-cache.tsv> --units-private <folder of the none units' tables and matrices>
#   b:        --work <benchmark work folder> --da <folder of the counted da-full-<ome>.tsv>
#   c:        --work <benchmark work folder> --da <folder of the counted tables, design-record.tsv, uniprot-cache.tsv> --units-private <folder of the units' da and settings>
# The KIT-447 helpers (lib447.R, omic.R for its constants, selftest.R for its fixture) are sourced from the sibling folder kit-447.
# Tables are written to the private folder, checked there by the guard, and only then copied to the upload folder.

argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) < 1L || length(argv) %% 2L != 1L) stop("usage: main.R <selftest|b|c|m> --key value ...")
mode <- argv[[1L]]
a <- as.list(stats::setNames(argv[seq(3L, length(argv), 2L)], sub("^--", "", argv[seq(2L, length(argv), 2L)])))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])))
for (need in c("harness", "out", "private")) if (is.null(a[[need]])) stop("missing --", need)

source(file.path(a$harness, "lib.R"))
k447 <- file.path(here, "..", "kit-447")
for (f in c("lib447.R", "omic.R")) source(file.path(k447, f))
if (mode == "selftest" && identical(tolower(a$fixture %||% "false"), "true")) source(file.path(k447, "selftest.R"))
for (f in c("lib450.R", "runs.R", "median450.R", "selftest450.R")) source(file.path(here, f))

staged <- file.path(a$private, "staged")
unlink(staged, recursive = TRUE); dir.create(staged, recursive = TRUE, showWarnings = FALSE); dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
k447_env$log <- file.path(a$private, "stage-log.txt")
k447_log("KIT-450 ", mode, " (post hoc, descriptive): start")
schema <- k447_read_schema(file.path(here, "schema450.tsv"))

k447_stage("versions", function() {
    v <- function(p) as.character(utils::packageVersion(p))
    k447_check("R 4.6.1", identical(as.character(getRversion()), "4.6.1") || identical(mode, "selftest"), as.character(getRversion()))
    for (p in c("limma", "edgeR", "data.table", "DBI", "RSQLite", "digest")) k447_note(paste("version of", p), tryCatch(v(p), error = function(e) "not installed"))
    k447_note("runner CPU", tryCatch(trimws(sub("^.*: ", "", grep("model name", readLines("/proc/cpuinfo", n = 20L), value = TRUE)[[1L]])), error = function(e) "unknown"))
})

tables <- list()
k447_stage(paste0("mode:", mode), function() {
    tables <<- switch(mode,
        selftest = k450_selftest(list(tmp = file.path(a$private, "selftest"), schema = schema, fixture = identical(tolower(a$fixture %||% "false"), "true"), engines = identical(tolower(a$engines %||% "false"), "true"), patched = a$patched, here = here)),
        b = k450_run_b(list(work = a$work, da_dir = a$da, ref_dir = here)),
        c = k450_run_c(list(work = a$work, da_dir = a$da, ref_dir = here, private = a[["units-private"]])),
        m = k450_run_m(list(work = a$work, da_dir = a$da, ref_dir = here, private = a[["units-private"]])),
        stop("unknown mode"))
})

for (n in names(tables)) local({ name <- n; k447_stage(paste0("write:", name), function() k447_write(tables[[name]], name, staged, schema)) })
if (length(k447_env$failed)) k447_note("stages that failed", paste(k447_env$failed, collapse = ";"), "FAIL")
inst <- do.call(rbind, k447_env$instrument)
if (is.null(inst)) inst <- data.frame(check = character(), value = character(), status = character(), detail = character(), stringsAsFactors = FALSE)
k447_stage("write:instrument", function() {
    keep <- !(k447_refused(inst$check) | k447_refused(inst$value) | k447_refused(inst$detail))
    if (any(!keep)) k447_log("instrument rows withheld by the identifier scan: ", sum(!keep))
    k447_write(inst[keep, , drop = FALSE], paste0("instrument_", mode), staged, schema)
})
writeLines(utils::capture.output(print(utils::sessionInfo())), file.path(staged, "sessionInfo.txt"))
if (any(vapply(K447_PATTERNS, function(p) any(grepl(p, readLines(file.path(staged, "sessionInfo.txt"), warn = FALSE))), logical(1)))) {
    unlink(file.path(staged, "sessionInfo.txt")); k447_log("text file withheld by the identifier scan: sessionInfo.txt")
}
problems <- k447_guard(staged, schema)
failed_checks <- sum(inst$status == "FAIL")
k447_log("tables staged: ", length(list.files(staged, "\\.tsv$")), "; checks failed: ", failed_checks, "; stages failed: ", length(k447_env$failed))
if (length(problems)) {
    for (p in problems) k447_log("GUARD refused: ", p)
    k447_log("KIT-450 ", mode, ": nothing is uploaded")
    quit(save = "no", status = 3L)
}
ok <- file.copy(list.files(staged, full.names = TRUE), a$out, overwrite = TRUE)
k447_log("GUARD ok: ", sum(ok), " files copied to the upload folder")
k447_log("KIT-450 ", mode, ": end")
log_lines <- readLines(k447_env$log, warn = FALSE)
for (p in K447_PATTERNS) log_lines <- log_lines[!grepl(p, log_lines)]
writeLines(log_lines, file.path(a$out, "stage-log.txt"))
quit(save = "no", status = if (length(k447_env$failed) || (mode == "selftest" && failed_checks > 0L)) 2L else 0L)
