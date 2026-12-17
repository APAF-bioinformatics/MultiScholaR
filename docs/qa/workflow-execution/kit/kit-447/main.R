# KIT-447: the entry point of the post hoc, descriptive diagnosis. Diagnostic code only.
# Rscript main.R <selftest|omic|factor> --harness <kit-347 folder> --out <upload folder> --private <runner-only folder> [mode arguments]
#   selftest: --toolkit <the authors' 0_pathway_toolkit.R> --online <true|false>
#   omic:     --work <benchmark work folder> --da <folder of the counted da-full-<ome>.tsv> --mmc2 <xlsx> --mmc3 <xlsx> --toolkit <R file> --assoc <folder>
#   factor:   --rds <kit447-factor.rds> --identity-new <tsv> --identity-stored <tsv>
# Tables are written to the private folder, checked there by the guard, and only then copied to the upload folder. The stage log
# (stage names, seconds, check labels and status) is the only text meant for the job log.

argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) < 1L || length(argv) %% 2L != 1L) stop("usage: main.R <selftest|omic|factor> --key value ...")
mode <- argv[[1L]]
a <- as.list(stats::setNames(argv[seq(3L, length(argv), 2L)], sub("^--", "", argv[seq(2L, length(argv), 2L)])))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])))
for (need in c("harness", "out", "private")) if (is.null(a[[need]])) stop("missing --", need)

source(file.path(a$harness, "lib.R"))
for (f in c("lib447.R", "omic.R", "factor.R", "selftest.R")) source(file.path(here, f))

staged <- file.path(a$private, "staged")
unlink(staged, recursive = TRUE); dir.create(staged, recursive = TRUE, showWarnings = FALSE); dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
k447_env$log <- file.path(a$private, "stage-log.txt")
k447_log("KIT-447 ", mode, " (post hoc, descriptive): start")
schema <- k447_read_schema(file.path(here, "schema.tsv"))

k447_symbols <- function(acc) {
    acc <- unique(acc[!is.na(acc) & nzchar(acc)])
    r <- gprofiler2::gconvert(query = acc, organism = "hsapiens", target = "ENSG", mthreshold = 1, filter_na = FALSE)
    sym <- as.character(r$name[match(acc, as.character(r$input))])
    sym[is.na(sym) | sym %in% c("None", "nan", "N/A", "")] <- NA_character_
    stats::setNames(sym, acc)
}
k447_kegg <- function() {
    l <- readLines("https://rest.kegg.jp/link/cpd/map00380", warn = FALSE)
    info <- readLines("https://rest.kegg.jp/info/pathway", warn = FALSE)
    rel <- grep("Release|Last update|entries", info, value = TRUE)   # KEGG's info page: a release line or a date of the last update
    list(compounds = unique(sub("^cpd:", "", sub("^.*\t", "", l[nzchar(l)]))), release = if (length(rel)) trimws(gsub("\\s+", " ", paste(rel, collapse = "; "))) else "unknown")
}
k447_package_ns <- function() { suppressPackageStartupMessages(loadNamespace("MultiScholaR")); asNamespace("MultiScholaR") }

k447_stage("versions", function() {
    v <- function(p) as.character(utils::packageVersion(p))
    k447_check("R 4.6.1", identical(as.character(getRversion()), "4.6.1"), as.character(getRversion()))
    k447_check("fgsea 1.38.0", identical(v("fgsea"), "1.38.0"), v("fgsea"))
    k447_check("limma 3.68.4", identical(v("limma"), "3.68.4"), v("limma"))
    for (p in c("fastmatch", "BiocParallel", "edgeR", "gprofiler2", "data.table", "DBI", "RSQLite", "readxl", "digest")) k447_note(paste("version of", p), v(p))
})

tables <- list()
k447_stage(paste0("mode:", mode), function() {
    tables <<- switch(mode,
        selftest = k447_selftest(list(tmp = file.path(a$private, "selftest"), harness = a$harness, toolkit = a$toolkit, schema = schema,
            online = identical(tolower(a$online %||% "false"), "true"), members_fn = k447_gost_members, symbols_fn = k447_symbols, kegg_fn = k447_kegg,
            ns_fn = k447_package_ns)),
        omic = k447_run_omic(list(work = a$work, da_dir = a$da, mmc2 = a$mmc2, mmc3 = a$mmc3, toolkit = a$toolkit, assoc_dir = a$assoc, harness = a$harness,
            members_fn = k447_gost_members, symbols_fn = k447_symbols, kegg_fn = k447_kegg)),
        factor = k447_run_factor(list(rds = a$rds, harness = a$harness, identity_new = a[["identity-new"]], identity_stored = a[["identity-stored"]],
            members_fn = k447_gost_members, ns = k447_package_ns(), only = a$only)),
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
for (f in "sessionInfo.txt") if (any(vapply(K447_PATTERNS, function(p) any(grepl(p, readLines(file.path(staged, f), warn = FALSE))), logical(1)))) {
    unlink(file.path(staged, f)); k447_log("text file withheld by the identifier scan: ", f)
}
problems <- k447_guard(staged, schema)
failed_checks <- sum(inst$status == "FAIL")
k447_log("tables staged: ", length(list.files(staged, "\\.tsv$")), "; checks failed: ", failed_checks, "; stages failed: ", length(k447_env$failed))
if (length(problems)) {
    for (p in problems) k447_log("GUARD refused: ", p)
    k447_log("KIT-447 ", mode, ": nothing is uploaded")
    quit(save = "no", status = 3L)
}
ok <- file.copy(list.files(staged, full.names = TRUE), a$out, overwrite = TRUE)
k447_log("GUARD ok: ", sum(ok), " files copied to the upload folder")
k447_log("KIT-447 ", mode, ": end")
log_lines <- readLines(k447_env$log, warn = FALSE)
for (p in K447_PATTERNS) log_lines <- log_lines[!grepl(p, log_lines)]
writeLines(log_lines, file.path(a$out, "stage-log.txt"))
quit(save = "no", status = if (length(k447_env$failed) || (mode == "selftest" && failed_checks > 0L)) 2L else 0L)
