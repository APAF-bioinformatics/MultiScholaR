# KIT-445, VAL-1103: the re-run of KIT-406's limma-voom arm (part A3, the 200 permutations) under eBayes(trend = TRUE, robust = TRUE).
# Declared in tickets/kit/KIT-445.md ("VAL-1103 re-run declaration") before dispatch; KIT-406's frozen protocol unchanged: the public GEO
# data, the 200 within-sex permutations of part A with KIT-406's seeds (kind 1, 407000001 to 407000200), the package's trxExpressionFilter, KIT-362's
# arm A4a (voom, lmFit, contrasts.fit, eBayes) with ONE change (trend = TRUE, robust = TRUE in eBayes), the count of permutations with any gene at
# BH < 0.05 (KIT-347's da_summary, as the KIT-406 reader reads A3), limit qbinom(0.99, 200, 0.05) = 18, exact binomial interval.
#
# The harness is KIT-406's own, read from the run-kit406 commit that ran the counted run (6a3585b7f...) with git, blobs checked, then patched by exact
# text replacement (each pattern must match once): (1) kit362.R: the arms `A4a_tr` (A4a with trend and robust) and `pkg_voom` (the package's shipped
# limma-voom, trxDaFit(da_test = "limma_voom") + trxDaApply, used for an equivalence check); (2) kit406.R: the tests table, `tests_for` limited by
# ONLY_TESTS, and a mode `voomrerun` (voom-mode.R). Nothing is added to the package.
# Usage (package root, on a run-tests runner): Rscript docs/qa/workflow-execution/kit/kit-445/voom-rerun.R <out dir>

args <- commandArgs(trailingOnly = TRUE)
out <- normalizePath(if (length(args)) args[[1L]] else "kit445-voom", mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
HARNESS_COMMIT <- "6a3585b7fd167716bbfc86fbc589177e89293f6e"   # run-kit406: the counted-run dispatch commit
KDIR <- "docs/qa/workflow-execution/kit/kit-406"
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
root <- normalizePath(file.path(here, "..", "..", "..", "..", ".."))   # five levels: kit-445, kit, workflow-execution, qa, docs
stopifnot(file.exists(file.path(root, "DESCRIPTION")))
setwd(root)
say <- function(...) cat(sprintf("[KIT-445 voom %s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
stop445 <- function(...) stop("KIT-445 voom re-run STOP: ", paste0(...), call. = FALSE)

# 1. the harness, from git, blobs checked ----------------------------------------------------------------------------------------
files <- c("kit406.R" = "f86a10498fdfef1707bc0ba0933a871cb5855516", "rules.R" = "de625add5d4514cd501cf0dbc76b2c6fd3ce7950",
    "k347/lib.R" = "f149356cee4ab5de1859199c84235e07eb7dd620", "k347/step0.R" = "75cd82b3bad955cb210dcac38ed6fa533d930fc7",
    "k347/inputs.tsv" = "04331c146a6916bb25f7851af1e38ba7761909fb", "k347/run-job.R" = "18e1db8b2a1abec6349d3c386769d70d4d0c187d",
    "k362src/common.R" = "219e4c686e4a8bc9802b7f06d9d6d331b48d6b97", "k362src/kit362.R" = "950c2a0d45252640f28ff5deaa859d65b1e47f2d")
inputs <- c("stage1-gene-static.tsv", "stored-summary.tsv", "stored-others.tsv", "curve-counts.tsv")   # sha256-checked by kit406.R itself (FROZEN)
K <- file.path(out, "harness")
get_blob <- function(rel, dest) {
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    status <- system2("git", c("show", sprintf("%s:%s/%s", HARNESS_COMMIT, KDIR, rel)), stdout = dest)
    if (!identical(status, 0L) || !file.exists(dest)) stop445("git show failed for ", rel, " at ", HARNESS_COMMIT, " (is run-kit406 fetched?)")
}
blob <- character()
for (rel in names(files)) {
    get_blob(rel, file.path(K, rel))
    blob[[rel]] <- system2("git", c("hash-object", shQuote(file.path(K, rel))), stdout = TRUE)
}
for (rel in inputs) get_blob(file.path("inputs", rel), file.path(K, "inputs", rel))
table_blobs <- data.frame(file = names(files), blob_here = unname(blob), blob_expected = unname(files), equal = unname(blob) == unname(files))
utils::write.table(table_blobs, file.path(out, "harness-blobs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!all(table_blobs$equal)) stop445("a harness file is not the frozen blob: ", paste(table_blobs$file[!table_blobs$equal], collapse = ", "))
# the RNA path of the package: the two unchanged files must equal KIT-406's; the declarations file differs (KIT-407, this ticket) and is recorded
rna <- c("R/func_trx_da.R" = "b134c403edef21d816150b2adea15972d675aabe", "R/func_trx_filter.R" = "6b37e9666c0db0b0e8a5fc8ec9c27ad11f4bf06f",
    "R/utils_workflow_trx_declarations.R" = "f07fbf9b6cd2658c4d562f16bac809a5ee03bcc7")
rna_here <- vapply(names(rna), function(f) system2("git", c("hash-object", f), stdout = TRUE), "")
utils::write.table(data.frame(file = names(rna), blob_here = rna_here, blob_kit406 = unname(rna), equal = rna_here == unname(rna)),
    file.path(out, "rna-path-blobs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!all(rna_here[1:2] == unname(rna)[1:2])) stop445("R/func_trx_da.R or R/func_trx_filter.R differs from KIT-406's blob")
say("harness blobs equal; the declarations file differs from KIT-406's (", rna_here[[3L]], " against ", rna[[3L]], ")")

# 2. the patches (exact text, each must match once) ---------------------------------------------------------------------------------
patch <- function(file, old, new) {
    text <- readLines(file, warn = FALSE); text <- paste(text, collapse = "\n")
    n <- length(gregexpr(old, text, fixed = TRUE)[[1L]]); if (identical(gregexpr(old, text, fixed = TRUE)[[1L]][[1L]], -1L)) n <- 0L
    if (n != 1L) stop445("the pattern matched ", n, " times in ", basename(file), ": ", substr(old, 1L, 60L))
    writeLines(sub(old, new, text, fixed = TRUE), file)
}
patch(file.path(K, "k362src", "kit362.R"),
    '    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = fc, group = pdata$group), method = "TMM")\n    if (fit_id == "wilcoxon") {',
    paste0('    if (fit_id == "pkg_voom") {   # KIT-445: the package\'s shipped limma-voom\n',
        '        fit <- ns$trxDaFit(fc, pdata, FORMULA, da_test = "limma_voom")\n',
        '        tt <- ns$trxDaApply(fit, CONTRAST_ENTRY)$results[[1L]]$top_table\n',
        '        return(data.frame(gene = rownames(tt), p = tt$PValue, logFC = tt$logFC, stringsAsFactors = FALSE))\n    }\n',
        '    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = fc, group = pdata$group), method = "TMM")\n    if (fit_id == "wilcoxon") {'))
patch(file.path(K, "k362src", "kit362.R"),
    '    if (fit_id %in% c("A4a", "A4b")) {',
    paste0('    if (fit_id == "A4a_tr") {   # KIT-445 (VAL-1103): arm A4a with eBayes(trend = TRUE, robust = TRUE), nothing else changed\n',
        '        v <- limma::voom(dge, design)\n',
        '        f <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, design), cm), trend = TRUE, robust = TRUE)\n',
        '        tt <- limma::topTable(f, coef = 1L, number = Inf, sort.by = "none")\n',
        '        return(data.frame(gene = rownames(tt), p = tt$P.Value, logFC = tt$logFC, stringsAsFactors = FALSE))\n    }\n',
        '    if (fit_id %in% c("A4a", "A4b")) {'))
patch(file.path(K, "kit406.R"), 'TESTS <- c(default = "shipped", voom = "A4a", weighted = "A3", rank = "wilcoxon")',
    paste0('TESTS <- c(default = "shipped", voom = "A4a", weighted = "A3", rank = "wilcoxon", voom_tr = "A4a_tr", pkg_voom = "pkg_voom")\n',
        'ONLY_TESTS <- NULL   # KIT-445: the tests a unit runs (NULL: KIT-406\'s rule)'))
patch(file.path(K, "kit406.R"), 'tests_for <- function(group) if (min(table(group)) >= 8L)',
    'tests_for <- function(group) if (!is.null(ONLY_TESTS)) ONLY_TESTS else if (min(table(group)) >= 8L)')
patch(file.path(K, "kit406.R"), 'stop406("unknown mode ", mode)',
    'if (mode == "voomrerun") source(file.path(here, "voom-mode.R"))\nstop406("unknown mode ", mode)')
file.copy(file.path(here, "voom-mode.R"), file.path(K, "voom-mode.R"), overwrite = TRUE)
# the patched files against the frozen ones, as a diff kept with the result
for (rel in c("kit406.R", "k362src/kit362.R")) {
    original <- tempfile(); get_blob(rel, original)
    system2("diff", c("-u", shQuote(original), shQuote(file.path(K, rel))), stdout = file.path(out, paste0("patch-", gsub("/", "-", rel), ".diff")))
}

# 3. the data (KIT-347 step 0, unchanged) ------------------------------------------------------------------------------------------
work <- file.path(out, "work"); dir.create(work, recursive = TRUE)
child_env <- c(paste0("R_LIBS=", paste(.libPaths(), collapse = ":")))
rscript <- file.path(R.home("bin"), "Rscript")
status0 <- system2(rscript, c("--vanilla", shQuote(file.path(K, "k347", "step0.R")), "--work", shQuote(work), "--out", shQuote(file.path(out, "step0")),
    "--inputs", shQuote(file.path(K, "k347", "inputs.tsv"))), env = child_env, stdout = file.path(out, "step0-console.log"), stderr = file.path(out, "step0-console.log"))
if (!identical(status0, 0L)) { l <- readLines(file.path(out, "step0-console.log")); cat(utils::tail(l[!grepl("(^|[^a-z0-9])p[0-9]{3}([^0-9]|$)", l)], 15L), sep = "\n"); stop445("step 0 failed (exit ", status0, ")") }
say("step 0 done")

# 4. the re-run ----------------------------------------------------------------------------------------------------------------------
res <- file.path(out, "result"); dir.create(res)
status <- system2(rscript, c("--vanilla", shQuote(file.path(K, "kit406.R")), "--mode", "voomrerun", "--work", shQuote(work), "--out", shQuote(res),
    "--inputs", shQuote(file.path(K, "inputs")), "--yeast", shQuote(file.path(work, "yeast")), "--pkg-root", shQuote(root), "--setup-s", "0", "--limit-s", "0",
    "--spec", "none", "--job", "voomrerun"), env = child_env, stdout = file.path(out, "driver-console.log"), stderr = file.path(out, "driver-console.log"))
# the patient key may not appear in what is uploaded or printed (KIT-406's rule): the console logs lose every line that names one
keyed <- "(^|[^a-z0-9])p[0-9]{3}([^0-9]|$)"
for (f in c("driver-console.log", "step0-console.log")) {
    lines <- readLines(file.path(out, f), warn = FALSE)
    writeLines(lines[!grepl(keyed, lines)], file.path(out, f))
}
cat(utils::tail(readLines(file.path(out, "driver-console.log")), 40L), sep = "\n")
say("driver exit ", status)
unlink(file.path(out, "work"), recursive = TRUE)
if (!identical(status, 0L)) stop445("the driver exited with ", status)
