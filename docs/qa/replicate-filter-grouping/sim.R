# D13 simulation. Usage: Rscript sim.R <out dir> <n per group> <first run> <last run> [cores]
a <- commandArgs(TRUE); out <- a[[1L]]; n <- as.integer(a[[2L]]); runs <- seq(as.integer(a[[3L]]), as.integer(a[[4L]]))
cores <- if (length(a) > 4L) as.integer(a[[5L]]) else 1L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (nzchar(Sys.getenv("D13_LOAD_ALL"))) suppressMessages(pkgload::load_all(".", quiet = TRUE)) else suppressMessages(library(MultiScholaR))
logger::log_threshold(logger::FATAL); Sys.setenv(MULTISCHOLAR_TEST_MODE = "true")
source("docs/qa/replicate-filter-grouping/lane.R")
gen <- new.env(parent = globalenv())
wanted <- c("N_PROTEINS", "PRECURSORS", "MU_RANGE", "SIGMA", "DPC_SLOPE", "EFFECT", "RESIDUAL_VAR", "UNIT_SD", "cellTable", "simulateData")
for (e in parse("docs/qa/workflow-execution/kit/kit-124/sim/s2_limpa.R")) if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
    as.character(e[[2L]]) %in% wanted) eval(e, gen)
stopifnot(all(wanted %in% ls(gen)))
cell <- gen$cellTable()[[c("3" = "S13", "6" = "C3")[[as.character(n)]]]]
stopifnot(cell$n == n, cell$factors == 0L)

peptide_name <- function(i) { # unique 10-residue sequences
    aa <- strsplit("ADEFGHILMNPQSTVWY", "")[[1L]]
    s <- vapply(0:5, function(k) aa[(i %/% 17^k) %% 17 + 1L], character(length(i)))
    paste0("LEG", apply(matrix(s, nrow = length(i)), 1L, paste, collapse = ""), "K")
}
corpus <- function(sim, dir, seed) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    set.seed(seed + 500000000L)
    ids <- names(sim$truth); acc <- stats::setNames(sprintf("P%05d", seq_along(ids)), ids)
    only <- sample(ids[sim$truth == 0], 40L); lack <- stats::setNames(rep(c("A", "B"), each = 20L), only)
    y <- sim$y
    for (g in c("A", "B")) y[sim$protein %in% names(lack)[lack == g], sim$design$group == g] <- NA
    name <- tolower(paste0(sim$design$group, "_", sim$design$replicates)) # as the import page cleans run names
    at <- which(!is.na(y), arr.ind = TRUE)
    seqs <- peptide_name(seq_len(nrow(y)))
    pr <- unname(acc[sim$protein])[at[, 1L]]
    q <- 1000 * 2^y[at]
    utils::write.table(data.frame(Run = name[at[, 2L]], Protein.Group = pr, Protein.Ids = pr, Protein.Names = paste0(pr, "_HUMAN"), Genes = paste0("G", pr),
        Modified.Sequence = seqs[at[, 1L]], Stripped.Sequence = seqs[at[, 1L]], Precursor.Id = paste0(seqs[at[, 1L]], "2"), Precursor.Charge = 2L,
        Q.Value = 0.001, Global.Q.Value = 0.001, PG.Q.Value = 0.001, Global.PG.Q.Value = 0.001, Proteotypic = 1L, Precursor.Quantity = q,
        Precursor.Normalised = q), file.path(dir, "report.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    writeLines(as.vector(rbind(sprintf(">sp|%s|%s_HUMAN Synthetic OS=Homo sapiens OX=9606 GN=G%s PE=1 SV=1", acc, acc, acc),
        vapply(ids, function(p) paste0("M", paste(seqs[sim$protein == p], collapse = "")), ""))), file.path(dir, "proteins.fasta"))
    list(design = data.frame(sample = name, group = sim$design$group), truth = data.frame(protein = unname(acc), delta = unname(sim$truth),
        only = ifelse(ids %in% only, ifelse(lack[ids] == "A", "B", "A"), NA_character_)))
}
arms <- expand.grid(column = c("replicates", "group"), min_groups = 2:1, stringsAsFactors = FALSE)
one <- function(run) {
    seed <- 71300000L + 1000L * n + run
    sim <- gen$simulateData(cell, seed)
    dir <- file.path(tempdir(), sprintf("d13-%d-%d", n, run)); on.exit(unlink(dir, recursive = TRUE))
    co <- corpus(sim, dir, seed)
    do.call(rbind, lapply(seq_len(nrow(arms)), function(i) {
        t0 <- proc.time()[[3L]]
        base <- data.frame(n = n, run = run, seed = seed, column = arms$column[[i]], min_groups = arms$min_groups[[i]])
        calls <- ""
        r <- tryCatch(withCallingHandlers({ utils::capture.output(suppressWarnings(suppressMessages(v <- lane_run(file.path(dir, "report.tsv"), file.path(dir, "proteins.fasta"),
            co$design, matrix(c("B", "A"), 1L), base$column, base$min_groups, file.path(dir, paste0("arm", i)))))); v }, error = function(e) calls <<- paste(tail(vapply(sys.calls(), function(x) substr(deparse(x[[1L]])[[1L]], 1L, 40L), ""), 25L), collapse = " > ")), error = function(e) e)
        if (nzchar(Sys.getenv("D13_DEBUG")) && !inherits(r, "error")) saveRDS(r, file.path(out, paste0("debug-arm", i, ".rds")))
        if (inherits(r, "error")) return(list(cbind(base, status = "error", message = substr(gsub("[\t\n]+", " ", paste(conditionMessage(r), "| calls:", calls)), 1L, 1500L)), NULL))
        k <- r$kept
        tr <- co$truth
        d <- r$da[match(tr$protein, r$da$protein), ]
        seen <- unique(r$presence[, c("protein", "group")]); obs <- table(factor(seen$protein, tr$protein))
        list(cbind(base, status = "ok", message = "", seconds = proc.time()[[3L]] - t0, samples = nrow(r$params$design), pep_in = length(k$sample$peptides),
            pep_out = length(k$replicate$peptides), prot_in = length(k$sample$proteins), prot_out = length(k$replicate$proteins), prot_qc = length(k$protein_replicate$proteins)),
            cbind(base, tr, observed_groups = as.integer(obs), before = tr$protein %in% k$sample$proteins, after = tr$protein %in% k$replicate$proteins,
                qc = tr$protein %in% k$protein_replicate$proteins, lfc = d$lfc, p = d$p, adj = d$adj))
    }))
}
res <- if (cores > 1L) parallel::mclapply(runs, one, mc.cores = cores, mc.preschedule = FALSE) else lapply(runs, one)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) writeLines(as.character(unlist(res[bad])), file.path(out, "worker-errors.txt"))
res <- res[!bad]
head_rows <- lapply(res, function(x) x[, 1L]); feature_rows <- lapply(res, function(x) x[, 2L])
bind <- function(x) { x <- Filter(Negate(is.null), unlist(x, recursive = FALSE)); cols <- Reduce(union, lapply(x, names))
    do.call(rbind, lapply(x, function(d) { for (c in setdiff(cols, names(d))) d[[c]] <- NA; d[, cols] })) }
write_gz <- function(d, f) { con <- gzfile(f, "w"); utils::write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con) }
utils::write.table(bind(head_rows), file.path(out, sprintf("analyses-n%d-%d-%d.tsv", n, min(runs), max(runs))), sep = "\t", quote = FALSE, row.names = FALSE)
write_gz(bind(feature_rows), file.path(out, sprintf("features-n%d-%d-%d.tsv.gz", n, min(runs), max(runs))))
if (any(bad)) quit(status = 1L)
