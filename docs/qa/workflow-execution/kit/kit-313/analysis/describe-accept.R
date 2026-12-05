# KIT-313 5.3 description outside the pinned script (reporting only, nothing is judged here): the acceptance false-refusal count
# of every limits row (arm 31, assumption-holding runs) split by cell, so that the held-out cells (S5, S6, S7, S9, S10, S14)
# can be read apart from the cells of the setting. Uses the pinned script's own reading and filing functions. Runs on a runner.
# Usage: Rscript describe-accept.R <out dir>
out_dir <- commandArgs(TRUE)[[1L]]
root <- "docs/qa/workflow-execution/kit/kit-313"
sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
env <- new.env(parent = globalenv())
stopifnot(identical(sha(file.path(root, "analysis/k313_limits.R")), "871101c2dbf5f9f19c55f803f000c28ba5e3c2302bfbcc43df08271b6b6cd6a2"))
sys.source(file.path(root, "analysis/k313_limits.R"), envir = env, keep.source = FALSE)
ref <- "origin/kit-313-acceptance-data"
stopifnot(identical(system2("git", c("rev-parse", ref), stdout = TRUE), "1b8216d2f00485aa07f2ad5daa60e018bc54f96d"))
manifest <- utils::read.delim(text = system2("git", c("show", paste0(ref, ":manifest.tsv")), stdout = TRUE), stringsAsFactors = FALSE)
data_dir <- file.path(tempdir(), "acceptance")
dir.create(data_dir)
for (i in seq_len(nrow(manifest))) {
    gz <- file.path(tempdir(), paste0(manifest$file[i], ".gz"))
    system2("git", c("show", sprintf("%s:%s.gz", ref, manifest$file[i])), stdout = gz)
    stopifnot(identical(sha(gz), manifest$gz_sha256[i]))
    raw <- file.path(data_dir, manifest$file[i])
    writeBin(memDecompress(readBin(gz, "raw", file.size(gz)), "gzip"), raw)
    stopifnot(identical(sha(raw), manifest$sha256[i]))
}
runs <- env$k313ShareRuns(env$k313Prepare(env$k313ReadRuns(data_dir)))
runs <- runs[runs$arm == "31" & runs$class == "assumption_holding", , drop = FALSE]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
held_out <- c("S5", "S6", "S7", "S9", "S10", "S14")
for (rule in c("shipped", "pooled")) {
    limits <- utils::read.delim(file.path(root, paste0("limits-", rule), "k313-limits.tsv"), stringsAsFactors = FALSE)
    out <- do.call(rbind, lapply(seq_len(nrow(limits)), function(i) {
        l <- limits[i, ]
        d <- runs[runs$sim == env$k313SimOfOmic(l$omic) & runs$samples_per_group == l$samples_per_group & runs$groups == l$groups &
            runs$k == l$k, , drop = FALSE]
        do.call(rbind, lapply(split(d, d$cell), function(x) data.frame(rule = rule, omic = l$omic, samples_per_group = l$samples_per_group,
            groups = l$groups, k = l$k, refuse_above = l$refuse_above, cell = x$cell[1L], held_out = x$cell[1L] %in% held_out,
            null_runs = nrow(x), above = sum(x$joint_corr > l$refuse_above), stringsAsFactors = FALSE)))
    }))
    utils::write.table(out, file.path(out_dir, paste0("k313-acceptance-by-cell-", rule, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
