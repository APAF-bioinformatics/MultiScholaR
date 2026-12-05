# KIT-313 5.3 acceptance step on a runner (no analysis compute on the laptop): fetches the merged acceptance outputs of the 61
# shards from the committed data branch, verifies every byte by sha256, then runs k313_limits.R `accept` unchanged on the frozen
# limits of one rule. Usage: Rscript run-accept.R <out dir> <acceptance run label> <shipped|pooled>
args <- commandArgs(TRUE)
out_dir <- args[[1L]]
label <- args[[2L]]
rule <- args[[3L]]
stopifnot(rule %in% c("shipped", "pooled"))
root <- "docs/qa/workflow-execution/kit/kit-313"
script <- file.path(root, "analysis/k313_limits.R")
seeds <- file.path(root, "seed-table.tsv")
frozen <- file.path(root, paste0("limits-", rule))
limits <- file.path(frozen, "k313-limits.tsv")
selection <- file.path(frozen, "k313-selection.tsv")
meta <- file.path(frozen, "k313-analysis-meta.txt")
limits_sha <- c(shipped = "cf34af64486e191735c0e4d34495c4f3ae05503c8f6cc75b44ad2b20546654e4",
    pooled = "c7ad6664566aff8904e90e034d0b4bceb77d7231d4946d262619e26ff0637ba6")[[rule]]
selection_sha <- "a6fb38f4b6e92dcbfc916ec1745a2ec0e55e56dc4df28c447fcbfae7fb751bbf"
ref <- "origin/kit-313-acceptance-data"
sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
stopifnot(identical(sha(script), "871101c2dbf5f9f19c55f803f000c28ba5e3c2302bfbcc43df08271b6b6cd6a2"))
stopifnot(identical(sha(seeds), "8c5b556ba4f41a6f41234305e74fc22f35e4ebb69f60c206324cd049edbb191c"))
stopifnot(identical(sha(limits), limits_sha), identical(sha(selection), selection_sha))
stopifnot(identical(system2("git", c("rev-parse", ref), stdout = TRUE), "1b8216d2f00485aa07f2ad5daa60e018bc54f96d"))
stopifnot(identical(system2("git", c("rev-parse", paste0(ref, ":manifest.tsv")), stdout = TRUE), "ca2f672f159c00e46af79617f75a491cae4c7f82"))
manifest_text <- system2("git", c("show", paste0(ref, ":manifest.tsv")), stdout = TRUE)
manifest <- utils::read.delim(text = manifest_text, stringsAsFactors = FALSE)
data_dir <- file.path(tempdir(), "acceptance")
dir.create(data_dir)
for (i in seq_len(nrow(manifest))) {
    gz <- file.path(tempdir(), paste0(manifest$file[i], ".gz"))
    status <- system2("git", c("show", sprintf("%s:%s.gz", ref, manifest$file[i])), stdout = gz)
    stopifnot(identical(as.integer(status), 0L) || is.null(status), identical(sha(gz), manifest$gz_sha256[i]))
    raw <- file.path(data_dir, manifest$file[i])
    input <- gzfile(gz, "rb")
    output <- file(raw, "wb")
    repeat {
        chunk <- readBin(input, "raw", 16 * 1024^2)
        if (!length(chunk)) break
        writeBin(chunk, output)
    }
    close(input)
    close(output)
    stopifnot(identical(sha(raw), manifest$sha256[i]))
    cat(sprintf("%s verified (%s)\n", manifest$file[i], manifest$sha256[i]))
}
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(script), "accept", shQuote(out_dir), shQuote(label), shQuote(limits),
    shQuote(selection), shQuote(data_dir), paste0("seeds=", seeds), paste0("meta=", meta), paste0("limits_sha=", limits_sha),
    paste0("selection_sha=", selection_sha)))
quit(save = "no", status = as.integer(status))
