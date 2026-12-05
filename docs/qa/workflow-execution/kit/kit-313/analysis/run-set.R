# KIT-313 5.3 setting step on a runner (no analysis compute on the laptop): fetches the merged setting outputs of the 100 shards
# from the committed data branch, verifies every byte by sha256, then runs k313_limits.R `set` unchanged.
# AN3 version: checks the script, the seed table (full sha256, L5) and the data commit; passes bound=<shipped|pooled>.
# Usage: Rscript run-set.R <out dir> <setting run label> <bound>
args <- commandArgs(TRUE)
out_dir <- args[[1L]]
label <- args[[2L]]
bound <- args[[3L]]
stopifnot(bound %in% c("shipped", "pooled"))
root <- "docs/qa/workflow-execution/kit/kit-313"
script <- file.path(root, "analysis/k313_limits.R")
seeds <- file.path(root, "seed-table.tsv")
ref <- "origin/kit-313-setting-data"
sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
stopifnot(identical(sha(script), "871101c2dbf5f9f19c55f803f000c28ba5e3c2302bfbcc43df08271b6b6cd6a2"))
stopifnot(identical(sha(seeds), "8c5b556ba4f41a6f41234305e74fc22f35e4ebb69f60c206324cd049edbb191c"))
stopifnot(identical(system2("git", c("rev-parse", ref), stdout = TRUE), "c944cb2f17be92f5a1ede690dbfff8af0854edbd"))
stopifnot(identical(system2("git", c("rev-parse", paste0(ref, ":manifest.tsv")), stdout = TRUE), "03c9cdcccb3176a623953e42800c240b47cae480"))
manifest_text <- system2("git", c("show", paste0(ref, ":manifest.tsv")), stdout = TRUE)
manifest <- utils::read.delim(text = manifest_text, stringsAsFactors = FALSE)
data_dir <- file.path(tempdir(), "setting")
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
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(script), "set", shQuote(out_dir), shQuote(label), shQuote(data_dir),
    paste0("seeds=", seeds), paste0("bound=", bound)))
quit(save = "no", status = as.integer(status))
