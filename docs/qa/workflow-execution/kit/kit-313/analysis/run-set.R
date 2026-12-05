# KIT-313 5.3 setting step on a runner (no analysis compute on the laptop): fetches the merged setting outputs of the 100 shards
# from the committed data branch, verifies every byte by sha256, then runs k313_limits.R `set` unchanged.
# Usage: Rscript run-set.R <out dir> <setting run label>
args <- commandArgs(TRUE)
out_dir <- args[[1L]]
label <- args[[2L]]
root <- "docs/qa/workflow-execution/kit/kit-313"
script <- file.path(root, "analysis/k313_limits.R")
seeds <- file.path(root, "seed-table.tsv")
ref <- "origin/kit-313-setting-data"
sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
stopifnot(identical(sha(script), "4f9cc1872a6f83ed0d00683f36c5626ee70c022924dab57cf2568b9b872e5acd"))
stopifnot(startsWith(sha(seeds), "8c5b556ba4f4"))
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
    paste0("seeds=", seeds)))
quit(save = "no", status = as.integer(status))
