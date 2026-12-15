# KIT-295 run 3: generates the counted (18) and the L0 (3) requests ON A RUNNER, so the generator's two plan checks run with Rscript (no R on the author's machine).
# Same as kit-317/harness/k317-counted-generate.R except: --prefix k295r3, both modes in one run, the L0 mode with the run's own cell list and maps.
# The generator is the unchanged k317-make-requests.py; the package commit is the second argument (this file is in that commit, so it cannot be written into it).
# Usage: Rscript generate-run3.R <out dir> <package commit (40 hex)>
a <- commandArgs(trailingOnly = TRUE)
out <- a[[1L]]; commit <- a[[2L]]
if (!grepl("^[0-9a-f]{40}$", commit)) stop("the second argument is the 40-hex package commit", call. = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
head <- suppressWarnings(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
writeLines(c(paste("commit", commit), paste("head", if (length(head)) head[[1L]] else "unreadable"), if (length(head) && identical(head[[1L]], commit)) "equal" else "differs"), file.path(out, "head-check.txt"))
k <- "docs/qa/workflow-execution/kit"
gen_py <- file.path(k, "kit-317/harness/k317-make-requests.py")
man <- file.path("docs/qa/kit-317/baseline-091/manifest.tsv")
man_sha <- digest::digest(file = man, algo = "sha256")
modes <- list(
    counted = c("--prefix", "k295r3"),
    l0 = c("--prefix", "k295r3", "--l0", "--baseline-root", "docs/qa/kit-317/baseline-091", "--manifest-sha256", man_sha,
           "--l0-cells", file.path(k, "kit-295/run3-l0/l0-cells.tsv"), "--l0-map-dir", file.path(k, "kit-295/run3-l0")))
status <- 0L
for (m in names(modes)) {
    gen <- file.path(tempdir(), paste0("gen-", m))
    txt <- suppressWarnings(system2("python3", c("-I", gen_py, "--root", ".", "--out", gen, "--package-commit", commit, "--workflow-blob", "d7d75265", modes[[m]]), stdout = TRUE, stderr = TRUE))
    st <- attr(txt, "status"); if (is.null(st)) st <- 0L
    writeLines(txt, file.path(out, paste0("generator-output-", m, ".txt")))
    writeLines(as.character(st), file.path(out, paste0("generator-exit-", m, ".txt")))
    if (st == 0L && dir.exists(gen)) {
        fs <- list.files(gen, recursive = TRUE)
        for (f in fs) { dir.create(file.path(out, m, dirname(f)), showWarnings = FALSE, recursive = TRUE); file.copy(file.path(gen, f), file.path(out, m, f), overwrite = TRUE) }
        sha <- vapply(fs, function(f) sub(" .*", "", system2("sha256sum", file.path(gen, f), stdout = TRUE)), "")
        writeLines(paste0(sha, "  ", m, "/", fs), file.path(out, paste0("generated-sha256-", m, ".txt")))
    }
    status <- max(status, st)
}
quit(status = status, save = "no")
