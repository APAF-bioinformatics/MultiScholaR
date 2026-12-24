# Audit probes (report only). Everything runs against the INSTALLED package of the audited commit.
a <- commandArgs(TRUE)
repo <- normalizePath(a[[1L]], winslash = "/")
E <- new.env(parent = asNamespace("MultiScholaR"))
sys.source(file.path(repo, "tests/testthat/helper-workflow-checkpoint-fixtures.R"), E)
E$repo <- repo
E$say <- function(...) { cat("AUDIT ", ..., "\n", sep = ""); flush(stdout()) }
E$scratch_peak <- new.env()
E$measure <- function(dir) {
    if (!dir.exists(dir)) return(invisible())
    f <- list.files(dir, recursive = TRUE, all.files = TRUE, full.names = TRUE)
    s <- file.size(f); ok <- !is.na(s); total <- sum(s[ok])
    if (total > (E$scratch_peak$bytes %||% 0)) {
        E$scratch_peak$bytes <- total
        o <- order(-s[ok])[seq_len(min(4, sum(ok)))]
        E$scratch_peak$files <- paste(sub(dir, "", f[ok][o], fixed = TRUE), s[ok][o], collapse = "; ")
    }
}
sys.source(file.path(repo, "ci/.github/audit-spaces/common-inner.R"), E)
