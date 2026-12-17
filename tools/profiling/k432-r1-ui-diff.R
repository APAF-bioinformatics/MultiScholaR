# KIT-432 R1 (test bed only): render the proteomics enrichment UI as the frozen UI test does, on the head (the installed
# package) and on a base commit (its R/mod_omic_enrich.R evaluated over the installed namespace, with the config as the base
# had it: no `annotation_table`), write both as one-tag-per-line HTML and their unified diff.
# Usage: Rscript tools/profiling/k432-r1-ui-diff.R <base commit> <out dir>
args <- commandArgs(trailingOnly = TRUE)
base <- args[[1L]]
out <- args[[2L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(MULTISCHOLAR_TEST_MODE = "true")
suppressMessages(library(MultiScholaR))
ns <- asNamespace("MultiScholaR")
git_show <- function(path) system2("git", c("show", paste0(base, ":", path)), stdout = TRUE)
mask <- function(ui) {
    html <- as.character(htmltools::renderTags(ui)$html)
    html <- gsub("data-tabsetid=\"[0-9]+\"", "data-tabsetid=\"ID\"", html)
    gsub("tab-[0-9]+-([0-9]+)", "tab-ID-\\1", html)
}
# what the base's UI differs in apart from mod_omic_enrich.R and the config must be nothing
stopifnot(system2("git", c("diff", "--quiet", base, "HEAD", "--", "R/mod_prot_enrich.R")) == 0L)
stopifnot(!any(grepl("annotation_table", git_show("R/utils_omic_gui_config.R"), fixed = TRUE)))
head_html <- mask(ns$mod_prot_enrich_ui("enrichment_analysis"))
env <- new.env(parent = ns)
eval(parse(text = git_show("R/mod_omic_enrich.R")), env)
config <- ns$omicGuiConfig("proteomics")$enrichment
config$annotation_table <- NULL
base_html <- mask(env$mod_omic_enrich_ui("enrichment_analysis", config))
lines <- function(html) unlist(strsplit(gsub(">", ">\n", html, fixed = TRUE), "\n", fixed = TRUE))
writeLines(lines(base_html), file.path(out, "ui-base.html"))
writeLines(lines(head_html), file.path(out, "ui-head.html"))
digest_of <- function(html) digest::digest(html, algo = "sha256", serialize = FALSE)
writeLines(c(paste("base digest", digest_of(base_html)), paste("head digest", digest_of(head_html))),
    file.path(out, "digests.txt"))
status <- system2("diff", c("-u", file.path(out, "ui-base.html"), file.path(out, "ui-head.html")),
    stdout = file.path(out, "ui-diff.txt"))
cat("diff exit status", status, "\n")
