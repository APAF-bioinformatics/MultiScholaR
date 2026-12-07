# VAL-410 control for the KIT-190 group of KIT-073 leaves: the fixture journey (omicsDeclarationsDump of each tree's own
# helper, the journey fixed by that helper: manual RUV, k 1, percentage 20) at the KIT-190 merge commit's first parent, at the
# merge commit, and at the current checkout (C'). Compares the data and args slots of the raw, normalised, RUV-corrected and
# correlation-filtered states, per omic, assay and column (maximum relative difference), and the control sets (args$ctrl).
# Usage (package root, full history): Rscript ruv-chain-control.R <out dir> <name=commit> ... (consecutive pairs, the old fixture first)
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) >= 2L)
out <- arguments[[1L]]; specs <- arguments[-1L]
dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out); head <- normalizePath(".")
refs <- setNames(sub("^[^=]*=", "", specs), sub("=.*$", "", specs))
trees <- character()
for (name in names(refs)) {
    tree <- file.path(tempdir(), paste0("tree-", name))
    stopifnot(system2("git", c("worktree", "add", "--detach", tree, refs[[name]])) == 0L)
    trees[[name]] <- tree
}
child <- '
arguments <- commandArgs(trailingOnly = TRUE)
suppressMessages(pkgload::load_all(arguments[[1L]], quiet = TRUE, export_all = TRUE, helpers = TRUE))
library(testthat)
root <- tempfile("kit190-"); dir.create(root)
dump <- suppressWarnings(suppressMessages(omicsDeclarationsDump(root)))
keep <- list()
for (omic in c("lipidomics", "metabolomics")) {
    states <- dump[[omic]]$states
    for (state in names(states)[grepl("(raw_data_s4|normalized|ruv_corrected|correlation_filtered)$", names(states))]) {
        object <- states[[state]]
        data <- if (omic == "lipidomics") object@lipid_data else object@metabolite_data
        keep[[paste(omic, state, sep = "/")]] <- list(data = data, args = object@args)
    }
    keep[[paste(omic, "correlations", sep = "/")]] <- dump[[omic]]$correlations
    keep[[paste(omic, "ruv_values", sep = "/")]] <- dump[[omic]]$values$ruv
}
saveRDS(keep, arguments[[2L]], version = 3L)
'
script <- file.path(tempdir(), "kit190-child.R"); writeLines(child, script)
for (name in names(trees)) {
    status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script, trees[[name]], file.path(out, paste0("journey-", name, ".rds"))),
        stdout = file.path(out, paste0("child-", name, ".txt")), stderr = file.path(out, paste0("child-", name, ".txt")))
    cat(sprintf("%s (%s): child exit %s\n", name, refs[name], status))
}
maxrel <- function(a, b) {
    if (is.data.frame(a) || (is.list(a) && is.list(b))) {
        names <- union(names(a), names(b))
        return(unlist(lapply(names, function(n) maxrel(a[[n]], b[[n]]))))
    }
    if (is.numeric(a) && is.numeric(b) && length(a) == length(b)) {
        both <- is.finite(a) & is.finite(b)
        return(if (any(both)) max(abs(a[both] - b[both]) / pmax(abs(a[both]), abs(b[both]), .Machine$double.xmin)) else 0)
    }
    if (identical(a, b)) return(0)
    NA_real_
}
rows <- list()
read <- function(name) { file <- file.path(out, paste0("journey-", name, ".rds")); if (file.exists(file)) readRDS(file) else NULL }
journeys <- lapply(setNames(names(trees), names(trees)), read)
# the frozen fixture (laptop-recorded) as a node "fixture"
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = TRUE, helpers = TRUE))
fixture <- readRDS("tests/testthat/fixtures/kit073-omics-declarations-frozen.rds")
keep <- list()
for (omic in c("lipidomics", "metabolomics")) {
    states <- fixture[[omic]]$states
    for (state in names(states)[grepl("(raw_data_s4|normalized|ruv_corrected|correlation_filtered)$", names(states))]) {
        object <- states[[state]]
        data <- if (omic == "lipidomics") object@lipid_data else object@metabolite_data
        keep[[paste(omic, state, sep = "/")]] <- list(data = data, args = object@args)
    }
    keep[[paste(omic, "correlations", sep = "/")]] <- fixture[[omic]]$correlations
    keep[[paste(omic, "ruv_values", sep = "/")]] <- fixture[[omic]]$values$ruv
}
journeys$fixture <- keep
nodes <- c("fixture", names(refs))
pairs <- lapply(seq_len(length(nodes) - 1L), function(i) c(nodes[[i]], nodes[[i + 1L]]))
for (pair in pairs) {
    a <- journeys[[pair[[1L]]]]; b <- journeys[[pair[[2L]]]]
    if (is.null(a) || is.null(b)) next
    for (item in intersect(names(a), names(b))) {
        data <- if (!is.null(a[[item]]$data)) maxrel(a[[item]]$data, b[[item]]$data) else maxrel(a[[item]], b[[item]])
        ctrl <- if (!is.null(a[[item]]$args)) identical(a[[item]]$args$ctrl, b[[item]]$args$ctrl) else NA
        rows[[length(rows) + 1L]] <- data.frame(pair = paste(pair, collapse = " vs "), item = item,
            maxrel_data = if (length(data)) max(data, na.rm = TRUE) else NA_real_, any_na_compare = any(is.na(data)), ctrl_identical = ctrl,
            stringsAsFactors = FALSE)
    }
}
if (length(rows)) utils::write.table(do.call(rbind, rows), file.path(out, "ruv-chain-control.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
