# D13 on p15 of PXD055981 (public, CC0; the paper's Figure 4 DIA set). Usage: Rscript p15.R <out dir>
out <- commandArgs(TRUE)[[1L]]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("docs/qa/workflow-execution/kit/kit-295/k295-lib.R")
k295Prelude()
source(file.path(K317_DIR, "k317-cache-lib.R"))
suppressMessages(library(MultiScholaR)); logger::log_threshold(logger::FATAL); Sys.setenv(MULTISCHOLAR_TEST_MODE = "true")
source("docs/qa/replicate-filter-grouping/lane.R")
data_dir <- k295FetchTicket(160L)
env <- msrval::valTicketEnv(file.path(K295_KIT, "kit-160", "prepare.R"))
work <- file.path(k295Tmp(), "d13"); unlink(work, recursive = TRUE)
utils::capture.output(prep <- env$prepareInputs(data_dir, file.path(work, "prep"), datasets = "p15"))
unit <- prep$units[["p15-full"]]; prep <- NULL; invisible(gc())
species_of <- env$accessionSpecies(env$readFastaSets(data_dir))
species <- function(ids) vapply(strsplit(ids, ";", fixed = TRUE), function(x) { # a protein of one species only, else NA
    s <- unique(unname(species_of[env$stripIsoform(trimws(x))])); if (length(s) == 1L && !is.na(s) && s != "multi") s else NA_character_ }, "")
pairs <- do.call(rbind, unit$contrast_pairs)
arms <- expand.grid(column = c("replicates", "group"), min_groups = 2:1, stringsAsFactors = FALSE)
write_tsv <- function(d, f) { con <- if (grepl("gz$", f)) gzfile(file.path(out, f), "w") else file(file.path(out, f), "w")
    utils::write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con) }
stages <- da <- before <- list()
for (i in seq_len(nrow(arms))) {
    base <- data.frame(column = arms$column[[i]], min_groups = arms$min_groups[[i]]); t0 <- proc.time()[[3L]]
    utils::capture.output(suppressWarnings(suppressMessages(r <- lane_run(unit$files$search_results, unit$files$fasta, unit$design[, c("sample", "group")],
        pairs, base$column, base$min_groups, file.path(work, paste0("arm", i))))))
    k <- r$kept
    stages[[i]] <- cbind(base, stage = names(k), peptides = vapply(k, function(x) if (is.null(x$peptides)) NA_integer_ else length(x$peptides), 1L),
        proteins = vapply(k, function(x) length(x$proteins), 1L), seconds = proc.time()[[3L]] - t0)
    da[[i]] <- cbind(base, r$da, species = species(r$da$protein))
    # every protein that reached the Replicate Filter: conditions it was seen in (after the rollup), and whether it left
    seen <- unique(r$presence[, c("protein", "group")])
    pr <- k$sample$proteins
    before[[i]] <- cbind(base, protein = pr, species = species(pr), conditions = as.integer(table(factor(seen$protein, pr))), after = pr %in% k$replicate$proteins)
    if (i == 1L) { write_tsv(r$params$design, "design-used.tsv"); writeLines(unlist(lapply(names(r$params)[1:4], function(x) paste(x, r$params[[x]]))), file.path(out, "settings.txt")) }
    write_tsv(do.call(rbind, stages), "stages.tsv"); write_tsv(do.call(rbind, da), "da.tsv.gz"); write_tsv(do.call(rbind, before), "at-filter.tsv.gz")
    unlink(file.path(work, paste0("arm", i)), recursive = TRUE); r <- NULL; invisible(gc())
}
