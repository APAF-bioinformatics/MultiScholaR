# KIT-167: timing pilot for the V9 coverage run (runner only). One study and the target of each of the 12 cells at a
# small count, to extrapolate the full run: Rscript coverage-pilot.R <out dir>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "val-lib"), .libPaths()))   # msrval, installed by the harness step before
dir.create(a[[1L]], recursive = TRUE, showWarnings = FALSE)
kit <- "docs/qa/workflow-execution/kit/kit-167"
source(file.path(kit, "score-k167.R"))
source(file.path(kit, "coverage-k167.R"))
g <- k167CoverageGrid()
rows <- lapply(seq_len(nrow(g)), function(i) {
    t_study <- system.time(for (j in 1:5) k167SimulateStudy(g$n[[i]], g$k[[i]], g$w[[i]], g$q[[i]]))[["elapsed"]] / 5
    t_cover <- system.time({
        s <- k167SimulateStudy(g$n[[i]], g$k[[i]], g$w[[i]], g$q[[i]])
        k167Cover(s$share, s$deletions, s$share, 0.95)
    })[["elapsed"]]
    data.frame(cell = i, n = g$n[[i]], k = g$k[[i]], study_seconds = round(t_study, 3), cover_seconds = round(t_cover, 3))
})
tab <- do.call(rbind, rows)
tab$full_cell_seconds <- round(tab$study_seconds * (2000 + 20000) + tab$cover_seconds * 2000, 0)
utils::write.table(tab, file.path(a[[1L]], "coverage-pilot.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("KIT167PILOT total_cpu_seconds %d on %d cores %.1f minutes\n", sum(tab$full_cell_seconds), 4L, sum(tab$full_cell_seconds) / 4 / 60))
