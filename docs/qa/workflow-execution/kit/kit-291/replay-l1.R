# KIT-291 11.3: an early replay of G0 against KIT-188's L1 rows (data sets 401 to 403, blind: only the columns that are not estimands are
# comparable). Catches a drifted head (M7) before any counted job. Reports; it stops nothing. KIT-188's L1 ran on its own bound commit; a difference
# here is a finding to read, not by itself an instrument failure (the prediction is conditional on that run's tree, 11.3).
# Usage: Rscript replay-l1.R <KIT-291 L1 out dir> <out dir>
args <- commandArgs(TRUE)
mine_dir <- args[[1L]]
out_dir <- args[[2L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
base <- "docs/qa/workflow-execution/kit/kit-188/l1"
read <- function(path) utils::read.delim(gzfile(path), stringsAsFactors = FALSE, na.strings = "NA", colClasses = "character")
columns <- c("status", "class", "step", "k", "pct", "n_controls", "complete_controls", "k_estimate", "n_T", "n_tested", "lost", "samples_removed",
    "ruv_status", "ruv_k_found", "ruv_k_used", "da_status", "miss_share", "miss_after")
out <- list()
for (cell in c("L12", "M12")) {
    mine_file <- list.files(mine_dir, pattern = sprintf("^l-%s-401-403-l1\\.tsv\\.gz$", cell), full.names = TRUE, recursive = TRUE)
    # KIT-188's first L1 of each cell (its L12 was re-run in l1/l12r on a later tree; the first run is the comparison)
    kit_file <- list.files(file.path(base, if (identical(cell, "L12")) "l" else "m"), pattern = sprintf("^l-%s-401-403-l1\\.tsv\\.gz$", cell), full.names = TRUE, recursive = TRUE)
    # a request holds one cell: the other cell's rows are in its own request
    if (!length(mine_file)) next
    if (length(mine_file) != 1L || length(kit_file) != 1L) {
        out[[length(out) + 1L]] <- data.frame(cell = cell, column = NA, compared = 0L, differ = NA, pass = FALSE, note = "rows file not found", stringsAsFactors = FALSE)
        next
    }
    mine <- read(mine_file)
    kit <- read(kit_file)
    mine <- mine[mine$arm == "G0" & mine$scoreset == "T" & mine$mask != "none", , drop = FALSE]
    kit <- kit[kit$arm == "GA" & kit$job == "deciding" & kit$scoreset == "T" & kit$mask != "none", , drop = FALSE]
    key <- c("scenario", "mask", "rep", "assay", "contrast")
    # send 1 of the replay (L1 send 2): KIT-188's L1 rows lack some of these columns; only the columns both tables hold are compared
    shared <- intersect(columns, intersect(names(mine), names(kit)))
    both <- merge(mine[c(key, shared)], kit[c(key, shared)], by = key, suffixes = c(".k291", ".k188"))
    for (column in shared) {
        a <- both[[paste0(column, ".k291")]]
        b <- both[[paste0(column, ".k188")]]
        differ <- sum(is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b))
        out[[length(out) + 1L]] <- data.frame(cell = cell, column = column, compared = nrow(both), differ = differ, pass = differ == 0L && nrow(both) > 0L,
            note = sprintf("%d of %d KIT-188 L1 GA rows matched", nrow(both), nrow(kit)), stringsAsFactors = FALSE)
    }
}
utils::write.table(do.call(rbind, out), file.path(out_dir, "replay-l1r.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
