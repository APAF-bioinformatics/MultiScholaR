# KIT-291 IR1-RC1-01: the structure of the calibration units' outputs (predictions.md, Amendment 2). Reports; the event counts are not judged.
# Usage: Rscript check-cal-structure.R <cal out dir> <calibrate out dir> <checks out dir>
args <- commandArgs(TRUE)
diag_dir <- file.path(args[[1L]], "diag")
cal_dir <- args[[2L]]
dir.create(args[[3L]], recursive = TRUE, showWarnings = FALSE)
out <- list()
add <- function(check, value, pass) out[[length(out) + 1L]] <<- data.frame(check = check, value = as.character(value), pass = isTRUE(pass), stringsAsFactors = FALSE)
read <- function(path) utils::read.delim(gzfile(path), stringsAsFactors = FALSE, na.strings = "NA", colClasses = "character")
for (cell in c("L12", "M12")) for (kind in c("extreme", "grid")) {
    f <- file.path(diag_dir, sprintf("%s-%s-404-404.tsv.gz", kind, cell))
    add(sprintf("file %s %s", kind, cell), file.exists(f), file.exists(f))
    if (kind == "extreme" && file.exists(f)) {
        x <- read(f)
        groups <- if (cell == "L12") c("obs_A", "obs_B") else c("obs_A", "obs_B", "obs_C", "obs_D")
        add(sprintf("obs columns %s", cell), paste(intersect(groups, names(x)), collapse = ","), all(groups %in% names(x)))
        if (all(groups %in% names(x))) {
            recorded <- !is.na(suppressWarnings(as.numeric(x$n_obs)))
            total <- rowSums(sapply(groups, function(g) as.numeric(x[[g]])))
            add(sprintf("sum(obs) equals n_obs %s", cell), sprintf("%d rows with n_obs, %d differ", sum(recorded), sum(total[recorded] != as.numeric(x$n_obs)[recorded])),
                all(total[recorded] == as.numeric(x$n_obs)[recorded]))
        }
    }
}
g <- utils::read.delim(file.path(cal_dir, "calibration-grid.tsv"), stringsAsFactors = FALSE)
add("calibration-grid rows", nrow(g), nrow(g) == 13L && sum(g$guard == "G1") == 4L && sum(g$guard == "G2") == 9L)
add("moved shares finite", sum(!is.finite(g$share_moved) | !is.finite(g$share_planted_moved)), all(is.finite(g$share_moved)) && all(is.finite(g$share_planted_moved)))
t <- utils::read.delim(file.path(cal_dir, "calibration-thresholds.tsv"), stringsAsFactors = FALSE)
add("thresholds rows", nrow(t), nrow(t) == 2L && all(c("G1", "G2") %in% t$guard))
utils::write.table(do.call(rbind, out), file.path(args[[3L]], "checks-cal-structure.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
