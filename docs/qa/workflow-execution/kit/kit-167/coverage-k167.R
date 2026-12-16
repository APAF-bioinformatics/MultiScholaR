# KIT-167 B5: V9's coverage generator (section 6.5): the delete-one jackknife over 20 contiguous
# blocks (msrval::valJackknife, form key_block) on V9's statistic as score-k167.R computes it.
# Grid: n in {1,800; 4,500} loci, k in {20; 100} inversions, w in {0.05; 0.15; 0.25}, q = 0.8 (12 cells).
# Per cell: `nsim` studies at seed + cell and the target from `target_sims` separate simulations of
# the full statistic at 167600 + cell. A study whose 20 deletion values are all equal has a zero-width
# interval and counts as not covering; its share is kept per cell. The table is the same whatever
# the split of cells over cores (every cell has its own seeds).

K167_COVERAGE_BAND <- c(0.93, 0.99)

k167FindScore <- function() {
    for (p in c(Sys.getenv("K167_SCORE_FILE"),
                list.files("docs/qa/workflow-execution/kit/kit-167", "^score-k167\\.R$", recursive = TRUE,
                           full.names = TRUE),
                file.path(Sys.getenv("VAL_HARNESS_DIR"), "..", "..", "kit-167", "score-k167.R"))) {
        if (nzchar(p) && file.exists(p)) return(p)
    }
    stop("score-k167.R not found", call. = FALSE)
}
if (!exists("k167V9", mode = "function")) source(k167FindScore())

k167CoverageGrid <- function() {
    g <- expand.grid(n = c(1800L, 4500L), k = c(20L, 100L), w = c(0.05, 0.15, 0.25))
    g$q <- 0.8
    g$cell <- seq_len(nrow(g))
    g[, c("cell", "n", "k", "w", "q")]
}

#' One simulated data set: a circular reference order of n loci, a strain order from k random
#' inversions, a share 1 - q of the genes not one_to_one, a share w of the one_to_one pairs re-paired
#' to a random reference locus. Returns V9's share and its 20 deletion values.
k167SimulateStudy <- function(n, k, w, q) {
    ref_order <- sprintf("L%05d", seq_len(n))
    idx <- seq_len(n)
    for (i in seq_len(k)) {
        ends <- sort(sample.int(n, 2L))
        idx[ends[[1L]]:ends[[2L]]] <- rev(idx[ends[[1L]]:ends[[2L]]])
    }
    strain_order <- sprintf("S%05d", idx)
    paired <- stats::runif(n) < q
    ref <- sprintf("L%05d", seq_len(n))
    wrong <- paired & stats::runif(n) < w
    ref[wrong] <- sprintf("L%05d", sample.int(n, sum(wrong), replace = TRUE))
    pairs <- data.frame(strain = sprintf("S%05d", seq_len(n))[paired], ref = ref[paired], stringsAsFactors = FALSE)
    k167V9(pairs, strain_order, ref_order, blocks = 20L)
}

#' Does the interval from the 20 deletion values cover the target? Returns covered, miss_low (the
#' target below the lower bound), miss_high and zero_width
k167Cover <- function(statistic, deletions, target, level) {
    zero <- length(unique(round(deletions, 12L))) == 1L
    iv <- msrval::valJackknife(full = statistic, deletions = deletions, conf = level, form = "key_block",
                               class = "threshold_count")
    lo <- iv$ci_low
    hi <- iv$ci_high
    if (zero || !is.finite(lo) || !is.finite(hi)) {
        return(list(covered = FALSE, miss_low = FALSE, miss_high = FALSE, zero_width = zero))
    }
    list(covered = lo <= target && target <= hi, miss_low = target < lo, miss_high = target > hi,
         zero_width = FALSE)
}

#' The statistic's target for a cell: the mean share over `target_sims` simulations
k167CellTarget <- function(cell, target_sims, size_scale = 1) {
    g <- k167CoverageGrid()[cell, ]
    n <- as.integer(round(g$n * size_scale))
    k167WithSeedCov(167600L + cell, mean(vapply(seq_len(target_sims), function(i) {
        k167SimulateStudy(n, g$k, g$w, g$q)$share
    }, numeric(1)), na.rm = TRUE))
}

k167WithSeedCov <- function(seed, code) {
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = globalenv())
    on.exit(if (had) assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    force(code)
}

k167CellStudies <- function(cell, nsim, seed, levels, target_sims, size_scale) {
    g <- k167CoverageGrid()[cell, ]
    n <- as.integer(round(g$n * size_scale))
    target <- k167CellTarget(cell, target_sims, size_scale)
    k167WithSeedCov(as.integer(seed) + cell, {
        rows <- lapply(seq_len(nsim), function(i) {
            s <- k167SimulateStudy(n, g$k, g$w, g$q)
            lapply(levels, function(lv) {
                cv <- if (is.na(s$share)) list(covered = FALSE, miss_low = FALSE, miss_high = FALSE, zero_width = FALSE)
                else k167Cover(s$share, s$deletions, target, lv)
                data.frame(cell = as.character(cell), level = lv, covered = cv$covered, miss_low = cv$miss_low,
                           miss_high = cv$miss_high, zero_width = cv$zero_width, target = target,
                           stringsAsFactors = FALSE)
            })
        })
        do.call(rbind, unlist(rows, recursive = FALSE))
    })
}

#' The coverage table: one row per cell, simulation and level
k167CoverageTable <- function(nsim, seed, levels, target_sims = 20000L, cells = NULL, cores = 1L, size_scale = 1) {
    cells <- cells %||% k167CoverageGrid()$cell
    f <- function(cell) k167CellStudies(cell, nsim, seed, levels, target_sims, size_scale)
    parts <- if (cores > 1L) parallel::mclapply(cells, f, mc.cores = cores, mc.set.seed = FALSE) else lapply(cells, f)
    out <- do.call(rbind, parts)
    rownames(out) <- NULL
    out
}
`%||%` <- function(a, b) if (is.null(a)) b else a

#' The harness generator interface (valTicketCoverage): simulate(nsim, seed, levels)
simulate <- function(nsim, seed, levels) {
    cores <- max(1L, as.integer(Sys.getenv("K167_CORES", "1")))
    out <- k167CoverageTable(nsim, seed, levels, target_sims = 20000L, cores = cores)
    attr(out, "cells") <- do.call(rbind, lapply(k167CoverageGrid()$cell, function(c1) {
        g <- k167CoverageGrid()[c1, ]
        zw <- mean(out$zero_width[out$cell == as.character(c1) & abs(out$level - levels[[1L]]) < 5e-5])
        data.frame(cell = as.character(c1), parameter = c("n", "k", "w", "q", "zero_width_share"),
                   value = c(g$n, g$k, g$w, g$q, zw), stringsAsFactors = FALSE)
    }))
    out
}

#' Per cell and level: is the two-sided coverage inside [0.93, 0.99]?
k167CoverageBand <- function(tab) {
    data.frame(cell = tab$cell, level = tab$level, coverage = tab$coverage,
               pass = tab$coverage >= K167_COVERAGE_BAND[[1L]] & tab$coverage <= K167_COVERAGE_BAND[[2L]],
               stringsAsFactors = FALSE)
}
k167RegimePasses <- function(tab) all(k167CoverageBand(tab)$pass)
