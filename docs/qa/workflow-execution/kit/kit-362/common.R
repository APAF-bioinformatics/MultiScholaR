# KIT-362 (diagnosis of the transcriptomics null FAIL of KIT-347): constants, seed formulas and the stored-summary helpers
# shared by kit362.R (the runs) and summary.R (the decision tables). Diagnosis only: nothing here is part of the package.
#
# Seeds. The 100 permutation seeds are KIT-347's own: k347_unit_seed("perm", 0L, i) (unit null-transcriptomics-<i>), the same
# function and arguments. k347_unit_seed accepts only its fixed kinds, so the two new kinds use these formulas (recorded here
# before the first run):
#   A5 (k362_unstrat, labels permuted over all 100 patients, no sex strata):  seed = 362000 + i                      i = 1..100
#   A6 (k362_sub, n per group = 6, 10, 20; draw by k347_draw, then within-sex permutation of the drawn patients):
#        draw seed = 362000 + 1000 * n + i        permutation seed = 362000 + 1000 * n + 500 + i                      i = 1..100
# (n = 6: 368001..368100 and 368501..368600; n = 10: 372001.. and 372501..; n = 20: 382001.. and 382501..; no overlap with
# 362001..362100 or with each other.)

if (!exists("here")) stop("common.R needs `here` (the folder of the script that sources it)")
source(file.path(here, "k347", "lib.R"))

stop362 <- function(...) stop(structure(class = c("k362_stop", "error", "condition"), list(message = paste0("KIT-362 STOP: ", ...), call = NULL)))

k362_seed <- function(kind, n, index) {
    index <- as.integer(index); n <- as.integer(n)
    switch(kind,
        unstrat = 362000L + index,
        sub_draw = 362000L + 1000L * n + index,
        sub_perm = 362000L + 1000L * n + 500L + index,
        stop362("unknown seed kind ", kind))
}

# Components, fixed in the ticket from the stored KIT-347 summary columns before any run.
C_PERMS <- c(7L, 21L, 37L, 68L, 81L)                      # component C: the huge permutations (100 or more BH calls)
SEL_PERMS <- setdiff(1:50, C_PERMS)                       # the 47 permutations that choose component A
READ_PERMS <- setdiff(51:100, c(68L, 81L))               # the 48 reading permutations (A and B metrics)
GATE_MAX <- 11L                                           # gate G: at most 11 of 100 permutations with a BH discovery
A_EXPECTED <- c(RHCE = 32L, AHSP = 31L, AREG = 24L, PRG2 = 22L, GYPA = 20L, RHAG = 19L, HMBS = 16L, KLF1 = 16L, HBEGF = 15L,
    HBD = 13L, RIPOR3 = 9L, GJB6 = 9L, TMCC2 = 7L, SPRY2 = 7L, TUBB2A = 5L, THBS1 = 5L)
CONTRAST_ENTRY <- "ICU_vs_nonICU = groupICU - groupnonICU"
FORMULA <- "~ 0 + group"

# The arms. fit: the test; labels: the permutation scheme; n: patients per group of an A6 draw.
ARMS <- list(
    shipped = list(fit = "shipped", labels = "perm"),
    shipped_wrongseed = list(fit = "shipped", labels = "wrongseed"),
    wilcoxon = list(fit = "wilcoxon", labels = "perm"),
    wilcoxon_unstrat = list(fit = "wilcoxon", labels = "unstrat"),
    A1 = list(fit = "A1", labels = "perm"),
    A2 = list(fit = "A2", labels = "perm"),
    A3 = list(fit = "A3", labels = "perm"),
    A4a = list(fit = "A4a", labels = "perm"),
    A4b = list(fit = "A4b", labels = "perm"),
    A5 = list(fit = "shipped", labels = "unstrat"),
    A6n6 = list(fit = "shipped", labels = "sub", n = 6L),
    A6n10 = list(fit = "shipped", labels = "sub", n = 10L),
    A6n20 = list(fit = "shipped", labels = "sub", n = 20L))

read_stored <- function(path) {
    x <- k347_read_tsv(path)
    x$perm <- as.integer(sub("^null-transcriptomics-", "", x$unit))
    x <- x[order(x$perm), , drop = FALSE]
    if (!identical(x$perm, 1:100)) stop362("the stored summary does not hold permutations 1 to 100")
    x
}

#' Component A from the stored top-20 lists: the genes with a BH discovery (rank at or below the permutation's n_bh_sig in the
#' stored top 20) in at least 5 of the 47 permutations 1 to 50 outside C.
derive_A <- function(stored) {
    appear <- unlist(lapply(SEL_PERMS, function(i) {
        r <- stored[stored$perm == i, , drop = FALSE]
        if (!is.finite(r$n_bh_sig) || r$n_bh_sig < 1L) return(character())
        genes <- strsplit(r$top20, ";", fixed = TRUE)[[1L]]
        genes[seq_len(min(r$n_bh_sig, length(genes)))]
    }))
    tab <- table(appear)
    tab <- tab[tab >= 5L]
    out <- as.integer(tab); names(out) <- names(tab)
    out[order(-out, names(out))]
}
