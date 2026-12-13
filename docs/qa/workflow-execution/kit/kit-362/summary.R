# KIT-362 decision tables from the arm tables the runs wrote (base R only; no refit).
# Rscript summary.R --in <dir1:dir2:...> --out <dir>      (the first directory holding an arm's files wins; later ones are ignored)
# Readings are the ticket's rules, as written; nothing here changes a rule. The note is written from these tables.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "common.R"))
a <- k347_args()
dirs <- strsplit(a[["in"]], ":", fixed = TRUE)[[1L]]
dir.create(a$out, recursive = TRUE, showWarnings = FALSE)
wr <- function(x, name) k347_write_tsv(x, file.path(a$out, name))
find1 <- function(pattern) { for (d in dirs) { f <- list.files(d, pattern = pattern, recursive = TRUE, full.names = TRUE); if (length(f)) return(f[[1L]]) }; NA_character_ }
read1 <- function(pattern) { f <- find1(pattern); if (is.na(f)) NULL else k347_read_tsv(f) }
get_arm <- function(id) {
    p <- read1(paste0("^arm-", id, "-perm\\.tsv$"))
    if (is.null(p)) return(NULL)
    list(perm = p, gene = read1(paste0("^arm-", id, "-gene\\.tsv$")), calls = read1(paste0("^arm-", id, "-calls\\.tsv$")))
}
ids <- c("shipped", "wilcoxon", "A1", "A2", "A3", "A4a", "A4b", "A5", "A6n6", "A6n10", "A6n20", "wilcoxon_unstrat")
arms <- setNames(lapply(ids, get_arm), ids)
arms <- arms[!vapply(arms, is.null, NA)]
cat("arms found:", paste(names(arms), collapse = ", "), "\n")
static <- read1("^stage1-gene-static\\.tsv$")
dec_rows <- list()
dec <- function(h, element, value, rule, met = NA, note = "") dec_rows[[length(dec_rows) + 1L]] <<- data.frame(hypothesis = h, element = element,
    value = as.character(value), rule = rule, met = met, note = note, stringsAsFactors = FALSE)
fmt <- function(x, d = 4) format(round(x, d), nsmall = 0)

# --- per arm: gate, shares, component metrics -------------------------------------------------------------------------------
A_names <- names(A_EXPECTED)
arm_table <- do.call(rbind, lapply(names(arms), function(id) {
    x <- arms[[id]]; p <- x$perm; okp <- p[p$status == "ok", , drop = FALSE]
    rd <- okp[okp$perm %in% READ_PERMS, , drop = FALSE]
    g <- x$gene; nonA <- g[!g$gene %in% A_names & g$n_tested_read > 0L, , drop = FALSE]
    calls <- x$calls
    a_calls <- sum(calls$perm %in% READ_PERMS & calls$gene %in% A_names)
    data.frame(arm = id, n_perm = nrow(p), n_ok = nrow(okp), n_error = nrow(p) - nrow(okp), gate_count = sum(okp$n_bh_sig > 0), gate_G_pass = sum(okp$n_bh_sig > 0) <= GATE_MAX,
        total_calls = sum(okp$n_bh_sig), median_calls = stats::median(okp$n_bh_sig), max_calls = max(okp$n_bh_sig), mean_share_p05 = mean(okp$share_p05), median_share_p05 = stats::median(okp$share_p05),
        n_read = nrow(rd), A_calls_read = a_calls, A_rate_read = if (nrow(rd)) a_calls / (nrow(rd) * length(A_names)) else NA,
        S_nonA_p05_read = if (nrow(rd)) mean(rd$share05_nonA) else NA,
        frac_genes_above_005_read = if (nrow(nonA)) mean(nonA$rej05_read / nonA$n_tested_read > 0.05) else NA,
        rej05_gene_rate_quantiles_read = if (nrow(nonA)) paste(round(stats::quantile(nonA$rej05_read / nonA$n_tested_read, c(0.5, 0.9, 0.99), names = FALSE), 3), collapse = "/") else NA,
        secs_mean = mean(okp$secs), stringsAsFactors = FALSE)
}))
wr(arm_table, "arms.tsv")
sh <- arms$shipped; wi <- arms$wilcoxon
shipped_ok <- !is.null(sh)

# --- gap to the Wilcoxon reference and closure, with a paired bootstrap over the reading permutations (description) -------------
S_vec <- function(id) { p <- arms[[id]]$perm; p <- p[p$status == "ok" & p$perm %in% READ_PERMS, ]; setNames(p$share05_nonA, as.character(p$perm)) }
gap <- NULL; g_readable <- FALSE; t3b <- FALSE
if (!is.null(wi)) t3b <- !arm_table$gate_G_pass[arm_table$arm == "wilcoxon"]
if (shipped_ok && !is.null(wi)) {
    sS <- S_vec("shipped"); sW <- S_vec("wilcoxon")
    if (length(sS) == length(READ_PERMS) && identical(names(sS), names(sW))) {
        g <- mean(sS) - mean(sW)
        g_readable <- g >= 0.005 && !t3b
        set.seed(362L)
        B <- 2000L; idx <- replicate(B, sample.int(length(sS), replace = TRUE))
        gb <- apply(idx, 2L, function(i) mean(sS[i]) - mean(sW[i]))
        ci <- function(v) paste(round(stats::quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE), 4), collapse = " to ")
        gap <- data.frame(arm = "gap g = S(shipped) - S(wilcoxon)", S = mean(sS), closure = NA, interval_95 = ci(gb), share_reps_g_positive = mean(gb > 0), stringsAsFactors = FALSE)
        for (id in intersect(c("A1", "A2", "A3", "A4a", "A4b", "A5", "wilcoxon_unstrat"), names(arms))) {
            sX <- S_vec(id)
            if (!identical(names(sX), names(sS))) { gap <- rbind(gap, data.frame(arm = id, S = NA, closure = NA, interval_95 = "reading set incomplete", share_reps_g_positive = NA)); next }
            cl <- (mean(sS) - mean(sX)) / g
            clb <- apply(idx, 2L, function(i) { gg <- mean(sS[i]) - mean(sW[i]); if (gg > 0) (mean(sS[i]) - mean(sX[i])) / gg else NA })
            gap <- rbind(gap, data.frame(arm = id, S = mean(sX), closure = cl, interval_95 = ci(clb), share_reps_g_positive = mean(!is.na(clb)), stringsAsFactors = FALSE))
        }
        wr(gap, "gap-closure.tsv")
        dec("H2/H3", "gap g (shipped minus Wilcoxon, B metric, 48 reading permutations)", fmt(g), "readable only if g >= 0.005 and the rank test passes gate G", g_readable,
            paste("paired bootstrap 95%:", ci(gb), if (t3b) "; T3b: the Wilcoxon reference is contaminated, H2 and H3 are not read" else ""))
    }
}
closure <- function(id) if (is.null(gap)) NA_real_ else { v <- gap$closure[gap$arm == id]; if (length(v)) v else NA_real_ }

# --- H1 ------------------------------------------------------------------------------------------------------------------------
h1_i <- NA; h1_ii <- NA; h1_iii <- NA
if (!is.null(static)) {
    Ag <- static[static$isA, ]; nA <- static[!static$isA, ]
    ref <- vapply(Ag$decile, function(dc) stats::median(nA$max_share[nA$decile == dc]), 0)
    ratio <- stats::median(Ag$max_share) / stats::median(ref)
    h1_i <- ratio >= 2
    dec("H1", "(i) median largest single-sample share, A genes vs non-A genes of the same mean-logCPM decile", fmt(ratio, 3), "ratio >= 2", h1_i,
        paste("A median", fmt(stats::median(Ag$max_share), 4), "; matched non-A median", fmt(stats::median(ref), 4), "; A genes", nrow(Ag)))
}
h1ii <- read1("^stage1-h1ii\\.tsv$")
if (!is.null(h1ii)) {
    h <- h1ii[h1ii$perm %in% READ_PERMS & !h1ii$perm %in% C_PERMS, ]
    h1_ii <- if (nrow(h)) mean(h$follows) >= 0.9 else NA
    dec("H1", "(ii) share of BH calls on A genes (reading permutations, outside C) whose fold-change sign follows the group holding the gene's largest sample",
        if (nrow(h)) paste0(fmt(mean(h$follows), 3), " (", sum(h$follows), " of ", nrow(h), ")") else "no calls", "at least 90%", h1_ii,
        paste("all 100 permutations:", sum(h1ii$follows), "of", nrow(h1ii)))
}
if (!is.null(arms$A3) && shipped_ok) {
    ra3 <- arm_table$A_rate_read[arm_table$arm == "A3"]; rsh <- arm_table$A_rate_read[arm_table$arm == "shipped"]
    h1_iii <- if (is.finite(rsh) && rsh > 0) ra3 <= 0.25 * rsh else NA
    dec("H1", "(iii) A-gene call rate under A3 against the shipped arm (reading permutations)", paste0(fmt(ra3, 5), " vs ", fmt(rsh, 5), " (ratio ", fmt(ra3 / rsh, 3), ")"), "at most 25%", h1_iii,
        paste("A3 gate count", arm_table$gate_count[arm_table$arm == "A3"], "of 100 (reported, not part of H1)"))
} else dec("H1", "(iii) A3", "A3 not available or not run", "at most 25%", NA, "H1 is reported on (i) and (ii) only and is not established")
dec("H1", "H1 holds for component A", if (isTRUE(h1_i) && isTRUE(h1_ii) && isTRUE(h1_iii)) "yes" else if (is.na(h1_iii)) "not established (A3 unavailable)" else "no",
    "(i), (ii) and (iii) all hold", isTRUE(h1_i) && isTRUE(h1_ii) && isTRUE(h1_iii))

# --- H2 / H3 ---------------------------------------------------------------------------------------------------------------
if (shipped_ok) {
    dec("H2", "(i) descriptive: mean raw p < 0.05 share, shipped, reading permutations (all genes, A not removed)", fmt(mean(sh$perm$share_p05[sh$perm$perm %in% READ_PERMS]), 4), "no threshold", NA)
    dec("H2", "(i) descriptive: fraction of non-A genes with a rejection rate above 0.05 (shipped; Wilcoxon)", paste(fmt(arm_table$frac_genes_above_005_read[arm_table$arm == "shipped"], 3),
        if (!is.null(wi)) fmt(arm_table$frac_genes_above_005_read[arm_table$arm == "wilcoxon"], 3) else "NA", sep = "; "), "no threshold", NA)
}
if (g_readable) {
    c4 <- c(A4a = closure("A4a"), A4b = closure("A4b")); c1 <- closure("A1"); c2 <- closure("A2")
    ii <- any(c4 >= 0.5, na.rm = TRUE)
    iii <- (is.na(c1) || c1 < 0.25) && (is.na(c2) || c2 < 0.25) && !(is.na(c1) && is.na(c2))
    dec("H2", "(ii) A4a or A4b closure of g", paste(names(c4), fmt(c4, 3), collapse = "; "), "at least 0.5 (one of them)", ii)
    dec("H2", "(iii) A1 and A2 closure of g", paste("A1", fmt(c1, 3), "A2", fmt(c2, 3)), "each below 0.25 (A2 unavailable: A1 alone)", iii)
    dec("H2", "H2 holds", if (ii && iii) "yes" else "no", "g readable and (ii) and (iii)", ii && iii)
    for (id in c("A1", "A2")) if (id %in% names(arms)) {
        gc <- arm_table$gate_count[arm_table$arm == id]; cl <- closure(id)
        dec("H3", paste(id, "gate count and closure"), paste("gate", gc, "of 100; closure", fmt(cl, 3)), "gate at most 11 and closure at least 0.5", gc <= GATE_MAX && isTRUE(cl >= 0.5))
    }
} else {
    dec("H2", "H2 (ii)/(iii)", "not readable", "g >= 0.005 and the rank test passes gate G", NA, "no measurable gap to close (or the rank test failed)")
    for (id in c("A1", "A2")) if (id %in% names(arms)) dec("H3", paste(id, "gate count (reported; the rate clause is not readable)"), paste(arm_table$gate_count[arm_table$arm == id], "of 100"),
        "gate at most 11 and closure at least 0.5", NA, "H3 is not established when g is not readable")
}

# --- H4 --------------------------------------------------------------------------------------------------------------------------
if (shipped_ok && !is.null(static) && !is.null(sh$calls)) {
    cl <- sh$calls[!sh$calls$perm %in% C_PERMS, ]
    dc <- static$decile[match(cl$gene, static$gene)]
    low <- dc <= 2
    isA <- cl$gene %in% A_names
    h4 <- mean(low, na.rm = TRUE) >= 0.4
    dec("H4", "share of the shipped arm's BH calls outside C in the lowest two mean-logCPM deciles", paste0(fmt(mean(low, na.rm = TRUE), 3), " (", sum(low, na.rm = TRUE), " of ", length(low), " calls)"), "at least 40%", h4,
        paste("calls outside C:", length(low), "(the stored n_bh_sig total outside C is 627); on A genes:", fmt(mean(low[isA], na.rm = TRUE), 3), "(", sum(isA), "calls ); on other genes:", fmt(mean(low[!isA], na.rm = TRUE), 3), "(", sum(!isA), "calls )"))
}

# --- H5 --------------------------------------------------------------------------------------------------------------------------
if (!is.null(arms$A5) && shipped_ok) {
    a5 <- arm_table$gate_count[arm_table$arm == "A5"]; sg <- arm_table$gate_count[arm_table$arm == "shipped"]
    dec("H5", "A5 (unstratified permutation) and the shipped arm (within-sex) gate counts", paste("A5", a5, "of 100; shipped", sg, "of 100"), "A5 at most 11 while the shipped arm exceeds 11", a5 <= GATE_MAX && sg > GATE_MAX)
}
if (!is.null(arms$wilcoxon_unstrat)) dec("H5", "T3b follow-up: rank test under unstratified permutations", paste(arm_table$gate_count[arm_table$arm == "wilcoxon_unstrat"], "of 100"), "gate at most 11", arm_table$gate_G_pass[arm_table$arm == "wilcoxon_unstrat"])

# --- H6 --------------------------------------------------------------------------------------------------------------------------
h6 <- read1("^stage1-h6\\.tsv$")
if (!is.null(h6)) {
    thr <- sort(h6$departure, decreasing = TRUE)[20L]
    inset <- h6$departure >= thr
    K <- sum(inset); k <- sum(inset & h6$in_C)
    h6_holds <- k >= 4L
    dec("H6", "C permutations among the largest departures from chance agreement (set of the 20 largest, ties included)", paste0(k, " of 5 in a set of ", K, " (threshold departure ", thr, ")"), "at least 4 of 5", h6_holds,
        paste0("hypergeometric chance of 4 or more of 5 at the realised size ", K, ": ", signif(stats::phyper(3L, K, 100L - K, 5L, lower.tail = FALSE), 3), " (0.0054 applies to exactly 20); departures of C: ",
            paste(h6$departure[h6$in_C], collapse = ","), "; Spearman(departure, stored n_bh_sig) = ", round(stats::cor(h6$departure, h6$n_bh_sig_stored, method = "spearman"), 3), " (descriptive)"))
}
dec("H7", "RSEM expected counts rounded to integers", "not examined", "not testable with this deposit", NA)
dec("ALL", "A6 (descriptive): gate counts at 6, 10 and 20 per group", paste(vapply(c("A6n6", "A6n10", "A6n20"), function(i) if (i %in% names(arms)) paste0(i, "=", arm_table$gate_count[arm_table$arm == i], "/", arm_table$n_ok[arm_table$arm == i]) else paste0(i, "=NA"), ""), collapse = "; "),
    "counts only, no verdict", NA)
decision <- do.call(rbind, dec_rows)
wr(decision, "decision.tsv")
held <- (decision$element %in% c("H1 holds for component A", "H2 holds") | decision$hypothesis %in% c("H3", "H4", "H6") |
    (decision$hypothesis == "H5" & !grepl("T3b follow-up", decision$element, fixed = TRUE))) & decision$met %in% TRUE
chk <- read1("^check-result\\.tsv$")
outcome <- if (!is.null(chk) && !isTRUE(as.logical(chk$value[chk$item == "reproduced_all_100"]))) "T3a (reproduction failed)" else if (t3b) "T3b (rank test failed gate G)" else if (any(held)) "T1 (a hypothesis holds under its rule)" else "T2 (no hypothesis meets its rule), unless T4"
wr(data.frame(item = "outcome suggested by the rules (the note decides)", value = outcome), "outcome.tsv")
print(arm_table); print(decision)
cat("outcome:", outcome, "\n")
