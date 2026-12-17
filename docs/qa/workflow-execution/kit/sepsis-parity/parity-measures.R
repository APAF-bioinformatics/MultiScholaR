# Sepsis parity (post hoc, descriptive): the measures of plan 6.1 and 6.2 and the matching of plan 5, as pure functions on vectors and
# data frames in memory. Nothing here reads or writes a file. Base R only (stats).
# Wording rule: these numbers are "compared with the published analysis (post hoc, descriptive)". No band is turned into a verdict.

PM <- list(alpha = 0.05, lfc = 1, cat_k = c(10L, 20L, 50L, 100L, 200L), min_features = 3L)

pm_bh <- function(p) stats::p.adjust(p, method = "BH")   # missing values are left out of the family size

#' The one significance function (plan 6.1): adjusted p below 0.05 and, with fc_rule, |log2 FC| above 1. Same function for both sides.
pm_call <- function(padj, lfc, fc_rule) {
    r <- !is.na(padj) & padj < PM$alpha
    if (fc_rule) r <- r & !is.na(lfc) & abs(lfc) > PM$lfc
    r
}

pm_wilson <- function(k, n, level = 0.95) {
    if (is.na(n) || n == 0) return(c(NA_real_, NA_real_))
    z <- stats::qnorm(1 - (1 - level) / 2); p <- k / n
    centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
    half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    c(max(0, centre - half), min(1, centre + half))
}
pm_exact <- function(k, n) if (is.na(n) || n == 0) c(NA_real_, NA_real_) else as.numeric(stats::binom.test(k, n)$conf.int)

#' Spearman with the Fisher z interval on n - 3 (nominal: features are correlated).
pm_spearman <- function(a, b) {
    ok <- is.finite(a) & is.finite(b); n <- sum(ok)
    if (n < 4L) return(c(n = n, rho = NA_real_, lo = NA_real_, hi = NA_real_))
    r <- suppressWarnings(stats::cor(a[ok], b[ok], method = "spearman"))
    if (is.na(r)) return(c(n = n, rho = NA_real_, lo = NA_real_, hi = NA_real_))
    z <- atanh(max(min(r, 1 - 1e-12), -1 + 1e-12)); h <- stats::qnorm(0.975) / sqrt(n - 3)
    c(n = n, rho = r, lo = tanh(z - h), hi = tanh(z + h))
}
#' The KIT-447 Q4 band, verbatim: at least 0.8 high, 0.5 to below 0.8 moderate, below 0.5 low.
pm_band <- function(rho) if (is.na(rho)) NA_character_ else if (rho >= 0.8) "high" else if (rho >= 0.5) "moderate" else "low"

#' Shift (ours - theirs): median, quartiles, median absolute difference.
pm_shift <- function(ours, theirs) {
    d <- (ours - theirs)[is.finite(ours) & is.finite(theirs)]
    if (!length(d)) return(c(median = NA_real_, q1 = NA_real_, q3 = NA_real_, mad_abs = NA_real_))
    q <- stats::quantile(d, c(0.25, 0.75), names = FALSE)
    c(median = stats::median(d), q1 = q[[1L]], q3 = q[[2L]], mad_abs = stats::median(abs(d)))
}
#' The robust slope of KIT-170 E1d: (median ours of the upper third - median ours of the lower third) / (the same of theirs); thirds by theirs.
pm_slope <- function(ours, theirs) {
    ok <- is.finite(ours) & is.finite(theirs); o <- ours[ok]; t <- theirs[ok]
    n <- length(o); m <- floor(n / 3)
    if (m < 1L) return(NA_real_)
    ord <- order(t, seq_along(t))
    lo <- ord[seq_len(m)]; hi <- ord[(n - m + 1L):n]
    den <- stats::median(t[hi]) - stats::median(t[lo])
    if (!is.finite(den) || den == 0) return(NA_real_)
    (stats::median(o[hi]) - stats::median(o[lo])) / den
}
pm_tied_share <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_real_ else mean(duplicated(x) | duplicated(x, fromLast = TRUE)) }

#' Concordance at the top: both orderings by the ordering value, ties by |log2 FC| (largest first), then by identifier;
#' the share of the first k of one list that is in the first k of the other; chance k / N.
pm_cat <- function(id, ord_a, lfc_a, ord_b, lfc_b, ks = PM$cat_k) {
    n <- length(id)
    ks <- ks[ks <= floor(n / 2)]
    if (!length(ks)) return(data.frame(k = integer(), cat = numeric(), chance = numeric()))
    oa <- id[order(ord_a, -abs(lfc_a), id)]; ob <- id[order(ord_b, -abs(lfc_b), id)]
    data.frame(k = ks, cat = vapply(ks, function(k) length(intersect(oa[seq_len(k)], ob[seq_len(k)])) / k, numeric(1)), chance = ks / n)
}

#' Overlap of two call vectors with directions; recovery is same-direction, the opposite-direction count is reported beside it.
pm_overlap <- function(co, ct, lo, lt) {
    both <- co & ct
    same <- both & sign(lo) == sign(lt)
    list(n = length(co), ours = sum(co), theirs = sum(ct), same = sum(same), opposite = sum(both & !same),
        ours_only = sum(co & !ct), theirs_only = sum(!co & ct), neither = sum(!co & !ct),
        union = sum(co | ct), both = sum(both))
}

#' Matching in passes. ko and kt are lists of key vectors (one per pass, ours and theirs), kinds names each pass. A key counts only where it is
#' present and unique on its own side and the row is not yet matched; a duplicated key excludes its rows (counted).
pm_match_keys <- function(ko, kt, kinds) {
    no <- length(ko[[1L]]); nt <- length(kt[[1L]])
    used_o <- rep(FALSE, no); used_t <- rep(FALSE, nt)
    dup_o <- rep(FALSE, no); dup_t <- rep(FALSE, nt)
    io <- integer(); it <- integer(); how <- character()
    for (p in seq_along(kinds)) {
        a <- ko[[p]]; b <- kt[[p]]
        da <- !is.na(a) & (duplicated(a) | duplicated(a, fromLast = TRUE))
        db <- !is.na(b) & (duplicated(b) | duplicated(b, fromLast = TRUE))
        dup_o <- dup_o | da; dup_t <- dup_t | db
        co <- which(!is.na(a) & !da & !used_o); ct <- which(!is.na(b) & !db & !used_t)
        mm <- match(a[co], b[ct]); sel <- !is.na(mm)
        io <- c(io, co[sel]); it <- c(it, ct[mm[sel]]); how <- c(how, rep(kinds[[p]], sum(sel)))
        used_o[co[sel]] <- TRUE; used_t[ct[mm[sel]]] <- TRUE
    }
    list(io = io, it = it, how = how, excluded_ours = sum(dup_o & !used_o), excluded_theirs = sum(dup_t & !used_t))
}

#' Orientation and scale of a public source against its public reference (plan 4). keep marks the features with a clear effect.
#' status: few (fewer than 30), reversed (share of same sign at most 5%), fail (below min_share, 95% unless the plan says otherwise; O-d uses 90%), scale (robust slope outside [0.5, 2]), pass.
pm_orient <- function(src, ref, keep, min_n = 30L, min_share = 0.95) {
    keep[is.na(keep)] <- FALSE
    ok <- keep & is.finite(src) & is.finite(ref)
    n <- sum(ok)
    if (n < min_n) return(list(n = n, share = NA_real_, slope = NA_real_, status = "few"))
    share <- mean(sign(src[ok]) == sign(ref[ok]))
    slope <- pm_slope(src[ok], ref[ok])
    status <- if (share <= 0.05) "reversed" else if (share < min_share) "fail" else if (is.na(slope) || slope < 0.5 || slope > 2) "scale" else "pass"
    list(n = n, share = share, slope = slope, status = status)
}

#' Group verdict by the KIT-170 rule. expected is "up" or "down"; lfc and sig for the quantified members.
pm_verdict <- function(lfc, sig, expected) {
    n <- length(lfc)
    if (n < PM$min_features) return("not_testable")
    want <- if (expected == "up") 1 else -1
    right <- mean(sign(lfc) == want); wrong <- mean(sign(lfc) == -want)
    in_dir <- mean(sig & sign(lfc) == want)
    if (right >= 2 / 3 && in_dir >= 0.5) "agree" else if (wrong >= 2 / 3) "disagree" else "mixed"
}

pm_name_key <- function(x) gsub("[[:space:]]+", "", tolower(as.character(x)))   # case and whitespace folding only (plan 5)
pm_strip_version <- function(x) sub("\\.[0-9]+$", "", as.character(x))
#' The first match of a pattern in each string; NA where there is none.
pm_extract <- function(x, pattern) {
    x <- as.character(x); x[is.na(x)] <- ""
    out <- rep(NA_character_, length(x))
    m <- regexpr(pattern, x)
    hit <- m > 0
    if (any(hit)) out[hit] <- regmatches(x, m)
    out
}
#' The first WP_ accession (with its version when it has one) of a protein group string; NA when it has none.
pm_first_wp <- function(x) pm_extract(x, "WP_[0-9]+(\\.[0-9]+)?")
#' HMDB identifier normalised to HMDB plus seven digits; NA when there is none.
pm_hmdb <- function(x) {
    id <- sub("^HMDB", "", pm_extract(x, "HMDB[0-9]+"))
    ifelse(is.na(id), NA_character_, paste0("HMDB", formatC(as.numeric(id), width = 7, flag = "0", format = "d")))
}
