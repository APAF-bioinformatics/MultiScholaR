#!/usr/bin/env Rscript
# KIT-303 R1-04: the deterministic quadrature of the moderated null rate (no random numbers), committed on the tree.
# Usage: Rscript docs/qa/workflow-execution/kit/kit-303/quad-k303.R <out dir>      (L-9: writes quad-check-<>.tsv, exit 1 on a failed check)
#        K303_QUAD_NO_MAIN=1 source("quad-k303.R")  loads the functions only (the scorer's P-3).
#
# Model (KIT-303 section 4). A null feature has sigma^2 ~ d0 s0^2 / chi^2(d0) (the generator's population prior: proteomics d0 = 4,
# s0^2 = 0.0625, sim-k210.R:159; lipidomics and metabolomics d0 = 10, scaled so that the median is 0.25, :160-161). After RUV the
# corrected residual sum of squares is sigma^2 chi^2(dp), dp = D - k; the test uses df dfu (D for the legacy test T0, dp for Ta1
# and Td) and s^2 = RSS / scale_den (D for T0 and Td, dp for Ta1). limma's prior (d0', s0'^2) is estimated by moments of
# log s^2 (fitFDist): z = log s^2 - digamma(dfu/2) + log(dfu/2); trigamma(d0'/2) = var(z) - trigamma(dfu/2);
# s0'^2 = exp(mean z + digamma(d0'/2) - log(d0'/2)). Here the population moments are used (no sampling). The moderated
# statistic is est / sqrt(s~^2) with s~^2 = (d0' s0'^2 + dfu s^2) / (d0' + dfu), referred to t(d0' + dfu); est ~ N(0, sigma^2).
# The null rate is the average over (sigma^2, RSS) on a deterministic quantile grid of 2 pnorm(-c sqrt(s~^2) / sigma).

if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a

fitted_prior303 <- function(dfu, dp, scale_den, d0pop, s0pop2) {
    mean_log_s2 <- log(d0pop * s0pop2) - (digamma(d0pop / 2) + log(2)) + (digamma(dp / 2) + log(2)) - log(scale_den)
    var_log_s2 <- trigamma(d0pop / 2) + trigamma(dp / 2)
    z_mean <- mean_log_s2 - digamma(dfu / 2) + log(dfu / 2)
    v <- var_log_s2 - trigamma(dfu / 2)
    if (v <= 0) return(list(d0 = Inf, s2 = exp(z_mean)))
    d0 <- 2 * limma::trigammaInverse(v)
    list(d0 = d0, s2 = exp(z_mean + digamma(d0 / 2) - log(d0 / 2)))
}
modrate303 <- function(D, dp, d0pop, s0pop2, dfu = D, scale_den = D, prior = NULL, grid = 600L, alpha = 0.05) {
    if (dp < 1) return(NA_real_)
    pr <- prior %||% fitted_prior303(dfu, dp, scale_den, d0pop, s0pop2)
    p <- (seq_len(grid) - 0.5) / grid
    sigma2 <- d0pop * s0pop2 / stats::qchisq(1 - p, d0pop)
    rss_over <- stats::qchisq(p, dp)
    S2 <- outer(sigma2, rss_over) / scale_den                  # s^2 on the grid (rows sigma^2, columns chi^2(dp) quantiles)
    if (is.finite(pr$d0)) {
        post <- (pr$d0 * pr$s2 + dfu * S2) / (pr$d0 + dfu)
        crit <- stats::qt(1 - alpha / 2, pr$d0 + dfu)
    } else {
        post <- matrix(pr$s2, nrow(S2), ncol(S2))
        crit <- stats::qnorm(1 - alpha / 2)
    }
    mean(2 * stats::pnorm(-crit * sqrt(post) / sqrt(sigma2)))
}
population303 <- function(omic) if (identical(omic, "prot")) list(d0 = 4, s0 = 4 * 0.25^2 / 4) else
    list(d0 = 10, s0 = 0.25 * stats::qchisq(0.5, 10) / 10)

if (!nzchar(Sys.getenv("K303_QUAD_NO_MAIN"))) {
    args <- commandArgs(TRUE)
    out <- if (length(args)) args[[1L]] else "k303-quad"
    dir.create(out, showWarnings = FALSE, recursive = TRUE)
    cases <- data.frame(cell = c("P0", "P1", "P2", "L2", "M2"), D = c(10, 6, 4, 10, 8), dp = c(8, 4, 2, 8, 6),
        omic = c("prot", "prot", "prot", "lipid", "metab"), expected = c(0.0808, 0.1155, 0.1949, 0.0806, 0.0917),
        stringsAsFactors = FALSE)
    cases$quad <- mapply(function(D, dp, omic) {
        pop <- population303(omic)
        modrate303(D, dp, pop$d0, pop$s0)
    }, cases$D, cases$dp, cases$omic)
    cases$diff <- cases$quad - cases$expected
    cases$pass <- abs(cases$diff) <= 0.001
    # the oracle's control (k = 0): near nominal
    cases$oracle_k0 <- mapply(function(D, omic) {
        pop <- population303(omic)
        modrate303(D, D, pop$d0, pop$s0)
    }, cases$D, cases$omic)
    # Ta1 (dfu = dp, scale_den = dp): predicted 0.05 by construction
    cases$Ta1 <- mapply(function(D, dp, omic) {
        pop <- population303(omic)
        modrate303(D, dp, pop$d0, pop$s0, dfu = dp, scale_den = dp)
    }, cases$D, cases$dp, cases$omic)
    cases$Td <- mapply(function(D, dp, omic) {
        pop <- population303(omic)
        modrate303(D, dp, pop$d0, pop$s0, dfu = dp, scale_den = D)
    }, cases$D, cases$dp, cases$omic)
    utils::write.table(cases, file.path(out, "quad-check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    print(cases)
    if (!all(cases$pass)) quit(status = 1L)
}
