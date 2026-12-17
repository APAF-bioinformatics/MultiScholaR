# KIT-434 evidence phase: data generators and the fits compared by the D1 simulation.
# Base R and limma only. Pre-registered in the ticket's run record before the first dispatch.

KIT434_G <- 1000L                       # features per data set
KIT434_GROUP_MULT <- c(0, 1, -1, 0.5)   # true group means of a differentially abundant feature, times 0.8 * injection SD
KIT434_DE_SHARES <- c(0, 0.1)           # arm 1: all features null; arm 2: 10 percent true effects
KIT434_THRESHOLDS <- c(0, 0.05, 0.10)   # candidate t

kit434_scenarios <- function() {
  grid <- expand.grid(rho = c(0, 0.05, 0.1, 0.3, 0.6), n_per_group = c(3L, 6L, 12L))
  neg <- expand.grid(rho = c(-0.2, -0.4), n_per_group = c(3L, 6L, 12L))
  sc <- rbind(
    data.frame(family = "exchangeable_positive", rho = grid$rho, n_per_group = grid$n_per_group, tau = NA_real_, sigma = NA_real_),
    data.frame(family = "exchangeable_negative", rho = neg$rho, n_per_group = neg$n_per_group, tau = NA_real_, sigma = NA_real_),
    data.frame(family = "tmt_like", rho = NA_real_, n_per_group = NA_integer_, tau = c(0.1, 0.3, 0.6), sigma = c(0.1, 0.3, 0.3)))
  sc$id <- ifelse(sc$family == "tmt_like", sprintf("tmt_tau%.1f_sig%.1f", sc$tau, sc$sigma),
    sprintf("%s_rho%+.2f_n%d", ifelse(sc$family == "exchangeable_positive", "exch", "neg"), sc$rho, sc$n_per_group))
  sc$miss <- 0; sc$drop_rep <- FALSE
  # D434-03 (a), coordinator choice 2026-12-16: the missing-value family (independent missing values at 20 percent;
  # one arm in which half of the units lose one replicate, so m is 2 or 3), averaged-observed against blocked.
  extra <- rbind(
    data.frame(family = "exchangeable_negative", rho = -0.4, n_per_group = 6L, tau = NA_real_, sigma = NA_real_, id = "neg_rho-0.40_n6_miss20", miss = 0.2, drop_rep = FALSE),
    data.frame(family = "tmt_like", rho = NA_real_, n_per_group = NA_integer_, tau = 0.1, sigma = 0.1, id = "tmt_tau0.1_sig0.1_miss20", miss = 0.2, drop_rep = FALSE),
    data.frame(family = "exchangeable_negative", rho = -0.4, n_per_group = 6L, tau = NA_real_, sigma = NA_real_, id = "neg_rho-0.40_n6_m23", miss = 0, drop_rep = TRUE))
  sc <- rbind(sc, extra[names(sc)])
  sc$index <- seq_len(nrow(sc))
  sc
}

# Three replicates per unit, four groups, exchangeable within-unit correlation rho, no other structure.
kit434_gen_exchangeable <- function(sc, de_share) {
  G <- KIT434_G; m <- 3L; ng <- 4L; U <- ng * sc$n_per_group
  group_u <- rep(seq_len(ng), each = sc$n_per_group)
  Sigma <- (1 - sc$rho) * diag(m) + sc$rho * matrix(1, m, m)
  L <- chol(Sigma)
  sd_f <- 0.5 * exp(stats::rnorm(G, 0, 0.4))
  Y <- matrix(0, G, U * m)
  for (u in seq_len(U)) Y[, (u - 1L) * m + seq_len(m)] <- matrix(stats::rnorm(G * m), G, m) %*% L
  Y <- Y * sd_f
  is_de <- logical(G); nde <- round(de_share * G)
  if (nde > 0) is_de[sample.int(G, nde)] <- TRUE
  group_s <- rep(group_u, each = m)
  Y <- Y + outer(sd_f * 0.8 * is_de, KIT434_GROUP_MULT)[, group_s]
  list(Y = Y, is_de = is_de, block = rep(seq_len(U), each = m), m = m,
    design = stats::model.matrix(~ 0 + factor(group_s, levels = seq_len(ng), labels = paste0("group", seq_len(ng)))),
    design_unit = stats::model.matrix(~ 0 + factor(group_u, levels = seq_len(ng), labels = paste0("group", seq_len(ng)))))
}

# The tmt_tech mechanism: 5 mixtures of 10 units, each unit measured once in each of the 3 runs of its mixture
# (150 injections); a unit effect, a mixture effect, a run effect with a per-feature SD that varies, noise; the
# run is not in the model, the mixture is. With the mixture term the residual run effects of one mixture sum to zero,
# so two injections of one unit have a negative covariance (-s^2/3) and the within-unit correlation falls below zero.
kit434_gen_tmt <- function(sc, de_share) {
  G <- KIT434_G; m <- 3L; nmix <- 5L; upm <- 10L; U <- nmix * upm
  mix_u <- rep(seq_len(nmix), each = upm)
  group_u <- rep(((seq_len(upm) - 1L) %% 4L) + 1L, nmix)
  s_f <- 0.5 * exp(stats::rnorm(G, 0, 0.8))
  unit_eff <- matrix(stats::rnorm(G * U), G, U) * sc$tau
  mix_eff <- matrix(stats::rnorm(G * nmix), G, nmix) * 0.5
  run_eff <- array(stats::rnorm(G * nmix * m), c(G, nmix, m)) * s_f
  Y <- matrix(0, G, U * m)
  for (u in seq_len(U)) for (j in seq_len(m))
    Y[, (u - 1L) * m + j] <- unit_eff[, u] + mix_eff[, mix_u[u]] + run_eff[, mix_u[u], j] + stats::rnorm(G) * sc$sigma
  sd_inj <- sqrt(sc$tau^2 + (2 / 3) * s_f^2 + sc$sigma^2)
  is_de <- logical(G); nde <- round(de_share * G)
  if (nde > 0) is_de[sample.int(G, nde)] <- TRUE
  group_s <- rep(group_u, each = m); mix_s <- rep(mix_u, each = m)
  Y <- Y + outer(sd_inj * 0.8 * is_de, KIT434_GROUP_MULT)[, group_s]
  gl <- function(x) factor(x, levels = seq_len(4L), labels = paste0("group", 1:4))
  list(Y = Y, is_de = is_de, block = rep(seq_len(U), each = m), m = m,
    design = stats::model.matrix(~ 0 + gl(group_s) + factor(mix_s)),
    design_unit = stats::model.matrix(~ 0 + gl(group_u) + factor(mix_u)))
}

kit434_contrast_matrix <- function(design) {
  cm <- matrix(0, ncol(design), 6L)
  pairs <- utils::combn(4L, 2L)
  for (k in seq_len(6L)) { cm[pairs[1L, k], k] <- 1; cm[pairs[2L, k], k] <- -1 }
  cm
}

kit434_pvalues <- function(fit, cm) limma::eBayes(limma::contrasts.fit(fit, cm))$p.value

kit434_measure <- function(P, is_de) {
  nul <- !is_de
  Q <- apply(P, 2L, stats::p.adjust, method = "BH")
  calls <- colSums(Q < 0.05, na.rm = TRUE); false <- colSums(Q[nul, , drop = FALSE] < 0.05, na.rm = TRUE)
  tp <- colSums(Q[is_de, , drop = FALSE] < 0.05, na.rm = TRUE)
  c(null_rate = mean(colMeans(P[nul, , drop = FALSE] < 0.05, na.rm = TRUE)),
    fdp = mean(ifelse(calls > 0, false / calls, 0)),
    power = if (any(is_de)) mean(tp / sum(is_de)) else NA_real_,
    calls = mean(calls), false_calls = mean(false))
}

# One data set: the consensus estimate, the unblocked fit (A), the blocked fit with the consensus (B), and the
# fit on the unit means (C, the observed replicates averaged per unit; the owner's B1, VAL-998). The rule fits are
# formed in the summary: C when the estimate is at or below t, else B (D434-01).
kit434_one_dataset <- function(sc, de_share, seed) {
  t0 <- proc.time()[["elapsed"]]
  set.seed(seed)
  d <- if (sc$family == "tmt_like") kit434_gen_tmt(sc, de_share) else kit434_gen_exchangeable(sc, de_share)
  if (isTRUE(sc$drop_rep)) {   # half of the units (every second one) lose their last replicate
    last <- vapply(split(seq_along(d$block), d$block), function(ix) ix[length(ix)], 1L)
    lose <- last[seq_along(last) %% 2L == 0L]
    keep <- setdiff(seq_along(d$block), lose)
    d$Y <- d$Y[, keep, drop = FALSE]; d$block <- d$block[keep]; d$design <- d$design[keep, , drop = FALSE]
  }
  if (sc$miss > 0) d$Y[matrix(stats::runif(length(d$Y)) < sc$miss, nrow(d$Y))] <- NA_real_
  cm <- kit434_contrast_matrix(d$design)
  cmu <- kit434_contrast_matrix(d$design_unit)
  A <- limma::lmFit(d$Y, d$design)
  est <- tryCatch(suppressWarnings(limma::duplicateCorrelation(d$Y, d$design, block = d$block)$consensus.correlation),
    error = function(e) NA_real_)
  mA <- kit434_measure(kit434_pvalues(A, cm), d$is_de)
  mB <- stats::setNames(rep(NA_real_, 5L), names(mA)); df_equal <- NA; df_maxdiff <- NA_real_
  if (is.finite(est)) {
    B <- limma::lmFit(d$Y, d$design, block = d$block, correlation = est)
    mB <- kit434_measure(kit434_pvalues(B, cm), d$is_de)
    df_maxdiff <- max(abs(A$df.residual - B$df.residual)); df_equal <- df_maxdiff < 1e-8
  }
  obs <- !is.na(d$Y)
  Yu <- t(rowsum(t(ifelse(obs, d$Y, 0)), d$block) / rowsum(t(obs) * 1, d$block))   # per-unit mean of the observed values
  Yu[!is.finite(Yu)] <- NA_real_                                                    # an all-missing unit stays missing
  C <- limma::lmFit(Yu[, order(as.integer(colnames(Yu))), drop = FALSE], d$design_unit)
  mC <- kit434_measure(kit434_pvalues(C, cmu), d$is_de)
  out <- data.frame(scenario = sc$id, family = sc$family, rho_true = sc$rho, de_share = de_share, seed = seed,
    n_blocks = length(unique(d$block)), n_obs = length(d$block), estimate = est, df_equal = df_equal, df_maxdiff = df_maxdiff,
    seconds = proc.time()[["elapsed"]] - t0)
  for (nm in names(mA)) { out[[paste0("A_", nm)]] <- mA[[nm]]; out[[paste0("B_", nm)]] <- mB[[nm]]; out[[paste0("C_", nm)]] <- mC[[nm]] }
  out
}
