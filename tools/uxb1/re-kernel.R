# Audit of the replicate estimate, part 1: the rule, sample order, an independent calculation, the fall-back. Made-up data.
suppressPackageStartupMessages(library(MultiScholaR)); options(width = 200, digits = 6)
ns <- asNamespace("MultiScholaR"); g <- function(n) get(n, ns)
rowsFn <- g("replicateCorrelationRows"); est <- g("estimateReplicateCorrelation")
quiet <- function(x) { v <- NULL; utils::capture.output(v <- suppressWarnings(suppressMessages(x))); v }
cat("limma", as.character(packageVersion("limma")), " threshold on spread/largest value:", 1e4 * .Machine$double.eps, "\n")
mk <- function(ng, nu, nr) { grp <- rep(paste0("G", seq_len(ng)), each = nu * nr); u <- rep(rep(seq_len(nu), each = nr), ng)
  d <- data.frame(Run = sprintf("s%03d", seq_along(grp)), group = grp, unit = paste(grp, u, sep = "_"), batch = rep(c("b1", "b2"), length.out = nu * nr * ng)[order(rep(seq_len(nr), nu * ng))],
    age = round(stats::runif(length(grp), 20, 80)), stringsAsFactors = FALSE); d$age <- ave(d$age, d$unit, FUN = function(v) v[1]); rownames(d) <- d$Run; d }
real <- function(d, n, mean, sd, sdu = 0.4, sde = 0.3) { u <- match(d$unit, unique(d$unit)); y <- mean + matrix(rnorm(n, 0, sd), n, nrow(d)) + matrix(rnorm(n * max(u), 0, sdu), n)[, u] + matrix(rnorm(n * nrow(d), 0, sde), n)
  dimnames(y) <- list(sprintf("F%05d", seq_len(n)), d$Run); y }
ratio <- function(y, X) { s <- suppressWarnings(limma::lmFit(y, X))$sigma; m <- suppressWarnings(apply(abs(y), 1, max, na.rm = TRUE)); s / m }
cat("\n==== A1. Real output of quantile normalisation: features that hold one rank in every sample, against all others ====\n")
set.seed(1); out <- list(); wrong <- 0
for (n in c(12, 100, 1000, 6000)) for (dd in list(c(2, 3, 2), c(3, 4, 3), c(4, 6, 4))) for (na in c(0, .1, .3)) for (sc in c("log2", "centred", "raw1e9", "tiny")) for (f in c("~ 0 + group", "~ 0 + group + batch", "~ group + age")) {
  d <- mk(dd[1], dd[2], dd[3]); d <- d[sample(nrow(d)), ]; y <- real(d, n, 23, 2.5)
  top <- max(y) + 3; y[1, ] <- top + rnorm(ncol(y), 0, .3) + 2; y[n, ] <- min(y) - 5 + rnorm(ncol(y), 0, .3)
  if (na > 0) { hole <- matrix(runif(length(y)) < na, n); hole[c(1, n), ] <- FALSE; hole[1, sample(ncol(y), 2)] <- TRUE; y[hole] <- NA }
  y <- switch(sc, log2 = y, centred = y - 23, raw1e9 = 2^(y + 5), tiny = 2^(y - 45))
  q <- limma::normalizeQuantiles(y); X <- model.matrix(as.formula(f), d); if (qr(X)$rank < ncol(X)) next
  r <- ratio(q, X); keep <- rowsFn(q, X); inv <- c(1, n); if (na > 0) inv <- c(1, n)
  # the truth by hand: the spread of the observed values of a feature, relative to its largest one
  hand <- apply(q, 1, function(v) { v <- v[is.finite(v)]; if (length(v) < 2) NA else diff(range(v)) / max(abs(v)) })
  truly <- which(!is.na(r) & hand < 1e-9)
  miss <- length(setdiff(truly, which(!keep))); extra <- length(setdiff(which(!keep), truly)); wrong <- wrong + miss + extra
  out[[length(out) + 1]] <- data.frame(n, S = nrow(d), na, sc, f, planted_const = all(inv %in% truly), n_const = length(truly), max_noise = max(c(r[truly], 0), na.rm = TRUE), min_real = min(r[setdiff(seq_len(n), truly)], na.rm = TRUE), miss, extra)
}
o <- do.call(rbind, out); cat(nrow(o), "data sets; features judged wrongly:", wrong, "\n"); print(aggregate(cbind(max_noise, planted_const = !planted_const, miss, extra) ~ sc + na, o, max)); print(aggregate(min_real ~ sc + na, o, min))
cat("largest rounding spread", format(max(o$max_noise)), " smallest real spread", format(min(o$min_real)), " threshold 2.2e-12\n")
bad <- o[o$miss + o$extra > 0, ]; if (nrow(bad)) print(head(bad, 20))
cat("\n==== A2. Constructed features ====\n"); set.seed(2); d <- mk(2, 4, 2); X <- model.matrix(~ 0 + group, d); N <- nrow(d); e <- .Machine$double.eps
for (base in c(23, 1e-3, 1e9, 1e12)) { row <- function(v) { m <- matrix(v, 1, dimnames = list("a", d$Run)); c(left_out = !unname(rowsFn(m, X)), ratio = unname(ratio(m, X))) }
  z <- as.vector(scale(rnorm(N))); cat("\nvalue", base, "\n")
  tab <- rbind("exactly the same" = row(rep(base, N)), "rounding +-3 eps" = row(base * (1 + e * sample(-3:3, N, TRUE))), "sum in another order (10,000 terms)" = row(vapply(1:N, function(i) { v <- withr::with_seed(9, runif(1e4)) ; sum(v[sample(1e4)]) / sum(v) * base }, 0)),
    "noise of (a+v)-a, a = 1e3 v" = row((base * 1e3 * (1:N) + base) - base * 1e3 * (1:N)), "noise of (a+v)-a, a = 1e5 v" = row((base * 1e5 * (1:N) + base) - base * 1e5 * (1:N)))
  for (k in c(1e-3, 1e-6, 1e-9, 1e-10, 1e-11, 5e-12, 2e-12, 1e-12)) tab <- rbind(tab, row(base * (1 + k * z))) ; rownames(tab)[6:13] <- paste("real variation, relative SD", c(1e-3, 1e-6, 1e-9, 1e-10, 1e-11, 5e-12, 2e-12, 1e-12)); print(tab) }
cat("\nmissing values, one group, few degrees of freedom (value 23, SD 0.01 when varying)\n"); one <- function(v) { m <- matrix(v, 1, dimnames = list("a", d$Run)); c(left_out = !unname(rowsFn(m, X)), ratio = unname(ratio(m, X)), df = unname(suppressWarnings(limma::lmFit(m, X))$df.residual)) }
set.seed(3); w <- 23 + rnorm(N, 0, .01); cst <- rep(23.4, N); grp1 <- d$group == "G1"; at <- function(v, i) { v[-i] <- NA; v }
print(rbind("varying, seen in one group only" = one(at(w, which(grp1))), "constant, seen in one group only" = one(at(cst, which(grp1))), "varying, 3 values (1 df)" = one(at(w, c(1, 2, 9))), "constant, 3 values (1 df)" = one(at(cst, c(1, 2, 9))), "2 values, one per group (0 df)" = one(at(w, c(1, 9))), "1 value" = one(at(w, 1)), "no value" = one(rep(NA_real_, N)),
  "zero everywhere" = one(rep(0, N)), "one sample differs by 0.01" = one(replace(cst, 5, 23.41)), "group difference only" = one(ifelse(grp1, 20.1, 22.3)), "values with 2 decimals, 3 values alike" = one(at(rep(21.35, N), c(1, 2, 3))), "one -Inf" = one(replace(cst, 5, -Inf))))
cat("\n==== B. Sample order at the fit functions, 20 orders each; made-up data after quantile normalisation ====\n")
fits <- list(prot = function(y, d) quiet(g("fitProtDaBaseModel")(y, model.matrix(~ 0 + group, d), d, colnames(y), technical_replicate_id = "unit")),
  lipid = function(y, d) quiet(g("fitLipidDaAssayModel")(y, d, "~ 0 + group", "Run", "group", "unit")), metab = function(y, d) quiet(g("fitMetabDaAssayModel")(y, d, "~ 0 + group", "Run", "group", "unit")))
tests <- list(prot = function(y, d) quiet(runTestsContrasts(y, "groupG2-groupG1", d, "~ 0 + group", treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, technical_replicate_id = "unit"))$results[[1]],
  lipid = function(y, d) quiet(runTestsContrastsLipidDA(y, "groupG2-groupG1", d, "~ 0 + group", treat_lfc_cutoff = 0, group_id = "group", technical_replicate_id = "unit"))$results[[1]],
  metab = function(y, d) quiet(runTestsContrastsMetabDA(y, "groupG2-groupG1", d, "~ 0 + group", treat_lfc_cutoff = 0, group_id = "group", technical_replicate_id = "unit"))$results[[1]])
# my own calculation: the constant features by the range within each group, limma called directly
own <- function(y, d) { X <- model.matrix(~ 0 + group, d); within <- apply(y, 1, function(v) max(tapply(v, d$group, function(w) { w <- w[!is.na(w)]; if (length(w) < 2) 0 else diff(range(w)) }), na.rm = TRUE)); n2 <- apply(y, 1, function(v) any(table(d$group[!is.na(v)]) > 1))
  use <- !(within <= 1e-9 * apply(abs(y), 1, max, na.rm = TRUE) & n2); dc <- suppressWarnings(limma::duplicateCorrelation(y[use, ], X, block = d$unit)); rho <- dc$consensus.correlation
  if (rho > 0.05) f <- limma::lmFit(y, X, block = d$unit, correlation = rho) else { u <- unique(d$unit); m <- sapply(u, function(k) rowMeans(y[, d$unit == k, drop = FALSE], na.rm = TRUE)); m[is.nan(m)] <- NA; du <- d[match(u, d$unit), ]; f <- limma::lmFit(m, model.matrix(~ 0 + group, du)) }
  colnames(f$coefficients) <- colnames(f$coefficients); cf <- limma::contrasts.fit(f, limma::makeContrasts(contrasts = "groupG2-groupG1", levels = colnames(X))); eb <- limma::eBayes(cf, trend = TRUE, robust = TRUE); t0 <- limma::treat(eb, lfc = 0, trend = TRUE, robust = TRUE)
  p <- limma::topTreat(t0, coef = 1, n = Inf, sort.by = "none"); list(rho = rho, p = setNames(p$P.Value, rownames(p)), lfc = setNames(p$logFC, rownames(p)), left = sum(!use)) }
pcol <- function(t) t[[intersect(c("raw_pvalue", "P.Value"), names(t))[1]]]; qcols <- function(t) intersect(c("fdr_qvalue", "fdr_value_bh_adjustment", "q.value", "adj.P.Val"), names(t))
res <- list(); set.seed(4)
for (na in c(0, .2)) for (scen in c("replicates alike", "replicates not alike")) for (seed in 1:4) { d <- mk(2, 4, 2); y <- real(d, 300, 23, 2.5, if (scen == "replicates alike") .5 else 0, .35); y[1, ] <- max(y) + 3 + rnorm(16, 0, .2); y[2, ] <- min(y) - 3 + rnorm(16, 0, .2)
  if (na > 0) { h <- matrix(runif(length(y)) < na, nrow(y)); h[1:2, ] <- FALSE; y[h] <- NA; y <- y[rowSums(!is.na(y[, d$group == "G1"])) > 1 & rowSums(!is.na(y[, d$group == "G2"])) > 1, ] }
  perms <- c(list(1:16), lapply(1:20, function(i) sample(16)))
  o0 <- own(limma::normalizeQuantiles(y), d)
  for (omic in names(fits)) { runs <- lapply(perms, function(p) { q <- limma::normalizeQuantiles(y[, p]); dp <- d[p, ]; f <- fits[[omic]](q, dp); t <- tests[[omic]](q, dp); t <- t[order(rownames(t)), ]; list(rho = f$consensus_correlation %||% NA, avg = isTRUE(f$replicate_averaging$replicates_averaged), left = f$replicate_averaging$n_invariant_left_out %||% 0L, t = t) })
    old <- withr::with_options(list(MultiScholaR.replicate_estimate_rule = "all_features"), lapply(perms, function(p) { q <- limma::normalizeQuantiles(y[, p]); t <- tests[[omic]](q, d[p, ]); list(rho = quiet(limma::duplicateCorrelation(q, model.matrix(~ 0 + group, d[p, ]), block = d$unit[p]))$consensus.correlation, t = t[order(rownames(t)), ]) }))
    rel <- function(L, f) max(sapply(L[-1], function(r) max(abs(f(r$t) - f(L[[1]]$t)) / pmax(abs(f(L[[1]]$t)), 1e-12), na.rm = TRUE)))
    qn <- qcols(runs[[1]]$t); ids <- rownames(runs[[1]]$t)
    res[[length(res) + 1]] <- data.frame(omic, na, scen, seed, left = paste(unique(sapply(runs, `[[`, "left")), collapse = "/"), rho = runs[[1]]$rho, d_rho = diff(range(sapply(runs, `[[`, "rho"))), d_p = rel(runs, pcol), d_q = max(sapply(qn, function(k) rel(runs, function(t) t[[k]]))), d_lfc = max(sapply(runs[-1], function(r) max(abs(r$t$logFC - runs[[1]]$t$logFC), na.rm = TRUE))),
      avg = paste(unique(sapply(runs, `[[`, "avg")), collapse = "/"), old_d_rho = diff(range(sapply(old, `[[`, "rho"))), old_d_p = rel(old, pcol), own_rho = abs(runs[[1]]$rho - o0$rho), own_p = max(abs(pcol(runs[[1]]$t) - o0$p[ids]) / pmax(o0$p[ids], 1e-12), na.rm = TRUE), own_lfc = max(abs(runs[[1]]$t$logFC - o0$lfc[ids]), na.rm = TRUE), own_left = o0$left) } }
r <- do.call(rbind, res); cat("columns of a result table:", paste(names(runs[[1]]$t), collapse = ", "), "\n"); print(r, row.names = FALSE)
cat("\n==== B2. limma's own estimate and sample order where nothing is constant (many missing values, small designs) ====\n"); set.seed(5)
chk <- do.call(rbind, lapply(1:60, function(i) { dd <- list(c(2, 3, 2), c(2, 4, 2), c(3, 3, 3))[[1 + i %% 3]]; d <- mk(dd[1], dd[2], dd[3]); y <- real(d, 150, 23, 2.5, runif(1, 0, .5), .3); y[matrix(runif(length(y)) < sample(c(.2, .4, .6), 1), nrow(y))] <- NA; y <- y[rowSums(!is.na(y)) > 1, ]
  v <- sapply(c(list(seq_len(nrow(d))), lapply(1:20, function(j) sample(nrow(d)))), function(p) quiet(est(y[, p], model.matrix(~ 0 + group, d[p, ]), d$unit[p]))$consensus.correlation); data.frame(i, S = nrow(d), rho = v[1], spread = diff(range(v)), sides = length(unique(v <= .05))) }))
print(summary(chk$spread)); print(chk[chk$spread > 1e-7, ]); cat("data sets whose averaging decision changes with the order:", sum(chk$sides > 1), "\n")
cat("\n==== D. The fall-back to all features ====\n"); set.seed(6)
fall <- function(label, y, d) { X <- function(p) model.matrix(~ 0 + group, d[p, ]); keep <- rowsFn(y, X(seq_len(nrow(d)))); cat("\n--", label, ": features", nrow(y), "varying", sum(keep), "\n")
  perms <- c(list(seq_len(nrow(d))), lapply(1:20, function(i) sample(nrow(d))))
  r <- lapply(perms, function(p) tryCatch({ f <- fits$metab(y[, p], d[p, ]); t <- tests$metab(y[, p], d[p, ]); t <- t[order(rownames(t)), ]; list(rho = f$replicate_averaging$consensus_correlation, avg = f$replicate_averaging$replicates_averaged, left = f$replicate_averaging$n_invariant_left_out %||% 0L, p = pcol(t), lfc = t$logFC, sig = sum(t$significant %in% c("Up", "Down")), text = g("daReplicateLeftOutText")(f$replicate_averaging)) }, error = function(e) list(err = paste(class(e)[1], substr(conditionMessage(e), 1, 160)))))
  errs <- unlist(lapply(r, `[[`, "err")); cat("orders that stop:", length(errs), "of 21\n"); if (length(errs)) print(table(errs)); ok <- Filter(function(z) is.null(z$err), r)
  if (length(ok)) { cat("estimate over the orders:", format(range(sapply(ok, `[[`, "rho")), digits = 4), " averaged:", paste(names(table(sapply(ok, `[[`, "avg"))), table(sapply(ok, `[[`, "avg")), collapse = ", "), " left out in the record:", paste(unique(sapply(ok, `[[`, "left")), collapse = "/"), " text: '", unique(sapply(ok, `[[`, "text")), "'\n")
    P <- sapply(ok, `[[`, "p"); print(data.frame(feature = sort(rownames(y)), varying = keep[order(rownames(y))], p_min = apply(P, 1, min), p_max = apply(P, 1, max), lfc_max = apply(abs(sapply(ok, `[[`, "lfc")), 1, max))[seq_len(min(8, nrow(y))), ], row.names = FALSE) } ; invisible(NULL) }
d <- mk(2, 4, 2); y <- real(d, 6, 0, 0, .3, .2) + seq(12, 32, length.out = 6); q <- limma::normalizeQuantiles(y); fall("six metabolites, always in the same rank order, Quantile", q, d)
y2 <- y; y2[3, c(1, 9)] <- y2[4, c(1, 9)] + 1; fall("six metabolites, two change ranks in two samples, Quantile", limma::normalizeQuantiles(y2), d)
y3 <- rbind(q, real(d, 2, 20, 1)); rownames(y3) <- paste0("F", 1:8); y3[7:8, -c(1, 9)] <- NA; fall("six constant, two varying seen in two samples only", y3, d)
y4 <- y3; y4[7, ] <- NA; y4[7, c(1, 2, 9, 10)] <- c(20, 20.4, 21, 21.2); y4[8, ] <- NA; y4[8, c(1, 3, 9, 11)] <- c(20, 20.5, 21, 21.1); fall("six constant, two varying seen in four samples only", y4, d)
y5 <- rbind(q[1:2, ], real(d, 1, 20, 1)); rownames(y5) <- paste0("F", 1:3); fall("two constant, one varying in every sample", y5, d)
cat("\nDONE kernel\n")
