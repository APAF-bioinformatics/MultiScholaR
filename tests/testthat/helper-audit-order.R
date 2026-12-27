# Audit probe: why the proteomics DA depends on the order of the sample columns. Synthetic data only.
aoSeen <- new.env(parent = emptyenv())
aoSay <- function(...) aoSeen$out <- c(aoSeen$out, paste0("AUD ", sprintf(...)))
aoFlush <- function() { cat(paste0("\n", aoSeen$out, collapse = ""), "\n"); aoSeen$out <- NULL }
aoBorrow <- function(file) {
    env <- new.env(parent = parent.frame())
    for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
    env
}
# Residual SD of each row in units of the rounding error of its own values.
aoUnits <- function(X, design) { f <- limma::lmFit(X, design); f$sigma / (.Machine$double.eps * apply(abs(X), 1, max, na.rm = TRUE)) }
aoFlat <- function(X, design, limit = 1e6) { u <- aoUnits(X, design); which(is.finite(u) & u <= limit) }
aoCor <- function(X, design, block, drop = FALSE) {
    if (drop) { at <- aoFlat(X, design); if (length(at)) X <- X[-at, , drop = FALSE] }
    suppressWarnings(limma::duplicateCorrelation(X, design, block = block))
}
aoFit <- function(X, design, block, rho) suppressWarnings(limma::eBayes(limma::contrasts.fit(limma::lmFit(X, design, block = block, correlation = rho), c(-1, 1)), trend = TRUE, robust = TRUE))
aoP <- function(...) { fit <- aoFit(...); stats::setNames(fit$p.value[, 1], rownames(fit$coefficients)) }
aoAvgP <- function(X, design, block) {
    u <- unique(block); M <- sapply(u, function(b) rowMeans(X[, block == b, drop = FALSE])); d <- design[match(u, block), , drop = FALSE]
    fit <- suppressWarnings(limma::eBayes(limma::contrasts.fit(limma::lmFit(M, d), c(-1, 1)), trend = TRUE, robust = TRUE)); stats::setNames(fit$p.value[, 1], rownames(X))
}
aoRatio <- function(a, b) { r <- pmax(a / b, b / a); max(c(1, r[is.finite(r)])) - 1 }
aoBH <- function(p) sum(stats::p.adjust(p, "BH") < 0.05, na.rm = TRUE)
aoRun <- function(prot, inv, type, norm_method, mode, extra, shuffle, env = parent.frame()) {
    prot$kit225Settings <- function(m) c(list(norm_method = norm_method, ruv_mode = mode, ruv_percentage = 50, ruv_k = 1, color_variable = "group"), extra)
    environment(prot$kit225Settings) <- environment()
    aoSeen$fits <- list()
    inner <- getFromNamespace("fitProtDaBaseModel", "MultiScholaR")
    testthat::local_mocked_bindings(fitProtDaBaseModel = function(data_subset, design_m, design_matrix, samples_in_model, ...) {
        value <- inner(data_subset, design_m, design_matrix, samples_in_model, ...)
        aoSeen$fits <- c(aoSeen$fits, list(list(X = data_subset, design = design_m, dm = design_matrix, base = value)))
        value
    }, .package = "MultiScholaR", .env = env)
    result <- inv$orderClassicRun(prot, type, shuffle, env)
    list(result = result, fit = aoSeen$fits[[length(aoSeen$fits)]])
}
aoCase <- function(type, norm_method, mode, extra = list(), label = "") {
    label <- paste(type, norm_method, mode, label)
    prot <- aoBorrow("test-kit225-prot-norm-reset-source.R")
    inv <- aoBorrow("helper-audit-invariance.txt")
    a_ <- aoRun(prot, inv, type, norm_method, mode, extra, FALSE); b_ <- aoRun(prot, inv, type, norm_method, mode, extra, TRUE)
    a <- a_$fit; b <- b_$fit; runs <- colnames(a$X)
    blockOf <- function(f) stats::setNames(as.character(f$base$block), rownames(f$design))
    ka <- blockOf(a); kb <- blockOf(b); X <- b$X[rownames(a$X), ]
    aoSay("%s | history %s | order in the model: plain %s, shuffled %s | design columns %s", label, paste(a_$result$history, collapse = ">"),
        paste(sub("run_00", "", runs), collapse = ","), paste(sub("run_00", "", colnames(X)), collapse = ","), paste(colnames(a$design), collapse = ","))
    aoSay("%s | matched by name: data max diff %.2g, groups same %s, blocks same %s", label, max(abs(a$X - X[, runs])),
        identical(as.character(a$dm[runs, "group"]), as.character(b$dm[runs, "group"])), identical(ka[runs], kb[runs]))
    ca <- aoCor(a$X, a$design, ka[runs]); cb <- aoCor(X, b$design, kb[colnames(X)])
    ra <- stats::setNames(tanh(ca$atanh.correlations), rownames(X)); rb <- stats::setNames(tanh(cb$atanh.correlations), rownames(X))
    differ <- names(ra)[is.finite(ra) & abs(ra - rb) > 1e-6]; flat <- names(aoFlat(a$X, a$design)); units <- aoUnits(a$X, a$design)
    aoSay("%s | proteins %d; without variation: %s; correlation differs between the orders: %s; lowest residual SD of the others %.3g rounding units", label,
        nrow(X), paste(flat, collapse = ","), paste(differ, collapse = ","), min(units[setdiff(names(units), flat)]))
    for (id in union(differ, flat)) aoSay("%s |   %s value %.4f, range over samples %.2g, residual SD %.1f rounding units, correlation plain %.4f shuffled %.4f", label, id, a$X[id, 1], diff(range(a$X[id, ])), units[[id]], ra[[id]], rb[[id]])
    xa <- aoCor(a$X, a$design, ka[runs], TRUE)$consensus.correlation; xb <- aoCor(X, b$design, kb[colnames(X)], TRUE)$consensus.correlation
    aoSay("%s | common correlation: app plain %.8f shuffled %.8f; limma outside %.8f %.8f; limma without the flat proteins %.10f %.10f; averaged %s %s", label,
        a$base$consensus_correlation, b$base$consensus_correlation, ca$consensus.correlation, cb$consensus.correlation, xa, xb,
        isTRUE(a$base$replicate_averaging$replicates_averaged), isTRUE(b$base$replicate_averaging$replicates_averaged))
    da <- a_$result$da; db <- b_$result$da
    aoSay("%s | app DA tables: log2FC max diff %.2g, largest p change %.4f%%, q max diff %.5f, q<0.05 plain %d shuffled %d", label, max(abs(da$log2FC - db$log2FC), na.rm = TRUE),
        100 * aoRatio(da$raw_pvalue, db$raw_pvalue), max(abs(da$fdr_qvalue - db$fdr_qvalue), na.rm = TRUE), sum(da$fdr_qvalue < .05, na.rm = TRUE), sum(db$fdr_qvalue < .05, na.rm = TRUE))
    if (ncol(a$design) == 2L) {
        id <- names(da)[vapply(da, function(x) is.character(x) && all(x %in% rownames(X)), NA)][[1L]]
        on <- function(p, table) p[table[[id]]]
        pa <- aoP(a$X, a$design, ka[runs], ca$consensus.correlation); pb <- aoP(X, b$design, kb[colnames(X)], cb$consensus.correlation)
        ga <- aoP(a$X, a$design, ka[runs], xa); gb <- aoP(X, b$design, kb[colnames(X)], xb)
        aoSay("%s | app p against limma by name, same correlation: plain %.2g%% shuffled %.2g%% (block model only)", label, 100 * aoRatio(da$raw_pvalue, on(pa, da)), 100 * aoRatio(db$raw_pvalue, on(pb, db)))
        aoSay("%s | against limma with the flat proteins left out of the correlation: app plain off by up to %.3f%%, app shuffled %.3f%%; that limma result plain vs shuffled %.2g%%", label,
            100 * aoRatio(da$raw_pvalue, on(ga, da)), 100 * aoRatio(db$raw_pvalue, on(gb, db)), 100 * aoRatio(ga, gb[names(ga)]))
        fixed <- aoFit(a$X, a$design, ka[runs], .3); fixed_b <- aoFit(X, b$design, kb[colnames(X)], .3)
        aoSay("%s | moderation with one fixed correlation, plain vs shuffled: prior df max diff %.2g, prior variance max rel diff %.2g, p of the flat proteins plain %s shuffled %s", label,
            max(abs(fixed$df.prior - fixed_b$df.prior)), max(abs(fixed$s2.prior / fixed_b$s2.prior - 1)), paste(signif(fixed$p.value[flat, 1], 3), collapse = ","), paste(signif(fixed_b$p.value[flat, 1], 3), collapse = ","))
    }
    orders <- vapply(1:50, function(s) { o <- withr::with_seed(s, sample(runs)); aoCor(a$X[, o], a$design[o, ], ka[o])$consensus.correlation }, 0)
    aoSay("%s | 50 column orders: common correlation from %.6f to %.6f", label, min(orders), max(orders))
    aoFlush()
    testthat::expect_true(TRUE)
}
aoDeclared <- function(design) list(ruv_design = design, ruv_k_rule = "user", ruv_k_seed = 1L)
