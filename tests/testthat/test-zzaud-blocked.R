# Audit only: blocked (technical replicates), interaction and factor designs with numbered batches, against limma's own calls.
test_that("audit blocked fits", {
  set.seed(7); n <- 200L
  d <- data.frame(Run = sprintf("s%02d", 1:16), group = rep(c("WT", "KO"), each = 8), unit = rep(1:8, each = 2), batch = rep(c(1, 1, 2, 2, 3, 3, 1, 1), 2), factor2 = rep(c(0, 5), 8))
  d$tech_rep_group <- paste0("u", d$unit); rownames(d) <- d$Run
  m <- matrix(rnorm(n * 16, 20, .3), n) + matrix(rnorm(n * 8, 0, .5), n)[, d$unit] + outer(rnorm(n), c(0, 1.5, .4)[d$batch]); dimnames(m) <- list(paste0("P", 1:n), d$Run)
  own <- function(f, block) { e <- d; e$batch <- factor(e$batch); e$factor2 <- factor(e$factor2); X <- model.matrix(as.formula(f), e)
    if (block) { r <- limma::duplicateCorrelation(m, X, block = d$tech_rep_group)$consensus.correlation; fit <- limma::lmFit(m, X, block = d$tech_rep_group, correlation = r) } else { r <- NA; fit <- limma::lmFit(m, X) }
    list(fit = fit, r = r) }
  for (f in c("~ 0 + group + batch", "~ 0 + group + batch + factor2", "~ 0 + group * batch")) for (block in c(TRUE, FALSE)) for (g in c("fitLipidDaAssayModel", "fitMetabDaAssayModel")) {
    o <- own(f, block); x <- audTry(getFromNamespace(g, "MultiScholaR")(m, d, f, "Run", "group", if (block) "tech_rep_group"))
    if (is.character(x)) { aud("|", g, f, "block", block, x); next }
    aud("|", g, "|", f, "| block", block, "| cols", paste(colnames(x$coefficients), collapse = ","), "| dcoef", signif(max(abs(unname(x$coefficients) - unname(o$fit$coefficients)), na.rm = TRUE), 2), "| dsigma", signif(max(abs(x$sigma - o$fit$sigma)), 2), "| df", unique(x$df.residual), unique(o$fit$df.residual), "| r", x$consensus_correlation, o$r) }
  for (f in c("~ 0 + group + batch", "~ 0 + group + batch + factor2", "~ 0 + group * batch")) for (block in c(TRUE, FALSE)) {
    a <- names(formals(runTestsContrasts)); args <- list(m, eBayes_trend = TRUE, eBayes_robust = TRUE, contrast_strings = "groupKO-groupWT", design_matrix = d, formula_string = f); if ("technical_replicate_id" %in% a) args$technical_replicate_id <- if (block) "tech_rep_group" else "none"; if ("group_id" %in% a) args$group_id <- "group"
    x <- audTry(suppressMessages(do.call(runTestsContrasts, args))); if (is.character(x)) { aud("| runTestsContrasts", f, "block", block, x); next }
    o <- own(f, block); y <- limma::eBayes(limma::contrasts.fit(o$fit, limma::makeContrasts(contrasts = "groupKO-groupWT", levels = colnames(o$fit$coefficients))), trend = TRUE, robust = TRUE); t <- x$results[[1]]; id <- if ("ID" %in% names(t)) t$ID else rownames(t)
    aud("| runTestsContrasts |", f, "| block", block, "| dFC", signif(max(abs(t$logFC - y$coefficients[match(id, rownames(m)), 1])), 2), "| dP", signif(max(abs((t$raw_pvalue %||% t$P.Value) - y$p.value[match(id, rownames(m)), 1])), 2), "| df", unique(y$df.residual), "r", o$r) }
  succeed()
})
