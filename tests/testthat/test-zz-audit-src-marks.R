# Probe of the independent audit (not for merging): VAL-1257, pooled samples out of cutoffs, RUV estimate and integration input.
library(testthat)
say <- function(...) cat("AUDIT ", ..., "\n", sep = "", file = stderr())
quiet <- function(expr) { value <- NULL; utils::capture.output(value <- suppressWarnings(suppressMessages(expr))); value }
try_say <- function(label, expr) tryCatch(expr, error = function(e) say(label, " ERROR ", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 300)))
for (e in parse(testthat::test_path("test-kit129-run-path.R"))) if (!(is.call(e) && identical(e[[1L]], quote(test_that)))) eval(e, globalenv())
g3 <- function(x) signif(max(abs(x), na.rm = TRUE), 3)
dig <- function(x) substr(digest::digest(x, algo = "sha256"), 1, 16)
HEAD <- exists("omicsOrdinarySamples", envir = asNamespace("MultiScholaR"))

case <- function(seed = 1L, n = 300L, pools = 3L, tie = 0, drift = 3, missing = TRUE, two = FALSE) {
    set.seed(seed)
    runs <- c(paste0("a", 1:6), paste0("b", 1:6), if (pools) paste0("p", seq_len(pools)))
    group <- c(rep("control", 6), rep("treated", 6), rep("Pool", pools))
    f <- c(rnorm(12) + tie * rep(0:1, each = 6), if (pools) rnorm(pools, 0, drift))
    f2 <- c(if (two) rnorm(12) else rep(0, 12), if (pools) rnorm(pools, 0, drift))
    v <- matrix(rnorm(n * length(runs), 0, .3), n, dimnames = list(sprintf("PG_%04d", 1:n), runs)) + rnorm(n, 22, 2) + outer(rnorm(n), f) + outer(rnorm(n), f2)
    v[1:60, 7:12] <- v[1:60, 7:12] + 1
    if (missing) for (i in 1:40) v[i * 7, sample(12, 2)] <- NA
    list(v = v, d = data.frame(Run = runs, group = group, replicates = ave(seq_along(runs), group, FUN = seq_along), tech_rep_group = runs,
        sample_role = ifelse(group == "Pool", "pooled", "sample"), stringsAsFactors = FALSE))
}
prot <- function(x) {
    o <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small")); id <- rownames(x$v)
    o@protein_quant_table <- data.frame(Protein.Group = id, x$v, check.names = FALSE, row.names = NULL)
    o@protein_id_table <- data.frame(Protein.Group = id, Protein.Ids = id, gene_names = id, annotation = id); o@design_matrix <- x$d; o
}
# own RUV-III: replicate sets = groups of the ordinary samples, controls = all or given, W for the given columns
ownW <- function(v, group, k, ctl = NULL, ordinary = group != "Pool") {
    y <- t(v[rowSums(is.na(v)) == 0, ]); if (is.null(ctl)) ctl <- colnames(y); ctl <- intersect(ctl, colnames(y))
    yo <- y[ordinary, ]; r <- apply(yo, 2, function(z) z - ave(z, group[ordinary]))
    a <- t(svd(r)$u[, 1:k, drop = FALSE]) %*% yo; ac <- a[, ctl, drop = FALSE]
    w <- y[, ctl] %*% t(ac) %*% solve(ac %*% t(ac)); rownames(w) <- rownames(y); w
}
span <- function(w1, w2) { # largest difference between the two centred column spaces
    q <- function(w) { w <- qr.Q(qr(scale(w, TRUE, FALSE))); w %*% t(w) }; g3(q(as.matrix(w1)) - q(as.matrix(w2))) }
ownDA <- function(v, group, W = NULL, trend = TRUE, robust = TRUE, ref = "control", fit = limma::lmFit) {
    g <- stats::relevel(factor(group), ref); x <- if (is.null(W)) model.matrix(~g) else model.matrix(~ g + W)
    f <- limma::eBayes(fit(v, x), trend = trend, robust = robust); list(b = f$coefficients[, 2], p = f$p.value[, 2])
}
protParam <- function(design, k = 2, rule = "user", mode = "manual") c(utils::modifyList(kit129ProtParameters(mode, if (rule == "user") k),
    if (mode == "automatic") list(auto_percentage_min = 5, auto_percentage_max = 10, separation_metric = "max_difference", k_penalty_weight = .5, adaptive_k_penalty = TRUE) else list()),
    list(ruv_design = design, ruv_k_rule = rule, ruv_k_seed = if (rule == "user") NULL else 5L))
protRun <- function(object, parameters, commit = FALSE) {
    manager <- kit129ProtStore(object = object, env = parent.frame()); source <- getDIAStateReference(manager)
    out <- quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceNormalization(manager, source, parameters); final <- run$value$final
        da <- computeDIAReferenceDaContrast(manager, final, kit129DaStep(manager, final, "a=grouptreated-groupcontrol"), "iq")$run$value
        if (commit) { manager$setWorkflowType("DIA"); cm <- diaNormalizationCommit(manager, parameters, run); commitDIAReferenceState(manager, cm$state_name, cm$checkpoint, cm$config, cm$description) }
        list(value = run$value, state = readDIAExecutionComponents(manager, final), normalised = readDIAExecutionComponents(manager, run$value$normalized),
            table = kit129DaTable(manager, da, "Protein.Group"))
    }))
    out$manager <- manager; out
}
mat <- function(o) { t <- as.data.frame(o@protein_quant_table); m <- as.matrix(t[, o@design_matrix$Run]); rownames(m) <- t$Protein.Group; m }

omicObj <- function(omic, seed = 129L, pools = 3L) {
    o <- kit129OmicsObject(omic, seed = seed); slot <- if (omic == "lipidomics") "lipid_data" else "metabolite_data"
    if (pools) { set.seed(seed); methods::slot(o, slot) <- lapply(methods::slot(o, slot), function(t) { m <- as.matrix(as.data.frame(t)[, sprintf("S%02d", 1:12)]); h <- rnorm(nrow(m))
        for (i in seq_len(pools)) t[[paste0("P", i)]] <- rowMeans(m, na.rm = TRUE) + rnorm(1, 0, 3) * h + rnorm(nrow(m), 0, .4); t })
        d <- o@design_matrix; o@design_matrix <- rbind(d, data.frame(Sample_ID = paste0("P", seq_len(pools)), group = "Pool")); o@design_matrix$sample_role <- c(rep("sample", 12), rep("pooled", pools)) }
    o
}

Sys.setenv(MULTISCHOLAR_TRX_MANIFEST_NOTE = "1"); options(MultiScholaR.ruv_design_panel = TRUE)
plainW <- function(W) { W <- as.matrix(W); attributes(W) <- list(dim = dim(W), dimnames = list(rownames(W), NULL)); W }
drop_role <- function(d) { d <- as.data.frame(d); d$sample_role <- NULL; d }
# a limpa simulation whose first factor is tied to the groups
limpaSim <- local({ f <- kit129LimpaSimulate; b <- deparse(f); b <- sub("stats::rnorm(samples * factors)", "(stats::rnorm(samples * factors) + getOption(\"aud.tie\", 0) * c(0, 1, 0.5)[group_index])", b, fixed = TRUE); stopifnot(any(grepl("aud.tie", b, fixed = TRUE))); f <- eval(parse(text = b)); environment(f) <- globalenv(); f })
limpaCase <- function(seed, tie, pools, proteins = 120L, orthogonal = FALSE) { withr::local_options(aud.tie = tie); sim <- limpaSim(seed, proteins = proteins, per_group = 6L, groups = 3L)
    keep <- sim$design$group != "C" | (pools & ave(seq_len(nrow(sim$design)), sim$design$group, FUN = seq_along) <= 3); sim$y <- sim$y[, keep]; sim$design <- sim$design[keep, ]; rownames(sim$design) <- NULL
    sim$design$group[sim$design$group == "C"] <- "Pool"; sim$design$tech_rep_group <- sim$design$Run; if (pools) sim$design$sample_role <- ifelse(sim$design$group == "Pool", "pooled", "sample"); sim }
limpaRun <- function(sim, rule = "first_pass_drop_top_25", k = 1L, commit = FALSE, env = parent.frame()) { q <- quiet(kit129LimpaQuantify(sim, "fastlimpadpc")); m <- kit129LimpaManager(q, env)
    p <- if (rule == "batch_in_model") diaRuvCovariatesRequestParameters(list(), "group", list(ruv_mode = "covariates", ruv_control_rule = "all_features", ruv_k_rule = "user", ruv_k = 1L, ruv_design = "batch_in_model", ruv_batch_column = "batch")) else diaRuvCovariatesRequestParameters(list(), "group", list(ruv_mode = "covariates", ruv_control_rule = rule, ruv_k_rule = "user", ruv_k = k))
    v <- quiet(withDIAStateScope(m, function() { r <- computeDIAReferenceRuvCovariates(m, getDIAStateReference(m), p); if (commit) { cm <- diaRuvCovariatesCommit(m, p, r); commitDIAReferenceState(m, cm$state_name, cm$checkpoint, cm$config, cm$description) }; r$value })); list(value = v, manager = m, q = q) }
# RNA: counts and design written as a project, any groups
trxOwner <- local({ f <- trxDeclarationsOwner; b <- deparse(f); b <- sub("c(\"RPMI\", \"Sera\")", "getOption(\"aud.levels\")", b, fixed = TRUE); stopifnot(any(grepl("aud.levels", b, fixed = TRUE))); f <- eval(parse(text = b)); environment(f) <- globalenv(); f })
trxCase <- function(seed, tie, pools, orthogonal = FALSE, env = parent.frame(), role = pools > 0) { x <- case(seed, n = 400L, pools = 3L, tie = tie, drift = 1, missing = FALSE); if (orthogonal) x <- orthCase(seed, 400L); keep <- if (pools) 1:15 else 1:12
    mu <- 2^((x$v - 22) / 2 + 8); set.seed(seed); counts <- matrix(rnbinom(length(mu), mu = pmin(mu, 1e5), size = 50) + 5L, nrow(mu), dimnames = dimnames(mu))[, keep]; d <- x$d[keep, c("Run", "group", "replicates", "sample_role")]; if (!role) d$sample_role <- NULL
    dir <- withr::local_tempdir(.local_envir = env); utils::write.table(data.frame(GeneID = rownames(counts), GeneName = rownames(counts), counts), file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); writeLines(c("contrasts", "a=grouptreated-groupcontrol"), file.path(dir, "contrast_strings.tab"))
    withr::local_options(aud.levels = unique(d$group)); f <- trxOwner(withr::local_tempdir(.local_envir = env), dir, design = d); withr::defer(closeDIAStateAdapter(f$owner), envir = env); quiet(runTrxReferenceExpressionFilter(f$owner, list())); commitWorkflowOmicsStoreStep(f$owner, "trx_qc_finalize", "trx_qc_complete", list(), "done"); f$counts <- counts; f$d <- d; f }
# proteins with an unwanted factor exactly unrelated to the groups, and pools near the middle
orthCase <- function(seed, n = 300L) { set.seed(seed); x <- case(seed, n = n, missing = FALSE); g <- rep(0:1, each = 6); f <- resid(lm(rnorm(12) ~ factor(g))); f <- c(f / sd(f), rnorm(3)); v <- matrix(rnorm(n * 15, 0, .15), n, dimnames = dimnames(x$v)) + rnorm(n, 22, 2) + outer(rnorm(n), f); v[1:20, 7:12] <- v[1:20, 7:12] + .5; x$v <- v; x }
omicTie <- function(o, tie, seed) { slot <- if (is(o, "LipidomicsAssayData")) "lipid_data" else "metabolite_data"; set.seed(seed); d <- o@design_matrix; f <- rnorm(nrow(d)) + tie * (d$group == "B") + tie / 2 * (d$group == "Pool")
    methods::slot(o, slot) <- lapply(methods::slot(o, slot), function(t) { h <- rnorm(nrow(t)); for (i in seq_len(nrow(d))) t[[d$Sample_ID[i]]] <- t[[d$Sample_ID[i]]] + h * f[i]; t }); o }
omicOwner <- function(omic, o, env = parent.frame()) { root <- withr::local_tempdir(.local_envir = env); f <- if (omic == "lipidomics") lipidDeclarationsOwner(root, object = o) else metabDeclarationsOwner(root, object = o); withr::defer(closeDIAStateAdapter(f$owner), envir = env); f$owner }
diag <- function(m, op, stage, part, dia = FALSE) { d <- quiet(withWorkflowStateScope(m, function() (if (dia) computeWorkflowDiaRuvDiagnosticsAction else computeWorkflowOmicsRuvDiagnosticsAction)(m, list(operation = op, parameters = list(stage = stage, part = part, requested = TRUE), input_references = list(state = getWorkflowStateReference(m))), NULL)$display)); if (!is.null(d$message)) stop(d$message); acceptRuvDiagnosticsProduct(m, d)$assays }

fp <- function(f) paste0("RAN correlation ", signif(f$ruv_design_correlation, 3), " bound ", signif(f$ruv_design_correlation_refuse_bound, 3), " outcome ", f$ruv_design_correlation_outcome, " refusal domain ", f$ruv_design_correlation_refusal_domain, " groups ", f$ruv_design_correlation_groups, " of ", f$ruv_design_correlation_samples_per_group)
cases <- c(lapply(1:6, function(s) list(seed = s, tie = "orthogonal")), list(list(seed = 11, tie = 2), list(seed = 11, tie = 4), list(seed = 12, tie = 2), list(seed = 12, tie = 4)))
test_that("C1 the refusal with and without pools, all routes", {
    for (z in cases) for (pools in c(0L, 3L)) { lab <- sprintf("C1 %%s tie %s seed %d pools %d: ", z$tie, z$seed, pools); orth <- identical(z$tie, "orthogonal"); tie <- if (orth) 0 else z$tie
        try_say(sprintf(lab, "protein"), { x <- if (orth) orthCase(z$seed) else case(z$seed, tie = tie, drift = 1, missing = FALSE); if (!pools) x <- list(v = x$v[, 1:12], d = x$d[1:12, ])
            out <- protRun(prot(x), protParam("first_pass_nulls", 1)); say(sprintf(lab, "protein"), fp(out$value$ruv_result$ruv_first_pass)) })
        try_say(sprintf(lab, "rna"), { f <- trxCase(z$seed, tie, pools, orthogonal = orth); r <- quiet(runTrxReferenceRuvs(f$owner, NULL, list(), design_parameters = trxRuvDesignParameters("first_pass_nulls", 1L, "user"))); o <- trxStateRuvs(f$owner, getWorkflowStateReference(f$owner))$outcomes; say(sprintf(lab, "rna"), fp(o)) })
        for (omic in c("lipidomics", "metabolomics")) try_say(sprintf(lab, omic), { o <- omicTie(omicObj(omic, seed = 100L + z$seed, pools = 3L), tie, z$seed); if (!pools) { o@design_matrix <- o@design_matrix[1:12, 1:2]; s <- if (omic == "lipidomics") "lipid_data" else "metabolite_data"; methods::slot(o, s) <- lapply(methods::slot(o, s), function(t) t[, !names(t) %in% paste0("P", 1:3)]) }
            m <- omicOwner(omic, o); r <- quiet(runWorkflowOmicsReferenceRuv(omicsDeclarationBindings()[[omic]], m, kit129OmicsRuvParameters("first_pass_nulls"), list())); st <- withWorkflowStateScope(m, function() readWorkflowExecutionComponents(m, r$reference, fields = omicsDeclarationBindings()[[omic]]$fields)); for (a in names(st@args$ruv_factors)) say(sprintf(lab, paste(omic, a)), fp(st@args$ruv_factors[[a]]$ruv_first_pass)) })
        try_say(sprintf(lab, "limpa"), { out <- limpaRun(limpaCase(200L + z$seed, tie, pools > 0)); say(sprintf(lab, "limpa"), fp(out$value$ruv_first_pass)) }) }
    expect_true(TRUE)
})
gapd <- function(a, b) { if (is.null(a) && is.null(b)) return("both none"); if (is.data.frame(a)) { if (!identical(dim(a), dim(b))) return("DIFFERENT SHAPE"); n <- vapply(a, is.numeric, NA); return(paste0("gap ", g3(c(0, unlist(a[n]) - unlist(b[n]))))) }; r <- all.equal(a, b, tolerance = 1e-10, check.attributes = FALSE); if (isTRUE(r)) "equal" else paste("DIFFER", paste(utils::head(r, 2), collapse = "; ")) }
report <- function(lab, cheap, shuffle, record_k, record_assoc, tested, group, W, values, d) { ord <- colnames(tested); own7 <- ruvDiagD7(tested, group, W[ord, , drop = FALSE], technical_replicates = FALSE, noise_shuffled = cheap$d7$noise_shuffled %||% NA_real_)
    say(lab, " samples D6 ", length(cheap$d6$samples), " groups ", cheap$d6$groups, "; D7 pairs ", paste(cheap$d7$pairs$label, collapse = " | "), "; D7 against own on ordinary samples: ", gapd(cheap$d7$pairs, own7$pairs), "; D3 k ", shuffle$d3$k, " record ", record_k, " samples in D3 ", shuffle$d3$estimate$samples, "; D4 samples ", length(shuffle$d4$samples), "; D6 per-factor ", signif(cheap$d6$factors$group, 4), " own ordinary ", signif(ruvFactorGroupAssociations(W[ord, , drop = FALSE], group), 4), " recorded warning statistic ", signif(record_assoc, 4))
    own <- quiet(computeRuvDiagnostics(values, d, "group", "cheap", control_ids = NULL, units = NULL, estimate = NULL)); say(lab, " D2 ", gapd(cheap$d2, own$d2), "; D5 ", gapd(cheap$d5, own$d5))
    set.seed(5); cc <- values[rowSums(!is.finite(values)) == 0, ]; say(lab, " own num.sv on ordinary (one random start) ", sva::num.sv(cc, model.matrix(~ factor(group)), method = "be")) }
test_that("C2 diagnostics on ordinary samples only, all routes", {
    for (seed in c(1, 3, 4)) try_say("C2 protein", { x <- case(seed, two = seed == 3); out <- protRun(prot(x), protParam("groups_all_features", 1), commit = TRUE); m <- out$manager; op <- "normalization-ruv-diagnostics"; a <- diag(m, op, "after", "shuffle", TRUE)$proteins; b <- diag(m, op, "after", "cheap", TRUE)$proteins
        d <- out$state@design_matrix; W <- as.matrix(d[, "W1", drop = FALSE]); rownames(W) <- d$Run; v <- mat(out$normalised)[, 1:12]; report(paste("C2 protein seed", seed), b, a, out$value$ruv_result$ruv_k_estimate, out$value$ruv_result$ruv_group_association$ruv_group_association, v, x$d$group[1:12], W, v, x$d[1:12, ]) })
    try_say("C2 limpa", { sim <- limpaCase(203L, 0, TRUE); out <- limpaRun(sim, "all_features", commit = TRUE); m <- out$manager; op <- "normalization-ruv-diagnostics"; a <- diag(m, op, "after", "shuffle", TRUE)$proteins; b <- diag(m, op, "after", "cheap", TRUE)$proteins; W <- plainW(out$value$W); E <- out$q@args$limpa_dpc_quant_results$quantified_elist$E; ord <- sim$design$Run[sim$design$group != "Pool"]; colnames(E) <- sim$design$Run; if (is.null(rownames(W))) rownames(W) <- sim$design$Run
        report("C2 limpa", b, a, out$value$ruv_k_estimate, out$value$ruv_group_association$ruv_group_association, E[, ord], sim$design$group[match(ord, sim$design$Run)], W, E[, ord], sim$design[match(ord, sim$design$Run), ]) })
    try_say("C2 rna", { f <- trxCase(3, 0, 3L); quiet(runTrxReferenceRuvs(f$owner, NULL, list(), design_parameters = trxRuvDesignParameters("groups_all_features", 1L, "user"))); m <- f$owner; r <- trxStateRuvs(m, getWorkflowStateReference(m)); a <- diag(m, "trx_ruv_diagnostics", "after", "shuffle")$genes; b <- diag(m, "trx_ruv_diagnostics", "after", "cheap")$genes; lc <- trxSavedMatrix(m, trxProductValue(m, r$logcpm)$log_cpm); W <- as.matrix(r$W); rownames(W) <- rownames(W) %||% f$d$Run
        report("C2 rna", b, a, r$outcomes$ruv_k_estimate, r$outcomes$ruv_group_association, lc[, 1:12], f$d$group[1:12], W, lc[, 1:12], f$d[1:12, ])
        own <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(f$counts[rownames(lc), ])), log = TRUE); say("C2 rna log-CPM with pools in the normalisation, gap to own ", g3(lc - own)) })
    for (omic in c("lipidomics", "metabolomics")) try_say(paste("C2", omic), { o <- omicObj(omic); m <- omicOwner(omic, o); b0 <- omicsDeclarationBindings()[[omic]]; r <- quiet(runWorkflowOmicsReferenceRuv(b0, m, kit129OmicsRuvParameters(), list())); op <- paste0(b0$prefix, "_ruv_diagnostics"); a <- diag(m, op, "after", "shuffle"); b <- diag(m, op, "after", "cheap"); st <- withWorkflowStateScope(m, function() readWorkflowExecutionComponents(m, r$reference, fields = b0$fields)); s <- if (omic == "lipidomics") "lipid_data" else "metabolite_data"
        for (n in names(a)) { t <- as.data.frame(methods::slot(o, s)[[n]]); v <- as.matrix(t[, o@design_matrix$Sample_ID[1:12]]); rownames(v) <- t$database_identifier; rec <- st@args$ruv_factors[[n]]; report(paste("C2", omic, n), b[[n]], a[[n]], rec$ruv_k_estimate, rec$ruv_group_association$ruv_group_association, v, o@design_matrix$group[1:12], rec$W, v, data.frame(Run = colnames(v), group = o@design_matrix$group[1:12])) } })
    try_say("C2 before", { x <- case(4); a <- prot(x); b <- prot(list(v = x$v[, 1:12], d = x$d[1:12, ])); i <- ruvDiagnosticsObjectInputs(a); j <- ruvDiagnosticsObjectInputs(b); say("C2 before the run, protein: same values as without pools ", identical(i$assays$proteins$values, j$assays$proteins$values)) })
    expect_true(TRUE)
})
test_that("C3 batches that hold only pools, one pool alone, pools as technical replicates", {
    x <- case(2); x$d$batch <- c(rep(c("1", "2"), 6), rep("3", 3)); bim <- function() { pr <- utils::modifyList(protParam("batch_in_model", 1), list(ruv_mode = "skip")); pr$ruv_batch_column <- "batch"; pr["ruv_k_rule"] <- list(NULL); pr }
    try_say("C3 protein batch", { out <- protRun(prot(x), bim()); o <- { d <- x$d[1:12, ]; v <- mat(out$normalised)[, 1:12]; X <- model.matrix(~ factor(d$group) + factor(d$batch)); f <- limma::eBayes(limma::lmFit(v, X), trend = TRUE, robust = TRUE); list(b = f$coefficients[, 2], p = f$p.value[, 2]) }; at <- match(out$table$Protein.Group, names(o$b)); say("C3 protein batch_in_model ran; rows ", nrow(out$table), " logFC gap ", g3(out$table$logFC - o$b[at]), " P gap ", g3(out$table$raw_pvalue - o$p[at])) })
    try_say("C3 protein batch, truly confounded", { y <- x; y$d$batch[1:12] <- rep(c("1", "2"), each = 6); protRun(prot(y), bim()); say("C3 confounded batch RAN (should be refused)") })
    try_say("C3 limpa batch", { sim <- limpaCase(204L, 0, TRUE); sim$design$batch <- ifelse(sim$design$group == "Pool", "3", rep(c("1", "2"), length.out = nrow(sim$design))); out <- limpaRun(sim, "batch_in_model", commit = TRUE); m <- out$manager; da <- quiet(withDIAStateScope(m, function() { f <- getDIAStateReference(m); kit129DaTable(m, computeDIAReferenceDaContrast(m, f, kit129DaStep(m, f, "B_vs_A=groupB-groupA"), "limpa")$run$value, "Protein.Ids") })); el <- out$q@args$limpa_dpc_quant_results$quantified_elist; ord <- sim$design$group != "Pool"; X <- model.matrix(~ factor(sim$design$group[ord]) + factor(sim$design$batch[ord])); f <- limma::eBayes(limpa::dpcDE(el[, ord], X, plot = FALSE), trend = TRUE, robust = TRUE); at <- match(da$Protein.Ids, rownames(f$coefficients)); say("C3 limpa batch_in_model ran; rows ", nrow(da), " logFC gap ", g3(da$logFC - f$coefficients[at, 2]), " P gap ", g3(da$raw_pvalue - f$p.value[at, 2])) })
    for (omic in c("lipidomics", "metabolomics")) for (p in 0:1) try_say(paste("C3 controls", omic), { r <- quiet(getNegCtrlMetabAnova(omicObj(omic, pools = p), ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20, ruv_qval_cutoff = .05, ruv_fdr_method = "BH")); if (p) q0 <- identical(lapply(r, unname), lapply(r0, unname)) else { r0 <- r; q0 <- NA }; say("C3 controls ", omic, " single pools ", p, ": ", paste(vapply(r, sum, 0), collapse = ","), "; same as without ", q0) })
    one <- function(p) { y <- case(7, pools = 3L); k <- c(1:12, if (p) 13L); prot(list(v = y$v[, k], d = y$d[k, ])) }
    try_say("C3 protein controls", { a <- quiet(getNegCtrlProtAnova(one(0), ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20)); b <- quiet(getNegCtrlProtAnova(one(1), ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20)); say("C3 protein controls: without ", sum(a), " with one pool ", sum(b), " same ", identical(a, b)) })
    auto <- function() { pr <- kit129ProtParameters("automatic", NULL); pr[c("auto_percentage_min", "auto_percentage_max", "separation_metric", "k_penalty_weight", "adaptive_k_penalty")] <- list(5, 10, "max_difference", 0.5, TRUE); pr }
    try_say("C3 protein automatic, one pool alone", { y <- case(7, pools = 3L, missing = FALSE); out <- protRun(prot(list(v = y$v[, 1:13], d = y$d[1:13, ])), auto()); say("C3 protein automatic (earlier approach) with one pool alone ran, k ", out$value$best_k, " percentage ", out$value$ruv_result$best_percentage) })
    try_say("C3 pools as technical replicates", for (design in c("first_pass_nulls", "groups_all_features")) for (same in c(FALSE, TRUE)) try_say(paste("C3 tech", design, same), { y <- orthCase(2); if (same) { y$d$tech_rep_group[13:15] <- "PoolSet"; y$d$replicates[13:15] <- 1L }; out <- protRun(prot(y), protParam(design, 1)); W <- as.matrix(out$state@design_matrix[, "W1", drop = FALSE]); say("C3 tech ", design, " pools share a technical-replicate set ", same, ": k ", out$value$best_k, " structure ", out$value$ruv_model$replicate_structure, " W ", dig(signif(W, 8))) }))
    expect_true(TRUE)
})
test_that("C4 lows: k messages, rank test, spaces, control ANOVA through the methods", {
    f <- trxCase(3, 0, 3L); lc <- quiet(trxTmmLogCpm(f$counts, factor(f$d$group)))$log_cpm_tmm; d <- f$d; rownames(d) <- d$Run
    try_say("C4 k message (factors)", quiet(trxRuvFactors(f$counts, lc, d, rownames(f$counts), 10L, "RUVs")))
    try_say("C4 k message (manual)", quiet(trxChooseRuv(list(counts = f$counts, design = d), lc, list(ruv_mode = "manual", manual_k = 9L, manual_percentage = 10, k_penalty_weight = 0.5))))
    try_say("C4 k through the page's route", { runTrxReferenceRuvs(f$owner, NULL, list(), design_parameters = trxRuvDesignParameters("groups_all_features", 10L, "user")) })
    for (sizes in list(c(8, 8, 2, "own"), c(7, 8, 2, "inside"))) try_say(paste("C4 rank test", paste(sizes, collapse = "/")), { a <- as.integer(sizes[1:3]); dd <- data.frame(Run = paste0("r", seq_len(sum(a))), group = c(rep("A", a[1]), rep("B", a[2]), rep(if (sizes[4] == "own") "Pool" else "A", a[3])), sample_role = c(rep("sample", a[1] + a[2]), rep("pooled", a[3])))
        testthat::local_mocked_bindings(readWorkflowOmicsMetadata = function(...) list(design_matrix = dd, slots = list(group_id = "group")), .package = "MultiScholaR"); trxDaTestRefusal(NULL, NULL, list(da_test = "wilcoxon", formula_string = "~ 0 + group"), data.frame(contrasts = "a=groupB-groupA", friendly_names = "a", full_format = "a=groupB-groupA")); say("C4 rank test ", paste(sizes, collapse = "/"), " accepted") })
    for (role in c("no column", "all ordinary")) { x <- case(9, missing = FALSE, two = TRUE); x$v[100:160, 13:15] <- x$v[100:160, 13:15] + 3; if (role == "no column") x$d$sample_role <- NULL else x$d$sample_role <- "sample"
        said <- character(); r <- withCallingHandlers({ utils::capture.output(z <- suppressWarnings(getNegCtrlProtAnova(prot(x), ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20))); z }, message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") })
        say("C4 control ANOVA, protein method, group Pool, ", role, ": pool group excluded by name ", any(grepl("Excluding", said)), "; controls ", dig(unname(r)), " of them among features that differ only in Pool ", sum(r[100:160]))
        for (omic in c("lipidomics", "metabolomics")) try_say(paste("C4", omic), { o <- omicObj(omic); if (role == "no column") o@design_matrix$sample_role <- NULL else o@design_matrix$sample_role <- "sample"; said <- character(); r <- withCallingHandlers({ utils::capture.output(z <- suppressWarnings(getNegCtrlMetabAnova(o, ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20, ruv_qval_cutoff = .05, ruv_fdr_method = "BH"))); z }, message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") }); say("C4 control ANOVA, ", omic, ", group Pool, ", role, ": excluded by name ", any(grepl("Excluding", said)), "; controls ", dig(lapply(r, unname))) }) }
    expect_true(TRUE)
})
