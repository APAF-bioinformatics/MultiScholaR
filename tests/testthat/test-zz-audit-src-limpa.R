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
gapd <- function(a, b) { if (is.null(a) && is.null(b)) return("both none"); if (is.data.frame(a)) { if (!identical(dim(a), dim(b))) return("DIFFERENT SHAPE"); n <- vapply(a, is.numeric, NA); return(paste0("gap ", g3(c(0, unlist(a[n]) - unlist(b[n]))))) }; r <- all.equal(a, b, tolerance = 1e-10, check.attributes = FALSE); if (isTRUE(r)) "equal" else paste("DIFFER", paste(utils::head(r, 2), collapse = "; ")) }
report <- function(lab, cheap, shuffle, record_k, record_assoc, tested, group, W, values, d) { ord <- colnames(tested); own7 <- ruvDiagD7(tested, group, W[ord, , drop = FALSE], technical_replicates = FALSE, noise_shuffled = cheap$d7$noise_shuffled %||% NA_real_)
    say(lab, " samples D6 ", length(cheap$d6$samples), " groups ", cheap$d6$groups, "; D7 pairs ", paste(cheap$d7$pairs$label, collapse = " | "), "; D7 against own on ordinary samples: ", gapd(cheap$d7$pairs, own7$pairs), "; D3 k ", shuffle$d3$k, " record ", record_k, " samples in D3 ", shuffle$d3$estimate$samples, "; D4 samples ", length(shuffle$d4$samples), "; D6 per-factor ", signif(cheap$d6$factors$group, 4), " own ordinary ", signif(ruvFactorGroupAssociations(W[ord, , drop = FALSE], group), 4), " recorded warning statistic ", signif(record_assoc, 4))
    own <- quiet(computeRuvDiagnostics(values, d, "group", "cheap", control_ids = NULL, units = NULL, estimate = NULL)); say(lab, " D2 ", gapd(cheap$d2, own$d2), "; D5 ", gapd(cheap$d5, own$d5))
    set.seed(5); cc <- values[rowSums(!is.finite(values)) == 0, ]; say(lab, " own num.sv on ordinary (one random start) ", sva::num.sv(cc, model.matrix(~ factor(group)), method = "be")) }
test_that("L limpa: accepted designs stay accepted, diagnostics", {
    for (z in c(as.list(1:6), 11, 12)) for (tie in c(0, .3)) for (pools in c(FALSE, TRUE)) { lab <- sprintf("L1 limpa seed %d tie %s pools %s: ", z, tie, pools); try_say(lab, { out <- limpaRun(limpaCase(200L + z, tie, pools)); say(lab, fp(out$value$ruv_result$ruv_first_pass)) }) }
    try_say("C2 limpa", { sim <- limpaCase(203L, 0, TRUE); out <- limpaRun(sim, "all_features", commit = TRUE); m <- out$manager; op <- "normalization-ruv-diagnostics"; a <- diag(m, op, "after", "shuffle", TRUE)$proteins; b <- diag(m, op, "after", "cheap", TRUE)$proteins; W <- plainW(out$value$W); E <- out$q@args$limpa_dpc_quant_results$quantified_elist$E; ord <- sim$design$Run[sim$design$group != "Pool"]; colnames(E) <- sim$design$Run; if (is.null(rownames(W))) rownames(W) <- sim$design$Run
        report("C2 limpa", b, a, out$value$ruv_k_estimate, out$value$ruv_result$ruv_group_association$ruv_group_association, E[, ord], sim$design$group[match(ord, sim$design$Run)], W, E[, ord], sim$design[match(ord, sim$design$Run), ]) })
    expect_true(TRUE)
})
