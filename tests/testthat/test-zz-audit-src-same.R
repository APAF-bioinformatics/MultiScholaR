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

test_that("S unmarked data: values by route, one label per value", {
    auto <- function() { pr <- kit129ProtParameters("automatic", NULL); pr[c("auto_percentage_min", "auto_percentage_max", "separation_metric", "k_penalty_weight", "adaptive_k_penalty")] <- list(5, 10, "max_difference", 0.5, TRUE); pr }
    h <- function(...) say("S HASH ", ...)
    for (role in c("none", if (HEAD) "allsample")) for (g3n in c("plain", "Pool", "QC", "Blank", "Third")) { mark <- function(d) { d$sample_role <- NULL; if (role == "allsample") d$sample_role <- "sample"; d }
        named <- function(d) { d$group[d$group == "Pool"] <- g3n; mark(d) }; key <- paste0("[", role, "] ", g3n, " "); keep <- if (g3n == "plain") 1:12 else 1:15
        x <- orthCase(5); x$v[1:40 * 7, 3] <- NA; x <- list(v = x$v[, keep], d = named(x$d[keep, ])); x2 <- x; x2$d$batch <- rep_len(c("1", "2"), length(keep))
        runs <- list(all_user = protParam("groups_all_features", 1), all_be = protParam("groups_all_features", 1, "num_sv_be", "automatic"), first = protParam("first_pass_nulls", 1), legacy = kit129ProtParameters(), legacy_auto = auto(), batch = { p <- protParam("groups_all_features_batch", 1); p$ruv_batch_column <- "batch"; p })
        for (n in names(runs)) try_say(paste0("S ", key, "protein ", n), { out <- protRun(prot(if (n == "batch") x2 else x), runs[[n]], commit = n == "all_user"); h(key, "protein ", n, " normalised ", dig(as.data.frame(out$normalised@protein_quant_table)), " final ", dig(as.data.frame(out$state@protein_quant_table)), " design ", dig(drop_role(out$state@design_matrix)), " DA ", dig(out$table), " k ", out$value$best_k)
            if (n == "all_user") { a <- diag(out$manager, "normalization-ruv-diagnostics", "after", "shuffle", TRUE)$proteins; b <- diag(out$manager, "normalization-ruv-diagnostics", "after", "cheap", TRUE)$proteins; h(key, "protein diagnostics ", paste(c("d2", "d3", "d4", "d5"), vapply(a[c("d2", "d3", "d4", "d5")], dig, ""), collapse = " "), " ", paste(c("d2", "d5", "d6", "d7"), vapply(b[c("d2", "d5", "d6", "d7")], dig, ""), collapse = " ")) } })
        try_say(paste0("S ", key, "protein controls"), h(key, "protein control ANOVA ", dig(unname(quiet(getNegCtrlProtAnova(prot(x), ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20))))))
        try_say(paste0("S ", key, "protein filters"), { w <- data.frame(id = rownames(x$v), 2^x$v, row.names = NULL); w[-1][matrix(runif(nrow(w) * (ncol(w) - 1)) < 0, nrow(w))] <- NA; set.seed(1); m <- as.matrix(w[-1]); m[sample(length(m), length(m) * .4)] <- NA; w[-1] <- m; cut <- missingValueCutoffs(x$d, 2, 2)
            r <- quiet(removeRowsWithMissingValuesPercentHelper(w, cols = "id", design_matrix = x$d, sample_id = Run, row_id = id, grouping_variable = group, groupwise_percentage_cutoff = cut$groupwise_cutoff, max_groups_percentage_cutoff = cut$max_groups_cutoff, proteins_intensity_cutoff_percentile = 20, temporary_abundance_column = "q")); h(key, "protein intensity filter ", dig(sort(r$id)), " kept ", nrow(r), " low ", dig(unname(lowIntensityGroupsByProtein(w, x$d, "id", "Run", "group", 20))), " cutoffs ", dig(cut))
            for (kind in c("lipid", "metabolite")) { t <- list(a = w); o <- if (kind == "lipid") quiet(lipidIntensityFiltering(methods::new("LipidomicsAssayData", lipid_data = t, lipid_id_column = "id", design_matrix = x$d, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list()), lipids_intensity_cutoff_percentile = 20, lipids_proportion_of_samples_below_cutoff = 0.5, lipids_min_values_per_group = 4, lipids_min_groups = 1))@lipid_data$a else quiet(metaboliteIntensityFiltering(methods::new("MetaboliteAssayData", metabolite_data = t, metabolite_id_column = "id", design_matrix = x$d, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list()), metabolites_intensity_cutoff_percentile = 20, metabolites_proportion_of_samples_below_cutoff = 0.5, metabolites_min_values_per_group = 4, metabolites_min_groups = 1))@metabolite_data$a; h(key, kind, " intensity filter ", dig(as.character(o$id)), " kept ", nrow(o)) } })
        try_say(paste0("S ", key, "protein correlation"), { r <- quiet(pearsonCorForSamplePairs(prot(x), tech_rep_remove_regex = NULL, correlation_group = "group")); h(key, "protein correlation pairs ", nrow(r), " ", dig(as.data.frame(r))) })
        for (omic in c("lipidomics", "metabolomics")) for (design in c("groups_all_features", "first_pass_nulls", "none")) try_say(paste0("S ", key, omic, " ", design), { o <- omicObj(omic, pools = if (g3n == "plain") 0L else 3L); d <- o@design_matrix; d$group[d$group == "Pool"] <- g3n; o@design_matrix <- mark(d); m <- omicOwner(omic, o); b0 <- omicsDeclarationBindings()[[omic]]
            pr <- if (design == "none") kit129OmicsRuvParameters("none", NULL, NULL) else kit129OmicsRuvParameters(design); r <- quiet(runWorkflowOmicsReferenceRuv(b0, m, pr, list())); da <- quiet(runWorkflowOmicsReferenceDaAnalysis(b0, m, r$reference, list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", full_format = "B_vs_A=groupB-groupA"))); st <- withWorkflowStateScope(m, function() readWorkflowExecutionComponents(m, r$reference, fields = b0$fields)); long <- as.data.frame(da$results[[if (omic == "lipidomics") "da_lipids_long" else "da_metabolites_long"]])
            h(key, omic, " ", design, " W ", dig(lapply(st@args$ruv_factors, function(z) z[c("W", "k", "ruv_k_estimate")])), " DA ", dig(long[vapply(long, is.numeric, NA)])); if (design == "groups_all_features") { op <- paste0(b0$prefix, "_ruv_diagnostics"); a <- diag(m, op, "after", "shuffle"); b <- diag(m, op, "after", "cheap"); h(key, omic, " diagnostics ", dig(lapply(a, function(z) z[c("d3", "d4")])), " ", dig(lapply(b, function(z) z[c("d2", "d5", "d6", "d7")]))); r2 <- quiet(getNegCtrlMetabAnova(o, ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20, ruv_qval_cutoff = .05, ruv_fdr_method = "BH")); h(key, omic, " control ANOVA ", dig(lapply(r2, unname))) } })
        for (design in c("groups_all_features", "first_pass_nulls", "legacy")) try_say(paste0("S ", key, "rna ", design), { f <- local({ real <- case; trxCase(5, 0, if (g3n == "plain") 0L else 3L, orthogonal = TRUE, env = parent.frame(2), role = FALSE) }); m <- f$owner
            if (g3n != "plain") { d <- f$d; d$group[d$group == "Pool"] <- g3n; dir <- withr::local_tempdir(); utils::write.table(data.frame(GeneID = rownames(f$counts), GeneName = rownames(f$counts), f$counts), file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); writeLines(c("contrasts", "a=grouptreated-groupcontrol"), file.path(dir, "contrast_strings.tab")) } else { d <- f$d; dir <- f$dir }
            withr::local_options(aud.levels = unique(d$group)); f <- trxOwner(withr::local_tempdir(), dir, design = mark(d)); m <- f$owner; quiet(runTrxReferenceExpressionFilter(m, list())); commitWorkflowOmicsStoreStep(m, "trx_qc_finalize", "trx_qc_complete", list(), "done")
            if (design == "legacy") quiet(runTrxReferenceRuvs(m, trxRuvGridParameters(), list())) else quiet(runTrxReferenceRuvs(m, NULL, list(), design_parameters = trxRuvDesignParameters(design, 1L, "user"))); r <- trxStateRuvs(m, getWorkflowStateReference(m)); lc <- trxSavedMatrix(m, trxProductValue(m, r$logcpm)$log_cpm)
            da <- quiet(runTrxReferenceDaAnalysis(m, getWorkflowStateReference(m), list(da_q_val_thresh = 0.05, treat_lfc_cutoff = 1), f$workflow$contrasts_tbl)); t <- da$results; h(key, "rna ", design, " genes ", nrow(lc), " logcpm ", dig(lc), " W ", dig(as.matrix(r$W)), " k ", r$k, " DA ", dig(rapply(t[!vapply(t, is.environment, NA)], function(z) signif(z, 10), classes = "numeric", how = "unlist")))
            if (design == "groups_all_features") { a <- diag(m, "trx_ruv_diagnostics", "after", "shuffle")$genes; b <- diag(m, "trx_ruv_diagnostics", "after", "cheap")$genes; h(key, "rna diagnostics ", dig(a[c("d3", "d4")]), " ", dig(b[c("d2", "d5", "d6", "d7")])) } })
        for (rule in c("all_features", "first_pass_drop_top_25")) try_say(paste0("S ", key, "limpa ", rule), { sim <- limpaCase(230L, 0, g3n != "plain"); sim$design$group[sim$design$group == "Pool"] <- g3n; sim$design <- mark(sim$design); out <- limpaRun(sim, rule, commit = rule == "all_features"); h(key, "limpa ", rule, " quantified ", dig(as.data.frame(out$q@protein_quant_table)), " W ", dig(plainW(out$value$W)), " controls ", dig(unname(out$value$controls)), " estimate ", out$value$ruv_k_estimate)
            if (rule == "all_features") { m <- out$manager; da <- quiet(withDIAStateScope(m, function() { f <- getDIAStateReference(m); kit129DaTable(m, computeDIAReferenceDaContrast(m, f, kit129DaStep(m, f, "B_vs_A=groupB-groupA"), "limpa")$run$value, "Protein.Ids") })); a <- diag(m, "normalization-ruv-diagnostics", "after", "shuffle", TRUE)$proteins; b <- diag(m, "normalization-ruv-diagnostics", "after", "cheap", TRUE)$proteins; h(key, "limpa DA ", dig(da), " diagnostics ", dig(a[c("d3", "d4")]), " ", dig(b[c("d2", "d5", "d6", "d7")])) } }) }
    expect_true(TRUE)
})
