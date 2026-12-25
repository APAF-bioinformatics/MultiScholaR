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

g <- function(x) dig(rapply(as.list(x), function(z) signif(z, 9), classes = "numeric", how = "replace"))
numeric_only <- function(t) { t <- as.data.frame(t); t[vapply(t, is.numeric, NA)] }
opts <- function() withr::local_options(MultiScholaR.ruv_design_panel = TRUE, .local_envir = parent.frame())
# the page's own module observer on a state: what is shown, and the answer to a click on each approach
page <- function(label, omic, manager, route = NULL) { shown <- NULL; said <- character()
    testthat::local_mocked_bindings(updateRadioButtons = function(session, inputId, ..., selected = NULL) if (identical(inputId, "ruv_design")) shown <<- c(shown, selected), showNotification = function(ui, ...) said <<- c(said, as.character(ui)), .package = "shiny")
    design <- omicGuiConfig(omic)$norm$ruv_design; bus <- shiny::reactiveValues(state_manager = manager, state_update_trigger = 1)
    shiny::testServer(function(input, output, session) registerOmicNormRuvDesign(input, session, bus, design), { session$flushReact()
        for (z in c("groups_all_features", "technical_replicates", "batch_in_model")) { said <<- character(); shown <<- NULL; session$setInputs(ruv_design = z); session$flushReact(); say("P page ", label, " click ", z, ": ", if (length(said)) paste("REFUSED", substr(paste(said, collapse = " "), 1, 150)) else "taken", if (length(shown)) paste("; back to", shown)) } }) }
mode_design <- function(d, mode, id = "Run") { d$tech_rep_group <- as.character(d[[id]]); d$replicates <- seq_len(nrow(d)); p <- which(d$group == "Pool")
    if (mode %in% c("set", "real+set")) { d$tech_rep_group[p] <- "Pool_1"; d$replicates[p] <- 1L }
    if (mode == "real+set") { d$tech_rep_group[setdiff(seq_len(12), p)] <- paste0(d$group[seq_len(12)], "_", rep(rep(1:3, each = 2), 2)) }
    if (mode == "none") d <- d[d$group != "Pool", ]; d }
test_that("M1 each omic and approach: pools in one set, apart, absent", { opts()
    for (mode in c("set", "apart", "none", "real+set")) {
        for (a in c("groups_all_features", "first_pass_nulls", "technical_replicates", "counted", "legacy")) try_say(paste("M1 protein", a, mode), { x <- orthCase(3); x$d <- mode_design(x$d, mode); x$v <- x$v[, x$d$Run]
            pr <- switch(a, counted = protParam("groups_all_features", 1, "num_sv_be", "automatic"), legacy = kit129ProtParameters(), protParam(a, 1)); out <- protRun(prot(x), pr); w <- out$state@design_matrix
            wc <- grep("^W[0-9]+$", names(w)); say("M1 protein ", a, " ", mode, ": k ", out$value$best_k, " structure ", out$value$ruv_model$replicate_structure %||% "-", " W ", if (length(wc)) g(w[match(paste0(rep(c("a", "b"), each = 6), 1:6), w$Run), wc, drop = FALSE]) else "-", " DA ", g(numeric_only(out$table)))
            if (a == "groups_all_features") { say("M1 head reads replicates protein ", mode, " ", omicNormRuvHeadTechnicalReplicates(out$manager)); page(paste("protein", mode), "proteomics", out$manager) } })
        for (omic in c("lipidomics", "metabolomics")) for (a in c("groups_all_features", "first_pass_nulls", "technical_replicates", "counted")) try_say(paste("M1", omic, a, mode), { o <- omicObj(omic, pools = if (mode == "none") 0L else 3L); o@design_matrix <- mode_design(o@design_matrix, mode, "Sample_ID"); o@technical_replicate_id <- "tech_rep_group"; m <- omicOwner(omic, o); b0 <- omicsDeclarationBindings()[[omic]]
            if (a == "groups_all_features") { say("M1 head reads replicates ", omic, " ", mode, " ", omicNormRuvHeadTechnicalReplicates(m)); page(paste(omic, mode), omic, m) }
            pr <- kit129OmicsRuvParameters(if (a == "counted") "groups_all_features" else a); if (a == "technical_replicates") pr["ruv_grouping_variable"] <- list(NULL); if (a == "counted") { pr["ruv_k"] <- list(NULL); pr$ruv_k_rule <- "num_sv_be"; pr$ruv_k_seed <- 5L }
            r <- quiet(runWorkflowOmicsReferenceRuv(b0, m, pr, list())); st <- withWorkflowStateScope(m, function() readWorkflowExecutionComponents(m, r$reference, fields = b0$fields))
            da <- quiet(runWorkflowOmicsReferenceDaAnalysis(b0, m, r$reference, list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", full_format = "B_vs_A=groupB-groupA"))); long <- da$results[[if (omic == "lipidomics") "da_lipids_long" else "da_metabolites_long"]]
            say("M1 ", omic, " ", a, " ", mode, ": k ", paste(vapply(st@args$ruv_factors, function(z) paste(z$k, z$status), ""), collapse = ","), " structure ", r$value$ruv_replicate_structure, " W ", g(lapply(st@args$ruv_factors, function(z) z$W[grepl("^S", rownames(z$W)), , drop = FALSE])), " DA ", g(numeric_only(as.data.frame(long)))) })
        for (a in c("all_features", "first_pass_drop_top_25")) try_say(paste("M1 limpa", a, mode), { sim <- limpaCase(202L, 0, mode != "none"); sim$design <- mode_design(sim$design, mode); sim$design$group <- as.character(sim$design$group); out <- limpaRun(sim, a, commit = TRUE); m <- out$manager
            say("M1 limpa ", a, " ", mode, ": k ", ncol(out$value$W), " structure ", out$value$replicate_structure, " W ", g(out$value$W[!rownames(out$value$W) %in% sim$design$Run[sim$design$group == "Pool"], , drop = FALSE]), " reads replicates ", omicNormRuvHeadTechnicalReplicates(m))
            da <- quiet(withDIAStateScope(m, function() { f <- getDIAStateReference(m); kit129DaTable(m, computeDIAReferenceDaContrast(m, f, kit129DaStep(m, f, "B_vs_A=groupB-groupA"), "limpa")$run$value, "Protein.Ids") })); say("M1 limpa DA ", a, " ", mode, " ", g(numeric_only(da))) })
    }
    expect_true(TRUE)
})
test_that("M2 other counts shown over every row", { opts()
    x <- orthCase(3); d <- mode_design(x$d, "apart"); txt <- function(t) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(t), collapse = " ")))
    for (z in c("with pools", "ordinary only")) { dd <- if (z == "with pools") d else omicsOrdinaryRows(d); say("M2 Design page line, ", z, ": ", substr(txt(daPlannedResidualDfTags(dd, "~ 0 + group", "proteins")), 1, 250))
        e <- daModelResidualDfPlanned(dd, "~ 0 + group", 1, "group"); say("M2 planned after RUV, ", z, ": ", e$residual_df)
        say("M2 RUV result line, ", z, ": ", substr(txt(omicNormRuvPlannedDfTags(list(design = "groups_all_features", assays = list(all = list(applied = TRUE, k = 1L))), list(design = dd, group_id = "group"), omicGuiRuvTexts("proteins"), "proteins")), 1, 250)) }
    # a batch that holds the pools only, and a batch confounded among ordinary samples with pools joining it
    for (w in c("pools in their own batch", "confounded, pools in both batches", "pools without a batch")) for (route in c("proteomics", "lipidomics")) try_say(paste("M2 batch", w, route), { b <- switch(w, "pools in their own batch" = c(rep(c("1", "2"), 6), "3", "3", "3"), "confounded, pools in both batches" = c(rep("1", 6), rep("2", 6), "1", "2", "1"), c(rep(c("1", "2"), 6), NA, NA, NA))
        if (route == "proteomics") { y <- x; y$d <- mode_design(y$d, "apart"); y$d$batch <- b; m <- kit129ProtStore(object = prot(y)) } else { o <- omicObj("lipidomics"); o@design_matrix <- mode_design(o@design_matrix, "apart", "Sample_ID"); o@design_matrix$batch <- b; m <- omicOwner("lipidomics", o) }
        q <- omicNormRuvHeadBatchDeclaration(m); say("M2 page batch, ", route, ", ", w, ": declared ", q$declared, " class ", q$class); page(paste(route, w), route, m) })
    expect_true(TRUE)
})
test_that("N1 the real control methods", { opts()
    run <- function(o, omic) if (omic == "protein") quiet(getNegCtrlProtAnova(o, ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20)) else quiet(getNegCtrlMetabAnova(o, ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20, ruv_qval_cutoff = .05, ruv_fdr_method = "BH"))
    make <- function(omic, name, role, shift = 0) { if (omic == "protein") { x <- case(9, missing = FALSE, two = TRUE); x$v[100:160, 13:15] <- x$v[100:160, 13:15] + 3 + shift * rnorm(61 * 3); o <- prot(x) } else { o <- omicObj(omic); s <- if (omic == "lipidomics") "lipid_data" else "metabolite_data"; if (shift) methods::slot(o, s) <- lapply(methods::slot(o, s), function(t) { for (p in paste0("P", 1:3)) t[[p]] <- t[[p]] + shift * rnorm(nrow(t)); t }) }
        d <- o@design_matrix; d$group[d$group == "Pool"] <- name; d$sample_role <- if (role == "none") NULL else if (role == "ordinary") "sample" else ifelse(d$group == name, "pooled", "sample"); o@design_matrix <- d; o }
    for (omic in c("protein", "lipidomics", "metabolomics")) { set.seed(1); r <- list(ord_Pool = run(make(omic, "Pool", "ordinary"), omic), ord_Third = run(make(omic, "Third", "ordinary"), omic), undeclared_Third = run(make(omic, "Third", "none"), omic), undeclared_Pool = run(make(omic, "Pool", "none"), omic), marked_Pool = run(make(omic, "Pool", "pooled"), omic), marked_Third = run(make(omic, "Third", "pooled"), omic), marked_changed_values = run(make(omic, "Pool", "pooled", shift = 5), omic))
        say("N1 ", omic, ": ", paste(names(r), vapply(r, function(z) dig(lapply(as.list(z), unname)), ""), collapse = "; ")) }
    expect_true(TRUE)
})
