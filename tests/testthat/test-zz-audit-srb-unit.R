# Probe of the independent audit (not for merging): VAL-1257, pooled samples out of cutoffs, RUV estimate and integration input.
library(testthat)
say <- function(...) message("AUDIT ", ...)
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

test_that("P1 classic proteomics on the run path: normalisation, factors, estimate, DA against own code", {
    skip_if_not(HEAD)
    for (seed in 1:3) try_say("P1", {
        x <- case(seed, two = seed == 3); ord <- x$d$sample_role == "sample"
        for (rule in c("user", "num_sv_be")) {
            out <- protRun(prot(x), protParam("groups_all_features", 2, rule, if (rule == "user") "manual" else "automatic"))
            nv <- mat(out$normalised); own <- limma::normalizeQuantiles(x$v)
            say("P1 seed ", seed, " ", rule, " normalised table (15 columns, pooled in) gap to own ", g3(nv - own[rownames(nv), colnames(nv)]), "; gap when pooled are left out of it ", g3(nv[, ord] - limma::normalizeQuantiles(x$v[, ord])[rownames(nv), ]))
            cc <- nv[rowSums(is.na(nv[, ord])) == 0, ord]; est <- function(m, g) { set.seed(5); sva::num.sv(m, model.matrix(~ factor(g)), method = "be") }
            d <- out$state@design_matrix; W <- as.matrix(d[, grep("^W[0-9]+$", names(d)), drop = FALSE]); k <- ncol(W)
            say("P1 seed ", seed, " ", rule, " k ", out$value$best_k, " estimate recorded ", out$value$ruv_result$ruv_k_estimate, "; own estimate on ordinary ", est(cc, x$d$group[ord]), ", on all with Pool as a group ", est(nv[rowSums(is.na(nv)) == 0, ], x$d$group))
            if (!k) next
            say("P1 factors: gap of the ordinary rows' space to own ", span(W[ord, , drop = FALSE], ownW(nv, x$d$group, k)[ord, ]), "; own with pooled in the estimate ", span(W[ord, , drop = FALSE], ownW(nv, x$d$group, k, ordinary = rep(TRUE, 15))[ord, ]), "; pooled rows have factors ", all(is.finite(W[!ord, ])))
            o <- ownDA(nv[, ord], x$d$group[ord], W[ord, , drop = FALSE]); at <- match(out$table$Protein.Group, names(o$b))
            say("P1 DA rows ", nrow(out$table), " logFC gap ", g3(out$table$logFC - o$b[at]), " P gap ", g3(out$table$raw_pvalue - o$p[at]), "; W on tested table ", identical(sort(out$table$Protein.Group), sort(rownames(nv))))
        }
    })
    expect_true(TRUE)
})

test_that("P2 the diagnostics and the recorded estimate on one run, proteomics", {
    skip_if_not(HEAD)
    for (seed in c(1, 3, 4)) try_say("P2", {
        x <- case(seed, two = seed == 3); out <- protRun(prot(x), protParam("groups_all_features", 1), commit = TRUE); m <- out$manager
        ask <- function(stage, part) { d <- quiet(withWorkflowStateScope(m, function() computeWorkflowDiaRuvDiagnosticsAction(m, list(operation = "normalization-ruv-diagnostics",
            parameters = list(stage = stage, part = part, requested = TRUE), input_references = list(state = getWorkflowStateReference(m))), NULL)$display)); if (!is.null(d$message)) stop(d$message); acceptRuvDiagnosticsProduct(m, d) }
        a <- ask("after", "shuffle")$assays$proteins; b <- ask("after", "cheap")$assays$proteins
        say("P2 seed ", seed, " estimate recorded beside k ", out$value$ruv_result$ruv_k_estimate, "; diagnostics D3 status ", a$d3$status, " k ", a$d3$k, "; samples in its estimate ", a$d3$estimate$samples, " (ordinary 12)")
        say("P2 seed ", seed, " D6 samples ", length(b$d6$samples), " groups ", b$d6$groups, "; D7 status ", b$d7$status, " names ", paste(names(b$d7), collapse = ","))
        say("P2 seed ", seed, " D7 pairs ", paste(utils::capture.output(print(b$d7$pairs)), collapse = " / "))
        i <- quiet(withDIAStateScope(m, function() protIntegrationInputSource(m))); say("P2 integration input samples ", paste(as.character(i$samples$Run), collapse = ","), "; matrix ", paste(setdiff(names(i$matrix), "feature_id"), collapse = ","), "; corrected ", paste(setdiff(names(i$corrected), "feature_id"), collapse = ","), "; left out ", length(i$manifest$left_out_samples))
        ord <- x$d$sample_role == "sample"; d <- out$state@design_matrix; W <- as.matrix(d[, "W1", drop = FALSE]); rownames(W) <- d$Run
        own <- ruvDiagD7(mat(out$normalised)[, ord], x$d$group[ord], W[ord, , drop = FALSE], technical_replicates = FALSE, noise_shuffled = NA_real_)
        say("P2 seed ", seed, " D7 on the samples the test uses ", paste(utils::capture.output(print(own$pairs)), collapse = " / "))
        say("P2 seed ", seed, " association recorded ", signif(out$value$ruv_result$ruv_group_association$ruv_group_association, 4), "; on ordinary rows ", signif(ruvFactorGroupAssociations(W[ord, , drop = FALSE], x$d$group[ord]), 4), "; on all rows, Pool its own group ", signif(ruvFactorGroupAssociations(W, x$d$group), 4))
    })
    expect_true(TRUE)
})

test_that("P3 first-pass controls: the refusal when the factors follow the groups", {
    skip_if_not(HEAD)
    for (tie in c(2, 4)) for (pools in c(0L, 3L)) try_say(sprintf("P3 tie %s pools %d", tie, pools), {
        x <- case(11, pools = 3L, tie = tie, drift = 1, missing = FALSE); if (!pools) x <- list(v = x$v[, 1:12], d = x$d[1:12, ])
        out <- protRun(prot(x), protParam("first_pass_nulls", 1)); f <- out$value$ruv_result$ruv_first_pass
        say("P3 tie ", tie, " pools ", pools, ": RAN; correlation ", signif(f$ruv_design_correlation, 3), " outcome ", f$ruv_design_correlation_outcome, " refusal domain ", f$ruv_design_correlation_refusal_domain, " groups ", f$ruv_design_correlation_groups, "; significant at 5% ", sum(out$table$fdr_qvalue < .05), " of which unchanged ", sum(out$table$fdr_qvalue < .05 & !out$table$Protein.Group %in% rownames(x$v)[1:60]), "; changed found ", sum(out$table$fdr_qvalue < .05 & out$table$Protein.Group %in% rownames(x$v)[1:60]))
    })
    expect_true(TRUE)
})

omicObj <- function(omic, seed = 129L, pools = 3L) {
    o <- kit129OmicsObject(omic, seed = seed); slot <- if (omic == "lipidomics") "lipid_data" else "metabolite_data"
    if (pools) { set.seed(seed); methods::slot(o, slot) <- lapply(methods::slot(o, slot), function(t) { m <- as.matrix(as.data.frame(t)[, sprintf("S%02d", 1:12)]); h <- rnorm(nrow(m))
        for (i in seq_len(pools)) t[[paste0("P", i)]] <- rowMeans(m, na.rm = TRUE) + rnorm(1, 0, 3) * h + rnorm(nrow(m), 0, .4); t })
        d <- o@design_matrix; o@design_matrix <- rbind(d, data.frame(Sample_ID = paste0("P", seq_len(pools)), group = "Pool")); o@design_matrix$sample_role <- c(rep("sample", 12), rep("pooled", pools)) }
    o
}
test_that("P4 lipids and metabolites: factors, estimate, DA, integration input, diagnostics", {
    skip_if_not(HEAD)
    realObj <- kit129OmicsObject
    for (omic in c("lipidomics", "metabolomics")) for (rule in c("user", "num_sv_be")) try_say(paste("P4", omic, rule), {
        o <- omicObj(omic); slot <- if (omic == "lipidomics") "lipid_data" else "metabolite_data"; root <- withr::local_tempdir()
        fixture <- if (omic == "lipidomics") lipidDeclarationsOwner(root, object = o) else metabDeclarationsOwner(root, object = o); owner <- fixture$owner; withr::defer(closeDIAStateAdapter(owner))
        binding <- omicsDeclarationBindings()[[omic]]
        ruv <- quiet(runWorkflowOmicsReferenceRuv(binding, owner, kit129OmicsRuvParameters(ruv_k = if (rule == "user") 1L, ruv_k_rule = rule), list()))
        da <- quiet(runWorkflowOmicsReferenceDaAnalysis(binding, owner, ruv$reference, list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", full_format = "B_vs_A=groupB-groupA")))
        long <- as.data.frame(da$results[[if (omic == "lipidomics") "da_lipids_long" else "da_metabolites_long"]]); id <- if (omic == "lipidomics") "lipid_id" else "metabolite_id"
        st <- withWorkflowStateScope(owner, function() readWorkflowExecutionComponents(owner, ruv$reference, fields = binding$fields)); g <- o@design_matrix$group; ord <- 1:12
        for (assay in c("pos", "neg")) { t <- as.data.frame(methods::slot(o, slot)[[assay]]); v <- as.matrix(t[, o@design_matrix$Sample_ID]); rownames(v) <- t$database_identifier
            r <- st@args$ruv_factors[[assay]]; W <- r$W; k <- NCOL(W); cc <- v[rowSums(is.na(v[, ord])) == 0, ord]; set.seed(RUV_FACTOR_COUNT_SEED)
            say("P4 ", omic, " ", rule, " ", assay, " k ", r$k, " estimate recorded ", r$ruv_k_estimate %||% ruv$value$ruv_k_estimate[[assay]], " own (ordinary) ", sva::num.sv(cc, model.matrix(~ factor(g[ord])), method = "be"))
            if (is.null(W)) next
            say("P4 factor space gap ", span(W[ord, , drop = FALSE], ownW(v, g, k)[ord, ]), "; with pooled in the estimate ", span(W[ord, , drop = FALSE], ownW(v, g, k, ordinary = rep(TRUE, 15))[ord, ]))
            w <- W[ord, , drop = FALSE]; a <- long[long$assay == assay, ]; for (tr in c(TRUE)) { own <- ownDA(v[, ord], g[ord], w, ref = "A"); at <- match(a[[id]], names(own$b)); say("P4 DA rows ", nrow(a), " logFC gap ", g3(a$logFC - own$b[at]), " P gap ", g3(a$P.Value - own$p[at])) } }
        i <- quiet(withWorkflowStateScope(owner, function() omicsIntegrationInputSource(binding, owner))); say("P4 integration input samples ", paste(as.character(i$samples[[1]]), collapse = ","), "; matrix columns ", paste(setdiff(names(i$matrices[[1]]), "feature_id"), collapse = ","), "; corrected ", paste(names(i$corrected[[1]]), collapse = ","), "; left out ", length(i$manifest$left_out_samples))
        dv <- quiet(withWorkflowStateScope(owner, function() ruvDiagnosticsObjectInputs(st))); say("P4 diagnostics read samples ", ncol(dv$assays$pos$values))
    })
    expect_true(TRUE)
})

test_that("P5 DIA with limpa: factors, estimate and DA against own limpa code", {
    skip_if_not(HEAD); skip_if_not_installed("limpa"); skip_if_not_installed("fastlimpadpc")
    try_say("P5", {
        sim <- kit129LimpaSimulate(129L, proteins = 150L, per_group = 5L, groups = 3L); sim$design$sample_role <- ifelse(sim$design$group == "C", "pooled", "sample"); sim$design$tech_rep_group <- sim$design$Run
        q <- quiet(kit129LimpaQuantify(sim, "fastlimpadpc")); ord <- sim$design$sample_role == "sample"; g <- ifelse(ord, sim$design$group, "Pool")
        for (control in c("all_features", "first_pass_least_changed")) try_say(paste("P5", control), {
            p <- resolveDIARuvCovariatesParameters(list(), "group", ruv_control_rule = control, ruv_k_rule = "user", ruv_k = 1, ruv_k_seed = 77L)
            manager <- kit129LimpaManager(q); out <- quiet(withDIAStateScope(manager, function() { run <- computeDIAReferenceRuvCovariates(manager, getDIAStateReference(manager), p); f <- run$value$final
                da <- computeDIAReferenceDaContrast(manager, f, kit129DaStep(manager, f, "B_vs_A=groupB-groupA"), "limpa")$run$value; list(v = run$value, s = readDIAExecutionComponents(manager, f), t = kit129DaTable(manager, da, "Protein.Ids")) }))
            el <- out$s@args$limpa_dpc_quant_results$quantified_elist; W <- as.matrix(out$v$W); ctl <- names(which(out$v$controls)); cc <- el$E[, ord]
            set.seed(77); say("P5 ", control, " k ", out$v$best_k, " estimate ", out$v$ruv_k_estimate, " own ", sva::num.sv(cc, model.matrix(~ factor(g[ord])), method = "be"), "; controls ", length(ctl))
            say("P5 factor space gap ", span(W[ord, , drop = FALSE], ownW(el$E, g, 1, if (length(ctl)) ctl)[ord, , drop = FALSE]))
            x <- model.matrix(~ factor(g[ord]) + W[ord, ]); f <- limpa::dpcDE(el[, ord], x, plot = FALSE); f <- limma::eBayes(f, trend = TRUE, robust = TRUE); at <- match(out$t$Protein.Ids, rownames(f$coefficients))
            say("P5 DA rows ", nrow(out$t), " logFC gap ", g3(out$t$logFC - f$coefficients[at, 2]), " P gap ", g3(out$t$raw_pvalue - f$p.value[at, 2]))
        })
    })
    expect_true(TRUE)
})

test_that("P6 transcriptomics: controls, estimate, factors and DA against own code", {
    skip_if_not(HEAD); skip_if_not_installed("RUVSeq")
    for (seed in 1:2) try_say("P6", {
        set.seed(seed); x <- case(seed, missing = FALSE, drift = 1.5); mu <- 2^((x$v - 22) / 2 + 7); counts <- matrix(rnbinom(length(mu), mu = pmin(mu, 1e5), size = 20) + 1L, nrow(mu), dimnames = dimnames(mu)); storage.mode(counts) <- "integer"
        d <- x$d; d$group <- factor(d$group, c("control", "treated", "Pool")); rownames(d) <- d$Run; ord <- d$sample_role == "sample"; lc <- quiet(trxTmmLogCpm(counts, d$group))$log_cpm_tmm; own_lc <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)), log = TRUE)
        say("P6 TMM log-CPM gap to own with pooled in ", g3(lc - own_lc))
        for (design in c("groups_all_features", "first_pass_nulls")) try_say(paste("P6", design), {
            ch <- quiet(trxChooseRuvDesign(list(counts = counts, design = d), trxRuvDesignParameters(design, NULL, "num_sv_be"), log_cpm = lc)); set.seed(RUV_FACTOR_COUNT_SEED)
            say("P6 ", design, " k ", ch$chosen$k, " own estimate (ordinary) ", sva::num.sv(lc[, ord], model.matrix(~ droplevels(d$group[ord])), method = "be"), " controls ", length(ch$chosen$control_genes))
            k <- max(1L, ch$chosen$k); fit <- quiet(trxRuvFactors(counts, lc, d, ch$chosen$control_genes, k, "RUVs")); W <- as.matrix(fit$W)
            uq <- EDASeq::betweenLaneNormalization(counts, which = "upper"); ow <- RUVSeq::RUVs(uq[, ord], ch$chosen$control_genes, k, RUVSeq::makeGroups(as.character(d$group[ord])))$W
            say("P6 factor space gap ", span(W[ord, , drop = FALSE], ow))
            tab <- quiet(trxDaApply(trxDaFit(fit$ruvs_counts, fit$pdata, trxDaFormula(fit$pdata)), "a=grouptreated-groupcontrol"))$results[[1L]]$top_table
            y <- edgeR::calcNormFactors(edgeR::DGEList(counts))[, ord]; m <- model.matrix(~ droplevels(d$group[ord]) + W[ord, , drop = FALSE]); o <- edgeR::topTags(edgeR::glmQLFTest(edgeR::glmQLFit(edgeR::estimateDisp(y, m, robust = TRUE), m, robust = TRUE), coef = 2), n = Inf, sort.by = "none")$table
            say("P6 DA logFC gap ", g3(tab$logFC - o[rownames(tab), "logFC"]), " P gap ", g3(tab$PValue - o[rownames(tab), "PValue"]))
        })
    })
    expect_true(TRUE)
})

test_that("P7 cutoffs and missingness: marked pooled samples against the data without them", {
    skip_if_not(HEAD)
    bad <- c(prot = 0, low = 0, lip = 0, met = 0, pepint = 0, pepmiss = 0, protrep = 0); cut <- 0; err <- character()
    t1 <- function(name, f) tryCatch(if (!isTRUE(f())) bad[[name]] <<- bad[[name]] + 1, error = function(e) err <<- unique(c(err, paste(name, conditionMessage(e)))))
    for (seed in 1:25) { set.seed(seed); p <- sample(1:6, 1); runs <- c(paste0("A", 1:4), paste0("B", 1:4), paste0("P", 1:p)); n <- 80
        d <- data.frame(Run = runs, group = c(rep("A", 4), rep("B", 4), sample(c("Pool", "A"), p, TRUE)), stringsAsFactors = FALSE); d$replicates <- ave(1:nrow(d), d$group, FUN = seq_along); d$sample_role <- c(rep("sample", 8), rep("pooled", p)); d$tech_rep_group <- d$Run; o <- d[1:8, ]
        v <- matrix(2^rnorm(n * nrow(d), 10, 2), n, dimnames = list(sprintf("f%02d", 1:n), runs)); v[, -(1:8)] <- v[, -(1:8)] * 2^-3; v[sample(length(v), length(v) * .35)] <- NA
        w <- data.frame(id = rownames(v), v, row.names = NULL)
        f <- function(dd) sort(quiet(removeRowsWithMissingValuesPercentHelper(w[, c("id", dd$Run)], cols = "id", design_matrix = dd, sample_id = Run, row_id = id, grouping_variable = group, groupwise_percentage_cutoff = missingValueCutoffs(dd, 2, 2)$groupwise_cutoff, max_groups_percentage_cutoff = missingValueCutoffs(dd, 2, 2)$max_groups_cutoff, proteins_intensity_cutoff_percentile = 20, temporary_abundance_column = "q"))$id)
        t1("prot", function() identical(f(d), f(o)))
        t1("low", function() identical(unname(lowIntensityGroupsByProtein(w, d, "id", "Run", "group", 20)), unname(lowIntensityGroupsByProtein(w[, c("id", o$Run)], o, "id", "Run", "group", 20))))
        for (kind in c("lip", "met")) t1(kind, function() { r <- function(dd) { tb <- list(a = w[, c("id", dd$Run)]); if (kind == "lip") quiet(lipidIntensityFiltering(methods::new("LipidomicsAssayData", lipid_data = tb, lipid_id_column = "id", design_matrix = dd, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list()), lipids_intensity_cutoff_percentile = 20, lipids_proportion_of_samples_below_cutoff = 0.5, lipids_min_values_per_group = 2, lipids_min_groups = 1))@lipid_data$a$id else
            quiet(metaboliteIntensityFiltering(methods::new("MetaboliteAssayData", metabolite_data = tb, metabolite_id_column = "id", design_matrix = dd, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list()), metabolites_intensity_cutoff_percentile = 20, metabolites_proportion_of_samples_below_cutoff = 0.5, metabolites_min_values_per_group = 2, metabolites_min_groups = 1))@metabolite_data$a$id }; identical(as.character(r(d)), as.character(r(o))) })
    }
    say("P7 random designs where marking differs from leaving out (of 25): ", paste(names(bad), bad, collapse = ", "), if (length(err)) paste(" errors:", paste(unique(substr(err, 1, 200)), collapse = " | ")))
    expect_true(TRUE)
})

test_that("P8 a single pooled sample and automatic controls; a batch that holds only pooled samples", {
    skip_if_not(HEAD)
    try_say("P8 lipid controls, one pooled sample in its own group", { o <- omicObj("lipidomics", pools = 1L); r <- quiet(getNegCtrlMetabAnova(o, ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20, ruv_qval_cutoff = .05, ruv_fdr_method = "BH")); say("P8 one pooled: controls per assay ", paste(vapply(r, function(z) sum(z), 0), collapse = ",")) })
    try_say("P8 lipid controls, without it", { o <- omicObj("lipidomics", pools = 0L); r <- quiet(getNegCtrlMetabAnova(o, ruv_grouping_variable = "group", percentage_as_neg_ctrl = 20, ruv_qval_cutoff = .05, ruv_fdr_method = "BH")); say("P8 none: controls per assay ", paste(vapply(r, function(z) sum(z), 0), collapse = ",")) })
    x <- case(2); x$d$batch <- c(rep(c("1", "2"), 6), rep("3", 3))
    for (which in list(all = x$d, ordinary = omicsOrdinaryRows(x$d))) try_say("P8 batch", { assertProtRuvBatchEstimable(which, "group"); say("P8 batch estimable on ", nrow(which), " rows") })
    for (design in c("batch_in_model", "groups_all_features_batch")) try_say(paste("P8 run", design), { pr <- if (design == "batch_in_model") utils::modifyList(protParam(design, 1), list(ruv_mode = "skip")) else protParam(design, 1); pr$ruv_batch_column <- "batch"; if (design == "batch_in_model") pr["ruv_k_rule"] <- list(NULL); out <- protRun(prot(x), pr); say("P8 ", design, " ran, k ", out$value$best_k) })
    expect_true(TRUE)
})

test_that("P9 without marks: hashes on base and head", {
    x <- case(5, pools = 0L); x$d$sample_role <- NULL; y <- case(6); y$d$sample_role <- NULL
    for (nm in c("plain", "Pool_group_unmarked")) { z <- if (nm == "plain") x else y
        for (ds in list(c("groups_all_features", "user"), c("groups_all_features", "num_sv_be"), c("first_pass_nulls", "user"))) try_say(paste("P9", nm, ds[[1]]), {
            out <- protRun(prot(z), protParam(ds[[1]], 1, ds[[2]], if (ds[[2]] == "user") "manual" else "automatic")); say("P9 HASH prot ", nm, " ", paste(ds, collapse = "/"), " state ", dig(list(out$state@protein_quant_table, out$state@design_matrix)), " table ", dig(out$table), " result ", dig(out$value$ruv_result)) })
        try_say("P9 legacy", { out <- protRun(prot(z), kit129ProtParameters()); say("P9 HASH prot ", nm, " legacy ", dig(list(out$state@protein_quant_table, out$state@design_matrix)), " table ", dig(out$table)) })
        try_say("P9 auto", { pr <- kit129ProtParameters("automatic", NULL); pr[c("auto_percentage_min", "auto_percentage_max", "separation_metric", "k_penalty_weight", "adaptive_k_penalty")] <- list(5, 10, "max_difference", 0.5, TRUE); out <- protRun(prot(z), pr); say("P9 HASH prot ", nm, " legacy automatic ", dig(out$state@protein_quant_table), " k ", out$value$best_k, " table ", dig(out$table)) })
        try_say("P9 trx", { mu <- 2^((z$v[rowSums(is.na(z$v)) == 0, ] - 22) / 2 + 7); set.seed(3); counts <- matrix(rnbinom(length(mu), mu = pmin(mu, 1e5), size = 20) + 1L, nrow(mu), dimnames = dimnames(mu)); storage.mode(counts) <- "integer"; d <- z$d; d$group <- factor(d$group); rownames(d) <- d$Run; lc <- quiet(trxTmmLogCpm(counts, d$group))$log_cpm_tmm
            for (m in c("RUVs", "RUVg")) { f <- quiet(trxRuvFactors(counts, lc, d, rownames(counts)[100:200], 1L, m)); say("P9 HASH trx ", nm, " ", m, " ", dig(list(as.matrix(f$W), f$log_cpm_ruvs))) }
            say("P9 HASH trx ", nm, " RUVIII ", dig(quiet(trxRuviii(lc, d, rownames(counts)[100:200], 1L)))); say("P9 HASH trx ", nm, " grid ", dig(quiet(trxRuvGrid(counts, lc, d))$grid_summary)) })
    }
    for (omic in c("lipidomics", "metabolomics")) for (rule in c("num_sv_be", "user")) for (design in c("groups_all_features", "first_pass_nulls")) try_say(paste("P9", omic), { o <- kit129OmicsObject(omic); r <- quiet(runOmicsRuvFactors(o, design, if (rule == "user") 1L, rule)); say("P9 HASH ", omic, " ", design, " ", rule, " ", dig(r$factors)) })
    try_say("P9 limpa", { sim <- kit129LimpaSimulate(130L, proteins = 100L, per_group = 5L); q <- quiet(kit129LimpaQuantify(sim, "fastlimpadpc")); p <- resolveDIARuvCovariatesParameters(list(), "group", ruv_control_rule = "all_features", ruv_k_seed = 77L); saved <- list()
        v <- quiet(diaRuvCovariatesOperation("declared")$kernel(q, p, list(checkpoint = function(value, label, from = NULL) { saved[[label]] <<- value; label }))); say("P9 HASH limpa quant ", dig(q@protein_quant_table), " W ", dig(v$W), " k ", v$best_k) })
    expect_true(TRUE)
})
