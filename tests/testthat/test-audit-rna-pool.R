library(testthat)

# Independent audit probe: RNA projects whose pooled and QC samples have groups of their own. The tab's results are
# compared with edgeR and limma called here directly. It prints facts ("AUDP ..."). Synthetic data only.

audp <- function(...) cat("AUDP", paste(..., collapse = " "), "\n", file = stderr())
audpTry <- function(expr) tryCatch(expr, error = function(e) structure(paste0("<error> ", conditionMessage(e)), class = "audp_error"))

# Groups K1..Kn of `size`, pooled samples in "Pool", QC samples in "Ref"; batches b1/b2, the pools in `pool_batch`.
audpCorpus <- function(dir, groups = 3L, size = 4L, genes = 900L, pools = 3L, refs = 2L, pool_batch = NULL, first = FALSE,
                       ordinary = NULL, seed = 11L) {
    set.seed(seed)
    names_of <- paste0("K", seq_len(groups))
    runs <- unlist(lapply(names_of, function(g) paste0(g, "_", seq_len(size))))
    group <- rep(names_of, each = size)
    batch <- rep(rep_len(c("b1", "b2"), size), groups)
    extra <- c(if (pools) paste0("P", seq_len(pools)), if (refs) paste0("R", seq_len(refs)))
    design <- data.frame(Run = c(runs, extra), group = c(group, rep("Pool", pools), rep("Ref", refs)),
        replicates = c(rep(seq_len(size), groups), seq_along(extra)),
        sample_role = c(rep("sample", length(runs)), rep("pooled", pools), rep("qc", refs)),
        batch = c(batch, pool_batch %||% rep_len(c("b1", "b2"), length(extra))), stringsAsFactors = FALSE)
    if (!is.null(ordinary)) design$sample_role[design$group %in% setdiff(names_of, ordinary)] <- "qc"
    base <- stats::rgamma(genes, shape = 1.5, rate = 0.004)
    load <- stats::rnorm(genes, 0, 0.5)
    effect <- cbind(0, matrix(stats::rnorm(genes * (groups - 1L), 0, 0.9) * (stats::runif(genes * (groups - 1L)) < 0.15), genes))
    counts <- vapply(seq_len(nrow(design)), function(j) {
        g <- match(design$group[[j]], names_of)
        shift <- if (is.na(g)) rowMeans(effect) else effect[, g]
        stats::rnbinom(genes, size = 9, mu = base * exp(shift + load * (design$batch[[j]] == "b2") + 0.1 * stats::rnorm(1)) *
            if (is.na(g)) 2.5 else 1)
    }, numeric(genes))
    colnames(counts) <- design$Run
    utils::write.table(data.frame(GeneID = sprintf("GENE%05d", seq_len(genes)), GeneName = paste0("sym", seq_len(genes)), counts,
        check.names = FALSE), file.path(dir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    if (first) design <- design[c(which(design$group %in% c("Pool", "Ref")), which(!design$group %in% c("Pool", "Ref"))), ]
    utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
    writeLines(c("contrasts", sprintf("%s_vs_K1=group%s-groupK1", names_of[-1L], names_of[-1L])), file.path(dir, "contrast_strings.tab"))
    unique(design$group)
}

# The same fit by hand: TMM on every sample, the model on the ordinary ones.
audpOwn <- function(owner, contrast, test = "edgeR_QL", batch = FALSE) {
    object <- withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, NULL))
    table <- as.data.frame(object@count_data[[1L]])
    design <- as.data.frame(object@design_matrix)
    counts <- as.matrix(table[, as.character(design$Run)])
    rownames(counts) <- table$GeneID
    y <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")
    keep <- design$sample_role == "sample"
    y <- y[, keep]
    design <- design[keep, ]
    group <- factor(as.character(design$group))
    mm <- stats::model.matrix(~ 0 + group)
    colnames(mm) <- levels(group)
    w <- as.matrix(design[, startsWith(names(design), "W_"), drop = FALSE])
    if (batch) w <- cbind(w, batch = as.numeric(design$batch == "b2"))
    mm <- cbind(mm, w)
    v <- stats::setNames(rep(0, ncol(mm)), colnames(mm))
    v[contrast] <- c(1, -1)
    if (test == "limma_voom") {
        fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(limma::voom(y, mm), mm), v), trend = TRUE, robust = TRUE)
        top <- limma::topTable(fit, number = Inf, sort.by = "none")
        return(list(table = data.frame(GeneID = rownames(top), logFC = top$logFC, PValue = top$P.Value, FDR = top$adj.P.Val),
            terms = ncol(mm), samples = nrow(mm)))
    }
    if (test == "wilcoxon") {
        cpm <- edgeR::cpm(y)
        a <- which(group == contrast[[1L]])
        b <- which(group == contrast[[2L]])
        p <- apply(cpm, 1L, function(x) suppressWarnings(stats::wilcox.test(x[a], x[b], exact = FALSE)$p.value))
        lc <- edgeR::cpm(y, log = TRUE, prior.count = 2)
        return(list(table = data.frame(GeneID = rownames(cpm), logFC = rowMeans(lc[, a]) - rowMeans(lc[, b]), PValue = p,
            FDR = stats::p.adjust(p, "BH")), terms = ncol(mm), samples = nrow(mm)))
    }
    fit <- edgeR::glmQLFit(edgeR::estimateDisp(y, mm, robust = TRUE), mm, robust = TRUE)
    top <- edgeR::topTags(edgeR::glmQLFTest(fit, contrast = v), n = Inf, sort.by = "none")$table
    list(table = data.frame(GeneID = rownames(top), top[, c("logFC", "PValue", "FDR")]), terms = ncol(mm), samples = nrow(mm))
}

audpCompare <- function(label, long, owner, test = "edgeR_QL", batch = FALSE) {
    long <- as.data.frame(long)
    if (!nrow(long)) return(audp(label, test, "NO RESULTS"))
    for (comparison in unique(long$comparison)) {
        shown <- long[long$comparison == comparison, ]
        own <- audpOwn(owner, strsplit(comparison, "_vs_", fixed = TRUE)[[1L]], test, batch)
        at <- match(shown$GeneID, own$table$GeneID)
        gaps <- vapply(c("logFC", "PValue", "FDR"), function(x) max(abs(shown[[x]] - own$table[[x]][at])), 0)
        audp(label, test, comparison, "genes", nrow(shown), "of", nrow(own$table), "| model", own$samples, "samples,", own$terms,
            "terms | largest gap logFC, P, FDR:", paste(format(gaps, digits = 2), collapse = " "), "| FDR < 0.05:", sum(shown$FDR < 0.05))
        expect_true(all(gaps < 1e-8), info = paste(label, test, comparison))
    }
}

audpNotes <- function(out) paste(vapply(out$notes, function(n) paste0("[", n$type, "] ", n$message), ""), collapse = " | ")

audpProject <- function(corpus = list(), contrasts = NULL, env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    levels <- do.call(audpCorpus, c(list(dir), corpus))
    module_ci_trx_project(dir, contrasts = contrasts, env = env, levels = levels)
}

audpAgain <- function(session, test, click) {
    session$setInputs(`de-da_test` = test)
    session$setInputs(`de-run_da_analysis` = click)
    session$flushReact()
    shiny::isolate(session$userData$da$da_results_list)$da_genes_long
}

audpNorm <- list(none = list(ruv_mode = "automatic", ruv_design = "none"),
    groups = list(ruv_mode = "automatic", ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_user = 2),
    legacy = list(ruv_mode = "automatic", ruv_design = "legacy"),
    batch = list(ruv_mode = "automatic", ruv_design = "batch_in_model"))

for (first in c(FALSE, TRUE)) for (kind in names(audpNorm)) local({
    first <- first
    kind <- kind
    test_that(paste("AUDIT P1: three groups, Pool and Ref groups of their own", if (first) "first" else "last", kind), {
        withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
        fixture <- audpProject(list(first = first))
        before <- withWorkflowStateScope(fixture$owner, function() readTrxWorkflowState(fixture$owner, NULL))@args$group_levels
        seen <- new.env()
        out <- module_ci_trx_tabs_journey(fixture, norm = audpNorm[[kind]], summary = function(session, output, out) {
            seen$voom <- audpAgain(session, "limma_voom", 2L)
            seen$voom_owner <- NULL
        })
        label <- paste("P1", kind, if (first) "pools first" else "pools last")
        audp(label, "levels:", paste(before, collapse = ","), "| errors:", if (length(out$errors)) paste(out$errors, collapse = " ; ") else "none",
            "| status:", fixture$workflow$tab_status$differential_analysis)
        if (!NROW(out$da$da_genes_long)) audp(label, "notes:", audpNotes(out))
        audpCompare(label, out$da$da_genes_long, fixture$owner, batch = kind == "batch")
        audpCompare(label, seen$voom, fixture$owner, "limma_voom", batch = kind == "batch")
        after <- withWorkflowStateScope(fixture$owner, function() readTrxWorkflowState(fixture$owner, NULL))
        expect_identical(after@args$group_levels, before)
        expect_null(after@args$left_out_groups)
    })
})

test_that("AUDIT P2: the pools in a batch of their own, the batch in the model", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- audpProject(list(pool_batch = rep("bP", 5L)))
    out <- module_ci_trx_tabs_journey(fixture, norm = audpNorm$batch)
    audp("P2 pools in batch bP: errors:", paste(c(out$errors, "."), collapse = " "), "status:", fixture$workflow$tab_status$differential_analysis)
    if (!NROW(out$da$da_genes_long)) audp("P2 notes:", audpNotes(out))
    if (NROW(out$da$da_genes_long)) audpCompare("P2", out$da$da_genes_long, fixture$owner, batch = TRUE)
    expect_true(TRUE)
})

test_that("AUDIT P3: the rank test with two groups of nine and a pool group", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- audpProject(list(groups = 2L, size = 9L, refs = 0L))
    seen <- new.env()
    out <- module_ci_trx_tabs_journey(fixture, norm = audpNorm$none, summary = function(session, output, out)
        seen$rank <- audpAgain(session, "wilcoxon", 2L))
    audp("P3 errors:", paste(c(out$errors, "."), collapse = " "))
    audpCompare("P3", seen$rank, fixture$owner, "wilcoxon")
})

test_that("AUDIT P4: what is said with one ordinary group left, with no ordinary group, and with a comparison naming the pool", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    one <- audpProject(list(groups = 2L, ordinary = "K1"))
    out <- audpTry(module_ci_trx_tabs_journey(one, norm = audpNorm$none))
    audp("P4 one group left:", if (inherits(out, "audp_error")) out else paste(audpNotes(out), "| errors:", paste(out$errors, collapse = ";"),
        "| status:", one$workflow$tab_status$differential_analysis, "| rows:", NROW(out$da$da_genes_long)))
    pool <- audpProject(list(groups = 2L), contrasts = c("K2_vs_K1=groupK2-groupK1", "Pool_vs_K1=groupPool-groupK1"))
    out <- audpTry(module_ci_trx_tabs_journey(pool, norm = audpNorm$none))
    audp("P4 comparison with the pool group:", if (inherits(out, "audp_error")) out else paste(audpNotes(out), "| errors:",
        paste(out$errors, collapse = ";"), "| status:", pool$workflow$tab_status$differential_analysis, "| rows by comparison:",
        paste(names(table(out$da$da_genes_long$comparison)), table(out$da$da_genes_long$comparison), collapse = ",")))
    expect_true(TRUE)
})

test_that("AUDIT P5: the separate worker gives the same table, and the exports leave the pools out", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    run <- function(managed) {
        fixture <- audpProject(env = parent.frame())
        out <- module_ci_trx_tabs_journey(fixture, managed = managed, norm = audpNorm$groups, ruviii = "group")
        list(fixture = fixture, out = out)
    }
    here <- run(FALSE)
    audp("P5 in process: RUVIII:", here$out$ruviii_status, "| errors:", paste(c(here$out$errors, "."), collapse = " "))
    dir <- withr::local_tempdir()
    wrote <- audpTry(trxWriteIntegrationInput(transcriptomicsDeclarationBinding, here$fixture$owner, dir))
    audp("P5 integration input written:", wrote, paste(list.files(dir, recursive = TRUE), collapse = ","))
    for (file in list.files(dir, pattern = "sample|manifest", recursive = TRUE, full.names = TRUE)) {
        if (grepl("json$", file)) audp("P5", basename(file), "names the pools:", any(grepl("\"P1\"|\"R1\"", readLines(file, warn = FALSE))))
        if (grepl("parquet$", file)) audp("P5", basename(file), "samples:", paste(as.character(as.data.frame(arrow::read_parquet(file))[[1L]]), collapse = ","))
    }
    there <- run(TRUE)
    at <- function(x) as.data.frame(x)[order(x$comparison, x$GeneID), ]
    same <- isTRUE(all.equal(at(here$out$da$da_genes_long), at(there$out$da$da_genes_long), check.attributes = FALSE, tolerance = 1e-10))
    audp("P5 worker: errors:", paste(c(there$out$errors, "."), collapse = " "), "| rows:", NROW(there$out$da$da_genes_long), "| same table:", same)
    if (!NROW(there$out$da$da_genes_long)) audp("P5 worker notes:", audpNotes(there$out))
    expect_true(same)
})

# The session tests' own helpers, on a design with technical replicates and a pool group placed first.
audpSession <- new.env(parent = environment())
for (e in parse(testthat::test_path("test-ux-fix-trx-session.R"))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, audpSession)
}
audpSession$trxDeclarationsOwner <- eval(parse(text = sub('c("RPMI", "Sera")', 'c("Pool", "RPMI", "Sera")',
    paste(deparse(trxDeclarationsOwner), collapse = "\n"), fixed = TRUE))[[1L]], environment(trxDeclarationsOwner))

for (ruv in c(TRUE, FALSE)) local({
    ruv <- ruv
    test_that(paste("AUDIT P6: a session with a pool group, saved and loaded in a new process; RUV", ruv), {
        s <- audpSession
        s$trxSessionSkip()
        root <- withr::local_tempdir()
        corpus <- file.path(root, "corpus")
        dir.create(corpus)
        design <- s$trxSessionCorpus(corpus)
        counts <- utils::read.delim(file.path(corpus, "counts.tsv"), check.names = FALSE)
        set.seed(3L)
        for (run in c("P1a", "P1b", "P2a", "P2b")) counts[[run]] <- stats::rpois(nrow(counts), rowMeans(counts[, design$Run]))
        utils::write.table(counts, file.path(corpus, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        design$sample_role <- "sample"
        design <- rbind(data.frame(Run = c("P1a", "P1b", "P2a", "P2b"), group = "Pool", tech_rep_group = rep(c("P1", "P2"), each = 2L),
            sample_role = "pooled"), design)
        utils::write.table(design, file.path(corpus, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
        whole <- s$trxSessionNormalised(file.path(root, "a"), corpus, design, ruv)
        expected <- s$trxSessionFinish(whole$owner, whole$workflow$contrasts_tbl, whole$paths)
        audp("P6 RUV", ruv, "files:", length(expected$da_files), "| design rows:", nrow(expected$design), "| groups:",
            paste(unique(as.character(expected$design$group)), collapse = ","))
        exported <- s$trxSessionNormalised(file.path(root, "b"), corpus, design, ruv)
        s$trxSessionExport(exported)
        target <- file.path(root, "c")
        dir.create(file.path(target, "source"), recursive = TRUE)
        file.copy(list.files(exported$source_dir, pattern = "^filtered_session.*(tar|json)$", full.names = TRUE), file.path(target, "source"))
        actual <- callr::r(function(package, target) {
            pkgload::load_all(package, export_all = TRUE, helpers = TRUE, quiet = TRUE)
            helpers <- new.env(parent = globalenv())
            for (e in parse(file.path(package, "tests", "testthat", "test-ux-fix-trx-session.R")))
                if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
            project <- helpers$trxSessionEmptyProject(target)
            loaded <- shiny::isolate(loadTrxDaSession(project$session, project$workflow, project$tab, project$paths))
            owner <- project$workflow$state_manager
            levels <- withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_ruvs"))@args$group_levels
            list(status = loaded$status, message = loaded$message, levels = levels,
                result = helpers$trxSessionFinish(owner, project$workflow$contrasts_tbl, project$paths))
        }, list(package = trxDeclRoot(), target = target))
        audp("P6 RUV", ruv, "load:", actual$status, "| levels:", paste(actual$levels, collapse = ","))
        for (name in names(expected)) audp("P6 RUV", ruv, name, "same after the load:", identical(actual$result[[name]], expected[[name]]))
        expect_identical(actual$result$da_files, expected$da_files)
    })
})
