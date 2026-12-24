# Probe of the independent audit (not for merging): pooled, QC, blank and empty samples.
library(testthat)
say <- function(...) message("AUDIT ", ...)
quiet <- function(expr) { value <- NULL; utils::capture.output(value <- suppressWarnings(suppressMessages(expr))); value }
try_say <- function(label, expr) tryCatch(expr, error = function(e) say(label, " ERROR ", gsub("\\s+", " ", conditionMessage(e))))

protObject <- function(values, design, args = list(globalParameters = list(workflow_type = "LFQ"))) {
    ids <- rownames(values)
    ProteinQuantitativeData(protein_quant_table = data.frame(Protein.Ids = ids, values, check.names = FALSE, row.names = NULL),
        design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
        protein_id_column = "Protein.Ids", protein_id_table = data.frame(Protein.Ids = ids), args = args)
}
runFilters <- function(object, type = "LFQ", reps = 2L, groups = 2L) {
    root <- tempfile("audit-"); dir.create(root)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "audit", type), WorkflowState$new(audit_enabled = FALSE))
    on.exit(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType(type)
    paths <- list(protein_qc_dir = file.path(root, "pqc"), time_dir = file.path(root, "time"))
    for (p in paths) dir.create(p)
    manager$.context$experiment_paths <- paths
    setDIAStepProvenance(manager, "design_builder", fixed = list(pivot = "protein x run", transform = "log2(x); 0 missing"))
    manager$saveState("protein_s4_initial", object, list(), "design")
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list())))
    text <- NULL
    quiet(withDIAStateScope(manager, function() {
        out <- computeDIAReferenceProteinIntensityFilter(manager, getDIAStateReference(manager), list(strict_mode = FALSE,
            min_reps_per_group = reps, min_groups = groups, proteins_intensity_cutoff_percentile = 1))
        text <<- out$text
        finishDIAReferenceProteinStep(workflow, out, publish = FALSE)
    }))
    list(ids = manager$getState("protein_intensity_filtered")@protein_quant_table$Protein.Ids, text = text)
}

test_that("U1 protein intensity filter: pooled samples and the cutoffs", {
    set.seed(11L)
    mk <- function(special) {
        design <- data.frame(Run = c(paste0("A", 1:3), paste0("B", 1:3), names(special)),
            group = c(rep("A", 3), rep("B", 3), unname(special)), stringsAsFactors = FALSE)
        design$replicates <- ave(seq_len(nrow(design)), design$group, FUN = seq_along)
        v <- matrix(20 + rnorm(60 * nrow(design)), 60, dimnames = list(sprintf("P%02d", 1:60), design$Run))
        v[1:10, c("A2", "A3", "B2", "B3")] <- NA      # one value per real group
        v[11:20, c("B1", "B2", "B3")] <- NA           # only in A
        v[21:25, 1:6] <- NA                           # only in the pooled samples
        design$sample_role <- c(rep("sample", 6), rep("pooled", length(special)))
        list(v = v, design = design)
    }
    for (case in list(six_pooled = setNames(rep("Pool", 6), paste0("P", 1:6)), three_pooled = setNames(rep("Pool", 3), paste0("P", 1:3)),
            pool_and_qc = setNames(rep(c("Pool", "QC"), each = 3), paste0("P", 1:6)))) {
        x <- mk(case)
        for (type in c("LFQ", "TMT", "DIA")) try_say(paste("U1", type), {
            full <- runFilters(protObject(x$v, x$design), type)
            d6 <- x$design[1:6, ]; d6$sample_role <- NULL
            alone <- runFilters(protObject(x$v[, 1:6], d6), type)
            say("U1 ", type, " special ", paste(names(table(case)), table(case), collapse = "+"), ": kept with pooled marked ", length(full$ids),
                ", kept without them in the data ", length(alone$ids), "; extra: ", paste(setdiff(full$ids, alone$ids), collapse = ","),
                "; lost: ", paste(setdiff(alone$ids, full$ids), collapse = ","))
            if (type == "LFQ") say("U1 text: ", gsub("\n", " / ", full$text))
        })
    }
    expect_true(TRUE)
})

test_that("U2 a group called PoolQC, PooledQC, QCpool: earlier rule against the saved design", {
    for (name in c("PoolQC", "PooledQC", "QCPool", "Pool_QC")) {
        design <- data.frame(Run = c("A1", "A2", "A3", "B1", "B2", "B3", "X1", "X2", "X3"), group = c(rep("A", 3), rep("B", 3), rep(name, 3)),
            factor1 = NA_character_, tech_reps = NA_integer_, replicates = rep(1:3, 3))
        table <- data.frame(id = c("only_pool", "real"), matrix(c(rep(NA, 6), 9, 9, 9, 5, 6, 7, 8, 9, 10, 9, 9, 9), 2, byrow = TRUE))
        names(table) <- c("id", design$Run)
        saved <- buildOmicsDesignSavePayload(design, character(), list(a = table), list(lipid_id_col = "id"), NULL, list(), "~ 0 + group", idKey = "lipid_id_col")
        keep <- function(d) lipidIntensityFilteringHelper(table, 1, 0.5, "id", sample_columns = d$Run,
            group_labels = omicsFilterGroupLabels(d, "group", d$Run), min_values_per_group = 2, min_groups = 1)$id
        say("U2 ", name, " before: ", paste(keep(design), collapse = ","), " | saved design: ", paste(keep(saved$design_matrix), collapse = ","),
            " | roles ", paste(unique(saved$design_matrix$sample_role), collapse = ","), " | page: ", paste(omicsBuilderSampleRoleLines(design, character(), NULL), collapse = " "))
    }
    expect_true(TRUE)
})

test_that("U3 transcriptomics: a blank count column, a single pooled sample", {
    for (kind in c("blank", "two_pooled", "one_pooled")) {
        special <- switch(kind, blank = "Blank_1", two_pooled = c("Pool_1", "Pool_2"), one_pooled = "Pool_1")
        design <- data.frame(Run = c(paste0("A", 1:3), paste0("B", 1:3), special), group = c(rep("A", 3), rep("B", 3), rep(if (kind == "blank") "Blank" else "Pool", length(special))),
            factor1 = NA_character_, factor2 = NA_character_, factor3 = NA_character_, tech_reps = NA_integer_, replicates = c(1:3, 1:3, seq_along(special)))
        design$factor1 <- design$group
        counts <- data.frame(gene = paste0("g", 1:20), matrix(rpois(20 * nrow(design), 50), 20)); names(counts) <- c("gene", design$Run)
        config <- omicGuiConfig("transcriptomics")
        saved <- buildOmicsDesignSavePayload(design, character(), list(counts = counts), list(lipid_id_col = "gene"), NULL, list(), "~ 0 + group", idKey = config$design$id_mapping_key)
        if (is.character(saved)) { say("U3 ", kind, " payload refused: ", saved); next }
        saved$group_levels <- config$design$group_levels(saved$design_matrix, unique(design$group)); saved$excluded_runs <- character()
        checked <- trxDesignCheck(saved, list(sample_columns = design$Run))
        say("U3 ", kind, ": valid ", checked$valid, " ", paste(checked$errors, collapse = "; "))
    }
    expect_true(TRUE)
})

test_that("U4 which comparisons are dropped", {
    d <- function(groups, roles) data.frame(Run = paste0("s", seq_along(groups)), group = groups, sample_role = roles)
    x <- d(c("A-QC", "A-QC", "B", "B", "QC", "QC"), c(rep("sample", 4), "qc", "qc"))
    tbl <- function(...) data.frame(contrasts = c(...))
    show <- function(label, t, x) say("U4 ", label, ": kept ", paste(omicsOfferedContrasts(t, x)$contrasts, collapse = " , "))
    show("group A-QC next to QC", tbl("groupA-QC-groupB", "groupB-groupQC"), x)
    show("pooled group with a hyphen", tbl("groupA-groupB", "groupA-groupPool-1"), d(c("A", "B", "Pool-1"), c("sample", "sample", "pooled")))
    show("pooled group with a blank", tbl("groupA-groupB", "groupA-groupPool QC"), d(c("A", "B", "Pool QC"), c("sample", "sample", "pooled")))
    show("name in front", tbl("AvP=groupA-groupPool", "AvB=groupA-groupB"), d(c("A", "B", "Pool"), c("sample", "sample", "pooled")))
    say("U4 group name a user can type: ", buildOmicsDesignGroupName("A-QC", NULL, NULL), " | ", buildOmicsDesignGroupName("Pool QC", NULL, NULL), " | ", buildOmicsDesignGroupName("Pool", "x-1", NULL))
    expect_true(TRUE)
})

test_that("U5 an imported design file with blank samples", {
    design <- data.frame(Run = c("A1", "A2", "B1", "B2", "Blank_1", "Empty_vector_1"), group = c("A", "A", "B", "B", NA, NA), replicates = c(1, 2, 1, 2, NA, NA))
    data <- list(a = setNames(data.frame("m1", matrix(1:6, 1)), c("id", design$Run)))
    rules <- omicsDesignRules("lipidomics")
    show <- function(label, design) {
        checked <- validateOmicsDesignAlignment(design, data, rules, columnMapping = list(sample_columns = design$Run))
        saved <- buildOmicsDesignSavePayload(design, character(), data, list(lipid_id_col = "id"), NULL, list(), "~ 0 + group", idKey = "lipid_id_col", unmarkedWithoutColumn = FALSE, suggestRoles = FALSE)
        say("U5 ", label, ": check ", checked$valid, " ", paste(checked$errors, collapse = "; "), " | runs saved ", if (is.character(saved)) saved else paste(saved$design_matrix$Run, collapse = ","),
            " | note ", if (!is.character(saved)) omicsImportedSampleRoleNote(saved$design_matrix), " | unassigned named ", paste(omicsDesignUnassignedRuns(design), collapse = ","))
    }
    show("no groups for blanks, no role column", design)
    design$sample_role <- c(rep("sample", 4), "blank", "empty"); show("no groups for blanks, roles given", design)
    design$group[5:6] <- c("Blank", "EV"); design$replicates[5:6] <- 1; show("groups and roles given", design)
    design$sample_role <- c("control", "control", "case", "case", "x", "x"); try_say("U5 own column called sample_role", show("own column", design))
    expect_true(TRUE)
})

test_that("U6 correlation filter: marks and names", {
    set.seed(6L)
    base <- rnorm(200, 20, 2)
    runs <- c("A1", "A2", "A3", "K1", "K2", "K3", "M1", "M2", "M3")
    v <- sapply(runs, function(r) base + rnorm(200, 0, 0.2)); rownames(v) <- paste0("P", 1:200)
    v[, "M3"] <- rnorm(200, 20, 2); v[, "K3"] <- rnorm(200, 20, 2)
    d <- data.frame(Run = runs, group = c(rep("A", 3), rep("KO_QC", 3), rep("Mix", 3)), replicates = rep(1:3, 3),
        sample_role = c(rep("sample", 6), rep("pooled", 3)))
    pairs <- quiet(pearsonCorForSamplePairs(protObject(v, d), correlation_group = "group"))
    say("U6 groups compared: ", paste(unique(pairs$group), collapse = ","), " (KO_QC set to ordinary, Mix marked pooled)")
    kept <- quiet(filterSamplesByProteinCorrelationThresholdHelper(pairs, data.frame(Protein.Ids = rownames(v), v), 0.75, Run.x, Run.y, Protein.Ids, pearson_correlation))
    say("U6 samples removed at 0.75: ", paste(setdiff(runs, names(kept)), collapse = ","))
    expect_true(TRUE)
})

compareFit <- function(label, table, own, id = "Protein.Ids", lfc = "logFC", p = "raw_pvalue") {
    own <- own[match(as.character(table[[id]]), rownames(own)), ]
    say(label, ": rows ", nrow(table), "; largest logFC gap ", signif(max(abs(table[[lfc]] - own$logFC), na.rm = TRUE), 3),
        "; largest P gap ", signif(max(abs(table[[p]] - own$P.Value), na.rm = TRUE), 3), "; NA here ", sum(is.na(table[[p]])), " there ", sum(is.na(own$P.Value)))
}

test_that("U7 the proteomics model against own limma and limpa", {
    skip_if_not_installed("limpa")
    set.seed(7L)
    d <- data.frame(Run = c(paste0("A", 1:4), "P1", paste0("B", 1:4), "P2", "P3", "P4"), group = c(rep("A", 4), "Pool", rep("B", 4), rep("Pool", 3)),
        replicates = c(1:4, 1, 1:4, 1, 2, 2), batch = c("1", "2", "1", "2", "3", "1", "2", "1", "2", "3", "3", "3"), factor2 = c("s1", "s2", "s3", "s4", NA, "s1", "s2", "s3", "s4", NA, NA, NA),
        sample_role = c(rep("sample", 4), "pooled", rep("sample", 4), rep("pooled", 3)), stringsAsFactors = FALSE)
    d$tech_rep_group <- paste(d$group, d$replicates, sep = "_")
    n <- 300L
    v <- matrix(rnorm(n, 22, 2) + rnorm(n * 12, 0, .4), n, dimnames = list(sprintf("P%03d", 1:n), d$Run))
    v[1:40, 6:9] <- v[1:40, 6:9] + 1; v[, d$group == "Pool"] <- v[, d$group == "Pool"] + rnorm(n * 4, 0, 2)
    v[sample(length(v), 250)] <- NA
    real <- d$sample_role == "sample"
    contrast <- data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A", full_format = "B_vs_A=groupB-groupA")
    own <- function(formula, ds, y, fit = limma::lmFit) {
        dd <- ds; rownames(dd) <- dd$Run; for (nm in c("group", "batch", "factor2")) dd[[nm]] <- factor(dd[[nm]])
        m <- model.matrix(as.formula(formula), dd)
        cm <- matrix(0, ncol(m), 1, dimnames = list(colnames(m), "c")); cm["groupB", 1] <- 1; cm["groupA", 1] <- -1
        limma::topTable(limma::eBayes(limma::contrasts.fit(fit(y, m), cm), trend = TRUE, robust = TRUE), number = Inf, sort.by = "none")
    }
    for (formula in c("~ 0 + group", "~ 0 + group + batch", "~ 0 + group + factor2")) try_say(paste("U7 limma", formula), {
        object <- protObject(v, d); object@technical_replicate_id <- "tech_rep_group"
        out <- quiet(differentialAbundanceAnalysis(object, contrasts_tbl = contrast["contrasts"], formula_string = formula, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE))
        out <- if (!is.null(out$contrasts_results)) out else out[[1L]]
        tab <- out$contrasts_results$results[[1L]]; tab$Protein.Ids <- tab$Protein.Ids %||% rownames(tab)
        compareFit(paste("U7 limma", formula), tab, own(formula, d[real, ], v[, real]))
        say("U7 colnames ", paste(names(tab), collapse = ","))
    })
    pep <- v; pep <- rbind(pep, pep + .3); prot <- rep(rownames(v), 2)
    el <- quiet(limpa::dpcQuant(pep, protein.id = prot, dpc = limpa::dpc(pep)))
    for (formula in c("~ 0 + group", "~ 0 + group + batch")) try_say(paste("U7 limpa", formula), {
        object <- protObject(el$E, d); object@technical_replicate_id <- "tech_rep_group"
        object@args$limpa_dpc_quant_results <- list(quantified_elist = el)
        out <- quiet(differentialAbundanceAnalysis(object, contrasts_tbl = contrast["contrasts"], formula_string = formula, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE))
        out <- if (!is.null(out$contrasts_results)) out else out[[1L]]
        tab <- out$contrasts_results$results[[1L]]; tab$Protein.Ids <- tab$Protein.Ids %||% rownames(tab)
        compareFit(paste("U7 limpa", formula), tab, own(formula, d[real, ], el[, real], function(y, m) limpa::dpcDE(y, m, plot = FALSE)))
        compareFit(paste("U7 limpa (control: pooled left in)", formula), tab, own(formula, d, el, function(y, m) limpa::dpcDE(y, m, plot = FALSE)))
    })
    expect_true(TRUE)
})

test_that("U8 the transcript filter and model against own edgeR", {
    set.seed(8L)
    d <- data.frame(Run = c(paste0("A", 1:4), "P1", paste0("B", 1:4), "P2"), group = factor(c(rep("A", 4), "Pool", rep("B", 4), "Pool")),
        sample_role = c(rep("sample", 4), "qc", rep("sample", 4), "pooled")); rownames(d) <- d$Run
    counts <- matrix(rnbinom(1000 * 10, mu = rep(exp(runif(1000, 0, 6)), 10), size = 8), 1000, dimnames = list(paste0("g", 1:1000), d$Run))
    counts[1:30, c(5, 10)] <- 300L; counts[1:30, -c(5, 10)] <- 0L
    real <- d$sample_role == "sample"
    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts)); eff <- dge$samples$lib.size * dge$samples$norm.factors
    cpm <- edgeR::cpm(counts[, real], lib.size = eff[real]); want <- rowSums(cpm >= 10 / median(eff) * 1e6) >= 4 & rowSums(counts[, real]) >= 15 & apply(counts[, real], 1, var) > 0
    got <- trxExpressionFilter(counts, d$group, excluded = !real)
    say("U8 filter: kept ", nrow(got$filtered_counts), ", own ", sum(want), ", same ", identical(rownames(got$filtered_counts), rownames(counts)[want]))
    keep <- counts[want, ]
    y <- edgeR::calcNormFactors(edgeR::DGEList(keep))[, real]; m <- model.matrix(~ 0 + group, droplevels(d[real, ]))
    own <- edgeR::topTags(edgeR::glmQLFTest(edgeR::glmQLFit(edgeR::estimateDisp(y, m, robust = TRUE), m, robust = TRUE), contrast = c(-1, 1)), n = Inf, sort.by = "none")$table
    for (test in list(NULL, "limma_voom", "wilcoxon")) try_say("U8 DA", {
        tab <- trxDaApply(trxDaFit(keep, d, "~ 0 + group", da_test = test), "B_vs_A=groupB-groupA")$results[[1L]]$top_table
        if (is.null(test)) say("U8 edgeR: logFC gap ", signif(max(abs(tab$logFC - own[rownames(tab), "logFC"])), 3), "; P gap ", signif(max(abs(tab$PValue - own[rownames(tab), "PValue"])), 3)) else {
            if (test == "limma_voom") { f <- limma::topTable(limma::eBayes(limma::contrasts.fit(limma::lmFit(limma::voom(y, m), m), c(-1, 1)), trend = TRUE, robust = TRUE), number = Inf, sort.by = "none")
                say("U8 voom: P gap ", signif(max(abs(tab$PValue - f[rownames(tab), "P.Value"])), 3)) } else {
                cp <- edgeR::cpm(y); w <- sapply(rownames(tab), function(g) suppressWarnings(wilcox.test(cp[g, 5:8], cp[g, 1:4], exact = FALSE)$p.value)); say("U8 wilcoxon: P gap ", signif(max(abs(tab$PValue - w), na.rm = TRUE), 3)) }
        }
    })
    # technical replicates with different marks
    t2 <- data.frame(Run = c("A1", "A2", "A3", "B1", "B2", "B3"), group = c("A", "A", "A", "B", "B", "B"), replicates = c(1, 1, 2, 1, 2, 3), tech_reps = c(1, 2, NA, NA, NA, NA), sample_role = c("sample", "pooled", rep("sample", 4)))
    t2$tech_rep_group <- paste(t2$group, t2$replicates, sep = "_")
    s <- try_say("U8 mixed marks", trxSumTechnicalReplicates(list(c = data.frame(id = "g", A1 = 10, A2 = 1000, A3 = 5, B1 = 5, B2 = 5, B3 = 5)), t2))
    if (is.list(s)) say("U8 mixed marks in one technical-replicate set: counts ", paste(names(s$count_data$c), unlist(s$count_data$c), collapse = " "), " roles ", paste(s$design$sample_role, collapse = ","))
    expect_true(TRUE)
})

test_that("U9 a corrected mark, a batch for blanks, a group of blanks only, resets", {
    config <- recordOmicsRemovedSamples(list(), c(X1 = "blank"))
    config <- recordOmicsRemovedSamples(config, stats::setNames(character(), character()))
    say("U9 removed record after the mark was corrected and saved again: ", paste(unlist(config$sampleRoles), collapse = ","))
    say("U9 page: ", gsub("\n", " / ", omicsDaSampleRoleNote("groupA-groupB", data.frame(Run = c("A1", "X1"), group = c("A", "B")), config)))
    d <- data.frame(Run = c("A1", "A2", "B1", "B2", "Blank_1", "Blank_2"), group = c("A", "A", "B", "B", "Blank", "Blank"), factor1 = NA_character_, tech_reps = NA_integer_, replicates = c(1, 2, 1, 2, 1, 2), batch = c("1", "2", "1", "2", NA, NA))
    say("U9 batch asked for: ", paste(omicsDesignBatchMissingRuns(d), collapse = ","))
    data <- list(a = setNames(data.frame("m", matrix(1:6, 1)), c("id", d$Run)))
    saved <- buildOmicsDesignSavePayload(d, character(), data, list(lipid_id_col = "id"), data.frame(contrast_name = c("A.vs.Blank"), numerator = "A", denominator = "Blank"), list(), "~ 0 + group", idKey = "lipid_id_col")
    say("U9 only comparison is against blanks: contrasts saved ", if (is.null(saved$contrasts_tbl)) "NULL" else paste(saved$contrasts_tbl$contrasts, collapse = ","), "; runs ", paste(saved$design_matrix$Run, collapse = ","))
    ev <- transform(d, group = c("KO", "KO", "OE", "OE", "Empty_vector", "Empty_vector"), Run = c("KO1", "KO2", "OE1", "OE2", "EV1", "EV2"))
    names(data$a) <- c("id", ev$Run)
    saved <- buildOmicsDesignSavePayload(ev, character(), data, list(lipid_id_col = "id"), data.frame(contrast_name = "OE.vs.Empty_vector", numerator = "OE", denominator = "Empty_vector"), list(), "~ 0 + group", idKey = "lipid_id_col")
    say("U9 empty-vector control group: runs saved ", paste(saved$design_matrix$Run, collapse = ","), "; contrasts ", if (is.null(saved$contrasts_tbl)) "NULL" else saved$contrasts_tbl$contrasts,
        " | page: ", paste(omicsBuilderSampleRoleLines(ev, character(), data.frame(contrast_name = "OE.vs.Empty_vector", numerator = "OE", denominator = "Empty_vector")), collapse = " "))
    expect_true(TRUE)
})

test_that("U10 an earlier design (no role column) with pooled names: the intensity filters", {
    set.seed(10L)
    runs <- c(paste0("A", 1:4), paste0("B", 1:4), paste0("QC", 1:3), paste0("Pool", 1:3))
    d <- data.frame(Run = runs, group = c(rep("A", 4), rep("B", 4), rep("QC", 3), rep("Pool", 3)), replicates = c(1:4, 1:4, 1:3, 1:3), stringsAsFactors = FALSE)
    v <- matrix(2^rnorm(150 * 14, 12, 2), 150); v[sample(length(v), 500)] <- NA
    tab <- data.frame(id = paste0("f", 1:150), v); names(tab) <- c("id", runs)
    dig <- function(x) substr(digest::digest(x, algo = "sha256"), 1, 20)
    lip <- methods::new("LipidomicsAssayData", lipid_data = list(a = tab), lipid_id_column = "id", design_matrix = d, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list())
    try_say("U10 lipid", say("U10 HASH lipid ", dig(quiet(lipidIntensityFiltering(lip, lipids_intensity_cutoff_percentile = 5, lipids_proportion_of_samples_below_cutoff = 0.5, lipids_min_values_per_group = 2, lipids_min_groups = 1))@lipid_data)))
    met <- methods::new("MetaboliteAssayData", metabolite_data = list(a = tab), metabolite_id_column = "id", design_matrix = d, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates", args = list())
    try_say("U10 metab", say("U10 HASH metab ", dig(quiet(metaboliteIntensityFiltering(met, metabolites_intensity_cutoff_percentile = 5, metabolites_proportion_of_samples_below_cutoff = 0.5, metabolites_min_values_per_group = 2, metabolites_min_groups = 1))@metabolite_data)))
    long <- tidyr::pivot_longer(tab, -id, names_to = "Run", values_to = "q"); long$pep <- long$id; long$prot <- sub(".$", "", long$id); long <- as.data.frame(long[!is.na(long$q), ])
    try_say("U10 dia peptide", say("U10 HASH dia peptide intensity ", dig(peptideIntensityFilteringHelper(long, d, min_peptide_intensity_threshold = 600, sample_id_column = "Run", grouping_variable = "group", protein_id_column = "prot",
        peptide_sequence_column = "pep", peptide_quantity_column = "q", core_utilisation = NA, min_reps_per_group = 2, min_groups = 2, strict_mode = FALSE, return_filter_result = TRUE, require_complete_design_runs = FALSE)[c("data", "support_table", "summary")])))
    counts <- matrix(rpois(150 * 14, rep(c(2, 20, 100), each = 50)), 150, dimnames = list(tab$id, runs)); d$group <- factor(d$group); rownames(d) <- d$Run
    f <- trxExpressionFilter(counts, d$group); say("U10 HASH trx ", dig(f$filtered_counts), " ", f$min_sample_size)
    say("U10 HASH trx DA ", dig(trxDaApply(trxDaFit(f$filtered_counts, d, "~ 0 + group"), "B_vs_A=groupB-groupA")$results[[1L]]$top_table))
    expect_true(TRUE)
})

test_that("U11 marks in a saved lipid or metabolite folder, reopened", {
    lines <- readLines(testthat::test_path("test-kit358-wide-reopen-removed-runs.R"))
    env <- environment()
    eval(parse(text = lines[seq_len(grep("^for \\(omic in", lines)[[1L]] - 1L)]), env)
    for (omic in c("lipidomics", "metabolomics")) try_say(paste("U11", omic), {
        seen <- kit358Events()
        payload <- kit358Payload(omic); config <- omicGuiConfig(omic)
        config$design$design_import$qc_baseline <- function(...) invisible(NULL)
        workflow <- payload$workflow(payload); root <- tempfile("u11-"); dir.create(root)
        design <- payload$design_matrix; design$sample_role <- "sample"; design$sample_role[design$Run == "WT_4"] <- "pooled"; design$sample_role[design$Run == "KO_4"] <- "blank"
        results <- buildOmicsDesignSavePayload(design, character(), payload$data_cln, payload$column_mapping, NULL, payload$config_list, "~ 0 + group", idKey = config$design$id_mapping_key)
        committed <- quiet(shiny::withReactiveDomain(omicsOwnerSession(), commitOmicsDesign(workflow, results, root, config)))
        again <- quiet(kit358Reopen(list(folder = root, payload = payload, config = config)))
        say("U11 ", omic, " reopened roles: ", paste(again$design_matrix$Run, again$design_matrix$sample_role, sep = "/", collapse = " "))
        obj <- again$state_manager$getState(config$design$state_name)
        say("U11 ", omic, " object roles: ", paste(obj@design_matrix$sample_role, collapse = ","), "; blank recorded in config: ", paste(unlist(again$config_list$sampleRoles), collapse = ","))
        say("U11 ", omic, " said: ", paste(seen$events, collapse = " | "))
        # the same folder with a blank named in the file only
        file <- file.path(root, "design_matrix.tab"); x <- utils::read.delim(file, stringsAsFactors = FALSE); x$sample_role[x$Run == "WT_3"] <- "blank"
        utils::write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE)
        again <- quiet(kit358Reopen(list(folder = root, payload = payload, config = config)))
        say("U11 ", omic, " blank named by the file: runs ", paste(again$design_matrix$Run, collapse = ","), " said: ", paste(tail(seen$events, 3), collapse = " | "))
    })
    expect_true(TRUE)
})

test_that("U12 a comparison against a group of blanks, and a corrected mark, through the commit", {
    lines <- readLines(testthat::test_path("test-kit358-wide-reopen-removed-runs.R"))
    env <- environment(); eval(parse(text = lines[seq_len(grep("^for \\(omic in", lines)[[1L]] - 1L)]), env)
    for (omic in c("lipidomics", "metabolomics")) try_say(paste("U12", omic), {
        seen <- kit358Events(); payload <- kit358Payload(omic); config <- omicGuiConfig(omic)
        config$design$design_import$qc_baseline <- function(...) invisible(NULL)
        workflow <- payload$workflow(payload); root <- tempfile("u12-"); dir.create(root)
        design <- payload$design_matrix; ko <- design$group[design$Run == "KO_1"]; wt <- design$group[design$Run == "WT_1"]
        design$group[design$Run %in% c("KO_3", "KO_4")] <- "Blank"; design$replicates[design$Run %in% c("KO_3", "KO_4")] <- 1:2
        contrasts <- data.frame(contrast_name = c("KO.vs.WT", "KO.vs.Blank"), numerator = ko, denominator = c(wt, "Blank"))
        save <- function(design) {
            results <- buildOmicsDesignSavePayload(design, character(), payload$data_cln, payload$column_mapping, contrasts, workflow$config_list %||% payload$config_list, "~ 0 + group", idKey = config$design$id_mapping_key)
            say("U12 ", omic, " comparisons in the save: ", paste(results$contrasts_tbl$contrasts, collapse = ","), "; page: ", utils::tail(omicsBuilderSampleRoleLines(design, character(), contrasts), 1))
            out <- quiet(shiny::withReactiveDomain(omicsOwnerSession(), commitOmicsDesign(workflow, results, root, config)))
            say("U12 ", omic, " committed: ", !is.null(out$object), "; removed on record: ", paste(unlist(workflow$config_list$sampleRoles), collapse = ","), "; runs: ", paste(workflow$design_matrix$Run, collapse = ","), "; said: ", paste(utils::tail(seen$events, 2), collapse = " | "))
        }
        save(design)
        contrasts <- contrasts[1, ]; save(design)
        design$sample_role <- "sample"; save(design)
    })
    expect_true(TRUE)
})
