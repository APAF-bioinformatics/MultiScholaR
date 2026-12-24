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

findTab <- function(x) {
    if (is.data.frame(x)) { if ("logFC" %in% names(x)) { if (!"Protein.Ids" %in% names(x)) x$Protein.Ids <- rownames(x); return(x) }; return(NULL) }
    if (is.list(x)) for (e in x) { r <- findTab(e); if (!is.null(r)) return(r) }
    NULL
}
compareFit <- function(label, tab, own) {
    if (is.null(tab)) return(say(label, " no table"))
    p <- intersect(c("raw_pvalue", "P.Value", "PValue"), names(tab))[1L]
    o <- own[match(tab$Protein.Ids, rownames(own)), ]
    say(label, ": n ", nrow(tab), "; logFC gap ", signif(max(abs(tab$logFC - o$logFC), na.rm = TRUE), 3), "; P gap ", signif(max(abs(tab[[p]] - o$P.Value), na.rm = TRUE), 3), "; NA own ", sum(is.na(o$P.Value)), " app ", sum(is.na(tab[[p]])))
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
        out <- quiet(differentialAbundanceAnalysis(object, contrasts_tbl = contrast["contrasts"], formula_string = formula, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, args_row_id = "Protein.Ids"))
        tab <- findTab(out[setdiff(names(out), "theObject")]); if (is.null(tab)) say("names ", paste(names(out), collapse = ","))
        compareFit(paste("U7 limma", formula), tab, own(formula, d[real, ], v[, real]))
        say("U7 colnames ", paste(names(tab), collapse = ","))
    })
    pep <- v; pep <- rbind(pep, pep + .3); prot <- rep(rownames(v), 2)
    el <- quiet(limpa::dpcQuant(pep, protein.id = prot, dpc = limpa::dpc(pep)))
    for (formula in c("~ 0 + group", "~ 0 + group + batch")) try_say(paste("U7 limpa", formula), {
        object <- protObject(el$E, d); object@technical_replicate_id <- "tech_rep_group"
        object@args$limpa_dpc_quant_results <- list(quantified_elist = el)
        out <- quiet(differentialAbundanceAnalysis(object, contrasts_tbl = contrast["contrasts"], formula_string = formula, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, args_row_id = "Protein.Ids"))
        tab <- findTab(out[setdiff(names(out), "theObject")]); if (is.null(tab)) say("names ", paste(names(out), collapse = ","))
        compareFit(paste("U7 limpa", formula), tab, own(formula, d[real, ], el[, real], function(y, m) limpa::dpcDE(y, m, plot = FALSE)))
        compareFit(paste("U7 limpa (control: pooled left in)", formula), tab, own(formula, d, el, function(y, m) limpa::dpcDE(y, m, plot = FALSE)))
    })
    expect_true(TRUE)
})
