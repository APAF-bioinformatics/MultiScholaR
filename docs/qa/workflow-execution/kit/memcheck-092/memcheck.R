# memcheck-0.9.2: has peak memory regressed since the 0.9.1 tag? A runner-side proxy, relative only: the same script runs
# on the 0.9.1 tag's tree and on a staging tree, on the same runner type. NOT the frozen KIT protocol v1.9 (no managed
# slice, no worker, no GUI): the steps are the reference wrappers the modules call, in-process, on generated data.
#   Rscript docs/qa/workflow-execution/kit/memcheck-092/memcheck.R <omic: lipid|metab|dia|lifecycle> <size: small|large> <out dir>
# lipid / metab: the KIT-086 large size (200 samples, 20,000 features per assay, two assays, 30 % of the features with
# 15 % of their values missing), steps: import and design (owner setup), intensity filter, duplicates, internal-standard
# normalisation, log2, between-sample normalisation, RUV, correlation, DA.
# dia: the KIT-112 size (300 samples, 8,000 proteins): the DA kernel (differentialAbundanceAnalysis) on a protein object.
# lifecycle: the small lipid and DIA objects, then a step that fails on purpose: the output must hold ok rows and an error row.
# Peak = VmHWM of /proc/self/status after "5" is written to /proc/self/clear_refs before the step. Writes
# <out dir>/memcheck-<omic>-<size>.tsv: omic, step, seconds, rss_start_mb, rss_peak_mb, rss_reset, status.
args <- commandArgs(TRUE)
if (length(args) < 3L) stop("usage: Rscript memcheck.R <lipid|metab|dia|lifecycle> <small|large> <out dir>")
omic <- args[[1L]]; size <- args[[2L]]; out_dir <- args[[3L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
logger::log_threshold(logger::FATAL)
`%||%` <- function(a, b) if (is.null(a)) b else a
for (h in c("helper-workflow-omics-owner.R", "helper-workflow-lipid-declarations.R", "helper-workflow-metab-declarations.R"))
    source(file.path("tests/testthat", h))
quiet <- function(expr) { value <- NULL; utils::capture.output(value <- suppressWarnings(suppressMessages(expr))); value }
statusField <- function(field) {
    line <- grep(paste0("^", field, ":"), readLines("/proc/self/status", warn = FALSE), value = TRUE)
    if (length(line)) as.numeric(gsub("[^0-9]", "", line[[1L]])) / 1024 else NA_real_
}
rows <- list()
tsv <- file.path(out_dir, sprintf("memcheck-%s-%s.tsv", omic, size))
measured <- function(label, step, compute) {
    invisible(gc(reset = TRUE, full = TRUE))
    reset <- tryCatch({ writeLines("5", "/proc/self/clear_refs"); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
    start <- statusField("VmRSS"); started <- proc.time()[["elapsed"]]
    value <- tryCatch(compute(), error = function(e) e)
    seconds <- proc.time()[["elapsed"]] - started; peak <- statusField("VmHWM")
    status <- if (inherits(value, "error")) paste("error:", gsub("[0-9]", "#", gsub("[\t\r\n]+", " ", conditionMessage(value)))) else "ok"
    rows[[length(rows) + 1L]] <<- data.frame(omic = label, step = step, seconds = round(seconds, 1), rss_start_mb = round(start),
        rss_peak_mb = round(peak), rss_reset = reset, status = status, stringsAsFactors = FALSE)
    utils::write.table(do.call(rbind, rows), tsv, sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("%-8s %-40s %8.1f s  rss %6.0f -> %6.0f MB  %s\n", label, step, seconds, start, peak, status))
    !inherits(value, "error")
}

# ---- generated objects --------------------------------------------------------------------------------------------------
largeDesign <- function(n) {
    bio <- n %/% 2L; groups <- rep(c("WT", "KO"), each = bio %/% 2L)
    samples <- sprintf("%s_%d_%d", rep(groups, each = 2L), rep(seq_len(bio), each = 2L), rep(1:2, times = bio))
    data.frame(Run = samples, group = rep(groups, each = 2L), batch = rep(c("B1", "B2", "B3"), length.out = n),
        replicates = rep(seq_len(bio), each = 2L), tech_rep_group = paste(rep(groups, each = 2L), rep(seq_len(bio), each = 2L), sep = "_"),
        stringsAsFactors = FALSE)
}
largeAssay <- function(seed, prefix, id_col, class_col, design, p, missing) {
    set.seed(seed); n <- nrow(design)
    base <- stats::rnorm(p, 15, 1.8)
    y <- outer(base, rep(0, n), "+") + matrix(rep(stats::rnorm(n, 0, 0.3), each = p), p, n) + matrix(stats::rnorm(n * p, 0, 0.3), p, n)
    y[seq_len(round(p * 0.1)), design$group == "KO"] <- y[seq_len(round(p * 0.1)), design$group == "KO"] + 1
    values <- 2^y
    if (missing) for (f in order(base)[seq_len(round(p * 0.3))]) values[f, sample.int(n, round(n * 0.15))] <- NA_real_
    colnames(values) <- design$Run
    ids <- sprintf("%s_F%05d", prefix, seq_len(p))
    standards <- matrix(2^stats::rnorm(4L * n, 16, 0.1), nrow = 4L, dimnames = list(NULL, design$Run))
    dup <- c(3L, 7L)
    table <- data.frame(c(ids, paste0("IS_", prefix, "_", 1:4), ids[dup]),
        c(rep(c("PC", "PE", "TG", "SM", "CE"), length.out = p), rep("ISTD", 4L), rep("PC", 2L)), stringsAsFactors = FALSE)
    names(table) <- c(id_col, class_col)
    cbind(table, as.data.frame(rbind(values, standards, values[dup, , drop = FALSE] * 0.6), check.names = FALSE))
}
makeObject <- function(kind, size) {
    if (size == "small") return(if (kind == "lipid") lipidDeclarationsObject() else metabDeclarationsObject())
    design <- largeDesign(200L)
    args <- list(deAnalysisParameters = list(formula_string = "~ 0 + group", de_q_val_thresh = 0.05, treat_lfc_cutoff = 0))
    if (kind == "lipid") methods::new("LipidomicsAssayData", lipid_data = list(LCMS_Pos = largeAssay(31L, "pos", "LipidName", "LipidClass", design, 20000L, TRUE),
        LCMS_Neg = largeAssay(32L, "neg", "LipidName", "LipidClass", design, 20000L, TRUE)), design_matrix = design,
        lipid_id_column = "LipidName", annotation_id_column = "LipidClass", sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", database_identifier_type = "Unknown", internal_standard_regex = "^IS_", args = args)
    else methods::new("MetaboliteAssayData", metabolite_data = list(LCMS_Pos = largeAssay(31L, "pos", "Metabolite", "Ontology", design, 20000L, TRUE),
        GCMS = largeAssay(32L, "gc", "Metabolite", "Ontology", design, 20000L, TRUE)), design_matrix = design,
        metabolite_id_column = "Metabolite", annotation_id_column = "Ontology", sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", database_identifier_type = "Unknown", internal_standard_regex = "^IS_", args = args)
}

# ---- a lipid or metabolomics journey, step by step --------------------------------------------------------------------
journey <- function(kind, size) {
    fx <- NULL
    P <- if (kind == "lipid") "Lipid" else "Metab"
    ownerFn <- if (kind == "lipid") lipidDeclarationsOwner else metabDeclarationsOwner
    ruvParams <- if (kind == "lipid") lipidDeclarationsRuvParameters() else metabDeclarationsRuvParameters()
    call <- function(name, ...) get(paste0("run", P, "Reference", name))(...)
    ok <- measured(kind, "import and design (owner setup)", function() {
        object <- makeObject(kind, size)
        fx <<- quiet(ownerFn(file.path(tempdir(), paste0("memcheck-", kind)), object = object))
        fx$object <<- NULL; rm(object); invisible(TRUE)
    })
    if (!ok) return(invisible(NULL))
    owner <- fx$owner; config <- fx$workflow$config_list
    steps <- list(
        list("intensity filter", function() quiet(call("IntensityFilter", owner, 1, 0.5, config, hydrate = FALSE))),
        list("duplicate resolution", function() quiet(call("DuplicateResolution", owner, config, hydrate = FALSE))),
        list("QC finalise", function() quiet(if (kind == "lipid") commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete - ready for normalization")
            else commitWorkflowOmicsStoreStep(owner, "metab_qc_finalize", "metab_qc_complete", config, "QC processing complete - ready for normalization"))),
        list("internal-standard normalisation", function() quiet(call("ItsdNormalisation", owner, "median", NULL, config, hydrate = FALSE))),
        list("log2", function() quiet(call("Log2", owner, 1, config, hydrate = FALSE))),
        list("between-sample normalisation", function() quiet(call("BetweenSampleNormalisation", owner, "cyclicloess", config, hydrate = FALSE))),
        list("RUV", function() quiet(call("Ruv", owner, ruvParams, config, hydrate = FALSE))),
        list("correlation", function() quiet(call("Correlation", owner, "group", 0.5, config, hydrate = FALSE))),
        list("DA", function() quiet(call("DaAnalysis", owner, getWorkflowStateReference(owner),
            list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), fx$workflow$contrasts_tbl))))
    for (s in steps) if (!measured(kind, s[[1L]], function() { s[[2L]](); TRUE })) break
    quiet(closeDIAStateAdapter(owner))
}

# ---- the DIA DA kernel -------------------------------------------------------------------------------------------------
diaDa <- function(size) {
    n <- if (size == "small") 24L else 300L; p <- if (size == "small") 200L else 8000L
    object <- NULL; parameters <- NULL
    measured("dia", "object generation", function() {
        set.seed(20261205L)
        samples <- sprintf("S%03d", seq_len(n)); features <- sprintf("P%05d", seq_len(p))
        group <- rep(c("control", "treated"), each = 2L, length.out = n)
        design <- data.frame(group = factor(group, levels = c("control", "treated")), replicates = ceiling(seq_len(n) / 2), Run = samples, row.names = samples)
        q <- matrix(stats::rnorm(n * p, 20, 2), p, n, dimnames = list(features, samples))
        q[seq_len(round(p * 0.1)), group == "treated"] <- q[seq_len(round(p * 0.1)), group == "treated"] + 1
        q[sample.int(length(q), round(length(q) * 0.08))] <- NA_real_
        table <- data.frame(Protein.Group = features, q, check.names = FALSE); rownames(table) <- NULL
        annotation <- data.frame(Protein.Group = features, gene_names = features)
        contrasts <- normaliseProtDaContrastsTable(data.frame(contrasts = "grouptreated-groupcontrol"))
        object <<- methods::new("ProteinQuantitativeData", protein_quant_table = table, protein_id_table = annotation,
            protein_id_column = "Protein.Group", design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates")
        parameters <<- list(contrasts_tbl = data.frame(contrasts = contrasts$full_format), formula_string = "~0+group", da_q_val_thresh = 0.05,
            treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, args_group_pattern = "(\\d+)", args_row_id = "Protein.Group",
            qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue")
        object@args$differentialAbundanceAnalysis <<- parameters
        object@args$differentialAbundanceAnalysisHelper <<- parameters
        TRUE
    }) || return(invisible(NULL))
    assign("config_list", object@args, envir = .GlobalEnv)
    measured("dia", "DA kernel (differentialAbundanceAnalysis)", function() {
        quiet(differentialAbundanceAnalysis(object, contrasts_tbl = parameters$contrasts_tbl, formula_string = "~0+group",
            da_q_val_thresh = 0.05, treat_lfc_cutoff = 0)); TRUE
    })
}

switch(omic,
    lipid = journey("lipid", size), metab = journey("metab", size), dia = diaDa(size),
    lifecycle = { journey("lipid", "small"); diaDa("small")
        measured("lifecycle", "forced failure (on purpose)", function() stop("forced failure for the lifecycle check")) },
    stop("omic: lipid | metab | dia | lifecycle"))
cat("memcheck finished\n")
