# KIT-312 section 6 probe: the functions shared by the lifecycle test (lifecycle.R) and the real probe (probe.R).
# One site = one import of the transcriptomics counts (the design step's object: technical replicates summed per
# library), the protected expression filter given the supplied list, the QC finalise and the RUV design step
# `supplied_controls` given the same list. Per site it records: present at import, constant or all-zero at import,
# kept by exemption, reaching RUV (`ruv_control_count`). Counts only; no quantitative value is written anywhere.
# The package is read through its namespace (installed from the commit under test); nothing under R/ or tests/ is used.

PROBE_COLUMNS <- c("site", "status", "failed_stage", "error_class", "error_message", "import_features", "import_units",
    "listed", "present", "constant", "all_zero", "predicted_reach", "base_kept", "kept_protected", "kept_by_exemption",
    "ruv_control_count", "ruv_grid_count", "unmatched_at_ruv", "verdict", "seconds")

probeNs <- function() asNamespace("MultiScholaR")

probeNow <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

#' The listed identifiers resolved one-to-one and case-insensitively to the data's exact identifiers (the KIT-295
#' rule, `k295ResolveControls`): a name with no match or an ambiguous one keeps its spelling (and is then absent).
probeResolveIds <- function(listed, ids) {
    ids <- unique(as.character(ids))
    vapply(as.character(listed), function(name) {
        hit <- ids[tolower(ids) == tolower(name)]
        if (length(hit) == 1L) hit else name
    }, character(1L), USE.NAMES = FALSE)
}

#' The import facts, computed from the counts file and the design file alone (no package function): the technical
#' replicates are summed per `tech_rep_group` in first-occurrence order (the app's design step), then each listed
#' identifier is tested for presence and for being constant (all-zero included) across the summed columns.
#' @return list(listed_exact, present_ids, constant_ids, all_zero_ids, import_features, import_units).
probeImportFacts <- function(counts_path, design_path, listed) {
    tab <- data.table::fread(counts_path, sep = "\t", data.table = FALSE, check.names = FALSE, colClasses = list(character = c("GeneID", "GeneName")))
    design <- utils::read.delim(design_path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
    runs <- as.character(design$sample)
    m <- as.matrix(tab[, runs, drop = FALSE])
    storage.mode(m) <- "double"
    rownames(m) <- as.character(tab$GeneID)
    blocks <- factor(as.character(design$tech_rep_group), levels = unique(as.character(design$tech_rep_group)))
    listed_exact <- probeResolveIds(listed, rownames(m))
    present_ids <- unique(listed_exact[listed_exact %in% rownames(m)])
    sub <- m[present_ids, , drop = FALSE]
    summed <- if (length(present_ids)) t(rowsum(t(sub), blocks, reorder = FALSE)) else sub[, 0L, drop = FALSE]
    constant <- if (length(present_ids)) apply(summed, 1L, function(v) max(v) == min(v)) else logical()
    zero <- if (length(present_ids)) apply(summed, 1L, function(v) all(v == 0)) else logical()
    list(listed_exact = listed_exact, present_ids = present_ids, constant_ids = present_ids[constant],
        all_zero_ids = present_ids[zero], import_features = nrow(m), import_units = nlevels(blocks))
}

#' The import state as the app's design step builds it (`trxDesignObject`): the counts table and the design with the
#' technical replicates summed, the recorded group levels, the id and name columns.
probeImportObject <- function(counts_path, design_path) {
    P <- probeNs()
    tab <- as.data.frame(data.table::fread(counts_path, sep = "\t", data.table = FALSE, check.names = FALSE, colClasses = list(character = c("GeneID", "GeneName"))), check.names = FALSE)
    design <- utils::read.delim(design_path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
    design <- data.frame(Run = as.character(design$sample), group = as.character(design$group),
        tech_rep_group = as.character(design$tech_rep_group), stringsAsFactors = FALSE)
    summed <- P$trxSumTechnicalReplicates(list(counts = tab), design)
    object <- P$createTranscriptomicsAssayData(summed$count_data, summed$design, sort(unique(design$group)),
        roles = list(gene_id_column = "GeneID", annotation_id_column = "GeneName", technical_replicate_id = "tech_rep_group"),
        args = if (is.null(summed$summed)) list() else list(technical_replicates_summed = summed$summed))
    list(object = object, counts_table = tab, design = design)
}

#' A session owner holding the import object, as the test helper `trxDeclarationsOwner` builds it (the helper itself
#' lives under tests/ and is not used).
probeOwner <- function(root, imported, counts_path) {
    P <- probeNs()
    source_dir <- file.path(root, "source")
    dir.create(file.path(source_dir, "import_sources"), recursive = TRUE, showWarnings = FALSE)
    file.copy(counts_path, file.path(source_dir, "import_sources", "counts.tsv"))
    utils::write.table(imported$design, file.path(source_dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
    paths <- list(source_dir = source_dir, gene_qc_dir = file.path(root, "gene_qc"), da_output_dir = file.path(root, "da_genes"),
        publication_graphs_dir = file.path(root, "publication_graphs"), integration_dir = file.path(root, "integration"))
    for (p in paths[-1L]) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    groups <- sort(unique(imported$design$group))
    contrasts <- P$trxContrastsTable(sprintf("%s_%s=group%s-group%s", groups[[1L]], groups[[2L]], groups[[1L]], groups[[2L]]))
    workflow <- list2env(list(state_update_trigger = NULL, config_list = list(), contrasts_tbl = contrasts,
        tab_status = list(quality_control = "pending", normalization = "pending")))
    workflow$state_manager <- P$createDIASessionOwner(workflow, paths, session, omic_type = "transcriptomics")
    shiny::withReactiveDomain(session, P$bindWorkflowOwnerTypeAtDesign(workflow, "TRANSCRIPTOMICS", "trx_counts"))
    owner <- workflow$state_manager
    P$recordTrxDesignProvenance(owner, imported$object, source_dir = source_dir)
    owner$saveState("trx_raw_data_s4", imported$object, list(), "Initial TranscriptomicsAssayData S4 object created after design matrix")
    list(owner = owner, workflow = workflow)
}

#' Run an expression with the package's console output and messages dropped (logger writes progress lines).
probeQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressMessages(withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"))),
        type = "output")
    value
}

probeVerdict <- function(status, predicted, observed) {
    if (!identical(status, "completed") || is.na(observed)) return("not_observed")
    if (identical(as.integer(predicted), as.integer(observed))) "met" else "differs"
}

#' One site end to end. Always returns `list(row, stages)`: a failure is recorded (status failed, the stage, the error
#' class and the first 200 characters of its message) beside the independently computed counts, never raised.
probeSite <- function(site, counts_path, design_path, listed, work_dir) {
    P <- probeNs()
    t0 <- Sys.time()
    stages <- data.frame(site = character(), stage = character(), status = character(), at = character(), stringsAsFactors = FALSE)
    stage <- "import_facts"
    mark <- function(name, status) stages[nrow(stages) + 1L, ] <<- list(site, name, status, probeNow())
    row <- as.list(stats::setNames(rep(NA, length(PROBE_COLUMNS)), PROBE_COLUMNS))
    row$site <- site; row$status <- "failed"; row$failed_stage <- NA_character_; row$error_class <- NA_character_
    row$error_message <- NA_character_; row$verdict <- "not_observed"; row$listed <- length(unique(listed))
    owner <- NULL
    on.exit(if (!is.null(owner)) try(P$closeDIAStateAdapter(owner), silent = TRUE), add = TRUE)
    tryCatch({
        mark(stage, "start")
        facts <- probeImportFacts(counts_path, design_path, listed)
        row$import_features <- facts$import_features; row$import_units <- facts$import_units
        row$present <- length(facts$present_ids); row$constant <- length(facts$constant_ids); row$all_zero <- length(facts$all_zero_ids)
        row$predicted_reach <- row$present - row$constant
        mark(stage, "done")
        stage <- "import"; mark(stage, "start")
        imported <- probeImportObject(counts_path, design_path)
        x <- P$trxAssayInputs(imported$object)
        mark(stage, "done")
        stage <- "filter_base"; mark(stage, "start")
        base <- P$trxExpressionFilter(x$counts, x$design$group)
        base_kept <- intersect(facts$present_ids, rownames(base$filtered_counts))
        row$base_kept <- length(base_kept)
        mark(stage, "done")
        stage <- "filter_protected"; mark(stage, "start")
        held <- probeOwner(work_dir, imported, counts_path)
        owner <- held$owner
        probeQuiet(P$runTrxReferenceExpressionFilter(owner, list(), protected_features = facts$listed_exact))
        probeQuiet(P$commitWorkflowOmicsStoreStep(owner, "trx_qc_finalize", "trx_qc_complete", list(),
            "QC processing complete - ready for normalization"))
        kept <- rownames(P$trxAssayInputs(probeQuiet(P$withWorkflowStateScope(owner, function() P$readTrxWorkflowState(owner, "trx_qc_complete"))))$counts)
        kept_protected <- intersect(facts$present_ids, kept)
        row$kept_protected <- length(kept_protected)
        row$kept_by_exemption <- length(setdiff(kept_protected, base_kept))
        mark(stage, "done")
        stage <- "ruv"; mark(stage, "start")
        design <- P$trxRuvDesignParameters("supplied_controls", ruv_k = 1L, ruv_k_rule = "user", ruv_control_ids = facts$listed_exact)
        run <- probeQuiet(P$runTrxReferenceRuvs(owner, NULL, list(), design_parameters = design))
        one <- function(x) if (length(x) == 1L) as.integer(x) else NA_integer_
        row$ruv_control_count <- one(run$value$outcomes$ruv_control_count)
        row$ruv_grid_count <- one(run$grid$value$chosen$n_controls)
        row$unmatched_at_ruv <- length(run$value$outcomes$ruv_control_list_unmatched)
        mark(stage, "done")
        stage <- "record"
        row$status <- "completed"
        mark(stage, "done")
    }, error = function(e) {
        mark(stage, "failed")
        row$status <<- "failed"
        row$failed_stage <<- stage
        row$error_class <<- class(e)[[1L]]
        row$error_message <<- substr(gsub("[\r\n\t]+", " ", conditionMessage(e)), 1L, 200L)
    })
    row$verdict <- probeVerdict(row$status, row$predicted_reach, row$ruv_control_count)
    row$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    list(row = as.data.frame(row[PROBE_COLUMNS], stringsAsFactors = FALSE), stages = stages)
}

probeWrite <- function(df, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    invisible(path)
}

#' All sites in turn. The results table and the progress table are rewritten after every site, so a job killed part
#' way still shows what completed; `probe-complete.txt` is written last and only here.
#' @param sites Named list; each element `list(counts = <path>, design = <path>)`.
#' @return The summary list (attempted, completed, failed, met, differs).
probeRun <- function(sites, listed, out_dir, work_root) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    rows <- list(); stages <- list()
    for (site in names(sites)) {
        got <- probeSite(site, sites[[site]]$counts, sites[[site]]$design, listed, file.path(work_root, paste0("site-", site)))
        rows[[site]] <- got$row; stages[[site]] <- got$stages
        probeWrite(do.call(rbind, rows), file.path(out_dir, "site-results.tsv"))
        probeWrite(do.call(rbind, stages), file.path(out_dir, "progress.tsv"))
        cat(probeNow(), site, got$row$status, got$row$verdict, "\n")
    }
    res <- do.call(rbind, rows)
    summary <- list(attempted = nrow(res), completed = sum(res$status == "completed"), failed = sum(res$status != "completed"),
        met = sum(res$verdict == "met"), differs = sum(res$verdict == "differs"), expected = length(sites))
    writeLines(paste(names(summary), unlist(summary), sep = "\t"), file.path(out_dir, "probe-complete.txt"))
    summary
}

#' 1 when any site did not complete or a site was not attempted; 0 otherwise (a differing count is a valid result).
probeExitStatus <- function(summary) if (summary$failed > 0L || summary$attempted != summary$expected) 1L else 0L

PROBE_FROZEN_FILES <- c("kit-295/k295-lib.R", "kit-295/plan-writer.R", "kit-163/inputs.tsv", "kit-163/prepare.R")

#' The frozen KIT-295 and KIT-163 files the data path needs, written byte for byte from a pinned commit (`git show`; the
#' request's `fetch_refs` brings the branch that holds it) into `dest`; their hashes go to `record_path`. Returns `dest`.
probeReadFrozen <- function(commit, dest, record_path) {
    hashes <- character(); blobs <- character()
    for (f in PROBE_FROZEN_FILES) {
        target <- file.path(dest, f)
        dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
        spec <- sprintf("%s:docs/qa/workflow-execution/kit/%s", commit, f)
        status <- system2("git", c("show", spec), stdout = target, stderr = FALSE)
        if (!identical(as.integer(status), 0L) || !file.exists(target) || file.size(target) == 0) {
            stop("the frozen file could not be read from the pinned commit: ", f, call. = FALSE)
        }
        hashes[[f]] <- digest::digest(file = target, algo = "sha256")
        blobs[[f]] <- system2("git", c("rev-parse", spec), stdout = TRUE)
    }
    probeWrite(data.frame(file = names(hashes), sha256 = unname(hashes), git_blob = unname(blobs), pinned_commit = commit), record_path)
    dest
}
