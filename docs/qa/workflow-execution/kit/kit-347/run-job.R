# KIT-347 job driver: runs the units of a units table through the app's own routes (msrval's valRunWorkflow, the
# default-user driver of KIT-159/KIT-317: the module servers under shiny::testServer with the rendered inputs), measured
# step by step, and, for integration units, through the exported integration API.
#
# Rscript run-job.R --work <dir> --out <dir> --units <tsv> --job <name> --pkg-root <package checkout> --val-lib <msrval library>
#                   [--lifecycle true]
#
# Units table columns: unit (id), kind (full | draw | perm | integration), n (per group; 0 = all 50), index, arm
# (primary | batch), enrich (true | false), omes (comma list; one ome, or all four for an integration unit).
# Everything runs in process (not in the managed worker). Per-step figures include the memory earlier steps left resident.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
.libPaths(c(a[["val-lib"]], .libPaths()))
suppressPackageStartupMessages({library(msrval); library(MultiScholaR)})
writeLines(as.character(Sys.getpid()), file.path(a$out, "driver.pid"))   # the sampler waits for this file
rec <- k347_recorder(file.path(a$out, "measure"), a$job)
lifecycle <- identical(a$lifecycle, "true")
units <- k347_read_tsv(a$units)
samples <- k347_read_tsv(file.path(a$work, "derived", "samples.tsv"))
targets <- k347_read_tsv(file.path(here, "targets.tsv"))
helpers <- msrval::valGuiHelpers(a[["pkg-root"]])
CELL_ROOT <- file.path(a$work, "cells")

OMES <- list(
    proteomics = list(route = "prot_lfq", tool = "maxquant", assays = NULL),
    transcriptomics = list(route = "trx_screen", tool = "trx_counts", assays = NULL),
    lipidomics = list(route = "lipid_canonical", tool = "custom", assays = "LCMS"),
    metabolomics = list(route = "metab_gc", tool = "custom", assays = "GCMS"))
IMPORT_VALUES <- list(
    lipidomics = list(`import-metabolite_id_col_custom` = "Feature.Name", `import-annotation_col_custom` = "Lipid.Class",
        `import-sample_cols_pattern` = "^P[0-9]{3}$", `import-is_pattern` = "^ITSD_NONE$"),
    metabolomics = list(`import-metabolite_id_col_custom` = "Feature.Name", `import-annotation_col_custom` = "KEGG",
        `import-sample_cols_pattern` = "^P[0-9]{3}$", `import-is_pattern` = "^ITSD_NONE$"))

# --- the unit's patients and labels ---------------------------------------------------------------------------------
unit_samples <- function(u) {
    s <- samples
    if (u$kind == "perm") {          # full n: labels permuted among all 100 patients, inside the sex strata
        s$icu <- k347_permute_labels(s, k347_unit_seed("perm", u$n, u$index))
    } else if (u$kind == "draw") {
        s <- s[s$patient %in% k347_draw(s, u$n, k347_unit_seed("draw", u$n, u$index)), ]
    } else if (u$kind %in% c("integration", "integration_perm")) {
        if (u$n > 0L) s <- s[s$patient %in% k347_draw(s, u$n, k347_unit_seed("integration_draw", u$n, u$index)), ]
        if (u$kind == "integration_perm") s$icu <- k347_permute_labels(s, k347_unit_seed("integration_perm", u$n, u$index))
    }
    s[order(s$patient), ]
}

# --- the unit's import file (the draw's columns only) ----------------------------------------------------------------
unit_files <- function(ome, s, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    d <- file.path(a$work, "derived")
    keep_patient <- function(cols) cols[!grepl("^P[0-9]{3}$", cols) | cols %in% s$patient]
    switch(ome,
        proteomics = {
            pg <- data.table::fread(file.path(d, "prot_pg.txt"), sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "")
            suffix <- sub("^.* (P[0-9]{3})$", "\\1", names(pg))
            pg <- pg[, !(grepl(" P[0-9]{3}$", names(pg)) & !suffix %in% s$patient), drop = FALSE]
            f <- file.path(dir, "proteinGroups.txt")
            data.table::fwrite(pg, f, sep = "\t", quote = FALSE, na = "")
            list(search_results = f, fasta = file.path(d, "proteome.fasta"))
        },
        transcriptomics = {
            x <- data.table::fread(file.path(d, "rna.tsv"), sep = "\t", data.table = FALSE, check.names = FALSE)
            f <- file.path(dir, "counts.tsv")
            data.table::fwrite(x[, keep_patient(names(x))], f, sep = "\t", quote = FALSE)
            list(counts = f)
        },
        {
            file <- if (ome == "lipidomics") "lipid.tsv" else "metab.tsv"
            x <- data.table::fread(file.path(d, file), sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "")
            f <- file.path(dir, paste0(ome, ".tsv"))
            data.table::fwrite(x[, keep_patient(names(x))], f, sep = "\t", quote = FALSE, na = "")
            list(assay1 = f)
        })
}

# --- the design: ICU / nonICU through the builder; the optional batch through "Assign batch" -------------------------
k347_design_actions <- function(batch_column) {
    function(api, design, contrast, prefix = "design-builder-", tech_rep = TRUE) {
        b <- function(name) paste0(prefix, name)
        groups <- unique(design$group)
        for (i in seq_along(groups)) {
            api$set(stats::setNames(list(groups[[i]]), b("new_factor")))
            api$set(stats::setNames(list(i), b("add_factor")))
        }
        for (i in seq_along(groups)) {
            api$set(stats::setNames(list(design$sample[design$group == groups[[i]]], groups[[i]], "", "", 1L),
                b(c("selected_runs", "factor1_select", "factor2_select", "factor3_select", "replicate_start"))))
            api$set(stats::setNames(list(i), b("assign_metadata")))
        }
        if (!is.null(batch_column)) {
            clicks <- 0L
            for (v in unique(design[[batch_column]])) {
                clicks <- clicks + 1L
                api$set(stats::setNames(list(design$sample[design[[batch_column]] == v], as.character(v)), b(c("selected_runs", "batch_value"))))
                api$set(stats::setNames(list(clicks), b("assign_batch")))
            }
        }
        api$set(stats::setNames(list(contrast[[1L]], contrast[[2L]], "~ 0 + group"), b(c("contrast_group1", "contrast_group2", "formula_string"))))
        api$set(stats::setNames(list(1L), b("add_contrast")))
        api$set(stats::setNames(list(1L), b("save_results")))
    }
}

# --- one ome of one unit through the route, every step measured -----------------------------------------------------
run_ome <- function(ome, u, s, tag, summary = FALSE) {
    spec <- OMES[[ome]]
    wd <- file.path(CELL_ROOT, tag, ome)
    files <- unit_files(ome, s, file.path(wd, "in"))
    batch_col <- if (identical(u$arm, "batch")) paste0("batch_", c(proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", transcriptomics = "none")[[ome]]) else NULL
    if (!is.null(batch_col) && !batch_col %in% names(s)) batch_col <- NULL   # RNA: one batch, no batch arm
    design <- data.frame(sample = s$patient, group = ifelse(s$icu == 1L, "ICU", "nonICU"), stringsAsFactors = FALSE)
    if (!is.null(batch_col)) design[[batch_col]] <- s[[batch_col]]
    h <- helpers
    h$guiEntryDesignActions <- k347_design_actions(batch_col)
    script <- msrval::valActionScript(spec$route, assays = spec$assays, import_tool = spec$tool,
        import_values = IMPORT_VALUES[[ome]] %||% list(), contrasts = list(c("ICU", "nonICU")),
        summary = if (summary) list(label = paste0("k347_", tag), description = "KIT-347 benchmark unit") else NULL)
    script$steps <- lapply(script$steps, function(st) {
        run <- st$run; id <- st$id
        st$run <- function(api) k347_step(rec, paste0(ome, ":", id), function() run(api))
        st
    })
    k347_set_context(rec, tag)
    res <- msrval::valRunWorkflow(script, files, design, helpers = h, pkg_root = a[["pkg-root"]], work_dir = wd,
        tables_dir = file.path(wd, "tables"), project = TRUE, seed = k347_unit_seed("full", 0L, 1L),
        on_complete = if (ome == "proteomics") function(ctx) shiny::isolate(ctx$workflow_data$da_analysis_results_list) else NULL)
    res$wd <- wd
    res$design_columns <- names(design)
    res
}

da_summary <- function(res, ome, unit) {
    f <- file.path(res$wd, "tables", "da.tsv")
    if (!identical(res$exit, "completed") || !file.exists(f)) {
        return(data.frame(unit = unit, ome = ome, exit = res$exit, n_tested = NA, n_bh_sig = NA, share_p05 = NA, top20 = NA))
    }
    da <- k347_read_tsv(f)
    ok <- is.finite(da$p)
    top <- da$feature_id[ok][order(da$p[ok])][seq_len(min(20L, sum(ok)))]
    data.frame(unit = unit, ome = ome, exit = res$exit, n_tested = sum(ok), n_bh_sig = sum(da$s_own[ok] < K347$alpha, na.rm = TRUE),
        share_p05 = mean(da$p[ok] < K347$alpha), top20 = paste(top, collapse = ";"))
}

append_tsv <- function(x, name) k347_write_tsv(if (file.exists(file.path(a$out, name))) rbind(k347_read_tsv(file.path(a$out, name)), x) else x, file.path(a$out, name))

# --- proteomics per-omic enrichment (g:Profiler through the app's engine; spaced, outside the cell's closed proxies) --------
prot_enrichment <- function(res, tag) {
    obj <- res$value
    da_obj <- if (methods::is(obj, "S4") && "da_data" %in% methods::slotNames(obj)) obj else
        Filter(function(x) methods::is(x, "S4") && "da_data" %in% methods::slotNames(x), as.list(obj))[[1L]]
    first <- da_obj@da_data[[1L]]
    id_col <- intersect(c("Protein.IDs", "Protein.ID", "uniprot_acc", "Protein.Ids"), names(first))[[1L]]
    pathway_dir <- file.path(res$wd, "pathways"); dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)
    er <- k347_online(rec, function() MultiScholaR::processEnrichments(da_results = da_obj, taxon_id = 9606, up_cutoff = 0,
        down_cutoff = 0, q_cutoff = 0.05, pathway_dir = pathway_dir, protein_id_column = id_col,
        contrast_names = names(da_obj@da_data)))
    rows <- list()
    for (cn in names(da_obj@da_data)) for (dir in c("up", "down")) {
        t <- tryCatch(MultiScholaR::getEnrichmentResult(er, cn, dir), error = function(e) NULL)
        if (is.data.frame(t) && nrow(t)) {
            t$key <- k347_term_key(t$term_id %||% t$term_name)
            t <- t[order(t$p_value), ]; t$rank <- seq_len(nrow(t))
            rows[[length(rows) + 1L]] <- data.frame(tag = tag, contrast = cn, direction = dir, key = t$key, term_size = t$term_size %||% NA,
                p_adjusted = t$p_value, rank = t$rank, n_terms = nrow(t))
        }
    }
    if (length(rows)) do.call(rbind, rows) else NULL
}

# --- the instrument controls (lifecycle only) ---------------------------------------------------------------------------
controls <- function() {
    k347_set_context(rec, "control")
    k347_step(rec, "control_alloc_1gib_and_child", function() {
        child <- system2("python3", c("-I", "-c", shQuote("import time; x = bytearray(256 * 2**20); x[::4096] = b'1' * len(x[::4096]); time.sleep(4)")), wait = FALSE)
        x <- numeric(2^27); x[seq(1L, length(x), 512L)] <- 1   # 1 GiB, touched
        Sys.sleep(4); rm(x); invisible(gc())
    })
    k347_step(rec, "control_failing_step", function() stop("deliberate failure of the lifecycle control"), reraise = FALSE)
    k347_step(rec, "control_idle", function() Sys.sleep(1.5))
}

# --- integration of one unit ------------------------------------------------------------------------------------------
run_integration <- function(u, s, tag) {
    omes <- strsplit(u$omes, ",")[[1L]]
    proj <- file.path(CELL_ROOT, tag, "int-project"); dir.create(file.path(proj, "integration"), recursive = TRUE, showWarnings = FALSE)
    for (o in omes) {
        res <- run_ome(o, u, s, tag, summary = TRUE)
        append_tsv(da_summary(res, o, tag), "unit-results.tsv")
        if (!identical(res$exit, "completed")) return(list(status = paste0("ome_not_completed:", o)))
        src <- file.path(res$wd, "project", OMES[[o]]$route, "integration")
        file.copy(list.files(src, full.names = TRUE), file.path(proj, "integration"), recursive = TRUE)
    }
    k347_set_context(rec, tag)
    inputs <- k347_step(rec, "int:find_inputs", function() integrationFindInputs(proj))
    k347_write_tsv(inputs$omics, file.path(a$out, "integration", paste0(tag, "-omics.tsv")))
    project <- k347_step(rec, "int:open_project", function() integrationOpenProject(inputs, store_root = file.path(CELL_ROOT, tag, "store")))
    match <- k347_step(rec, "int:match_samples", function() integrationMatchSamples(project))
    confirmed <- k347_step(rec, "int:confirm_match", function() integrationConfirmMatch(project, match))
    model <- k347_step(rec, "int:train_model", function() integrationTrainModel(project, confirmed, overrides = list()))
    results <- k347_step(rec, "int:results", function() integrationGetResults(project, model))
    k347_write_tsv(results$tables$association, file.path(a$out, "integration", paste0(tag, "-association.tsv")))
    # factor sign: the factor's relation to ICU is fixed before any direction is read (N6)
    fv <- results$results$factor_values
    if (is.data.frame(fv) && "group" %in% names(fv)) {
        fcols <- setdiff(names(fv), c("sample", "biological_sample", "group", "sample_id"))
        fcols <- fcols[vapply(fv[fcols], is.numeric, logical(1))]
        ori <- data.frame(factor = fcols, sign_icu = vapply(fcols, function(f) sign(mean(fv[[f]][fv$group == "ICU"], na.rm = TRUE) - mean(fv[[f]][fv$group == "nonICU"], na.rm = TRUE)), numeric(1)))
        k347_write_tsv(ori, file.path(a$out, "integration", paste0(tag, "-orientation.tsv")))
    }
    key <- Sys.getenv("STRING_API_KEY")
    if (!nzchar(key) && !lifecycle) k347_stop("STRING_API_KEY is not set")
    assoc <- results$tables$association
    shown <- assoc$factor[order(assoc$p_value)][seq_len(min(3L, nrow(assoc)))]
    id_cols <- list(); for (v in inputs$views$view[grepl("^metabolomics", inputs$views$view)]) id_cols[[v]] <- "KEGG"
    for (f in unique(c(results$factor, shown))) {
        enr <- k347_step(rec, paste0("int:enrich:", f), function() k347_online(rec, function()
            integrationEnrichFactor(project, results, factor = f, api_key = if (nzchar(key)) key else NULL, id_columns = id_cols)),
            reraise = FALSE)
        if (is.list(enr)) {
            writeLines(enr$skipped, file.path(a$out, "integration", paste0(tag, "-", f, "-skipped.txt")))
            for (nm in names(enr$enrichments)) {
                t <- enr$enrichments[[nm]]$terms
                if (is.data.frame(t)) {
                    t$key <- k347_term_key(t[[intersect(c("term_id", "term", "id", "term_name"), names(t))[[1L]]]])
                    k347_write_tsv(t[!is.na(t$key) & t$key %in% k347_term_key(targets$term_key), , drop = FALSE],
                        file.path(a$out, "integration", paste0(tag, "-", f, "-", gsub("[^A-Za-z0-9]+", "_", nm), "-targets.tsv")))
                    k347_write_tsv(cbind(data.frame(key = t$key, n_terms = nrow(t)), t[, grepl("size|count|members|^n_", names(t), ignore.case = TRUE) & !grepl("p_?val|adj|fdr", names(t), ignore.case = TRUE), drop = FALSE]), file.path(a$out, "integration", paste0(tag, "-", f, "-", gsub("[^A-Za-z0-9]+", "_", nm), "-terms.tsv")))
                }
            }
        }
    }
    integrationCloseProject(project)
    list(status = "completed")
}

# --- the loop -------------------------------------------------------------------------------------------------------------
dir.create(file.path(a$out, "integration"), recursive = TRUE, showWarnings = FALSE)
if (lifecycle) controls()
for (i in seq_len(nrow(units))) {
    u <- as.list(units[i, ])
    u$n <- as.integer(u$n); u$index <- as.integer(u$index)
    tag <- u$unit
    s <- unit_samples(u)
    done <- tryCatch({
        if (u$kind %in% c("integration", "integration_perm")) run_integration(u, s, tag) else {
            ome <- u$omes
            res <- run_ome(ome, u, s, tag)
            append_tsv(da_summary(res, ome, tag), "unit-results.tsv")
            k347_write_tsv(res$steps, file.path(a$out, "steps-app", paste0(tag, ".tsv")))
            if (u$kind == "full" || identical(u$enrich, "true")) {
                if (ome == "proteomics" && identical(res$exit, "completed")) {
                    en <- prot_enrichment(res, tag); if (!is.null(en)) append_tsv(en, "prot-enrichment-terms.tsv")
                }
                if (u$kind == "full" && file.exists(file.path(res$wd, "tables", "da.tsv")))
                    file.copy(file.path(res$wd, "tables", "da.tsv"), file.path(a$out, paste0("da-", tag, ".tsv")))
            }
            list(status = res$exit)
        }
    }, error = function(e) list(status = paste0("driver_error:", class(e)[[1L]], ":", substr(conditionMessage(e), 1L, 200L))))
    append_tsv(data.frame(unit = tag, kind = u$kind, n = u$n, index = u$index, arm = u$arm, status = done$status), "units-status.tsv")
    unlink(file.path(CELL_ROOT, tag), recursive = TRUE)   # per-sample derived data never stays or leaves the runner
}
cat("job finished\n")
