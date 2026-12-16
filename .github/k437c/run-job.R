# KIT-347 job driver: runs the units of a units table through the app's own routes (msrval's valRunWorkflow, the
# default-user driver of KIT-159/KIT-317: the module servers under shiny::testServer with the rendered inputs), measured
# step by step, and, for integration units, through the exported integration API.
#
# Rscript run-job.R --work <dir> --out <dir> --units <tsv> --job <name> --pkg-root <package checkout> --val-lib <msrval library>
#                   [--lifecycle true] [--fresh true]
#
# Units table columns: unit (id), kind (full | draw | perm | integration | integration_perm), n (per group; 0 = all 50), index,
# arm (primary | batch), enrich (true | false), omes (comma list; one ome, or all four for an integration unit).
# Everything runs in process (not in the managed worker). Per-step figures include the memory earlier steps left resident;
# with --fresh true every unit runs in its own R process (a child of this one, so the 1 s tree sampler still sees it).
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "lib.R"))
a <- k347_args()
child_run <- identical(a$child, "true")
fresh <- identical(a$fresh, "true") && !child_run
if (!child_run) writeLines(as.character(Sys.getpid()), file.path(a$out, "driver.pid"))   # the sampler waits for this file
.libPaths(c(a[["val-lib"]], .libPaths()))
suppressPackageStartupMessages({library(msrval); library(MultiScholaR)})
ns <- asNamespace("MultiScholaR")
rec <- k347_recorder(file.path(a$out, "measure"), a$job)
lifecycle <- identical(a$lifecycle, "true")
units <- k347_read_tsv(a$units)
samples <- k347_read_tsv(file.path(a$work, "derived", "samples.tsv"))
targets <- k347_read_tsv(file.path(here, "targets.tsv"))
helpers <- msrval::valGuiHelpers(a[["pkg-root"]])
CELL_ROOT <- file.path(a$work, "cells")
NO_PROXY_ENV <- c(http_proxy = NA, https_proxy = NA, HTTP_PROXY = NA, HTTPS_PROXY = NA, no_proxy = NA, NO_PROXY = NA)

OMES <- list(
    proteomics = list(route = "prot_lfq", tool = "maxquant", assays = NULL),
    transcriptomics = list(route = "trx_screen", tool = "trx_counts", assays = NULL),
    lipidomics = list(route = "lipid_canonical", tool = "custom", assays = "LCMS"),
    metabolomics = list(route = "metab_gc", tool = "custom", assays = "GCMS"))
# The lipid panel names its custom id input lipid_id_col_custom (F01); the metabolite panel metabolite_id_col_custom.
IMPORT_VALUES <- list(
    lipidomics = list(`import-lipid_id_col_custom` = "Feature.Name", `import-annotation_col_custom` = "Lipid.Class",
        `import-sample_cols_pattern` = "^p[0-9]{3}$", `import-is_pattern` = "^ITSD_NONE$"),
    metabolomics = list(`import-metabolite_id_col_custom` = "Feature.Name", `import-annotation_col_custom` = "KEGG",
        `import-sample_cols_pattern` = "^p[0-9]{3}$", `import-is_pattern` = "^ITSD_NONE$"))

append_tsv <- function(x, name) k347_write_tsv(if (file.exists(file.path(a$out, name))) rbind(k347_read_tsv(file.path(a$out, name)), x) else x, file.path(a$out, name))

# --- the unit's patients and labels ---------------------------------------------------------------------------------
unit_seed <- function(u) {
    switch(u$kind, perm = k347_unit_seed("perm", u$n, u$index), draw = k347_unit_seed("draw", u$n, u$index),
        perm_rel = k347_unit_seed("perm_rel", u$n, u$index), integration_enrich_null = k347_unit_seed("integration_enrich_null", u$n, u$index),
        integration = k347_unit_seed("integration_draw", u$n, u$index), integration_perm = k347_unit_seed("integration_perm", u$n, u$index),
        NA_integer_)
}
unit_samples <- function(u) {
    if (identical(u$kind, "all")) {   # KIT-437 Series C: every kept Sample run of the ome with a known COVID status; COVID against non-COVID, at least 10 per group
        f <- file.path(a$work, "derived", paste0("samples_all-", u$omes, ".tsv"))
        if (!file.exists(f)) k347_stop("no all-set table for ", u$omes)
        s <- k347_read_tsv(f)
        if (sum(s$covid == 1L) < 10L || sum(s$covid == 0L) < 10L) k347_stop("the all set of ", u$omes, " has fewer than 10 per COVID group")
        return(s[order(s$patient), ])
    }
    s <- samples
    if (u$kind %in% c("perm", "perm_rel")) {          # full n: labels permuted among all 100 patients, inside the sex strata (perm_rel: KIT-428's fresh seeds)
        s$icu <- k347_permute_labels(s, k347_unit_seed(u$kind, u$n, u$index))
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
    sfx <- if (identical(current$kind, "all")) "_all" else ""   # KIT-437: the all set's own import tables
    keep_patient <- function(cols) cols[!grepl("^p[0-9]{3}$", cols) | cols %in% s$patient]
    switch(ome,
        proteomics = {
            pg <- data.table::fread(file.path(d, paste0("prot_pg", sfx, ".txt")), sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "")
            suffix <- sub("^.* (p[0-9]{3})$", "\\1", names(pg))
            pg <- pg[, !(grepl(" p[0-9]{3}$", names(pg)) & !suffix %in% s$patient), drop = FALSE]
            f <- file.path(dir, "proteinGroups.txt")
            data.table::fwrite(pg, f, sep = "\t", quote = FALSE, na = "")
            list(search_results = f, fasta = file.path(d, "proteome.fasta"))
        },
        transcriptomics = {
            x <- data.table::fread(file.path(d, paste0("rna", sfx, ".tsv")), sep = "\t", data.table = FALSE, check.names = FALSE)
            f <- file.path(dir, "counts.tsv")
            data.table::fwrite(x[, keep_patient(names(x))], f, sep = "\t", quote = FALSE)
            list(counts = f)
        },
        {
            file <- paste0(if (ome == "lipidomics") "lipid" else "metab", sfx, ".tsv")
            x <- data.table::fread(file.path(d, file), sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "")
            f <- file.path(dir, paste0(ome, ".tsv"))
            data.table::fwrite(x[, keep_patient(names(x))], f, sep = "\t", quote = FALSE, na = "")
            list(assay1 = f)
        })
}

# --- the UniProt annotation cache (proteomics): recorded once per work folder, outside the cell (F08) --------------------
# msrval closes the cell's proxies, so the design step cannot retrieve; every KIT-159 proteomics cell passes a cache.
uniprot_cache_file <- function() {
    dir <- file.path(a$work, "uniprot-cache"); f <- file.path(dir, "uniprot_annotations.RDS")
    if (file.exists(f)) return(f)
    k347_set_context(rec, "setup")
    k347_step(rec, "uniprot_cache", function() k347_online(rec, function() {
        pg <- data.table::fread(file.path(a$work, "derived", "prot_pg.txt"), sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "")
        col <- grep("^Protein IDs$|^Protein\\.IDs$", names(pg), value = TRUE)[[1L]]
        acc <- unique(trimws(unlist(strsplit(pg[[col]], ";", fixed = TRUE))))
        r <- msrval::valRecordUniprotCache(data.frame(Protein.IDs = acc[nzchar(acc)]), "Protein.IDs", 9606L, dir)
        k347_write_tsv(data.frame(accessions = length(acc), rows = nrow(r$table), release = r$release, release_source = r$release_source,
            sha256 = r$sha256), file.path(a$out, "uniprot-cache.tsv"))
    }))
    f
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

# --- g:Profiler membership (F12): every annotated set among the measured features, no outcome read ---------------------
# One call with query = background = the tested gene names, significant = FALSE, user_threshold = 1; `intersection_size`
# is then the number of measured members of the set. Written to membership-<view>.tsv (term ids and sizes only).
run_membership <- function(ids, view, tag) {
    ids <- unique(ids[!is.na(ids) & nzchar(ids)])
    if (!length(ids)) k347_stop("membership: no gene names for the ", view, " view")
    excl <- tryCatch(isTRUE(ns$omicGuiConfig("proteomics")$enrichment$exclude_iea), error = function(e) FALSE)
    r <- k347_step(rec, paste0("membership:", view), function() k347_online(rec, function()
        withr::with_envvar(NO_PROXY_ENV, gprofiler2::gost(query = ids, organism = "hsapiens", ordered_query = FALSE,
            sources = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"), user_threshold = 1, correction_method = "fdr",
            exclude_iea = excl, domain_scope = "custom", custom_bg = ids, significant = FALSE, evcodes = FALSE))))
    if (is.null(r) || is.null(r$result) || !nrow(r$result)) k347_stop("membership: g:Profiler returned no sets for the ", view, " view")
    m <- data.frame(set = k347_term_key(r$result$term_id), term_size_in_background = as.integer(r$result$intersection_size),
        source = r$result$source, stringsAsFactors = FALSE)
    m <- m[!is.na(m$set), , drop = FALSE]
    m <- m[order(-m$term_size_in_background), ]; m <- m[!duplicated(m$set), ]
    k347_write_tsv(cbind(tag = tag, view = view, n_background = length(ids), gprofiler_version = as.character(r$meta$version %||% NA), m), file.path(a$out, paste0("membership-", view, ".tsv")))
    invisible(m)
}

# --- what the app held after the cell: the saved design, the formula and the RUV design DA ran with (F06) ----------------
read_back <- function(ctx, ome, tag, arm) {
    wd <- ctx$workflow_data
    got <- function(f) tryCatch(shiny::isolate(f()), error = function(e) NULL)
    dm <- got(function() wd$design_matrix)
    formula <- got(function() wd$config_list$deAnalysisParameters$formula_string)
    ct <- got(function() wd$contrasts_tbl)
    vals <- ctx$inputs$values
    ruv_ids <- names(vals)[grepl("ruv_design|ruv_mode", names(vals))]
    # KIT-428 H6: the test the app selected (the selector's value when DA ran), the test the fit ran (the argument trxDaFit received), and
    # the test the app recommends for the design
    trx <- identical(ome, "transcriptomics")
    sel_id <- grep("(^|-)da_test$", names(vals), value = TRUE)
    sel <- if (trx && length(sel_id)) as.character(vals[[sel_id[[1L]]]]) else if (trx) "unreadable" else "not_applicable"
    ran <- if (trx) { if (length(current$da_test_ran)) utils::tail(current$da_test_ran, 1L) else "unreadable" } else "not_applicable"
    recommended <- if (trx) { r <- got(function() ns$trxDaRecommendation(wd)); if (is.list(r)) as.character(r$test) else "unreadable" } else "not_applicable"
    current$da_test_selected <- sel; current$da_test_ran_last <- ran
    field <- c("design_columns", "design_rows", "formula", "contrasts", "ruv_inputs", "da_test_selected", "da_test_ran", "da_test_recommended")
    value <- c(if (is.data.frame(dm)) paste(names(dm), collapse = ";") else "unreadable",
        if (is.data.frame(dm)) as.character(nrow(dm)) else "unreadable",
        if (length(formula)) as.character(formula[[1L]]) else "unreadable",
        if (is.data.frame(ct)) paste(ct$full_format, collapse = ";") else "unreadable",
        if (length(ruv_ids)) paste(paste0(ruv_ids, "=", vapply(vals[ruv_ids], function(v) paste(as.character(v), collapse = ","), "")), collapse = ";") else "none",
        sel, ran, recommended)
    append_tsv(data.frame(unit = tag, ome = ome, arm = arm, field = field, value = value, stringsAsFactors = FALSE), "design-record.tsv")
}

# --- proteomics per-omic enrichment through the app's own entry point (F03) --------------------------------------------
# runWorkflowEnrichment: the significance column of the DA tab (BH by default since KIT-325), the gene-name id rule for
# g:Profiler, the annotation refusal and the organism filter (off, as in the app's default). The cell closes the proxies;
# the call is made inside the cell's session, so they are cleared for it.
prot_on_complete <- function(ctx, tag, u) {
    wd <- ctx$workflow_data
    read_back(ctx, "proteomics", tag, u$arm)
    out <- list(terms = NULL)
    if (identical(u$enrich, "true") || u$kind == "full") {
        config <- ns$omicGuiConfig("proteomics")$enrichment
        manifest <- shiny::isolate(wd$da_analysis_results_list)
        sel <- shiny::isolate(wd$contrasts_tbl)$friendly_names[[1L]]
        parameters <- list(selected_contrast = sel, organism_taxid = as.character(config$taxon$default), up_cutoff = config$cutoffs$up$value,
            down_cutoff = config$cutoffs$down$value, q_cutoff = config$cutoffs$q$value, correction_method = config$correction$selected,
            enable_organism_filter = FALSE)
        # msrval sets MULTISCHOLAR_TEST_MODE for the whole cell and in test mode the kernel is the app's deterministic double (five
        # fixed "E2E" terms) and the annotation refusal is skipped (F31): the call runs with test mode off, and the status records it
        tm <- NA
        run <- k347_step(rec, "proteomics:enrichment", function() k347_online(rec, function()
            withr::with_envvar(c(NO_PROXY_ENV, MULTISCHOLAR_TEST_MODE = "false"), withr::with_options(list(multischolar.test_mode = FALSE), {
                tm <<- ns$is_test_mode()
                shiny::isolate(ns$runWorkflowEnrichment(wd, config, manifest, parameters, ctx$paths, refuse_missing_da = TRUE))
            }))), reraise = FALSE)
        if (!is.null(run)) {
            er <- run$results
            rows <- list()
            for (cn in names(er@enrichment_data)) for (dir in c("up", "down")) {
                t <- tryCatch(MultiScholaR::getEnrichmentResult(er, cn, dir), error = function(e) NULL)
                tt <- if (is.list(t)) t$result else NULL
                if (is.data.frame(tt) && nrow(tt)) {
                    r <- k347_enrich_rows(tt, "gprofiler")
                    rows[[length(rows) + 1L]] <- cbind(tag = tag, contrast = cn, direction = dir, r)
                }
            }
            out$terms <- if (length(rows)) do.call(rbind, rows)
            append_tsv(data.frame(unit = tag, status = "ran", lists_with_terms = length(rows), lists_not_tested = NROW(run$not_tested), lists_not_tested_empty = sum(as.integer(run$not_tested$proteins) == 0L, na.rm = TRUE), lists_no_list = NROW(run$no_list), lists_small = NROW(run$small_list), small_list_sizes = k347_small_sizes(run$small_list),   # lists the app could not test (a data.frame: NROW, not its column count; W13), how many of them held 0 features, and the directions with no list at all (an empty list is no discovery, VAL-873)
                test_mode = tm, service = paste(run$service %||% "none", collapse = ";")), "prot-enrichment-status.tsv")
        } else append_tsv(data.frame(unit = tag, status = "did_not_run", lists_with_terms = NA_integer_, lists_not_tested = NA_integer_, lists_not_tested_empty = NA_integer_, lists_no_list = NA_integer_, lists_small = NA_integer_, small_list_sizes = NA_character_, test_mode = tm, service = NA_character_), "prot-enrichment-status.tsv")
    }
    if (u$kind == "full") {
        files <- list.files(ctx$paths$da_output_dir, "_long_annot\\.tsv$", full.names = TRUE)
        if (!length(files)) k347_stop("no annotated DA table to take the measured gene names from")
        bg <- unique(unlist(lapply(files, function(f) { x <- k347_read_tsv(f); if (!"gene_name" %in% names(x)) k347_stop("DA table without gene_name"); ns$stripEnrichmentIdSuffix(x[["gene_name"]]) })))
        run_membership(bg, "proteomics", tag)
    }
    out
}

# --- one ome of one unit through the route, every step measured -----------------------------------------------------
run_ome <- function(ome, u, s, tag, summary = FALSE) {
    spec <- OMES[[ome]]
    current$da_test_ran <- NULL; current$da_test_selected <- NA_character_
    wd <- file.path(CELL_ROOT, tag, ome)
    files <- unit_files(ome, s, file.path(wd, "in"))
    batch_col <- if (identical(u$arm, "batch")) paste0("batch_", c(proteomics = "prot", lipidomics = "lipid", metabolomics = "metab", transcriptomics = "none")[[ome]]) else NULL
    if (!is.null(batch_col) && !batch_col %in% names(s)) batch_col <- NULL   # RNA: one batch, no batch arm
    # KIT-437: the all set's design is COVID against non-COVID; every other unit keeps the ICU design
    groups <- if (identical(u$kind, "all")) c("COVID", "nonCOVID") else c("ICU", "nonICU")
    flag <- if (identical(u$kind, "all")) s$covid else s$icu
    design <- data.frame(sample = s$patient, group = ifelse(flag == 1L, groups[[1L]], groups[[2L]]), stringsAsFactors = FALSE)
    append_tsv(data.frame(unit = tag, ome = ome, kind = u$kind, n_samples = nrow(s), group1 = groups[[1L]], n1 = sum(flag == 1L), group2 = groups[[2L]], n2 = sum(flag == 0L)), "unit-design.tsv")
    if (!is.null(batch_col)) design[[batch_col]] <- s[[batch_col]]
    h <- helpers
    h$guiEntryDesignActions <- k347_design_actions(batch_col)
    script <- msrval::valActionScript(spec$route, assays = spec$assays, import_tool = spec$tool,
        import_values = IMPORT_VALUES[[ome]] %||% list(), contrasts = list(groups),
        summary = if (summary) list(label = paste0("k347_", tag), description = "KIT-347 benchmark unit") else NULL)
    if (ome == "lipidomics") {   # msrval's structural pattern for the import step does not list the lipid id input (F01)
        old <- script$steps[[1L]]$structural
        script$steps[[1L]]$structural <- sub("metabolite_id_col_custom|", "metabolite_id_col_custom|lipid_id_col_custom|", old, fixed = TRUE)
        if (identical(old, script$steps[[1L]]$structural)) k347_stop("the structural pattern of the import step did not change")
    }
    # KIT-428 H12/H13: an RNA unit whose arm names a test runs that test (limma-voom or edgeR); the other RNA units run the test the app
    # selects for their design (the recommendation observer updates the selector, the driver applies the update)
    forced_test <- if (ome == "transcriptomics") c(trx_limma_voom = "limma_voom", trx_edger_QL = "edgeR_QL")[as.character(u$arm %||% "primary")] else NA_character_
    script$steps <- lapply(script$steps, function(st) {
        run <- st$run; id <- st$id
        if (!is.na(forced_test[[1L]]) && identical(id, "da")) {
            st$structural <- "^de-da_test$"
            inner <- run; test <- unname(forced_test[[1L]])
            run <- function(api) {
                forced_api <- api
                forced_api$defaults <- function(ui_fn, module = NULL) { api$defaults(ui_fn, module); api$set(stats::setNames(list(test), "de-da_test")) }
                inner(forced_api)
            }
        }
        st$run <- function(api) k347_step(rec, paste0(ome, ":", id), function() run(api))
        st
    })
    # the batch arm names the shipped route for a declared batch: the RUV design option batch_in_model (VAL-559/560); the
    # primary arm is the shipped default (no batch declared)
    cache <- if (ome == "proteomics") uniprot_cache_file()   # evaluated here: the cell closes the proxies before it would force a promise (F32)
    arm <- if (!is.null(batch_col)) list(id = "ruv_batch_in_model", kind = "workflow", builder = "design", design = "batch_in_model") else msrval::valArmShipped()
    k347_set_context(rec, tag)
    complete <- if (ome == "proteomics") function(ctx) prot_on_complete(ctx, tag, u) else function(ctx) { read_back(ctx, ome, tag, u$arm); NULL }
    res <- msrval::valRunWorkflow(script, files, design, arm = arm, helpers = h, pkg_root = a[["pkg-root"]], work_dir = wd,
        tables_dir = file.path(wd, "tables"), project = TRUE, seed = k347_unit_seed("full", 0L, 1L),
        uniprot_cache = cache, on_complete = complete)
    res$wd <- wd
    if (!is.null(res$hook) && !identical(res$hook$status, "ok")) append_tsv(data.frame(unit = tag, ome = ome, hook = res$hook$status, class = res$hook$class %||% NA), "hook-errors.tsv")
    res
}

da_summary <- function(res, ome, unit) {
    f <- file.path(res$wd, "tables", "da.tsv")
    if (!identical(res$exit, "completed") || !file.exists(f)) {
        return(data.frame(unit = unit, ome = ome, exit = res$exit, n_tested = NA, n_bh_sig = NA, n_s_own_sig = NA, share_p05 = NA, top20 = NA,
            da_test_selected = NA_character_, da_test_ran = NA_character_))
    }
    da <- k347_read_tsv(f)
    ok <- is.finite(da$p)
    # the declared gate statistic: Benjamini-Hochberg within contrast and assay (F13); msrval's s_own is Storey's q for three omes
    bh <- k347_bh_by(da$p[ok], da$contrast[ok], da$assay[ok])
    top <- da$feature_id[ok][order(da$p[ok])][seq_len(min(20L, sum(ok)))]
    data.frame(unit = unit, ome = ome, exit = res$exit, n_tested = sum(ok), n_bh_sig = sum(bh < K347$alpha),
        n_s_own_sig = sum(da$s_own[ok] < K347$alpha, na.rm = TRUE), share_p05 = mean(da$p[ok] < K347$alpha), top20 = paste(top, collapse = ";"),
        da_test_selected = if (identical(ome, "transcriptomics")) current$da_test_selected %||% NA_character_ else NA_character_,
        da_test_ran = if (identical(ome, "transcriptomics")) current$da_test_ran_last %||% NA_character_ else NA_character_)
}

# --- the instrument controls (lifecycle only) ---------------------------------------------------------------------------
controls <- function() {
    k347_set_context(rec, "control")
    k347_step(rec, "control_idle_before", function() Sys.sleep(1.5))
    k347_step(rec, "control_alloc_1gib_and_child", function() {
        # processx: the child stays in R's process tree (system2(wait = FALSE) detaches it through a shell; F02)
        child <- processx::process$new("python3", c("-I", "-c", "import time; x = bytearray(256 * 2**20); x[::4096] = b'1' * len(x[::4096]); time.sleep(4)"))
        x <- numeric(2^27); x[seq(1L, length(x), 512L)] <- 1   # 1 GiB, touched
        Sys.sleep(4); rm(x); invisible(gc())
        child$wait(10000); if (child$is_alive()) child$kill()
    })
    # an enrichment answer with no term (a header-only table, or no column at all) is a result with 0 rows for every engine (I-D1, O-D1):
    # the counted path's own function on the shapes the lifecycle's real answers did not have; stops the job's controls if it does not
    k347_step(rec, "control_zero_term_enrich_rows", function() {
        empty <- list(string = data.frame(termID = character(), falseDiscoveryRate = numeric(), direction = character()),
            camera = data.frame(ID = character(), p.adjust = numeric(), Direction = character(), setSize = integer()),
            gprofiler = data.frame(term_id = character(), p_value = numeric(), term_size = integer()))
        for (e in names(empty)) for (t in list(empty[[e]], data.frame())) {
            r <- k347_enrich_rows(t, e)
            if (nrow(r) != 0L || !all(c("key", "p_adjusted", "direction_raw", "size", "rank", "n_terms") %in% names(r))) stop("a zero-term answer did not read as 0 rows for ", e)
        }
    })
    k347_step(rec, "control_failing_step", function() stop("deliberate failure of the lifecycle control"), reraise = FALSE)
    k347_step(rec, "control_idle", function() Sys.sleep(1.5))
    k347_step(rec, "control_online_spaced", function() { k347_online(rec, function() 1); k347_online(rec, function() 2) })
}

# --- downloads of the KEGG and Reactome tables: once per job, spaced, recorded (F19, F23, F27) -----------------------------
orig_download <- get("integrationEnrichmentDownload", envir = ns)
download_cache <- new.env()
current <- new.env()   # the unit being run (the service-version rows name it)
# the release replies (KEGG info/kegg, Reactome database/version) are read before and after the mapping so that a release change inside the job
# is seen by the app (integration_enrichment_release_changed): they are never memoised; only the mapping bodies are (I-D11). Each reply's text is recorded.
release_url <- function(url) grepl("/info/kegg$|/database/version$", url)
memo_download <- function(url, timeout_seconds = 300) {
    if (!release_url(url) && !is.null(download_cache[[url]])) return(download_cache[[url]])
    body <- k347_online(rec, function() orig_download(url, timeout_seconds))
    if (release_url(url)) try(append_tsv(data.frame(unit = current$unit %||% NA_character_, factor = NA_character_, set = "release", field = url,
        value = k347_clean_message(rawToChar(body), 120L)), "service-versions.tsv"), silent = TRUE)
    if (!release_url(url)) download_cache[[url]] <- body
    append_tsv(data.frame(url = url, bytes = length(body), sha256 = digest::digest(body, algo = "sha256", serialize = FALSE),
        at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")), "service-downloads.tsv")
    body
}

flat <- function(x, prefix = "") {
    if (!is.list(x) || is.null(names(x))) return(NULL)
    unlist(lapply(names(x), function(n) {
        v <- x[[n]]
        if (is.list(v)) flat(v, paste0(prefix, n, ".")) else if (is.atomic(v) && length(v) == 1L && !is.na(v)) stats::setNames(as.character(v), paste0(prefix, n))
    }))
}

# --- integration of one unit ------------------------------------------------------------------------------------------
# KIT-428: the work of an integration unit is split in the model (four omes, match, training, results, the tables every unit writes) and
# what follows it (the enrichment of the real factor; or, for the permuted-factor null and the calibration, queries of STRING on a
# permuted or a planted list, in a job that keeps the model it trained for its units).

# factor orientation (N6, F14): the factor's relation to ICU, then the app's own direction sign (largest absolute weight over the views
# positive), as the enrichment ranks features against sign * factor
integration_orientation <- function(results) {
    fv <- results$results$factor_values
    w <- results$results$weights
    fcols <- setdiff(names(fv), c("biological_sample", "group"))
    fcols <- fcols[vapply(fv[fcols], is.numeric, logical(1))]
    do.call(rbind, lapply(fcols, function(f) {
        raw <- sign(mean(fv[[f]][fv$group == "ICU"], na.rm = TRUE) - mean(fv[[f]][fv$group == "nonICU"], na.rm = TRUE))
        wf <- w[w$factor == f & is.finite(w$weight), , drop = FALSE]
        dsign <- if (nrow(wf)) (if (wf$weight[which.max(abs(wf$weight))] < 0) -1 else 1) else NA_real_
        data.frame(factor = f, sign_icu_raw = raw, direction_sign = dsign, orientation = raw * dsign)
    }))
}

# the tables every integration unit writes after the results: association, variance explained (H2), the support with the leave-out
# correlations (H3, KIT-349), the features that entered the model (H15) and the identity record of the scored factor (H7)
integration_tables <- function(results, tag) {
    I <- file.path(a$out, "integration")
    assoc <- results$results$association   # raw table: factor, p_value, p_adjusted, status (the display table has formatted text)
    k347_write_tsv(assoc, file.path(I, paste0(tag, "-association.tsv")))
    try({
        var <- k347_variance_frame(results$results$variance)
        k347_write_tsv(var, file.path(I, paste0(tag, "-variance.tsv")))
        fv <- results$results$factor_values
        fcols <- setdiff(names(fv), c("biological_sample", "group")); fcols <- fcols[vapply(fv[fcols], is.numeric, logical(1))]
        k347_write_tsv(k347_identity(fv, results$factor, fcols, var, assoc), file.path(I, paste0(tag, "-identity.tsv")))
    }, silent = TRUE)
    try(k347_write_tsv(k347_model_counts(results$results$weights), file.path(I, paste0(tag, "-modelfeatures.tsv"))), silent = TRUE)
    # KIT-349: the support of each factor and the number of leave-out refits are recorded and reported, not gated (VAL-870 (3));
    # KIT-428 H3: with the leave-out correlations the figure reports (no sample identifier)
    try(k347_write_tsv(k347_support_frame(results$results$support), file.path(I, paste0(tag, "-support.tsv"))), silent = TRUE)
    current$model_ids <- split(as.character(results$results$weights$feature_id), as.character(results$results$weights$view))
    assoc
}

# the four omes of the unit through the route, then the integration model; the project stays open (the caller closes it)
integration_model <- function(u, s, tag) {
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
    project <- NULL; done <- FALSE
    on.exit(if (!done && !is.null(project)) try(integrationCloseProject(project), silent = TRUE), add = TRUE)
    inputs <- k347_step(rec, "int:find_inputs", function() integrationFindInputs(proj))
    k347_write_tsv(inputs$omics, file.path(a$out, "integration", paste0(tag, "-omics.tsv")))
    project <- k347_step(rec, "int:open_project", function() integrationOpenProject(inputs, store_root = file.path(CELL_ROOT, tag, "store")))
    match <- k347_step(rec, "int:match_samples", function() integrationMatchSamples(project))
    confirmed <- k347_step(rec, "int:confirm_match", function() integrationConfirmMatch(project, match))
    model <- k347_step(rec, "int:train_model", function() integrationTrainModel(project, confirmed, overrides = list()))
    results <- k347_step(rec, "int:results", function() integrationGetResults(project, model))
    assoc <- integration_tables(results, tag)
    done <- TRUE
    list(status = "ok", project = project, inputs = inputs, results = results, assoc = assoc)
}

run_integration <- function(u, s, tag) {
    m <- integration_model(u, s, tag)
    if (!identical(m$status, "ok")) return(list(status = m$status))
    project <- m$project; results <- m$results; assoc <- m$assoc; inputs <- m$inputs
    on.exit(try(integrationCloseProject(project), silent = TRUE), add = TRUE)
    if (identical(u$kind, "integration_perm")) return(list(status = "completed"))   # the MOFA2 null reads the association only (F26)
    ori <- integration_orientation(results)
    k347_write_tsv(ori, file.path(a$out, "integration", paste0(tag, "-orientation.tsv")))
    key <- Sys.getenv("STRING_API_KEY")
    if (!nzchar(key) && !lifecycle) k347_stop("STRING_API_KEY is not set")
    id_cols <- list(); for (v in inputs$views$view[grepl("^metabolomics", inputs$views$view)]) id_cols[[v]] <- "KEGG"
    enrich <- unique(c(results$factor, assoc$factor[which(assoc$p_adjusted < K347$alpha)]))   # every associated factor, plus the app's own
    tkeys <- targets$term_key
    for (f in enrich) {
        enr <- k347_step(rec, paste0("int:enrich:", f), function() k347_online(rec, function()
            integrationEnrichFactor(project, results, factor = f, api_key = if (nzchar(key)) key else NULL, id_columns = id_cols)),
            reraise = FALSE)
        if (!is.list(enr)) next
        writeLines(if (length(enr$skipped)) enr$skipped else "none", file.path(a$out, "integration", paste0(tag, "-", f, "-skipped.txt")))
        for (nm in names(enr$enrichments)) {
            en <- enr$enrichments[[nm]]
            t <- en$terms
            if (!is.data.frame(t)) next
            engine <- if (grepl(" string$", nm)) "string" else "camera"
            rows <- k347_enrich_rows(t, engine)
            slug <- gsub("[^A-Za-z0-9]+", "_", nm)
            hit <- rows[!is.na(rows$key) & rows$key %in% tkeys, , drop = FALSE]
            # a view with no target among its terms still writes its (empty) table; cbind of scalars with 0 rows would stop the unit
            k347_write_tsv(data.frame(tag = rep(tag, nrow(hit)), factor = rep(f, nrow(hit)), set = rep(nm, nrow(hit)), engine = rep(engine, nrow(hit)), hit),
                file.path(a$out, "integration", paste0(tag, "-", f, "-", slug, "-targets.tsv")))
            if (engine == "camera") {   # membership: every tested set with its size, no p-value (F12)
                k347_write_tsv(data.frame(set = rep(nm, nrow(rows)), key = rows$key, size = rows$size)[!is.na(rows$key), ],
                    file.path(a$out, "integration", paste0(tag, "-", f, "-", slug, "-sizes.tsv")))
            }
            # KIT-428 H1: the app's own summary sentences (a plain character vector), the direction sentence redacted to the view and the sign
            if (is.character(en$summary) && length(en$summary))
                writeLines(k347_redact_summary(en$summary, current$direction_ids), file.path(a$out, "integration", paste0(tag, "-", f, "-", slug, "-summary.txt")))
            # KIT-428 H4, H5: the identifiers STRING knew (the product's own fields), the terms returned per category, the rows of the sets scored
            if (engine == "string") {
                head <- data.frame(unit = tag, factor = f, set = nm, stringsAsFactors = FALSE)
                if (!is.null(en$identifiers)) append_tsv(cbind(head, k347_lookup_row(en$identifiers)), "string-counts.tsv")
                sz <- k347_term_sizes(t); if (nrow(sz)) append_tsv(cbind(head, sz), "string-term-sizes.tsv")
                dt <- k347_target_detail(t, tkeys); if (!is.null(dt)) append_tsv(cbind(head, dt), "string-target-detail.tsv")
            }
            v <- flat(en$summary)
            if (length(v)) append_tsv(data.frame(unit = tag, factor = f, set = nm, field = names(v), value = unname(v)), "service-versions.tsv")
            vocab <- if (engine == "string" && "direction" %in% names(t)) unique(as.character(t$direction)) else if (engine == "camera") unique(as.character(t$Direction)) else NULL
            if (length(vocab)) append_tsv(data.frame(unit = tag, engine = engine, values = paste(sort(vocab), collapse = ";")), "direction-vocabulary.tsv")
        }
    }
    if (lifecycle) {   # the app's own replay from the recorded answers: only whether the repeated terms equal the saved ones
        rp <- k347_step(rec, "int:replay", function() integrationReplayProject(integrationCloseProject(project)), reraise = FALSE)
        ec <- if (is.list(rp)) rp$enrichment_comparison else NULL
        append_tsv(if (is.data.frame(ec) && nrow(ec)) data.frame(unit = tag, mode = as.character(ec$mode), ranking_equal = as.character(ec$ranking_equal),
            terms_equal = as.character(ec$terms_equal), terms_identical = as.character(ec$terms_identical))
            else data.frame(unit = tag, mode = NA_character_, ranking_equal = NA_character_, terms_equal = NA_character_, terms_identical = NA_character_), "replay-enrichment.tsv")
    }
    list(status = "completed")
}

# --- KIT-428 H7 and H10: STRING queried on a permuted factor and on planted sets ----------------------------------------------
# One model per job, trained as `full-int` trains it (the same four omes, the same declared seeds), kept for the job's units.
enrich_cache <- new.env()
enrich_model <- function(u, s) {
    if (!is.null(enrich_cache$m)) return(enrich_cache$m)
    tag <- paste0("model-", a$job)
    m <- integration_model(list(unit = tag, kind = "integration", n = 0L, index = 1L, arm = "primary", enrich = "false", omes = u$omes), s, tag)
    if (!identical(m$status, "ok")) k347_stop("the full-n model of the job did not complete: ", m$status)
    ori <- integration_orientation(m$results)
    f <- m$results$factor
    enrich_cache$m <- c(m, list(tag = tag, factor = f, orientation = ori$orientation[ori$factor == f][[1L]]))
    enrich_cache$m
}
# the STRING views of one omic of the model (the real call enriches each against STRING)
enrich_view <- function(m, omic) {
    vo <- ns$integrationViewOmics(ns$integrationImportedObject(m$project$manager, "inputs"))
    names(vo)[vo == omic][[1L]]
}
# `with_ranking(m, view, values, fn)`: the state scope, the model's product, the ranking of the view for the factor values `values` (NULL:
# the real values) mapped as the real call maps it, and `fn(p, mapped)`; mirrors runIntegrationEnrichment's own steps
with_ranking <- function(m, view, permute, fn) {
    manager <- m$project$manager
    ns$withWorkflowStateScope(manager, function() {
        context <- manager$.context
        export <- context$snapshot$exports[[ns$INTEGRATION_MODEL_OPERATION]]
        source <- export$source
        value <- ns$hydrateSavedWorkflowEntity(context$store, export$reference)$value
        object <- ns$readWorkflowExecutionComponents(manager, source, fields = c("features", "design_matrix", "inputs"))
        n_samples <- length(ns$integrationEnrichmentViewSamples(object, value, export$parameters, view))
        p <- ns$integrationResolveEnrichmentParameters(list(factor = m$factor, view = view, database = "string"), value, object, n_samples, model_parameters = export$parameters)
        if (!is.null(permute)) value$factors[[m$factor]] <- permute(value$factors, object)
        ranking <- ns$integrationEnrichmentRank(object, manager, source, value, export$parameters, p$factor, p$view, p$correlation_method, p$min_samples)
        mapped <- ns$integrationEnrichmentMappedList(ranking, p, object@features[[p$view]])
        fn(p, mapped)
    })
}
string_query <- function(p, ranked, key) {
    q <- get("integrationStringRankedEnrichment", envir = ns)
    q(ranked[c("identifier", "value")], key, p$string_species, ns$integrationEnrichmentStringOptions(p, ns$INTEGRATION_STRING_DEFAULT_HOST))
}

run_enrich_null <- function(u, s, tag) {
    key <- Sys.getenv("STRING_API_KEY"); if (!nzchar(key)) k347_stop("STRING_API_KEY is not set")
    m <- enrich_model(u, s); k347_set_context(rec, tag)
    seed <- k347_unit_seed("integration_enrich_null", 0L, u$index)
    tkeys <- targets$term_key
    failed <- character()
    for (omic in c("proteomics", "transcriptomics")) {
        view <- enrich_view(m, omic); set_name <- paste(view, "string")
        r <- k347_step(rec, paste0("int:enrichnull:", view), function() k347_online(rec, function() with_ranking(m, view,
            function(factors, object) {   # the factor's values permuted among the patients inside the sex strata, the same permutation for both views
                # the model's samples are its biological samples (the app's design column, not always the run name): the run of a biological sample is its patient
                dm <- object@design_matrix; run <- dm$run[match(as.character(factors$biological_sample), as.character(dm$biological_sample))]
                sex <- s$sex[match(as.character(run), s$patient)]
                if (anyNA(sex)) k347_stop("a patient of the model has no sex in the design table: ", sum(is.na(sex)), " of ", length(sex), " biological samples unmatched")
                k347_permute_within(factors[[m$factor]], sex, seed)
            },
            function(p, mapped) { resp <- string_query(p, mapped$table, key); resp })), reraise = FALSE)
        if (is.null(r)) { failed <- c(failed, view); next }
        terms <- r$terms
        rows <- k347_enrich_rows(terms, "string")
        hit <- rows[!is.na(rows$key) & rows$key %in% tkeys, , drop = FALSE]
        if (nrow(hit)) append_tsv(data.frame(unit = tag, set = set_name, key = hit$key, p_adjusted = hit$p_adjusted, rank = hit$rank, n_terms = hit$n_terms,
            direction_icu = k347_direction_icu(hit$direction_raw, m$orientation), stringsAsFactors = FALSE), "enrichnull-terms.tsv")
        sz <- k347_term_sizes(terms)
        append_tsv(if (nrow(sz)) cbind(data.frame(unit = tag, set = set_name), sz) else data.frame(unit = tag, set = set_name, category = NA_character_, n_terms = 0L, max_genes_in_set = NA_real_), "enrichnull-sizes.tsv")
        append_tsv(cbind(data.frame(unit = tag, set = set_name, terms_total = nrow(terms), string_version = k347_string_version(r), stringsAsFactors = FALSE),
            k347_lookup_row(ns$integrationStringLookupCounts(r$request))), "enrichnull-answers.tsv")
    }
    list(status = if (length(failed)) paste0("view_failed:", paste(failed, collapse = ",")) else "completed")
}

run_calibration <- function(u, s, tag) {
    key <- Sys.getenv("STRING_API_KEY"); if (!nzchar(key)) k347_stop("STRING_API_KEY is not set")
    m <- enrich_model(u, s); k347_set_context(rec, tag)
    kind <- u$arm   # "rna" or "protein"
    view <- enrich_view(m, c(rna = "transcriptomics", protein = "proteomics")[[kind]])
    sets <- targets[targets$view != "" & grepl("integration_string", targets$engine) & vapply(strsplit(targets$view, ";"), function(v) kind %in% v, logical(1)), , drop = FALSE]
    excl <- tryCatch(isTRUE(ns$omicGuiConfig("proteomics")$enrichment$exclude_iea), error = function(e) FALSE)
    # KIT-428 (VAL-54 mechanics): g:Profiler's answer for 12,934 identifiers with evidence codes does not fit the runner's memory in one call (the RNA
    # job was killed twice at about 19 min, exit 143, no artifact). The members of a scored set come from its own data source, so one call per source the
    # scored sets need is made, only the rows of the scored sets are kept, and the memory is given back between calls. The query, the custom background
    # and every option are those of the single call; the rows are the same ones (checked on the protein view in the lifecycle).
    rss_mib <- function() { l <- grep("^VmRSS:", readLines("/proc/self/status"), value = TRUE); as.numeric(gsub("[^0-9]", "", l)) / 1024 }
    skeys <- sets$term_key
    gost_sources <- function(ids, sources) {
        withr::with_envvar(NO_PROXY_ENV, gprofiler2::gost(query = ids, organism = "hsapiens", ordered_query = FALSE,
            sources = sources, user_threshold = 1, correction_method = "fdr", exclude_iea = excl,
            domain_scope = "custom", custom_bg = ids, significant = FALSE, evcodes = TRUE))$result
    }
    keep_sets <- function(res) { k <- k347_term_key(res$term_id); res[!is.na(k) & k %in% skeys, , drop = FALSE] }
    prepared <- k347_step(rec, paste0("calib:members:", kind), function() k347_online(rec, function() with_ranking(m, view, NULL, function(p, mapped) {
        ids <- unique(mapped$table$identifier)
        srcs <- c(if (any(grepl("^GO:", skeys))) c("GO:BP", "GO:MF", "GO:CC"), if (any(grepl("^KEGG:", skeys))) "KEGG", if (any(grepl("^REAC:", skeys))) "REAC")
        parts <- list()
        for (src in srcs) {
            parts[[src]] <- keep_sets(gost_sources(ids, src)); gc()
            message(sprintf("KIT-347 gost %s: %d rows kept, RSS %.0f MiB", src, nrow(parts[[src]]), rss_mib()))
        }
        res <- do.call(rbind, parts); if (is.null(res)) res <- data.frame(term_id = character(), intersection = character(), stringsAsFactors = FALSE)
        if (lifecycle && kind == "protein") {   # the equality check of the split: the rows of the scored sets of the single call, term ids, p and intersections
            one <- keep_sets(gost_sources(ids, c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"))); gc()
            o1 <- one[order(one$term_id), ]; o2 <- res[order(res$term_id), ]
            same <- function(f) { x <- o1[[f]]; y <- o2[[f]]; if (is.numeric(x)) isTRUE(all.equal(x, y, tolerance = 1e-12)) else identical(as.character(x), as.character(y)) }
            norm_int <- function(v) vapply(strsplit(as.character(v), ",", fixed = TRUE), function(z) paste(sort(z), collapse = ","), "")
            append_tsv(data.frame(rows_single = nrow(o1), rows_split = nrow(o2), term_ids_identical = identical(o1$term_id, o2$term_id),
                p_value_identical = same("p_value"), intersection_identical = identical(norm_int(o1$intersection), norm_int(o2$intersection)), stringsAsFactors = FALSE), "calibration-gost-equality.tsv")
        }
        list(p = p, ids = ids, result = res)
    })))
    for (i in seq_len(nrow(sets))) {
        k <- sets$term_key[[i]]
        r <- prepared$result[!is.na(k347_term_key(prepared$result$term_id)) & k347_term_key(prepared$result$term_id) == k, , drop = FALSE]
        members <- if (nrow(r)) intersect(strsplit(as.character(r$intersection[[1L]]), ",", fixed = TRUE)[[1L]], prepared$ids) else character()
        if (length(members) < K347$min_set_size) {   # the size rule: a set of fewer than 5 measured members is not scored, so no call is made
            append_tsv(data.frame(view = kind, set_id = sets$set[[i]], key = k, members_measured = length(members), returned = NA, fdr = NA_real_, can_return = NA, outcome = "not_scored_size", string_version = NA_character_), paste0("calibration-", kind, ".tsv"))
            next
        }
        vals <- k347_calibration_values(prepared$ids, members)
        resp <- k347_step(rec, paste0("calib:", kind, ":", sets$set[[i]]), function() k347_online(rec, function() string_query(prepared$p, vals, key)), reraise = FALSE)
        if (is.null(resp)) {   # VAL-994: not answered within the app's own limit is a recorded outcome and the unit goes on; any other failure stops it
            oc <- k347_calibration_outcome(FALSE, k347_last_step_status(rec))
            if (is.na(oc)) k347_stop("the STRING call for ", sets$set[[i]], " in the ", kind, " view failed")
            append_tsv(data.frame(view = kind, set_id = sets$set[[i]], key = k, members_measured = length(members), returned = NA, fdr = NA_real_, can_return = NA, outcome = oc, string_version = NA_character_), paste0("calibration-", kind, ".tsv"))
            next
        }
        crow <- k347_calibration_row(kind, sets$set[[i]], k, length(members), resp$terms); crow$string_version <- k347_string_version(resp)
        append_tsv(crow, paste0("calibration-", kind, ".tsv"))
    }
    list(status = "completed")
}

# --- the loop -------------------------------------------------------------------------------------------------------------
run_unit <- function(u) {
    tag <- u$unit
    current$unit <- tag
    current$kind <- u$kind   # KIT-437: unit_files reads the all set's tables for kind "all"
    s <- unit_samples(u)
    append_tsv(data.frame(unit = tag, kind = u$kind, n = u$n, index = u$index, seed = unit_seed(u)), "unit-seeds.tsv")
    current$observe <- !u$kind %in% c("integration_enrich_null", "integration_calibration"); current$seen <- list(); current$direction_ids <- character()
    done <- tryCatch({
        if (u$kind == "integration_enrich_null") run_enrich_null(u, s, tag) else if (u$kind == "integration_calibration") run_calibration(u, s, tag)
        else if (u$kind %in% c("integration", "integration_perm")) run_integration(u, s, tag) else {
            ome <- u$omes
            res <- run_ome(ome, u, s, tag)
            append_tsv(da_summary(res, ome, tag), "unit-results.tsv")
            k347_write_tsv(res$steps, file.path(a$out, "steps-app", paste0(tag, ".tsv")))
            if (identical(res$exit, "completed")) {
                if (ome == "proteomics" && is.data.frame(res$value$terms)) append_tsv(res$value$terms, "prot-enrichment-terms.tsv")
                if (ome == "transcriptomics" && u$kind == "full" && identical(u$arm, "primary")) {
                    da <- k347_read_tsv(file.path(res$wd, "tables", "da.tsv"))
                    run_membership(unique(da$feature_id[is.finite(da$p)]), "transcriptomics", tag)
                }
                if (u$kind == "full") file.copy(file.path(res$wd, "tables", "da.tsv"), file.path(a$out, paste0("da-", tag, ".tsv")))
            }
            list(status = res$exit)
        }
    }, error = function(e) list(status = paste0("driver_error:", class(e)[[1L]], ":", k347_clean_message(conditionMessage(e)))))
    append_tsv(data.frame(unit = tag, kind = u$kind, n = u$n, index = u$index, arm = u$arm, status = done$status), "units-status.tsv")
    unlink(file.path(CELL_ROOT, tag), recursive = TRUE)   # per-sample derived data never stays or leaves the runner
}

main <- function() {
    dir.create(file.path(a$out, "integration"), recursive = TRUE, showWarnings = FALSE)
    if (lifecycle && !child_run) controls()
    # KIT-437: the UniProt annotation cache is built once here, in the parent (context "setup"), so that no unit's child carries it
    if (fresh && "proteomics" %in% units$omes) uniprot_cache_file()
    for (i in seq_len(nrow(units))) {
        if (fresh) {   # one R process per unit: the step figures carry nothing the earlier units left resident (F22)
            one <- file.path(a$work, paste0("unit-", i, ".tsv")); k347_write_tsv(units[i, , drop = FALSE], one)
            args <- unlist(lapply(setdiff(names(a), c("units", "fresh", "child")), function(n) c(paste0("--", n), a[[n]])))
            # KIT-437: a per-unit time limit (the units table's limit_s, none for other tables); the child's whole tree is killed at the limit
            limit <- if ("limit_s" %in% names(units)) as.numeric(units$limit_s[[i]]) else Inf
            ch <- processx::run(file.path(R.home("bin"), "Rscript"), c("--vanilla", file.path(here, "run-job.R"), args, "--units", one, "--fresh", "false", "--child", "true"),
                echo = TRUE, error_on_status = FALSE, timeout = limit, cleanup_tree = TRUE)
            sf <- file.path(a$out, "units-status.tsv")   # a child that died (crash, OOM kill) leaves no status row: record it
            if (!file.exists(sf) || !units$unit[[i]] %in% k347_read_tsv(sf)$unit)
                append_tsv(data.frame(unit = units$unit[[i]], kind = units$kind[[i]], n = units$n[[i]], index = units$index[[i]], arm = units$arm[[i]], status = if (isTRUE(ch$timeout)) "stopped: time limit" else paste0("child_exit:", ch$status)), "units-status.tsv")
        } else {
            u <- as.list(units[i, ]); u$n <- as.integer(u$n); u$index <- as.integer(u$index)
            run_unit(u)
        }
    }
    if (!child_run) {   # mean pairwise overlap of the 100 draws per n (from the planner's seeds; no patient list leaves the runner)
        k347_write_tsv(do.call(rbind, lapply(c(3L, 6L, 10L, 20L), function(n) data.frame(n_group = n, draws = 100L,
            mean_pairwise_overlap = k347_mean_overlap(lapply(1:100, function(i) k347_draw(samples, n, k347_unit_seed("draw", n, i))))))),
            file.path(a$out, "overlap.tsv"))
    }
    if (!child_run) {   # the manifest: versions of everything the run used (F23)
        dir.create(file.path(a$out, "manifest"), recursive = TRUE, showWarnings = FALSE)
        writeLines(utils::capture.output(print(utils::sessionInfo())), file.path(a$out, "manifest", "sessionInfo.txt"))
        pk <- utils::installed.packages(.libPaths())[, c("Package", "Version", "LibPath")]
        k347_write_tsv(as.data.frame(pk), file.path(a$out, "manifest", "installed-packages.tsv"))
        k347_write_tsv(data.frame(key = c("base_seed", "gate_level", "alpha", "min_set_size"), value = c(K347$base_seed, K347$gate_level, K347$alpha, K347$min_set_size)),
            file.path(a$out, "manifest", "constants.tsv"))
    }
    if (!is.null(enrich_cache$m)) try(integrationCloseProject(enrich_cache$m$project), silent = TRUE)
    cat("job finished\n")
}
# the size of each STRING answer the app is about to store (one text cell; the app's saved-table writer refuses a row over 64 MiB):
# an observation only, the answer is passed on unchanged
orig_store <- get("integrationStoreServiceResponse", envir = ns)
observe_store <- function(context, response) {
    try({
    # aggregate numbers only: bytes of each text column of the answer, the pieces the app splits it into, the rows per STRING
    # category (the category's own label, never a term)
    txt <- paste(as.character(response$response$results_tsv), collapse = "")   # an answer without a results table is logged as 0 bytes
    chunk <- tryCatch(as.numeric(get("integrationServiceAnswerChunkChars", envir = ns)()), error = function(e) NA_real_)
    cats <- tryCatch({
        d <- data.table::fread(text = txt, sep = "\t", select = "category", data.table = FALSE)
        paste(paste0(names(table(d$category)), "=", as.integer(table(d$category))), collapse = ";")
    }, error = function(e) "unreadable")
    append_tsv(data.frame(results_tsv_bytes = nchar(txt, type = "bytes"), results_tsv_chars = nchar(txt, type = "chars"),
        other_columns_bytes = sum(nchar(c(response$service, response$method, as.character(jsonlite::toJSON(response$version)), as.character(jsonlite::toJSON(response$request)),
            as.character(jsonlite::toJSON(response$response$submission)), as.character(jsonlite::toJSON(response$response$status))), type = "bytes")),
        pieces = if (is.finite(chunk)) max(1, ceiling(nchar(txt, type = "chars") / chunk)) else NA_real_,
        terms_per_category = cats, at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")), "string-answer-sizes.tsv")
    # the service version of the answer (VAL-845 (8)): the app's own `version` field, named by unit and service
    append_tsv(data.frame(unit = current$unit %||% NA_character_, factor = NA_character_, set = as.character(response$service %||% NA),
        field = "version", value = k347_clean_message(jsonlite::toJSON(response$version, auto_unbox = TRUE), 200L)), "service-versions.tsv")
    }, silent = TRUE)   # an observation never fails the unit
    orig_store(context, response)
}
# KIT-428: observations only (each passes the call on unchanged): the time of each STRING look-up and of each STRING call (the typical
# and the worst look-up time are measured, not assumed), the counts of each ranked list (H4), the test a transcriptomics fit received (H6)
orig_lookup <- get("integrationStringLookup", envir = ns)
timed_lookup <- function(...) {
    t0 <- proc.time()[["elapsed"]]
    r <- orig_lookup(...)
    try(append_tsv(data.frame(unit = current$unit %||% NA_character_, sent = as.integer(r$sent), state = as.character(r$state),
        chunks = as.integer(ceiling(r$sent / as.numeric(get("INTEGRATION_STRING_LOOKUP_CHUNK", envir = ns)))), seconds = round(proc.time()[["elapsed"]] - t0, 2)), "string-lookup-times.tsv"), silent = TRUE)
    r
}
orig_query <- get("integrationStringRankedEnrichment", envir = ns)
timed_query <- function(...) {
    t0 <- proc.time()[["elapsed"]]; ok <- FALSE
    on.exit(try(append_tsv(data.frame(unit = current$unit %||% NA_character_, status = if (ok) "ok" else "error",
        seconds = round(proc.time()[["elapsed"]] - t0, 2), identifiers = if (ok) as.integer(r$request$identifiers) else NA_integer_,
        polls = if (ok) as.integer(r$request$polls) else NA_integer_), "string-call-times.tsv"), silent = TRUE), add = TRUE)
    r <- orig_query(...)
    ok <- TRUE
    r
}
orig_mapped <- get("integrationEnrichmentMappedList", envir = ns)
observe_mapped <- function(ranking, p, features) {
    out <- orig_mapped(ranking, p, features)
    if (isTRUE(current$observe)) try({
        current$direction_ids <- unique(c(current$direction_ids, as.character(ranking$direction$feature_id)))
        k <- paste(p$factor, p$view, p$database)
        if (is.null(current$seen[[k]])) {
            current$seen[[k]] <- TRUE
            append_tsv(cbind(data.frame(unit = current$unit %||% NA_character_, factor = p$factor, view = p$view, database = p$database, stringsAsFactors = FALSE),
                k347_rank_counts(ranking$ranking, ranking$samples, current$model_ids[[p$view]]),
                data.frame(mapped = as.integer(out$counts$mapped), unmapped = as.integer(out$counts$unmapped), duplicated = as.integer(out$counts$duplicated))), "rank-counts.tsv")
        }
    }, silent = TRUE)
    out
}
orig_trx_fit <- get("trxDaFit", envir = ns)
observe_trx_fit <- function(counts, pdata, formula, da_test = NULL) {
    current$da_test_ran <- c(current$da_test_ran, ns$daTestMethod(da_test))
    orig_trx_fit(counts, pdata, formula, da_test)
}
testthat::with_mocked_bindings(main(), integrationEnrichmentDownload = memo_download, integrationStoreServiceResponse = observe_store,
    integrationStringLookup = timed_lookup, integrationStringRankedEnrichment = timed_query, integrationEnrichmentMappedList = observe_mapped,
    trxDaFit = observe_trx_fit, .package = "MultiScholaR")
