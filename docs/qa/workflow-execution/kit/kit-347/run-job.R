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
        integration = k347_unit_seed("integration_draw", u$n, u$index), integration_perm = k347_unit_seed("integration_perm", u$n, u$index),
        NA_integer_)
}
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
    keep_patient <- function(cols) cols[!grepl("^p[0-9]{3}$", cols) | cols %in% s$patient]
    switch(ome,
        proteomics = {
            pg <- data.table::fread(file.path(d, "prot_pg.txt"), sep = "\t", data.table = FALSE, check.names = FALSE, na.strings = "")
            suffix <- sub("^.* (p[0-9]{3})$", "\\1", names(pg))
            pg <- pg[, !(grepl(" p[0-9]{3}$", names(pg)) & !suffix %in% s$patient), drop = FALSE]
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
    field <- c("design_columns", "design_rows", "formula", "contrasts", "ruv_inputs")
    value <- c(if (is.data.frame(dm)) paste(names(dm), collapse = ";") else "unreadable",
        if (is.data.frame(dm)) as.character(nrow(dm)) else "unreadable",
        if (length(formula)) as.character(formula[[1L]]) else "unreadable",
        if (is.data.frame(ct)) paste(ct$full_format, collapse = ";") else "unreadable",
        if (length(ruv_ids)) paste(paste0(ruv_ids, "=", vapply(vals[ruv_ids], function(v) paste(as.character(v), collapse = ","), "")), collapse = ";") else "none")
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
            append_tsv(data.frame(unit = tag, status = "ran", lists_with_terms = length(rows), lists_not_tested = NROW(run$not_tested), lists_not_tested_empty = sum(as.integer(run$not_tested$proteins) == 0L, na.rm = TRUE), lists_no_list = NROW(run$no_list),   # lists the app could not test (a data.frame: NROW, not its column count; W13), how many of them held 0 features, and the directions with no list at all (an empty list is no discovery, VAL-873)
                test_mode = tm, service = paste(run$service %||% "none", collapse = ";")), "prot-enrichment-status.tsv")
        } else append_tsv(data.frame(unit = tag, status = "did_not_run", lists_with_terms = NA_integer_, lists_not_tested = NA_integer_, lists_not_tested_empty = NA_integer_, lists_no_list = NA_integer_, test_mode = tm, service = NA_character_), "prot-enrichment-status.tsv")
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
    if (ome == "lipidomics") {   # msrval's structural pattern for the import step does not list the lipid id input (F01)
        old <- script$steps[[1L]]$structural
        script$steps[[1L]]$structural <- sub("metabolite_id_col_custom|", "metabolite_id_col_custom|lipid_id_col_custom|", old, fixed = TRUE)
        if (identical(old, script$steps[[1L]]$structural)) k347_stop("the structural pattern of the import step did not change")
    }
    script$steps <- lapply(script$steps, function(st) {
        run <- st$run; id <- st$id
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
        return(data.frame(unit = unit, ome = ome, exit = res$exit, n_tested = NA, n_bh_sig = NA, n_s_own_sig = NA, share_p05 = NA, top20 = NA))
    }
    da <- k347_read_tsv(f)
    ok <- is.finite(da$p)
    # the declared gate statistic: Benjamini-Hochberg within contrast and assay (F13); msrval's s_own is Storey's q for three omes
    bh <- k347_bh_by(da$p[ok], da$contrast[ok], da$assay[ok])
    top <- da$feature_id[ok][order(da$p[ok])][seq_len(min(20L, sum(ok)))]
    data.frame(unit = unit, ome = ome, exit = res$exit, n_tested = sum(ok), n_bh_sig = sum(bh < K347$alpha),
        n_s_own_sig = sum(da$s_own[ok] < K347$alpha, na.rm = TRUE), share_p05 = mean(da$p[ok] < K347$alpha), top20 = paste(top, collapse = ";"))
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
    project <- NULL
    on.exit(if (!is.null(project)) try(integrationCloseProject(project), silent = TRUE), add = TRUE)
    inputs <- k347_step(rec, "int:find_inputs", function() integrationFindInputs(proj))
    k347_write_tsv(inputs$omics, file.path(a$out, "integration", paste0(tag, "-omics.tsv")))
    project <- k347_step(rec, "int:open_project", function() integrationOpenProject(inputs, store_root = file.path(CELL_ROOT, tag, "store")))
    match <- k347_step(rec, "int:match_samples", function() integrationMatchSamples(project))
    confirmed <- k347_step(rec, "int:confirm_match", function() integrationConfirmMatch(project, match))
    model <- k347_step(rec, "int:train_model", function() integrationTrainModel(project, confirmed, overrides = list()))
    results <- k347_step(rec, "int:results", function() integrationGetResults(project, model))
    assoc <- results$results$association   # raw table: factor, p_value, p_adjusted, status (the display table has formatted text)
    k347_write_tsv(assoc, file.path(a$out, "integration", paste0(tag, "-association.tsv")))
    # KIT-349: the support of each factor and the number of leave-out refits are recorded and reported, not gated (VAL-870 (3))
    try({
        sup <- results$results$support
        k347_write_tsv(if (!is.null(sup) && is.data.frame(sup$table) && nrow(sup$table)) data.frame(factor = sup$table$factor, status = sup$table$status,
            reason = k347_clean_message(sup$table$reason %||% NA_character_), refits = as.integer(sup$refits %||% NA), stringsAsFactors = FALSE)
            else data.frame(factor = NA_character_, status = "not_assessed", reason = NA_character_, refits = as.integer(sup$refits %||% 0L), stringsAsFactors = FALSE),
            file.path(a$out, "integration", paste0(tag, "-support.tsv")))
    }, silent = TRUE)
    if (identical(u$kind, "integration_perm")) return(list(status = "completed"))   # the MOFA2 null reads the association only (F26)
    # factor orientation (N6, F14): the factor's relation to ICU, then the app's own direction sign (largest absolute
    # weight over the views positive), as the enrichment ranks features against sign * factor
    fv <- results$results$factor_values
    w <- results$results$weights
    fcols <- setdiff(names(fv), c("biological_sample", "group"))
    fcols <- fcols[vapply(fv[fcols], is.numeric, logical(1))]
    ori <- do.call(rbind, lapply(fcols, function(f) {
        raw <- sign(mean(fv[[f]][fv$group == "ICU"], na.rm = TRUE) - mean(fv[[f]][fv$group == "nonICU"], na.rm = TRUE))
        wf <- w[w$factor == f & is.finite(w$weight), , drop = FALSE]
        dsign <- if (nrow(wf)) (if (wf$weight[which.max(abs(wf$weight))] < 0) -1 else 1) else NA_real_
        data.frame(factor = f, sign_icu_raw = raw, direction_sign = dsign, orientation = raw * dsign)
    }))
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
            t <- enr$enrichments[[nm]]$terms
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
            v <- flat(enr$enrichments[[nm]]$summary)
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

# --- the loop -------------------------------------------------------------------------------------------------------------
run_unit <- function(u) {
    tag <- u$unit
    current$unit <- tag
    s <- unit_samples(u)
    append_tsv(data.frame(unit = tag, kind = u$kind, n = u$n, index = u$index, seed = unit_seed(u)), "unit-seeds.tsv")
    done <- tryCatch({
        if (u$kind %in% c("integration", "integration_perm")) run_integration(u, s, tag) else {
            ome <- u$omes
            res <- run_ome(ome, u, s, tag)
            append_tsv(da_summary(res, ome, tag), "unit-results.tsv")
            k347_write_tsv(res$steps, file.path(a$out, "steps-app", paste0(tag, ".tsv")))
            if (identical(res$exit, "completed")) {
                if (ome == "proteomics" && is.data.frame(res$value$terms)) append_tsv(res$value$terms, "prot-enrichment-terms.tsv")
                if (ome == "transcriptomics" && u$kind == "full") {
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
    for (i in seq_len(nrow(units))) {
        if (fresh) {   # one R process per unit: the step figures carry nothing the earlier units left resident (F22)
            one <- file.path(a$work, paste0("unit-", i, ".tsv")); k347_write_tsv(units[i, , drop = FALSE], one)
            args <- unlist(lapply(setdiff(names(a), c("units", "fresh", "child")), function(n) c(paste0("--", n), a[[n]])))
            ch <- processx::run(file.path(R.home("bin"), "Rscript"), c("--vanilla", file.path(here, "run-job.R"), args, "--units", one, "--fresh", "false", "--child", "true"),
                echo = TRUE, error_on_status = FALSE)
            sf <- file.path(a$out, "units-status.tsv")   # a child that died (crash, OOM kill) leaves no status row: record it
            if (!file.exists(sf) || !units$unit[[i]] %in% k347_read_tsv(sf)$unit)
                append_tsv(data.frame(unit = units$unit[[i]], kind = units$kind[[i]], n = units$n[[i]], index = units$index[[i]], arm = units$arm[[i]], status = paste0("child_exit:", ch$status)), "units-status.tsv")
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
testthat::with_mocked_bindings(main(), integrationEnrichmentDownload = memo_download, integrationStoreServiceResponse = observe_store, .package = "MultiScholaR")
