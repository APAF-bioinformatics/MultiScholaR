# Throwaway comparison script (not for merge): one lipid and one metabolite journey with numeric IDs, internal
# standards kept and the number of RUV factors estimated, from a file through import, design and every step to DA.
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
dir.create("out-order", showWarnings = FALSE)
design <- metabDeclarationsDesign()
write_case <- function(omic, path, seed, duplicates) {
    table <- metabDeclarationsAssay(seed, "m", design)
    table <- table[seq_len(44L), ]                       # 40 features and 4 internal standards, no repeats
    set.seed(seed + 1L)
    numbers <- sample(c(1:9, 10:99, 100:999), 44L)       # text order differs from number order
    if (duplicates) table <- rbind(table, table[c(3L, 7L), ] )
    if (duplicates) table[45:46, design$Run] <- table[45:46, design$Run] * 0.6
    # an unwanted factor that is not the groups, so that the estimated number of RUV factors is above zero
    set.seed(seed + 2L)
    hidden <- outer(stats::rnorm(nrow(table), 0, 0.8), stats::rnorm(nrow(design)))
    table[design$Run] <- table[design$Run] * 2^hidden
    id <- c(numbers, if (duplicates) numbers[c(3L, 7L)])
    names <- paste0(ifelse(table$Ontology == "ISTD", "IS_", "Compound "), id)
    out <- cbind(data.frame(`Alignment ID` = id, `Metabolite name` = names, check.names = FALSE), table[design$Run])
    utils::write.table(out, path, sep = "\t", row.names = FALSE, quote = FALSE)
}
run_case <- function(omic, duplicates) {
    lipid <- omic == "lipidomics"
    config <- omicGuiConfig(omic)
    path <- tempfile(fileext = ".tsv")
    write_case(omic, path, 31L, duplicates)
    preview <- config$import$preview(path, import = config$import)
    source_dir <- tempfile("src"); dir.create(source_dir)
    imported <- importOmicsTables(list(assay1_name = "LCMS_Pos", assay1_data = preview$assay_data, assay1_file = path,
        assay2_file = NULL, assay2_name = "", vendor_format = "msdial", detected_format = preview$detected_format,
        id_col = "Alignment ID", annotation_col = "Metabolite name", sample_columns = preview$import_result$sample_columns,
        sanitize_names = FALSE, is_pattern = "^IS_", experiment_paths = list(source_dir = source_dir)), config)
    data_cln <- buildOmicsDesignSaveDataList(imported$assays, design$Run, imported$column_mapping,
        config$import$id_mapping_key)
    object <- config$design$build_object(list(data_cln = data_cln, design_matrix = design, config_list = list()),
        imported$column_mapping)
    object@internal_standard_regex <- "^IS_"
    object@args <- c(object@args, list(deAnalysisParameters = list(formula_string = "~ 0 + group",
        de_q_val_thresh = 0.05, treat_lfc_cutoff = 0)))
    owner_of <- if (lipid) lipidDeclarationsOwner else metabDeclarationsOwner
    fixture <- kit172Quiet(owner_of(tempfile("root"), object))
    owner <- fixture$owner; cfg <- fixture$workflow$config_list
    step <- function(name, ...) get(paste0("run", if (lipid) "Lipid" else "Metab", "Reference", name))(...)
    prefix <- if (lipid) "lipid" else "metab"
    out <- list()
    kit172Quiet({
        step("IntensityFilter", owner, 1, 0.5, cfg, hydrate = FALSE)
        step("DuplicateResolution", owner, cfg, hydrate = FALSE)
        commitWorkflowOmicsStoreStep(owner, paste0(prefix, "_qc_finalize"), paste0(prefix, "_qc_complete"), cfg, "QC")
        step("ItsdNormalisation", owner, "median", NULL, cfg, hydrate = FALSE)
        out$itsd <- owner$getState(paste0(prefix, "_itsd_norm"))
        step("Log2", owner, 1, cfg, hydrate = FALSE)
        step("BetweenSampleNormalisation", owner, "cyclicloess", cfg, hydrate = FALSE)
        out$normalised <- owner$getState(paste0(prefix, "_normalized"))
        step("Ruv", owner, list(ruv_design = "groups_all_features", ruv_grouping_variable = "group",
            ruv_k_rule = "num_sv_be", ruv_k_seed = 40L), cfg, hydrate = FALSE)
        out$ruv <- owner$getState(paste0(prefix, "_ruv_corrected"))
        step("Correlation", owner, "group", 0.5, cfg, hydrate = FALSE)
        da <- step("DaAnalysis", owner, getWorkflowStateReference(owner),
            list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), fixture$workflow$contrasts_tbl)
    })
    table_of <- function(object) as.data.frame(methods::slot(object, if (lipid) "lipid_data" else "metabolite_data")[[1L]])
    id_name <- methods::slot(object, if (lipid) "lipid_id_column" else "metabolite_id_column")
    result <- list(
        itsd_rows = as.character(table_of(out$itsd)[[id_name]]), normalised_rows = as.character(table_of(out$normalised)[[id_name]]),
        normalised = table_of(out$normalised), ruv = table_of(out$ruv),
        factors = out$ruv@args$ruvFactorsDeclaration[c("k", "ruv_k_rule", "ruv_k_seed")],
        design = out$ruv@design_matrix,
        args = out$ruv@args[grep("ruv", names(out$ruv@args), ignore.case = TRUE)],
        da = da$results[grep("^da_.*_long$", names(da$results))])
    result
}
cases <- list()
for (omic in c("lipidomics", "metabolomics")) for (duplicates in c(FALSE, TRUE)) {
    cases[[paste(omic, if (duplicates) "duplicates" else "plain")]] <- run_case(omic, duplicates)
}
# Internal standards KEPT: the application always removes them, so this is the direct method call of a script.
kept_case <- function(omic) {
    config <- omicGuiConfig(omic)
    path <- tempfile(fileext = ".tsv")
    write_case(omic, path, 31L, FALSE)
    preview <- config$import$preview(path, import = config$import)
    source_dir <- tempfile("src"); dir.create(source_dir)
    imported <- importOmicsTables(list(assay1_name = "LCMS_Pos", assay1_data = preview$assay_data, assay1_file = path,
        assay2_file = NULL, assay2_name = "", vendor_format = "msdial", detected_format = preview$detected_format,
        id_col = "Alignment ID", annotation_col = "Metabolite name", sample_columns = preview$import_result$sample_columns,
        sanitize_names = FALSE, is_pattern = "^IS_", experiment_paths = list(source_dir = source_dir)), config)
    data_cln <- buildOmicsDesignSaveDataList(imported$assays, design$Run, imported$column_mapping,
        config$import$id_mapping_key)
    object <- config$design$build_object(list(data_cln = data_cln, design_matrix = design, config_list = list()),
        imported$column_mapping)
    object@internal_standard_regex <- "^IS_"
    lipid <- omic == "lipidomics"
    out <- suppressWarnings(suppressMessages({
        itsd <- normaliseUntransformedData(object, method = "ITSD", remove_itsd_after_norm = FALSE)
        logged <- logTransformAssays(itsd, offset = 1)
        normaliseBetweenSamples(logged, normalisation_method = "cyclicloess")
    }))
    table <- as.data.frame(methods::slot(out, if (lipid) "lipid_data" else "metabolite_data")[[1L]])
    values <- as.matrix(table[, design$Run])
    rownames(values) <- as.character(table[["Alignment ID"]])
    k <- estimateRuvFactorCount(values, design$group)
    fit <- limma::eBayes(limma::lmFit(values, stats::model.matrix(~ group, design)))
    list(itsd_rows = rownames(values), normalised_rows = rownames(values), normalised = table, k = k$k,
        estimate = k, da = limma::topTable(fit, coef = 2L, number = Inf, sort.by = "none"))
}
for (omic in c("lipidomics", "metabolomics")) cases[[paste(omic, "standards kept")]] <- kept_case(omic)
saveRDS(cases, "out-order/cases.rds", version = 3)
for (omic in c("lipidomics", "metabolomics")) cat(omic, "standards kept | k", cases[[paste(omic, "standards kept")]]$k, "\n")
for (name in names(cases)[1:4]) cat(name, "| k", unlist(cases[[name]]$factors$k), "| first rows", head(cases[[name]]$normalised_rows, 8), "\n")
