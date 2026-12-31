# KIT-073: the shared declaration core of the lipidomics and metabolomics routes (KIT-031/032 wrote them as two
# near-identical files). One `newWorkflowOperation` per step, every one in process (`compute = "in_process"`, run
# through `runSavedOperation` on the `whole` variant), built from a per-omic binding: the class, the stored slots,
# the names and strings each omic records, and the small kernel adaptors where the two omics call their kernels
# differently (utils_workflow_lipid_declarations.R, utils_workflow_metab_declarations.R). The kernels are unchanged and
# called under the names the modules call them by, so the recorded `@args` keep their keys. The wrappers are what the
# modules and the record's replay call: the operation on the head (or a named source), its products on the checkpoint,
# the commit under the module's state name with the module's configuration and description. Nothing here reads GUI
# inputs, the global environment or a Shiny session.

#' One omics declaration: the binding's class in, both stored components hydrated, the merge rules of a partitioned
#' unit supplied.
#' @noRd
newOmicsOperation <- function(binding, name, unit, parameters, product_type, kernel, output_class = binding$class,
                              global_statistics = NULL, fixed = NULL) {
    partitioned <- unit %in% c("row", "complete_sample", "feature_group")
    newWorkflowOperation(name, binding$class, fields = binding$fields, unit = unit, kernel = kernel,
        output_class = output_class, parameters = parameters, product_type = product_type,
        global_statistics = global_statistics, merge = if (partitioned) binding$merge else NULL, fixed = fixed)
}

#' A declared numeric parameter as a kernel reads it: the text before any comment, as a number.
#' @noRd
omicsCleanNumericParameter <- function(value) as.numeric(trimws(sub("#.*$", "", value)))

#' Unique feature ids per assay from saved tables, as `omicsFeatureCounts` counts them, reading the id column alone (KIT-079).
#' @noRd
omicsPartitionedFeatureCounts <- function(binding, store, tables, id_column) {
    context <- store$manager$.context
    vapply(tables, function(table) {
        scope <- newWorkflowTableReadScope(context$store, table, metadata_only = TRUE)
        columns <- scope$metadata$columns
        releaseWorkflowTableReadScope(scope)
        if (id_column %in% columns) length(unique(materializeWorkflowTable(context, table, id_column)[[id_column]])) else as.double(table$metadata$shape[[1L]])
    }, numeric(1))
}

#' Declared row and feature-group working bytes per column of a partitioned omics step (the proteomics row filter's figure).
#' @noRd
omicsPartitionedWorkingBytesPerColumn <- 48

#' Run a partitioned variant (KIT-079): the kernel on the object with empty assays gives what the step records and the
#' design it carries; each assay's output table is written from its pages or groups by `write_assay`; the checkpoint is
#' the one the kernel would have produced, with those tables as its list slot's elements.
#' @param on_template `function(template)`: the unchanged kernel on the object with zero-row assays.
#' @param label The checkpoint's owned-value label.
#' @param write_assay `function(assay, component, prototype, template, partition)` returning the saved table's reference.
#'   `prototype` is the kernel's zero-row output for the assay; `partition` the assay's readers and writers.
#' @return `list(final, tables, source_tables, id_column)`.
#' @noRd
omicsRunPartitioned <- function(binding, store, on_template, label, write_assay, finish = NULL) {
    manager <- store$manager
    context <- manager$.context
    source <- store$source
    spec <- readWorkflowStateMetadata(manager, source)$data
    worker_cap <- store$worker_cap %||% (12 * 1024^3)
    source_tables <- spec$components[[binding$data_slot]]
    # KIT-095: a binding whose class refuses an object with empty assays reads its template its own way.
    template <- if (is.function(binding$read_template)) binding$read_template(manager, source) else
        readWorkflowExecutionComponents(manager, source, fields = binding$design_field)
    result <- suppressWarnings(suppressMessages(on_template(template)))
    tables <- source_tables
    for (assay in names(source_tables)) {
        component <- source_tables[[assay]]
        if (!isWorkflowTableReference(component)) next
        scope <- newWorkflowTableReadScope(context$store, component, reader = if (component$metadata$shape[[2L]] > 64L) "duckdb" else "arrow")
        partition <- omicsAssayPartition(scope, context, component, label, assay, worker_cap)
        tables[[assay]] <- tryCatch(suppressWarnings(suppressMessages(write_assay(assay, component,
            methods::slot(result, binding$data_slot)[[assay]], template, partition))), finally = releaseWorkflowTableReadScope(scope))
    }
    # KIT-312: what the pages found, written to the object before it is checkpointed.
    if (is.function(finish)) result <- finish(result)
    result <- inheritWorkflowExecutionSource(result, manager, source)
    # The assays are written above; only the design comes from this object.
    attr(result, "dia_execution_fields") <- binding$design_field
    checkpoint <- checkpointWorkflowExecutionResult(manager, result)
    checkpoint$components[[binding$data_slot]] <- tables
    checkpoint$dimensions$rows <- sum(vapply(tables, function(table) as.integer(table$metadata$shape[[1L]]), integer(1)))
    list(final = store$checkpoint_record(checkpoint, label), tables = tables, source_tables = source_tables,
        id_column = methods::slot(template, binding$id_slot))
}

#' One assay's readers and writers for a partitioned variant.
#' @noRd
omicsAssayPartition <- function(scope, context, component, label, assay, worker_cap) {
    columns <- scope$metadata$columns
    prototype <- readSavedWorkflowTablePrototype(scope)
    identity_of <- function(kind) newSavedWorkflowScientificIdentity(component$entity_id, label, digest::digest(list(assay, kind), algo = "sha256"),
        "omics-partitioned-table-v1", context$software)
    working <- omicsPartitionedWorkingBytesPerColumn * length(columns)
    overhead <- 2 * 67108864 + 2 * 8388608
    list(columns = columns, prototype = prototype,
        numeric_columns = function() names(prototype)[vapply(prototype, is.numeric, logical(1))],
        # Every value of the columns, for a pre-pass that needs them all.
        all_values = function(selected, convert = identity) {
            values <- list()
            streamWorkflowTableRows(scope, selected, function(page, offset, row_names) {
                values[[length(values) + 1L]] <<- unlist(convert(page), use.names = FALSE)
                invisible(NULL)
            })
            unlist(values, use.names = FALSE)
        },
        # Under the earlier rule of `rule`, the given columns that hold numbers as text, and what turns a page's back.
        numbers_again = function(candidates, rule) {
            marker <- workflowReplayRuleMarkers[[rule]]
            found <- character()
            types <- list()
            if (identical(getOption(marker$option), marker$earlier)) for (column in intersect(candidates, columns)) {
                values <- list()
                streamWorkflowTableRows(scope, column, function(page, offset, row_names) {
                    values[[length(values) + 1L]] <<- page[[1L]]
                    invisible(NULL)
                })
                values <- unlist(values, use.names = FALSE)
                if (!omicsHoldsNumbers(values)) next
                found <- c(found, column)
                types[[column]] <- storage.mode(omicsTextAsNumbers(values))
            }
            # one type for the whole column, so that no page's type differs from another's
            list(columns = found, convert = function(page) {
                for (column in intersect(found, names(page))) {
                    page[[column]] <- as.numeric(page[[column]])
                    storage.mode(page[[column]]) <- types[[column]]
                }
                page
            })
        },
        has_duplicates = function(id_column) {
            if (!scope$metadata$rows) return(FALSE)
            cursor <- openWorkflowTableGroups(scope, id_column, id_column)
            on.exit(cursor$close(), add = TRUE)
            any(cursor$group_sizes > 1L)
        },
        write_rows = function(output_prototype, page_kernel) saveWorkflowPartitionedTable(context, output_prototype, identity_of("rows"), function(append) {
            if (!scope$metadata$rows) return(invisible(NULL))
            partitionByRows(scope, columns, kernel = function(page, index, offset) page_kernel(page), consume = function(value, index) append(value),
                worker_cap = worker_cap, working_bytes_per_row = working, overhead_bytes = overhead, policy = "omics-row-pages-v1")
            invisible(NULL)
        }),
        write_groups = function(output_prototype, id_column, batch_kernel) saveWorkflowPartitionedTable(context, output_prototype, identity_of("groups"), function(append) {
            partitionByFeatureGroup(scope, columns, id_column, kernel = function(batch, index) batch_kernel(batch), consume = function(value, index) append(value),
                worker_cap = worker_cap, working_bytes_per_row = working, overhead_bytes = overhead, policy = "omics-feature-groups-v1", group_order = "id")
            invisible(NULL)
        }))
}

#' Unique feature ids per assay (the QC tabs' count), by the id column when the table has it.
#' @noRd
omicsFeatureCounts <- function(binding, object) {
    id_column <- methods::slot(object, binding$id_slot)
    vapply(methods::slot(object, binding$data_slot), function(assay) {
        if (id_column %in% names(assay)) length(unique(assay[[id_column]])) else nrow(assay)
    }, numeric(1))
}

#' Refuse sample columns the lipid and metabolite intensity filter cannot count (KIT-202, D3, VAL-130).
#' @param assay The assay's name, or NULL for a table given to an exported helper.
#' @param invalid The design samples (or given columns) that are absent from the table or not numeric.
#' @noRd
omicsIntensityFilterRefuse <- function(assay, invalid) {
    shown <- paste(utils::head(invalid, 3L), collapse = ", ")
    message <- if (!length(invalid)) {
        sprintf("Assay '%s': no sample of the design is left to count. The intensity filter counts only the design's samples.",
            assay %||% "assay table")
    } else if (is.null(assay)) {
        sprintf(paste("%d sample column(s) given are missing from the table or not numeric: %s. A run with no value at all",
            "is read as not numeric: remove it in the design."), length(invalid), shown)
    } else {
        sprintf(paste("Assay '%s': %d sample(s) of the design are missing from the table or not numeric: %s. The intensity",
            "filter counts only the design's samples. A run with no value at all is read as not numeric: remove it in the",
            "design."), assay, length(invalid), shown)
    }
    rlang::abort(message, class = "omics_intensity_filter_samples_invalid", assay = assay, columns = invalid)
}

#' Whether the text of a column is numbers written out, as `omicsIdsAsText` writes them: no leading zero ("007" was
#' read as text before as well).
#' @noRd
omicsHoldsNumbers <- function(values) {
    if (!is.character(values)) return(FALSE)
    present <- values[!is.na(values)]
    length(present) > 0L && all(grepl("^-?(0|[1-9][0-9]*)([.][0-9]+)?$", present))
}

#' Numbers written as text, as the numbers they were: integer where every one is, else double.
#' @noRd
omicsTextAsNumbers <- function(values) {
    numbers <- as.numeric(values)
    present <- numbers[!is.na(numbers)]
    if (all(present == trunc(present) & abs(present) <= .Machine$integer.max)) as.integer(numbers) else numbers
}

#' One table with the named identifier and annotation columns that hold numbers as numbers again. Identifiers are now
#' read as text; a record made before counted them under its earlier rule of "every numeric column".
#' @noRd
omicsNumbersAgain <- function(table, columns) {
    for (column in intersect(columns, names(table))) {
        if (omicsHoldsNumbers(table[[column]])) table[[column]] <- omicsTextAsNumbers(table[[column]])
    }
    table
}

#' `omicsNumbersAgain` while a record is replayed under the earlier rule of `rule`; otherwise the table as it is.
#' @noRd
omicsEarlierRuleTable <- function(table, columns, rule) {
    marker <- workflowReplayRuleMarkers[[rule]]
    if (identical(getOption(marker$option), marker$earlier)) omicsNumbersAgain(table, columns) else table
}

#' The columns the lipid and metabolite intensity filter counts as samples in one assay (KIT-202, VAL-118 (1)): the
#' design's samples less the id column, in the table's order; under the earlier rule of a record made before
#' (`workflowReplayRuleMarkers$intensity_filter_samples`), every numeric column, as then. A design sample absent from
#' the table or not numeric, or no sample left, is refused (D3).
#' @param table_columns The assay table's column names, in order.
#' @param numeric_columns The names of its numeric columns.
#' @param design_samples The design's sample ids.
#' @param id_column The assay's identifier column.
#' @param assay The assay's name (for the refusal).
#' @return The columns to count.
#' @noRd
omicsIntensityFilterSampleColumns <- function(table_columns, numeric_columns, design_samples, id_column, assay) {
    marker <- workflowReplayRuleMarkers$intensity_filter_samples
    if (identical(getOption(marker$option), marker$earlier)) return(numeric_columns)
    design_samples <- setdiff(unique(as.character(design_samples)), id_column)
    present <- intersect(design_samples, table_columns)
    invalid <- c(setdiff(design_samples, table_columns), setdiff(present, numeric_columns))
    samples <- intersect(table_columns, design_samples)
    if (length(invalid) || !length(samples)) omicsIntensityFilterRefuse(assay, invalid)
    samples
}

#' The columns an exported intensity filter helper counts (KIT-202, D1 (d), VAL-130): `sample_columns` as given, refused
#' when one is absent or not numeric; without it, every numeric column except the identifier, with a classed warning
#' naming them (none when no column is counted, where the helper keeps its earlier warning and return).
#' @noRd
omicsIntensityFilterHelperColumns <- function(assay_table, id_column, sample_columns = NULL) {
    numeric_columns <- names(assay_table)[vapply(assay_table, is.numeric, logical(1))]
    if (!is.null(sample_columns)) {
        sample_columns <- as.character(sample_columns)
        invalid <- c(setdiff(sample_columns, names(assay_table)),
            setdiff(intersect(sample_columns, names(assay_table)), numeric_columns))
        if (length(invalid)) omicsIntensityFilterRefuse(NULL, invalid)
        return(sample_columns)
    }
    counted <- setdiff(numeric_columns, id_column)
    if (length(counted)) {
        shown <- paste(utils::head(counted, 5L), collapse = ", ")
        if (length(counted) > 5L) shown <- paste0(shown, ", ...")
        rlang::warn(sprintf(paste("sample_columns not given: every numeric column except '%s' is counted as a sample: %s.",
            "Pass the design's samples when the table holds other numeric columns."), id_column, shown),
            class = "omics_intensity_filter_samples_guessed")
    }
    counted
}

#' The design's sample columns of one table (KIT-214, E-1; KIT-202's definition, 7.1): the design's samples less the id
#' column, in the table's order. Rule-free: the duplicate step and the QC displays call it.
#' @param table_columns The table's column names, in order.
#' @param design_samples The design's sample ids.
#' @param id_column The table's identifier column.
#' @return The column names.
#' @noRd
omicsDesignSampleColumnsOf <- function(table_columns, design_samples, id_column) {
    setdiff(intersect(table_columns, as.character(design_samples)), id_column)
}

#' The design's sample columns of one table that hold numbers (KIT-214, E-8): what the QC missingness and the
#' internal-standard statistics count.
#' @param table An assay table (or its zero-row prototype).
#' @param design_samples The design's sample ids.
#' @param id_column The table's identifier column.
#' @return The column names.
#' @noRd
omicsDesignNumericColumnsOf <- function(table, design_samples, id_column) {
    columns <- omicsDesignSampleColumnsOf(names(table), design_samples, id_column)
    columns[vapply(columns, function(column) is.numeric(table[[column]]), logical(1))]
}

#' The columns duplicate resolution averages in one assay with a duplicated id (KIT-214, VAL-173 (1)): the design's
#' samples less the id column, in the table's order; under the earlier rule of a record made before
#' (`workflowReplayRuleMarkers$duplicate_resolution_samples`), every numeric column, as then. Under the current rule a
#' design sample absent from the table or not numeric, or no sample left, is refused before any row is chosen. Its own
#' marker and refusal, not the intensity filter's (KIT-202 implementation audit, K202-I07).
#' @param table_columns The assay table's column names, in order.
#' @param numeric_columns The names of its numeric columns.
#' @param design_samples The design's sample ids.
#' @param id_column The assay's identifier column.
#' @param assay The assay's name (for the refusal).
#' @return The columns to average.
#' @noRd
omicsDuplicateResolutionSampleColumns <- function(table_columns, numeric_columns, design_samples, id_column, assay) {
    marker <- workflowReplayRuleMarkers$duplicate_resolution_samples
    if (identical(getOption(marker$option), marker$earlier)) return(numeric_columns)
    design_samples <- setdiff(unique(as.character(design_samples)), id_column)
    invalid <- c(setdiff(design_samples, table_columns), setdiff(intersect(design_samples, table_columns), numeric_columns))
    samples <- omicsDesignSampleColumnsOf(table_columns, design_samples, id_column)
    if (length(invalid) || !length(samples)) {
        shown <- if (length(invalid)) paste(utils::head(invalid, 3L), collapse = ", ") else "(none left)"
        rlang::abort(sprintf(paste("Duplicate features cannot be resolved in assay '%s': the design's sample column(s) %s",
            "are missing from it or do not hold numbers. Check the design matrix and the imported table."), assay, shown),
            class = "omics_duplicate_resolution_samples_invalid", assay = assay, columns = invalid)
    }
    samples
}

#' What a whole-matrix duplicate step hands its unchanged kernel for one assay (KIT-214, E-7 (B)). With a duplicated id
#' (the kernel's own test), every numeric column is converted to double as the kernel converted it before, and the
#' design's samples are averaged (`omicsDuplicateResolutionSampleColumns`). Without one the kernel returns the table
#' unchanged; it is handed the design's samples (every numeric column when there are none, so that no new warning is
#' raised). Under the earlier rule every numeric column, unconverted, as before.
#' @param assay The assay table.
#' @param numeric_columns Its numeric columns (at least one).
#' @param design_samples The design's sample ids.
#' @param id_column The assay's identifier column.
#' @param assay_name The assay's name (for the refusal).
#' @return `list(table, columns)`.
#' @noRd
omicsDuplicateResolutionInput <- function(assay, numeric_columns, design_samples, id_column, assay_name,
                                          annotation_column = NULL) {
    marker <- workflowReplayRuleMarkers$duplicate_resolution_samples
    if (identical(getOption(marker$option), marker$earlier)) {
        assay <- omicsNumbersAgain(assay, c(id_column, annotation_column))
        return(list(table = assay, columns = names(assay)[vapply(assay, is.numeric, logical(1))]))
    }
    duplicated_id <- id_column %in% names(assay) && any(dplyr::count(assay, .data[[id_column]])$n > 1)
    if (!duplicated_id) {
        samples <- omicsDesignSampleColumnsOf(names(assay), design_samples, id_column)
        return(list(table = assay, columns = if (length(samples)) samples else numeric_columns))
    }
    list(table = dplyr::mutate(assay, dplyr::across(dplyr::all_of(numeric_columns), as.numeric)),
        columns = omicsDuplicateResolutionSampleColumns(names(assay), numeric_columns, design_samples, id_column,
            assay_name))
}

#' Whether the lipid and metabolite intensity filter counts present values per group (KIT-217, VAL-173 (2)): FALSE
#' only while a record made before is replayed under its earlier rule (`workflowReplayRuleMarkers$intensity_filter_missing`).
#' @noRd
omicsIntensityFilterCountsInForce <- function() {
    marker <- workflowReplayRuleMarkers$intensity_filter_missing
    !identical(getOption(marker$option), marker$earlier)
}

#' Whether the lipid and metabolite intensity filter judges the share of low values within each group (KIT-335, VAL-822):
#' FALSE only while a record made before is replayed under its earlier rule (`workflowReplayRuleMarkers$intensity_filter_share`).
#' @noRd
omicsIntensityFilterShareGroupAware <- function() {
    marker <- workflowReplayRuleMarkers$intensity_filter_share
    !identical(getOption(marker$option), marker$earlier)
}

#' Refuse a setting or a design the per-group count cannot use (KIT-217, 5.1; texts W-12 to W-15 of the ticket's 5.4).
#' @noRd
omicsIntensityFilterCountsRefuse <- function(message, setting = NULL, value = NULL) {
    rlang::abort(message, class = "omics_intensity_filter_counts_invalid", setting = setting, value = value)
}

#' A setting as a whole number, or NA: a config string has its comment and spaces removed first, as today's two.
#' @noRd
omicsIntensityFilterWholeNumber <- function(value) {
    if (is.character(value)) value <- trimws(sub("#.*$", "", value))
    number <- if (length(value) == 1L) suppressWarnings(as.numeric(value)) else NA_real_
    if (is.na(number) || !is.finite(number) || number != round(number)) NA_integer_ else as.integer(number)
}

#' What a value was entered as, for a refusal.
#' @noRd
omicsIntensityFilterShown <- function(value) {
    if (is.null(value) || !length(value)) return("nothing")
    paste(format(value), collapse = ", ")
}

#' The counted group of each sample (KIT-217, SD-11): its label, or NA for a missing or blank label (in no group, as
#' the QC finalise step reads blanks) and for a group named like "pool" (case-insensitive, the RUV ANOVA's rule).
#' @param labels Group labels, one per sample.
#' @noRd
omicsIntensityFilterCountedGroups <- function(labels) {
    # VAL-1253: a design that says its sample types has already left the pooled and QC samples unlabelled
    # (`omicsFilterGroupLabels`); group names are read only for a design that says nothing.
    declared <- isTRUE(attr(labels, "roles_declared"))
    labels <- as.character(labels)
    labels[is.na(labels) | !nzchar(trimws(labels)) | (!declared & grepl("pool", labels, ignore.case = TRUE))] <- NA_character_
    if (declared) structure(labels, roles_declared = TRUE) else labels
}

#' The per-group count's settings checked against the groups (KIT-217, 5.1, in the order the S4 methods check them):
#' values per group a whole number of at least 1; the design has the group column; at least one group is not a pool
#' group; groups required a whole number from 1 to the number of counted groups.
#' @param labels Group labels of the samples counted (the design's, or `group_labels`).
#' @param min_values_per_group,min_groups The settings as given.
#' @param group_id The design's group column, named in the refusal of a design without it.
#' @param has_column FALSE for a design without the group column.
#' @return `list(groups, min_values_per_group, min_groups)`, groups as `omicsIntensityFilterCountedGroups` gives them.
#' @noRd
omicsIntensityFilterCountSettings <- function(labels, min_values_per_group, min_groups, group_id = "group", has_column = TRUE) {
    m <- omicsIntensityFilterWholeNumber(min_values_per_group)
    if (is.na(m) || m < 1L) omicsIntensityFilterCountsRefuse(sprintf(
        "Values required per group must be a whole number of at least 1. You entered: %s.",
        omicsIntensityFilterShown(min_values_per_group)), "min_values_per_group", min_values_per_group)
    if (!isTRUE(has_column)) omicsIntensityFilterCountsRefuse(sprintf(paste("The design has no \"%s\" column, so missing",
        "values cannot be counted per group. Assign each sample to a group in the design and run the filter again."), group_id),
        "group_id", group_id)
    groups <- omicsIntensityFilterCountedGroups(labels)
    declared <- isTRUE(attr(labels, "roles_declared"))
    pools <- if (!declared) unique(as.character(labels)[!is.na(labels) & grepl("pool", as.character(labels), ignore.case = TRUE)])
    if (declared && all(is.na(groups))) omicsIntensityFilterCountsRefuse(paste("No group is left to count missing values",
        "in: every sample with a group is marked as pooled, QC, blank or empty. Set the sample type of at least one group",
        "to Ordinary sample on the Design page, save the design, then run the filter again."), "groups", "all marked")
    if (all(is.na(groups)) && length(pools)) omicsIntensityFilterCountsRefuse(sprintf(paste("No group is left to count",
        "missing values in: every group in the design is named like \"pool\" (%s), and those are not counted. Give at least",
        "one group of samples a name without \"pool\" in the design, then run the filter again."),
        paste(pools, collapse = ", ")), "groups", pools)
    counted <- length(unique(groups[!is.na(groups)]))
    g <- omicsIntensityFilterWholeNumber(min_groups)
    if (is.na(g) || g < 1L || g > counted) omicsIntensityFilterCountsRefuse(sprintf(paste("Groups required must be a whole",
        "number from 1 to %d, the number of groups in the design (groups named like \"pool\" are not counted). You entered: %s."),
        counted, omicsIntensityFilterShown(min_groups)), "min_groups", min_groups)
    list(groups = groups, min_values_per_group = m, min_groups = g)
}

#' The features that pass the per-group count (KIT-217, 5.1): at least `min_groups` counted groups each hold at least
#' min(n_i, `min_values_per_group`) present (finite) values; with `groups` NULL (an exported helper called without
#' group labels, SD-14), at least one present value in any sample.
#' @param values A matrix (or table) of the samples' values, one column per sample.
#' @param groups The counted group of each column (NA: in no counted group), or NULL.
#' @return Logical, one per row.
#' @noRd
omicsIntensityFilterGroupsPass <- function(values, groups, min_values_per_group, min_groups) {
    present <- is.finite(as.matrix(values))
    if (is.null(groups)) return(rowSums(present) >= 1L)
    met <- integer(nrow(present))
    for (group in unique(groups[!is.na(groups)])) {
        columns <- which(!is.na(groups) & groups == group)
        met <- met + (rowSums(present[, columns, drop = FALSE]) >= min(length(columns), min_values_per_group))
    }
    met >= min_groups
}

#' The lipid and metabolite intensity filter's decision per feature (KIT-217, 5.1), shared by the two exported helpers,
#' so the whole and partitioned variants decide alike: the share of values strictly below the threshold (a missing value is
#' not below, `<` unchanged, VAL-112) is under the proportion in at least one experimental group (KIT-335, VAL-822; pool,
#' QC and blank groups and samples without a group are left out; a group with no value for the feature cannot qualify it;
#' a record made before replays with the share over all samples counted), and, unless a record made before is replayed
#' under its earlier rule, the per-group count of present values.
#' @param values The samples' values of one table or page, one column per sample.
#' @param groups The counted group of each column (NA for pool and unassigned samples), or NULL (no groups given).
#' @param threshold The assay's percentile threshold.
#' @param proportion The maximum share of samples below the threshold.
#' @param min_values_per_group,min_groups The checked settings (ignored with `groups` NULL).
#' @param protected KIT-312: logical per row, TRUE for a supplied control (kept unless it has no value in any sample);
#'   NULL: no exemption.
#' @return Logical, one per row.
#' @noRd
omicsIntensityFilterKeep <- function(values, groups, threshold, proportion, min_values_per_group, min_groups,
                                     protected = NULL) {
    values <- as.matrix(values)
    # KIT-335 (VAL-822): only experimental groups can qualify a feature: a group named like "pool", "QC" or "blank"
    # (case-insensitive, as the correlation filter detects pool/QC groups) and a sample without a group are left out.
    # VAL-1253: with sample types in the design, the pooled and QC samples are already unlabelled and no name is read.
    experimental <- if (!is.null(groups)) unique(groups[!is.na(groups) &
        (isTRUE(attr(groups, "roles_declared")) | !grepl("pool|qc|blank", groups, ignore.case = TRUE))])
    keep <- if (!length(experimental) || !omicsIntensityFilterShareGroupAware()) {
        rowSums(values < threshold, na.rm = TRUE) / ncol(values) < proportion
    } else {
        # Kept when, in at least one experimental group, the share of its samples below the cutoff is under the
        # proportion (a missing value is not below, its sample still counts in the group's total). A group where the
        # feature has no value at all cannot qualify it.
        below <- values < threshold
        below[is.na(below)] <- FALSE
        present <- is.finite(values)
        qualifies <- logical(nrow(values))
        for (group in experimental) {
            columns <- which(!is.na(groups) & groups == group)
            qualifies <- qualifies | (rowSums(present[, columns, drop = FALSE]) > 0L &
                rowSums(below[, columns, drop = FALSE]) / length(columns) < proportion)
        }
        qualifies
    }
    if (omicsIntensityFilterCountsInForce()) keep <- keep & omicsIntensityFilterGroupsPass(values, groups, min_values_per_group, min_groups)
    # KIT-312: a supplied control is exempt from both rules; a feature with no value in any sample is not.
    if (length(protected)) {
        rescued <- protected & !keep & rowSums(is.finite(values)) > 0L
        keep <- keep | rescued
        attr(keep, "rescued") <- rescued
    }
    keep
}

#' A filtered table with the supplied controls its decision kept although they failed it (KIT-312), as the attribute
#' `kept_by_exemption` (`qcKeptByExemption`); the table as it is when no control was exempt.
#' @param table The filtered table. @param ids The identifiers of the rows decided, in order.
#' @param keep The decision of `omicsIntensityFilterKeep`. @param values The samples' values of the rows decided.
#' @noRd
omicsAttachKeptByExemption <- function(table, ids, keep, values) {
    rescued <- attr(keep, "rescued")
    if (is.null(rescued)) return(table)
    complete <- rowSums(is.finite(as.matrix(values))) == ncol(as.matrix(values))
    attr(table, "kept_by_exemption") <- qcKeptByExemption(ids[rescued], ids[rescued & complete])
    table
}

#' An exported helper's groups and settings (KIT-217, 5.1, SD-14): `group_labels` aligned with the counted columns and
#' checked as the S4 methods check the design; without them, a classed warning and the no-value rule (settings ignored).
#' Under a record's earlier rule nothing is read or checked.
#' @param noun The feature noun's plural, for the warning ("lipids", "metabolites").
#' @return `list(groups, min_values_per_group, min_groups)`; `groups` NULL for the no-value rule.
#' @noRd
omicsIntensityFilterHelperSettings <- function(sample_columns, group_labels, min_values_per_group, min_groups, noun) {
    if (!omicsIntensityFilterCountsInForce()) return(list(groups = NULL, min_values_per_group = NULL, min_groups = NULL))
    if (is.null(group_labels)) {
        rlang::warn(sprintf(paste("No groups were given (group_labels), so missing values are not counted per group: only",
            "%s with no value in any sample are removed, and then the low-intensity rule is applied as before. Give the",
            "design's groups to apply the per-group rule."), noun), class = "omics_intensity_filter_groups_guessed")
        return(list(groups = NULL, min_values_per_group = NULL, min_groups = NULL))
    }
    if (length(group_labels) != length(sample_columns)) omicsIntensityFilterCountsRefuse(sprintf(paste("group_labels gives",
        "%d group(s) for %d sample column(s): give one group label per sample column, in the same order."),
        length(group_labels), length(sample_columns)), "group_labels", length(group_labels))
    omicsIntensityFilterCountSettings(group_labels, min_values_per_group %||% 2L, min_groups %||% 1L)
}

#' Features of one table that fail the per-group count (KIT-217: the step's `removed_missing`, counted first), or 0
#' under a record's earlier rule.
#' @noRd
omicsIntensityFilterRemovedMissing <- function(values, labels, min_values_per_group, min_groups, protected = NULL) {
    if (!omicsIntensityFilterCountsInForce() || !nrow(values)) return(0L)
    settings <- omicsIntensityFilterCountSettings(labels, min_values_per_group, min_groups)
    failed <- !omicsIntensityFilterGroupsPass(values, settings$groups, settings$min_values_per_group, settings$min_groups)
    # KIT-312: a supplied control with a value is kept whatever the count says.
    if (length(protected)) failed <- failed & !(protected & rowSums(is.finite(as.matrix(values))) > 0L)
    as.integer(sum(failed))
}

#' The intensity filter (row, after the per-assay quantile pre-pass; the user's 2026-10-28 decision removed the
#' `ceiling()` from that quantile in both kernels before any oracle was recorded). KIT-202: the threshold and the share
#' count the design's samples only (`omicsIntensityFilterSampleColumns`); the step records the rule marker. KIT-217:
#' the per-group count of present values (`omicsIntensityFilterKeep`); the step records its marker and, per assay, the
#' rows removed for missing values (`removed_missing`, counted first) and for low intensity (`removed_low`).
#' @noRd
omicsIntensityFilterOperation <- function(binding, protected = FALSE) {
    # KIT-312: the protected variant hands the supplied controls to the method through the object's arguments.
    filter <- function(object, parameters) {
        listed <- qcProtectedFeatures(parameters)
        if (length(listed)) object@args[[QC_PROTECTED_ARGS_KEY]] <- listed
        binding$filter_intensity(object, parameters)
    }
    # KIT-217: the two settings as the step received them (the declared step always passes both; NULL only in the
    # replay of a record made before, where the earlier rule reads neither).
    count_setting <- function(parameters, i, default) parameters[[binding$intensity_parameters[[i]]]] %||% default
    declaration <- newOmicsOperation(binding, paste0(binding$prefix, "_intensity_filter"), "row",
        parameters = c(binding$intensity_parameters, if (protected) QC_PROTECTED_IDENTITY_PARAMETERS),
        product_type = paste0(binding$prefix, ".intensity_filter_result"),
        fixed = list(intensity_filter_samples = "design", intensity_filter_missing = "group_counts",
            intensity_filter_share = "group_aware"),
        global_statistics = stats::setNames(
            "the percentile of the design's sample intensities of one assay table, computed once per assay before any row",
            binding$intensity_threshold),
        kernel = function(object, parameters, store) {
            before <- omicsFeatureCounts(binding, object)
            filtered <- filter(object, parameters)
            removed <- if (omicsIntensityFilterCountsInForce()) omicsIntensityFilterRemovedCounts(binding, object, filtered,
                count_setting(parameters, 3L, 2L), count_setting(parameters, 4L, 1L), qcProtectedFeatures(parameters))
            object <- NULL
            value <- list(final = store$checkpoint(filtered, paste0(binding$prefix, "-intensity-filtered")),
                counts = list(before = before, after = omicsFeatureCounts(binding, filtered)))
            # KIT-217: the reasons, under the current rule only (a record made before replays to the value it saved).
            if (!is.null(removed)) value[c("removed_missing", "removed_low")] <- list(removed$missing, removed$low)
            value
        })
    # KIT-079: the percentile once per assay over its every intensity, then the kernel's own filter per page.
    declaration$partitioned <- function(parameters, store) {
        percentile <- omicsCleanNumericParameter(parameters[[binding$intensity_parameters[[1L]]]])
        proportion <- omicsCleanNumericParameter(parameters[[binding$intensity_parameters[[2L]]]])
        min_values_per_group <- count_setting(parameters, 3L, 2L)
        min_groups <- count_setting(parameters, 4L, 1L)
        listed <- qcProtectedFeatures(parameters)
        removed <- new.env(parent = emptyenv())
        exempt <- list()
        run <- omicsRunPartitioned(binding, store, function(template) filter(template, parameters), paste0(binding$prefix, "-intensity-filtered"),
            write_assay = function(assay, component, prototype, template, partition) {
                removed[[assay]] <- c(missing = 0L, low = 0L)
                id_column <- methods::slot(template, binding$id_slot)
                design <- methods::slot(template, "design_matrix")
                design_samples <- as.character(design[[methods::slot(template, "sample_id")]])
                # KIT-202: the design's samples of this assay (every numeric column under a record's earlier rule, the
                # identifier and annotation columns of numbers among them).
                numbers <- partition$numbers_again(c(id_column, methods::slot(template, "annotation_id_column")),
                    "intensity_filter_samples")
                sample_columns <- if (id_column %in% partition$columns) omicsIntensityFilterSampleColumns(
                    names(partition$prototype), union(partition$numeric_columns(), numbers$columns), design_samples,
                    id_column, assay)
                threshold_columns <- omicsOrdinarySamples(sample_columns, design, methods::slot(template, "sample_id"))
                intensities <- if (length(threshold_columns)) partition$all_values(threshold_columns, numbers$convert)
                if (!length(intensities) || all(is.na(intensities))) {
                    return(partition$write_rows(numbers$convert(partition$prototype), numbers$convert))
                }
                threshold <- stats::quantile(intensities, na.rm = TRUE, probs = c(percentile / 100))[1]
                intensities <- NULL
                # KIT-217: the design's group of each sample column (the S4 method on the template checked the design).
                group_id <- methods::slot(template, "group_id")
                group_labels <- if (group_id %in% names(design))
                    omicsFilterGroupLabels(design, group_id, sample_columns, methods::slot(template, "sample_id"))
                page_filter <- function(page) {
                    page <- numbers$convert(page)
                    kept <- binding$filter_intensity_page(page, threshold, proportion, id_column, sample_columns, group_labels,
                        min_values_per_group, min_groups, protected_ids = listed)
                    missing <- omicsIntensityFilterRemovedMissing(as.data.frame(page)[, sample_columns, drop = FALSE],
                        group_labels, min_values_per_group, min_groups,
                        if (length(listed)) as.character(page[[id_column]]) %in% listed)
                    removed[[assay]] <- removed[[assay]] + c(missing, nrow(page) - nrow(kept) - missing)
                    exempt[[length(exempt) + 1L]] <<- attr(kept, "kept_by_exemption")
                    kept
                }
                partition$write_rows(suppressWarnings(page_filter(partition$prototype)), page_filter)
            },
            finish = function(result) qcSetKeptByExemption(result, paste0(binding$prefix, "_intensity_filter"),
                qcCombineKeptByExemption(exempt)))
        per_assay <- function(kind) stats::setNames(vapply(names(run$source_tables), function(assay)
            if (is.null(removed[[assay]])) 0L else as.integer(removed[[assay]][[kind]]), integer(1)), names(run$source_tables))
        value <- list(final = run$final, counts = list(before = omicsPartitionedFeatureCounts(binding, store, run$source_tables, run$id_column),
            after = omicsPartitionedFeatureCounts(binding, store, run$tables, run$id_column)))
        # KIT-217: the reasons, under the current rule only (a record made before replays to the value it saved).
        if (omicsIntensityFilterCountsInForce()) value[c("removed_missing", "removed_low")] <- list(per_assay("missing"),
            per_assay("low"))
        value
    }
    declaration
}

#' The whole variant's rows removed per assay (KIT-217): for missing values, the rows failing the per-group count (as
#' the filter counts them: an assay the filter returns whole removes none); for low intensity, the other rows removed.
#' @return `list(missing, low)`, named integer vectors by assay.
#' @noRd
omicsIntensityFilterRemovedCounts <- function(binding, object, filtered, min_values_per_group, min_groups, listed = character()) {
    id_column <- methods::slot(object, binding$id_slot)
    design <- methods::slot(object, "design_matrix")
    design_samples <- as.character(design[[methods::slot(object, "sample_id")]])
    group_id <- methods::slot(object, "group_id")
    before <- methods::slot(object, binding$data_slot)
    after <- methods::slot(filtered, binding$data_slot)
    assays <- names(before) %||% as.character(seq_along(before))
    missing <- vapply(seq_along(before), function(i) {
        table <- before[[i]]
        if (!id_column %in% names(table)) return(0L)
        # The filter has checked these columns already (`omicsIntensityFilterSampleColumns`); the count reads the
        # design's samples of the table, the only columns it counts under the current rule.
        sample_columns <- intersect(names(table), setdiff(design_samples, id_column))
        if (!length(sample_columns)) return(0L)
        values <- as.data.frame(table)[, sample_columns, drop = FALSE]
        if (all(is.na(unlist(values, use.names = FALSE)))) return(0L)
        labels <- if (group_id %in% names(design))
            omicsFilterGroupLabels(design, group_id, sample_columns, methods::slot(object, "sample_id"))
        omicsIntensityFilterRemovedMissing(values, labels, min_values_per_group, min_groups,
            if (length(listed)) as.character(table[[id_column]]) %in% listed)
    }, integer(1))
    removed <- vapply(seq_along(before), function(i) as.integer(nrow(before[[i]]) - nrow(after[[i]])), integer(1))
    list(missing = stats::setNames(missing, assays), low = stats::setNames(removed - missing, assays))
}

#' Duplicate resolution (feature group by the id column), through the omic's adaptor (`resolve_duplicates` returns
#' the resolved object and the step's statistics under the name the module reads).
#' @noRd
omicsDuplicateResolutionOperation <- function(binding) {
    declaration <- newOmicsOperation(binding, paste0(binding$prefix, "_duplicate_resolution"), "feature_group", parameters = character(),
        product_type = paste0(binding$prefix, ".duplicate_resolution_result"),
        fixed = list(duplicate_resolution_samples = "design", duplicate_resolution_rank = "measured_then_mean"),
        kernel = function(object, parameters, store) {
            resolved <- binding$resolve_duplicates(object)
            c(list(final = store$checkpoint(resolved$object, paste0(binding$prefix, "-duplicates-resolved"))), resolved$value)
        })
    # KIT-079: an assay with no duplicate comes back as it is, in source order. One with any is resolved group by group in
    # the kernel's output order, its id's key order (`group_by`, C locale, missing last: the cursor's `key` order), with every
    # numeric column double. KIT-214: the rows' means are over the design's samples (every numeric column under a
    # record's earlier rule).
    declaration$partitioned <- function(parameters, store) {
        without_samples <- list()
        run <- omicsRunPartitioned(binding, store, function(template) binding$resolve_duplicates(template)$object,
            paste0(binding$prefix, "-duplicates-resolved"),
            write_assay = function(assay, component, prototype, template, partition) {
                id_column <- methods::slot(template, binding$id_slot)
                numbers <- partition$numbers_again(c(id_column, methods::slot(template, "annotation_id_column")),
                    "duplicate_resolution_samples")
                numeric_columns <- union(partition$numeric_columns(), numbers$columns)
                without_samples[[assay]] <<- !length(numeric_columns)
                if (!id_column %in% partition$columns || !length(numeric_columns) || !partition$has_duplicates(id_column)) {
                    return(partition$write_rows(partition$prototype, identity))
                }
                sample_columns <- omicsDuplicateResolutionSampleColumns(names(partition$prototype), numeric_columns,
                    methods::slot(template, "design_matrix")[[methods::slot(template, "sample_id")]], id_column, assay)
                as_double <- function(table) dplyr::mutate(table, dplyr::across(dplyr::any_of(numeric_columns), as.numeric))
                partition$write_groups(tibble::as_tibble(as_double(partition$prototype)), id_column, function(batch) {
                    kept <- binding$resolve_duplicates_batch(as_double(batch), id_column, sample_columns)
                    # in the order the groups arrived in, which is the whole assay's identifier order
                    kept[order(match(kept[[id_column]], unique(as_double(batch)[[id_column]]))), , drop = FALSE]
                })
            })
        rows <- function(tables) vapply(tables, function(table) as.integer(table$metadata$shape[[1L]]), integer(1))
        c(list(final = run$final), binding$duplicate_value(rows(run$source_tables), rows(run$tables), without_samples))
    }
    declaration
}

#' A store step: the current object under a new name (the QC finalise, the correlation skip, the reset). No kernel,
#' no product; the declaration names the step for the record and the replay.
#' @noRd
omicsStoreOperation <- function(binding, name) {
    newOmicsOperation(binding, name, "store", parameters = character(), product_type = paste0(binding$prefix, ".store_step"),
        kernel = function(object, parameters, store) list())
}

#' Refuse a manual internal-standard selection that names features the state no longer holds (P-19): the selection is
#' the ids of the rows ticked in the table the tab showed, and the state may have moved since (a second Run without
#' Reset removes the standards; a QC refilter removes features). The kernel would normalise by the standards that are
#' left, or skip the assay with a warning. An assay the state does not hold is left to the kernel, as before.
#' @param binding The omic's binding.
#' @param object The state the step runs on.
#' @param feature_ids The selection: feature ids per assay, or NULL for the pattern.
#' @return TRUE, invisibly; else an error of class `omics_itsd_selection_stale` naming the assay and up to three ids.
#' @noRd
omicsAssertManualItsdPresent <- function(binding, object, feature_ids) {
    if (!is.list(feature_ids) || !length(feature_ids)) return(invisible(TRUE))
    assays <- methods::slot(object, binding$data_slot)
    id_column <- methods::slot(object, binding$id_slot)
    for (assay in intersect(names(feature_ids), names(assays))) {
        absent <- setdiff(as.character(feature_ids[[assay]]), as.character(assays[[assay]][[id_column]]))
        if (!length(absent)) next
        rlang::abort(sprintf(paste("%d selected internal standard(s) are no longer in assay '%s': %s%s.",
            "Reset the normalisation, or untick them in the ITSD selection table, then run again."),
            length(absent), assay, paste(utils::head(absent, 3L), collapse = ", "), if (length(absent) > 3L) ", ..." else ""),
            class = "omics_itsd_selection_stale", call = NULL)
    }
    invisible(TRUE)
}

#' Which internal-standard names a stored pattern matched through the alternatives the 0.9.0 MS-DIAL default carried
#' and its correction removed (KIT-260, VAL-241, OD-3 (a)): a name containing `w/o MS2:` (MS-DIAL 4 and 5.0 to 5.1 mark
#' so a feature annotated without an accepted MS/MS match), or a name matched only through an unanchored `IS-`
#' alternative (a name holding "IS-" after its start, which no other alternative of the pattern matches).
#' @param names The annotation values of the rows the pattern matched.
#' @param regex The pattern; its top-level alternatives are split at `|`.
#' @return Logical, one per name; FALSE for a missing name.
#' @noRd
omicsItsdLegacyPatternMatches <- function(names, regex) {
    names <- as.character(names)
    flagged <- grepl("w/o MS2:", names, fixed = TRUE)
    alternatives <- if (is.character(regex) && length(regex) == 1L && !is.na(regex)) strsplit(regex, "|", fixed = TRUE)[[1L]]
    if ("IS-" %in% alternatives) {
        rest <- paste(alternatives[alternatives != "IS-"], collapse = "|")
        other <- if (nzchar(rest)) stringr::str_detect(names, rest) %in% TRUE else rep(FALSE, length(names))
        flagged <- flagged | (grepl("IS-", names, fixed = TRUE) & !startsWith(names, "IS-") & !other)
    }
    flagged & !is.na(names)
}

#' The rows an internal-standard run used, per assay (KIT-260, VAL-241, OD-2 (b); engineering E-1: carried in the
#' step's result value): each row's identifier and annotation, read from the object before the step by the identifiers
#' the method stored (`args$ITSDNormalization$itsd_features_per_assay`); in pattern mode also the names matched through
#' the alternatives OD-1 removed (`omicsItsdLegacyPatternMatches`, OD-3 (a)).
#' @param binding The omic's binding.
#' @param before The object the step read.
#' @param after The object the method returned.
#' @param feature_ids The hand-picked identifiers per assay, NULL in pattern mode.
#' @return `list(itsd_used, itsd_id_column)`, with `itsd_legacy_rows` when any name was so matched; an empty list when
#'   no assay used a standard.
#' @noRd
omicsItsdRowsUsed <- function(binding, before, after, feature_ids) {
    ids <- after@args$ITSDNormalization$itsd_features_per_assay
    if (!length(ids)) return(list())
    id_column <- methods::slot(before, binding$id_slot)
    annotation <- before@annotation_id_column
    assays <- methods::slot(before, binding$data_slot)
    pattern_mode <- !(is.list(feature_ids) && length(feature_ids) > 0L)
    used <- list()
    legacy <- list()
    for (assay in names(ids)) {
        table <- assays[[assay]]
        identifier <- as.character(ids[[assay]])
        row <- match(identifier, as.character(table[[id_column]]))
        names_used <- if (length(annotation) == 1L && !is.na(annotation) && annotation %in% names(table))
            as.character(table[[annotation]])[row] else rep(NA_character_, length(row))
        used[[assay]] <- list(identifier = identifier, annotation = names_used)
        if (pattern_mode) {
            flagged <- omicsItsdLegacyPatternMatches(names_used, before@internal_standard_regex)
            if (any(flagged)) legacy[[assay]] <- names_used[flagged]
        }
    }
    out <- list(itsd_used = used, itsd_id_column = id_column)
    if (length(legacy)) out$itsd_legacy_rows <- legacy
    out
}

#' The rows a pattern-mode ITSD step used, read from the stored states when its product names none (a product saved by a
#' build before KIT-260; AUDIT-KIT-260-impl I02 (a), the coordinator's ruling of 2026-11-26): the identifiers the S4
#' method stored in the ITSD state's `args$ITSDNormalization$itsd_features_per_assay`, their annotations read from the
#' state the step read (its `previous_state`), two columns and only those rows, a page at a time (no assay is
#' hydrated), and the note's rule (`omicsItsdLegacyPatternMatches`) with that state's stored pattern. Pattern mode only:
#' the method records `itsd_pattern_columns` only then. No state's values or arguments are read or written beyond these.
#' @param binding The omic's binding.
#' @param context The owner's context.
#' @param record The ITSD state's record.
#' @return `omicsItsdRowsUsed()`'s form, or an empty list when the rows cannot be read.
#' @noRd
omicsItsdRowsFromStates <- function(binding, context, record) {
    slots <- record$data$slots
    itsd <- slots$args$ITSDNormalization
    ids <- itsd$itsd_features_per_assay
    if (!length(ids) || is.null(itsd$itsd_pattern_columns)) return(list())
    previous <- record$previous_state
    reference <- if (is.character(previous) && length(previous) == 1L && !is.na(previous)) context$snapshot$states[[previous]]
    id_column <- slots[[binding$id_slot]]
    annotation <- slots$annotation_id_column
    regex <- slots$internal_standard_regex
    if (is.null(reference) || !is.character(id_column) || length(id_column) != 1L) return(list())
    readable <- is.character(annotation) && length(annotation) == 1L && !is.na(annotation)
    rows <- tryCatch(omicsVisitAssays(binding, list(.context = context), reference, function(assay, scope) {
        if (!readable || !all(c(id_column, annotation) %in% scope$metadata$columns)) return(NULL)
        wanted <- as.character(ids[[assay]])
        omicsReadRows(scope, c(id_column, annotation), function(page) as.character(page[[id_column]]) %in% wanted)
    }, assays = names(ids)), error = function(error) NULL)
    used <- list()
    legacy <- list()
    for (assay in names(ids)) {
        identifier <- as.character(ids[[assay]])
        table <- rows[[assay]]
        names_used <- if (is.null(table)) rep(NA_character_, length(identifier)) else
            as.character(table[[annotation]])[match(identifier, as.character(table[[id_column]]))]
        used[[assay]] <- list(identifier = identifier, annotation = names_used)
        flagged <- omicsItsdLegacyPatternMatches(names_used, regex)
        if (any(flagged)) legacy[[assay]] <- names_used[flagged]
    }
    out <- list(itsd_used = used, itsd_id_column = id_column)
    if (length(legacy)) out$itsd_legacy_rows <- legacy
    out
}

#' One assay's rows used, in words: "annotation (identifier column identifier)" each (KIT-260, OD-2 (b)).
#' @noRd
omicsItsdRowWords <- function(rows, id_column, texts = omicGuiItsdTexts()) {
    annotation <- as.character(rows$annotation)
    identifier <- as.character(rows$identifier)
    ifelse(is.na(annotation) | !nzchar(annotation), sprintf(texts[["row_no_annotation"]], id_column, identifier),
        sprintf(texts[["row"]], annotation, id_column, identifier))
}

#' The OD-3 (a) note (KIT-260, VAL-241) for the rows a stored pattern matched through the removed alternatives, per
#' assay or data set; NULL when there are none.
#' @param legacy Named list: per assay or data set, the names so matched.
#' @param unit "assay" or "data set".
#' @noRd
omicsItsdLegacyNote <- function(legacy, unit = "assay", texts = omicGuiItsdTexts()) {
    legacy <- Filter(length, legacy %||% list())
    if (!length(legacy)) return(NULL)
    where <- paste(vapply(names(legacy), function(name) sprintf("%s %s, %d rows", unit, name, length(legacy[[name]])), ""),
        collapse = "; ")
    sprintf(texts[["legacy_note"]], where)
}

#' The OD-3 (a) note an analysis record carries for its last internal-standard step (KIT-260), or NULL.
#' @param record An analysis record (`buildWorkflowAnalysisRecord`), or NULL.
#' @noRd
omicsItsdRecordNote <- function(record) {
    steps <- if (is.list(record)) record$steps
    for (step in rev(steps %||% list())) {
        if (grepl("_itsd_normalisation$", step$operation %||% "")) {
            note <- step$outcomes$itsd_note
            return(if (is.character(note) && length(note) == 1L && !is.na(note)) note)
        }
    }
    NULL
}

#' The notification KIT-260 adds after an internal-standard run (VAL-241, OD-2 (b)), in process and on the worker: the
#' rows used per assay in words; the rows themselves are named in the tab's log by `omicsItsdReportResult` (KIT-242's
#' reporter, which reads the same `itsd` element of the result value).
#' @param value The ITSD operation's result value.
#' @return The text, or NULL when the value names no rows (no assay used a standard, an earlier record's replay, or a
#'   product saved before KIT-260).
#' @noRd
omicsItsdRowsNotice <- function(value) {
    used <- value$itsd$rows_used
    if (!length(used)) return(NULL)
    sprintf(omicGuiItsdTexts()[["used_notification"]], omicsLog2CountWords(lapply(used, function(rows) length(rows$identifier))))
}

#' Internal-standard normalisation (complete sample after the mean-factor pre-pass: one aggregate standard signal per
#' sample, the mean over all samples, each sample scaled by mean / own aggregate; the standards removed afterwards).
#' KIT-260 (OD-2 (b), E-1): the result value also names the rows used (`omicsItsdRowsUsed`).
#' @noRd
omicsItsdNormalisationOperation <- function(binding) {
    newOmicsOperation(binding, paste0(binding$prefix, "_itsd_normalisation"), "complete_sample",
        parameters = c("itsd_aggregation", "itsd_feature_ids"), product_type = paste0(binding$prefix, ".itsd_normalisation_result"),
        global_statistics = c(mean_standard_factor =
            "the mean over all samples of each assay's per-sample aggregate standard signal, computed once before any sample is scaled"),
        # KIT-242 (OD-4 (c)) and KIT-260 (VAL-276): records made before replay with the earlier ITSD record and product
        # (`workflowReplayRuleMarkers$itsd_outcome`, one marker for both tickets).
        fixed = list(method = "ITSD", itsd_outcome = "per_assay", itsd_search = "annotation_then_id"),
        kernel = function(object, parameters, store) {
            omicsAssertManualItsdPresent(binding, object, parameters$itsd_feature_ids)
            normaliseUntransformedDataFn <- normaliseUntransformedData
            # KIT-242 (VAL-242 OD-2 (b), OD-3 (d)): the per-assay outcome travels in the result value (the tab's notice reads
            # it; a warning does not cross the worker), so the two notices' warnings are muffled here.
            normalised <- withCallingHandlers(normaliseUntransformedDataFn(theObject = object, method = "ITSD",
                itsd_aggregation = parameters$itsd_aggregation, itsd_feature_ids = parameters$itsd_feature_ids),
                omics_itsd_not_applied = function(w) invokeRestart("muffleWarning"),
                omics_itsd_sample_without_standard = function(w) invokeRestart("muffleWarning"))
            itsd <- normalised@args$ITSDNormalization
            # Under the earlier record (an older record's replay) the value is as it was, so the replay is exact; KIT-260's
            # rows used (VAL-241 OD-2 (b), E-1; VAL-276) travel in the same `itsd` element, under the same condition.
            used <- if (!is.null(itsd$applied_per_assay)) omicsItsdRowsUsed(binding, object, normalised, parameters$itsd_feature_ids)
            object <- NULL
            value <- list(final = store$checkpoint(normalised, paste0(binding$prefix, "-itsd-normalised")))
            if (!is.null(itsd$applied_per_assay)) {
                value$itsd <- list(applied_per_assay = itsd$applied_per_assay, not_applied_reason_per_assay = itsd$not_applied_reason_per_assay,
                    counts_per_assay = itsd$itsd_counts_per_assay, samples_without_standard_per_assay = itsd$samples_without_standard_per_assay,
                    pattern = normalised@internal_standard_regex, columns = itsd$itsd_pattern_columns)
                if (length(used$itsd_used)) {
                    value$itsd$rows_used <- used$itsd_used
                    value$itsd$id_column <- used$itsd_id_column
                    if (length(used$itsd_legacy_rows)) value$itsd$legacy_rows <- used$itsd_legacy_rows
                }
            }
            value
        })
}

#' An object's identifier and annotation columns.
#' @noRd
omicsAssayIdColumns <- function(binding, object) c(methods::slot(object, binding$id_slot), object@annotation_id_column)

#' An assay object with those columns as text. A state saved before identifiers were read as text holds them as numbers;
#' normalisation starts from the log step, which converts them, so that 100000 is not written 1e+05.
#' @noRd
omicsAssayIdsAsText <- function(binding, object) {
    methods::slot(object, binding$data_slot) <- lapply(methods::slot(object, binding$data_slot), omicsIdColumnsAsText,
        columns = omicsAssayIdColumns(binding, object))
    object
}

#' Per assay, the number of log2 values below 0 in the sample columns (KIT-172; read by the `scale` warning).
#' @noRd
omicsNegativeLogCounts <- function(binding, object) {
    samples <- as.character(methods::slot(object, "design_matrix")[[methods::slot(object, "sample_id")]])
    id_column <- methods::slot(object, binding$id_slot)
    vapply(methods::slot(object, binding$data_slot), function(assay) {
        columns <- setdiff(intersect(names(assay), samples), id_column)
        sum(vapply(columns, function(column) sum(assay[[column]] < 0, na.rm = TRUE), integer(1)))
    }, integer(1))
}

#' Log2 transformation (row: `log2(x)` per value at the default offset 0, `log2(x + offset)` above it).
#' KIT-172: at offset 0 the result value also holds `nonpositive` (per assay, the cells of 0 or below and the cells
#' that are not finite set to missing; summed over pages) and `negative_log` (per assay, the log2 values below 0). The
#' declared operation does not store the method's count field (`args$log_transform_nonpositive`): the partitioned
#' runner checkpoints the template's object, whose assays are empty, so the counts live in the result value only.
#' Above offset 0 the operation and its result are those of earlier releases.
#' @noRd
omicsLog2Operation <- function(binding) {
    transform <- function(object, parameters) {
        object <- omicsAssayIdsAsText(binding, object)
        logTransformAssaysFn <- logTransformAssays
        logTransformAssaysFn(theObject = object, offset = parameters$offset)
    }
    plain <- function(parameters) isTRUE(parameters$offset == 0)
    # The count warning reaches no tab from a worker or from inside the runner's suppression; the counts are returned.
    quiet <- function(expr) withCallingHandlers(expr, omics_log2_nonpositive = function(w) invokeRestart("muffleWarning"))
    declaration <- newOmicsOperation(binding, paste0(binding$prefix, "_log2"), "row", parameters = "offset",
        product_type = paste0(binding$prefix, ".log2_result"),
        kernel = function(object, parameters, store) {
            transformed <- quiet(transform(object, parameters))
            object <- NULL
            if (!plain(parameters)) return(list(final = store$checkpoint(transformed, paste0(binding$prefix, "-log2"))))
            nonpositive <- transformed@args$log_transform_nonpositive
            transformed@args$log_transform_nonpositive <- NULL
            negative_log <- as.list(omicsNegativeLogCounts(binding, transformed))
            list(final = store$checkpoint(transformed, paste0(binding$prefix, "-log2")), nonpositive = nonpositive,
                negative_log = negative_log)
        })
    # KIT-079: the kernel per page, on the object with that page as its assay.
    declaration$partitioned <- function(parameters, store) {
        nonpositive <- list()
        negative_log <- list()
        run <- omicsRunPartitioned(binding, store, function(template) {
            x <- transform(template, parameters)
            x@args$log_transform_nonpositive <- NULL
            x
        }, paste0(binding$prefix, "-log2"),
            write_assay = function(assay, component, prototype, template, partition) {
                nonpositive[[assay]] <<- c(nonpositive = 0L, nonfinite = 0L)
                negative_log[[assay]] <<- 0L
                partition$write_rows(omicsIdColumnsAsText(prototype, omicsAssayIdColumns(binding, template)), function(page) {
                    object <- template
                    methods::slot(object, binding$data_slot) <- stats::setNames(list(page), assay)
                    transformed <- withCallingHandlers(transform(object, parameters), omics_log2_nonpositive = function(w) {
                        nonpositive[[assay]] <<- nonpositive[[assay]] + w$counts[[assay]]
                        invokeRestart("muffleWarning")
                    })
                    if (plain(parameters)) negative_log[[assay]] <<- negative_log[[assay]] + omicsNegativeLogCounts(binding, transformed)[[assay]]
                    methods::slot(transformed, binding$data_slot)[[assay]]
                })
            })
        if (!plain(parameters)) return(list(final = run$final))
        list(final = run$final, nonpositive = nonpositive, negative_log = negative_log)
    }
    declaration
}

#' Between-sample normalisation (whole matrix; `none` is the module's identity, the state still committed).
#' @noRd
omicsBetweenSampleNormalisationOperation <- function(binding) {
    newOmicsOperation(binding, paste0(binding$prefix, "_between_sample_normalisation"), "whole_matrix",
        parameters = "normalisation_method", product_type = paste0(binding$prefix, ".between_sample_normalisation_result"),
        # KIT-242 (VAL-242 OD-4 (c)): records made before replay with the earlier rule (`workflowReplayRuleMarkers`).
        fixed = list(normalisation_fallback = "exclude"),
        kernel = function(object, parameters, store) {
            normaliseBetweenSamplesFn <- normaliseBetweenSamples
            assays <- names(methods::slot(object, binding$data_slot))
            excluded <- list()
            removed <- character()
            # KIT-242: the samples left out of an assay, and those removed from the design, travel in the result value
            # (the per-assay notice and the record read them; a warning does not cross the worker, 2.4).
            normalised <- if (identical(parameters$normalisation_method, "none")) object else withCallingHandlers(
                normaliseBetweenSamplesFn(theObject = object, normalisation_method = parameters$normalisation_method),
                omics_normalisation_sample_excluded = function(w) {
                    excluded[[w$assay]] <<- unique(c(excluded[[w$assay]], w$sample))
                    invokeRestart("muffleWarning")
                },
                omics_normalisation_sample_removed = function(w) {
                    removed <<- unique(c(removed, w$sample))
                    invokeRestart("muffleWarning")
                })
            object <- NULL
            value <- list(final = store$checkpoint(normalised, paste0(binding$prefix, "-normalised")),
                applied = !identical(parameters$normalisation_method, "none"))
            if (omicsNormalisationCurrentRule()) {
                value$per_assay <- list(applied = stats::setNames(as.list(rep(value$applied, length(assays))), assays),
                    samples_excluded = excluded, samples_removed = removed)
            }
            value
        })
}

omicsRuvParameterNames <- c("ruv_mode", "ruv_grouping_variable", "percentage_min", "percentage_max", "separation_metric",
    "k_penalty_weight", "adaptive_k_penalty", "manual_k", "manual_percentage")

#' RUV-III (whole matrix): the per-assay optimisation (automatic sweep or manual), then `ruvIII_C_Varying` with the
#' best k and the control features per assay (the module's optimisation and correction in one declaration). The
#' optimisation results are a product of the step.
#' @param ruv_design KIT-129 integration item 1. `"legacy"` (the default): today's declaration, unchanged. `"declared"`:
#'   the new design's declaration (`omicsRuvDesignOperation`).
#' @param batch KIT-314: under `"declared"`, the variant of the two batch designs, which declares `ruv_batch_column`.
#' @param supplied KIT-129 fifth pass item 3: under `"declared"`, the declaration of the design `supplied_controls`.
#' @param first_pass KIT-313: under `"declared"`, the first-pass variant, which declares the share and the floor.
#' @noRd
omicsRuvOperation <- function(binding, ruv_design = c("legacy", "declared"), supplied = FALSE, first_pass = FALSE, batch = FALSE) {
    if (identical(match.arg(ruv_design), "declared")) return(omicsRuvDesignOperation(binding, supplied = supplied, first_pass = first_pass, batch = batch))
    newOmicsOperation(binding, paste0(binding$prefix, "_ruv"), "whole_matrix", parameters = omicsRuvParameterNames,
        product_type = paste0(binding$prefix, ".ruv_result"),
        kernel = function(object, parameters, store) {
            # KIT-312 (VAL-553): the legacy route takes no supplied list, so controls the quality filters kept are refused here
            # (the rule of the declared route's other designs), not tested by the DA. A state without a list passes.
            assertRuvProtectedListMatches(object@args[[QC_PROTECTED_ARGS_KEY]], NULL)
            ruvIII_C_VaryingFn <- ruvIII_C_Varying
            # KIT-242 Part B (VAL-242 OD-1 (c), Q6.1, Q6.2 (c); VAL-290): under the current rule the search and the k cap
            # read each assay without its samples and features with no value (`omicsRuvWithoutEmpty`), and the search's
            # outcome per assay decides by cause (`omicsRuvSearchOutcomes`): corrected, kept without RUV with a notice, or
            # a stop. Records made before replay with the earlier rule (`workflowReplayRuleMarkers$ruv_fallback`).
            by_cause <- omicsRuvFallbackCurrent()
            empty <- if (by_cause) omicsRuvWithoutEmpty(object)
            search_object <- if (by_cause) empty$object else object
            ruv_results <- binding$optimise_ruv(search_object, parameters$ruv_mode, parameters[setdiff(omicsRuvParameterNames, "ruv_mode")])
            best_k <- binding$extract_best_k(ruv_results)
            controls <- binding$extract_controls(ruv_results)
            # KIT-190 (VAL-182, VAL-235): the sweep is untouched; its k is bounded by the sample-size cap of proteomics
            # (`calculateAdaptiveMaxK`, through `boundOmicsRuvSweepK`) in Automatic mode; a Manual k is kept, with a
            # warning when above the cap. Records made before the bound replay unbounded (`workflowReplayRuleMarkers`).
            k_limits <- omicsRuvKBound(search_object, ruv_results, parameters$ruv_mode, best_k)
            best_k <- k_limits$best_k
            search_object <- NULL
            outcome <- NULL
            corrected <- if (by_cause) {
                outcome <- omicsRuvSearchOutcomes(ruv_results, parameters$ruv_mode, empty$object)
                empty$object <- NULL
                # The notices travel in the step's value (below), not as warnings.
                withCallingHandlers(
                    omicsRuvCorrectSearched(binding, object, outcome, parameters$ruv_grouping_variable, best_k, controls, ruvIII_C_VaryingFn),
                    omics_ruv_not_applied = function(w) invokeRestart("muffleWarning"),
                    omics_ruv_sample_excluded = function(w) invokeRestart("muffleWarning"),
                    omics_ruv_feature_excluded = function(w) invokeRestart("muffleWarning"))
            } else {
                ruvIII_C_VaryingFn(theObject = object, ruv_grouping_variable = parameters$ruv_grouping_variable,
                    ruv_number_k = best_k, ctrl = controls)
            }
            ruv_status <- omicsRuvAssayStatus(binding, object, corrected)
            object <- NULL
            final <- store$checkpoint(corrected, paste0(binding$prefix, "-ruv-corrected"))
            corrected <- NULL
            saved_results <- lapply(ruv_results, function(result) {
                for (field in intersect(c("cancor_plot", "best_cancor_plot"), names(result))) {
                    if (inherits(result[[field]], c("gg", "ggplot"))) result[[field]] <- stripProtNormQcPlotOwners(result[[field]])
                }
                result
            })
            value <- list(final = final, optimisation = store$product(saved_results, "optimisation", paste0(binding$prefix, "-ruv-optimisation")),
                best_k = best_k,
                control_count = lapply(controls, function(x) if (is.null(x)) NA_integer_ else if (is.logical(x)) sum(x, na.rm = TRUE) else length(x)),
                percentage = lapply(ruv_results, function(x) x$best_percentage %||% NA_real_),
                k_sweep = k_limits$k_sweep, k_cap = k_limits$k_cap, k_samples = k_limits$k_samples, k_notice = k_limits$k_notice,
                ruv_status = ruv_status)
            # KIT-242: per assay, whether RUV was applied, why not, and what was left out (current rule only; a product made
            # under the earlier rule names none of these).
            if (by_cause) {
                value$ruv_applied <- lapply(ruv_status, identical, "corrected")
                value$ruv_not_applied_reason <- lapply(outcome, function(o) if (identical(o$action, "keep")) o$reason else NA_character_)
                value$ruv_not_applied_text <- lapply(outcome, function(o) if (identical(o$action, "keep")) o$text else "")
                value$ruv_samples_excluded <- empty$samples
                value$ruv_features_excluded <- empty$features
                # VAL-373 Q-A: the groups named where a group was left with too few samples (only when any).
                groups <- Filter(length, lapply(outcome, function(o) o$groups %||% character()))
                if (length(groups)) value$ruv_not_applied_groups <- groups
            }
            value
        },
        # KIT-224: the rule marker of the feature levels after the correction (`workflowReplayRuleMarkers`).
        # KIT-190: the rule markers of the control selection and of the bound on k. KIT-242: the marker of the rule by cause.
        fixed = c(list(ruv_feature_levels = "restored", ruv_control_grouping = "kept", ruv_k_bound = "sample_size",
            ruv_fallback = "by_cause", ruv_supplied_controls = "removed"), ruvFirstPassMarkerFixed(), ruvBatchSeFixed()))
}

#' The legacy RUV search's outcome per assay by cause (KIT-242 Part B; VAL-242 Q6.2 (c), VAL-290): an assay the search
#' succeeded on is corrected; with no valid percentage, an `error_*` or `error_scoring` status (or a failed Manual
#' search) is a failed computation and stops; otherwise the assay keeps its values without RUV: reason
#' `no_factor_supported` when a percentage found no elbow (`invalid_cancor_plot`), else `no_usable_controls` (every
#' percentage had too few controls, or too few observed in every sample), the notice naming any sample with one value.
#' @param ruv_results The search's per-assay results.
#' @param ruv_mode `"automatic"` or `"manual"`.
#' @param search_object The object the search read (for the samples with one value).
#' @return Per assay `list(action = "correct" | "keep" | "stop", reason, text)`.
#' @noRd
omicsRuvSearchOutcomes <- function(ruv_results, ruv_mode, search_object) {
    slots <- omicsRuvAssaySlots(search_object)
    assays <- methods::slot(search_object, slots$data)
    design_samples <- as.character(search_object@design_matrix[[search_object@sample_id]])
    stats::setNames(lapply(names(ruv_results), function(assay_name) {
        result <- ruv_results[[assay_name]]
        # A search that reports success but holds no control set of its own for the assay (the control selection could
        # not read it, and the Manual search then hands the whole list; R/func_lipid_norm_ruv_optimization_helpers.R
        # and R/func_metab_norm.R, Manual mode) is a failed search: it stops, naming duplicated feature ids when present.
        controls <- result$control_genes_index
        unread <- function() {
            assay <- assays[[assay_name]]
            ids <- if (is.data.frame(assay)) as.character(assay[[methods::slot(search_object, slots$id)]]) else character()
            duplicated_ids <- unique(ids[duplicated(ids)])
            list(action = "stop", reason = "search_error", text = paste0(sprintf(paste("RUV-III was not run: the",
                "control-feature search found no control features for assay %s, because it could not read the assay."), assay_name),
                if (length(duplicated_ids)) sprintf(paste(" The assay has %d duplicated feature identifiers (%s). Run 'Resolve",
                    "Duplicates' in the Quality control tab, then run the normalisation again."), length(duplicated_ids),
                    paste(utils::head(duplicated_ids, 3L), collapse = ", ")) else ""))
        }
        # KIT-242 (VAL-373 Q-A, option (b)): the control selection skipped the assay. A group left with fewer than two
        # samples holding values keeps the assay without RUV ("no usable controls"), naming the groups; any other skip
        # (an assay it could not read, duplicated ids included) stops, as before.
        skip <- result$skip_reason
        if (!isTRUE(result$success) && is.list(skip)) {
            if (!identical(skip$reason, "group_counts")) return(unread())
            groups <- as.character(skip$groups)
            return(list(action = "keep", reason = "no_usable_controls", groups = groups, text = sprintf(paste("RUV-III was",
                "not applied to assay %s: the groups %s have fewer than two samples with values in this assay, so control",
                "features cannot be chosen. The assay keeps its values without RUV."), assay_name, paste(groups, collapse = ", "))))
        }
        if (isTRUE(result$success) && !is.null(controls) && !(is.atomic(controls) && is.null(dim(controls)))) return(unread())
        if (isTRUE(result$success)) return(list(action = "correct", reason = NA_character_, text = ""))
        status <- as.character(result$optimization_results$status %||% character())
        if (!identical(ruv_mode, "automatic") || !length(status) || any(startsWith(status, "error_"))) {
            reason <- if (identical(ruv_mode, "automatic") && length(status) && any(startsWith(status, "error_"))) status[startsWith(status, "error_")][[1L]] else "search_error"
            return(list(action = "stop", reason = reason, text = sprintf("RUV-III was not run: the search for assay %s failed: %s",
                assay_name, result$error %||% "no result")))
        }
        if (any(status == "invalid_cancor_plot")) {
            return(list(action = "keep", reason = "no_factor_supported", text = sprintf(paste("RUV-III was not applied to assay %s:",
                "no number of unwanted factors was supported by the data (the automatic search found no elbow in the canonical",
                "correlations at any control percentage). The assay keeps its values without RUV."), assay_name)))
        }
        assay <- assays[[assay_name]]
        cols <- intersect(colnames(assay), design_samples)
        one <- cols[vapply(assay[cols], function(x) sum(is.finite(suppressWarnings(as.numeric(x)))) == 1L, logical(1L))]
        list(action = "keep", reason = "no_usable_controls", text = paste0(sprintf(paste("RUV-III was not applied to assay %s:",
            "the automatic search found too few control features observed in every sample: %s. The assay keeps its values",
            "without RUV."), assay_name, result$error %||% "no valid percentage"),
            if (length(one)) sprintf(" Samples %s have one value each in this assay, so no control is observed in every sample.",
                paste(one, collapse = ", ")) else ""))
    }), names(ruv_results))
}

#' The legacy RUV correction by the search's outcome (KIT-242 Part B): a stop raises `omics_ruv_failed` naming the
#' assays; an assay kept without RUV gets a classed warning (`omics_ruv_not_applied`) and its values unchanged; the
#' others are corrected by `ruvIII_C_Varying` (by cause), on the whole object when every assay is corrected.
#' @return The corrected object, every assay present.
#' @noRd
omicsRuvCorrectSearched <- function(binding, object, outcome, grouping, best_k, controls, ruvFn) {
    stops <- Filter(function(o) identical(o$action, "stop"), outcome)
    if (length(stops)) {
        abortOmicsRuvFailed(names(stops), vapply(stops, `[[`, "", "reason"), paste(vapply(stops, `[[`, "", "text"), collapse = " "))
    }
    for (assay_name in names(outcome)) {
        o <- outcome[[assay_name]]
        if (identical(o$action, "keep")) rlang::warn(o$text, class = "omics_ruv_not_applied", assay = assay_name, reason = o$reason)
    }
    assays <- methods::slot(object, binding$data_slot)
    to_correct <- intersect(names(assays), names(Filter(function(o) identical(o$action, "correct"), outcome)))
    if (identical(to_correct, names(assays))) {
        return(ruvFn(theObject = object, ruv_grouping_variable = grouping, ruv_number_k = best_k, ctrl = controls))
    }
    if (!length(to_correct)) return(object)
    sub <- object
    methods::slot(sub, binding$data_slot) <- assays[to_correct]
    corrected <- ruvFn(theObject = sub, ruv_grouping_variable = grouping, ruv_number_k = best_k[to_correct], ctrl = controls[to_correct])
    out <- methods::slot(corrected, binding$data_slot)
    methods::slot(corrected, binding$data_slot) <- stats::setNames(lapply(names(assays), function(assay_name) {
        if (assay_name %in% to_correct) out[[assay_name]] else assays[[assay_name]]
    }), names(assays))
    corrected@design_matrix <- object@design_matrix
    corrected
}

#' The bound on a legacy lipidomics or metabolomics RUV k (KIT-190, VAL-182, VAL-235): in Automatic mode the sweep's k
#' per assay becomes min(k, `calculateAdaptiveMaxK`(the assay's samples)) (`boundOmicsRuvSweepK`), with a plain-language
#' notice where it is reduced; in Manual mode the user's k is kept and a k above the cap gives a classed warning. Under
#' the earlier rule of a record made before the bound (option `MultiScholaR.ruv_k_bound` = `"none"`) nothing changes.
#' @return `list(best_k, k_sweep, k_cap, k_samples, k_notice)`, each per assay (`k_notice` NULL where there is none).
#' @noRd
omicsRuvKBound <- function(object, ruv_results, ruv_mode, best_k) {
    marker <- workflowReplayRuleMarkers$ruv_k_bound
    if (identical(getOption(marker$option), marker$earlier)) {
        return(list(best_k = best_k, k_sweep = best_k, k_cap = NULL, k_samples = NULL, k_notice = NULL))
    }
    bound <- boundOmicsRuvSweepK(object, ruv_results)
    slots <- omicsRuvAssaySlots(object)
    design_samples <- as.character(object@design_matrix[[object@sample_id]])
    samples <- lapply(methods::slot(object, slots$data), function(assay) length(intersect(colnames(assay), design_samples)))
    notice <- stats::setNames(vector("list", length(bound$k)), names(bound$k))
    automatic <- identical(ruv_mode, "automatic")
    for (assay in names(bound$k)) {
        k <- bound$sweep_k[[assay]]
        cap <- bound$limit[[assay]]
        if (is.na(k) || k <= cap) next
        notice[[assay]] <- if (automatic) {
            sprintf(paste("%s: the automatic search found %d unwanted factors. With %d samples the application removes at",
                "most %d (the limit proteomics uses), so %d were removed."), assay, k, samples[[assay]], cap, cap)
        } else {
            sprintf(paste("%s: you chose to remove %d unwanted factors. With %d samples the application removes at most %d",
                "in Automatic mode (the limit proteomics uses); your choice was kept."), assay, k, samples[[assay]], cap)
        }
        rlang::warn(notice[[assay]], class = "multischolar_ruv_k_notice")
    }
    if (automatic) best_k <- stats::setNames(lapply(names(best_k), function(assay) {
        b <- bound$k[[assay]]
        if (is.null(b) || is.na(b)) best_k[[assay]] else b
    }), names(best_k))
    list(best_k = best_k, k_sweep = bound$sweep_k, k_cap = bound$limit, k_samples = samples, k_notice = notice)
}

#' The sweep's per-assay results with the k removed (KIT-190 I01): where the cap reduced an assay's k, its result gains
#' `k_removed` (the step's k), `k_found` (the sweep's), `k_cap` and `k_samples`, so the tab and the export show the k
#' actually removed. An assay the cap left alone is returned unchanged.
#' @param results The sweep's per-assay results (the optimisation product).
#' @param value The RUV step's value (`best_k`, `k_sweep`, `k_cap`, `k_samples`).
#' @noRd
omicsRuvAnnotateResults <- function(results, value) {
    if (!is.list(results)) return(results)
    # KIT-242 Part B: an assay kept without RUV carries the notice, which its summary shows.
    for (assay in intersect(names(results), names(value$ruv_not_applied_text))) {
        text <- value$ruv_not_applied_text[[assay]]
        if (is.list(results[[assay]]) && is.character(text) && length(text) == 1L && nzchar(text)) results[[assay]]$ruv_not_applied <- text
    }
    for (assay in names(results)) {
        removed <- value$best_k[[assay]]
        found <- value$k_sweep[[assay]]
        if (!is.list(results[[assay]]) || is.null(removed) || is.null(found) || is.na(removed) || is.na(found) ||
            identical(as.integer(removed), as.integer(found))) next
        results[[assay]]$k_removed <- removed
        results[[assay]]$k_found <- found
        results[[assay]]$k_cap <- value$k_cap[[assay]]
        results[[assay]]$k_samples <- value$k_samples[[assay]]
    }
    results
}

#' The RUV step's notices to the tab (KIT-190 I01): each non-empty notice (the cap reducing an Automatic k; a Manual k
#' above the cap) as a log line and a notification of type "warning", on both routes, as the log step's notice.
#' @param value The RUV step's value.
#' @param addLog The tab's log.
#' @param warn `function(text)`, the notification.
#' @noRd
omicsRuvReportNotices <- function(value, addLog, warn) {
    for (text in unlist(value$k_notice)) {
        if (!is.character(text) || !nzchar(text)) next
        addLog(paste("Warning:", text))
        warn(text)
    }
    # KIT-242 Part B: an assay kept without RUV, and the samples left out of an assay's RUV (legacy steps under the
    # current rule; a value without these fields reports nothing more).
    for (text in unlist(value$ruv_not_applied_text)) {
        if (!is.character(text) || !nzchar(text)) next
        addLog(paste("Warning:", text))
        warn(text)
    }
    for (assay in names(value$ruv_samples_excluded)) {
        samples <- value$ruv_samples_excluded[[assay]]
        if (!length(samples)) next
        text <- sprintf("RUV-III for assay %s was computed without samples %s, which have no value there; they stay empty in that assay.",
            assay, paste(samples, collapse = ", "))
        addLog(paste("Warning:", text))
        warn(text)
    }
    for (assay in names(value$ruv_features_excluded)) {
        features <- value$ruv_features_excluded[[assay]]
        if (length(features)) addLog(sprintf("Assay %s: %d features with no value were left out of RUV-III and stay empty.", assay, length(features)))
    }
    invisible(TRUE)
}

#' The tab's closing RUV log line (KIT-242 Part B): "RUV-III correction applied" as before, unless a legacy step under
#' the current rule kept an assay without RUV: then the assays corrected and not, or that no assay was corrected.
#' @param value The RUV step's value.
#' @noRd
omicsRuvAppliedText <- function(value) {
    applied <- unlist(value$ruv_applied)
    if (!is.null(value$ruv_design) || !length(applied) || all(applied)) return("RUV-III correction applied")
    if (!any(applied)) return("RUV-III not applied: no assay could be corrected (see the warnings above); the data continue without RUV")
    sprintf("RUV-III correction applied to %s; not applied to %s (see the warnings above)",
        paste(names(applied)[applied], collapse = ", "), paste(names(applied)[!applied], collapse = ", "))
}

#' One assay's line in the session-export summary (KIT-190 I01): the k removed, with the k found and the cap where the
#' cap reduced it.
#' @noRd
omicsRuvExportSummaryLine <- function(assay_name, result) {
    k <- result$k_removed %||% result$best_k
    found <- result$k_found %||% k
    note <- if (!is.null(result$k_cap) && !is.na(found) && !is.na(k) && found != k) {
        sprintf(" (found %d, at most %d with %d samples)", as.integer(found), as.integer(result$k_cap),
            as.integer(result$k_samples %||% NA_integer_))
    } else ""
    sprintf("\n  %s: k=%d%s, %%=%.1f, controls=%d", assay_name, as.integer(k), note, result$best_percentage,
        sum(result$control_genes_index, na.rm = TRUE))
}

#' Per-assay RUV status of a legacy lipidomics or metabolomics RUV step (KIT-190, the KIT-242 hand-off, R1-N01):
#' `corrected` (the assay is present and changed), `uncorrected` (present and unchanged) or `dropped` (absent after RUV).
#' @noRd
omicsRuvAssayStatus <- function(binding, before, after) {
    a <- methods::slot(before, binding$data_slot)
    b <- methods::slot(after, binding$data_slot)
    stats::setNames(lapply(names(a), function(assay) {
        if (!assay %in% names(b)) "dropped" else if (identical(a[[assay]], b[[assay]])) "uncorrected" else "corrected"
    }), names(a))
}

#' The new design's RUV parameters (KIT-129 integration item 1), by the names of KIT-129 section 1e: the design, the
#' replicate-set column, k (a whole number, or one per assay by name; not given under the estimated count), its rule,
#' the count's seed and the supplied controls per assay.
#' @noRd
omicsRuvDesignParameterNames <- c("ruv_design", "ruv_grouping_variable", "ruv_k", "ruv_k_rule", "ruv_k_seed", "ruv_control_ids")

#' The new design's parameters today's declaration does not declare (its refusal reads these).
#' @noRd
omicsRuvDesignOnlyParameterNames <- c(setdiff(omicsRuvDesignParameterNames, omicsRuvParameterNames), "ruv_batch_column")

#' The designs the new declaration takes: the factors kernel's three (all features, supplied controls, first-pass
#' nulls), the technical-replicate design (KIT-129 third pass item 3: all features as controls, the declared units as
#' the replicate sets) and `none` (no RUV, the option set's None).
#' @noRd
OMICS_RUV_DESIGNS <- c("groups_all_features", "technical_replicates", "supplied_controls", "first_pass_nulls", "none",
    "batch_in_model", "groups_all_features_batch")

#' The replicate sets of a declared lipidomics or metabolomics design (KIT-129 third pass item 3), as simulator S4's arms
#' define them: the technical-replicate design (arm 16) the declared technical-replicate column, the biological units,
#' refused when the design declares no technical replicates, when that column does not name each unit alone, or when
#' the request names another replicate-set column; every other design the request's column, or the groups (arms 7, 8,
#' 5 and 23).
#' @param object The normalised object.
#' @param design The declared design.
#' @param grouping The request's `ruv_grouping_variable`, or NULL.
#' @return `list(grouping, structure)`: the replicate-set column and the record's `ruv_replicate_structure` (`group` or
#'   `technical_replicates`, KIT-129 section 1e).
#' @noRd
omicsRuvDesignReplicateSets <- function(object, design, grouping) {
    invalid <- function(message) cli::cli_abort(message, class = "workflow_execution_invalid", call = NULL)
    if (!identical(design, "technical_replicates")) return(list(grouping = grouping %||% object@group_id, structure = "group"))
    column <- object@technical_replicate_id
    frame <- omicsOrdinaryRows(as.data.frame(object@design_matrix))
    technical <- resolveProtTechnicalReplicateBlock(frame, object@group_id, column)
    if (!isTRUE(technical$technical)) {
        invalid(sprintf("the design technical_replicates needs declared technical replicates; this design has none (%s)", technical$reason))
    }
    if (!is.null(grouping) && !identical(grouping, column)) {
        invalid(sprintf("the design technical_replicates takes the technical-replicate column `%s` as its replicate sets, not `%s`",
            column, grouping))
    }
    if (!ruvReplicateSetsAreUnits(frame[[column]], technical$block)) {
        invalid(sprintf(paste("the technical-replicate column `%s` does not name each biological unit alone (the same value",
            "in more than one group); give each unit its own value"), column))
    }
    list(grouping = column, structure = "technical_replicates")
}

#' Today's RUV declaration takes none of the new design's parameters (KIT-129 integration item 1): its identity reads its
#' nine parameters only, so `runSavedOperation` calls this before the identity, and a request that names the new design
#' is refused rather than served today's product (the legacy refusal of every omic, `workflow_execution_invalid`).
#' @param parameters A request's parameters.
#' @return `parameters`, invisibly.
#' @noRd
assertOmicsLegacyRuvParameters <- function(parameters) {
    given <- Filter(\(name) !is.null(parameters[[name, exact = TRUE]]), omicsRuvDesignOnlyParameterNames)
    if (length(given)) {
        cli::cli_abort(c("today's RUV declaration takes none of the new design's parameters; the request carries {.val {given}}",
            i = "the new design runs under omicsRuvOperation(binding, \"declared\")"), class = "workflow_execution_invalid", call = NULL)
    }
    invisible(parameters)
}

#' A value that is not given: NULL, or one NA.
#' @noRd
omicsRuvAbsent <- function(value) is.null(value) || (length(value) == 1L && !is.list(value) && is.na(value))

#' The new design's RUV step for lipidomics and metabolomics (KIT-129 integration item 1): `runOmicsRuvFactors` (KIT-127;
#' k by the shared resolver, KIT-129 item 3) per assay, or no RUV for the design `none`. The state is the corrected object
#' (figures, export and integration read it, decision M10) and carries what the DA tests: the uncorrected assays
#' (`args$ruv_uncorrected_assays`), the per-assay factor records (`args$ruv_factors`; both stored out of line, see
#' `workflowClassDeclarations`) and the declaration `args$ruvFactorsDeclaration` (the design, the k rule and seed, k per
#' assay), which names the DA's method (`workflowSourceRuvDaMethod`). A k is not given under the estimated count: the
#' count gives it, once, here.
#' @param supplied KIT-129 fifth pass item 3: the declaration of the design `supplied_controls`. Its identity names the
#'   list by its hash and count (`RUV_SUPPLIED_LIST_PARAMETERS`) in place of `ruv_control_ids`; the request's one list
#'   (`ruvDeclaredSuppliedList`) is applied to each assay as the listed features that assay holds, and an assay that
#'   holds none of them is refused (the factors kernel needs controls in every assay); listed ids in no assay are named
#'   in a warning (`ruv_control_ids_unmatched`) and in the product. Too few controls in an assay are the kernel's
#'   refusal (k below the controls observed in every sample, decision M32).
#' @noRd
omicsRuvDesignOperation <- function(binding, supplied = FALSE, first_pass = FALSE, batch = FALSE) {
    supplied <- isTRUE(supplied)
    first_pass_variant <- isTRUE(first_pass)
    batch <- isTRUE(batch)
    declared_names <- c(if (supplied) c(setdiff(omicsRuvDesignParameterNames, "ruv_control_ids"), RUV_SUPPLIED_LIST_PARAMETERS) else
        omicsRuvDesignParameterNames, if (first_pass_variant) RUV_FIRST_PASS_PARAMETERS, if (batch) "ruv_batch_column")
    newOmicsOperation(binding, paste0(binding$prefix, "_ruv"), "whole_matrix", parameters = declared_names,
        product_type = paste0(binding$prefix, ".ruv_result"),
        # KIT-129 fourth pass item 1: the replicate sets by design (`omicsRuvDesignReplicateSets`), not the groups alone.
        # KIT-242 Part B: the marker of the rule by cause (a sample with no value in an assay left out of its factors).
        fixed = list(replicate_sets = paste("the groups (RUV-III); under the design technical_replicates the declared",
            "technical replicates, the biological units (RUV-III)"), test = "the uncorrected values with W1..Wk in the limma model",
            ruv_fallback = "by_cause", ruv_supplied_controls = "removed") |> utils::modifyList(ruvFirstPassMarkerFixed()) |> utils::modifyList(ruvBatchSeFixed()),
        kernel = function(object, parameters, store) {
            invalid <- function(message) cli::cli_abort(message, class = "workflow_execution_invalid", call = NULL)
            design <- parameters$ruv_design
            if (!checkmate::test_choice(design, OMICS_RUV_DESIGNS)) {
                invalid(sprintf("ruv_design must be one of %s", paste(OMICS_RUV_DESIGNS, collapse = ", ")))
            }
            # KIT-314: the two batch designs run under their own declaration, with the design's one `batch` column.
            batch_design <- design %in% RUV_BATCH_DESIGNS
            if (batch_design != batch || (batch_design && !identical(parameters$ruv_batch_column, "batch"))) {
                invalid("the batch designs run under their own declaration, with ruv_batch_column = \"batch\"")
            }
            batch_column <- if (batch_design) parameters$ruv_batch_column
            batch_levels <- if (batch_design) ruvBatchLevelsText(as.data.frame(object@design_matrix), batch_column)
            slots <- omicsRuvAssaySlots(object)
            assays <- methods::slot(object, slots$data)
            sets <- omicsRuvDesignReplicateSets(object, design, parameters$ruv_grouping_variable)
            grouping <- sets$grouping
            rule <- parameters$ruv_k_rule
            seed <- if (omicsRuvAbsent(parameters$ruv_k_seed)) RUV_FACTOR_COUNT_SEED else parameters$ruv_k_seed
            # KIT-129 fifth pass item 3: the one supplied list, checked against the request's identity of it, then per
            # assay the listed features that assay holds.
            # KIT-313: the first-pass variant's share and floor (NULL: the earlier rule).
            first_pass_parameters <- ruvFirstPassParameters(parameters, identical(design, "first_pass_nulls"))
            if (first_pass_variant != !is.null(first_pass_parameters$share)) {
                invalid("the share of the first-pass controls runs under the first-pass variant of the declaration, with its parameters")
            }
            listed <- if (!design %in% c("none", "batch_in_model")) ruvDeclaredSuppliedList(parameters)
            if (!is.null(listed) != supplied) invalid("the design supplied_controls runs under its own declaration, with its list")
            # KIT-312: the controls the quality filters kept are the supplied list, or none.
            protected <- object@args[[QC_PROTECTED_ARGS_KEY]]
            assertRuvProtectedListMatches(protected, listed)
            unmatched <- character()
            itsd_removed <- character()
            separation_plots <- NULL
            if (supplied) {
                id_column <- methods::slot(object, slots$id)
                held <- lapply(assays, \(assay) as.character(assay[[id_column]]))
                for (assay in names(assays)) {
                    if (!any(listed %in% held[[assay]])) {
                        invalid(sprintf("assay '%s': none of the %d listed control identifiers is a feature of this assay", assay, length(listed)))
                    }
                }
                # KIT-312 (ticket 3.7, VAL-553): a listed internal standard that ITSD normalisation removed is no longer a feature
                # of the data (nor independent of the normalisation): it is reported as removed as internal standard, not as unmatched.
                itsd_removed <- intersect(listed, omicsItsdRemovedIds(object@args))
                if (length(itsd_removed)) {
                    cli::cli_inform(c("{length(itsd_removed)} of the {length(listed)} listed control identifiers were removed as internal standard by the ITSD normalisation, so they are not controls",
                        i = "removed as internal standard: {.val {utils::head(itsd_removed, 5L)}}{if (length(itsd_removed) > 5L) ' and others'}"),
                        class = "ruv_controls_removed_as_itsd")
                }
                unmatched <- warnRuvSuppliedListUnmatched(listed, c(unlist(held, use.names = FALSE), itsd_removed),
                    if (identical(binding$omic_type, "lipidomics")) "lipids" else "metabolites")
                parameters$ruv_control_ids <- lapply(held, \(ids) listed[listed %in% ids])
            }
            if (design %in% c("none", "batch_in_model")) {
                if (!omicsRuvAbsent(parameters$ruv_k) || !omicsRuvAbsent(rule) || !is.null(parameters$ruv_control_ids)) {
                    invalid(sprintf("the design %s takes no k, no k rule and no controls", design))
                }
                # KIT-314: the batch alone in the model needs the declaration estimable beside the groups (refused otherwise).
                if (batch_design) assertProtRuvBatchEstimable(omicsOrdinaryRows(as.data.frame(object@design_matrix)), object@group_id)
                rule <- NA_character_
                factors <- lapply(stats::setNames(names(assays), names(assays)), function(assay) c(list(assay = assay, status = "none",
                    reason = if (batch_design) "the design batch_in_model: no removal, the batch is in the model" else
                        "the design none: no correction for unwanted variation", reason_class = NA_character_, W = NULL, k = 0L,
                    k_requested = NA_integer_, ruv_k_rule = NA_character_, ruv_k_estimate = NA_integer_, k_estimate = NULL,
                    control_ids = character(), control_count = 0L, controls_left_out = character(), complete_features = NA_integer_,
                    not_tested = character(), ruv_design = design, ruv_grouping_variable = grouping),
                    if (batch_design) list(ruv_batch_column = batch_column)))
                corrected <- object
            } else {
                counted <- identical(rule, "num_sv_be")
                if (counted && !omicsRuvAbsent(parameters$ruv_k)) invalid("a k is not given with ruv_k_rule num_sv_be: the count gives k")
                # the technical-replicate design is the factors kernel's all-features design on the units (arm 16)
                kernel_design <- if (identical(design, "technical_replicates")) "groups_all_features" else design
                arguments <- list(theObject = object, ruv_design = if (batch_design) "groups_all_features" else kernel_design,
                    ruv_k_rule = rule, ruv_control_ids = parameters$ruv_control_ids, ruv_grouping_variable = grouping, ruv_k_seed = seed,
                    ruv_first_pass_control_share = first_pass_parameters$share, ruv_first_pass_control_min = first_pass_parameters$min)
                if (batch_design) arguments$ruv_batch_column <- batch_column
                if (!counted) arguments$ruv_k <- parameters$ruv_k
                # KIT-129 fifth pass item 4: the separation rule, computed here per assay on the design's own controls
                # (`omicsRuvSeparationRuleK`; arms 22 and 5 of simulator S4), when the request gives no k under it.
                if (identical(rule, "sweep_bounded") && omicsRuvAbsent(parameters$ruv_k) &&
                    design %in% c("supplied_controls", "first_pass_nulls")) {
                    separated <- omicsRuvSeparationRuleK(object, design, parameters$ruv_control_ids, grouping,
                        first_pass_parameters$share, first_pass_parameters$min)
                    arguments$ruv_k <- separated$k
                    separation_plots <- lapply(separated$plots, function(plot) {
                        if (inherits(plot, c("gg", "ggplot"))) ggplot2::ggplotGrob(stripProtNormQcPlotOwners(plot))
                    })
                }
                result <- do.call(runOmicsRuvFactors, arguments)
                corrected <- result$corrected
                factors <- result$factors
                # KIT-129 integration item 3: under the user's k the count is recorded beside it, per assay, on the
                # values and with the units the count would read (`runOmicsRuvFactors`'s own).
                if (identical(rule, "user")) {
                    design_frame <- as.data.frame(object@design_matrix)
                    design_samples <- as.character(design_frame[[object@sample_id]])
                    for (assay in names(assays)) {
                        values <- omicsRuvAssayValues(assays[[assay]], methods::slot(object, slots$id), design_samples, assay)
                        # VAL-1257: the count is made, as the factors are, on the ordinary samples.
                        values <- values[, omicsOrdinarySamples(colnames(values), design_frame, object@sample_id), drop = FALSE]
                        rows <- design_frame[match(colnames(values), design_samples), , drop = FALSE]
                        technical <- resolveProtTechnicalReplicateBlock(rows, object@group_id, object@technical_replicate_id)
                        beside <- recordRuvFactorCountBesideUserK(values, rows[[grouping]], seed,
                            units = if (isTRUE(technical$technical)) technical$block)
                        factors[[assay]]$ruv_k_estimate <- beside$k_estimate
                        factors[[assay]]$k_estimate_reason <- beside$k_estimate_reason
                        factors[[assay]]$k_estimate <- beside$estimate
                    }
                }
            }
            # KIT-129 fourth pass item 4: the groups of the samples, for the factor-tied-to-groups check of each assay's W.
            group_design <- list(design = object@design_matrix, sample_id = object@sample_id, group_id = object@group_id)
            omic <- binding$omic_type
            object <- NULL
            # KIT-129 third pass item 3: each record names the declared design and its replicate structure (section 1e)
            records <- lapply(stats::setNames(names(factors), names(factors)), function(assay) {
                record <- factors[[assay]]
                record$k_estimate <- NULL
                record$ruv_design <- design
                record$ruv_replicate_structure <- sets$structure
                # KIT-320: an assay of a batch design without factors takes the exact per-comparison step; absent under the earlier rule
                if (batch_design && is.null(record$W) && ruvBatchSeInForce()) record$ruv_batch_se <- "exact_per_comparison"
                # VAL-1257: pooled samples are not in the statistic.
                warned <- omicsOrdinaryFactors(record$W, group_design$design, group_design$sample_id)
                group <- ruvFactorGroups(warned, group_design$design, group_design$sample_id, group_design$group_id)
                record$ruv_group_association <- ruvGroupAssociationCheck(warned, group, omic, design, rule, record$k %||% NA_integer_,
                    record$ruv_k_estimate %||% NA_integer_)
                # KIT-313: the joint check under the design first_pass_nulls, per assay; one assay over the refusal bound
                # stops the step, the message names the assay (no record is kept of a refused step).
                if (identical(design, "first_pass_nulls") && ruvFirstPassCurrent() && !is.null(first_pass_parameters$share)) {
                    # VAL-1257: the factors are tested against the groups of the ordinary samples.
                    tested <- omicsOrdinaryFactors(record$W, group_design$design, group_design$sample_id)
                    check <- ruvDesignCorrelationCheck(tested, ruvFactorGroups(tested, group_design$design, group_design$sample_id,
                        group_design$group_id), omic, "RUV-III", assay = assay)
                    ruvSignalDesignCorrelation(check, omic, first_pass_parameters$share %||% NA_real_, record$k %||% NA_integer_,
                        assay = if (length(factors) > 1L) assay)
                    record$ruv_first_pass <- ruvFirstPassRecordFields(check, first_pass_parameters$share, first_pass_parameters$min,
                        "RUV-III")
                }
                record
            })
            k <- lapply(factors, `[[`, "k")
            # KIT-312 (VAL-553): the supplied controls are never tested and no later consumer holds them: they leave the
            # corrected and the uncorrected tables here, after W is estimated and applied. The DA's own exclusion (the
            # factors' `not_tested`) then finds none of them.
            removed <- NULL
            # KIT-312: the listed controls the quality filters kept although they failed a rule.
            kept_exempt <- if (supplied) qcKeptByExemptionIds(corrected@args)
            if (supplied && ruvSuppliedControlsRemovedInForce()) {
                id_column <- methods::slot(corrected, slots$id)
                without <- function(tables) lapply(tables, function(table) {
                    kept <- table[!as.character(table[[id_column]]) %in% listed, , drop = FALSE]
                    if (is.data.frame(kept)) rownames(kept) <- NULL
                    kept
                })
                removed <- lapply(assays, function(table) sort(intersect(listed, as.character(table[[id_column]])), method = "radix"))
                assays <- without(assays)
                methods::slot(corrected, slots$data) <- without(methods::slot(corrected, slots$data))
            }
            corrected@args$ruv_uncorrected_assays <- assays
            corrected@args$ruv_factors <- records
            seed_used <- if (rule %in% c("num_sv_be", "user")) as.integer(seed) else NA_integer_
            corrected@args$ruvFactorsDeclaration <- c(list(ruv_design = design, ruv_k_rule = rule, ruv_k_seed = seed_used, k = k,
                tested_matrix = "uncorrected", ruv_replicate_structure = sets$structure, ruv_grouping_variable = grouping),
                if (batch_design) list(ruv_batch_column = batch_column),
                if (any(vapply(records, function(record) identical(record$ruv_batch_se, "exact_per_comparison"), logical(1))))
                    list(ruv_batch_se = "exact_per_comparison"))
            final <- store$checkpoint(corrected, paste0(binding$prefix, "-ruv-corrected"))
            corrected <- assays <- NULL
            result_value <- list(final = final, ruv_design = design, ruv_replicate_structure = sets$structure, ruv_grouping_variable = grouping,
                best_k = k, control_count = lapply(factors, `[[`, "control_count"),
                percentage = lapply(factors, function(record) NA_real_), ruv_k_rule = rule, ruv_k_seed = seed_used,
                ruv_k_estimate = lapply(factors, `[[`, "ruv_k_estimate"), k_estimate = lapply(factors, `[[`, "k_estimate"),
                ruv_applied = lapply(factors, function(record) identical(record$status, "ok")),
                ruv_not_applied_reason = lapply(factors, `[[`, "reason"), factors = records,
                parameters = parameters[declared_names],
                # KIT-129 fifth pass item 3: the supplied list by section 1e's names; per assay its controls are
                # `control_count` (those observed in every sample) and the records' `control_ids`.
                ruv_control_rule = if (supplied) "supplied_list", ruv_control_list_sha256 = if (supplied) parameters$ruv_control_list_sha256,
                ruv_control_list_count = if (supplied) length(listed), ruv_control_list_unmatched = if (supplied) unmatched,
                # KIT-312 (ticket 3.7): the listed standards ITSD normalisation removed (only when there are any)
                ruv_control_list_removed_as_itsd = if (length(itsd_removed)) itsd_removed,
                # KIT-312: the controls removed at the end of the step, per assay, and their digest
                ruv_controls_removed = removed,
                ruv_controls_removed_sha256 = if (!is.null(removed)) trxControlListSha256(unlist(removed, use.names = FALSE)),
                ruv_control_count_kept_by_exemption = if (!is.null(kept_exempt)) length(kept_exempt),
                # KIT-129 fifth pass item 4: the separation rule's plot per assay, where the run computed the rule
                separation_plots = separation_plots)
            if (batch_design) {
                result_value$ruv_batch_column <- batch_column
                result_value$ruv_batch_levels <- batch_levels
            }
            # KIT-313: the first-pass variant's share and floor; a record made before the change (the earlier rule) has neither, so
            # that its product is the one 0.9.1 wrote
            if (ruvFirstPassCurrent() && !is.null(first_pass_parameters$share)) result_value[c("ruv_first_pass_control_share", "ruv_first_pass_control_min")] <- list(
                first_pass_parameters$share, first_pass_parameters$min)
            result_value
        })
}

#' The identifiers ITSD normalisation removed from a state's assays (KIT-312, ticket 3.7): the standards it used, when it removed
#' them afterwards (`remove_itsd_after_norm`); empty for a state without an ITSD step or that kept them.
#' @param args A state's `args`.
#' @noRd
omicsItsdRemovedIds <- function(args) {
    itsd <- args$ITSDNormalization
    if (!isTRUE(itsd$removed_itsd) || !length(itsd$itsd_features_per_assay)) return(character())
    unique(as.character(unlist(itsd$itsd_features_per_assay, use.names = FALSE)))
}

#' Pearson correlations per sample pair within the grouping variable (whole matrix; a product, no state).
#' @noRd
omicsPearsonPairsOperation <- function(binding) {
    newOmicsOperation(binding, paste0(binding$prefix, "_pearson_pairs"), "whole_matrix", parameters = "correlation_group",
        product_type = paste0(binding$prefix, "-pearson-pairs"), output_class = NULL,
        kernel = function(object, parameters, store) {
            pearsonCorForSamplePairsFn <- pearsonCorForSamplePairs
            pearsonCorForSamplePairsFn(theObject = object, correlation_group = parameters$correlation_group)
        })
}

#' The sample selection by the correlation threshold on the pairs product (whole matrix).
#' @noRd
omicsPearsonSelectionOperation <- function(binding) {
    newOmicsOperation(binding, paste0(binding$prefix, "_pearson_selection"), "whole_matrix",
        parameters = c("pairs", "min_pearson_correlation_threshold"),
        product_type = paste0(binding$prefix, ".pearson_selection_result"),
        # KIT-255 (VAL-283): a sample below the threshold in one assay is set missing there; see `workflowReplayRuleMarkers`.
        fixed = list(correlation_exclusion = "within_assay"),
        kernel = function(object, parameters, store) {
            # KIT-078: the declared `pairs` entity, read through the store in either process (it was the undeclared
            # live `correlations`).
            manager <- store$manager
            pairs <- manager$.context$snapshot$products[[parameters$pairs]]
            if (is.null(pairs)) cli::cli_abort("the Pearson pairs product is not in the session", class = "workflow_operation_parameters")
            correlations <- hydrateSavedWorkflowEntity(manager$.context$store, pairs)$value
            filtered <- binding$filter_correlation(object, correlations, parameters$min_pearson_correlation_threshold)
            object <- NULL
            list(final = store$checkpoint(filtered, paste0(binding$prefix, "-correlation-filtered")))
        })
}

#' The correlation filter's refusal when no sample would be left: an error, so nothing is changed. It names the highest
#' correlation found and the slider step at or below it.
#' @param n The number of samples. @param correlations The pairs' correlations. @param threshold The threshold asked.
#' @noRd
omicsCorrelationRefuseEmpty <- function(n, correlations, threshold) {
    found <- correlations[is.finite(correlations)]
    skip <- "use 'Skip the correlation filter (keep all samples)'"
    advice <- if (!length(found)) {
        sprintf("No correlation between replicates could be computed, so no threshold keeps a sample; %s.", skip)
    } else if (max(found) < 0) {
        sprintf("The highest correlation found between replicates is %s, so no threshold keeps a sample; %s.",
            format(round(max(found), 3)), skip)
    } else {
        sprintf("The highest correlation found between replicates is %s: a threshold of %s or lower keeps samples.",
            format(floor(max(found) * 1000) / 1000), format(floor(max(found) * 20) / 20))
    }
    rlang::abort(sprintf("A correlation threshold of %s would remove all %d samples, so nothing was changed. %s",
        format(threshold), as.integer(n), advice), class = "omics_correlation_empty")
}

#' Whether an error is that refusal (the worker returns its message only).
#' @noRd
omicsCorrelationRefused <- function(error) {
    inherits(error, "omics_correlation_empty") || grepl("would remove all", conditionMessage(error), fixed = TRUE)
}

#' The sample-correlation filter under the within-assay rule (KIT-255, VAL-283), shared by the lipidomics and
#' metabolomics methods. Per assay: the samples whose column holds no finite value are empty and their pairs are not
#' counted (VAL-242 item (vii)); a counted sample with no pair at or above the threshold fails there, and its column in
#' that assay is set to `NA_real_`; a sample that then holds no finite value in any assay leaves the design and every
#' assay. The assays are matched to the correlation tables by name when the list is named, else by position. A sample set
#' missing in an assay that stays in the design is recorded in `@args$correlation_exclusions`, with the assays where it
#' reached the threshold or was not tested (`elsewhere`), the groups left without a value in an assay (`not_tested`) and
#' the samples removed although they did not fail in every assay (`no_value`).
#' @param theObject A `LipidomicsAssayData` or `MetaboliteAssayData`.
#' @param slot The assay slot (`lipid_data` or `metabolite_data`).
#' @param correlations The pairs tables (`pearsonCorForSamplePairs`).
#' @param threshold The correlation threshold.
#' @return The updated object.
#' @noRd
omicsCorrelationFilterWithinAssay <- function(theObject, slot, correlations, threshold) {
    assay_list <- methods::slot(theObject, slot)
    design_matrix <- theObject@design_matrix
    sample_id_col_name <- theObject@sample_id
    design_samples <- as.character(design_matrix[[sample_id_col_name]])
    run_x <- paste0(sample_id_col_name, ".x")
    run_y <- paste0(sample_id_col_name, ".y")
    by_name <- !is.null(names(correlations)) && all(nzchar(names(correlations))) && !is.null(names(assay_list))
    assays_before <- assay_list
    excluded <- list()
    reached <- list()
    computed <- numeric()
    for (i in seq_along(assay_list)) {
        assay_name <- names(assay_list)[i]
        table <- if (by_name) correlations[[assay_name]] else if (i <= length(correlations)) correlations[[i]]
        if (is.null(table) || nrow(table) == 0) {
            warning("No correlation results provided for assay. Skipping filtering.")
            next
        }
        if (!all(c(run_x, run_y, "pearson_correlation") %in% colnames(table))) {
            warning("Correlation results table missing expected columns. Skipping filtering.")
            next
        }
        current <- assay_list[[i]]
        here <- intersect(design_samples, colnames(current))
        empty <- here[!vapply(here, function(s) any(is.finite(current[[s]])), logical(1))]
        x <- as.character(table[[run_x]])
        y <- as.character(table[[run_y]])
        counted <- !(x %in% empty | y %in% empty)
        correlation <- table$pearson_correlation[counted]
        x <- x[counted]
        y <- y[counted]
        computed <- c(computed, correlation)
        passing <- !is.na(correlation) & correlation >= threshold
        reached[[assay_name]] <- unique(c(x[passing], y[passing]))
        failing <- intersect(setdiff(unique(c(x, y)), reached[[assay_name]]), here)
        if (!length(failing)) next
        excluded[[assay_name]] <- vapply(failing, function(s) {
            r <- correlation[x == s | y == s]
            r <- r[is.finite(r)]
            if (length(r)) max(r) else NA_real_
        }, numeric(1))
        for (s in failing) current[[s]] <- NA_real_
        assay_list[[i]] <- current
    }
    holds <- function(a) {
        s <- intersect(design_samples, colnames(a))
        s[vapply(s, function(x) any(is.finite(a[[x]])), logical(1))]
    }
    present <- as.character(unlist(lapply(assay_list, function(a) intersect(design_samples, colnames(a)))))
    valued <- as.character(unlist(lapply(assay_list, holds)))
    removed <- setdiff(present, valued)
    if (length(removed) && !length(setdiff(present, removed))) {
        omicsCorrelationRefuseEmpty(length(unique(present)), computed, threshold)
    }
    # A removed sample that did not fail in every assay it has a column in (it was empty somewhere, or untested): the notice says
    # why it left (KIT-255, I03); one that failed everywhere is the base's removal and records nothing.
    failed_everywhere <- vapply(removed, function(s) {
        in_assays <- names(assay_list)[vapply(assay_list, function(a) s %in% colnames(a), logical(1))]
        all(vapply(in_assays, function(a) s %in% names(excluded[[a]]), logical(1)))
    }, logical(1))
    no_value <- removed[!failed_everywhere]
    for (assay_name in names(excluded)) {
        best <- excluded[[assay_name]]
        if (any(names(best) %in% removed)) {
            message(sprintf("  Removing %d samples below correlation threshold: %s", sum(names(best) %in% removed),
                paste(names(best)[names(best) %in% removed], collapse = ", ")))
        }
        kept <- best[!(names(best) %in% removed)]
        if (length(kept)) {
            message(sprintf("  Setting %d sample(s) missing in assay %s (below the correlation threshold): %s", length(kept),
                assay_name, paste(names(kept), collapse = ", ")))
        }
    }
    if (length(removed)) {
        assay_list <- lapply(assay_list, function(a) if (any(removed %in% colnames(a))) a[, setdiff(colnames(a), removed), drop = FALSE] else a)
        design_matrix <- design_matrix |>
            dplyr::filter(!(!!rlang::sym(sample_id_col_name) %in% removed))
        message(sprintf("Total samples removed across all assays: %d", length(removed)))
    }
    methods::slot(theObject, slot) <- assay_list
    # Kept only where there is one, so that a filter that empties no group leaves the object as before. Found here, on the
    # compute side, because the page's process reads no assay table on the worker route.
    theObject@args$correlation_blanked <- omicsCorrelationBlankedGroups(theObject, assays_before, assay_list)
    theObject@design_matrix <- design_matrix
    stays <- Filter(length, lapply(excluded, function(best) best[!(names(best) %in% removed)]))
    if (length(stays)) {
        # Place 2: the uncorrected copy the new RUV design's differential analysis tests (`args$ruv_uncorrected_assays`).
        copy <- theObject@args$ruv_uncorrected_assays
        if (!is.null(copy)) {
            for (assay in names(stays)) for (s in names(stays[[assay]])) {
                if (!is.null(copy[[assay]]) && s %in% names(copy[[assay]])) copy[[assay]][[s]] <- NA_real_
            }
            theObject@args$ruv_uncorrected_assays <- copy
        }
    }
    if (length(stays) || length(no_value)) {
        kept_samples <- unique(unlist(lapply(stays, names), use.names = FALSE))
        # Where each sample set missing stays: the assays where it reached the threshold, and those where it holds values
        # but was not tested (no table, or no pair that counted).
        elsewhere <- stats::setNames(lapply(kept_samples, function(s) list(
            reached = names(assay_list)[vapply(names(assay_list), function(a) s %in% reached[[a]], logical(1))],
            untested = names(assay_list)[vapply(names(assay_list), function(a) {
                s %in% holds(assay_list[[a]]) && !(s %in% reached[[a]]) && !(s %in% names(excluded[[a]]))
            }, logical(1))])), kept_samples)
        # The groups left without any value in an assay by this press: their comparisons cannot be tested there.
        group_column <- theObject@group_id
        not_tested <- list()
        if (is.character(group_column) && length(group_column) == 1L && group_column %in% names(design_matrix)) {
            sid <- as.character(design_matrix[[sample_id_col_name]])
            groups <- as.character(design_matrix[[group_column]])
            for (assay in names(stays)) {
                touched <- unique(groups[sid %in% names(stays[[assay]]) & !is.na(groups)])
                blank <- vapply(touched, function(g) {
                    members <- intersect(sid[!is.na(groups) & groups == g], colnames(assay_list[[assay]]))
                    length(members) > 0L && !any(vapply(members, function(m) any(is.finite(assay_list[[assay]][[m]])), logical(1)))
                }, logical(1))
                if (any(blank)) not_tested[[assay]] <- names(blank)[blank]
            }
        }
        theObject@args <- omicsCorrelationExclusionRecord(theObject@args, stays, threshold, elsewhere, not_tested, no_value)
    }
    theObject
}

#' Merge what a press set missing into the object's exclusion record (KIT-255): per assay, each entry keeping its own
#' threshold (`threshold` is one number while every entry shares it, else a list by assay of named thresholds); the
#' samples' `elsewhere` is the newest, the `not_tested` groups and the `no_value` samples are unions.
#' @noRd
omicsCorrelationExclusionRecord <- function(args, excluded, threshold, elsewhere = list(), not_tested = list(), no_value = character()) {
    old <- args$correlation_exclusions
    per_entry <- function(record) if (is.list(record$threshold)) record$threshold else
        lapply(record$excluded, function(best) stats::setNames(rep(record$threshold, length(best)), names(best)))
    merged <- old$excluded %||% list()
    thresholds <- if (is.null(old)) list() else per_entry(old)
    for (assay in names(excluded)) {
        merged[[assay]] <- c(merged[[assay]][setdiff(names(merged[[assay]]), names(excluded[[assay]]))], excluded[[assay]])
        thresholds[[assay]] <- c(thresholds[[assay]][setdiff(names(thresholds[[assay]]), names(excluded[[assay]]))],
            stats::setNames(rep(threshold, length(excluded[[assay]])), names(excluded[[assay]])))
    }
    same <- length(unique(unlist(thresholds))) <= 1L
    record <- list(threshold = if (!length(thresholds)) threshold else if (same) unlist(thresholds, use.names = FALSE)[[1L]] else thresholds,
        excluded = merged)
    record$elsewhere <- utils::modifyList(old$elsewhere %||% list(), elsewhere)
    for (assay in names(not_tested)) old$not_tested[[assay]] <- union(old$not_tested[[assay]], not_tested[[assay]])
    if (length(old$not_tested)) record$not_tested <- old$not_tested
    if (length(c(old$no_value, no_value))) record$no_value <- union(old$no_value, no_value)
    if (!length(record$elsewhere)) record$elsewhere <- NULL
    args$correlation_exclusions <- record
    args
}

#' The threshold an exclusion record holds for one sample in one assay (KIT-255): the record's single `threshold`, or the
#' entry's own when two presses used different thresholds.
#' @noRd
omicsCorrelationExclusionThreshold <- function(record, assay, sample) {
    threshold <- record$threshold
    if (is.list(threshold)) threshold <- threshold[[assay]][[sample]]
    threshold
}

#' How a best correlation is put in words (KIT-255; DRAFT wording for the owner, VAL-41).
#' @noRd
omicsCorrelationBestText <- function(best) {
    if (is.na(best)) "no correlation with a replicate could be computed there" else
        sprintf("its best correlation with a replicate there is %s", format(round(best, 3)))
}

#' Where a sample set missing stays, in words (KIT-255, I02): only the assays where it reached the threshold, and those where it
#' was not tested; an assay where it was also set missing is not named.
#' @noRd
omicsCorrelationStayParts <- function(record, sample) {
    elsewhere <- record$elsewhere[[sample]]
    c(if (length(elsewhere$reached)) sprintf("%s (it reached the threshold there)", paste(elsewhere$reached, collapse = ", ")),
        if (length(elsewhere$untested)) sprintf("%s (it was not tested there)", paste(elsewhere$untested, collapse = ", ")))
}

#' The notice for what a correlation press did beyond a plain removal (KIT-255; DRAFT wording): per assay the samples set
#' missing, the groups whose comparisons cannot be tested, the samples removed because no assay kept a value for them, and
#' once the note on the per-group minimum. Read from the state's `correlation_exclusions`.
#' @param record `args$correlation_exclusions`, or NULL.
#' @param assay_names Unused (kept for callers); the assays a sample stays in are those the record names.
#' @return A character vector (empty when there is nothing to say).
#' @noRd
omicsCorrelationExclusionNotice <- function(record, assay_names = character()) {
    if (is.null(record)) return(character())
    lines <- vapply(names(record$excluded), function(assay) {
        best <- record$excluded[[assay]]
        threshold <- paste(format(unique(vapply(names(best), function(s) omicsCorrelationExclusionThreshold(record, assay, s), numeric(1)))),
            collapse = " or ")
        if (length(best) == 1L) {
            parts <- omicsCorrelationStayParts(record, names(best))
            stays <- if (length(parts)) sprintf("It stays in the analysis of %s, and is not removed from the study.",
                paste(parts, collapse = " and ")) else "It is not removed from the study."
            sprintf("Correlation filter: in assay %s, sample %s did not reach the threshold of %s (%s). Its values in %s are set to missing. %s",
                assay, names(best), threshold, omicsCorrelationBestText(best[[1L]]), assay, stays)
        } else {
            stays <- vapply(names(best), function(s) {
                parts <- omicsCorrelationStayParts(record, s)
                if (length(parts)) sprintf("%s in %s", s, paste(parts, collapse = " and in ")) else NA_character_
            }, character(1))
            stays <- stays[!is.na(stays)]
            sprintf("Correlation filter: in assay %s, samples %s did not reach the threshold of %s. Their values in %s are set to missing. They are not removed from the study.%s",
                assay, paste(sprintf("%s (%s)", names(best), vapply(best, function(b) sub("^its ", "", omicsCorrelationBestText(b)), "")),
                    collapse = ", "), threshold, assay,
                if (length(stays)) paste0(" They stay in the analysis of: ", paste(stays, collapse = "; "), ".") else "")
        }
    }, character(1))
    blank <- vapply(names(record$not_tested), function(assay) {
        groups <- record$not_tested[[assay]]
        sprintf("In assay %s, no sample of %s %s has a value left, so comparisons with %s are not tested in %s.", assay,
            if (length(groups) == 1L) "group" else "groups", paste(groups, collapse = ", "),
            if (length(groups) == 1L) "that group" else "those groups", assay)
    }, character(1))
    removed <- if (length(record$no_value)) sprintf("%s had no remaining value in any assay and %s removed from the study.",
        if (length(record$no_value) == 1L) paste("Sample", record$no_value) else paste("Samples", paste(record$no_value, collapse = ", ")),
        if (length(record$no_value) == 1L) "was" else "were")
    c(unname(lines), unname(blank), removed, if (length(record$excluded)) sprintf(paste("Features in %s that met your minimum number of values per group before this step may now have fewer",
        "values in one group. The differential analysis tests each feature on the values that remain; a feature with no remaining",
        "values is not tested."), paste(names(record$excluded), collapse = ", ")))
}

#' The tab summary's lines for the samples set missing and the groups not tested (KIT-255; DRAFT wording), or NULL.
#' @noRd
omicsCorrelationExclusionSummaryLine <- function(record) {
    if (is.null(record) || (!length(record$excluded) && !length(record$not_tested))) return(NULL)
    entries <- unlist(lapply(names(record$excluded), function(assay) {
        best <- record$excluded[[assay]]
        vapply(names(best), function(s) sprintf("%s in %s (best correlation with a replicate %s; threshold %s)", s, assay,
            if (is.na(best[[s]])) "not computable" else format(round(best[[s]], 3)), format(omicsCorrelationExclusionThreshold(record, assay, s))), "")
    }), use.names = FALSE)
    blank <- unlist(lapply(names(record$not_tested), function(assay) sprintf("group %s in %s", paste(record$not_tested[[assay]], collapse = ", "), assay)),
        use.names = FALSE)
    paste(c(if (length(entries)) sprintf("Set missing in some assays only: %s.", paste(entries, collapse = "; ")),
        if (length(blank)) sprintf("Comparisons not tested (no sample of the group has a value): %s.", paste(blank, collapse = "; "))),
        collapse = "\n  ")
}

#' The saved study parameters' block for the samples set missing (KIT-255; DRAFT wording), in the "* key:" form KIT-235's
#' parser reads; empty when there are none.
#' @noRd
omicsCorrelationExclusionStudyLines <- function(record) {
    if (is.null(record) || (!length(record$excluded) && !length(record$not_tested))) return(character())
    thresholds <- unique(unlist(lapply(names(record$excluded), function(assay) vapply(names(record$excluded[[assay]]),
        function(s) omicsCorrelationExclusionThreshold(record, assay, s), numeric(1)))))
    c("Correlation Filter:", "-------------------",
        if (length(record$excluded)) c(sprintf("* Samples set missing per assay (threshold %s):", paste(format(thresholds), collapse = " or ")),
            unlist(lapply(names(record$excluded), function(assay) {
                best <- record$excluded[[assay]]
                sprintf("    - %s: %s", assay, paste(sprintf("%s (best correlation with a replicate %s)", names(best),
                    ifelse(is.na(best), "not computable", format(round(best, 3)))), collapse = ", "))
            }))),
        if (length(record$not_tested)) c("* Comparisons not tested (no sample of the group has a value there):",
            sprintf("    - %s: group %s", names(record$not_tested), vapply(record$not_tested, paste, "", collapse = ", "))), "")
}

#' Differential abundance (whole matrix, product only): the omic's DA kernel once over every contrast and assay, its
#' long tables saved per assay and combined, the kernel's list (less the object) saved as the display product. The
#' GUI never builds the S4 result class; the manifest (`<prefix>.da_results.v1`) is the step's output.
#' @noRd
omicsDaOperation <- function(binding) {
    # The declared names are the DA names every route's record and report overlay read (`formula`, `qvalue`, `lfc`,
    # the proteomics `DA-contrast-output`'s); the kernel receives them under its own argument names.
    long_table <- binding$long_table
    newOmicsOperation(binding, paste0(binding$prefix, "_da_output"), "whole_matrix",
        parameters = c("formula", "qvalue", "lfc", "contrasts", if (isTRUE(binding$significance_choice)) "significance_method"),
        product_type = paste0(binding$prefix, "-da-references"), output_class = NULL,
        fixed = list(eBayes_trend = TRUE, eBayes_robust = TRUE),
        kernel = function(object, parameters, store) {
            fitted_args <- object@args
            result <- binding$run_da(object, parameters)
            labels_record <- omicsDesignLabelsRecord(object@design_matrix, parameters$formula)
            object <- NULL
            annotation <- omicsDaAnnotationColumn(result)
            result$theObject <- NULL
            accepted <- list(schema = paste0(binding$prefix, ".da_references.v1"), source = store$source, tables = list(),
                results = list(), products = list(), qvalue_warnings = result$qvalue_warnings)
            if (is.data.frame(result[[long_table]])) accepted$tables[[long_table]] <- store$table(as.data.frame(result[[long_table]]))
            for (assay in names(result$per_assay_results)) {
                table <- result$per_assay_results[[assay]]
                accepted$results[[assay]] <- list(assay = assay,
                    tables = if (is.data.frame(table)) stats::setNames(list(store$table(as.data.frame(table))), long_table) else list(),
                    rows = if (is.data.frame(table)) nrow(table) else 0L,
                    significant_counts = result$significant_counts[[assay]])
            }
            accepted$products$da_results <- store$product(result, "da_results", paste0(binding$prefix, "-da-results"))
            accepted$rows <- if (is.data.frame(result[[long_table]])) nrow(result[[long_table]]) else 0L
            accepted$columns <- names(result[[long_table]])
            # G3-28: the column the labels come from; where it holds lipid classes the labels are the identifiers.
            accepted$annotation_column <- annotation
            # KIT-128: the assays the kernel could not compute, as it names them.
            if (length(result$failed_assays)) accepted$failed_assays <- result$failed_assays
            # KIT-201 (D3): the TREAT moderation the DA ran under (the replay rule marker).
            accepted$model <- c(list(model = "limma", formula_used = omicsDaFittedFormula(parameters$formula, fitted_args), eBayes_trend = TRUE,
                eBayes_robust = TRUE, treat_applied = isTRUE(parameters$lfc > 0)), workflowTreatModerationRecord(),
                labels_record,
                omicsDaBlockRecord(list(list(
                    block_reason = lapply(result$contrasts_results, function(entry) entry$fit.eb$block_reason),
                    uses_duplicate_correlation = lapply(result$contrasts_results, function(entry) entry$fit.eb$uses_duplicate_correlation),
                    replicate_averaging = lapply(result$contrasts_results, function(entry) {
                        record <- entry$fit.eb$replicate_averaging
                        if (!is.null(record)) replicateAveragingPublic(record)
                    })))))
            accepted
        })
}

#' The model formula the lipid and metabolite test fits, and the description of the record's `model$formula_used`: the
#' formula as typed, and the batch where the state's RUV declaration carries it (a batch design, or an earlier approach
#' with a declared batch), named once. It does not name the RUV factors: those of a state that has them are in the fitted
#' model too; the record's RUV step holds their number, and this formula does not list them.
#' @param formula The typed formula. @param args The tested state's `args`.
#' @noRd
omicsDaFittedFormula <- function(formula, args) {
    batch <- args$ruvFactorsDeclaration$ruv_batch_column %||% args$ruvBatchDeclaration$ruv_batch_column
    if (is.null(batch)) formula else protRuvBatchFormula(formula, batch)
}

#' The DA model record's replicate fields (KIT-128), as the proteomics record names them: `block_reason` (the rule's
#' reason; the distinct ones joined when assays differ) and `uses_duplicate_correlation` (whether any assay was fitted
#' with the biological unit as block).
#' @param models Lists with `block_reason` and `uses_duplicate_correlation` per assay (a contrast's, or the kernel's).
#' @return The two fields, or an empty list when no fit recorded a reason (a transcriptomics fit, a fit saved earlier).
#' @noRd
omicsDaBlockRecord <- function(models) {
    reasons <- unique(as.character(unlist(lapply(models, `[[`, "block_reason"))))
    if (!length(reasons)) return(list())
    # KIT-434 (B1): the replicate decision per assay (the first record of an assay, as the contrasts share one fit per assay)
    averaging <- list()
    for (model in models) for (assay in names(model$replicate_averaging)) {
        if (is.null(averaging[[assay]]) && length(model$replicate_averaging[[assay]])) averaging[[assay]] <- model$replicate_averaging[[assay]]
    }
    c(list(block_reason = paste(reasons, collapse = "; "),
        uses_duplicate_correlation = any(as.logical(unlist(lapply(models, `[[`, "uses_duplicate_correlation"))))),
        if (length(averaging)) list(replicate_averaging = averaging), workflowReplicateAveragingRuleField(),
        # VAL-1262: named only when a fit left features out of the estimate
        if (length(daReplicateLeftOutCounts(averaging))) list(replicate_estimate_rule = workflowReplicateEstimateRule(averaging)))
}

#' Identify one assay's uncontrasted limma fit (KIT-076): the values in order, the design and formula, the software.
#' New code: the proteomics `newWorkflowDiaBaseFitIdentity` hashes protein-only inputs.
#' @param data Feature-by-sample matrix.
#' @param design Design table of the run.
#' @param formula_string The model formula.
#' @param assay The assay's name.
#' @param software Installed software identity.
#' @param block The fit's block (KIT-128): the biological unit per sample when the design has technical replicates, else
#'   NULL, which leaves the identity as it was. A fit saved before KIT-128 on such a design is therefore not a hit.
#' @return The store's scientific identity.
#' @noRd
newWorkflowOmicsDaFitIdentity <- function(data, design, formula_string, assay, software, block = NULL, ruv = NULL, test = NULL) {
    newSavedWorkflowScientificIdentity(
        digest::digest(list(values = data, feature_order = rownames(data), sample_order = colnames(data)), algo = "sha256"),
        digest::digest(c(list(formula = formula_string, design = design), if (!is.null(block)) list(block = block)), algo = "sha256"),
        # KIT-129 integration item 1: a fit of a new RUV design names its method (NULL leaves today's identity as it was).
        # KIT-407 (F407-02): a fit of a test other than the default names it (NULL leaves every identity as it was).
        digest::digest(c(list(layer = "omics_da_base_fit"), if (!is.null(ruv)) list(ruv = ruv), if (!is.null(test)) list(test = test)),
            algo = "sha256"),
        digest::digest(list(assay = assay), algo = "sha256"), software)
}

#' One assay's fit for the contrast operations (KIT-076): the saved `da_fit` when the identity has one, else the fit half
#' of the omic's kernel, saved once. A fit failure is returned as its message (KIT-128; before, the assay was dropped
#' silently) and the caller records it under the contrast's `errors`; ids the store's envelope refuses keep the fit
#' unsaved.
#' @param ruv,fitFn KIT-129 integration item 1: the DA method of a new RUV design, named in the fit's identity (NULL:
#'   today's identity), and the fit half (the binding's by default).
#' @param test KIT-407: the transcriptomics test when it is not the default, named in the fit's identity (NULL: today's
#'   identity, so that the saved fit of the default test is reused as it was).
#' @param group_id,technical_replicate_id The object's declared columns (KIT-128), handed to the fit half; the default
#'   NULL keeps the fit and its identity as they were.
#' @return `list(fit, reference)`, or `list(error)` when the fit failed.
#' @noRd
omicsDaAssayFit <- function(binding, store, data, design, formula_string, sample_id, assay, group_id = NULL,
                            technical_replicate_id = NULL, ruv = NULL, fitFn = binding$da_fit, test = NULL) {
    manager <- store$manager
    # KIT-128: the block of the samples the fit reads, by the rule the fit half applies; only a technical one is in the
    # identity.
    block <- if (!is.null(technical_replicate_id) && sample_id %in% names(design)) {
        replicate <- resolveProtTechnicalReplicateBlock(as.data.frame(design)[design[[sample_id]] %in% colnames(data), , drop = FALSE],
            group_id, technical_replicate_id)
        if (isTRUE(replicate$technical)) replicate$block
    }
    # KIT-434 (F434-08): the replicate-averaging rule is named in the identity of a fit with a technical block, so a fit made
    # under the earlier rule is never served for the current one; a design without a block keeps its identity.
    # VAL-1262: and the rule of the features entering the estimate, only where it leaves some of these data out. A design
    # the model matrix cannot be made from adds nothing here; the fit below reports it.
    if (!is.null(block)) ruv <- paste(c(ruv, workflowReplicateAveragingToken(), tryCatch({
        rows <- as.data.frame(asOmicsDesignLabels(design))
        rownames(rows) <- rows[[sample_id]]
        model <- stats::model.matrix(stats::as.formula(formula_string),
            stats::model.frame(stats::as.formula(formula_string), rows))
        common <- intersect(colnames(data), rownames(model))
        workflowReplicateEstimateToken(data[, common, drop = FALSE], model[common, , drop = FALSE])
    }, error = function(e) NULL)), collapse = ":")
    identity <- newWorkflowOmicsDaFitIdentity(data, design, formula_string, assay, manager$.context$software, block = block, ruv = ruv,
        test = test)
    factors <- list(route = binding$prefix, layer = "base_fit")
    hit <- resolveSavedWorkflowEntity(manager$.context$store, "da_fit", identity, factors = factors)
    if (identical(hit$status, "hit")) return(list(fit = hit$value$fit, reference = hit$reference))
    failure <- NULL
    fit <- tryCatch(fitFn(data, design, formula_string, sample_id, group_id = group_id,
        technical_replicate_id = technical_replicate_id), error = function(e) {
        cat(sprintf("[ERROR] Processing assay %s: %s\n", assay, e$message))
        logger::log_error(sprintf("   ERROR processing assay %s: %s", assay, e$message))
        failure <<- conditionMessage(e)
        NULL
    })
    if (!is.null(failure)) return(list(error = failure))
    # KIT-407: the Wilcoxon rank-sum test's fit (a plain list of its own class, about 2.5 s to compute) is not saved; any other
    # fit that is not an `MArrayLM` or a `DGEGLM` is saved, or refused by the envelope, as it was.
    if (inherits(fit, "multischolar_rank_fit")) return(list(fit = fit, reference = NULL))
    features <- rownames(fit$coefficients)
    if (anyDuplicated(features) || anyNA(features) || !all(nzchar(features))) return(list(fit = fit, reference = NULL))
    reference <- saveWorkflowConsumerEntity(manager$.context$store,
        newSavedWorkflowDaFit(fit, features, rownames(fit$design), colnames(fit$design)),
        basename(tempfile(paste0(binding$prefix, "-da-fit-"))), identity, "da_fit", factors = factors)
    rootWorkflowProduct(manager, reference, list(store$source))
    list(fit = fit, reference = reference)
}

#' A comparison that is not tested at all, in every assay's errors and the model record.
#' @noRd
omicsDaRefuseContrast <- function(accepted, assays, parameters, reason) {
    refused <- list(list(contrast = parameters$contrast, comparison = parameters$friendly_name, reason = reason))
    accepted$errors <- stats::setNames(rep(list(daNotEstimableLines(refused)), length(assays)), assays)
    accepted$model$not_estimable <- lapply(refused, `[`, c("comparison", "reason"))
    accepted
}

#' A comparison one assay's fit cannot estimate, in the contrast's errors and the model record.
#' @noRd
omicsDaRefuseAssay <- function(accepted, assay, refused, whole) {
    refused <- daAssayNotEstimable(refused, whole, assay)
    accepted$errors[[assay]] <- daNotEstimableLines(refused)
    accepted$model$not_estimable <- unique(c(accepted$model$not_estimable, refused))
    accepted
}

#' Differential abundance for one contrast (KIT-076; whole matrix, product only): per assay the saved fit, the contrast
#' half of the omic's kernel, the orchestrator's table. A failure of this contrast on an assay is recorded under
#' `errors` and costs nothing else; store errors are not caught. The product keeps what the module's list is rebuilt
#' from (`readWorkflowOmicsDaResults`). KIT-095: the fixed settings and the design the kernel halves read are the
#' binding's (`da_fixed`, `da_design`); lipid and metab keep the limma settings and the object's design.
#' @param ruv_design KIT-129 integration item 1. `"legacy"` (the default): today's declaration, unchanged. `"declared"`:
#'   `omicsDaContrastDeclaredOperation` (lipidomics and metabolomics).
#' @noRd
omicsDaContrastOperation <- function(binding, ruv_design = c("legacy", "declared")) {
    if (identical(match.arg(ruv_design), "declared")) return(omicsDaContrastDeclaredOperation(binding))
    long_table <- binding$long_table
    da_design <- binding$da_design %||% function(object) object@design_matrix
    newOmicsOperation(binding, paste0(binding$prefix, "_da_contrast"), "whole_matrix",
        parameters = c("formula", "qvalue", "lfc", "contrast", "friendly_name",
            if (isTRUE(binding$significance_choice)) "significance_method", if (isTRUE(binding$test_choice)) "da_test"),
        product_type = paste0(binding$prefix, "-da-contrast-references"), output_class = NULL,
        fixed = binding$da_fixed %||% list(eBayes_trend = TRUE, eBayes_robust = TRUE),
        kernel = function(object, parameters, store) {
            # KIT-407 (VAL-925): the test of an omic that offers the choice; NULL for the default (the fit and its identity as they were).
            da_test <- if (isTRUE(binding$test_choice) && !identical(daTestMethod(parameters$da_test), daTestMethods()[[1L]])) daTestMethod(parameters$da_test)
            da_fit_fn <- if (is.null(da_test)) binding$da_fit else function(...) binding$da_fit(..., da_test = da_test)
            contrast <- parameters$contrast
            accepted <- list(schema = paste0(binding$prefix, ".da_contrast_reference.v1"), source = store$source,
                contrast = contrast, comparison = parameters$friendly_name, assays = list(), errors = list(),
                qvalue_warnings = list(), products = list())
            # VAL-1253: the model reads the object without its pooled and QC samples. A binding whose fit normalises
            # (`da_fit_takes_pooled`) is given every sample and takes them out itself, after normalisation.
            left_out <- omicsExcludedRuns(object@design_matrix, object@sample_id)
            fit_source <- if (isTRUE(binding$da_fit_takes_pooled) && length(left_out)) object
            all_samples <- object@design_matrix
            object <- omicsModelObject(object)
            if (length(left_out)) accepted$model$pooled_left_out <- left_out
            assays <- methods::slot(object, binding$data_slot)
            design <- da_design(object)
            no_samples <- daExcludedGroupReason(contrast, all_samples, object@group_id)
            if (!is.null(no_samples)) return(omicsDaRefuseContrast(accepted, names(assays), parameters, no_samples))
            preflight <- tryCatch({
                binding$da_preflight(object, data.frame(contrasts = contrast, friendly_names = parameters$friendly_name,
                    stringsAsFactors = FALSE), parameters$formula)
                NULL
            }, error = function(e) omicsDaPlainGroupErrors(conditionMessage(e), object@design_matrix, object@group_id,
                data.frame(contrasts = contrast)))
            if (!is.null(preflight)) {
                accepted$errors <- stats::setNames(rep(list(preflight), length(assays)), names(assays))
                return(accepted)
            }
            # VAL-1258: a comparison the model cannot estimate is not tested; it is named with the reason, assay by assay
            batch_column <- object@args$ruvBatchDeclaration$ruv_batch_column
            whole <- daSplitEstimableDesign(design, parameters$formula, contrast, batch_column,
                parameters$friendly_name)$not_estimable
            products <- list()
            for (assay in names(assays)) {
                input <- binding$da_assay_input(assays[[assay]], assay, design, object@sample_id,
                    methods::slot(object, binding$id_slot), object@annotation_id_column)
                if (is.null(input)) next
                refused <- daSplitEstimableDesign(design, parameters$formula, contrast, batch_column, parameters$friendly_name,
                    samples = colnames(input$expr_matrix), sample_column = object@sample_id)$not_estimable
                if (length(refused)) {
                    accepted <- omicsDaRefuseAssay(accepted, assay, refused, whole)
                    next
                }
                # KIT-309 (F-01; KIT-303, KIT-308): the correction RUV-III-C recorded, applied as `runLipidsDA` and
                # `runMetabolitesDA` apply it: the VAL-492 refusal (outside any tryCatch: a refusal is not a failed assay), the
                # VAL-499 degrees of freedom, the VAL-500 note, and the features RUV-III-C could not correct as rows without values.
                legacy <- omicsLegacyRuvDaAdjustment(object, assay, design, parameters$formula, binding$omic_type)
                expr_matrix <- ruvAddUncorrectedRows(input$expr_matrix, legacy$uncorrected)
                if (legacy$k_recorded > 0L) logger::log_info(paste0("   Assay '", assay, "': ", legacy$note))
                fit_expr <- expr_matrix
                fit_design <- design
                if (!is.null(fit_source)) {
                    fit_design <- da_design(fit_source)
                    fit_expr <- binding$da_assay_input(methods::slot(fit_source, binding$data_slot)[[assay]], assay, fit_design,
                        object@sample_id, methods::slot(object, binding$id_slot), object@annotation_id_column)$expr_matrix
                }
                fit <- omicsDaAssayFit(binding, store, fit_expr, fit_design, parameters$formula, object@sample_id, assay,
                    group_id = object@group_id, technical_replicate_id = object@technical_replicate_id,
                    ruv = if (legacy$k_apply > 0L) sprintf("ruv-df-adjusted-k%d", legacy$k_apply),
                    fitFn = if (legacy$k_apply > 0L) function(...) da_fit_fn(..., ruv_removed_k = legacy$k_apply) else da_fit_fn,
                    test = da_test)
                # KIT-128: a failed fit is named in the errors channel the contrast half uses; the other assays go on.
                if (!is.null(fit$error)) {
                    accepted$errors[[assay]] <- fit$error
                    next
                }
                # KIT-128: which model the assay's fit is (the fit half records it; a trx fit carries none).
                if (!is.null(fit$fit$block_reason)) {
                    accepted$model$block_reason[[assay]] <- fit$fit$block_reason
                    accepted$model$uses_duplicate_correlation[[assay]] <- isTRUE(fit$fit$uses_duplicate_correlation)
                    if (!is.null(fit$fit$replicate_averaging)) accepted$model$replicate_averaging[[assay]] <- replicateAveragingPublic(fit$fit$replicate_averaging) # KIT-434
                }
                # KIT-331 (VAL-810): the residual degrees of freedom of the matrix this assay's fit used (a record only).
                accepted$model$da_residual_df[[assay]] <- omicsDaResidualDfRecord(fit$fit, design, parameters$formula,
                    object@sample_id, object@group_id, object@technical_replicate_id,
                    batch_column = object@args$ruvBatchDeclaration$ruv_batch_column, removed_k = legacy$k_apply)
                outcome <- tryCatch({
                    applied <- binding$da_apply(fit$fit, contrast, if (parameters$lfc > 0) parameters$lfc else NA, TRUE, TRUE)
                    list(applied = applied, table = omicsDaFormatTable(binding, parameters, applied$results[[contrast]], contrast, assay,
                        parameters$friendly_name, input$annotation_info, expr_matrix, design, object@sample_id,
                        object@group_id, parameters$qvalue, parameters$lfc))
                }, error = function(e) {
                    logger::log_error(sprintf("   ERROR in contrast %s, assay %s: %s", contrast, assay, conditionMessage(e)))
                    list(error = conditionMessage(e))
                })
                if (!is.null(outcome$error)) {
                    accepted$errors[[assay]] <- outcome$error
                    next
                }
                table <- as.data.frame(outcome$table)
                accepted$assays[[assay]] <- list(assay = assay, tables = stats::setNames(list(store$table(table)), long_table),
                    rows = nrow(table), fit = fit$reference, significant_counts = binding$da_count(outcome$table))
                if (length(outcome$applied$qvalue_warnings)) accepted$qvalue_warnings[[assay]] <- outcome$applied$qvalue_warnings
                # KIT-309: the record of the adjustment, with every feature not tested after the correction (as `runLipidsDA`)
                if (legacy$k_recorded > 0L) {
                    accepted$model$ruv_df_adjustment[[assay]] <- c(legacy[c("status", "k_apply", "k_recorded", "note", "caveat")],
                        list(not_tested = as.character(outcome$applied$features_without_values),
                            # VAL-531: those of them that had a value before RUV (or were removed by it), not the rows that were empty
                            not_tested_by_ruv = setdiff(as.character(outcome$applied$features_without_values),
                                rownames(input$expr_matrix)[rowSums(is.finite(input$expr_matrix)) == 0L])))
                }
                products[[assay]] <- list(results = outcome$applied$results[[contrast]], table = outcome$table,
                    fit.eb = outcome$applied$fit.eb)
            }
            object <- NULL
            accepted$products$da_contrast <- store$product(list(assays = products), "da_contrast", paste0(binding$prefix, "-da-contrast"))
            accepted$rows <- sum(vapply(accepted$assays, function(entry) entry$rows, integer(1)))
            accepted$columns <- if (length(products)) names(products[[1L]]$table)
            accepted
        })
}

#' What the legacy per-contrast DA takes from the RUV-III-C correction an object recorded (KIT-309, F-01)
#'
#' The decision of `runLipidsDA` / `runMetabolitesDA` for one assay, made in one place for the app's per-contrast route:
#' the recorded k (`args$ruv_correction_applied`, KIT-303), the VAL-492 refusal, the VAL-500 note, and the ids RUV-III-C could
#' not correct (KIT-308). An object without a recorded correction (transcriptomics, no RUV step) gets `k_apply` 0 and no ids.
#' @param object The source object.
#' @param assay The assay's name.
#' @param design The design table the test reads.
#' @param formula_string The test's formula.
#' @param omic The binding's omic type.
#' @return The status of `ruvDaAdjustmentStatus`, with `uncorrected` (the ids).
#' @noRd
omicsLegacyRuvDaAdjustment <- function(object, assay, design, formula_string, omic) {
    args <- object@args
    adjustment <- ruvDaAdjustmentStatus(design, formula_string, ruvRecordedK(args, assay), ruvRecordedGrouping(args, object@group_id),
        object@group_id, object@technical_replicate_id, omic = omic, replicate_structure = ruvRecordedStructure(args))
    adjustment$uncorrected <- ruvRecordedUncorrected(args, assay)
    adjustment
}

#' The DA of a new-design RUV state for one contrast (KIT-129 integration item 1; lipidomics and metabolomics): today's
#' contrast declaration (`omicsDaContrastOperation`), with the method declared as the parameter `ruv_da_method`:
#' per assay the uncorrected values (`args$ruv_uncorrected_assays`) with the assay's W in the model
#' (`applyOmicsRuvFactorsToDaInput`), each comparison's standard error exact (decision M29,
#' `omicsRuvExactContrastsFitFn`), the fit's identity naming the method; an assay without factors is tested as
#' `runLipidsDA` / `runMetabolitesDA` test it with its records (decision M10: the corrected matrix is for display).
#' A separate declaration so that today's kernel is unchanged.
#' @noRd
omicsDaContrastDeclaredOperation <- function(binding) {
    long_table <- binding$long_table
    da_design <- binding$da_design %||% function(object) object@design_matrix
    newOmicsOperation(binding, paste0(binding$prefix, "_da_contrast"), "whole_matrix",
        parameters = c("formula", "qvalue", "lfc", "contrast", "friendly_name", "ruv_da_method",
            if (isTRUE(binding$significance_choice)) "significance_method"),
        product_type = paste0(binding$prefix, "-da-contrast-references"), output_class = NULL,
        fixed = binding$da_fixed %||% list(eBayes_trend = TRUE, eBayes_robust = TRUE),
        kernel = function(object, parameters, store) {
            ruv_factors <- object@args$ruv_factors
            if (!is.list(ruv_factors) || !identical(workflowRuvDaMethodOfArgs(object@args), parameters$ruv_da_method)) {
                cli::cli_abort("the DA of a new RUV design needs a source that declares it, and its method",
                    class = "workflow_execution_invalid", call = NULL)
            }
            contrast <- parameters$contrast
            accepted <- list(schema = paste0(binding$prefix, ".da_contrast_reference.v1"), source = store$source,
                contrast = contrast, comparison = parameters$friendly_name, assays = list(), errors = list(),
                qvalue_warnings = list(), products = list())
            # VAL-1253: the model reads the object without its pooled and QC samples. A binding whose fit normalises
            # (`da_fit_takes_pooled`) is given every sample and takes them out itself, after normalisation.
            left_out <- omicsExcludedRuns(object@design_matrix, object@sample_id)
            all_samples <- object@design_matrix
            object <- omicsModelObject(object)
            if (length(left_out)) accepted$model$pooled_left_out <- left_out
            assays <- methods::slot(object, binding$data_slot)
            design <- da_design(object)
            no_samples <- daExcludedGroupReason(contrast, all_samples, object@group_id)
            if (!is.null(no_samples)) return(omicsDaRefuseContrast(accepted, names(assays), parameters, no_samples))
            preflight <- tryCatch({
                binding$da_preflight(object, data.frame(contrasts = contrast, friendly_names = parameters$friendly_name,
                    stringsAsFactors = FALSE), parameters$formula)
                NULL
            }, error = function(e) omicsDaPlainGroupErrors(conditionMessage(e), object@design_matrix, object@group_id,
                data.frame(contrasts = contrast)))
            if (!is.null(preflight)) {
                accepted$errors <- stats::setNames(rep(list(preflight), length(assays)), names(assays))
                return(accepted)
            }
            # VAL-1258: a comparison the model cannot estimate is not tested; it is named with the reason, assay by assay
            batch_column <- object@args$ruvBatchDeclaration$ruv_batch_column
            whole <- daSplitEstimableDesign(design, parameters$formula, contrast, batch_column,
                parameters$friendly_name)$not_estimable
            products <- list()
            for (assay in names(assays)) {
                tested <- object@args$ruv_uncorrected_assays[[assay]] %||% assays[[assay]]
                input <- binding$da_assay_input(tested, assay, design, object@sample_id,
                    methods::slot(object, binding$id_slot), object@annotation_id_column)
                if (is.null(input)) next
                refused <- daSplitEstimableDesign(design, parameters$formula, contrast, batch_column, parameters$friendly_name,
                    samples = colnames(input$expr_matrix), sample_column = object@sample_id)$not_estimable
                if (length(refused)) {
                    accepted <- omicsDaRefuseAssay(accepted, assay, refused, whole)
                    next
                }
                # KIT-127's DA input: the supplied controls left out, W in the design and the formula (M28's checks).
                ruv_input <- tryCatch(applyOmicsRuvFactorsToDaInput(input$expr_matrix, design, parameters$formula,
                    object@sample_id, ruv_factors[[assay]], assay, object@group_id, object@technical_replicate_id, contrast),
                    error = function(e) list(error = conditionMessage(e)))
                if (!is.null(ruv_input$error)) {
                    accepted$errors[[assay]] <- ruv_input$error
                    next
                }
                # the factors are terms of the model: judged again with them in it
                refused <- daSplitEstimableDesign(ruv_input$design_matrix, ruv_input$formula_string, contrast,
                    ruv_factors[[assay]][["ruv_batch_column", exact = TRUE]], parameters$friendly_name,
                    samples = colnames(ruv_input$expr_matrix), sample_column = object@sample_id)$not_estimable
                if (length(refused)) {
                    accepted <- omicsDaRefuseAssay(accepted, assay, refused, whole)
                    next
                }
                fit <- omicsDaAssayFit(binding, store, ruv_input$expr_matrix, ruv_input$design_matrix, ruv_input$formula_string,
                    object@sample_id, assay, group_id = object@group_id, technical_replicate_id = object@technical_replicate_id,
                    ruv = parameters$ruv_da_method, fitFn = function(...) withOmicsRuvKOnBlockFailure(binding$da_fit(...), ruv_factors[[assay]]))
                # KIT-128: a failed fit is named in the errors channel the contrast half uses; the other assays go on.
                if (!is.null(fit$error)) {
                    accepted$errors[[assay]] <- fit$error
                    next
                }
                # KIT-434 (I434-03): an averaged fit's W and batch gates again on the units (a copy: the stored fit is not changed)
                fit$fit <- gateOmicsAveragedFit(fit$fit, ruv_input$expr_matrix, contrast, ruv_input$formula_string, ruv_factors[[assay]])
                # KIT-128: which model the assay's fit is (the fit half records it; a trx fit carries none).
                if (!is.null(fit$fit$block_reason)) {
                    accepted$model$block_reason[[assay]] <- fit$fit$block_reason
                    accepted$model$uses_duplicate_correlation[[assay]] <- isTRUE(fit$fit$uses_duplicate_correlation)
                    if (!is.null(fit$fit$replicate_averaging)) accepted$model$replicate_averaging[[assay]] <- replicateAveragingPublic(fit$fit$replicate_averaging) # KIT-434
                }
                # KIT-331 (VAL-810): the residual degrees of freedom of the matrix this assay's fit used (a record only).
                accepted$model$da_residual_df[[assay]] <- omicsDaResidualDfRecord(fit$fit, ruv_input$design_matrix,
                    ruv_input$formula_string, object@sample_id, object@group_id, object@technical_replicate_id,
                    batch_column = ruv_factors[[assay]][["ruv_batch_column", exact = TRUE]])
                # Decision M29: an assay with W in the model forms each comparison's standard error exactly; KIT-320: so does an
                # assay whose entry declares the batch alone in the model (`ruv_batch_se`).
                contrasts_fit <- if (is.null(ruv_factors[[assay]]$W) &&
                    !identical(ruv_factors[[assay]][["ruv_batch_se", exact = TRUE]], "exact_per_comparison")) limma::contrasts.fit else omicsRuvExactContrastsFitFn(fit$fit,
                    ruv_input$expr_matrix, ruv_input$design_matrix, object@sample_id, object@group_id, object@technical_replicate_id)
                outcome <- tryCatch({
                    applied <- binding$da_apply(fit$fit, contrast, if (parameters$lfc > 0) parameters$lfc else NA, TRUE, TRUE,
                        contrastsFitFn = contrasts_fit)
                    list(applied = applied, table = omicsDaFormatTable(binding, parameters, applied$results[[contrast]], contrast, assay,
                        parameters$friendly_name, input$annotation_info, ruv_input$expr_matrix, design, object@sample_id,
                        object@group_id, parameters$qvalue, parameters$lfc))
                }, error = function(e) {
                    logger::log_error(sprintf("   ERROR in contrast %s, assay %s: %s", contrast, assay, conditionMessage(e)))
                    list(error = conditionMessage(e))
                })
                if (!is.null(outcome$error)) {
                    accepted$errors[[assay]] <- outcome$error
                    next
                }
                table <- as.data.frame(outcome$table)
                accepted$assays[[assay]] <- list(assay = assay, tables = stats::setNames(list(store$table(table)), long_table),
                    rows = nrow(table), fit = fit$reference, significant_counts = binding$da_count(outcome$table))
                if (length(outcome$applied$qvalue_warnings)) accepted$qvalue_warnings[[assay]] <- outcome$applied$qvalue_warnings
                products[[assay]] <- list(results = outcome$applied$results[[contrast]], table = outcome$table,
                    fit.eb = outcome$applied$fit.eb)
                # KIT-127: what the new design did not test, by assay.
                accepted$ruv_features_not_tested[[assay]] <- ruv_input$not_tested
            }
            accepted$model <- c(accepted$model, list(ruv_da_method = parameters$ruv_da_method, tested_matrix = "uncorrected",
                w_terms = lapply(ruv_factors, function(record) colnames(record$W) %||% character())))
            object <- NULL
            accepted$products$da_contrast <- store$product(list(assays = products), "da_contrast", paste0(binding$prefix, "-da-contrast"))
            accepted$rows <- sum(vapply(accepted$assays, function(entry) entry$rows, integer(1)))
            accepted$columns <- if (length(products)) names(products[[1L]]$table)
            accepted
        })
}

#' The contrast strings and friendly names of a contrasts table, as the orchestrators read them.
#' @noRd
omicsDaContrastNames <- function(contrasts) {
    strings <- if ("contrasts" %in% colnames(contrasts)) {
        as.character(contrasts$contrasts)
    } else if ("contrast_string" %in% colnames(contrasts)) {
        as.character(contrasts$contrast_string)
    } else {
        stop("contrasts_tbl must have a 'contrasts' or 'contrast_string' column")
    }
    list(strings = strings, friendly = if ("friendly_names" %in% colnames(contrasts)) as.character(contrasts$friendly_names) else strings)
}

#' The kernel's list rebuilt from a v2 manifest (KIT-076), in the kernel's order: assay-major, then contrast. The
#' exports, the Glimma pages, the volcanoes, the heatmaps, the selectors and the tables read this list. `fit.eb` here
#' is a coefficient view (one column per contrast): its consumers read the names and the row order; the full
#' per-contrast fit stays in the saved product. `failed_contrasts` names what the run could not compute.
#' @param manifest A `<prefix>.da_results.v2` manifest.
#' @return The list `runLipidsDA` / `runMetabolitesDA` return, without the source object.
#' @noRd
readWorkflowOmicsDaResults <- function(binding, manager, manifest) {
    # A contrast the preflight refused saved no product.
    products <- lapply(manifest$results, function(entry) {
        if (is.null(entry$products$da_contrast)) return(list())
        hydrateSavedWorkflowEntity(manager$.context$store, entry$products$da_contrast)$value$assays
    })
    per_assay <- list()
    contrasts_results <- list()
    warnings <- list()
    for (assay in manifest$assays) {
        present <- Filter(Negate(is.null), lapply(products, `[[`, assay))
        if (!length(present)) next
        per_assay[[assay]] <- dplyr::bind_rows(lapply(present, `[[`, "table"))
        contrasts_results[[assay]] <- list(results = lapply(present, `[[`, "results"),
            fit.eb = list(coefficients = do.call(cbind, lapply(unname(present), function(entry) entry$fit.eb$coefficients))),
            qvalue_warnings = do.call(c, c(list(list()), lapply(unname(manifest$results), function(entry) entry$qvalue_warnings[[assay]]))))
        if (length(contrasts_results[[assay]]$qvalue_warnings)) warnings[[assay]] <- contrasts_results[[assay]]$qvalue_warnings
    }
    failed <- Filter(length, lapply(manifest$results, `[[`, "errors"))
    c(list(contrasts_results = contrasts_results), stats::setNames(list(dplyr::bind_rows(per_assay)), binding$long_table),
        list(per_assay_results = per_assay, significant_counts = lapply(per_assay, binding$da_count), qvalue_warnings = warnings,
            da_q_val_thresh = manifest$parameters$qvalue, treat_lfc_cutoff = manifest$parameters$lfc, failed_contrasts = failed),
        # KIT-325 (VAL-714): what decided significance in the run (omics with the choice only)
        if (!is.null(manifest$parameters$significance_method)) list(da_significance_method = manifest$parameters$significance_method),
        if (!is.null(manifest$annotation_column)) list(annotation_column = manifest$annotation_column),
        # KIT-309 (VAL-531): per assay, the not-tested features RUV could not correct (the tab's second not-tested line)
        omicsDaRuvNotTested(manifest))
}

#' The features each assay's legacy RUV adjustment left untested because RUV could not correct them (KIT-309, VAL-531).
#' @param manifest A `<prefix>.da_results.v2` manifest.
#' @return `list(ruv_not_tested = <ids by assay>)`, or an empty list when no assay recorded any.
#' @noRd
omicsDaRuvNotTested <- function(manifest) {
    ids <- lapply(manifest$model$ruv_df_adjustment, function(record) as.character(record$not_tested_by_ruv))
    ids <- Filter(length, ids)
    if (length(ids)) list(ruv_not_tested = ids) else list()
}

#' What a managed DA tab holds (KIT-082): the kernel's list without its per-sample columns and without the per-assay tables
#' and fits, which only the worker's volcano and export read. Everything the tab shows comes from these rows, unchanged.
#' @param binding The omic's binding.
#' @param results `readWorkflowOmicsDaResults`'s list.
#' @return The list, with `download_columns`: the whole table's column types by name, for the download.
#' @noRd
omicsDaTabResults <- function(binding, results) {
    long <- results[[binding$long_table]]
    keep <- !grepl("^intensity[.]", names(long))
    results$contrasts_results <- results$per_assay_results <- NULL
    results[[binding$long_table]] <- long[, keep, drop = FALSE]
    results$download_columns <- vapply(long, typeof, character(1))
    results
}

#' Write the DA download a product at a time (KIT-082), the same bytes as `write.csv` on the whole table, with one contrast
#' and assay held at once.
#' @param binding The omic's binding.
#' @param manager The session owner.
#' @param manifest The accepted DA manifest.
#' @param columns The whole table's column types by name: `bind_rows` gives every piece of a column one type, and the file's
#'   numbers are written by type.
#' @param file The download's path.
#' @noRd
writeWorkflowOmicsDaDownload <- function(binding, manager, manifest, columns, file) {
    first <- TRUE
    # G1-26: with any q-value fallback in the run every table gets the note column, filled on the affected ones.
    noted <- any(vapply(manifest$results, function(entry) length(unlist(entry$qvalue_warnings)) > 0L, logical(1)))
    if (noted && !"q_value_note" %in% names(columns)) columns <- append(columns, c(q_value_note = "character"), after = match("fdr_qvalue", names(columns), nomatch = length(columns)))
    for (assay in manifest$assays) for (entry in manifest$results) {
        if (is.null(entry$products$da_contrast)) next
        table <- hydrateSavedWorkflowEntity(manager$.context$store, entry$products$da_contrast)$value$assays[[assay]][["table"]]
        if (is.null(table) || !nrow(table)) next
        if (noted) table$q_value_note <- daQvalueNoteRows(table, length(entry$qvalue_warnings[[assay]]) > 0L)
        for (absent in setdiff(names(columns), names(table))) table[[absent]] <- NA
        table <- as.data.frame(table)[, names(columns), drop = FALSE]
        for (column in names(columns)) storage.mode(table[[column]]) <- columns[[column]]
        utils::write.table(table, file, sep = ",", dec = ".", qmethod = "double", row.names = FALSE, col.names = first, append = !first)
        first <- FALSE
    }
    # No rows anywhere: the header, as `write.csv` writes for an empty table.
    if (first) writeLines(paste0('"', gsub('"', '""', names(columns)), '"', collapse = ","), file)
    invisible(file)
}

#' The steps of the lipidomics and metabolomics routes (a binding's `steps`, KIT-094), in registry order.
#' `<prefix>_da_output` is no longer run (KIT-076): it stays registered so v1 records and manifests keep resolving their
#' operation.
#' @param binding The omic's binding.
#' @return The declarations.
#' @noRd
omicsRouteSteps <- function(binding) {
    prefix <- binding$prefix
    list(omicsIntensityFilterOperation(binding), omicsDuplicateResolutionOperation(binding), omicsSampleRemovalOperation(binding),
        omicsStoreOperation(binding, paste0(prefix, "_qc_finalize")), omicsItsdNormalisationOperation(binding),
        omicsLog2Operation(binding), omicsBetweenSampleNormalisationOperation(binding), omicsRuvOperation(binding),
        omicsPearsonPairsOperation(binding), omicsPearsonSelectionOperation(binding),
        omicsStoreOperation(binding, paste0(prefix, "_norm_complete")), omicsStoreOperation(binding, paste0(prefix, "_reset")),
        omicsDaOperation(binding), omicsDaContrastOperation(binding))
}

#' Every declaration of one omic, by name: the binding's own steps (KIT-094).
#' @noRd
omicsWorkflowOperations <- function(binding) {
    declarations <- binding$steps(binding)
    stats::setNames(declarations, vapply(declarations, `[[`, "", "name"))
}

#' The omics bindings the registry and the record read, by omic type.
#' @noRd
omicsDeclarationBindings <- function() {
    list(lipidomics = lipidomicsDeclarationBinding, metabolomics = metabolomicsDeclarationBinding,
        transcriptomics = transcriptomicsDeclarationBinding)
}

#' The bindings' omic types (KIT-094): the session's type allowlists and routes take an omic's from its binding
#' (`toupper` of it is the workflow type).
#' @noRd
omicsWorkflowTypes <- function() vapply(omicsDeclarationBindings(), function(binding) binding$omic_type, character(1))

#' The worker's publication operations of the lipidomics and metabolomics routes (a binding's `publications`, KIT-094):
#' `c(<name after the prefix>, <handler>)` each. KIT-078: what the steps' figures and exports read (the matrix, the
#' composite's rasters), in the worker; they commit nothing. KIT-082: what the tabs read from the whole matrix outside
#' their steps, in the worker too.
#' @noRd
omicsRoutePublications <- list(c("qc_figures", "computeWorkflowOmicsQcFiguresAction"),
    c("ruv_diagnostics", "computeWorkflowOmicsRuvDiagnosticsAction"),
    c("composite_figure", "computeWorkflowOmicsCompositeFigureAction"), c("da_publication", "computeWorkflowOmicsDaPublicationAction"),
    c("da_tab_results", "computeWorkflowOmicsDaTabResultsAction"), c("filtering_metrics", "computeWorkflowOmicsFilteringMetricsAction"),
    c("final_pca", "computeWorkflowOmicsFinalPcaAction"), c("volcano_page", "computeWorkflowOmicsVolcanoPageAction"),
    c("session_export", "computeWorkflowOmicsSessionExportAction"), c("integration_export", "computeWorkflowOmicsIntegrationExportAction"))

#' The RUV step of an analysis loaded from an `.rds`, for the analysis record: the file holds no step history, but its
#' object records the design it was corrected with (`ruvFactorsDeclaration`, `ruv_factors`), which the differential
#' analysis uses. Its outcomes are written as the run's own step writes them.
#' @param binding The omic's binding.
#' @param record The loaded state's record.
#' @param context The owner's context: the record holds `ruv_factors` as a saved reference.
#' @return `list(operation, outcomes)`, or NULL for an object without a declared design.
#' @noRd
omicsLoadedRuvStep <- function(binding, record, context = NULL) {
    args <- record$data$slots$args
    declared <- args$ruvFactorsDeclaration
    if (is.null(declared$ruv_design)) return(NULL)
    factors <- args$ruv_factors %||% list()
    if (isSavedWorkflowReference(factors)) factors <- resolveWorkflowStateValue(context, factors)
    each <- function(name) lapply(factors, `[[`, name)
    saved <- c(declared[intersect(names(declared), c("ruv_design", "ruv_k_rule", "ruv_k_seed", "ruv_replicate_structure",
        "ruv_grouping_variable", "ruv_batch_column"))], list(best_k = declared$k, factors = factors,
        control_count = each("control_count"), ruv_applied = lapply(factors, function(factor) identical(factor$status, "ok")),
        ruv_not_applied_reason = each("reason"), ruv_k_estimate = each("ruv_k_estimate"), k_estimate = each("k_estimate"),
        ruv_control_rule = if (identical(declared$ruv_design, "supplied_controls")) "supplied_list",
        parameters = list(ruv_k = if (identical(declared$ruv_k_rule, "user")) unique(unlist(declared$k)))))
    # The first-pass share and floor each assay's record holds; a record of the earlier rule holds neither.
    for (field in c("ruv_first_pass_control_share", "ruv_first_pass_control_min")) {
        saved[[field]] <- unname(unlist(lapply(factors, function(factor) factor$ruv_first_pass[[field]])))[1L]
    }
    # The supplied list the loaded file holds (`ruv_loaded_control_list`); found is read from each assay's record, and a
    # list that does not hold every control the run took is not the run's and is not shown.
    listed <- args$ruv_loaded_control_list
    taken <- unique(unlist(each("not_tested")))
    if (identical(declared$ruv_design, "supplied_controls") && length(listed) && all(taken %in% listed)) {
        saved$ruv_control_list_sha256 <- trxControlListSha256(listed)
        saved$ruv_control_list_count <- length(listed)
        saved$ruv_control_list_unmatched <- setdiff(listed, c(taken, omicsItsdRemovedIds(args)))
    }
    operation <- paste0(binding$prefix, "_ruv")
    record$data$products <- NULL
    list(operation = operation, outcomes = omicsRouteRecordOutcomes(binding, NULL, operation, record, list(), saved = saved))
}

#' The realised outcomes the record keeps for a lipidomics or metabolomics step (a binding's `record_outcomes`,
#' KIT-094). KIT-031: the RUV step's realised result (k and the control count per assay, their totals) and the
#' internal-standard step's application, in the words the lipid report's RUV and ITSD sentences use. KIT-032: the
#' metabolomics RUV and ITSD steps record the same outcomes under their own operation names.
#' @param binding The omic's binding.
#' @param context The owner's context.
#' @param operation The step's operation, one of the binding's.
#' @param record The state's record.
#' @param outcomes The outcomes every step has.
#' @return `outcomes`, with the step's own.
#' @noRd
omicsRouteRecordOutcomes <- function(binding, context, operation, record, outcomes, saved = NULL) {
    outcomes <- omicsSampleRemovalRecordOutcomes(binding, operation, record, outcomes) # KIT-341
    if (identical(operation, paste0(binding$prefix, "_ruv"))) {
        product <- record$data$products[[paste0(operation, "_science")]]
        saved <- saved %||% if (isSavedWorkflowReference(product)) tryCatch({
            hydrated <- hydrateSavedWorkflowEntity(context$store, product)
            if (is.list(hydrated$value)) hydrated$value else hydrated
        }, error = function(error) NULL)
        k <- unlist(saved$best_k); controls <- unlist(saved$control_count); percentage <- unlist(saved$percentage)
        outcomes$ruv_applied <- TRUE
        outcomes$k <- if (length(k)) sum(k, na.rm = TRUE) else NA_real_
        outcomes$k_per_assay <- as.list(saved$best_k)
        outcomes$negative_control_count <- if (length(controls)) sum(controls, na.rm = TRUE) else NA_integer_
        outcomes$negative_control_count_per_assay <- as.list(saved$control_count)
        outcomes$negative_control_percentage <- if (length(percentage) && !all(is.na(percentage))) mean(percentage, na.rm = TRUE) else NA_real_
        outcomes$negative_control_percentage_per_assay <- as.list(saved$percentage)
        # KIT-190: the sweep's k, the cap and the k used (k_per_assay), the notice, and the per-assay RUV status.
        if (!is.null(saved$k_sweep)) outcomes$k_sweep_per_assay <- as.list(saved$k_sweep)
        if (!is.null(saved$k_cap)) outcomes$k_cap_per_assay <- as.list(saved$k_cap)
        if (!is.null(saved$k_notice)) outcomes$ruv_k_notice_per_assay <- lapply(saved$k_notice, function(x) x %||% "")
        if (!is.null(saved$ruv_status)) outcomes$ruv_status_per_assay <- as.list(saved$ruv_status)
        # KIT-242 Part B: whether legacy RUV was applied per assay, why not, and the samples and features left out (a
        # product made before KIT-242, or replayed under its earlier rule, names none of these and reads as before).
        if (!is.null(saved$ruv_applied) && is.null(saved$ruv_design)) {
            outcomes$ruv_applied <- any(unlist(saved$ruv_applied))
            outcomes$ruv_applied_per_assay <- as.list(saved$ruv_applied)
            outcomes$ruv_not_applied_reason_per_assay <- as.list(saved$ruv_not_applied_reason)
            excluded <- Filter(length, saved$ruv_samples_excluded)
            if (length(excluded)) outcomes$ruv_samples_excluded_per_assay <- excluded
            features <- Filter(length, saved$ruv_features_excluded)
            if (length(features)) outcomes$ruv_features_excluded_per_assay <- features
            if (!is.null(saved$ruv_not_applied_groups)) outcomes$ruv_not_applied_groups_per_assay <- as.list(saved$ruv_not_applied_groups)
        }
        # KIT-129 integration item 3: a new design's product records its design and its k per assay: whether RUV was
        # applied, the rule, the estimate and the seed (today's product names none, and its outcomes are as before).
        if (!is.null(saved$ruv_design)) {
            outcomes$ruv_applied <- any(unlist(saved$ruv_applied))
            outcomes[c("ruv_design", "ruv_k_rule", "ruv_k_seed")] <- list(saved$ruv_design, saved$ruv_k_rule, saved$ruv_k_seed)
            # KIT-129 third pass item 3: the replicate structure and its column (products before it name neither)
            if (!is.null(saved$ruv_replicate_structure)) {
                outcomes[c("ruv_replicate_structure", "ruv_grouping_variable")] <- list(saved$ruv_replicate_structure, saved$ruv_grouping_variable)
            }
            outcomes$ruv_applied_per_assay <- as.list(saved$ruv_applied)
            outcomes$ruv_k_estimate_per_assay <- as.list(saved$ruv_k_estimate)
            outcomes$ruv_not_applied_reason_per_assay <- as.list(saved$ruv_not_applied_reason)
            # KIT-129 fourth pass item 4: the factor-tied-to-groups check per assay (statistic, threshold, outcome).
            for (field in ruvGroupAssociationRecordFields) {
                outcomes[[paste0(field, "_per_assay")]] <- lapply(saved$factors, function(record) record$ruv_group_association[[field]])
            }
            # KIT-129 sixth pass item 4: the new design's fields, one set in every omic; what differs by assay (k, the
            # estimate's permutations, the controls used, the list's found count) per assay.
            listed <- saved$ruv_control_list_count
            outcomes[RUV_DESIGN_RECORD_FIELDS] <- ruvDesignRecordFields(ruv_design = saved$ruv_design,
                ruv_replicate_structure = saved$ruv_replicate_structure, ruv_grouping_variable = saved$ruv_grouping_variable,
                ruv_k_rule = saved$ruv_k_rule, ruv_k_typed = if (identical(saved$ruv_k_rule, "user")) saved$parameters$ruv_k,
                ruv_k_seed = saved$ruv_k_seed, ruv_control_rule = saved$ruv_control_rule %||% switch(saved$ruv_design %||% "",
                    groups_all_features = , technical_replicates = "all_features",
                    first_pass_nulls = if (is.null(saved$ruv_first_pass_control_share)) "first_pass_drop_top_25" else RUV_FIRST_PASS_RULE, NULL),
                ruv_control_list_sha256 = saved$ruv_control_list_sha256, ruv_control_list_count = listed,
                ruv_control_list_found = if (length(listed)) listed - length(saved$ruv_control_list_unmatched),
                ruv_first_pass_rule = if (identical(saved$ruv_design, "first_pass_nulls")) "limma_smallest_pairwise_p",
                ruv_da_method = workflowRuvDaMethodOfArgs(record$data$slots$args), ruv_batch_column = saved$ruv_batch_column,
                ruv_batch_levels = saved$ruv_batch_levels)
            outcomes$ruv_k_per_assay <- as.list(saved$best_k)
            outcomes$ruv_control_count_per_assay <- as.list(saved$control_count)
            outcomes$ruv_k_permutations_per_assay <- lapply(saved$k_estimate, function(estimate) estimate$permutations %||% NA_integer_)
            # KIT-313: the first-pass rule's share and floor as their own fields, and the joint check per assay (this design only).
            if (identical(saved$ruv_design, "first_pass_nulls") && !is.null(saved$ruv_first_pass_control_share)) {
                outcomes[c("ruv_first_pass_control_share", "ruv_first_pass_control_min")] <- list(
                    saved$ruv_first_pass_control_share %||% RUV_FIRST_PASS_EARLIER_SHARE, saved$ruv_first_pass_control_min %||% 0L)
                for (field in ruvDesignCorrelationFieldNames()) {
                    outcomes[[paste0(field, "_per_assay")]] <- lapply(saved$factors, function(factor) factor$ruv_first_pass[[field]])
                }
            }
        }
    }
    if (identical(operation, paste0(binding$prefix, "_itsd_normalisation"))) {
        # KIT-242 (VAL-242 OD-2 (b), OD-3 (d)): applied only when at least one assay was normalised to its standards, per
        # assay with the reason and the count of standards used (0 where none matched), and the samples without standard
        # signal per assay. A state made before KIT-242 carries no per-assay fields; its record reads as it did.
        itsd <- record$data$slots$args$ITSDNormalization
        outcomes$itsd_applied <- if (is.null(itsd$applied_per_assay)) TRUE else isTRUE(itsd$applied)
        if (!is.null(itsd$applied_per_assay)) {
            outcomes$itsd_applied_per_assay <- as.list(itsd$applied_per_assay)
            outcomes$itsd_not_applied_reason_per_assay <- as.list(itsd$not_applied_reason_per_assay %||% list())
            outcomes$itsd_counts_per_assay <- as.list(itsd$itsd_counts_per_assay %||% list())
            outcomes$itsd_samples_without_standard_per_assay <- as.list(itsd$samples_without_standard_per_assay %||% list())
        }
        # KIT-260 (VAL-241; E-2): the rows used per assay, annotation and identifier (OD-2 (b)), and the note where the
        # stored pattern matched names through the alternatives the corrected default removed (OD-3 (a)); read from the
        # step's saved product (its `itsd` element), as the RUV outcomes are. A product saved before KIT-260 names none: the
        # rows are then read from the stored states (AUDIT-KIT-260-impl I02 (a): "read from the state before the ITSD step").
        product <- record$data$products[[paste0(operation, "_science")]]
        saved <- if (isSavedWorkflowReference(product)) tryCatch({
            hydrated <- hydrateSavedWorkflowEntity(context$store, product)
            if (is.list(hydrated$value)) hydrated$value else hydrated
        }, error = function(error) NULL) else NULL
        used <- if (length(saved$itsd$rows_used)) list(itsd_used = saved$itsd$rows_used, itsd_id_column = saved$itsd$id_column,
            itsd_legacy_rows = saved$itsd$legacy_rows) else omicsItsdRowsFromStates(binding, context, record)
        if (length(used$itsd_used)) {
            outcomes$itsd_features_per_assay <- lapply(used$itsd_used, omicsItsdRowWords, id_column = used$itsd_id_column)
        }
        note <- omicsItsdLegacyNote(used$itsd_legacy_rows)
        if (!is.null(note)) outcomes$itsd_note <- note
    }
    if (identical(operation, paste0(binding$prefix, "_between_sample_normalisation"))) {
        # KIT-242 (VAL-242 OD-1 (c)): per assay whether it was normalised and which samples were left out of it (kept empty
        # there), and the samples removed from the design (no value in any assay); a step made under the earlier rule
        # records none of these.
        product <- record$data$products[[paste0(operation, "_science")]]
        saved <- if (isSavedWorkflowReference(product)) tryCatch({
            hydrated <- hydrateSavedWorkflowEntity(context$store, product)
            if (is.list(hydrated$value)) hydrated$value else hydrated
        }, error = function(error) NULL) else NULL
        if (!is.null(saved$per_assay)) {
            outcomes$normalisation_applied_per_assay <- as.list(saved$per_assay$applied)
            outcomes$normalisation_samples_excluded_per_assay <- as.list(saved$per_assay$samples_excluded)
            outcomes$normalisation_samples_removed <- as.character(saved$per_assay$samples_removed)
        }
    }
    outcomes
}

# ---------------------------------------------------------------------------------------------------------------
# The wrappers: the operation on a source, its product on the checkpoint, the commit under the module's state name.
# ---------------------------------------------------------------------------------------------------------------

#' A saved product reused by a later run (a hit) returns the checkpoint of the run that computed it, which names that
#' run's input. The state committed from it was made from this run's input, and from what that was made from, so it names
#' them: otherwise a second, equal run is taken for the first run's table and the analysis, the export and Save refuse it
#' (G2-32, KIT-194's guard). In process and on the worker alike. The tables the computing run was made from are left out
#' unless this run's input was made from them too: a step undone since that run did not make this one.
#' @param manager The owner holding `source`.
#' @param final The product's final checkpoint.
#' @param run What `runSavedOperation` returned.
#' @param source This run's input reference.
#' @return `final` with `source` and its dependencies among its own.
#' @noRd
workflowCheckpointFromSource <- function(manager, final, run, source) {
    own <- c(readWorkflowStateMetadata(manager, source)$data$dependencies, list(source))
    if (identical(run$status, "hit")) {
        kept <- vapply(own, function(reference) as.character(reference$entity_id), "")
        # A state's table is labelled by its state name; an owned value or a product is not.
        final$dependencies <- collectWorkflowNativeReferences(list(Filter(function(reference)
            !isTRUE(grepl("^(lipid|metab|trx)_", reference$identity$parameters)) || reference$entity_id %in% kept,
            final$dependencies), source))
    }
    final$dependencies <- unique(c(final$dependencies, own))
    final
}

#' Run one state-producing omics declaration and commit its checkpoint (KIT-031; KIT-032: both omics).
#' @param manager The session owner (`DIAStateAdapter`).
#' @param declaration The declaration.
#' @param parameters Every declared parameter and any extra the kernel reads.
#' @param state_name,config,description The module's commit.
#' @param source Saved reference of the input state; the head when NULL.
#' @return `list(run, reference, value, object)`: the operation run, the committed state's reference, the kernel's
#'   value, and the committed object only when `hydrate` asks for it (KIT-075: the modules hold the reference and read
#'   per action; the argument stays for the harness's recorders).
#' @noRd
runWorkflowOmicsReferenceOperation <- function(manager, declaration, parameters, state_name, config, description, source = NULL,
    dependencies = list(), hydrate = FALSE) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the step needs the session's state owner", class = "saved_entity_scope")
    withWorkflowStateScope(manager, function() {
        source <- source %||% getWorkflowStateReference(manager)
        run <- runSavedOperation(manager, declaration, source, parameters, dependencies)
        final <- workflowCheckpointFromSource(manager, readWorkflowStateMetadata(manager, run$value$final)$data, run, source)
        final$products[[paste0(declaration$name, "_science")]] <- run$reference
        commitWorkflowReferenceState(manager, state_name, final, config, description, source = source)
        list(run = run, reference = getWorkflowStateReference(manager), value = run$value,
            object = if (hydrate) manager$getState(state_name) else NULL)
    })
}

#' Read an omics state for one action (KIT-075): the binding's components of the state, read in the owner's scope.
#' The caller uses the object within the action and holds only references between actions.
#' @param reference The state's saved reference or name; the head when NULL.
#' @return The transient object, or NULL when the owner has no such state.
#' @noRd
readWorkflowOmicsState <- function(binding, manager, reference = NULL) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort(paste(binding$step_scope, "needs the session's state owner"), class = "saved_entity_scope")
    if (is.character(reference)) reference <- getWorkflowStateReference(manager, reference)
    reference <- reference %||% getWorkflowStateReference(manager)
    if (is.null(reference)) return(NULL)
    withWorkflowStateScope(manager, function() readWorkflowExecutionComponents(manager, reference, fields = binding$fields))
}

#' An omics state's metadata (KIT-075): the stored slots, the assay names and row counts (from the stored tables'
#' shapes) and the design (a sample table), read without any assay table.
#' @param reference The state's saved reference or name; the head when NULL.
#' @return `list(reference, class, slots, assay_names, assay_rows, design_matrix)`, or NULL when the owner has no such
#'   state.
#' @noRd
readWorkflowOmicsMetadata <- function(binding, manager, reference = NULL) {
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    if (is.character(reference)) reference <- getWorkflowStateReference(manager, reference)
    reference <- reference %||% getWorkflowStateReference(manager)
    if (is.null(reference)) return(NULL)
    withWorkflowStateScope(manager, function() {
        spec <- readWorkflowStateMetadata(manager, reference)$data
        assays <- spec$components[[binding$data_slot]]
        list(reference = reference, class = spec$class, slots = spec$slots, assay_names = names(assays),
            assay_rows = vapply(assays, function(table) as.integer(table$metadata$shape[[1L]]), integer(1)),
            design_matrix = materializeWorkflowTable(manager$.context, spec$components$design_matrix))
    })
}

#' An omics state without its matrix (KIT-082): the slots and the design, each assay as its zero-row prototype, with the
#' stored row counts and, when asked, what the QC tabs count from the tables, read a page at a time with nothing whole kept.
#' @param reference The state's saved reference or name; the head when NULL.
#' @param measures Any of `features` (unique ids per assay) and `missing` (percent of cells NA or zero per assay).
#' @return The object, with the attributes `assay_rows`, `feature_counts` and `missing_percent`, or NULL with no such state.
#' @noRd
readWorkflowOmicsShell <- function(binding, manager, reference = NULL, measures = character()) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort(paste(binding$step_scope, "needs the session's state owner"), class = "saved_entity_scope")
    if (is.character(reference)) reference <- getWorkflowStateReference(manager, reference)
    reference <- reference %||% getWorkflowStateReference(manager)
    if (is.null(reference)) return(NULL)
    withWorkflowStateScope(manager, function() {
        shell <- readWorkflowExecutionComponents(manager, reference, fields = binding$design_field)
        tables <- readWorkflowStateMetadata(manager, reference)$data$components[[binding$data_slot]]
        attr(shell, "assay_rows") <- vapply(tables, function(table) as.integer(table$metadata$shape[[1L]]), integer(1))
        id_column <- methods::slot(shell, binding$id_slot)
        if ("features" %in% measures) attr(shell, "feature_counts") <- vapply(omicsVisitAssays(binding, manager, reference, function(assay, scope) {
            if (id_column %in% scope$metadata$columns) length(unique(omicsReadRows(scope, id_column)[[id_column]])) else as.integer(scope$metadata$rows)
        }), identity, integer(1))
        # KIT-214 (E-8): over the design's samples that hold numbers.
        design_samples <- shell@design_matrix[[shell@sample_id]]
        if ("missing" %in% measures) attr(shell, "missing_percent") <- vapply(omicsVisitAssays(binding, manager, reference,
            function(assay, scope) omicsAssayMissingPercent(scope, omicsDesignNumericColumnsOf(
                readSavedWorkflowTablePrototype(scope), design_samples, id_column))), identity, numeric(1))
        shell
    })
}

#' Visit each assay table of a state through a bounded read scope.
#' @param visit `function(assay, scope)`.
#' @return The values, named by assay.
#' @noRd
omicsVisitAssays <- function(binding, manager, reference, visit, assays = NULL) {
    tables <- readWorkflowStateMetadata(manager, reference)$data$components[[binding$data_slot]]
    names_to_read <- if (is.null(assays)) names(tables) else intersect(assays, names(tables))
    stats::setNames(lapply(names_to_read, function(assay) {
        component <- tables[[assay]]
        scope <- newWorkflowTableReadScope(manager$.context$store, component, reader = if (component$metadata$shape[[2L]] > 64L) "duckdb" else "arrow")
        tryCatch(visit(assay, scope), finally = releaseWorkflowTableReadScope(scope))
    }), names_to_read)
}

#' The rows of a table that a filter keeps, read a page at a time: the filter's rows are all that is held.
#' @param keep `function(page)` returning a logical per row; every row when NULL.
#' @noRd
omicsReadRows <- function(scope, columns, keep = NULL) {
    pieces <- list()
    streamWorkflowTableRows(scope, columns, function(page, offset, row_names) {
        rownames(page) <- NULL
        pieces[[length(pieces) + 1L]] <<- if (is.function(keep)) page[keep(page), , drop = FALSE] else page
        invisible(NULL)
    })
    if (!length(pieces)) return(readSavedWorkflowTablePrototype(scope)[columns])
    rows <- do.call(rbind, pieces)
    rownames(rows) <- NULL
    rows
}

#' Percent of the numeric cells that are NA or zero, as the QC tabs' assay statistics count them.
#' @param columns The columns to count (KIT-214: the design's samples that hold numbers); every numeric column when NULL.
#' @noRd
omicsAssayMissingPercent <- function(scope, columns = NULL) {
    if (is.null(columns)) {
        prototype <- readSavedWorkflowTablePrototype(scope)
        columns <- names(prototype)[vapply(prototype, is.numeric, logical(1))]
    }
    if (!length(columns)) return(NA_real_)
    missing <- 0
    if (scope$metadata$rows) streamWorkflowTableRows(scope, columns, function(page, offset, row_names) {
        for (column in columns) missing <<- missing + sum(is.na(page[[column]]) | page[[column]] == 0)
        invisible(NULL)
    })
    round((missing / (scope$metadata$rows * length(columns))) * 100, 1)
}

#' An omics state whose assays hold only the rows a filter keeps (KIT-082), for a kernel that reads those rows only.
#' @param keep `function(page, id_column)` returning a logical per row.
#' @return The object, or NULL with no such state.
#' @noRd
readWorkflowOmicsRows <- function(binding, manager, reference = NULL, keep) {
    shell <- readWorkflowOmicsShell(binding, manager, reference)
    if (is.null(shell)) return(NULL)
    if (is.character(reference)) reference <- getWorkflowStateReference(manager, reference)
    reference <- reference %||% getWorkflowStateReference(manager)
    id_column <- methods::slot(shell, binding$id_slot)
    withWorkflowStateScope(manager, function() {
        methods::slot(shell, binding$data_slot, check = FALSE) <- omicsVisitAssays(binding, manager, reference, function(assay, scope) {
            omicsReadRows(scope, scope$metadata$columns, function(page) keep(page, id_column))
        })
        shell
    })
}

#' An omics state whose assays hold only the id column (KIT-082): duplicate detection and the study parameters read no other.
#' @return The object, or NULL with no such state.
#' @noRd
readWorkflowOmicsIds <- function(binding, manager, reference = NULL) {
    shell <- readWorkflowOmicsShell(binding, manager, reference)
    if (is.null(shell)) return(NULL)
    if (is.character(reference)) reference <- getWorkflowStateReference(manager, reference)
    reference <- reference %||% getWorkflowStateReference(manager)
    id_column <- methods::slot(shell, binding$id_slot)
    withWorkflowStateScope(manager, function() {
        methods::slot(shell, binding$data_slot, check = FALSE) <- omicsVisitAssays(binding, manager, reference, function(assay, scope) {
            if (id_column %in% scope$metadata$columns) return(omicsReadRows(scope, id_column))
            as.data.frame(matrix(nrow = scope$metadata$rows, ncol = 0L))
        })
        shell
    })
}

#' The ITSD candidate tables, built a page at a time by the unchanged builder and sorted as it sorts: its statistics are per
#' row, and a stable sort of stably sorted pages keeps the whole table's order.
#' @param build `function(page)`, the omic's builder.
#' @param reference The state; the head when NULL.
#' @return The tables, named by assay, for the assays the state holds.
#' @noRd
readWorkflowOmicsItsdTables <- function(binding, manager, assays, build, reference = NULL) {
    if (is.character(reference)) reference <- getWorkflowStateReference(manager, reference)
    reference <- reference %||% getWorkflowStateReference(manager)
    withWorkflowStateScope(manager, function() {
        omicsVisitAssays(binding, manager, reference, function(assay, scope) {
            pieces <- list()
            streamWorkflowTableRows(scope, scope$metadata$columns, function(page, offset, row_names) {
                rownames(page) <- NULL
                pieces[[length(pieces) + 1L]] <<- build(page)
                invisible(NULL)
            })
            if (!length(pieces)) return(build(readSavedWorkflowTablePrototype(scope)))
            if (length(pieces) == 1L) return(pieces[[1L]])
            dplyr::arrange(do.call(rbind, pieces), dplyr::desc(.data$is_candidate), .data$cv_percent)
        }, assays)
    })
}

#' The column in which internal standards are searched (owner decision S-5): the annotation column, or the identifier
#' column when there is no annotation column. One rule for the run, the ITSD selection table and the Internal Standards
#' tab.
#' @param columns The assay's columns. @param id_column The identifier column. @param annotation_column The annotation
#'   column named at import, or NA.
#' @noRd
omicsItsdSearchColumn <- function(columns, id_column, annotation_column) {
    named <- is.character(annotation_column) && length(annotation_column) == 1L && !is.na(annotation_column) &&
        nzchar(annotation_column) && annotation_column %in% columns
    if (named) annotation_column else id_column
}

#' FALSE while a record made before S-5 replays (marker `itsd_search`): the annotation column only.
#' @noRd
omicsItsdSearchFallsBack <- function() {
    marker <- workflowReplayRuleMarkers$itsd_search
    !identical(getOption(marker$option), marker$earlier)
}

#' The filtering figures that are saved: all but the "none found" figure, which is shown on the page only (a project without
#' internal standards saves no internal-standard file).
#' @param plot_list The filtering figures by name; `is_intensity` is made whenever a standard was found.
#' @noRd
omicsSavedFilteringPlots <- function(plot_list) {
    if (is.null(plot_list$is_intensity)) plot_list[names(plot_list) != "is_cv"] else plot_list
}

#' What an internal-standard figure says when no step holds any.
#' @noRd
omicsItsdNoneFigure <- function() {
    ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "No internal standards were found,\nso there is nothing to show here.") +
        ggplot2::labs(title = "Internal Standards CV") + ggplot2::theme_void()
}

#' New IDs for repeated internal standards: each name numbered _1, _2 in the order given, skipping an ID already in use.
#' @param names The repeated names, those of one group in order of intensity.
#' @param taken The IDs other rows of the assay have.
#' @noRd
omicsNumberRepeatedIds <- function(names, taken) {
    taken <- as.character(taken)
    ids <- character(length(names))
    for (i in seq_along(names)) {
        number <- 1L
        while (paste0(names[[i]], "_", number) %in% taken) number <- number + 1L
        ids[[i]] <- paste0(names[[i]], "_", number)
        taken <- c(taken, ids[[i]])
    }
    ids
}

#' Where the ID column is the searched one: warn about numbered IDs the internal-standard pattern no longer matches.
#' @noRd
omicsWarnNumberedIdsUnmatched <- function(ids, pattern) {
    lost <- ids[!stringr::str_detect(ids, pattern) %in% TRUE]
    if (length(lost)) warning(sprintf(paste("Numbered internal-standard IDs no longer match the pattern '%s', so later steps",
        "treat these rows as ordinary features: %s"), pattern, paste(lost, collapse = ", ")), call. = FALSE)
    invisible(lost)
}

#' The rows the run would take as internal standards by the import's pattern, or by the ids of a flag column.
#' @noRd
omicsItsdRunRows <- function(table, pattern, id_column, annotation_column, flagged = NULL) {
    if (length(flagged)) return(omicsItsdFlagRows(table, id_column, flagged))
    column <- omicsItsdSearchColumn(names(table), id_column, annotation_column)
    if (!is.character(pattern) || length(pattern) != 1L || is.na(pattern) || !nzchar(pattern) || !column %in% names(table)) {
        return(rep(FALSE, nrow(table)))
    }
    stringr::str_detect(as.character(table[[column]]), pattern) %in% TRUE
}

#' The internal-standard metrics of the filtering figures: of the rows a run would take (the flagged ids, else the pattern
#' in the searched column), with no fallback patterns.
#' @param assay_data One assay's table. @param metrics `function(rows)` calling the metric function on the chosen rows.
#' @inheritParams omicsItsdRunRows
#' @return `is_id`, `mean_intensity`, `cv`; no row when the run would take none.
#' @noRd
omicsItsdFigureMetrics <- function(assay_data, pattern, id_column, annotation_column, flagged, metrics) {
    used <- tryCatch(omicsItsdRunRows(assay_data, pattern, id_column, annotation_column, flagged), error = function(error) {
        logger::log_warn(paste("Internal standards could not be searched for the filtering figure:", conditionMessage(error)))
        FALSE
    })
    if (!any(used)) return(data.frame(is_id = character(), mean_intensity = numeric(), cv = numeric()))
    metrics(assay_data[used, , drop = FALSE])
}

#' Per assay, the number of internal standards a run from `reference` would use (S-5): the ticked rows when any are
#' ticked, else the rule above. No assay is kept whole.
#' @param selected The ticked feature ids per assay (`omicsManualItsdFeatureIds`), or NULL.
#' @noRd
omicsItsdCountBeforeRun <- function(binding, manager, reference, selected) {
    reference <- reference %||% getWorkflowStateReference(manager)
    shell <- readWorkflowOmicsShell(binding, manager, reference)
    if (length(selected)) {
        assays <- names(methods::slot(shell, binding$data_slot))
        return(vapply(stats::setNames(assays, assays), function(assay) length(selected[[assay]]), integer(1)))
    }
    pattern <- shell@internal_standard_regex
    annotation <- shell@annotation_id_column
    flagged <- omicsItsdFlaggedIds(shell)
    every <- unlist(flagged, use.names = FALSE)
    rows <- methods::slot(readWorkflowOmicsRows(binding, manager, reference, function(page, id_column) {
        omicsItsdRunRows(page, pattern, id_column, annotation) | omicsItsdRunRows(page, pattern, id_column, annotation, every)
    }), binding$data_slot)
    id_column <- methods::slot(shell, binding$id_slot)
    vapply(stats::setNames(names(rows), names(rows)), function(assay) {
        sum(omicsItsdRunRows(rows[[assay]], pattern, id_column, annotation, flagged[[assay]]))
    }, integer(1))
}

#' The patterns the exported internal-standard metric functions (`fallback = TRUE`) try when their pattern finds nothing in
#' the ID column, and that the Internal Standards tab uses to choose which rows to read. A run does NOT use them.
#' @noRd
omicsInternalStandardFallbackPatterns <- function() {
    c(
        "^IS[_-]", # IS_ or IS- prefix (e.g., IS_Caffeine, IS-Leucine)
        "^ITSD[_-]", # ITSD_ prefix (e.g., ITSD_A, ITSD_001)
        "ISTD", # ISTD anywhere (e.g., Caffeine-ISTD, ISTD_001)
        "ITSD", # ITSD anywhere (alternate spelling)
        "[_-]d\\d+$", # Deuterated suffix (e.g., Caffeine_d3, Leucine-d10)
        "[_-]d\\d+[_-]", # Deuterated mid-name (e.g., Caffeine_d3_IS)
        "\\(d\\d+\\)", # Deuterated in parens (e.g., Caffeine(d3))
        "(?i)internal.?standard", # "Internal Standard" / "Internal_Standard"
        "(?i)^is\\d+$", # IS followed by numbers (e.g., IS1, IS23)
        "13C[_-]?labeled", # 13C labeled (e.g., 13C-labeled_reference)
        "15N[_-]?labeled", # 15N labeled
        "-13C\\d*-", # 13C in middle (e.g., Glucose-13C6-IS)
        "-15N\\d*-" # 15N in middle
    )
}

#' The rows the Internal Standards tab reads: those matching the user's pattern or the fallback patterns in any column it
#' tries. A row whose value is NA is kept, because the kernels count a match of NA.
#' @param page One page of an assay.
#' @param pattern The user's pattern.
#' @param columns The columns the kernel tries.
#' @return A logical per row.
#' @noRd
omicsInternalStandardRows <- function(page, pattern, columns) {
    keep <- rep(FALSE, nrow(page))
    for (column in intersect(columns, names(page))) {
        values <- as.character(page[[column]])
        for (candidate in c(pattern, paste(omicsInternalStandardFallbackPatterns(), collapse = "|"))) {
            hit <- tryCatch(stringr::str_detect(values, candidate), error = function(error) rep(FALSE, length(values)))
            keep <- keep | is.na(hit) | hit
        }
    }
    keep
}

#' DA results whose heatmap reads the rows it has chosen (KIT-082): `read_source(ids)` gives the source state with only those rows.
#' @noRd
omicsDaResultsWithRowReader <- function(binding, results, daData, workflowData) {
    manager <- if (is.list(workflowData) || is.environment(workflowData)) workflowData$state_manager
    if (is.null(results) || is.null(manager)) return(results)
    state <- daData$current_state_name
    results$read_source <- function(ids) {
        # Transcriptomics' heat map draws the RUVs step's logCPM, not the state's counts (`trxDaHeatmapValues`).
        if (is.function(binding$heatmap_values)) return(binding$heatmap_values(manager, state, ids))
        readWorkflowOmicsRows(binding, manager, state, function(page, id_column) page[[id_column]] %in% ids)
    }
    results
}

#' Bind the omics session owner to its route at the import (KIT-075, the proteomics pattern): binding replaces the
#' pending store, so the import's tables can only be held by reference once the owner is bound. An owner that is
#' already bound, or a bus without an owner, is left as it is.
#' @noRd
bindWorkflowOmicsOwnerAtImport <- function(workflowData, workflow_type, format) {
    if (isDIASessionOwnerPending(workflowData$state_manager)) bindWorkflowOwnerTypeAtDesign(workflowData, workflow_type, format)
    invisible(workflowData$state_manager)
}

#' Hold an import or design table list on the bus by reference, in the omic's owner (KIT-075).
#' @noRd
setWorkflowOmicsBusTables <- function(workflowData, field, value) {
    setWorkflowOwnedPayload(workflowData, field, value, manager = workflowData$state_manager)
}

#' Read an import or design table list from the bus for one action (KIT-075).
#' @noRd
getWorkflowOmicsBusTables <- function(workflowData, field) {
    getWorkflowOwnedPayload(workflowData, field, manager = workflowData$state_manager)
}

#' A design builder's table-list holder (KIT-075): the get/set contract of a `reactiveVal`, holding a reference in the
#' owner `owner()` returns at each use (the builder starts before the import binds the owner); plain without an owner.
#' @noRd
omicsBuilderTableVal <- function(label, owner) {
    held <- shiny::reactiveVal()
    function(value) {
        if (missing(value)) return(resolveWorkflowOwnedValue(held(), owner()))
        held(saveWorkflowOwnedValue(value, label, owner()))
        invisible(NULL)
    }
}

#' One tab step, as a wrapper runs it in process and a managed action dispatches it (KIT-078): the declaration's name, its
#' parameters, and the module's state name and description for the commit.
#' KIT-217: the per-group count's two settings (values required per group, groups required; defaults 2 and 1) are
#' declared parameters too, so a step always records them; the replay of a record made before passes NULL for both.
#' @return `list(operation, parameters, state_name, description)`.
#' @noRd
omicsIntensityFilterStep <- function(binding, percentile, proportion, description = NULL, state_name = NULL,
    min_values_per_group = 2L, min_groups = 1L, protected_features = NULL) {
    parameters <- stats::setNames(list(percentile, proportion, min_values_per_group, min_groups), binding$intensity_parameters)
    # KIT-312: the supplied controls kept through the filter; absent when there are none.
    if (length(protected_features)) parameters[["protected_features"]] <- protected_features
    list(operation = paste0(binding$prefix, "_intensity_filter"),
        parameters = parameters,
        state_name = state_name %||% paste0(binding$prefix, "_intensity_filtered"),
        description = description %||% sprintf(paste("Applied %s intensity filter (percentile: %d%%, proportion: %.2f,",
            "values required per group: %s, groups required: %s)"), binding$feature_noun, as.integer(percentile), proportion,
            omicsIntensityFilterShown(min_values_per_group), omicsIntensityFilterShown(min_groups)))
}

#' @noRd
omicsDuplicateResolutionStep <- function(binding, description = NULL, state_name = NULL) {
    list(operation = paste0(binding$prefix, "_duplicate_resolution"), parameters = list(),
        state_name = state_name %||% paste0(binding$prefix, "_duplicates_resolved"),
        description = description %||% if (identical(binding$omic_type, "transcriptomics")) {
            "Resolved duplicate gene rows: kept the row with the highest mean count across the design's samples"
        } else sprintf("Resolved duplicate %s features: kept the row measured in the most design samples, then the highest average of its measured values", binding$feature_noun))
}

#' @noRd
omicsItsdNormalisationStep <- function(binding, aggregation, feature_ids, description = NULL, state_name = NULL) {
    parameters <- list(itsd_aggregation = aggregation)
    parameters["itsd_feature_ids"] <- list(feature_ids)
    list(operation = paste0(binding$prefix, "_itsd_normalisation"), parameters = parameters,
        state_name = state_name %||% paste0(binding$prefix, "_itsd_norm"),
        description = description %||% paste("ITSD normalisation (aggregation:", aggregation, ")"))
}

#' @noRd
omicsLog2Step <- function(binding, offset, description = NULL, state_name = NULL) {
    list(operation = paste0(binding$prefix, "_log2"), parameters = list(offset = offset),
        state_name = state_name %||% paste0(binding$prefix, "_log2"),
        description = description %||% paste("Log2 transformation (offset:", offset, ")"))
}

#' @noRd
omicsBetweenSampleNormalisationStep <- function(binding, method, description = NULL, state_name = NULL) {
    list(operation = paste0(binding$prefix, "_between_sample_normalisation"), parameters = list(normalisation_method = method),
        state_name = state_name %||% paste0(binding$prefix, "_normalized"),
        description = description %||% paste("Between-sample normalisation (method:", method, ")"))
}

#' @param parameters The nine RUV parameters by their declared names (the tab's `ruv_params` plus the mode and grouping).
#' @noRd
omicsRuvStep <- function(binding, parameters, description = NULL, state_name = NULL) {
    # KIT-129 integration item 1: with the gate on, a request that names a new design keeps the new design's parameters
    # (KIT-315: the gate of the step's own omic, so the shipped lipidomics and metabolomics request follows the panel).
    declared <- omicGuiRuvDesignEnabled(binding$omic_type) && !omicsRuvAbsent(parameters[["ruv_design", exact = TRUE]]) &&
        !identical(parameters$ruv_design, "legacy")
    # KIT-314: the batch designs name the design's batch column beside the others.
    declared_names <- c(omicsRuvDesignParameterNames, if (declared && !is.null(parameters[["ruv_batch_column", exact = TRUE]])) "ruv_batch_column")
    list(operation = paste0(binding$prefix, "_ruv"), parameters = if (declared) stats::setNames(lapply(declared_names,
        \(name) parameters[[name, exact = TRUE]]), declared_names) else parameters[omicsRuvParameterNames],
        state_name = state_name %||% paste0(binding$prefix, "_ruv_corrected"),
        description = description %||% "RUV-III batch correction complete")
}

#' @noRd
omicsPearsonSelectionStep <- function(binding, pairs, threshold, description = NULL, state_name = NULL) {
    list(operation = paste0(binding$prefix, "_pearson_selection"),
        parameters = list(pairs = pairs, min_pearson_correlation_threshold = threshold),
        state_name = state_name %||% paste0(binding$prefix, "_correlation_filtered"),
        description = description %||% paste("Correlation filtering (threshold:", threshold, ")"))
}

#' Run one tab step through its wrapper's commit.
#' @noRd
runWorkflowOmicsReferenceStep <- function(manager, step, config, source = NULL, dependencies = list(), hydrate = FALSE) {
    entry <- workflowOperationEntry(step$operation)
    parameters <- step$parameters
    # KIT-089: a step whose default is not `whole` runs that variant in process too, as in the worker, so the record names
    # what ran. Other steps get no variant parameter.
    if (is.null(parameters$variant) && !identical(entry$default_variant %||% "whole", "whole")) parameters$variant <- entry$default_variant
    # KIT-129 integration item 1: the new design's declaration when the request names it, as on the worker.
    chosen <- workflowRequestOperation(manager, entry, source, parameters)
    runWorkflowOmicsReferenceOperation(manager, chosen$declaration, chosen$parameters, step$state_name,
        config, step$description, source = source, dependencies = dependencies, hydrate = hydrate)
}

#' @noRd
runWorkflowOmicsReferenceIntensityFilter <- function(binding, manager, percentile, proportion, config, description = NULL,
    state_name = NULL, hydrate = FALSE, min_values_per_group = 2L, min_groups = 1L, protected_features = NULL) {
    runWorkflowOmicsReferenceStep(manager, omicsIntensityFilterStep(binding, percentile, proportion, description, state_name,
        min_values_per_group, min_groups, protected_features), config, hydrate = hydrate)
}

#' @noRd
runWorkflowOmicsReferenceDuplicateResolution <- function(binding, manager, config, description = NULL, state_name = NULL,
    hydrate = FALSE) {
    runWorkflowOmicsReferenceStep(manager, omicsDuplicateResolutionStep(binding, description, state_name), config, hydrate = hydrate)
}

#' @noRd
runWorkflowOmicsReferenceItsdNormalisation <- function(binding, manager, aggregation, feature_ids, config, description = NULL,
    state_name = NULL, hydrate = FALSE) {
    runWorkflowOmicsReferenceStep(manager, omicsItsdNormalisationStep(binding, aggregation, feature_ids, description, state_name), config, hydrate = hydrate)
}

#' @noRd
runWorkflowOmicsReferenceLog2 <- function(binding, manager, offset, config, description = NULL, state_name = NULL, hydrate = FALSE) {
    runWorkflowOmicsReferenceStep(manager, omicsLog2Step(binding, offset, description, state_name), config, hydrate = hydrate)
}

#' @noRd
runWorkflowOmicsReferenceBetweenSampleNormalisation <- function(binding, manager, method, config, description = NULL,
    state_name = NULL, hydrate = FALSE) {
    runWorkflowOmicsReferenceStep(manager, omicsBetweenSampleNormalisationStep(binding, method, description, state_name), config, hydrate = hydrate)
}

#' @param parameters The nine RUV parameters by their declared names (the tab's `ruv_params` plus the mode and grouping).
#' @return The operation result with `optimisation`, the hydrated per-assay optimisation results.
#' @noRd
runWorkflowOmicsReferenceRuv <- function(binding, manager, parameters, config, description = NULL, state_name = NULL,
    hydrate = FALSE) {
    result <- runWorkflowOmicsReferenceStep(manager, omicsRuvStep(binding, parameters, description, state_name), config, hydrate = hydrate)
    # A new design's product has no sweep (KIT-129 integration item 1).
    if (!is.null(result$value$optimisation)) result$optimisation <- hydrateSavedWorkflowEntity(manager$.context$store, result$value$optimisation)$value
    result
}

#' The correlation filter: the pairs product, then the selection on it (the DIA two-operation pattern).
#' @return The selection's result with `correlations`, the per-assay correlation tables.
#' @noRd
runWorkflowOmicsReferenceCorrelation <- function(binding, manager, group, threshold, config, description = NULL,
    state_name = NULL, hydrate = FALSE) {
    if (!inherits(manager, "DIAStateAdapter")) {
        cli::cli_abort(paste(binding$step_scope, "needs the session's state owner"), class = "saved_entity_scope")
    }
    withWorkflowStateScope(manager, function() {
        source <- getWorkflowStateReference(manager)
        # What an Apply that failed left pending is not part of this one, or the record lists its sample pairs again.
        clearWorkflowStepProvenance(manager)
        pairs <- runSavedOperation(manager, omicsPearsonPairsOperation(binding), source, list(correlation_group = group))
        # KIT-078: the selection reads the pairs through the head (a hit from a store whose head no longer roots it).
        if (is.null(manager$.context$snapshot$products[[pairs$reference$entity_id]])) rootWorkflowProduct(manager, pairs$reference, list(source))
        result <- runWorkflowOmicsReferenceStep(manager, omicsPearsonSelectionStep(binding, pairs$reference$entity_id, threshold, description, state_name),
            config, source = source, dependencies = list(pairs$reference), hydrate = hydrate)
        result$correlations <- pairs$value
        result
    })
}

#' Name a store step's provenance before the module's own `saveState` (the reset): the commit is attributed to the
#' declaration instead of `legacy`. A non-owner manager is refused (KIT-072).
#' @noRd
markWorkflowOmicsStoreStep <- function(manager, operation) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the step needs the session's state owner", class = "saved_entity_scope")
    entry <- workflowOperationEntry(operation)
    setWorkflowStepProvenance(manager, operation, entry$default_variant %||% "whole", entry$parameters, entry$declaration$fixed)
    invisible(NULL)
}

#' Commit a store step on the owner (the QC finalise, the correlation skip, the reset): the head's record, or the
#' `source` state's, under the new name with the step's provenance, the prior products kept and no component re-serialised.
#' @noRd
commitWorkflowOmicsStoreStep <- function(manager, operation, state_name, config, description, source = NULL) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the step needs the session's state owner", class = "saved_entity_scope")
    withWorkflowStateScope(manager, function() {
        markWorkflowOmicsStoreStep(manager, operation)
        # KIT-075: `source` (a saved state reference) recommits that state's record, as the reset does; the head's otherwise.
        commitWorkflowReferenceState(manager, state_name, readWorkflowStateMetadata(manager, source)$data, config, description,
            source = source)
        getWorkflowStateReference(manager)
    })
}

#' The design step on the owner (KIT-031/032): the `design_builder` provenance with the three design roles, and the
#' workflow's inputs (the import's source copies under `import_sources/` as `<input prefix><n>`, the design file).
#' @noRd
recordWorkflowOmicsDesignProvenance <- function(binding, manager, object, source_dir = NULL, design_file = NULL) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the design step needs the session's state owner", class = "saved_entity_scope")
    # KIT-326 (VAL-754): lipid and metab record how the import handled negative intensities, when it was asked.
    negative <- object@args$negative_handling
    recorded <- is.character(negative) && length(negative) == 1L && !is.na(negative)
    setWorkflowStepProvenance(manager, "design_builder",
        parameter_names = c("sample_id", "group_id", "technical_replicate_id", if (recorded) "negative_handling"),
        values = c(list(sample_id = object@sample_id, group_id = object@group_id,
            technical_replicate_id = object@technical_replicate_id), if (recorded) list(negative_handling = negative)))
    paths <- character()
    if (!is.null(source_dir) && dir.exists(file.path(source_dir, "import_sources"))) {
        sources <- sort(list.files(file.path(source_dir, "import_sources"), full.names = TRUE))
        if (length(sources)) paths[paste0(binding$design_input_prefix, seq_along(sources))] <- sources
    }
    if (is.null(design_file) && !is.null(source_dir)) design_file <- file.path(source_dir, "design_matrix.tab")
    if (!is.null(design_file) && file.exists(design_file)) paths[["design_file"]] <- design_file
    if (length(paths)) recordWorkflowInputs(manager, paths)
    invisible(NULL)
}

#' Run the omic's DA on a state, one declaration per contrast on the saved per-assay fits, and accept the manifest on
#' the head (the `runDIAReferenceDaAnalysis` twin; KIT-076, `<prefix>.da_results.v2`, keyed by contrast). A failed contrast
#' is recorded and the others complete.
#' @param manager The session owner.
#' @param source Saved reference of the state the DA runs on.
#' @param settings `formula_string`, `da_q_val_thresh`, `treat_lfc_cutoff`.
#' @param contrasts The contrasts table (`contrasts`, `friendly_names`, `full_format`).
#' @return `list(manifest, results, reference)`: `results` is the kernel's list for the module's display and files
#'   (`readWorkflowOmicsDaResults`; without the source object, whose readers take its components per action).
#' @noRd
runWorkflowOmicsReferenceDaAnalysis <- function(binding, manager, source, settings, contrasts) {
    if (!inherits(manager, "DIAStateAdapter")) {
        cli::cli_abort(paste(binding$da_scope, "needs the session's state owner"), class = "saved_entity_scope")
    }
    if (!isSavedWorkflowReference(source)) {
        cli::cli_abort(paste(binding$da_scope, "needs a saved state reference"), class = "saved_entity_scope")
    }
    if (is.function(binding$da_test_refusal)) binding$da_test_refusal(manager, source, settings, contrasts)
    withWorkflowStateScope(manager, function() {
        context <- manager$.context
        steps <- omicsDaContrastSteps(binding, settings, contrasts)
        results <- list()
        for (step in steps) {
            # KIT-129 integration item 1: a source of a new RUV design is tested by the DA declaration naming its method.
            chosen <- workflowRequestOperation(manager, workflowOperationEntry(step$operation), source, step$parameters)
            run <- runSavedOperation(manager, chosen$declaration, source, chosen$parameters)
            if (identical(run$status, "computed")) {
                snapshot <- context$snapshot
                snapshot$da_dependencies[[run$reference$entity_id]] <- collectWorkflowNativeReferences(run$value)
                publishWorkflowStateHead(context, snapshot)
            }
            results[[step$contrast]] <- run$value
        }
        acceptWorkflowOmicsDaManifest(binding, manager, source, settings, contrasts, results)
    })
}

#' The significance method a binding's DA takes (KIT-325, VAL-714): `list(significance_method)` for an omic that offers the
#' choice (lipidomics, metabolomics), from the run's settings (Benjamini-Hochberg unless Storey's q-value is chosen);
#' an empty list for the others (transcriptomics decides by edgeR's Benjamini-Hochberg FDR).
#' @noRd
omicsDaSignificanceParameter <- function(binding, settings) {
    if (!isTRUE(binding$significance_choice)) return(list())
    list(significance_method = daSignificanceMethod(settings$da_significance_method))
}

#' The test a binding's DA takes (KIT-407, VAL-925): `list(da_test)` for an omic that offers the choice (transcriptomics), from the
#' run's settings (the edgeR quasi-likelihood test unless another is chosen); an empty list for the others (VAL-937).
#' @noRd
omicsDaTestParameter <- function(binding, settings) {
    if (!isTRUE(binding$test_choice)) return(list())
    list(da_test = daTestMethod(settings$da_test))
}

#' A contrast table through the binding's formatter, with the significance method for the omics that offer the choice.
#' @noRd
omicsDaFormatTable <- function(binding, parameters, ...) {
    do.call(binding$da_format, c(list(...),
        if (isTRUE(binding$significance_choice)) list(significance_method = daSignificanceMethod(parameters$significance_method))))
}

#' One contrast's declaration parameters per row of the contrasts table (KIT-078: in process or a managed action each).
#' @return A list of `list(operation, contrast, parameters)`.
#' @noRd
omicsDaContrastSteps <- function(binding, settings, contrasts) {
    names_of <- omicsDaContrastNames(as.data.frame(contrasts, stringsAsFactors = FALSE))
    lapply(seq_along(names_of$strings), function(i) list(operation = paste0(binding$prefix, "_da_contrast"), contrast = names_of$strings[[i]],
        parameters = c(list(formula = settings$formula_string, qvalue = settings$da_q_val_thresh, lfc = settings$treat_lfc_cutoff,
            contrast = names_of$strings[[i]], friendly_name = names_of$friendly[[i]]), omicsDaSignificanceParameter(binding, settings), omicsDaTestParameter(binding, settings))))
}

#' Accept the per-contrast results' manifest on the head (KIT-078: the last step of the DA in process and under a managed
#' session), the DA step's provenance cleared (it commits no state). When no contrast completed the run stops with their
#' messages and the head keeps its previous result.
#' @param results The contrast operations' values, by contrast.
#' @return `list(manifest, results, reference)`, as `runWorkflowOmicsReferenceDaAnalysis`.
#' @noRd
acceptWorkflowOmicsDaManifest <- function(binding, manager, source, settings, contrasts, results, read_results = TRUE) {
    context <- manager$.context
    metadata <- readWorkflowOmicsMetadata(binding, manager, source)
    contrasts <- as.data.frame(contrasts, stringsAsFactors = FALSE)
    parameters <- c(list(formula = settings$formula_string, qvalue = settings$da_q_val_thresh, lfc = settings$treat_lfc_cutoff),
        omicsDaSignificanceParameter(binding, settings), omicsDaTestParameter(binding, settings))
    clearWorkflowStepProvenance(manager)
    if (length(results) && all(vapply(results, function(entry) !length(entry$assays) && length(entry$errors) > 0L, logical(1)))) {
        stop(joinDaReasons(unique(unlist(lapply(results, `[[`, "errors")))), call. = FALSE)
    }
    # KIT-095: the model record is the binding's (`da_model`); lipid and metab keep the limma one.
    # KIT-201 (D3): lipid and metab also record the TREAT moderation the DA ran under (the replay rule marker).
    model <- if (is.function(binding$da_model)) binding$da_model(parameters) else c(list(model = "limma",
        formula_used = omicsDaFittedFormula(parameters$formula, readWorkflowStateMetadata(manager, source)$data$slots$args),
        eBayes_trend = TRUE, eBayes_robust = TRUE, treat_applied = isTRUE(parameters$lfc > 0)),
        workflowTreatModerationRecord())
    # Transcriptomics derives its own model (`da_model`); its batch was a label already.
    if (!is.function(binding$da_model)) model <- c(model, omicsDesignLabelsRecord(metadata$design_matrix, parameters$formula))
    model <- c(model, omicsDaBlockRecord(lapply(results, `[[`, "model")))
    # KIT-309 (A-01): the legacy RUV adjustment of each assay (k, status, note, caveat, the not-tested ids), from the first
    # comparison that holds it (every comparison reads the one saved fit), so the analysis record carries it as proteomics' does
    adjustment <- list()
    for (entry in results) for (assay in names(entry$model$ruv_df_adjustment)) {
        adjustment[[assay]] <- adjustment[[assay]] %||% entry$model$ruv_df_adjustment[[assay]]
    }
    if (length(adjustment)) model$ruv_df_adjustment <- adjustment
    # KIT-331 (VAL-810): the residual degrees of freedom of each assay's fit, from the first comparison that holds it (every
    # comparison reads the one saved fit)
    residual <- list()
    for (entry in results) for (assay in names(entry$model$da_residual_df)) {
        residual[[assay]] <- residual[[assay]] %||% entry$model$da_residual_df[[assay]]
    }
    if (length(residual)) model$da_residual_df <- residual
    not_estimable <- unlist(lapply(results, function(entry) entry$model$not_estimable), recursive = FALSE, use.names = FALSE)
    if (length(not_estimable)) {
        model$not_estimable <- unique(not_estimable)
        model$estimability <- workflowReplayRuleMarkers$estimability$current
        model$one_sample_group <- workflowReplayRuleMarkers$one_sample_group$current
    }
    manifest <- c(list(schema = paste0(binding$prefix, ".da_results.v2"), source = source),
        stats::setNames(list(metadata$slots[[binding$id_slot]]), binding$id_slot),
        list(sample_id = metadata$slots$sample_id, assays = metadata$assay_names, contrasts = contrasts, results = results,
            parameters = parameters, model = model),
        # G3-28: the column the labels come from (lipid classes are not names); transcriptomics has none.
        if (!is.null(metadata$slots$annotation_id_column)) list(annotation_column = metadata$slots$annotation_id_column))
    reference <- saveWorkflowStateValue(context, manifest, "da-result-references", codec = "rds")
    snapshot <- context$snapshot
    snapshot$da_results <- reference
    # KIT-277 (R01): the formula a design Save placed on the head is the DA tab's box until a DA is run; the run ends it.
    snapshot$design_formula <- NULL
    snapshot$da_dependencies[[reference$entity_id]] <- collectWorkflowNativeReferences(list(source, results))
    publishWorkflowStateHead(context, snapshot)
    list(manifest = manifest, results = if (read_results) readWorkflowOmicsDaResults(binding, manager, manifest), reference = reference)
}

# ---------------------------------------------------------------------------------------------------------------
# The worker (KIT-078): each action runs under `computeWorkflowOmicsAction`, in the owner's scope, and leaves the head
# to the controller's completion (`completeWorkflowOmicsAction`). Nothing here reads a Shiny session.
# ---------------------------------------------------------------------------------------------------------------

#' A directory the worker stages one role's files in; the controller publishes them (`publishWorkflowOmicsResult`). On the
#' worker it lies in the short folder `computeWorkflowOmicsAction` copies into `<request>/p` (KIT-052).
#' @noRd
omicsStagedPublicationDir <- function(request, role) {
    path <- file.path(request$publication_dir %||% file.path(request$directory, "omics-publication"), role)
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    path
}

#' The filtering step's metrics, saved for the controller's figures (the metabolite tables can pass the result's limit).
#' A failure costs the figures only, as it does in process.
#' @return The saved value's reference, or NULL.
#' @noRd
omicsFilteringMetricsReference <- function(binding, manager, state) {
    tryCatch({
        metrics <- binding$filtering_metrics(readWorkflowExecutionComponents(manager, state, fields = binding$fields))
        saveWorkflowStateValue(manager$.context, metrics, "omics-filtering-metrics", codec = "rds")
    }, error = function(error) {
        logger::log_warn(paste("Could not compute the filtering metrics:", conditionMessage(error)))
        NULL
    })
}

#' The worker's one compute handler: the registered declaration on the request's state, by the request's variant. A
#' state-producing declaration returns the checkpoint the completion commits; a product-only one returns the source's.
#' KIT-094: the binding names the parameters that are product dependencies, the steps whose product holds native
#' references and the steps whose figures need the filtering metrics.
#' @noRd
computeWorkflowOmicsOperationAction <- function(manager, request, variant) {
    entry <- workflowActionSpec(request$operation)
    binding <- omicsDeclarationBindings()[[entry$omic_type]]
    source <- request$input_references$state
    # KIT-129 integration item 1: the declaration the request runs, as in process (the new design's when it names it).
    chosen <- workflowRequestOperation(manager, entry, source, request$parameters)
    declaration <- chosen$declaration
    parameters <- chosen$parameters
    parameters$variant <- variant
    parameters$worker_cap <- request$worker_cap
    dependencies <- lapply(intersect(binding$dependency_parameters, declaration$parameters),
        function(parameter) manager$.context$snapshot$products[[parameters[[parameter]]]])
    run <- runSavedOperation(manager, declaration, source, parameters, dependencies)
    # An earlier worker's product whose action never completed has no root yet. KIT-111 F111-01: a hit roots what the
    # computed run rooted, the source, the dependencies and the saved references its value names; a value that is the
    # live science (a product-only declaration's) is never a root.
    if (identical(run$status, "hit")) {
        named <- tryCatch(collectWorkflowNativeReferences(run$value), saved_entity_invalid = function(error) list())
        rootWorkflowProduct(manager, run$reference, c(list(source), dependencies, named))
    }
    if (is.null(declaration$output_class)) {
        return(list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = run$reference,
            native = if (declaration$name %in% binding$native_steps) collectWorkflowNativeReferences(run$value)))
    }
    final <- workflowCheckpointFromSource(manager, readWorkflowStateMetadata(manager, run$value$final)$data, run, source)
    final$products[[paste0(declaration$name, "_science")]] <- run$reference
    filtering <- declaration$name %in% binding$filtering_steps
    list(checkpoint = final, reference = run$reference,
        display = if (filtering) list(filtering_metrics = omicsFilteringMetricsReference(binding, manager, run$value$final)))
}

#' One stage's per-assay QC figures from the request's state: the files staged, the assets saved.
#' @noRd
computeWorkflowOmicsQcFiguresAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    binding$qc_plots(theObject = readWorkflowExecutionComponents(manager, source, fields = binding$fields),
        experiment_paths = stats::setNames(list(omicsStagedPublicationDir(request, binding$qc_dir_role)), binding$qc_dir_role),
        stage = request$parameters$stage, grouping_variable = request$parameters$grouping_variable,
        shape_variable = request$parameters$shape_variable)
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source)
}

#' KIT-316: the state that entered a step, as the head's history has it: the state before `source`, or NULL.
#' @noRd
ruvDiagnosticsEnteredState <- function(manager, source) {
    withWorkflowLineTables(manager, function() {
        snapshot <- manager$.context$snapshot
        history <- workflowLineHistory(manager)
        at <- which(vapply(history, function(state) identical(snapshot$states[[state]]$entity_id, source$entity_id), logical(1)))
        if (!length(at) || at[[1L]] < 2L) return(NULL)
        if (workflowNewerTable(manager, history[[at[[1L]] - 1L]], history[[at[[1L]]]])) return(NULL)
        snapshot$states[[history[[at[[1L]] - 1L]]]]
    })
}

#' KIT-316: what the after stage reads of a lipidomics or metabolomics RUV state. Per assay: the matrix that entered
#' the RUV step (the state before it in the history, supplied controls included), and what the run left: the factors
#' and k (`args$ruv_factors`), the values the test uses (`args$ruv_uncorrected_assays`), the declared design
#' (`args$ruvFactorsDeclaration`; a state without one ran a legacy option; one that names `ruv_batch_column` tests with
#' the batch in the model) and the saved estimate (the step's product).
#' @return The `inputs` of `buildRuvDiagnosticsProduct`, each assay with `estimate` and `run`.
#' @noRd
omicsRuvDiagnosticsRunInputs <- function(binding, manager, source) {
    entered <- ruvDiagnosticsEnteredState(manager, source)
    if (is.null(entered)) cli::cli_abort("the RUV diagnostics find no state before the RUV step", class = "workflow_execution_invalid")
    object <- readWorkflowOmicsState(binding, manager, source)
    inputs <- ruvDiagnosticsObjectInputs(readWorkflowOmicsState(binding, manager, entered))
    declaration <- object@args$ruvFactorsDeclaration
    if (is.null(declaration)) {
        inputs$assays <- lapply(inputs$assays, function(assay) c(assay, list(run = list(legacy = TRUE))))
        return(inputs)
    }
    product <- readWorkflowStateMetadata(manager, source)$data$products[[paste0(binding$prefix, "_ruv_science")]]
    estimates <- if (isSavedWorkflowReference(product)) hydrateSavedWorkflowEntity(manager$.context$store, product)$value$k_estimate
    id_column <- methods::slot(object, omicsRuvAssaySlots(object)$id)
    samples <- as.character(as.data.frame(object@design_matrix)[[object@sample_id]])
    design <- declaration$ruv_design
    supplied <- identical(design, "supplied_controls")
    grouping <- declaration$ruv_grouping_variable %||% object@group_id
    inputs$assays <- lapply(stats::setNames(nm = names(inputs$assays)), function(name) {
        assay <- inputs$assays[[name]]
        runs <- colnames(assay$values)
        record <- object@args$ruv_factors[[name]]
        k <- as.integer(record$k %||% 0L)
        assay$estimate <- estimates[[name]]
        assay$run <- list(legacy = FALSE,
            terms = if (is.matrix(record$W) && ncol(record$W) > 0L) record$W[runs, , drop = FALSE],
            test_values = omicsRuvAssayValues(object@args$ruv_uncorrected_assays[[name]], id_column, samples, name)[, runs, drop = FALSE],
            all_features = design %in% c("groups_all_features", "technical_replicates"), estimate = estimates[[name]],
            supplied = supplied, k = k, ruv_values = assay$values,
            kernel = if (supplied) {
                replicates <- getRuvIIIReplicateMatrixHelper(assay$design, !!rlang::sym(object@sample_id), !!rlang::sym(grouping))
                ruvDiagD8Kernel(assay$values, replicates[runs, , drop = FALSE], k, units = assay$units,
                    groups = length(unique(as.character(omicsOrdinaryRows(assay$design)[[object@group_id]]))),
                    left_out = length(omicsExcludedRuns(assay$design, object@sample_id)))
            },
            # D6: the per-factor values the step saved for UVR-070, and whether it ran KIT-313's joint check
            # VAL-1257: the recorded values include pooled samples' rows, so with marks they are computed again
            association_factors = if (!length(omicsExcludedRuns(as.data.frame(object@design_matrix), object@sample_id)))
                unlist(record[["ruv_group_association"]][["ruv_group_association_factors"]]),
            first_pass_check = !is.null(record[["ruv_first_pass"]]),
            # KIT-314's batch designs: the test carries the declared batch as a model term, which D7 describes
            batch_in_model = !is.null(declaration$ruv_batch_column),
            # KIT-327: the whole recorded check of the assay and the setting's ids, for D6's limit
            association = record[["ruv_group_association"]],
            setting = list(omic = binding$omic_type, ruv_design = design, ruv_k_rule = declaration$ruv_k_rule, earlier_approach = FALSE))
        assay
    })
    inputs
}

#' KIT-316: the RUV choice diagnostics of a state (`buildRuvDiagnosticsProduct`), saved as one value of numbers (the
#' head keeps its reference once it is accepted, `acceptRuvDiagnosticsProduct`); commits nothing. Parameters: `stage` (`before`: the state as the tab finds it, on the diagnostic scale;
#' `after`: the state the RUV step committed, with what the run saved), `part` (`cheap` or `shuffle`), `requested`
#' (the analyst asked for the shuffle part), `control_ids` (the design's control list, of which the product keeps the
#' count and the hash), `offset` (the panel's log2 offset), `match_ids` (KIT-322: the control rows the list names in a table whose keys the
#' accession clean-up rewrote; the list itself when absent), `state` (a state's name; the request's state when absent)
#' and, from the record's replay only, `no_deadline` and `recorded_timeout`.
#' @param inputs The `inputs` of `buildRuvDiagnosticsProduct`.
#' @return The action's display: `product` (the saved product's reference) and `source` (the state's).
#' @noRd
ruvDiagnosticsActionDisplay <- function(manager, source, parameters, inputs) {
    checkmate::assert_choice(parameters$stage, c("before", "after"))
    checkmate::assert_choice(parameters$part, c("cheap", "shuffle"))
    product <- buildRuvDiagnosticsProduct(parameters$stage, parameters$part, inputs,
        control_ids = unlist(parameters$control_ids, use.names = FALSE), requested = isTRUE(parameters$requested),
        state = source$entity_id, deadline = if (isTRUE(parameters$no_deadline)) NULL else ruvDiagnosticsDeadline(),
        recorded_timeout = parameters$recorded_timeout, match_ids = parameters$match_ids)
    # The design's full list of groups, so a group keeps its colour in D4 when another group has no samples left. It is
    # only a figure's colour: a state whose record cannot be read is diagnosed without it.
    product$group_levels <- tryCatch(
        readWorkflowStateMetadata(manager, source)$data$slots$args$figure_levels[[inputs$group_column]],
        error = function(e) NULL)
    list(product = saveWorkflowStateValue(manager$.context, product, "ruv-diagnostics", codec = "rds"), source = source)
}

#' KIT-316: accept a diagnostics product on the head: the head field `ruv_diagnostics` keeps, per stage and part, the
#' references of the product and of the state it belongs to (as `snapshot$exports` keeps an export's), which the
#' analysis record reads while that state is in the history. The worker's and the in-process action both end here.
#' @param display The action's display (`ruvDiagnosticsActionDisplay`).
#' @return The product.
#' @noRd
acceptRuvDiagnosticsProduct <- function(manager, display) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the RUV diagnostics need the session's state owner", class = "saved_entity_scope")
    withWorkflowStateScope(manager, function() {
        context <- manager$.context
        product <- resolveWorkflowStateValue(context, display$product)
        snapshot <- context$snapshot
        snapshot$ruv_diagnostics[[product$stage]][[product$part]] <- list(source = display$source, reference = display$product)
        publishWorkflowStateHead(context, snapshot)
        product
    })
}

#' KIT-316: the operation that made a state of the head's history (its step provenance), or NULL.
#' @noRd
ruvDiagnosticsStateOperation <- function(manager, source) {
    snapshot <- manager$.context$snapshot
    # The history, and the line of the table: after "Undo last step" the history can end before a name a later run saved
    # again, though the table's own step stands before it.
    state <- Find(function(state) identical(snapshot$states[[state]]$entity_id, source$entity_id),
        unique(c(as.character(unlist(snapshot$state_history)), workflowLineHistory(manager))))
    if (is.null(state)) NULL else snapshot$step_provenance[[state]]$operation
}

#' KIT-316: the state the RUV step of the latest run committed: the latest state of the history made by the RUV
#' operation (`<prefix>_ruv`, `trx_ruvs`), looked for no further back than the run's own earlier steps or a Reset.
#' NULL when the latest run made none (it skipped RUV).
#' @noRd
ruvDiagnosticsRunState <- function(manager, prefix) {
    withWorkflowLineTables(manager, function() {
        snapshot <- manager$.context$snapshot
        for (state in rev(workflowLineHistory(manager))) {
            operation <- snapshot$step_provenance[[state]]$operation %||% ""
            if (operation %in% paste0(prefix, c("_ruv", "_ruvs")))
                return(if (!workflowNewerTable(manager, state)) snapshot$states[[state]])
            if (operation %in% paste0(prefix, c("_reset", "_itsd_normalisation", "_log2", "_between_sample_normalisation"))) return(NULL)
        }
        NULL
    })
}

#' KIT-316: the diagnostics action of the lipidomics, metabolomics and transcriptomics routes
#' (`ruvDiagnosticsActionDisplay`). Stage `before` reads the request's state; stage `after` the state the latest run's
#' RUV step committed, with what the run saved, or, when the run made no RUV step, the request's state as it is. A
#' failure is the tab's to tell (`display$message`), as the final PCA's is: the diagnostics stop no step.
#' @noRd
computeWorkflowOmicsRuvDiagnosticsAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    parameters <- request$parameters
    head <- request$input_references$state
    # The state and what it is read with, from the tables of the head's line; the product is saved outside that view.
    read <- function() {
        after <- identical(parameters$stage, "after")
        source <- if (!is.null(parameters$state)) {
            getWorkflowStateReference(manager, parameters$state) %||%
                cli::cli_abort("no state {.val {parameters$state}}", class = "workflow_execution_invalid")
        } else {
            (if (after) ruvDiagnosticsRunState(manager, binding$prefix)) %||% head
        }
        ran <- after && isTRUE(ruvDiagnosticsStateOperation(manager, source) %in% paste0(binding$prefix, c("_ruv", "_ruvs")))
        inputs <- if (!ran) {
            ruvDiagnosticsObjectInputs(readWorkflowOmicsState(binding, manager, source), as.numeric(parameters$offset %||% 0))
        } else if (identical(binding$omic_type, "transcriptomics")) {
            trxRuvDiagnosticsRunInputs(binding, manager, source)
        } else {
            omicsRuvDiagnosticsRunInputs(binding, manager, source)
        }
        list(source = source, inputs = inputs)
    }
    display <- tryCatch({
        of <- withWorkflowLineTables(manager, read) %||% cli::cli_abort(
            "the tables behind this one are no longer open in this session", class = "workflow_execution_invalid")
        ruvDiagnosticsActionDisplay(manager, of$source, parameters, of$inputs)
    }, error = function(error) list(message = substr(conditionMessage(error), 1L, 1024L)))
    list(checkpoint = readWorkflowStateMetadata(manager, head)$data, reference = head, display = display)
}

#' The composite QC figure from the published per-assay files, staged and saved (its rasters are the application's largest
#' memory event when it is assembled there). A failure is reported to the tab, which warns as it does in process.
#' @noRd
computeWorkflowOmicsCompositeFigureAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    composite <- tryCatch(binding$composite_figure(workflowRequestExperimentPaths(request)[[binding$qc_dir_role]],
        omicsStagedPublicationDir(request, binding$qc_dir_role), request$parameters$assay_names, request$parameters$ruv_mode),
        error = function(error) list(compositeSaved = FALSE, errorMessage = substr(conditionMessage(error), 1L, 1024L)))
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source,
        display = list(saved = isTRUE(composite$compositeSaved), message = composite$errorMessage))
}

#' The DA tables and figures from the accepted manifest and its source state: the files staged, the assets saved. A
#' failure is reported to the tab, which warns as it does in process; the science is already accepted.
#' @noRd
computeWorkflowOmicsDaPublicationAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    manifest_reference <- manager$.context$snapshot$da_results
    if (is.null(manifest_reference)) cli::cli_abort("no accepted DA manifest", class = "workflow_execution_invalid")
    manifest <- resolveWorkflowStateValue(manager$.context, manifest_reference)
    results <- readWorkflowOmicsDaResults(binding, manager, manifest)
    results$theObject <- readWorkflowOmicsState(binding, manager, manifest$source)
    export <- tryCatch(list(success = isTRUE(binding$da_export(da_results_list = results,
        da_output_dir = omicsStagedPublicationDir(request, "da_output_dir"),
        publication_graphs_dir = omicsStagedPublicationDir(request, "publication_graphs_dir"),
        da_q_val_thresh = manifest$parameters$qvalue, lfc_threshold = manifest$parameters$lfc, heatmap_top_n = 50,
        heatmap_clustering = "both", heatmap_color_scheme = "RdBu"))), error = function(error) {
            list(success = FALSE, message = substr(conditionMessage(error), 1L, 1024L))
        })
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source, display = export)
}

#' The head's filtering metrics, for QC finalise's tracking figure (KIT-082).
#' @noRd
computeWorkflowOmicsFilteringMetricsAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source,
        display = list(filtering_metrics = omicsFilteringMetricsReference(binding, manager, source)))
}

#' The final-QC PCA of the request's state (KIT-082), saved as the drawn grobs: a plot's aesthetics keep the frames that built
#' it, which hold the state. A failure is the tab's to show, as it is in process.
#' @noRd
computeWorkflowOmicsDaTabResultsAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    context <- manager$.context
    if (is.null(context$snapshot$da_results)) cli::cli_abort("no accepted DA manifest", class = "workflow_execution_invalid")
    manifest <- resolveWorkflowStateValue(context, context$snapshot$da_results)
    tab <- omicsDaTabResults(binding, readWorkflowOmicsDaResults(binding, manager, manifest))
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source,
        display = list(tab = saveWorkflowStateValue(context, tab, "omics-da-tab", codec = "rds")))
}

computeWorkflowOmicsFinalPcaAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    parameters <- request$parameters
    display <- tryCatch(list(plot = saveWorkflowStateValue(manager$.context, omicsPlotGrob(binding$final_pca(
        readWorkflowOmicsState(binding, manager, parameters$state), parameters$grouping_variable, parameters$shape_variable)),
        "omics-final-pca", codec = "rds")), error = function(error) list(message = substr(conditionMessage(error), 1L, 1024L)))
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source, display = display)
}

#' A plot as its grobs, drawn at any size with `grid::grid.draw`.
#' @noRd
omicsPlotGrob <- function(plot) {
    # A bitmap device, as the tab's: the layout's text metrics are taken from the device the grobs are built on.
    path <- tempfile(fileext = ".png")
    grDevices::png(path)
    on.exit({
        grDevices::dev.off()
        unlink(path.expand(as.character(path)), expand = FALSE)
    }, add = TRUE)
    if (inherits(plot, "patchwork")) patchwork::patchworkGrob(plot) else ggplot2::ggplotGrob(plot)
}

#' One contrast and assay's interactive volcano as a self-contained page, saved as an asset and shown in an iframe (KIT-082,
#' the KIT-016 pattern). No page is `list(page = NULL)`: the widget reported nothing to draw.
#' @noRd
computeWorkflowOmicsVolcanoPageAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    parameters <- request$parameters
    done <- function(display) list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source, display = display)
    context <- manager$.context
    manifest_reference <- context$snapshot$da_results
    if (is.null(manifest_reference)) cli::cli_abort("no accepted DA manifest", class = "workflow_execution_invalid")
    identity <- newSavedWorkflowScientificIdentity(manifest_reference$entity_id, "omics-volcano-page",
        digest::digest(list(parameters$contrast, parameters$assay, as.numeric(parameters$qvalue)), algo = "sha256"), "omics-volcano-page-v2", context$software)
    hit <- resolveSavedWorkflowEntity(context$store, "rendered_asset", identity, hydrate = FALSE)
    if (identical(hit$status, "hit")) {
        rootWorkflowProduct(manager, hit$reference, list(source))
        return(done(list(page = hit$reference)))
    }
    display <- tryCatch({
        manifest <- resolveWorkflowStateValue(context, manifest_reference)
        results <- readWorkflowOmicsDaResults(binding, manager, manifest)
        results$theObject <- readWorkflowOmicsState(binding, manager, manifest$source)
        widget <- binding$volcano_widget(da_results_list = results, selected_contrast = parameters$contrast,
            selected_assay = parameters$assay, da_q_val_thresh = parameters$qvalue)
        if (is.null(widget)) list(page = NULL) else {
            html <- tempfile("omics-volcano-", fileext = ".html")
            on.exit(unlink(path.expand(as.character(html)), expand = FALSE), add = TRUE)
            saveSelfContainedWidget(widget, html)
            reference <- saveWorkflowConsumerEntity(context$store, newSavedWorkflowRenderedAsset(readBin(html, "raw", n = file.size(html)), "text/html", c(1200L, 820L)),
                basename(tempfile("omics-volcano-html-")), identity, "rendered_asset")
            rootWorkflowProduct(manager, reference, list(source))
            list(page = reference)
        }
    }, error = function(error) list(message = substr(conditionMessage(error), 1L, 1024L)))
    done(display)
}

#' The session export's state, serialised here (KIT-082): the controller collected the rest of the session list and publishes
#' the staged file through the owner's existing retry path.
#' @noRd
computeWorkflowOmicsSessionExportAction <- function(manager, request, variant) {
    source <- request$input_references$state
    parameters <- request$parameters
    session_data <- resolveWorkflowStateValue(manager$.context, parameters$session)
    session_data$current_s4_object <- manager$getState(session_data$r6_current_state_name)
    stageWorkflowLegacyExport(session_data, workflowExportPaths(parameters$root, parameters$request_id), parameters$request_id, parameters$timestamp,
        serializeFn = saveRDS, serialize_only = TRUE, prefix = parameters$prefix)
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source)
}

#' The summary's integration object, written here (KIT-082). The file replaces any earlier one whole. KIT-095: the
#' binding's `integration_export(manager, parameters, path)` writes it when the binding has one (the transcriptomics
#' RUVIII matrix); lipid and metab write the state's object.
#' @noRd
computeWorkflowOmicsIntegrationExportAction <- function(manager, request, variant) {
    binding <- omicsDeclarationBindings()[[workflowActionSpec(request$operation)$omic_type]]
    source <- request$input_references$state
    parameters <- request$parameters
    temporary <- tempfile("omics-integration-", tmpdir = dirname(parameters$path), fileext = ".RDS")
    on.exit(unlink(path.expand(temporary), expand = FALSE), add = TRUE)
    if (is.function(binding$integration_export)) binding$integration_export(manager, parameters, temporary) else
        saveRDS(manager$getState(parameters$state_name), temporary)
    if (!file.rename(temporary, parameters$path)) cli::cli_abort("cannot write the integration object", class = "saved_entity_write")
    # KIT-135: the declared integration input (KIT-061's contract) beside today's file, at `integration/<omic>/`.
    if (is.function(binding$integration_input)) binding$integration_input(binding, manager, file.path(dirname(parameters$path), binding$omic_type))
    list(checkpoint = readWorkflowStateMetadata(manager, source)$data, reference = source)
}

#' The lipidomics and metabolomics Summary's in-process integration writer (a route writer of the shared Summary core,
#' `startWorkflowSummaryIntegrationExport`): today's file, the final object's RDS, unchanged, then the declared
#' integration input (KIT-135) beside it, at `integration/<omic>/`.
#' @param path Today's RDS path; its folder is the project's integration folder.
#' @param object The final object (today's RDS content).
#' @param sourceDir Unused (the route writer's argument).
#' @return TRUE: the save shows today's notice.
#' @noRd
omicsSummaryIntegrationWrite <- function(binding, workflowData, path, object = NULL, sourceDir = NULL, saveRDSFn = saveRDS) {
    saveRDSFn(object, path)
    object <- NULL
    writeOmicsIntegrationInput(binding, workflowData$state_manager, file.path(dirname(path), binding$omic_type))
    TRUE
}

#' The lipidomics Summary's route writer (`omicsSummaryIntegrationWrite`).
#' @noRd
lipidSummaryIntegrationWrite <- function(workflowData, path, object = NULL, sourceDir = NULL, saveRDSFn = saveRDS) {
    omicsSummaryIntegrationWrite(lipidomicsDeclarationBinding, workflowData, path, object = object, sourceDir = sourceDir,
        saveRDSFn = saveRDSFn)
}

#' The metabolomics Summary's route writer (`omicsSummaryIntegrationWrite`).
#' @noRd
metabSummaryIntegrationWrite <- function(workflowData, path, object = NULL, sourceDir = NULL, saveRDSFn = saveRDS) {
    omicsSummaryIntegrationWrite(metabolomicsDeclarationBinding, workflowData, path, object = object, sourceDir = sourceDir,
        saveRDSFn = saveRDSFn)
}

#' Write the lipidomics or metabolomics integration input (KIT-135; KIT-061's contract): one view per assay, named
#' `<omic>_<assay>` (INT-4), from the head's final normalised state; on a session with no such state, or a manager that
#' is not an owner, none is written and an earlier one is removed (K061-3).
#' @param binding The omic's binding.
#' @param manager The session's owner.
#' @param dir The omic's folder, `<project>/integration/<omic>/`.
#' @return TRUE when an input was written, else FALSE, invisibly.
#' @noRd
writeOmicsIntegrationInput <- function(binding, manager, dir) {
    source <- if (inherits(manager, "DIAStateAdapter")) withWorkflowStateScope(manager, function() omicsIntegrationInputSource(binding, manager))
    if (is.null(source)) {
        removeIntegrationInput(dir)
        return(invisible(FALSE))
    }
    writeIntegrationInput(dir, source$manifest, source$samples, source$matrices, source$features, corrected = source$corrected)
    invisible(TRUE)
}

#' Whether the analysis was loaded from a file that holds no history: no normalisation or RUV state in the lineage, or
#' the one there was adopted from the file (its provenance says so), not run here.
#' @noRd
omicsIntegrationInputLoaded <- function(manager, decider) {
    !length(decider) || isTRUE(manager$.context$snapshot$step_provenance[[decider]]$adopted)
}

#' Why a loaded analysis's integration input cannot be written, or NULL: RUV is recorded on its values and the values
#' before correction are not there. A correction by the approach of earlier versions never stored them. v0.9.0 wrote no
#' `ruv_correction_applied`, only the settings RUV ran with (`ruv_number_k`), so for its files nothing says for certain.
#' @param args The object's `args`.
#' @param loaded `omicsIntegrationInputLoaded()`.
#' @noRd
omicsIntegrationInputUnrecorded <- function(args, loaded) {
    if (!loaded || !is.null(args$ruv_uncorrected_assays)) return(NULL)
    applied <- function(k) any(suppressWarnings(as.integer(unlist(k))) > 0L, na.rm = TRUE)
    record <- args$ruv_correction_applied
    if (!applied(if (is.null(record)) args$ruv_number_k else record$k)) return(NULL)
    paste0(if (is.null(record) && is.null(args$ruv_design)) paste("the loaded file does not record whether unwanted",
        "variation (RUV) was removed from these values, and it does not hold the values before correction.") else
        paste("unwanted variation (RUV) was removed from these values, and the loaded session does not hold the values",
            "before correction."), " To make the files for combining, import the data again in a new project and run",
        " the steps again.")
}

#' The Summary's question before a Save removes or writes anything: why this loaded lipidomics or metabolomics
#' analysis cannot have integration files, or NULL. The object is read only for a loaded analysis.
#' @noRd
omicsSummaryInputRefusal <- function(workflowData, omicType) {
    binding <- if (omicType %in% c("lipidomics", "metabolomics")) omicsDeclarationBindings()[[omicType]]
    manager <- workflowData$state_manager
    if (is.null(binding) || !inherits(manager, "DIAStateAdapter")) return(NULL)
    # What cannot be read here is the writer's to report.
    tryCatch(withWorkflowStateScope(manager, function() {
        prefix <- binding$prefix
        lineage <- protIntegrationInputLineage(manager, until = paste0(prefix, c("_itsd_norm", "_qc_complete")))
        final <- utils::head(intersect(names(lineage), paste0(prefix, c("_correlation_filtered", "_norm_complete",
            "_ruv_corrected", "_normalized"))), 1L)
        decider <- utils::head(intersect(names(lineage), paste0(prefix, c("_ruv_corrected", "_normalized"))), 1L)
        if (!length(final) || !omicsIntegrationInputLoaded(manager, decider)) return(NULL)
        object <- readWorkflowOmicsState(binding, manager, getWorkflowStateReference(manager, final))
        omicsIntegrationInputUnrecorded(object@args, TRUE)
    }), error = function(error) NULL)
}

#' The lipidomics or metabolomics integration input (KIT-135; KIT-060 audit 4.3, row C4): the final state nearest the
#' head in the head's own lineage (K061-1), the first of `<prefix>_correlation_filtered`, `<prefix>_norm_complete`,
#' `<prefix>_ruv_corrected` and `<prefix>_normalized`, never a name kept in the history from an earlier run. Its assays
#' are the matrices: the RUV step's corrected values after RUV (decision M10: under a new design the state's table is
#' the corrected matrix, for figures, export and integration, while the DA tests the uncorrected values with W1..Wk in
#' the model), else the normalised values. The role is `corrected` when the lineage's RUV state applied RUV to at least
#' one assay (k above 0), else `normalised`; `correction` names the RUV design and, per view, whether it was applied.
#' Internal standards are kept and marked (INT-3: dropping them is the model's step).
#' @param binding The omic's binding.
#' @param manager The session's owner, inside its state scope.
#' @return `list(manifest, samples, matrices, features)`, or NULL when the lineage has no final state or it is stored
#'   as a whole legacy object.
#' @noRd
omicsIntegrationInputSource <- function(binding, manager) {
    withWorkflowLineTables(manager, function() omicsIntegrationInputRead(binding, manager))
}

#' `omicsIntegrationInputSource`, over the tables of the head's line.
#' @noRd
omicsIntegrationInputRead <- function(binding, manager) {
    prefix <- binding$prefix
    ruvState <- paste0(prefix, "_ruv_corrected")
    normalised <- paste0(prefix, "_normalized")
    # The whole lineage (`protIntegrationInputLineage`, K061-1): the RUV or normalisation state decides the role, and
    # the internal-standard step's selection marks the standards.
    lineage <- protIntegrationInputLineage(manager, until = paste0(prefix, c("_itsd_norm", "_qc_complete")))
    final <- utils::head(intersect(names(lineage), paste0(prefix, c("_correlation_filtered", "_norm_complete", "_ruv_corrected",
        "_normalized"))), 1L)
    if (!length(final) || is.null(lineage[[final]])) return(NULL)
    # Without a stored line, a normalisation name may hold a later run's table: then no input is written.
    if (any(vapply(intersect(names(lineage), omicNormStates(binding)), function(state) workflowNewerTable(manager, state),
        logical(1)))) return(NULL)
    decider <- utils::head(intersect(names(lineage), c(ruvState, normalised)), 1L)
    reference <- getWorkflowStateReference(manager, final)
    object <- readWorkflowOmicsState(binding, manager, reference)
    assays <- methods::slot(object, binding$data_slot)
    id_column <- methods::slot(object, binding$id_slot)
    annotation_column <- object@annotation_id_column
    design <- as.data.frame(object@design_matrix)
    sample_column <- object@sample_id
    group_column <- object@group_id
    technical <- object@technical_replicate_id
    # The samples every assay holds, in the design's order.
    held <- Reduce(intersect, lapply(assays, names), as.character(design[[sample_column]]))
    all_runs <- held
    held <- omicsOrdinarySamples(all_runs, design, sample_column)
    samples <- design[match(held, as.character(design[[sample_column]])), , drop = FALSE]
    rownames(samples) <- NULL
    views <- stats::setNames(names(assays), vapply(names(assays), \(assay) integrationInputViewName(binding$omic_type, assay), ""))
    if (anyDuplicated(names(views))) abortIntegrationInput("two assays give the same view name")
    standards <- omicsIntegrationInputStandards(binding, manager, lineage, object)
    matrices <- list()
    features <- list()
    for (view in names(views)) {
        table <- as.data.frame(assays[[views[[view]]]], check.names = FALSE, stringsAsFactors = FALSE)
        ids <- as.character(table[[id_column]])
        matrices[[view]] <- data.frame(feature_id = ids, table[held], check.names = FALSE, stringsAsFactors = FALSE)
        annotation <- table[setdiff(names(table), c(as.character(design[[sample_column]]), "feature_id", "display_name", "assay",
            "is_internal_standard"))]
        display <- if (annotation_column %in% names(table)) as.character(table[[annotation_column]]) else ids
        features[[view]] <- data.frame(feature_id = ids, display_name = ifelse(is.na(display) | !nzchar(display), ids, display),
            assay = views[[view]], is_internal_standard = standards$mark(views[[view]], table, ids), annotation,
            check.names = FALSE, stringsAsFactors = FALSE)
    }
    # KIT-255 (VAL-283): the samples the correlation filter set missing in an assay (place 3: the normalised matrix that entered RUV).
    excluded <- object@args$correlation_exclusions$excluded
    # An analysis adopted from an `.rds` is one state, with no normalisation or RUV state in its history: its object records
    # the design it was corrected with and the values before correction.
    args <- object@args
    # Loaded also when the file's one state is named as the normalisation or RUV step's (saved before the correlation filter).
    loaded <- omicsIntegrationInputLoaded(manager, decider)
    # A loaded session holds no record of a selection made by hand: it is written as unknown, never as none.
    if (loaded && omicsIntegrationInputLoaded(manager, intersect(names(lineage), paste0(prefix, "_itsd_norm")))) {
        standards$rule$selected_by_hand <- NA
        standards$rule$selected_count <- NA_integer_
    }
    adopted <- if (loaded) omicsLoadedRuvStep(binding, list(data = list(slots = list(args = args))), manager$.context)
    object <- assays <- NULL
    unrecorded <- omicsIntegrationInputUnrecorded(args, loaded)
    if (!is.null(unrecorded)) abortIntegrationInput(unrecorded)
    correction <- if (!loaded && identical(decider, ruvState)) {
        omicsIntegrationInputCorrection(binding, manager, ruvState, lineage[[ruvState]], views, samples)
    } else if (!is.null(adopted)) {
        omicsIntegrationInputCorrection(binding, manager, final, NULL, views, samples, outcomes = adopted$outcomes)
    }
    # KIT-153 (INT-23): after RUV the final state's assays are the corrected matrices (of the views RUV was applied to);
    # each data set's own matrix is the normalised one the RUV step read, on the corrected matrix's features and samples.
    corrected <- list()
    normalisation_source <- list(name = final, entity_id = reference$entity_id, sha256 = reference$payload$sha256)
    if (!is.null(correction)) {
        input <- NULL
        if (is.null(adopted)) {
            input <- omicsIntegrationInputRuvInput(binding, manager, lineage, ruvState)
            input_assays <- methods::slot(input$object, binding$data_slot)
            input_id <- methods::slot(input$object, binding$id_slot)
            input$object <- NULL
        } else {
            input_assays <- args$ruv_uncorrected_assays
            if (isSavedWorkflowReference(input_assays)) input_assays <- resolveWorkflowStateValue(manager$.context, input_assays)
            input_id <- id_column
        }
        for (view in names(views)) {
            table <- as.data.frame(input_assays[[views[[view]]]], check.names = FALSE, stringsAsFactors = FALSE)
            uncorrected <- data.frame(feature_id = as.character(table[[input_id]]), table[intersect(held, names(table))],
                check.names = FALSE, stringsAsFactors = FALSE)
            for (sample in intersect(names(excluded[[views[[view]]]]), names(uncorrected))) uncorrected[[sample]] <- NA_real_
            if (isTRUE(correction$views[[view]]$applied)) corrected[[view]] <- matrices[[view]]
            matrices[[view]] <- integrationInputUncorrectedOn(uncorrected, matrices[[view]], view)
        }
        input_assays <- NULL
        if (!is.null(input)) normalisation_source <- list(name = input$name, entity_id = input$reference$entity_id,
            sha256 = input$reference$payload$sha256)
    }
    components <- readWorkflowStateMetadata(manager, reference)$data$components[[binding$data_slot]]
    workflow <- manager$workflow_type %||% manager$.context$snapshot$workflow_type %||% NA_character_
    if (!is.character(technical) || length(technical) != 1L || !isTRUE(technical %in% names(samples))) technical <- NA_character_
    manifest <- list(omic_type = binding$omic_type, workflow = workflow,
        matrix_role = "normalised", scale = "log2",
        normalisation = list(method = omicsIntegrationInputNormMethod(manager, lineage, normalised), source = normalisation_source),
        correction = correction,
        source_state = list(name = final, entity_id = reference$entity_id, sha256 = reference$payload$sha256,
            feature_id_column = id_column, annotation_id_column = annotation_column,
            assays = lapply(stats::setNames(views, names(views)), \(assay) list(assay = assay,
                entity_id = components[[assay]]$entity_id, sha256 = components[[assay]]$payload$sha256))),
        sample_id_column = sample_column, group_column = group_column, technical_replicate_column = technical,
        biological_sample_column = integrationInputBiologicalSampleColumn(samples, technical, sample_column),
        internal_standards = standards$rule)
    manifest$left_out_samples <- omicsLeftOutSamples(all_runs, design, sample_column, manifest$biological_sample_column)
    list(manifest = manifest, samples = samples, matrices = matrices, features = features, corrected = corrected)
}

#' The normalised object a lipidomics or metabolomics RUV step read (KIT-153, INT-23): the between-sample normalisation
#' state (`<prefix>_normalized`) the RUV state was committed on, in the head's lineage (the RUV step runs on the head the
#' normalisation leaves, under today's RUV-III-C and a new design alike). Refused in words when the RUV state does not
#' follow it.
#' @param lineage The head's lineage (`protIntegrationInputLineage`).
#' @param ruvState The RUV state's name.
#' @return `list(name, reference, object)`.
#' @noRd
omicsIntegrationInputRuvInput <- function(binding, manager, lineage, ruvState) {
    normalised <- paste0(binding$prefix, "_normalized")
    if (!identical(lineage[[ruvState]]$previous_state, normalised) || is.null(lineage[[normalised]])) {
        abortIntegrationInput(sprintf(paste("the normalised matrix that entered RUV (%s) is not the state before %s in this",
            "session; run the normalisation again, then save"), normalised, ruvState))
    }
    reference <- getWorkflowStateReference(manager, normalised)
    list(name = normalised, reference = reference, object = readWorkflowOmicsState(binding, manager, reference))
}

#' The between-sample normalisation of a lipidomics or metabolomics input (KIT-153): the method its normalisation step
#' recorded (`normalisation_method` or `norm_method` of the `<prefix>_normalized` state's provenance or configuration),
#' else NA.
#' @noRd
omicsIntegrationInputNormMethod <- function(manager, lineage, normalised) {
    values <- manager$.context$snapshot$step_provenance[[normalised]]$values
    for (method in list(values$normalisation_method, values$norm_method, lineage[[normalised]]$config$normalisation_method,
        lineage[[normalised]]$config$norm_method)) {
        if (is.character(method) && length(method) == 1L && !is.na(method)) return(method)
    }
    NA_character_
}

#' Which features of a lipidomics or metabolomics input are internal standards (KIT-135; INT-3: the writer marks them,
#' the model drops them), as the run decided them (VAL-1252): the features the lineage's internal-standard step was
#' given by hand (`itsd_feature_ids`, per assay, as its provenance recorded it) and no others, when there are any; else,
#' per assay, the rows named by the import's flag column, else those matching the object's `internal_standard_regex` in
#' the column of `omicsItsdSearchColumn` (the annotation column, or the ID column when there is none).
#' @param lineage The head's lineage (`protIntegrationInputLineage`).
#' @param object The final state's object.
#' @return `list(mark, rule)`: `mark(assay, table, ids)` the logical marks of one assay's rows; `rule` the manifest's
#'   record of the rule.
#' @noRd
omicsIntegrationInputStandards <- function(binding, manager, lineage, object) {
    regex <- object@internal_standard_regex
    if (!is.character(regex) || length(regex) != 1L || is.na(regex) || !nzchar(regex)) regex <- NA_character_
    step <- paste0(binding$prefix, "_itsd_norm")
    selected <- if (step %in% names(lineage)) manager$.context$snapshot$step_provenance[[step]]$values$itsd_feature_ids
    # A selection too large for the provenance is recorded by class and size only; it is not read back. The run used it
    # and removed those features, so no other row is marked.
    by_hand <- is.list(selected) && length(selected) > 0L
    if (!by_hand || identical(names(selected), c("omitted", "bytes"))) selected <- NULL
    id_column <- methods::slot(object, binding$id_slot)
    annotation <- object@annotation_id_column
    assays <- methods::slot(object, binding$data_slot)
    flagged <- omicsItsdFlaggedIds(object)
    flagged <- flagged[!by_hand & names(flagged) %in% names(assays)]
    columns <- unique(unname(vapply(names(assays), function(assay) {
        if (assay %in% names(flagged)) id_column else omicsItsdSearchColumn(names(assays[[assay]]), id_column, annotation)
    }, character(1))))
    mark <- function(assay, table, ids) {
        if (by_hand) return(ids %in% as.character(unlist(selected[[assay]])))
        omicsItsdRunRows(table, regex, id_column, annotation, flagged[[assay]])
    }
    rule <- list(regex = regex, columns = I(columns), selected_by_hand = by_hand,
        selected_count = if (by_hand && is.null(selected)) NA_integer_ else length(unlist(selected)))
    # The assays whose standards the import's flag column decided.
    if (length(flagged)) rule <- c(rule, list(flag_column = as.character(object@args$internal_standard_flag_column %||%
        NA_character_)[[1L]], flagged_assays = I(names(flagged))))
    list(mark = mark, rule = rule)
}

#' The RUV design behind a corrected lipidomics or metabolomics input (KIT-135; KIT-060 audit row C4), from the RUV
#' state's record as the analysis record reads it (`workflowRecordStepOutcomes`): today's RUV-III-C, or a new design's
#' RUV-III with every field of `RUV_DESIGN_RECORD_FIELDS` (as the proteomics writer names them, KIT-129 seventh pass
#' item 3), and per view whether RUV was applied (k above 0), its k and its control count.
#' @param state The RUV state's name.
#' @param record The RUV state's record.
#' @param views The view names' assays (named by view).
#' @param samples The input's samples (for the grouping variable's levels).
#' @param outcomes The step's outcomes, when no step history holds them (`omicsLoadedRuvStep`).
#' @return The manifest's `correction`, or NULL when RUV was applied to no assay (a no-RUV or no-factor state is not
#'   labelled corrected).
#' @noRd
omicsIntegrationInputCorrection <- function(binding, manager, state, record, views, samples, outcomes = NULL) {
    outcomes <- outcomes %||% workflowRecordStepOutcomes(manager$.context, state, paste0(binding$prefix, "_ruv"), record,
        list())
    values <- manager$.context$snapshot$step_provenance[[state]]$values
    declared <- !is.null(outcomes$ruv_design) && !is.na(outcomes$ruv_design)
    k <- if (declared) outcomes$ruv_k_per_assay else outcomes$k_per_assay
    controls <- if (declared) outcomes$ruv_control_count_per_assay else outcomes$negative_control_count_per_assay
    one <- function(value, cast) {
        value <- suppressWarnings(cast(unlist(value)))
        if (length(value) == 1L) value else cast(NA)
    }
    per_view <- lapply(views, function(assay) {
        k_assay <- one(k[[assay]], as.integer)
        applied <- isTRUE(k_assay > 0L) && (!declared || isTRUE(one(outcomes$ruv_applied_per_assay[[assay]], as.logical)))
        list(assay = assay, applied = applied, k = k_assay, control_count = one(controls[[assay]], as.integer),
            not_applied_reason = if (declared && !applied) one(outcomes$ruv_not_applied_reason_per_assay[[assay]], as.character) else NA)
    })
    if (!any(vapply(per_view, `[[`, logical(1), "applied"))) return(NULL)
    grouping <- if (declared) outcomes$ruv_grouping_variable else values$ruv_grouping_variable
    correction <- list(id = "C4", method = if (declared) "RUVIII" else "RUVIII_C_Varying",
        ruv_mode = if (declared) NA else values$ruv_mode,
        replicate_structure = if (declared) outcomes$ruv_replicate_structure else "group", grouping_variable = grouping,
        # Decision M10: the matrix is the RUV step's corrected values; under a new design the DA does not test them.
        matrix = "ruv_corrected_values",
        da_tests = if (declared) "uncorrected_values_with_factors_in_model" else "this_matrix",
        views = per_view)
    if (declared && !is.null(ruvDesignRecordOutcomes(outcomes))) correction <- c(correction, ruvDesignRecordOutcomes(outcomes))
    correction <- lapply(correction, function(value) if (is.null(value)) NA else value)
    correction$grouping_levels <- I(if (is.character(grouping) && length(grouping) == 1L && grouping %in% names(samples))
        unique(as.character(samples[[grouping]])) else character())
    c(list(state = state), correction)
}

#' What the tab reads from an accepted omics action (KIT-078): the declaration's value (the product the worker saved) and
#' the worker's display handoff. No assay table.
#' @return `list(stateReference, reference, value, display)`.
#' @noRd
readManagedOmicsResult <- function(manager, result, workflow_data) {
    value <- if (!is.null(workflowActionSpec(result$operation)$declaration))
        hydrateSavedWorkflowEntity(manager$.context$store, result$reference)$value
    list(stateReference = result$state_reference, reference = result$reference, value = value, display = result$display)
}

#' Refuse to replay a recorded omics step.
#' @noRd
omicsReplayUnsupported <- function(step) {
    state <- step$state
    operation <- step$operation
    cli::cli_abort("step {.val {state}} cannot be replayed: operation {.val {operation}}", class = "workflow_replay_unsupported")
}

#' The replay of the lipidomics and metabolomics steps (a binding's `replay`, KIT-094), by the name after the prefix:
#' each is `function(binding, manager, step, parameters, config, description)`, the wrapper the module used.
#' @noRd
omicsRouteReplay <- local({
    store_step <- function(binding, manager, step, parameters, config, description) {
        commitWorkflowOmicsStoreStep(manager, step$operation, step$state, config, description)
    }
    list(
        intensity_filter = function(binding, manager, step, parameters, config, description) {
            # KIT-217: the two settings as recorded; a record made before has neither (NULL; its earlier rule reads neither).
            runWorkflowOmicsReferenceIntensityFilter(binding, manager, parameters[[binding$intensity_parameters[[1L]]]],
                parameters[[binding$intensity_parameters[[2L]]]], config, description, state_name = step$state, hydrate = FALSE,
                min_values_per_group = parameters[[binding$intensity_parameters[[3L]]]],
                min_groups = parameters[[binding$intensity_parameters[[4L]]]],
                protected_features = parameters[["protected_features", exact = TRUE]])
        },
        duplicate_resolution = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceDuplicateResolution(binding, manager, config, description, state_name = step$state, hydrate = FALSE)
        },
        sample_removal = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceSampleRemoval(binding, manager, parameters$samples, config, description, state_name = step$state,
                hydrate = FALSE)
        },
        qc_finalize = store_step,
        norm_complete = store_step,
        itsd_normalisation = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceItsdNormalisation(binding, manager, parameters$itsd_aggregation, parameters$itsd_feature_ids,
                config, description, state_name = step$state, hydrate = FALSE)
        },
        log2 = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceLog2(binding, manager, parameters$offset, config, description, state_name = step$state, hydrate = FALSE)
        },
        between_sample_normalisation = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceBetweenSampleNormalisation(binding, manager, parameters$normalisation_method, config, description,
                state_name = step$state, hydrate = FALSE)
        },
        ruv = function(binding, manager, step, parameters, config, description) {
            runWorkflowOmicsReferenceRuv(binding, manager, parameters, config, description, state_name = step$state, hydrate = FALSE)
        },
        pearson_selection = function(binding, manager, step, parameters, config, description) {
            pairs_operation <- paste0(binding$prefix, "_pearson_pairs")
            previous <- Filter(function(p) identical(p$operation, pairs_operation), step$preceded_by %||% list())
            if (!length(previous)) omicsReplayUnsupported(step)
            pairs <- workflowReplayParameters(previous[[1L]]$parameters, workflowOperationEntry(pairs_operation)$parameters)
            runWorkflowOmicsReferenceCorrelation(binding, manager, pairs$correlation_group, parameters$min_pearson_correlation_threshold,
                config, description, state_name = step$state, hydrate = FALSE)
        })
})

#' Replay one recorded omics step (KIT-031/032): the record's operation with its recorded values through the wrapper
#' the module used, committed under the recorded state name with the head's configuration and the recorded
#' description. KIT-094: the step's entry is the binding's `replay` entry for the name after its prefix.
#' @noRd
replayWorkflowOmicsStep <- function(binding, manager, step, parameters) {
    operation <- step$operation
    config <- readWorkflowStateMetadata(manager)$config
    description <- step$description %||% operation
    prefix <- paste0(binding$prefix, "_")
    if (!startsWith(operation, prefix)) omicsReplayUnsupported(step)
    suffix <- substring(operation, nchar(prefix) + 1L)
    if (!suffix %in% names(binding$replay)) omicsReplayUnsupported(step)
    binding$replay[[suffix]](binding, manager, step, parameters, config, description)
    invisible(NULL)
}

#' The correlation filter preview (`<prefix>_filter_preview`, proteomics `normalization_filter_preview`): each sample's
#' best correlation in the table named by the request, from the filter's own pairs. It saves and commits nothing.
#' @noRd
computeWorkflowFilterPreviewAction <- function(manager, request, variant) {
    head <- request$input_references$state
    omic <- workflowActionSpec(request$operation)$omic_type
    display <- tryCatch(omicsFilterPreview(manager, omic, request$parameters$state, request$parameters$group),
        error = function(error) list(message = substr(conditionMessage(error), 1L, 1024L)))
    list(checkpoint = readWorkflowStateMetadata(manager, head)$data, reference = head, display = display)
}
