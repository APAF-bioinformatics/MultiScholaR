# KIT-168 airway preparation (ticket sections 4, 6.3 V5 and 12; KIT-159 7.8 step 5; KIT-295 4.5).
#
# Sourced by the harness in an isolated environment after the inputs are fetched and verified.
# Reads only the declared role of `inputs.tsv`; writes only under `work_dir`.
#
# The airway preparation is written once, here, in the ticket's declared form (V5, line 221 of
# the ticket snapshot): integer counts exported by this file, `GeneName` = Ensembl gene id,
# length = bases in the union of each gene's exons from `rowRanges`
# (`length_source = airway_rowRanges_union_exon`). KIT-297 (the transcriptomics stage) reads it
# and does not write a second one.
#
# Entry points (the harness contract):
#   prepareInputs(data_dir, work_dir)  one unit, the key universe, the count table, the design
#   buildTruth(data_dir)               the declared term and the declared genes (V5)
#   featureKey(feature_id, arm)        scoring key of a feature: the Ensembl id without version
# Helper for the KIT-295 ticket-side runner:
#   workflowCall(unit, route)          what valRunWorkflow needs for the unit
#
# Choices the ticket leaves open are marked "OPEN CHOICE" and listed in PREP-NOTES.md and in the
# last section of frozen-rules.md.

# ---------------------------------------------------------------------------------------------
# Constants (ticket 4, V5)
# ---------------------------------------------------------------------------------------------

INPUT_DATASET <- "airway"
INPUT_ROLE <- "airway_data"
INPUT_TARBALL <- "airway_1.32.0.tar.gz"

# OPEN CHOICE: the ticket (line 123) and KIT-295 4.5 write the member `airway/data/airway.rda`. The
# tar header of the tarball lists `airway/data/airway.RData` (and `airway/data/gse.rda`, another
# object), so the member of the object `airway` is `airway.RData`.
INPUT_MEMBER <- "airway/data/airway.RData"
OBJECT_NAME <- "airway"
COUNT_ASSAY <- "counts"

LENGTH_SOURCE <- "airway_rowRanges_union_exon"

# The package's eight samples: four cell lines, each untreated and dexamethasone (ticket V5;
# KIT-297 3.1, "confirmed by counting columns at preparation").
EXPECTED_SAMPLES <- 8L
EXPECTED_CELLS <- 4L

# OPEN CHOICE: the group labels. The ticket says "dexamethasone against untreated"; colData's `dex`
# holds "trt" and "untrt". The labels are written without a hyphen because a contrast is read as
# <group>-<group>.
DEX_GROUPS <- c(trt = "dex", untrt = "untrt")
CONTRAST <- "dex-untrt"

UNIT_ID <- "airway-full"

# V5: the declared term and the six declared genes, expected up (ticket line 221).
DECLARED_TERM <- "GO:0051384"
DECLARED_SYMBOLS <- c("FKBP5", "TSC22D3", "PER1", "KLF15", "ZBTB16", "DUSP1")

# OPEN CHOICE: the ticket gives the symbols, not their Ensembl ids; they are read from the object's
# rowData, from the first of these columns it has.
SYMBOL_COLUMNS <- c("symbol", "gene_name")

# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------

#' Abort with a classed condition (the harness's val_error family)
#' @noRd
abortPrep <- function(msg, class, .envir = parent.frame()) {
    cli::cli_abort(msg, class = c(class, "val_error"), .envir = .envir)
}

#' Write a tab-separated table with a header, no quotes and no row names
#' @noRd
writeTsv <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

#' The path of the object's file: the harness registry when it holds the member, else the folders
#' the harness extracts to, else the tarball (the member is extracted under a temporary folder)
#' @noRd
inputPath <- function(data_dir) {
    if (requireNamespace("msrval", quietly = TRUE)) {
        registered <- tryCatch(
            msrval::valInputPath(INPUT_ROLE, INPUT_MEMBER),
            val_input_undeclared = \(e) NULL
        )
        if (!is.null(registered)) {
            return(registered)
        }
    }
    members <- c(
        file.path(data_dir, INPUT_DATASET, paste0(INPUT_ROLE, "-members"), INPUT_MEMBER),
        file.path(data_dir, INPUT_DATASET, INPUT_MEMBER),
        file.path(data_dir, INPUT_MEMBER)
    )
    hit <- members[file.exists(members)]
    if (length(hit) > 0L) {
        return(hit[[1L]])
    }
    tarballs <- c(
        file.path(data_dir, INPUT_DATASET, INPUT_TARBALL),
        file.path(data_dir, "transcriptomics_airway", INPUT_TARBALL),
        file.path(data_dir, INPUT_TARBALL)
    )
    tarball <- tarballs[file.exists(tarballs)]
    if (length(tarball) == 0L) {
        abortPrep(
            "the input {INPUT_ROLE} ({INPUT_MEMBER}) is not under {data_dir}", "val_spec_invalid"
        )
    }
    exdir <- tempfile("airway-member-")
    dir.create(exdir)
    utils::untar(tarball[[1L]], files = INPUT_MEMBER, exdir = exdir, tar = "internal")
    path <- file.path(exdir, INPUT_MEMBER)
    if (!file.exists(path)) {
        abortPrep("the tarball holds no member {INPUT_MEMBER}", "val_spec_invalid")
    }
    path
}

#' Load the object `airway` (a RangedSummarizedExperiment) from its .RData file
#'
#' The Bioconductor classes are loaded first: they are in the lockfile as suggests-only packages.
#' @noRd
loadAirway <- function(path) {
    for (pkg in c("SummarizedExperiment", "GenomicRanges", "IRanges", "BiocGenerics")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            abortPrep("the package {pkg} is needed to read the airway object", "val_spec_invalid")
        }
    }
    env <- new.env(parent = emptyenv())
    objects <- load(path, envir = env)
    if (!OBJECT_NAME %in% objects) {
        abortPrep("{path} holds no object {OBJECT_NAME}", "val_spec_invalid")
    }
    se <- get(OBJECT_NAME, envir = env)
    if (!methods::is(se, "RangedSummarizedExperiment")) {
        abortPrep("the object {OBJECT_NAME} is not a RangedSummarizedExperiment", "val_spec_invalid")
    }
    se
}

#' The scoring key of a feature: the Ensembl gene id with a trailing `.<digits>` version removed
#' @noRd
stripVersion <- function(x) {
    sub("\\.[0-9]+$", "", trimws(as.character(x)))
}

#' The group pair of a `<group>-<group>` contrast
#' @noRd
contrastPairs <- function(contrasts) {
    lapply(contrasts, \(x) strsplit(x, "-", fixed = TRUE)[[1L]])
}

# ---------------------------------------------------------------------------------------------
# Counts, design, lengths (ticket V5)
# ---------------------------------------------------------------------------------------------

#' The integer count matrix of the object, refused unless it is a table of whole, finite,
#' non-negative counts with unique identifiers
#' @return Integer matrix, rows named by the Ensembl id without version.
#' @noRd
extractCounts <- function(se) {
    if (!COUNT_ASSAY %in% SummarizedExperiment::assayNames(se)) {
        abortPrep("the object has no assay {COUNT_ASSAY}", "val_spec_invalid")
    }
    m <- as.matrix(SummarizedExperiment::assay(se, COUNT_ASSAY))
    if (!is.numeric(m) || length(m) == 0L) {
        abortPrep("the assay {COUNT_ASSAY} is not a non-empty numeric matrix", "val_spec_invalid")
    }
    if (any(!is.finite(m)) || any(m < 0) || any(m != round(m))) {
        abortPrep("the counts are not whole, finite and non-negative", "val_spec_invalid")
    }
    if (max(m) > .Machine$integer.max) {
        abortPrep("a count exceeds the integer range", "val_spec_invalid")
    }
    ids <- stripVersion(rownames(m))
    if (is.null(rownames(m)) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        abortPrep(
            "the gene identifiers are missing, empty or not unique after removing the version",
            "val_spec_invalid"
        )
    }
    if (is.null(colnames(m))) {
        abortPrep("the count matrix has no column names", "val_spec_invalid")
    }
    storage.mode(m) <- "integer"
    rownames(m) <- ids
    m
}

#' The design of the object's colData (ticket V5): eight samples, four cell lines, each with one
#' dexamethasone and one untreated sample
#' @return data.frame(sample, group, replicate, cell); `sample` is the SRA run accession (OPEN
#'   CHOICE: unchanged), `replicate` the rank within the group in the object's column order.
#' @noRd
designFromColData <- function(col_data) {
    cd <- as.data.frame(col_data, stringsAsFactors = FALSE)
    absent <- setdiff(c("Run", "cell", "dex"), names(cd))
    if (length(absent) > 0L) {
        abortPrep("colData lacks the column(s) {paste(absent, collapse = ', ')}", "val_spec_invalid")
    }
    runs <- as.character(cd$Run)
    if (nrow(cd) != EXPECTED_SAMPLES || anyNA(runs) || anyDuplicated(runs)) {
        abortPrep(
            "colData does not hold {EXPECTED_SAMPLES} samples with distinct runs",
            "val_spec_invalid"
        )
    }
    dex <- as.character(cd$dex)
    if (!setequal(dex, names(DEX_GROUPS))) {
        abortPrep(
            "colData$dex does not hold exactly {paste(names(DEX_GROUPS), collapse = ' and ')}",
            "val_spec_invalid"
        )
    }
    group <- unname(DEX_GROUPS[dex])
    cell <- as.character(cd$cell)
    if (anyNA(cell) || length(unique(cell)) != EXPECTED_CELLS) {
        abortPrep("colData does not hold {EXPECTED_CELLS} cell lines", "val_spec_invalid")
    }
    if (any(table(cell, group) != 1L)) {
        abortPrep(
            "each cell line must hold exactly one dexamethasone and one untreated sample",
            "val_spec_invalid"
        )
    }
    data.frame(
        sample = runs,
        group = group,
        replicate = as.integer(stats::ave(seq_along(group), group, FUN = seq_along)),
        cell = cell,
        stringsAsFactors = FALSE
    )
}

#' Gene length: the bases in the union of each gene's exons (`length_source`
#' `airway_rowRanges_union_exon`), from the object's `rowRanges`, a GRangesList of exons per gene
#' @return Numeric vector named by the Ensembl id without version.
#' @noRd
geneLengths <- function(se) {
    ranges <- SummarizedExperiment::rowRanges(se)
    if (!methods::is(ranges, "GRangesList")) {
        abortPrep(
            "rowRanges is not a GRangesList of exons per gene: no exon union can be taken",
            "val_spec_invalid"
        )
    }
    union_exons <- IRanges::reduce(ranges)
    lengths <- as.numeric(sum(BiocGenerics::width(union_exons)))
    if (length(lengths) != length(ranges) || anyNA(lengths) || any(lengths <= 0)) {
        abortPrep("a gene has no exon bases, or its length is missing", "val_spec_invalid")
    }
    names(lengths) <- stripVersion(names(ranges))
    lengths
}

# ---------------------------------------------------------------------------------------------
# The key contract
# ---------------------------------------------------------------------------------------------

#' The scoring key of a feature of an arm (ticket 12: `featureKey` = Ensembl id without version)
#'
#' Every arm and the universe carry the same key, so `arm` does not change the mapping. An empty or
#' NA identifier is `unmapped` and keeps its own value as key.
#' @param feature_id Feature identifiers.
#' @param arm Arm id, or NA.
#' @return data.frame(key, status, reason).
#' @noRd
featureKey <- function(feature_id, arm) {
    ids <- as.character(feature_id)
    key <- stripVersion(ids)
    missing <- is.na(ids) | !nzchar(key)
    data.frame(
        key = ifelse(missing, ids, key),
        status = ifelse(missing, "unmapped", "ok"),
        reason = ifelse(missing, "no identifier", NA_character_),
        stringsAsFactors = FALSE
    )
}

# ---------------------------------------------------------------------------------------------
# Truth (V5)
# ---------------------------------------------------------------------------------------------

#' The Ensembl ids of the declared symbols, each found exactly once in the object's rowData
#' @return Character vector named by symbol.
#' @noRd
declaredGeneIds <- function(se) {
    rd <- as.data.frame(SummarizedExperiment::rowData(se), stringsAsFactors = FALSE)
    column <- intersect(SYMBOL_COLUMNS, names(rd))
    if (length(column) == 0L) {
        abortPrep(
            "rowData has none of the symbol columns {paste(SYMBOL_COLUMNS, collapse = ', ')}",
            "val_truth_invalid"
        )
    }
    symbols <- as.character(rd[[column[[1L]]]])
    ids <- stripVersion(rownames(se))
    vapply(DECLARED_SYMBOLS, \(s) {
        hit <- which(symbols == s)
        if (length(hit) != 1L) {
            abortPrep(
                "the declared gene {s} is found {length(hit)} times in rowData, not once",
                "val_truth_invalid"
            )
        }
        ids[[hit]]
    }, character(1L))
}

#' The truth of V5: the declared genes and the declared term, expected up in dexamethasone against
#' untreated (ticket line 221)
#'
#' `expected` is the direction (+1, up), not a log2 fold change. Gene-set membership of the term is
#' not part of the airway input; the genes of GO:0051384 come from the GMT or the table of gate F2.
#' @param data_dir The fetched inputs.
#' @return A named list of two tables, `declared_genes` and `declared_term`, with the columns the
#'   harness requires (`key`, `class`, `expected`, `truth_status`) and `symbol`.
#' @noRd
buildTruth <- function(data_dir) {
    se <- loadAirway(inputPath(data_dir))
    ids <- declaredGeneIds(se)
    list(
        declared_genes = data.frame(
            key = unname(ids), class = "declared_gene_up", expected = 1,
            truth_status = "scored", symbol = names(ids), stringsAsFactors = FALSE
        ),
        declared_term = data.frame(
            key = DECLARED_TERM, class = "declared_term_up", expected = 1,
            truth_status = "scored", symbol = NA_character_, stringsAsFactors = FALSE
        )
    )
}

# ---------------------------------------------------------------------------------------------
# prepareInputs
# ---------------------------------------------------------------------------------------------

#' Counts the preparation records (written to `prepare-counts.tsv`; nothing is printed)
#' @noRd
prepareCounts <- function(counts, design, lengths, declared) {
    data.frame(
        count = c(
            "samples", "cell_lines", "samples_dex", "samples_untrt", "genes", "genes_all_zero",
            "genes_with_length", "declared_genes_found"
        ),
        value = c(
            ncol(counts), length(unique(design$cell)), sum(design$group == "dex"),
            sum(design$group == "untrt"), nrow(counts), sum(rowSums(counts) == 0L),
            sum(!is.na(lengths[rownames(counts)])), length(declared)
        ),
        stringsAsFactors = FALSE
    )
}

#' Prepare the airway unit
#'
#' Writes under `work_dir`: `counts.tsv` (`GeneID`, `GeneName`, then one integer column per sample;
#' no `Length` column, because the transcriptomics import treats every other column as a sample),
#' `gene-lengths.tsv` (`GeneID`, `length`, `length_source`), `design.tsv`, `contrasts.tsv` and
#' `prepare-counts.tsv`. No gene is filtered: the route's own expression filter does that.
#' @param data_dir The fetched inputs.
#' @param work_dir The preparation's private folder.
#' @param datasets Only "airway" exists; the argument keeps the call shape of the other
#'   preparations.
#' @return list(units, features, counts): `units` one entry, `airway-full`; `features`
#'   data.frame(assay, feature_id); `counts` the table also written to `prepare-counts.tsv`.
#' @noRd
prepareInputs <- function(data_dir, work_dir, datasets = INPUT_DATASET) {
    checkmate::assert_subset(datasets, INPUT_DATASET, empty.ok = FALSE)
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    se <- loadAirway(inputPath(data_dir))
    design <- designFromColData(SummarizedExperiment::colData(se))
    counts <- extractCounts(se)
    if (!setequal(colnames(counts), design$sample)) {
        abortPrep("the count columns are not the runs of colData", "val_spec_invalid")
    }
    counts <- counts[, design$sample, drop = FALSE]
    lengths <- geneLengths(se)
    if (!setequal(names(lengths), rownames(counts))) {
        abortPrep("rowRanges and the count matrix hold different genes", "val_spec_invalid")
    }
    declared <- declaredGeneIds(se)
    ids <- rownames(counts)
    unit_dir <- file.path(work_dir, INPUT_DATASET, UNIT_ID)
    dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)
    counts_path <- file.path(unit_dir, "counts.tsv")
    lengths_path <- file.path(unit_dir, "gene-lengths.tsv")
    design_path <- file.path(unit_dir, "design.tsv")
    contrasts_path <- file.path(unit_dir, "contrasts.tsv")
    writeTsv(
        data.frame(GeneID = ids, GeneName = ids, counts, check.names = FALSE,
                   stringsAsFactors = FALSE),
        counts_path
    )
    writeTsv(
        data.frame(GeneID = ids, length = unname(lengths[ids]), length_source = LENGTH_SOURCE,
                   stringsAsFactors = FALSE),
        lengths_path
    )
    writeTsv(design, design_path)
    writeTsv(data.frame(contrast = CONTRAST), contrasts_path)
    summary <- prepareCounts(counts, design, lengths, declared)
    writeTsv(summary, file.path(work_dir, "prepare-counts.tsv"))
    unit <- list(
        dataset = INPUT_DATASET,
        unit = UNIT_ID,
        unit_role = "full",
        slot = NA_integer_,
        files = list(counts = counts_path, lengths = lengths_path),
        design = design,
        design_path = design_path,
        contrasts = CONTRAST,
        contrast_pairs = contrastPairs(CONTRAST),
        import_tool = "trx_counts",
        import_values = list(),
        assays = NULL,
        nuisance = "cell",
        length_source = LENGTH_SOURCE
    )
    list(
        units = stats::setNames(list(unit), UNIT_ID),
        features = data.frame(assay = "all", feature_id = ids, stringsAsFactors = FALSE),
        counts = summary
    )
}

#' What the KIT-295 ticket-side runner passes to `msrval::valRunWorkflow` for the unit
#'
#' The route is `trx_screen`. The arm (`arm`), the seed, `technical_replicates = FALSE` and the
#' nuisance factor of the option runs are the runner's; the harness's own cell runner reads the
#' unit (`import_tool`, `contrast_pairs`) as it does for the other preparations. No forced input
#' is declared by the ticket for this route.
#' @param unit The `airway-full` entry of `prepareInputs()$units`.
#' @param route "trx_screen".
#' @return list(script_args, files, design, forced_inputs) for `valActionScript()` and
#'   `valRunWorkflow()`.
#' @noRd
workflowCall <- function(unit, route = "trx_screen") {
    checkmate::assert_choice(route, "trx_screen")
    list(
        script_args = list(
            route = route,
            assays = unit$assays,
            import_tool = unit$import_tool,
            import_values = unit$import_values,
            contrasts = unit$contrast_pairs
        ),
        files = unit$files["counts"],
        design = unit$design[, c("sample", "group")],
        forced_inputs = list()
    )
}
