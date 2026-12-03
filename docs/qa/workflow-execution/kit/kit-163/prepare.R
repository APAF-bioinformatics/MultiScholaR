# KIT-163 preparation: Quartet RNA, SEQC and Schurch (ticket sections 4.3, 5.2, 5.10; KIT-297 3.2 to
# 3.4; KIT-295 4.5, 4.6, 16).
#
# Sourced by the harness in an isolated environment after the inputs are fetched and verified.
# Reads only the declared roles of `inputs.tsv`; writes only under `work_dir`. Every unit of the
# Quartet is derived from OMIX002254 (`not_permitted`): `work_dir` must be the runner's private
# folder, and only counts and hashes leave the job.
#
# Entry points (the harness contract):
#   prepareInputs(data_dir, work_dir, datasets)  units, key universe, counts record
#   buildTruth(data_dir, components, taqman_scale)  one truth table per contrast (ticket 5.2)
#   featureKey(feature_id, arm)                   scoring key of a feature (the identity here)
#   gsHoldout(unit)                               the per-draw hold-out gold standard (ticket 4.3)
# Helpers for the KIT-295 ticket-side runner:
#   workflowCall(unit, route)                     what valRunWorkflow needs for one unit
#   suppliedControls(feature_ids, unit)           ERCC controls from a pre-RUV state (KIT-295 4.6)
#
# Choices the ticket leaves open are marked "OPEN CHOICE" and listed in PREP-NOTES.md and in the
# last section of frozen-rules.md.

# ---------------------------------------------------------------------------------------------
# Constants (ticket 1.2, 4.1, 4.3, 5.2, 5.10; KIT-297 3)
# ---------------------------------------------------------------------------------------------

# The declared inputs: role, folder under the data directory, file (inputs.tsv).
INPUT_ROLES <- data.frame(
    role = c(
        "counts", "ref_fc", "ref_qc", "seqc_tarball", "primepcr",
        "wt_counts", "snf2_counts", "exclude", "gs_edgerglm", "gs_deseq2", "gs_limma"
    ),
    subdir = c(
        "transcriptomics_quartet", "transcriptomics_quartet/quartet-rseqc-report_v0.2.4",
        "transcriptomics_quartet/quartet-rseqc-report_v0.2.4", "transcriptomics_seqc",
        "transcriptomics_seqc", "transcriptomics_schurch", "transcriptomics_schurch",
        "transcriptomics_schurch", "transcriptomics_schurch/full_rep_gold_standards_R3.2.2",
        "transcriptomics_schurch/full_rep_gold_standards_R3.2.2",
        "transcriptomics_schurch/full_rep_gold_standards_R3.2.2"
    ),
    file = c(
        "OMIX002254-01.csv", "ref_data_fc_value.csv", "ref_data_qc_value.csv",
        "seqc_1.46.0.tar.gz", "GSE56457_SEQC_qPCR_GEOSub.txt.gz", "WT_countdata.tar.gz",
        "Snf2_countdata.tar.gz", "exclude.lst", "edgeRglm_package_default.txt",
        "deseq2_package_default.txt", "limma_package_default.txt"
    ),
    stringsAsFactors = FALSE
)

# Quartet (ticket 1.2): 252 libraries named <batch>_<donor>_<replicate>, 21 batches of
# <protocol>_<platform>_L<lab>_B<n>, four donors, three libraries each.
QUARTET_DONORS <- c("D5", "D6", "F7", "M8")
QUARTET_BATCH_PATTERN <- "^([PR])_(ILM|BGI)_L([0-9]+)_B([0-9]+)$"
QUARTET_LIBRARY_PATTERN <- "^([PR]_(?:ILM|BGI)_L[0-9]+_B[0-9]+)_(D5|D6|F7|M8)_([0-9]+)$"
QUARTET_BATCHES <- 21L
QUARTET_LIBRARIES <- 252L
QUARTET_REPLICATES <- 3L
# Pair classes by name (ticket 5.10; KIT-297 3.2), most specific first.
QUARTET_PAIR_CLASSES <- c("cross_time", "cross_laboratory", "cross_platform", "cross_protocol")
QUARTET_CONTRAST_DONORS <- c("D5", "F7", "M8")

# SEQC (ticket 4.3): six Illumina sites; columns (Sample)_(Replicate)_(Lane)_(FlowCell); samples
# A to D; libraries 1 to 4 are the primary set, library 5 is not prepared (ticket 1.3).
SEQC_SITES <- c("AGR", "BGI", "CNL", "COH", "MAY", "NVS")
SEQC_COLUMN_PATTERN <- "^([A-D])_([0-9]+)_([^_]+)_(.+)$"
SEQC_SAMPLES <- c("A", "B", "C", "D")
SEQC_LIBRARIES <- 1:4
SEQC_CONTRASTS <- c("A-B", "A-C", "C-D", "D-B")

# Schurch (ticket 4.3, 5.10; KIT-297 3.4)
SCHURCH_REPLICATES <- 48L
SCHURCH_KEPT <- c(WT = 42L, Snf2 = 44L)
SCHURCH_CONTRAST <- "Snf2-WT"
SCHURCH_SUMMARY_ROWS <- c("no_feature", "ambiguous", "too_low_aQual", "not_aligned",
                          "alignment_not_unique")
SCHURCH_DRAW_N <- 6L
SCHURCH_DRAWS <- 1:10
SCHURCH_SEED_BASE <- 1630000L
SCHURCH_SIGNIFICANCE <- 0.05
# Sign of YOR290C (SNF2, deleted in the mutant, so lower in Snf2) in a file that reads Snf2 minus WT
# (ticket F5). The fall-back sign of a file whose YOR290C value is absent or 0.00 is taken from its
# script: limma.R uses alphabetical levels, so WT minus Snf2 (ticket 1.2).
SCHURCH_SENTINEL <- "YOR290C"
SCHURCH_SCRIPT_SIGN <- c(gs_edgerglm = 1, gs_deseq2 = 1, gs_limma = -1)

# qPCR truth classes (ticket 5.2): qPCR-DE above 1 log2 and near-equal below 0.2, each centred.
QPCR_DE <- 1
QPCR_NEAR_EQUAL <- 0.2
PRIMEPCR_CQ_LIMIT <- 35

# Data sets of KIT-297 3.2 to 3.4, in the order of the smallest first (the lifecycle's choice of
# unit is the runner's, KIT-295 7.1).
DATASETS <- c(
    "quartet_batch", "seqc", "schurch_n6", "schurch_full", "quartet_bal", "quartet_pairs"
)

# Process state: the SEQC objects are read once per process (a 188 MB tarball).
.k163 <- new.env(parent = emptyenv())
.k163$seqc <- NULL

# ---------------------------------------------------------------------------------------------
# Conditions and paths
# ---------------------------------------------------------------------------------------------

#' Abort with a classed condition (the harness's val_error family; ticket 7.4)
#' @noRd
abortPrep <- function(msg, class, .envir = parent.frame()) {
    cli::cli_abort(msg, class = c(class, "val_error"), .envir = .envir)
}

#' The path of a declared input: the harness registry when it holds the role, else the folder
#' @noRd
inputPath <- function(role, data_dir) {
    if (requireNamespace("msrval", quietly = TRUE)) {
        registered <- tryCatch(
            msrval::valInputPath(role),
            val_input_undeclared = \(e) NULL
        )
        if (!is.null(registered)) {
            return(registered)
        }
    }
    row <- INPUT_ROLES[INPUT_ROLES$role == role, , drop = FALSE]
    if (nrow(row) != 1L) {
        abortPrep("no input role {role}", "val_spec_invalid")
    }
    candidates <- c(file.path(data_dir, row$subdir, row$file), file.path(data_dir, row$file))
    hit <- candidates[file.exists(candidates)]
    if (length(hit) == 0L) {
        file <- row$file
        abortPrep("the input {role} ({file}) is not under {data_dir}", "val_spec_invalid")
    }
    hit[[1L]]
}

#' Write a tab-separated table with a header, no quotes and no row names
#' @noRd
writeTsv <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

#' The contrasts of a unit as workflow pairs (group 1, group 2)
#' @noRd
contrastPairs <- function(contrasts) {
    lapply(strsplit(contrasts, "-", fixed = TRUE), \(p) c(p[[1L]], p[[2L]]))
}

#' Write one unit's counts, design and contrasts and return its entry for the harness
#'
#' `counts.tsv`: `GeneID`, `GeneName` (the id where the source has no name, ticket 4.3), then one
#' column per design row, in design order. No gene is filtered, no count rounded (ticket 4.3).
#' @param unit_id,dataset_id Unit and data set ids.
#' @param design data.frame(sample, group, ...) with the extra columns the unit carries; `sample` is
#'   the count column.
#' @param counts Numeric matrix, genes in rows, columns named by sample.
#' @param gene_id,gene_name Character vectors, one per row of `counts`.
#' @param contrasts `<group>-<group>` strings.
#' @param work_dir The preparation's work folder.
#' @param seed The unit's draw seed, or NA.
#' @param extra Named list of further fields of the entry.
#' @noRd
writeCountsUnit <- function(unit_id, dataset_id, design, counts, gene_id, gene_name, contrasts,
                            work_dir, seed = NA_integer_, extra = list()) {
    unit_dir <- file.path(work_dir, dataset_id, unit_id)
    dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)
    table <- data.frame(GeneID = gene_id, GeneName = gene_name, stringsAsFactors = FALSE)
    table <- cbind(table, as.data.frame(counts[, design$sample, drop = FALSE], check.names = FALSE))
    counts_path <- file.path(unit_dir, "counts.tsv")
    design_path <- file.path(unit_dir, "design.tsv")
    contrasts_path <- file.path(unit_dir, "contrasts.tsv")
    data.table::fwrite(table, counts_path, sep = "\t", quote = FALSE)
    writeTsv(design, design_path)
    writeTsv(data.frame(contrast = contrasts), contrasts_path)
    c(
        list(
            dataset = dataset_id,
            unit = unit_id,
            unit_role = "full",
            files = list(counts = counts_path),
            design = design,
            design_path = design_path,
            contrasts = contrasts,
            contrast_pairs = contrastPairs(contrasts),
            import_tool = "trx_counts",
            import_values = list(),
            assays = NULL,
            seed = seed
        ),
        extra
    )
}

#' A whole-number check that records the count of offending cells instead of refusing (the
#' workflow's own import refuses fractional counts, ticket 1.1; F1 is the ticket's gate)
#' @noRd
countNonWhole <- function(x) {
    sum(is.finite(x) & x != round(x)) + sum(!is.finite(x))
}

# ---------------------------------------------------------------------------------------------
# Quartet RNA (ticket 4.3 Quartet; KIT-297 3.2)
# ---------------------------------------------------------------------------------------------

#' Parse the 252 library names into batch, donor and replicate; refuse unless the design is the
#' deposit's (21 batches, four donors, three libraries each)
#' @param libraries Character vector of the count columns.
#' @return data.frame(library, batch, donor, replicate, protocol, platform, lab, time).
#' @noRd
parseQuartetLibraries <- function(libraries, n_batches = QUARTET_BATCHES) {
    checkmate::assert_character(libraries, any.missing = FALSE, min.len = 1L)
    hits <- regmatches(libraries, regexec(QUARTET_LIBRARY_PATTERN, libraries, perl = TRUE))
    bad <- lengths(hits) == 0L
    if (any(bad)) {
        n_bad <- sum(bad)
        first_bad <- libraries[bad][[1L]]
        abortPrep(
            "{n_bad} library name(s) do not match <batch>_<donor>_<replicate>; first: {first_bad}",
            "val_spec_invalid"
        )
    }
    if (anyDuplicated(libraries)) {
        abortPrep("a library name is repeated", "val_spec_invalid")
    }
    parts <- do.call(rbind, hits)
    batch <- parts[, 2L]
    meta <- do.call(rbind, regmatches(batch, regexec(QUARTET_BATCH_PATTERN, batch)))
    out <- data.frame(
        library = libraries, batch = batch, donor = parts[, 3L],
        replicate = as.integer(parts[, 4L]), protocol = meta[, 2L], platform = meta[, 3L],
        lab = as.integer(meta[, 4L]), time = as.integer(meta[, 5L]), stringsAsFactors = FALSE
    )
    cells <- table(out$batch, out$donor)
    if (nrow(cells) != n_batches || any(cells != QUARTET_REPLICATES) ||
        !setequal(colnames(cells), QUARTET_DONORS)) {
        abortPrep(
            "the libraries are not {n_batches} batches x {length(QUARTET_DONORS)} donors x {QUARTET_REPLICATES} libraries",
            "val_spec_invalid"
        )
    }
    out
}

#' The class of a pair of batches by name (ticket 5.10): protocol differs, else platform differs,
#' else laboratory differs, else (same laboratory, different batch) time
#' @param a,b Batch names.
#' @noRd
quartetPairClass <- function(a, b) {
    pa <- regmatches(a, regexec(QUARTET_BATCH_PATTERN, a))[[1L]]
    pb <- regmatches(b, regexec(QUARTET_BATCH_PATTERN, b))[[1L]]
    if (length(pa) == 0L || length(pb) == 0L) {
        abortPrep("a batch name does not match <protocol>_<platform>_L<lab>_B<n>", "val_spec_invalid")
    }
    if (pa[[2L]] != pb[[2L]]) {
        "cross_protocol"
    } else if (pa[[3L]] != pb[[3L]]) {
        "cross_platform"
    } else if (pa[[4L]] != pb[[4L]]) {
        "cross_laboratory"
    } else {
        "cross_time"
    }
}

#' The pair of each class: the first, in lexicographic order of the two batch names (the first
#' name is `a`), that satisfies the class (KIT-297 3.2). Refuses a class with no pair.
#' @return data.frame(class, a, b).
#' @noRd
quartetPairs <- function(batches) {
    batches <- sort(unique(batches), method = "radix")
    combos <- utils::combn(batches, 2L)
    classes <- vapply(seq_len(ncol(combos)), \(i) quartetPairClass(combos[1L, i], combos[2L, i]),
                      character(1L))
    first <- match(QUARTET_PAIR_CLASSES, classes)
    if (anyNA(first)) {
        missing_class <- paste(QUARTET_PAIR_CLASSES[is.na(first)], collapse = ", ")
        abortPrep("no pair of batches satisfies the class(es): {missing_class}", "val_spec_invalid")
    }
    data.frame(
        class = QUARTET_PAIR_CLASSES, a = combos[1L, first], b = combos[2L, first],
        stringsAsFactors = FALSE
    )
}

#' The design of a Quartet unit from library rows: sample = the count column, group = the donor
#' (the batch is a column read by scoring only, never passed to the workflow, ticket 4.3)
#' @noRd
quartetDesign <- function(rows, groups = rows$donor) {
    out <- data.frame(
        sample = rows$library, group = groups, replicate = rows$replicate, batch = rows$batch,
        stringsAsFactors = FALSE
    )
    out[order(match(out$group, unique(out$group)), out$batch, out$replicate), , drop = FALSE]
}

#' The library quality labels of the v0.2.4 reference: batch to "High quality" or not
#' @noRd
readQuartetQuality <- function(data_dir) {
    qc <- utils::read.csv(inputPath("ref_qc", data_dir), stringsAsFactors = FALSE)
    if (!all(c("batch", "Quality") %in% names(qc))) {
        abortPrep("ref_data_qc_value.csv has no batch and Quality columns", "k163_input_unparseable")
    }
    stats::setNames(qc$Quality == "High quality", qc$batch)
}

#' Read the Quartet count matrix: the ids, the matrix and the record of its shape
#' @return list(ids, counts, libraries, record).
#' @noRd
readQuartetCounts <- function(data_dir) {
    raw <- data.table::fread(
        inputPath("counts", data_dir), data.table = FALSE, check.names = FALSE,
        showProgress = FALSE
    )
    names(raw)[[1L]] <- "GeneID"
    ids <- as.character(raw$GeneID)
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        abortPrep("the Quartet gene ids hold an NA, an empty or a repeated id", "k163_input_unparseable")
    }
    counts <- as.matrix(raw[, -1L, drop = FALSE])
    storage.mode(counts) <- "double"
    rownames(counts) <- ids
    record <- c(
        quartet_libraries = ncol(counts),
        quartet_rows = nrow(counts),
        quartet_rows_ercc_named = sum(grepl("^ERCC-", ids)),
        quartet_rows_not_ensembl = sum(!grepl("^ENSG[0-9]{11}$", ids)),
        quartet_cells_not_whole = countNonWhole(counts),
        quartet_rows_five_digit = as.integer(nrow(counts) >= 10000L)
    )
    list(ids = ids, counts = counts, libraries = colnames(counts), record = record)
}

#' The Quartet units of the requested data sets
#'
#' `quartet_batch`: each batch alone, D5 against D6, 3 against 3 (21 units, `qbatch-<batch>`).
#' `quartet_bal`: every batch, donors D5 and D6, 126 libraries, one unit (`qbal`).
#' `quartet_pairs`: the pair of each class, D6 from the first batch `a`, the other donor from the
#' second `b` (OPEN CHOICE: the ticket says "D6 from batch A, the other donor from batch B"; A is
#' read as the lexicographically first name), against the contrasts D5, F7 and M8 (12 units,
#' `qpair-<class>-<donor>`).
#' @noRd
quartetUnits <- function(datasets, q, parsed, quality, work_dir) {
    parsed$reference_batch <- unname(quality[parsed$batch])
    ids <- q$ids
    unitOf <- \(unit_id, dataset_id, rows, groups, contrasts) {
        design <- quartetDesign(rows, groups)
        design$reference_batch <- parsed$reference_batch[match(design$sample, parsed$library)]
        writeCountsUnit(
            unit_id, dataset_id, design, q$counts, ids, ids, contrasts, work_dir,
            extra = list(ercc_ids = ids[grepl("^ERCC-", ids)])
        )
    }
    units <- list()
    if ("quartet_batch" %in% datasets) {
        for (batch in sort(unique(parsed$batch), method = "radix")) {
            rows <- parsed[parsed$batch == batch & parsed$donor %in% c("D5", "D6"), ]
            id <- paste0("qbatch-", batch)
            units[[id]] <- unitOf(id, "quartet_batch", rows, rows$donor, "D5-D6")
        }
    }
    if ("quartet_bal" %in% datasets) {
        rows <- parsed[parsed$donor %in% c("D5", "D6"), ]
        units[["qbal"]] <- unitOf("qbal", "quartet_bal", rows, rows$donor, "D5-D6")
    }
    if ("quartet_pairs" %in% datasets) {
        pairs <- quartetPairs(parsed$batch)
        for (i in seq_len(nrow(pairs))) {
            for (donor in QUARTET_CONTRAST_DONORS) {
                rows <- rbind(
                    parsed[parsed$batch == pairs$a[[i]] & parsed$donor == "D6", ],
                    parsed[parsed$batch == pairs$b[[i]] & parsed$donor == donor, ]
                )
                id <- sprintf("qpair-%s-%s", pairs$class[[i]], donor)
                units[[id]] <- unitOf(id, "quartet_pairs", rows, rows$donor, paste0(donor, "-D6"))
            }
        }
    }
    units
}

#' The Quartet reference tables of the v0.2.4 file, one per contrast X-D6 (ticket 5.2)
#'
#' R+ (`DEGtype` up or down): class `changed`, expected `meanlogFC`, with the direction. Rr (a
#' reference value and `non-DEG`): class `reference_negative`, expected `meanlogFC`; **not nulls**
#' (ticket 5.2). `conflicting` and genes without a reference value: truth_status `excluded`.
#' @param ref The v0.2.4 table (gene, compare, medianP, meanlogFC, DEGtype).
#' @param universe The gene ids of the count matrix.
#' @return Named list of data frames, columns key, class, expected, direction, truth_status, reason.
#' @noRd
quartetTruthTables <- function(ref, universe) {
    if (!all(c("gene", "compare", "meanlogFC", "DEGtype") %in% names(ref))) {
        abortPrep("ref_data_fc_value.csv lacks gene, compare, meanlogFC or DEGtype", "k163_input_unparseable")
    }
    donor <- sub("^.*?(D5|F7|M8).*$", "\\1", as.character(ref$compare), perl = TRUE)
    donor[!donor %in% QUARTET_CONTRAST_DONORS] <- NA_character_
    type <- tolower(trimws(as.character(ref$DEGtype)))
    kind <- ifelse(grepl("^up", type), "up", ifelse(grepl("^down", type), "down",
        ifelse(grepl("^conflict", type), "conflicting", ifelse(grepl("^non", type), "non_deg", NA))))
    if (anyNA(donor) || anyNA(kind)) {
        abortPrep("a compare or DEGtype value of the reference is not recognised", "k163_input_unparseable")
    }
    tables <- lapply(QUARTET_CONTRAST_DONORS, \(x) {
        sel <- ref[donor == x, , drop = FALSE]
        sel_kind <- kind[donor == x]
        if (anyDuplicated(sel$gene)) {
            abortPrep("a gene is repeated within contrast {x} of the reference", "k163_input_unparseable")
        }
        keys <- union(universe, as.character(sel$gene))
        at <- match(keys, as.character(sel$gene))
        k <- sel_kind[at]
        out <- data.frame(
            key = keys, class = NA_character_, expected = NA_real_, direction = NA_character_,
            truth_status = "excluded", reason = "no reference value", stringsAsFactors = FALSE
        )
        positive <- !is.na(k) & k %in% c("up", "down")
        negative <- !is.na(k) & k == "non_deg"
        out$class[positive] <- "changed"
        out$direction[positive] <- k[positive]
        out$class[negative] <- "reference_negative"
        scored <- positive | negative
        out$expected[scored] <- sel$meanlogFC[at][scored]
        out$truth_status[scored] <- "scored"
        out$reason[scored] <- NA_character_
        conflicting <- !is.na(k) & k == "conflicting"
        out$reason[conflicting] <- "conflicting reference calls"
        out
    })
    stats::setNames(tables, paste0(QUARTET_CONTRAST_DONORS, "-D6"))
}

# ---------------------------------------------------------------------------------------------
# SEQC (ticket 4.3 SEQC, 5.2; KIT-297 3.3)
# ---------------------------------------------------------------------------------------------

#' Read the objects of the `seqc` tarball without installing it (ticket F4): the `data/*` files are
#' extracted and loaded; the per-site tables and `taqman` are returned.
#' @return list(sites = named list of tables, taqman).
#' @noRd
readSeqcObjects <- function(data_dir) {
    if (!is.null(.k163$seqc)) {
        return(.k163$seqc)
    }
    tarball <- inputPath("seqc_tarball", data_dir)
    members <- utils::untar(tarball, list = TRUE)
    wanted <- grep("(^|/)data/[^/]+\\.(rda|RData|rdata|Rdata)$", members, value = TRUE)
    if (length(wanted) == 0L) {
        abortPrep("the seqc tarball holds no data/*.rda file", "k163_input_unparseable")
    }
    exdir <- tempfile("k163-seqc-")
    dir.create(exdir)
    on.exit(unlink(exdir, recursive = TRUE), add = TRUE)
    utils::untar(tarball, files = wanted, exdir = exdir)
    env <- new.env(parent = emptyenv())
    for (file in wanted) {
        load(file.path(exdir, file), envir = env)
    }
    names_needed <- c(paste0("ILM_refseq_gene_", SEQC_SITES), "taqman")
    missing_objects <- setdiff(names_needed, ls(env))
    if (length(missing_objects) > 0L) {
        what <- paste(missing_objects, collapse = ", ")
        abortPrep("the seqc tarball lacks the object(s): {what}", "k163_input_unparseable")
    }
    out <- list(
        sites = stats::setNames(
            lapply(paste0("ILM_refseq_gene_", SEQC_SITES), \(n) get(n, envir = env)), SEQC_SITES
        ),
        taqman = get("taqman", envir = env)
    )
    .k163$seqc <- out
    out
}

#' Is a flag column true? Logical as is, numeric non-zero, text "TRUE", "T", "1", "YES" or "ERCC"
#' (OPEN CHOICE: the ticket says "ERCC flag" and gives no coding)
#' @noRd
flagTrue <- function(x) {
    if (is.logical(x)) {
        return(x %in% TRUE)
    }
    if (is.numeric(x)) {
        return(!is.na(x) & x != 0)
    }
    toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES", "ERCC")
}

#' Parse one site's table: the annotation columns (id first, symbol, length, ERCC flag) and the
#' count columns named (Sample)_(Replicate)_(Lane)_(FlowCell)
#'
#' OPEN CHOICE: the ticket gives the order "Entrez id, symbol, gene length, ERCC flag", not the
#' column names. The id is the first annotation column; the symbol the first whose name holds
#' "symbol" or "name", else the second; the ERCC flag the one whose name holds "ercc".
#' @return list(ids, symbols, ercc_flag, columns, counts).
#' @noRd
parseSeqcSite <- function(tab, site) {
    tab <- as.data.frame(tab, stringsAsFactors = FALSE, check.names = FALSE)
    cols <- names(tab)
    hits <- regmatches(cols, regexec(SEQC_COLUMN_PATTERN, cols))
    is_count <- lengths(hits) > 0L
    annotation <- cols[!is_count]
    if (length(annotation) < 2L || !any(is_count)) {
        abortPrep("the {site} table has no annotation columns or no count columns", "k163_input_unparseable")
    }
    cand <- which(grepl("symbol|name", annotation[-1L], ignore.case = TRUE))
    symbol_col <- if (length(cand) > 0L) annotation[[cand[[1L]] + 1L]] else annotation[[2L]]
    ercc_at <- grep("ercc", annotation, ignore.case = TRUE)
    parts <- do.call(rbind, hits[is_count])
    columns <- data.frame(
        column = cols[is_count], sample = parts[, 2L], library = as.integer(parts[, 3L]),
        lane = parts[, 4L], flowcell = parts[, 5L], stringsAsFactors = FALSE
    )
    counts <- as.matrix(tab[, columns$column, drop = FALSE])
    storage.mode(counts) <- "double"
    symbols <- as.character(tab[[symbol_col]])
    ids <- trimws(as.character(tab[[annotation[[1L]]]]))
    # OPEN CHOICE: a row without an Entrez id (an ERCC spike-in) takes its symbol as id.
    blank <- is.na(ids) | !nzchar(ids) | ids == "NA"
    ids[blank] <- symbols[blank]
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        abortPrep("the {site} gene ids hold an NA, an empty or a repeated id", "k163_input_unparseable")
    }
    symbols[is.na(symbols) | !nzchar(symbols)] <- ids[is.na(symbols) | !nzchar(symbols)]
    rownames(counts) <- ids
    list(
        ids = ids, symbols = symbols,
        ercc_flag = if (length(ercc_at) > 0L) flagTrue(tab[[annotation[[ercc_at[[1L]]]]]]) else
            rep(FALSE, length(ids)),
        columns = columns, counts = counts
    )
}

#' The SEQC unit of one site: samples A to D, libraries 1 to 4, every lane and flow cell a column,
#' `tech_rep_group` = site_sample_library so the workflow sums the lanes (ticket 1.3, 4.3)
#' @noRd
seqcSiteUnit <- function(site, parsed, work_dir) {
    cols <- parsed$columns
    keep <- cols$sample %in% SEQC_SAMPLES & cols$library %in% SEQC_LIBRARIES
    cols <- cols[keep, , drop = FALSE]
    libraries <- unique(paste(cols$sample, cols$library))
    if (length(libraries) != length(SEQC_SAMPLES) * length(SEQC_LIBRARIES)) {
        n_found <- length(libraries)
        abortPrep("site {site} holds {n_found} libraries of A to D, 1 to 4; 16 expected", "k163_input_unparseable")
    }
    cols <- cols[order(cols$sample, cols$library, cols$lane, cols$flowcell, method = "radix"), ]
    design <- data.frame(
        sample = cols$column, group = cols$sample,
        tech_rep_group = paste(site, cols$sample, cols$library, sep = "_"),
        library = cols$library, lane = cols$lane, flowcell = cols$flowcell,
        stringsAsFactors = FALSE
    )
    id <- paste0("seqc-", site)
    writeCountsUnit(
        id, "seqc", design, parsed$counts, parsed$ids, parsed$symbols, SEQC_CONTRASTS, work_dir,
        extra = list(
            site = site,
            ercc_ids = parsed$ids[parsed$ercc_flag | grepl("^ERCC-", parsed$ids)]
        )
    )
}

#' Counts of one site for the record: rows, ERCC rows by the flag and by name, libraries 1 to 4 and
#' the columns of library 5 and above (not prepared)
#' @noRd
seqcSiteRecord <- function(site, parsed) {
    cols <- parsed$columns
    stats::setNames(
        c(
            length(parsed$ids), sum(parsed$ercc_flag), sum(grepl("^ERCC-", parsed$ids)),
            length(unique(paste(cols$sample, cols$library)[cols$library %in% SEQC_LIBRARIES])),
            sum(cols$library > max(SEQC_LIBRARIES))
        ),
        paste0("seqc_", site, c("_rows", "_rows_ercc_flag", "_rows_ercc_named", "_libraries_1to4",
                               "_columns_library5_up"))
    )
}

#' qPCR classes of a truth value (ticket 5.2): truth centred on its median over the kept genes;
#' `changed` above 1, `near_equal` below 0.2, otherwise `grey` (counted). Near-equal genes are not
#' nulls.
#' @return data.frame(centred, class, truth_status).
#' @noRd
qpcrClasses <- function(truth) {
    centred <- truth - stats::median(truth)
    class <- ifelse(abs(centred) > QPCR_DE, "changed",
        ifelse(abs(centred) < QPCR_NEAR_EQUAL, "near_equal", "grey"))
    data.frame(
        centred = centred, class = class,
        truth_status = ifelse(class == "grey", "grey", "scored"), stringsAsFactors = FALSE
    )
}

#' The qPCR truth table over the kept assays, keys the Entrez id (assays sharing an id are
#' `ambiguous`, excluded and counted by the caller)
#' @param key,truth Entrez id and truth value per kept assay.
#' @noRd
qpcrTable <- function(key, truth) {
    classes <- qpcrClasses(truth)
    data.frame(
        key = key, class = ifelse(classes$class == "grey", NA_character_, classes$class),
        expected = truth, expected_centred = classes$centred, truth_status = classes$truth_status,
        reason = ifelse(classes$class == "grey", "between 0.2 and 1 log2 after centring", NA_character_),
        stringsAsFactors = FALSE
    )
}

#' Columns of a table matching a pattern, refusing when the count is not the expected one
#' @noRd
findColumns <- function(cols, pattern, what, n_expected = NULL) {
    hit <- grep(pattern, cols, perl = TRUE, value = TRUE)
    if (length(hit) == 0L || (!is.null(n_expected) && length(hit) != n_expected)) {
        found <- length(hit)
        abortPrep("{what}: {found} column(s) match {pattern}", "k163_input_unparseable")
    }
    hit
}

#' The TaqMan truth for A against B (ticket 5.2)
#'
#' Per gene y_A is the mean of log2(value) over the A replicates called present, y_B likewise;
#' kept: present in at least 3 of 4 A and 3 of 4 B replicates (a value of 0 or less is not present)
#' and an Entrez id that no other kept assay carries. t = y_A - y_B for expression values; for
#' cycle numbers the sign is reversed (t = y_B - y_A, ticket F4).
#'
#' OPEN CHOICE: the ticket names the contents (Entrez id, symbol, expression values and detection
#' calls of four replicates of A to D), not the columns. Assumed: the id is the first column;
#' expression columns match `^[A-D][_.]?[1-4](_value)?$` (the deposit names them A1_value to D4_value, detection A1_detection with levels A and P); detection calls `^[A-D][_.]?[1-4][_.]?(dc|call|det...)`
#' with "P", TRUE or 1 meaning present. A table that does not parse refuses.
#' @param taqman The `taqman` object.
#' @param scale "expression" or "cycle".
#' @return list(table, record).
#' @noRd
taqmanTruth <- function(taqman, scale = c("expression", "cycle")) {
    scale <- match.arg(scale)
    tab <- as.data.frame(taqman, stringsAsFactors = FALSE, check.names = FALSE)
    cols <- names(tab)
    value_cols <- findColumns(cols, "^[A-D][_.]?[1-4](?:_value)?$", "TaqMan expression values", 16L)   # the deposited columns are A1_value ... D4_value, with A1_detection (A or P) beside them (KIT-295 first real call, 2026-12-03)
    call_cols <- findColumns(
        cols, "^[A-D][_.]?[1-4][_.]?(?:[Dd][Cc]|[Cc]all|[Dd]et\\w*)$", "TaqMan detection calls", 16L
    )
    sample_of <- \(x) substr(x, 1L, 1L)
    rep_of <- \(x) as.integer(sub("^[A-D][_.]?([1-4]).*$", "\\1", x))
    values <- as.matrix(tab[, value_cols, drop = FALSE])
    storage.mode(values) <- "double"
    calls <- tab[, call_cols, drop = FALSE]
    present_cell <- vapply(seq_along(call_cols), \(j) {
        x <- calls[[j]]
        p <- if (is.logical(x)) x else if (is.numeric(x)) x == 1 else
            toupper(substr(trimws(as.character(x)), 1L, 1L)) %in% c("P", "T", "1")
        p %in% TRUE
    }, logical(nrow(tab)))
    # align the call columns to the value columns by sample and replicate
    at <- match(paste0(sample_of(value_cols), rep_of(value_cols)),
                paste0(sample_of(call_cols), rep_of(call_cols)))
    present <- present_cell[, at, drop = FALSE] & is.finite(values) & values > 0
    ymean <- \(s) {
        sel <- sample_of(value_cols) == s
        v <- ifelse(
            present[, sel, drop = FALSE], suppressWarnings(log2(values[, sel, drop = FALSE])),
            NA_real_
        )
        list(y = rowMeans(v, na.rm = TRUE), n = rowSums(present[, sel, drop = FALSE]))
    }
    a <- ymean("A")
    b <- ymean("B")
    kept <- a$n >= 3L & b$n >= 3L
    ids <- trimws(as.character(tab[[1L]]))
    kept <- kept & !is.na(ids) & nzchar(ids)
    shared <- ids %in% ids[kept][duplicated(ids[kept])]
    truth <- if (scale == "expression") a$y - b$y else b$y - a$y
    use <- kept & !shared
    list(
        table = qpcrTable(ids[use], truth[use]),
        record = c(
            seqc_taqman_assays = nrow(tab), seqc_taqman_kept = sum(use),
            seqc_taqman_shared_id_excluded = sum(kept & shared)
        )
    )
}

#' The PrimePCR truth for A against B: assays with Cq below 35 in A and in B; t = Cq_B - Cq_A
#' (ticket 5.2). OPEN CHOICE: the Cq columns match `^SEQC_RTPCR_[A-D]` (several per sample are
#' averaged) and the key is the first column named entrez, geneid or gene_id; refuses otherwise.
#' @param path The GSE56457 table.
#' @return list(table, record).
#' @noRd
primepcrTruth <- function(path) {
    tab <- utils::read.delim(
        path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", "", "Undetermined")
    )
    cols <- names(tab)
    key_col <- cols[grepl("^(entrez|geneid|gene_id)", cols, ignore.case = TRUE)][1L]
    if (is.na(key_col)) {
        abortPrep("the PrimePCR table has no Entrez id column", "k163_input_unparseable")
    }
    cq_cols <- findColumns(cols, "^SEQC_RTPCR_[A-D]", "PrimePCR Cq values")
    sample_of <- sub("^SEQC_RTPCR_([A-D]).*$", "\\1", cq_cols)
    cq <- \(s) {
        sel <- cq_cols[sample_of == s]
        rowMeans(do.call(cbind, lapply(tab[sel], as.numeric)), na.rm = TRUE)
    }
    cq_a <- cq("A")
    cq_b <- cq("B")
    ids <- trimws(as.character(tab[[key_col]]))
    kept <- is.finite(cq_a) & is.finite(cq_b) & cq_a < PRIMEPCR_CQ_LIMIT & cq_b < PRIMEPCR_CQ_LIMIT &
        !is.na(ids) & nzchar(ids)
    shared <- ids %in% ids[kept][duplicated(ids[kept])]
    use <- kept & !shared
    list(
        table = qpcrTable(ids[use], (cq_b - cq_a)[use]),
        record = c(
            seqc_primepcr_assays = nrow(tab), seqc_primepcr_kept = sum(use),
            seqc_primepcr_shared_id_excluded = sum(kept & shared)
        )
    )
}

# ---------------------------------------------------------------------------------------------
# Schurch (ticket 4.3 Schurch, 5.2, 5.10; KIT-297 3.4)
# ---------------------------------------------------------------------------------------------

#' Read one strain's 48 count files from its tarball: two columns (gene, count), no header
#' (htseq style); the replicate id is the member name's `WT_rep<NN>` or `Snf2_rep<NN>`
#' @param path The tarball.
#' @param strain "WT" or "Snf2".
#' @return list(counts, summary_rows_dropped, ercc_rows).
#' @noRd
readSchurchStrain <- function(path, strain) {
    exdir <- tempfile("k163-schurch-")
    dir.create(exdir)
    on.exit(unlink(exdir, recursive = TRUE), add = TRUE)
    utils::untar(path, exdir = exdir)
    files <- sort(list.files(exdir, pattern = "\\.gbgout$", recursive = TRUE, full.names = TRUE),
                  method = "radix")
    if (length(files) != SCHURCH_REPLICATES) {
        n_files <- length(files)
        abortPrep("{strain}: {n_files} count files; 48 expected", "k163_input_unparseable")
    }
    reps <- sub(paste0("^(", strain, "_rep[0-9]+)_.*$"), "\\1", basename(files))
    if (!all(grepl(paste0("^", strain, "_rep[0-9]+$"), reps)) || anyDuplicated(reps)) {
        abortPrep("{strain}: a count file name is not {strain}_rep<NN>_...", "k163_input_unparseable")
    }
    tables <- lapply(files, utils::read.delim, header = FALSE, quote = "", stringsAsFactors = FALSE,
                     col.names = c("gene", "count"))
    genes <- tables[[1L]]$gene
    if (!all(vapply(tables, \(t) identical(t$gene, genes), logical(1L)))) {
        abortPrep("{strain}: the count files do not hold the same genes in the same order", "k163_input_unparseable")
    }
    counts <- vapply(tables, \(t) as.double(t$count), numeric(length(genes)))
    dimnames(counts) <- list(genes, reps)
    if (anyDuplicated(genes)) {
        abortPrep("{strain}: a gene id is repeated", "k163_input_unparseable")
    }
    summary_rows <- startsWith(genes, "__") | genes %in% SCHURCH_SUMMARY_ROWS
    list(
        counts = counts[!summary_rows, order(as.integer(sub("^.*_rep", "", reps))), drop = FALSE],
        summary_rows_dropped = sum(summary_rows), ercc_rows = sum(grepl("^ERCC-", genes))
    )
}

#' The replicate ids of the authors' exclusion list (`WT_rep<NN>` and `Snf2_rep<NN>` at the start of
#' a line)
#' @noRd
readSchurchExclude <- function(path) {
    lines <- readLines(path, warn = FALSE)
    unique(unlist(regmatches(lines, regexpr("^(WT|Snf2)_rep[0-9]+", lines)), use.names = FALSE))
}

#' The clean pools and the counts of the 86 libraries: 42 WT and 44 Snf2 after the exclusion list
#' @return list(counts, wt, snf2, record).
#' @noRd
readSchurch <- function(data_dir) {
    wt <- readSchurchStrain(inputPath("wt_counts", data_dir), "WT")
    snf2 <- readSchurchStrain(inputPath("snf2_counts", data_dir), "Snf2")
    if (!identical(rownames(wt$counts), rownames(snf2$counts))) {
        abortPrep("the WT and Snf2 files do not hold the same genes", "k163_input_unparseable")
    }
    excluded <- readSchurchExclude(inputPath("exclude", data_dir))
    wt_keep <- setdiff(colnames(wt$counts), excluded)
    snf2_keep <- setdiff(colnames(snf2$counts), excluded)
    if (length(wt_keep) != SCHURCH_KEPT[["WT"]] || length(snf2_keep) != SCHURCH_KEPT[["Snf2"]]) {
        n_wt <- length(wt_keep)
        n_snf2 <- length(snf2_keep)
        abortPrep("{n_wt} WT and {n_snf2} Snf2 replicates remain; 42 and 44 expected", "val_spec_invalid")
    }
    counts <- cbind(wt$counts[, wt_keep, drop = FALSE], snf2$counts[, snf2_keep, drop = FALSE])
    record <- c(
        schurch_rows = nrow(counts),
        schurch_summary_rows_dropped = wt$summary_rows_dropped,
        schurch_rows_ercc_named = sum(grepl("^ERCC-", rownames(counts))),
        schurch_ercc_rows_in_files = wt$ercc_rows,
        schurch_wt_kept = length(wt_keep), schurch_snf2_kept = length(snf2_keep),
        schurch_cells_not_whole = countNonWhole(counts)
    )
    list(counts = counts, wt = wt_keep, snf2 = snf2_keep, record = record)
}

#' The seed of draw `d` at `n` per group: 1630000 + 1000 n + d (ticket 5.10)
#' @noRd
schurchSeed <- function(n, d) {
    SCHURCH_SEED_BASE + 1000L * as.integer(n) + as.integer(d)
}

#' Draw `n` WT and `n` Snf2 replicates without replacement from the clean pools
#'
#' OPEN CHOICE: the ticket gives the seed, not the order of the two draws or the generator. WT is
#' drawn first, then Snf2, from pools ordered by replicate number, with the Mersenne-Twister,
#' inversion and rejection sampling set explicitly.
#' @return list(WT, Snf2), each in pool order.
#' @noRd
schurchDraw <- function(wt_pool, snf2_pool, n, d) {
    drawn <- withr::with_seed(
        schurchSeed(n, d),
        list(WT = sample(wt_pool, n), Snf2 = sample(snf2_pool, n)),
        .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
        .rng_sample_kind = "Rejection"
    )
    list(WT = wt_pool[wt_pool %in% drawn$WT], Snf2 = snf2_pool[snf2_pool %in% drawn$Snf2])
}

#' The Schurch units: `schurch-full` (42 WT against 44 Snf2) and `schurch-n6-d<d>` (ten draws of 6
#' against 6)
#' @noRd
schurchUnits <- function(datasets, s, work_dir) {
    ids <- rownames(s$counts)
    all_path <- file.path(work_dir, "schurch-counts.tsv")
    unitOf <- \(unit_id, dataset_id, wt, snf2, seed = NA_integer_) {
        samples <- c(wt, snf2)
        design <- data.frame(
            sample = samples, group = rep(c("WT", "Snf2"), c(length(wt), length(snf2))),
            stringsAsFactors = FALSE
        )
        writeCountsUnit(
            unit_id, dataset_id, design, s$counts, ids, ids, SCHURCH_CONTRAST, work_dir,
            seed = seed,
            extra = list(
                all_counts_path = all_path, ercc_ids = ids[grepl("^ERCC-", ids)]
            )
        )
    }
    units <- list()
    needs_all <- any(c("schurch_full", "schurch_n6") %in% datasets)
    if (needs_all) {
        dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
        data.table::fwrite(
            cbind(GeneID = ids, as.data.frame(s$counts, check.names = FALSE)), all_path,
            sep = "\t", quote = FALSE
        )
    }
    if ("schurch_full" %in% datasets) {
        units[["schurch-full"]] <- unitOf("schurch-full", "schurch_full", s$wt, s$snf2)
    }
    if ("schurch_n6" %in% datasets) {
        for (d in SCHURCH_DRAWS) {
            drawn <- schurchDraw(s$wt, s$snf2, SCHURCH_DRAW_N, d)
            id <- sprintf("schurch-n6-d%d", d)
            units[[id]] <- unitOf(id, "schurch_n6", drawn$WT, drawn$Snf2,
                                  schurchSeed(SCHURCH_DRAW_N, d))
        }
    }
    units
}

#' State of one tool's call on one gene: "up", "down", "none", "missing" (no significance) or
#' "undirected" (called, with a rounded fold change of 0.00: no direction, ticket 5.2)
#' @noRd
toolState <- function(significance, direction, alpha = SCHURCH_SIGNIFICANCE) {
    state <- rep("none", length(significance))
    state[is.na(significance)] <- "missing"
    called <- !is.na(significance) & significance < alpha
    state[called & is.na(direction)] <- "undirected"
    state[called & !is.na(direction) & direction > 0] <- "up"
    state[called & !is.na(direction) & direction < 0] <- "down"
    state
}

#' The two-of-three gold standard from per-tool states (ticket 5.2)
#'
#' GS: called by at least two tools, all in one direction (class `changed`, with the direction).
#' null: called by none and no tool missing. Everything else is grey: exactly one call, calls in
#' both directions (OPEN CHOICE: not stated), a missing significance without a call, an
#' undirected call.
#' @param states data.frame, one column per tool, values of [toolState()].
#' @return data.frame(class, direction, truth_status, reason).
#' @noRd
goldStandardFromStates <- function(states) {
    n_up <- rowSums(states == "up")
    n_down <- rowSums(states == "down")
    any_missing <- rowSums(states == "missing") > 0L
    any_undirected <- rowSums(states == "undirected") > 0L
    changed_up <- n_up >= 2L & n_down == 0L & !any_undirected
    changed_down <- n_down >= 2L & n_up == 0L & !any_undirected
    null <- n_up + n_down == 0L & !any_missing & !any_undirected
    class <- ifelse(changed_up | changed_down, "changed", ifelse(null, "null", NA_character_))
    data.frame(
        class = class,
        direction = ifelse(changed_up, "up", ifelse(changed_down, "down", NA_character_)),
        truth_status = ifelse(is.na(class), "grey", "scored"),
        reason = ifelse(is.na(class), "not two of three in one direction and not null by all three",
                        NA_character_),
        stringsAsFactors = FALSE
    )
}

#' The sign that makes a published file read Snf2 minus WT (ticket F5): fixed by YOR290C; a file
#' whose YOR290C value is absent or 0 takes its script's sign
#' @return list(sign, source).
#' @noRd
publishedSign <- function(tab, role) {
    value <- tab$log2foldchange[tab$GeneID == SCHURCH_SENTINEL]
    if (length(value) == 1L && is.finite(value) && value != 0) {
        return(list(sign = if (value < 0) 1 else -1, source = SCHURCH_SENTINEL))
    }
    list(sign = SCHURCH_SCRIPT_SIGN[[role]], source = "script")
}

#' The published full-replicate gold standard: edgeR GLM, DESeq2 and limma, two of three, each file's
#' sign fixed by YOR290C (ticket 5.2 sensitivity (a), F5)
#' @return list(table, signs = data.frame(role, sign, source)).
#' @noRd
schurchPublishedTruth <- function(data_dir) {
    roles <- c("gs_edgerglm", "gs_deseq2", "gs_limma")
    files <- lapply(roles, \(role) {
        tab <- utils::read.delim(
            inputPath(role, data_dir), comment.char = "#", stringsAsFactors = FALSE,
            check.names = FALSE
        )
        if (!all(c("GeneID", "log2foldchange", "significance") %in% names(tab))) {
            abortPrep("{role}: GeneID, log2foldchange or significance is missing", "k163_input_unparseable")
        }
        tab
    })
    signs <- lapply(seq_along(roles), \(i) publishedSign(files[[i]], roles[[i]]))
    genes <- sort(unique(unlist(lapply(files, \(t) as.character(t$GeneID)))), method = "radix")
    states <- as.data.frame(lapply(seq_along(roles), \(i) {
        tab <- files[[i]]
        at <- match(genes, as.character(tab$GeneID))
        direction <- sign(tab$log2foldchange[at]) * signs[[i]]$sign
        direction[direction == 0] <- NA_real_
        toolState(as.numeric(tab$significance[at]), direction)
    }), stringsAsFactors = FALSE)
    names(states) <- roles
    gs <- goldStandardFromStates(states)
    list(
        table = cbind(key = genes, gs[, "class", drop = FALSE], expected = NA_real_,
                      gs[, c("direction", "truth_status", "reason")], stringsAsFactors = FALSE),
        signs = data.frame(
            role = roles, sign = vapply(signs, `[[`, numeric(1L), "sign"),
            source = vapply(signs, `[[`, character(1L), "source"), stringsAsFactors = FALSE
        )
    )
}

#' The three hold-out analyses at the settings of `DE_tool_scripts/` (ticket 1.2, 5.2), Snf2 minus WT
#' with WT the reference level, calls at BH-adjusted significance below 0.05, unrounded fold changes
#' @param counts Counts of the undrawn replicates (genes in rows).
#' @param group Factor with levels WT, Snf2.
#' @return data.frame(key, edgeR_logFC, edgeR_sig, deseq2_logFC, deseq2_sig, limma_logFC, limma_sig).
#' @noRd
holdoutAnalyses <- function(counts, group) {
    counts <- counts[rowSums(counts) > 0, , drop = FALSE]
    design <- stats::model.matrix(~group)
    y <- edgeR::DGEList(counts = counts, group = group)
    y <- edgeR::calcNormFactors(y)
    fit_glm <- edgeR::glmFit(
        edgeR::estimateGLMTagwiseDisp(edgeR::estimateGLMCommonDisp(y, design), design), design
    )
    edger <- edgeR::topTags(edgeR::glmLRT(fit_glm, coef = 2L), n = Inf, sort.by = "none")$table
    dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = round(counts), colData = data.frame(group = group, row.names = colnames(counts)),
        design = ~group
    )
    deseq <- as.data.frame(DESeq2::results(DESeq2::DESeq(dds, quiet = TRUE)))
    voomed <- limma::voom(y, design)
    lim <- limma::topTable(
        limma::eBayes(limma::lmFit(voomed, design)), coef = 2L, number = Inf,
        adjust.method = "BH", sort.by = "none"
    )
    keys <- rownames(counts)
    data.frame(
        key = keys,
        edgeR_logFC = edger[keys, "logFC"], edgeR_sig = edger[keys, "FDR"],
        deseq2_logFC = deseq[keys, "log2FoldChange"], deseq2_sig = deseq[keys, "padj"],
        limma_logFC = lim[keys, "logFC"], limma_sig = lim[keys, "adj.P.Val"],
        stringsAsFactors = FALSE
    )
}

#' The hold-out gold standard of one draw (ticket 4.3; the per-unit truth `holdout`)
#'
#' The three analyses on the replicates not in the unit (42 - n WT, 44 - n Snf2); GS = two of three
#' in one direction, null = none, grey otherwise (ticket 5.2). Genes with a zero total in the
#' hold-out set are absent from all three and unscored.
#' @param unit A unit entry of `prepareInputs()$units` with `all_counts_path` and the design.
#' @return data.frame(key, class, expected, direction, truth_status, reason).
#' @noRd
gsHoldout <- function(unit) {
    all <- data.table::fread(unit$all_counts_path, data.table = FALSE, check.names = FALSE)
    counts <- as.matrix(all[, -1L, drop = FALSE])
    rownames(counts) <- all$GeneID
    out <- setdiff(colnames(counts), unit$design$sample)
    group <- factor(ifelse(startsWith(out, "WT_"), "WT", "Snf2"), levels = c("WT", "Snf2"))
    res <- holdoutAnalyses(counts[, out, drop = FALSE], group)
    states <- data.frame(
        edgeR = toolState(res$edgeR_sig, sign(res$edgeR_logFC)),
        deseq2 = toolState(res$deseq2_sig, sign(res$deseq2_logFC)),
        limma = toolState(res$limma_sig, sign(res$limma_logFC)),
        stringsAsFactors = FALSE
    )
    gs <- goldStandardFromStates(states)
    cbind(key = res$key, gs[, "class", drop = FALSE], expected = NA_real_,
          gs[, c("direction", "truth_status", "reason")], stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------------------------
# Truth, keys, the harness entry points
# ---------------------------------------------------------------------------------------------

#' The truth tables: one per contrast, named by the contrast id (ticket 5.2; KIT-297 reference M5,
#' descriptive)
#'
#' `D5-D6`, `F7-D6`, `M8-D6` (the v0.2.4 reference); `A-B` (TaqMan) and `A-B@primepcr` (PrimePCR);
#' `Snf2-WT` (the published two-of-three gold standard). The hold-out standard of a draw is
#' [gsHoldout()]. The harness's `expected` is one number per key, so a table is scored on its own
#' contrast only. No arm output is read.
#' @param data_dir The verified inputs.
#' @param components Any of "quartet", "taqman", "primepcr", "schurch".
#' @param taqman_scale "expression" or "cycle" (ticket F4 decides).
#' @noRd
buildTruth <- function(data_dir, components = c("quartet", "taqman", "primepcr", "schurch"),
                       taqman_scale = c("expression", "cycle")) {
    checkmate::assert_subset(components, c("quartet", "taqman", "primepcr", "schurch"))
    taqman_scale <- match.arg(taqman_scale)
    tables <- list()
    if ("quartet" %in% components) {
        universe <- as.character(
            data.table::fread(inputPath("counts", data_dir), select = 1L,
                              data.table = FALSE, showProgress = FALSE)[[1L]]
        )
        ref <- utils::read.csv(inputPath("ref_fc", data_dir), stringsAsFactors = FALSE)
        tables <- c(tables, quartetTruthTables(ref, universe))
    }
    if ("taqman" %in% components) {
        tables[["A-B"]] <- taqmanTruth(readSeqcObjects(data_dir)$taqman, taqman_scale)$table
    }
    if ("primepcr" %in% components) {
        tables[["A-B@primepcr"]] <- primepcrTruth(inputPath("primepcr", data_dir))$table
    }
    if ("schurch" %in% components) {
        tables[[SCHURCH_CONTRAST]] <- schurchPublishedTruth(data_dir)$table
    }
    tables
}

#' The scoring key of a feature. Quartet: Ensembl id; SEQC: Entrez id; Schurch: systematic id. The
#' workflow keeps the count table's `GeneID`, so the key is the identity and every status is `ok`
#' (ticket 4.3; the many-to-one qPCR mappings are excluded in the truth tables, not here).
#' @noRd
featureKey <- function(feature_id, arm) {
    ids <- as.character(feature_id)
    data.frame(
        key = ids, status = rep("ok", length(ids)), reason = rep(NA_character_, length(ids)),
        stringsAsFactors = FALSE
    )
}

#' What the KIT-295 ticket-side runner passes to `msrval::valRunWorkflow` for one unit
#'
#' The route is `trx_screen`. The arm, the seed, `roles` for supplied controls and
#' `technical_replicates = FALSE` (the Quartet and Schurch declare none; the SEQC lanes are summed
#' through `tech_rep_group` by the workflow's own path, KIT-297 3.3) are the runner's.
#' @param unit A unit entry of `prepareInputs()$units`.
#' @param route "trx_screen".
#' @return list(script_args, files, design, forced_inputs).
#' @noRd
workflowCall <- function(unit, route = "trx_screen") {
    checkmate::assert_choice(route, "trx_screen")
    keep <- intersect(c("sample", "group", "tech_rep_group"), names(unit$design))
    tech <- "tech_rep_group" %in% keep
    design <- unit$design[, keep, drop = FALSE]
    # the app's design carries `replicates` (the biological replicate: here the library 1 to 4) beside tech_rep_group, as KIT-162's tmt_tech design does
    if (tech && "library" %in% names(unit$design)) design$replicates <- as.integer(unit$design$library)
    list(
        script_args = list(
            route = route, assays = unit$assays, import_tool = unit$import_tool,
            import_values = unit$import_values, contrasts = unit$contrast_pairs
        ),
        files = unit$files["counts"],
        design = design,
        forced_inputs = list(),
        # the SEQC lanes are technical replicates of one library (tech_rep_group): declared so, as KIT-162's tmt_tech does (KIT-295 sealed rehearsal, 2026-12-03)
        technical_replicates = tech
    )
}

#' Supplied-control identifiers from a pre-RUV state (KIT-295 4.6; KIT-297 3.2 to 3.4)
#'
#' Quartet and Schurch: the feature identifiers that are `ERCC-` rows of the unit (applicable only
#' if such rows exist, counted at preparation). SEQC: the ratio-1 ERCC subgroup needs the ExFold
#' annotation table, which is not a declared input (gate F-S reads its licence first), so it is
#' "not applicable". Every feature not used is listed with its reason; none is dropped silently.
#' @param feature_ids Feature identifiers of the pre-RUV matrix.
#' @param unit The unit entry (its `ercc_ids` and `dataset`).
#' @return list(table, controls, applicable, reason, n_matched, share_matched).
#' @noRd
suppliedControls <- function(feature_ids, unit) {
    ids <- as.character(feature_ids)
    if (identical(unit$dataset, "seqc")) {
        return(list(
            table = data.frame(feature_id = ids, is_control = FALSE,
                               reason = "no ExFold subgroup table", stringsAsFactors = FALSE),
            controls = character(), applicable = FALSE,
            reason = "the ratio-1 subgroup needs the ERCC ExFold annotation table (gate F-S)",
            n_matched = 0L, share_matched = NA_real_
        ))
    }
    is_control <- ids %in% unit$ercc_ids
    applicable <- length(unit$ercc_ids) > 0L
    list(
        table = data.frame(
            feature_id = ids, is_control = is_control,
            reason = ifelse(is_control, NA_character_, "not an ERCC row"), stringsAsFactors = FALSE
        ),
        controls = ids[is_control], applicable = applicable,
        reason = if (applicable) NA_character_ else "the count table holds no ERCC- rows",
        n_matched = sum(is_control),
        share_matched = if (length(ids) > 0L) mean(is_control) else NA_real_
    )
}

#' Prepare the inputs (the harness contract; ticket 4.3, KIT-297 3)
#'
#' Reads the count tables, writes each requested data set's units (counts, design, contrasts) under
#' `work_dir` and the counts record `prepare-counts.tsv`. Nothing is printed. `datasets` defaults to
#' every data set of KIT-297; the lifecycle asks for the smallest.
#' @param data_dir The verified inputs.
#' @param work_dir The preparation's work folder (private: the Quartet is `not_permitted`).
#' @param datasets Any of `quartet_batch`, `seqc`, `schurch_n6`, `schurch_full`, `quartet_bal`,
#'   `quartet_pairs`.
#' @return list(units, features, counts).
#' @noRd
prepareInputs <- function(data_dir, work_dir, datasets = DATASETS) {
    checkmate::assert_subset(datasets, DATASETS, empty.ok = FALSE)
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    units <- list()
    record <- numeric()
    feature_ids <- character()
    if (any(startsWith(datasets, "quartet"))) {
        q <- readQuartetCounts(data_dir)
        parsed <- parseQuartetLibraries(q$libraries)
        quality <- readQuartetQuality(data_dir)
        if (!all(parsed$batch %in% names(quality))) {
            abortPrep("a batch of the counts is not in ref_data_qc_value.csv", "k163_input_unparseable")
        }
        units <- c(units, quartetUnits(datasets, q, parsed, quality, work_dir))
        record <- c(record, q$record)
        feature_ids <- union(feature_ids, q$ids)
    }
    if ("seqc" %in% datasets) {
        objects <- readSeqcObjects(data_dir)
        for (site in SEQC_SITES) {
            parsed <- parseSeqcSite(objects$sites[[site]], site)
            units[[paste0("seqc-", site)]] <- seqcSiteUnit(site, parsed, work_dir)
            record <- c(record, seqcSiteRecord(site, parsed))
            feature_ids <- union(feature_ids, parsed$ids)
        }
        record <- c(record, seqc_exfold_table_present = 0)
    }
    if (any(c("schurch_full", "schurch_n6") %in% datasets)) {
        s <- readSchurch(data_dir)
        units <- c(units, schurchUnits(datasets, s, work_dir))
        record <- c(record, s$record)
        feature_ids <- union(feature_ids, rownames(s$counts))
    }
    record <- c(record, units = length(units))
    counts <- data.frame(item = names(record), value = unname(record), stringsAsFactors = FALSE)
    writeTsv(counts, file.path(work_dir, "prepare-counts.tsv"))
    list(
        units = units,
        features = data.frame(assay = "all", feature_id = feature_ids, stringsAsFactors = FALSE),
        counts = counts
    )
}
