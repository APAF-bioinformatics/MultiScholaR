# KIT-160 preparation (ticket sections 4.3, 5.2 to 5.5; KIT-159 7.8 step 5; KIT-295 4.5, 4.6).
#
# Sourced by the harness in an isolated environment after the inputs are fetched and verified.
# Reads only the declared roles of `inputs.tsv`; writes only under `work_dir`.
#
# Entry points (the harness contract):
#   prepareInputs(data_dir, work_dir)  units, key universe, per-unit report subsets, designs
#   buildTruth(data_dir)               one truth table per contrast (ticket 5.3)
#   featureKey(feature_id, arm)        scoring key of a feature (ticket 5.3.4)
#   inTaxon(keys, taxon_id)            the declaration's annotation.in_taxon (ticket 4.1)
# Helpers for the KIT-295 ticket-side runner:
#   workflowCall(unit, route)          what valRunWorkflow needs for one unit and route
#   suppliedControls(feature_ids)      E. coli controls from a pre-RUV state (KIT-295 4.6)
#
# Choices the ticket leaves open are marked "OPEN CHOICE" and listed in PREP-NOTES.md and in the
# last section of frozen-rules.md.

# ---------------------------------------------------------------------------------------------
# Constants (ticket 2.1, 4.1, 5.2, 5.3.1)
# ---------------------------------------------------------------------------------------------

INPUT_DATASET <- "pxd055981"

INPUT_FILES <- c(
    diann_report = "ultra-lfq-all-legacy.parquet",
    diann_log = "ultra-lfq-all-legacy.log.txt",
    design_sheet = "Experiment_design.xlsx",
    fasta_human = "human_canonical_uniprotkb_proteome_UP000005640_2023_12_16.fasta",
    fasta_yeast = "yeast_canonical_uniprotkb_proteome_UP000002311_2023_12_16.fasta",
    fasta_ecoli = "Ecoli_canonical_uniprotkb_proteome_UP000000625_2023_12_16.fasta"
)

# The FASTA role of each species, in the order the workflow's FASTA is concatenated (ticket 4.1).
SPECIES_FASTA <- c(human = "fasta_human", yeast = "fasta_yeast", ecoli = "fasta_ecoli")

# NCBI taxon of the FASTA a declared taxon selects. The ticket names 9606 (human); the other two
# are the taxa of the yeast (S288C) and E. coli (K-12) proteomes of the deposit.
TAXON_SPECIES <- c("9606" = "human", "559292" = "yeast", "83333" = "ecoli")

# Run name of section 2.1: T20240509_LS_QPT015_4_{SPD}_DIA_{load}_{Mix}_{plate-well}_1_{runno}.d
# The SPD token may carry the letters "SPD" and the name may carry ".d" or not: neither is stated
# by the ticket (OPEN CHOICE: tolerated, not required). The deposited report writes the mix with an
# underscore (`..._DIA_15_H1E_F_S2-B9_1_4115`, found by the lifecycle, request 46666826231), the ticket
# with a hyphen: both are read, and the mix is held with the underscore.
RUN_PATTERN <- paste0(
    "^T20240509_LS_QPT015_4_([0-9]+)(?:[Ss][Pp][Dd])?_DIA_(15|3|1_5|075)_(H[1-4]E[-_][A-F])_",
    "([A-Za-z]+[0-9]+)-([A-Z])([0-9]+)_1_([0-9]+)(?:\\.d)?$"
)
LOAD_TOKENS <- c("15" = 15, "3" = 3, "1_5" = 1.5, "075" = 0.75)
EXPECTED_RUNS <- 288L
RUNS_PER_CELL <- 4L

# Amounts of section 5.3.1 (ng per "15 ng" injection, sheet cells J49:N60, full precision).
# Columns: K562, E. coli, HeLa, yeast, yeast / E. coli. The five mixes the ticket prints.
TRUTH_AMOUNTS <- data.frame(
    mix = c("H1E_B", "H1E_C", "H1E_D", "H1E_E", "H4E_E"),
    k562 = c(
        15.11657577739779, 14.936358424679048, 14.998393804212782, 15.097082583372357, 0
    ),
    ecoli = c(
        1.5111623101273568, 1.4931464793552396, 1.4993479848301758, 1.5092136293845075,
        1.5294499459207187
    ),
    hela = c(0, 0, 0, 0, 15.081546720756243),
    yeast = c(
        0.73487629596130921, 2.5291079335509377, 5.0562370894985484, 7.496794151187558,
        7.5088334565070447
    ),
    ratio = c(0.4862987192, 1.6938110015, 3.3722905827, 4.9673512121, 4.9095),
    stringsAsFactors = FALSE
)

# OPEN CHOICE: the ticket gives the range J49:N60 and the sheet "Sample preparation" for the
# neighbouring blocks (2.1), not which sheet holds this block, which column holds which species or
# which row which mix. Assumed: the sheet of 2.1; the column order of the 5.3.1 table; the twelve
# rows in the order of 2.1's mix list (row 55 = H1E-A to H1E-F, then H2E-A, agrees with "N55 = 0",
# 4.3). `checkAmounts()` refuses unless the five mixes of 5.3.1 are reproduced to 1e-12.
SHEET_NAME <- "Sample preparation"
SHEET_RANGE <- "J49:N60"
SHEET_MIXES <- c(
    "H1E_A", "H1E_B", "H1E_C", "H1E_D", "H1E_E", "H1E_F", "H2E_A", "H2E_E", "H3E_A", "H3E_E",
    "H4E_C", "H4E_E"
)
AMOUNT_TOLERANCE <- 1e-12
RATIO_TOLERANCE <- 1e-4

# Lifecycle truth values, asserted to 1e-3 (ticket 4.3): yeast log2 of H1E-F and H3E-E against
# H2E-E.
LIFECYCLE_CHECKS <- c("H1E_F-H2E_E" = -1.522, "H3E_E-H2E_E" = 0.005)
LIFECYCLE_TOLERANCE <- 1e-3

H1E_PAIRS <- c(
    "H1E_E-H1E_C", "H1E_C-H1E_B", "H1E_D-H1E_B", "H1E_E-H1E_B", "H1E_D-H1E_C", "H1E_E-H1E_D"
)
VBG_CONTRAST <- "H4E_E-H1E_C"

# Data sets of section 5.2 (and `lc`, the blind lifecycle of 8.1 F5). Groups are the mixes with the
# hyphen written as an underscore (OPEN CHOICE: 4.3 says "group = mix"; a baseline contrast is read
# as <group>-<group>, so a hyphen inside a group cannot be used). The primary contrast comes first
# (OPEN CHOICE: the order of the six contrasts is not stated). `deletion_slots` are the
# leave-one-slot-out sets (5.9): four for `p15`, one for the lifecycle.
DATASETS <- list(
    p15 = list(
        spd = 200L, load_ng = 15, mixes = c("H1E_B", "H1E_C", "H1E_D", "H1E_E"),
        contrasts = H1E_PAIRS, deletion_slots = 1:4
    ),
    p15ce = list(
        spd = 200L, load_ng = 15, mixes = c("H1E_C", "H1E_E"),
        contrasts = "H1E_E-H1E_C", deletion_slots = integer()
    ),
    p3 = list(
        spd = 200L, load_ng = 3, mixes = c("H1E_B", "H1E_C", "H1E_D", "H1E_E"),
        contrasts = H1E_PAIRS, deletion_slots = integer()
    ),
    p075 = list(
        spd = 200L, load_ng = 0.75, mixes = c("H1E_B", "H1E_C", "H1E_D", "H1E_E"),
        contrasts = H1E_PAIRS, deletion_slots = integer()
    ),
    vbg = list(
        spd = 200L, load_ng = 15, mixes = c("H1E_C", "H4E_E"),
        contrasts = VBG_CONTRAST, deletion_slots = integer()
    ),
    lc = list(
        spd = 200L, load_ng = 15, mixes = c("H1E_F", "H2E_A", "H2E_E", "H3E_E"),
        contrasts = c("H1E_F-H2E_E", "H3E_E-H2E_E", "H2E_A-H2E_E"), deletion_slots = 1L
    )
)

TRUTH_CONTRASTS <- unique(unlist(lapply(DATASETS, \(d) d$contrasts), use.names = FALSE))

# Columns of the report the baselines need (ticket 5.5.4) and the DIA-NN filter they apply.
BASELINE_COLUMNS <- c(
    "Run", "Protein.Group", "PG.MaxLFQ", "Q.Value", "Global.Q.Value", "Global.PG.Q.Value",
    "PG.Q.Value"
)

# Process state: the key tables and FASTA accession sets are built once per process and reused by
# featureKey() and inTaxon(), which have no data directory argument.
.k160 <- new.env(parent = emptyenv())
.k160$key_state <- list()
.k160$fasta_acc <- NULL
.k160$data_dir <- NULL

# ---------------------------------------------------------------------------------------------
# Conditions and paths
# ---------------------------------------------------------------------------------------------

#' Abort with a classed condition (the harness's val_error family)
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
    file <- INPUT_FILES[[role]]
    candidates <- c(file.path(data_dir, INPUT_DATASET, file), file.path(data_dir, file))
    hit <- candidates[file.exists(candidates)]
    if (length(hit) == 0L) {
        abortPrep("the input {role} ({file}) is not under {data_dir}", "val_spec_invalid")
    }
    hit[[1L]]
}

# ---------------------------------------------------------------------------------------------
# Runs, replicates and designs (ticket 4.3 steps 1, 2, 4)
# ---------------------------------------------------------------------------------------------

#' Parse run names with the pattern of section 2.1; refuse a name that does not match
#' @param runs Character vector of `Run` values.
#' @return data.frame(run, spd, load_ng, mix, plate, well_row, well_col, run_number); the mix has
#'   its hyphen written as an underscore.
#' @noRd
parseRunNames <- function(runs) {
    checkmate::assert_character(runs, any.missing = FALSE, min.len = 1L)
    base <- basename(runs)
    hits <- regmatches(base, regexec(RUN_PATTERN, base, perl = TRUE))
    bad <- lengths(hits) == 0L
    if (any(bad)) {
        n_bad <- sum(bad)
        first_bad <- base[bad][[1L]]
        abortPrep(
            "{n_bad} run name(s) do not match the pattern of section 2.1; first: {first_bad}",
            "val_spec_invalid"
        )
    }
    if (anyDuplicated(runs)) {
        abortPrep("a run name is repeated", "val_spec_invalid")
    }
    parts <- do.call(rbind, hits)
    data.frame(
        run = runs,
        spd = as.integer(parts[, 2L]),
        load_ng = unname(LOAD_TOKENS[parts[, 3L]]),
        mix = gsub("-", "_", parts[, 4L], fixed = TRUE),
        plate = parts[, 5L],
        well_row = parts[, 6L],
        well_col = as.integer(parts[, 7L]),
        run_number = as.integer(parts[, 8L]),
        stringsAsFactors = FALSE
    )
}

#' Refuse unless exactly the expected number of runs parsed and each (SPD, load, mix) cell holds
#' the expected count (ticket 4.3 step 1)
#' @noRd
checkRunDesign <- function(parsed, expected_runs = EXPECTED_RUNS, per_cell = RUNS_PER_CELL) {
    if (nrow(parsed) != expected_runs) {
        n_found <- nrow(parsed)
        abortPrep(
            "{n_found} runs parsed; the deposited report holds {expected_runs}",
            "val_spec_invalid"
        )
    }
    cells <- table(paste(parsed$spd, parsed$load_ng, parsed$mix))
    if (any(cells != per_cell)) {
        n_off <- sum(cells != per_cell)
        abortPrep(
            "{n_off} (SPD, load, mix) cell(s) do not hold {per_cell} runs",
            "val_spec_invalid"
        )
    }
    invisible(parsed)
}

#' Replicate index: rank of the well (plate, then row, then column) within (SPD, load, mix)
#'
#' The plate is ordered by its number, so that S10 follows S9 (OPEN CHOICE: the ticket says only
#' "plate then row then column").
#' @noRd
assignReplicates <- function(parsed) {
    plate_number <- as.integer(gsub("[^0-9]", "", parsed$plate))
    ord <- order(
        parsed$spd, parsed$load_ng, parsed$mix, plate_number, parsed$plate, parsed$well_row,
        parsed$well_col,
        method = "radix"
    )
    cell <- paste(parsed$spd, parsed$load_ng, parsed$mix)
    rank_in_cell <- stats::ave(seq_along(ord), cell[ord], FUN = seq_along)
    parsed$replicate <- NA_integer_
    parsed$replicate[ord] <- as.integer(rank_in_cell)
    parsed
}

#' Sample names as the import page's default sanitisation gives them
#'
#' The page applies `janitor::make_clean_names` to the distinct run names
#' (`sanitizeProtImportTable`, `R/utils_workflow_dia_sessions.R`). `sanitizeProtImportRunNames`
#' itself takes a workflow object, not a vector of names, so the function it calls is used here
#' (OPEN CHOICE, see PREP-NOTES.md).
#' @noRd
sampleNames <- function(runs) {
    names <- janitor::make_clean_names(runs)
    if (anyDuplicated(names)) {
        abortPrep("two runs give the same sample name after sanitisation", "val_spec_invalid")
    }
    names
}

#' The design of one unit: sample, group (the mix), replicate and the original run name
#' @param rows Rows of the parsed run table (with `sample` and `replicate`) for the unit.
#' @param mixes The data set's mixes, in the order the groups are listed.
#' @noRd
unitDesign <- function(rows, mixes) {
    ord <- order(match(rows$mix, mixes), rows$replicate)
    rows <- rows[ord, , drop = FALSE]
    data.frame(
        sample = rows$sample,
        group = rows$mix,
        replicate = rows$replicate,
        run = rows$run,
        stringsAsFactors = FALSE
    )
}

#' The design of the leave-one-slot-out set that drops replicate `slot` from every group
#' @noRd
dropSlot <- function(design, slot) {
    dropped <- msrval::valUnitsDropReplicate(design, slot)
    if (isTRUE(dropped$unequal_deletion)) {
        abortPrep("slot {slot} is missing from a group", "val_spec_invalid")
    }
    dropped$design
}

#' The contrasts of a unit as workflow pairs (group 1, group 2)
#' @noRd
contrastPairs <- function(contrasts) {
    lapply(strsplit(contrasts, "-", fixed = TRUE), \(p) c(p[[1L]], p[[2L]]))
}

# ---------------------------------------------------------------------------------------------
# Species, keys and the key index (ticket 5.3.3, 5.3.4)
# ---------------------------------------------------------------------------------------------

#' Remove an isoform suffix (-2, -10) from accessions
#' @noRd
stripIsoform <- function(x) {
    sub("-[0-9]+$", "", x)
}

#' Accessions of a UniProt FASTA (`>sp|ACC|` or `>tr|ACC|`), isoform suffix removed
#' @noRd
readFastaAccessions <- function(path) {
    headers <- grep("^>", readLines(path, warn = FALSE), value = TRUE)
    if (!all(grepl("^>[A-Za-z]+\\|[^|]+\\|", headers))) {
        abortPrep("a header of {basename(path)} is not of the form >sp|ACC|", "val_spec_invalid")
    }
    unique(stripIsoform(sub("^>[A-Za-z]+\\|([^|]+)\\|.*$", "\\1", headers)))
}

#' Accession sets of the three FASTAs, by species
#' @noRd
readFastaSets <- function(data_dir) {
    sets <- lapply(SPECIES_FASTA, \(role) readFastaAccessions(inputPath(role, data_dir)))
    names(sets) <- names(SPECIES_FASTA)
    sets
}

#' Species of each accession: the FASTA that holds it; "multi" if more than one FASTA does
#' @param fasta_sets Named list of accession vectors, one per species.
#' @return Named character vector, accession to species.
#' @noRd
accessionSpecies <- function(fasta_sets) {
    species <- rep(names(fasta_sets), lengths(fasta_sets))
    accession <- unlist(fasta_sets, use.names = FALSE)
    pairs <- data.frame(accession = accession, species = species, stringsAsFactors = FALSE)
    pairs <- pairs[!duplicated(pairs), , drop = FALSE]
    multi <- unique(pairs$accession[duplicated(pairs$accession)])
    first <- pairs[!duplicated(pairs$accession), , drop = FALSE]
    out <- stats::setNames(first$species, first$accession)
    out[first$accession %in% multi] <- "multi"
    out
}

#' The accession list of each key: the union of `Protein.Ids` over every row of the Protein.Group
#' in the whole report (ticket 5.3.3), isoform suffix removed
#' @param pairs data.frame(Protein.Group, Protein.Ids), as many rows as the report holds.
#' @return data.frame(key, accession), unique.
#' @noRd
keyAccessions <- function(pairs) {
    ids <- strsplit(as.character(pairs$Protein.Ids), ";", fixed = TRUE)
    long <- data.frame(
        key = rep(as.character(pairs$Protein.Group), lengths(ids)),
        accession = stripIsoform(trimws(unlist(ids, use.names = FALSE))),
        stringsAsFactors = FALSE
    )
    long <- long[!is.na(long$accession) & nzchar(long$accession), , drop = FALSE]
    long <- unique(long)
    rownames(long) <- NULL
    long
}

#' Species and truth status of each key (ticket 5.3.3)
#'
#' A key's species is defined only if every accession belongs to one species. More than one species
#' (or one accession in two FASTAs): ambiguous, "multi-species protein group". Otherwise an
#' accession in no FASTA: excluded, "not in search FASTA". The ticket does not say which rule comes
#' first when both apply; ambiguous is taken first (OPEN CHOICE).
#' @param keys All keys.
#' @param accessions data.frame(key, accession) as `keyAccessions()` gives.
#' @param acc_species Named character vector from `accessionSpecies()`.
#' @return data.frame(key, species, truth_status, reason); species is NA unless scored.
#' @noRd
classifyKeys <- function(keys, accessions, acc_species) {
    by_key <- split(accessions$accession, factor(accessions$key, levels = keys))
    one <- \(acc) {
        if (length(acc) == 0L) {
            return(c(NA_character_, "excluded", "no accession"))
        }
        species <- unname(acc_species[acc])
        found <- unique(species[!is.na(species)])
        if (length(found) > 1L || "multi" %in% found) {
            return(c(NA_character_, "ambiguous", "multi-species protein group"))
        }
        if (anyNA(species)) {
            return(c(NA_character_, "excluded", "not in search FASTA"))
        }
        c(found, "scored", NA_character_)
    }
    res <- do.call(rbind, lapply(by_key, one))
    data.frame(
        key = keys,
        species = unname(res[, 1L]),
        truth_status = unname(res[, 2L]),
        reason = unname(res[, 3L]),
        stringsAsFactors = FALSE
    )
}

#' The key tables of the whole report: keys, species by Protein.Ids (the rule), species by the
#' Protein.Group string only (the declared sensitivity) and the accession index
#' @param pairs data.frame(Protein.Group, Protein.Ids), unique pairs of the whole report.
#' @param fasta_sets Named list of accession vectors, one per species.
#' @noRd
buildKeyState <- function(pairs, fasta_sets) {
    keys <- sort(unique(as.character(pairs$Protein.Group)), method = "radix")
    acc_species <- accessionSpecies(fasta_sets)
    accessions <- keyAccessions(pairs)
    species <- classifyKeys(keys, accessions, acc_species)
    group_strings <- strsplit(keys, ";", fixed = TRUE)
    group_only <- data.frame(
        key = rep(keys, lengths(group_strings)),
        accession = stripIsoform(trimws(unlist(group_strings, use.names = FALSE))),
        stringsAsFactors = FALSE
    )
    species_group_only <- classifyKeys(keys, unique(group_only), acc_species)
    list(
        keys = keys,
        species = species,
        species_group_only = species_group_only,
        accessions = accessions,
        acc_keys = split(accessions$key, accessions$accession)
    )
}

#' Read the distinct (Protein.Group, Protein.Ids) pairs of the whole report
#' @noRd
readReportPairs <- function(report_path) {
    pairs <- arrow::open_dataset(report_path, format = "parquet") |>
        dplyr::select(dplyr::all_of(c("Protein.Group", "Protein.Ids"))) |>
        dplyr::distinct() |>
        dplyr::collect()
    unique(as.data.frame(pairs))
}

#' The key state of a data directory, built once per process
#' @noRd
loadKeyState <- function(data_dir) {
    id <- normalizePath(data_dir, mustWork = FALSE)
    if (is.null(.k160$key_state[[id]])) {
        fasta_sets <- readFastaSets(data_dir)
        pairs <- readReportPairs(inputPath("diann_report", data_dir))
        .k160$key_state[[id]] <- buildKeyState(pairs, fasta_sets)
        .k160$fasta_acc <- fasta_sets
    }
    .k160$data_dir <- data_dir
    .k160$key_state[[id]]
}

#' The key state of the data directory the preparation ran on
#' @noRd
currentKeyState <- function() {
    if (is.null(.k160$data_dir)) {
        abortPrep(
            "prepareInputs() or buildTruth() has not run in this process",
            "val_spec_invalid"
        )
    }
    loadKeyState(.k160$data_dir)
}

#' The scoring key of a feature of an arm (ticket 5.3.4)
#'
#' Baselines (and the key universe, `arm = NA`) carry the Protein.Group string: identity. A workflow
#' arm's protein identifier is mapped to the Protein.Group values whose accession list contains it
#' (isoform suffix removed on both sides). Exactly one: that key. None: `unmapped`. More than one:
#' `ambiguous` (also when the package merged two groups into one chosen accession). A feature that
#' does not map keeps its own identifier as key so that the table stays one row per feature.
#' @param feature_id Feature identifiers.
#' @param arm Arm id, or NA.
#' @return data.frame(key, status, reason).
#' @noRd
featureKey <- function(feature_id, arm) {
    ids <- as.character(feature_id)
    if (is.na(arm) || startsWith(arm, "baseline") || length(ids) == 0L) {
        return(data.frame(
            key = ids,
            status = rep("ok", length(ids)),
            reason = rep(NA_character_, length(ids)),
            stringsAsFactors = FALSE
        ))
    }
    acc_keys <- currentKeyState()$acc_keys
    one <- \(id) {
        acc <- stripIsoform(trimws(strsplit(id, ";", fixed = TRUE)[[1L]]))
        hits <- unique(unlist(acc_keys[acc[!is.na(acc) & nzchar(acc)]], use.names = FALSE))
        if (length(hits) == 1L) {
            return(c(hits, "ok", NA_character_))
        }
        if (length(hits) == 0L) {
            return(c(id, "unmapped", "no protein group holds the accession"))
        }
        c(id, "ambiguous", sprintf("the accession is in %d protein groups", length(hits)))
    }
    res <- do.call(rbind, lapply(ids, one))
    data.frame(
        key = unname(res[, 1L]),
        status = unname(res[, 2L]),
        reason = unname(res[, 3L]),
        stringsAsFactors = FALSE
    )
}

#' The declaration's `annotation.in_taxon` (ticket 4.1): TRUE when every accession of the key is in
#' the FASTA of the declared taxon
#'
#' Reads the three declared FASTAs only. A key with an accession of another species, or in no
#' FASTA, is FALSE; isoform suffixes are removed.
#' @param keys Protein.Group strings (or single accessions).
#' @param taxon_id NCBI taxon of the declared organism (9606 for human).
#' @return Logical vector, one per key.
#' @noRd
inTaxon <- function(keys, taxon_id) {
    species <- TAXON_SPECIES[as.character(taxon_id)]
    if (length(species) != 1L || is.na(species)) {
        abortPrep("no FASTA is declared for taxon {taxon_id}", "val_spec_invalid")
    }
    if (is.null(.k160$fasta_acc)) {
        if (is.null(.k160$data_dir)) {
            abortPrep("the FASTAs have not been read in this process", "val_spec_invalid")
        }
        .k160$fasta_acc <- readFastaSets(.k160$data_dir)
    }
    members <- .k160$fasta_acc[[unname(species)]]
    vapply(
        strsplit(as.character(keys), ";", fixed = TRUE),
        \(acc) {
            acc <- stripIsoform(trimws(acc))
            length(acc) > 0L && all(nzchar(acc)) && all(acc %in% members)
        },
        logical(1L)
    )
}

#' Supplied-control identifiers from a pre-RUV state (KIT-295 4.6)
#'
#' The constant component of PXD055981 is E. coli. A feature identifier of the pre-RUV state is a
#' control when it maps to exactly one protein group of the E. coli species; groups of more than one
#' species are excluded; every other feature is listed with its reason, none is dropped silently.
#' @param feature_ids Feature identifiers of the pre-RUV matrix.
#' @return list(table = data.frame(feature_id, key, status, species, is_control, reason),
#'   controls = identifiers, n_matched, share_matched).
#' @noRd
suppliedControls <- function(feature_ids) {
    ids <- as.character(feature_ids)
    mapped <- featureKey(ids, "workflow")
    sp <- currentKeyState()$species
    at <- match(mapped$key, sp$key)
    species <- ifelse(mapped$status == "ok", sp$species[at], NA_character_)
    status <- ifelse(mapped$status == "ok", sp$truth_status[at], mapped$status)
    is_control <- mapped$status == "ok" & status == "scored" & species %in% "ecoli"
    reason <- ifelse(
        is_control, NA_character_,
        ifelse(
            mapped$status != "ok", mapped$reason,
            ifelse(status != "scored", sp$reason[at], paste("species", species))
        )
    )
    table <- data.frame(
        feature_id = ids, key = mapped$key, status = status, species = species,
        is_control = is_control, reason = reason, stringsAsFactors = FALSE
    )
    list(
        table = table,
        controls = ids[is_control],
        n_matched = sum(is_control),
        share_matched = if (length(ids) > 0L) mean(is_control) else NA_real_
    )
}

# ---------------------------------------------------------------------------------------------
# Baseline input (ticket 5.5.4)
# ---------------------------------------------------------------------------------------------

#' PG.MaxLFQ per (Protein.Group, Run) after DIA-NN's protein filter
#'
#' Rows with `Q.Value <= 0.01`, `Global.Q.Value <= 0.01`, `Global.PG.Q.Value <= 0.01` and
#' `PG.Q.Value <= 0.05`; refuses a (Protein.Group, Run) with more than one distinct `PG.MaxLFQ`.
#' Values are not changed (zeros to NA and the log are `valBaselineArm`'s).
#' @param rows Report rows with the columns of BASELINE_COLUMNS.
#' @param run_to_sample Named character vector, run name to sample name, in design order.
#' @return data.frame(Protein.Group, <one column per sample>).
#' @noRd
buildBaselineQuant <- function(rows, run_to_sample) {
    checkmate::assert_data_frame(rows)
    checkmate::assert_names(names(rows), must.include = BASELINE_COLUMNS)
    checkmate::assert_character(run_to_sample, names = "unique", any.missing = FALSE)
    keep <- rows$Q.Value <= 0.01 & rows$Global.Q.Value <= 0.01 &
        rows$Global.PG.Q.Value <= 0.01 & rows$PG.Q.Value <= 0.05
    kept <- unique(rows[which(keep), c("Run", "Protein.Group", "PG.MaxLFQ"), drop = FALSE])
    kept <- kept[kept$Run %in% names(run_to_sample), , drop = FALSE]
    if (anyDuplicated(kept[, c("Run", "Protein.Group")]) > 0L) {
        abortPrep(
            "a (Protein.Group, Run) carries more than one distinct PG.MaxLFQ",
            "val_spec_invalid"
        )
    }
    groups <- sort(unique(as.character(kept$Protein.Group)), method = "radix")
    runs <- names(run_to_sample)
    quant <- matrix(
        NA_real_, nrow = length(groups), ncol = length(runs),
        dimnames = list(groups, unname(run_to_sample))
    )
    quant[cbind(match(kept$Protein.Group, groups), match(kept$Run, runs))] <- kept$PG.MaxLFQ
    out <- data.frame(Protein.Group = groups, quant, check.names = FALSE, stringsAsFactors = FALSE)
    rownames(out) <- NULL
    out
}

# ---------------------------------------------------------------------------------------------
# Truth (ticket 4.3, 5.3)
# ---------------------------------------------------------------------------------------------

#' Read the amounts block of the design sheet
#' @return data.frame(mix, k562, ecoli, hela, yeast, ratio), one row per mix of SHEET_MIXES.
#' @noRd
readSheetAmounts <- function(path) {
    force(path)  # the input's own refusal (val_spec_invalid) must not be caught by the reader's handler
    raw <- tryCatch(
        readxl::read_excel(
            path, sheet = SHEET_NAME, range = SHEET_RANGE, col_names = FALSE,
            .name_repair = "minimal"
        ),
        error = \(e) {
            why <- conditionMessage(e)
            abortPrep(
                "the design sheet cannot be read at {SHEET_RANGE} of sheet {SHEET_NAME}: {why}",
                "val_truth_invalid"
            )
        }
    )
    # DEPLOYED SHEET LAYOUT (found at the first real call of the truth builder, KIT-295 redo, 2026-12-03): the block J49:N60 holds the mix LABEL in its
    # first column (J, written with a hyphen: "H1E-B") and the four amounts K562, E. coli, HeLa and yeast in K to N; there is no ratio column. The
    # ratio of section 5.3.1 is the yeast to E. coli amount (it reproduces every reference ratio of the ticket); rows are matched to `SHEET_MIXES`
    # by their label (hyphen written as an underscore), not by position.
    if (nrow(raw) != length(SHEET_MIXES) || ncol(raw) != 5L) {
        abortPrep(
            "the amounts block {SHEET_RANGE} is not {length(SHEET_MIXES)} rows by 5 columns",
            "val_truth_invalid"
        )
    }
    labels <- gsub("-", "_", as.character(raw[[1L]]), fixed = TRUE)
    at <- match(SHEET_MIXES, labels)
    if (anyNA(at)) {
        abortPrep("the amounts block {SHEET_RANGE} lacks a mix label of SHEET_MIXES", "val_truth_invalid")
    }
    vals <- suppressWarnings(lapply(raw[2:5], as.numeric))
    if (!all(vapply(vals, \(v) all(is.finite(v)), logical(1L)))) {
        abortPrep(
            "the amounts block {SHEET_RANGE} holds a missing or non-numeric cell",
            "val_truth_invalid"
        )
    }
    vals <- lapply(vals, \(v) v[at])
    vals[[5L]] <- ifelse(vals[[2L]] > 0, vals[[4L]] / vals[[2L]], NA_real_)
    out <- data.frame(mix = SHEET_MIXES, stringsAsFactors = FALSE)
    out$k562 <- vals[[1L]]
    out$ecoli <- vals[[2L]]
    out$hela <- vals[[3L]]
    out$yeast <- vals[[4L]]
    out$ratio <- vals[[5L]]
    out
}

#' Refuse unless the five mixes of section 5.3.1 are reproduced (amounts to 1e-12)
#' @param am Amounts as `readSheetAmounts()` gives them.
#' @param reference The values the ticket prints.
#' @noRd
checkAmounts <- function(am, reference = TRUTH_AMOUNTS) {
    at <- match(reference$mix, am$mix)
    if (anyNA(at)) {
        abortPrep("the sheet lacks a mix of section 5.3.1", "val_truth_invalid")
    }
    for (column in c("k562", "ecoli", "hela", "yeast")) {
        gap <- abs(am[[column]][at] - reference[[column]])
        if (any(gap > AMOUNT_TOLERANCE)) {
            mix <- reference$mix[which(gap > AMOUNT_TOLERANCE)[[1L]]]
            abortPrep(
                "the sheet's {column} differs from section 5.3.1 for mix {mix}",
                "val_truth_invalid"
            )
        }
    }
    if (any(abs(am$ratio[at] - reference$ratio) > RATIO_TOLERANCE)) {
        abortPrep(
            "the sheet's yeast to E. coli ratio differs from section 5.3.1",
            "val_truth_invalid"
        )
    }
    invisible(am)
}

#' Expected log2 fold changes of a contrast from the weighed amounts (ticket 5.3.2)
#'
#' Yeast: log2 of the ratio of the mixes' yeast to E. coli amounts (the E. coli frame); NA when a
#' mix holds no yeast. Human: log2 of the ratio of the human (K562 plus HeLa) to E. coli amounts,
#' written as exactly 0 when the two agree to 1e-9 (the H1E mixes share one lot). E. coli: 0.
#' @param am Amounts, one row per mix.
#' @param g1,g2 Mixes of the contrast (g1 against g2).
#' @return list(yeast, human, ecoli).
#' @noRd
contrastExpected <- function(am, g1, g2) {
    at <- match(c(g1, g2), am$mix)
    if (anyNA(at)) {
        abortPrep("the sheet lacks mix {g1} or {g2}", "val_truth_invalid")
    }
    yeast_ratio <- am$yeast[at] / am$ecoli[at]
    human_ratio <- (am$k562[at] + am$hela[at]) / am$ecoli[at]
    yeast <- if (isTRUE(all(yeast_ratio > 0))) {
        log2(yeast_ratio[[1L]] / yeast_ratio[[2L]])
    } else {
        NA_real_
    }
    human <- log2(human_ratio[[1L]] / human_ratio[[2L]])
    list(yeast = yeast, human = if (abs(human) < 1e-9) 0 else human, ecoli = 0)
}

#' Refuse unless the lifecycle contrasts read as the ticket asserts (4.3, to 1e-3)
#' @noRd
checkLifecycleAmounts <- function(am) {
    for (contrast in names(LIFECYCLE_CHECKS)) {
        ends <- strsplit(contrast, "-", fixed = TRUE)[[1L]]
        got <- contrastExpected(am, ends[[1L]], ends[[2L]])$yeast
        want <- LIFECYCLE_CHECKS[[contrast]]
        if (is.na(got) || abs(got - want) > LIFECYCLE_TOLERANCE) {
            abortPrep(
                "the sheet's lifecycle contrast {contrast} is not {want}",
                "val_truth_invalid"
            )
        }
    }
    invisible(am)
}

#' The truth table of one contrast over every key of the report
#'
#' Yeast keys are `changed` (expected NA where a mix holds no yeast: class only); human and E. coli
#' keys are `null` (OPEN CHOICE: a human key whose expected value is not 0, which arises only in
#' the lifecycle contrasts, is `changed`); a multi-species key is `ambiguous` and a key in no FASTA
#' `excluded`. In the variable-background contrast the human keys are `not_scored` (ticket 5.2).
#' @param contrast Contrast id, `<group 1>-<group 2>`.
#' @param am Amounts, one row per mix.
#' @param species data.frame(key, species, truth_status, reason) from `classifyKeys()`.
#' @return data.frame(key, class, expected, truth_status, reason).
#' @noRd
contrastTruthTable <- function(contrast, am, species) {
    ends <- strsplit(contrast, "-", fixed = TRUE)[[1L]]
    expected <- contrastExpected(am, ends[[1L]], ends[[2L]])
    out <- data.frame(
        key = species$key,
        class = NA_character_,
        expected = NA_real_,
        truth_status = species$truth_status,
        reason = species$reason,
        stringsAsFactors = FALSE
    )
    is_scored <- species$truth_status == "scored"
    yeast <- is_scored & species$species %in% "yeast"
    ecoli <- is_scored & species$species %in% "ecoli"
    human <- is_scored & species$species %in% "human"
    out$class[yeast] <- "changed"
    out$expected[yeast] <- expected$yeast
    out$class[ecoli] <- "null"
    out$expected[ecoli] <- expected$ecoli
    if (identical(contrast, VBG_CONTRAST)) {
        out$truth_status[human] <- "not_scored"
        out$reason[human] <- "human background changes with the cell line: not scored (section 5.2)"
    } else {
        out$class[human] <- if (expected$human == 0) "null" else "changed"
        out$expected[human] <- expected$human
    }
    out
}

#' The truth tables: one table per contrast, named by the contrast id (ticket 4.3, 5.3)
#'
#' Reads the weighed amounts (and asserts the values of 5.3.1 and the lifecycle values of 4.3), the
#' three FASTAs and the report's `Protein.Group` and `Protein.Ids` columns; no arm output. The
#' harness's `expected` is one number per key, so there is one table per contrast; the scoring
#' call must score each table on its own contrast.
#' @param data_dir The verified inputs.
#' @return Named list of data frames, columns key, class, expected, truth_status, reason.
#' @noRd
buildTruth <- function(data_dir) {
    am <- readSheetAmounts(inputPath("design_sheet", data_dir))
    checkAmounts(am)
    checkLifecycleAmounts(am)
    species <- loadKeyState(data_dir)$species
    tables <- lapply(TRUTH_CONTRASTS, contrastTruthTable, am = am, species = species)
    stats::setNames(tables, TRUTH_CONTRASTS)
}

# ---------------------------------------------------------------------------------------------
# Units (ticket 4.3, 5.2, 5.9)
# ---------------------------------------------------------------------------------------------

#' Write one unit's files and return its entry for the harness
#'
#' `report.parquet`: the report rows of the unit's runs, all columns unchanged and no row
#' filtered (ticket 4.3 step 3); `design.tsv`; `contrasts.tsv`; `baseline-quant.tsv`.
#' @param unit_id Unit id.
#' @param dataset_id Data set id.
#' @param design The unit's design (sample, group, replicate, run).
#' @param dataset_table Arrow table of the data set's report rows.
#' @param contrasts Contrast ids of the data set.
#' @param work_dir The preparation's work folder.
#' @param fasta_path The concatenated search FASTA.
#' @param accessions Distinct accessions of the whole report.
#' @param unit_role "full" or "deletion"; `slot` the dropped replicate (NA for a full unit).
#' @noRd
writeUnit <- function(unit_id, dataset_id, design, dataset_table, contrasts, work_dir, fasta_path,
                      accessions, unit_role = "full", slot = NA_integer_) {
    unit_dir <- file.path(work_dir, dataset_id, unit_id)
    dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)
    unit_runs <- design$run
    unit_table <- dplyr::compute(dplyr::filter(dataset_table, Run %in% unit_runs))
    report_path <- file.path(unit_dir, "report.parquet")
    arrow::write_parquet(unit_table, report_path)
    rows <- dplyr::collect(dplyr::select(unit_table, dplyr::all_of(BASELINE_COLUMNS)))
    quant <- buildBaselineQuant(as.data.frame(rows), stats::setNames(design$sample, design$run))
    quant_path <- file.path(unit_dir, "baseline-quant.tsv")
    design_path <- file.path(unit_dir, "design.tsv")
    contrasts_path <- file.path(unit_dir, "contrasts.tsv")
    writeTsv(quant, quant_path)
    writeTsv(design[, c("run", "sample", "group", "replicate")], design_path)
    writeTsv(data.frame(contrast = contrasts), contrasts_path)
    list(
        dataset = dataset_id,
        unit = unit_id,
        unit_role = unit_role,
        slot = slot,
        files = list(
            search_results = report_path, fasta = fasta_path, baseline_quant = quant_path
        ),
        design = design[, c("sample", "group", "replicate", "run")],
        design_path = design_path,
        contrasts = contrasts,
        contrast_pairs = contrastPairs(contrasts),
        import_tool = "diann",
        import_values = list(),
        assays = NULL,
        accessions = accessions
    )
}

#' Write a tab-separated table with a header, no quotes and no row names
#' @noRd
writeTsv <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

#' The unit ids of a data set: `<id>-full` and, for each leave-one-slot-out set, `<id>-del<r>`
#' @noRd
unitIds <- function(dataset_id) {
    spec <- DATASETS[[dataset_id]]
    c(paste0(dataset_id, "-full"), sprintf("%s-del%d", dataset_id, spec$deletion_slots))
}

#' The units of one data set from the parsed run table
#' @noRd
dataSetUnits <- function(dataset_id, parsed, report, work_dir, fasta_path, accessions) {
    spec <- DATASETS[[dataset_id]]
    rows <- parsed[
        parsed$spd == spec$spd & parsed$load_ng == spec$load_ng & parsed$mix %in% spec$mixes, ,
        drop = FALSE
    ]
    if (nrow(rows) != length(spec$mixes) * RUNS_PER_CELL) {
        n_rows <- nrow(rows)
        abortPrep("data set {dataset_id} selects {n_rows} runs", "val_spec_invalid")
    }
    dataset_runs <- rows$run
    dataset_table <- dplyr::compute(dplyr::filter(report, Run %in% dataset_runs))
    full <- unitDesign(rows, spec$mixes)
    designs <- c(
        list(full),
        lapply(spec$deletion_slots, \(r) dropSlot(full, r))
    )
    roles <- c("full", rep("deletion", length(spec$deletion_slots)))
    slots <- c(NA_integer_, as.integer(spec$deletion_slots))
    ids <- unitIds(dataset_id)
    units <- lapply(seq_along(ids), \(i) {
        writeUnit(
            ids[[i]], dataset_id, designs[[i]], dataset_table, spec$contrasts, work_dir,
            fasta_path, accessions, unit_role = roles[[i]], slot = slots[[i]]
        )
    })
    stats::setNames(units, ids)
}

#' The search FASTA given to the workflow: human, yeast, E. coli, in that order (ticket 4.1)
#' @noRd
writeSearchFasta <- function(data_dir, work_dir) {
    path <- file.path(work_dir, "search.fasta")
    lines <- unlist(
        lapply(SPECIES_FASTA, \(role) readLines(inputPath(role, data_dir), warn = FALSE)),
        use.names = FALSE
    )
    writeLines(lines, path)
    path
}

#' Counts of the preparation, written to `prepare-counts.tsv` (no value is printed)
#'
#' Includes the protein-group count the print-size check of KIT-295 9.5 item 21 assumes (at most
#' 8,335 for PXD055981) and the number of keys whose class changes under the declared
#' group-string-only sensitivity of ticket 5.3.3.
#' @noRd
prepareCounts <- function(key_state, parsed, units) {
    species <- key_state$species
    other <- key_state$species_group_only
    sameValue <- \(a, b) ifelse(is.na(a) | is.na(b), is.na(a) & is.na(b), a == b)
    changed <- !(sameValue(species$species, other$species) &
        sameValue(species$truth_status, other$truth_status))
    counts <- c(
        runs_parsed = nrow(parsed),
        protein_groups = length(key_state$keys),
        keys_yeast = sum(species$species %in% "yeast"),
        keys_human = sum(species$species %in% "human"),
        keys_ecoli = sum(species$species %in% "ecoli"),
        keys_ambiguous = sum(species$truth_status == "ambiguous"),
        keys_excluded = sum(species$truth_status == "excluded"),
        keys_class_changes_group_string_only = sum(changed),
        units = length(units)
    )
    data.frame(item = names(counts), value = unname(counts), stringsAsFactors = FALSE)
}

#' Prepare the inputs (the harness contract; ticket 4.3)
#'
#' Parses the 288 runs, assigns replicate indices, builds the key tables of the whole report,
#' writes the concatenated search FASTA and, for each requested data set, the units' report
#' subsets, designs, contrasts and baseline input tables. `datasets` defaults to every data set of
#' section 5.2 plus the lifecycle; the KIT-295 runner asks for `"p15"` only.
#' @param data_dir The verified inputs.
#' @param work_dir The preparation's work folder.
#' @param datasets Data set ids to build.
#' @return list(units, features, counts); `units` is a named list (unit id to the entry
#'   `writeUnit()` documents), `features` is data.frame(assay, feature_id) over every Protein.Group
#'   of the report, `counts` the table also written to `prepare-counts.tsv`.
#' @noRd
prepareInputs <- function(data_dir, work_dir, datasets = names(DATASETS)) {
    checkmate::assert_subset(datasets, names(DATASETS), empty.ok = FALSE)
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    report_path <- inputPath("diann_report", data_dir)
    report <- arrow::open_dataset(report_path, format = "parquet")
    runs <- dplyr::collect(dplyr::distinct(dplyr::select(report, dplyr::all_of("Run"))))$Run
    parsed <- parseRunNames(as.character(runs))
    checkRunDesign(parsed)
    parsed <- assignReplicates(parsed)
    parsed$sample <- sampleNames(parsed$run)
    key_state <- loadKeyState(data_dir)
    fasta_path <- writeSearchFasta(data_dir, work_dir)
    accessions <- sort(unique(key_state$accessions$accession), method = "radix")
    units <- list()
    for (dataset_id in datasets) {
        units <- c(
            units,
            dataSetUnits(dataset_id, parsed, report, work_dir, fasta_path, accessions)
        )
    }
    writeTsv(
        data.frame(key = key_state$species$key, species = key_state$species$species,
                   species_group_string_only = key_state$species_group_only$species,
                   truth_status = key_state$species$truth_status,
                   reason = key_state$species$reason, stringsAsFactors = FALSE),
        file.path(work_dir, "key-species.tsv")
    )
    counts <- prepareCounts(key_state, parsed, units)
    writeTsv(counts, file.path(work_dir, "prepare-counts.tsv"))
    list(
        units = units,
        features = data.frame(
            assay = "all", feature_id = key_state$keys, stringsAsFactors = FALSE
        ),
        counts = counts
    )
}

#' What the KIT-295 ticket-side runner passes to `msrval::valRunWorkflow` for one unit and route
#'
#' `route` is `prot_dia` (DIA) or `prot_dia_limpa` (DIA with limpa). The forced setting of the
#' ticket (5.4, `mixed_species_fasta = TRUE`, with the organism filter off) goes in `forced_inputs`
#' with its reason. The arm (`arm`), the seed, the UniProt cache, the annotation rule, `roles` for
#' supplied controls and `technical_replicates = FALSE` are the runner's. No technical-replicate
#' structure is declared (5.4).
#' @param unit A unit entry of `prepareInputs()$units`.
#' @param route "prot_dia" or "prot_dia_limpa".
#' @return list(script_args, files, design, forced_inputs) for `valActionScript()` and
#'   `valRunWorkflow()`.
#' @noRd
workflowCall <- function(unit, route = c("prot_dia", "prot_dia_limpa")) {
    route <- match.arg(route)
    forced_inputs <- structure(
        list(mixed_species_fasta = TRUE),
        reason = paste(
            "mixed-species FASTA: the app's help text asks for the box when the FASTA holds",
            "proteins of several species; the organism filter stays off (ticket 2.2, 5.4)"
        )
    )
    list(
        script_args = list(
            route = route,
            assays = unit$assays,
            import_tool = unit$import_tool,
            import_values = unit$import_values,
            contrasts = unit$contrast_pairs
        ),
        files = unit$files[c("search_results", "fasta")],
        design = unit$design[, c("sample", "group")],
        forced_inputs = forced_inputs
    )
}
