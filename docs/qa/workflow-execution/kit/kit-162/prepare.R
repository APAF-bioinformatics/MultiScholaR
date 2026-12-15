# KIT-162 preparation (ticket sections 4.1, 5, 6.2, 6.3, 6.4, 6.7 "Uncertainty"; KIT-159 7.8 step 5;
# KIT-295 4.5, 4.6; KIT-296 3.3, the variant `tmt_tech`).
#
# Sourced by the harness in an isolated environment after the inputs are fetched and verified.
# Reads only the declared roles of `inputs.tsv`; writes only under `work_dir`.
#
# Entry points (the harness contract):
#   prepareInputs(data_dir, work_dir, ...)  roll-up tables, units, key universe, designs
#   buildTruth(data_dir, unique_source)     one truth table per contrast (ticket 6.3)
#   featureKey(feature_id, arm)             scoring key of a feature (ticket 6.4)
#   inTaxon(keys, taxon_id)                 the declaration's annotation.in_taxon (ticket 4.1)
# Helpers for the KIT-295 ticket-side runner:
#   workflowCall(unit, route)               what valRunWorkflow needs for one unit
#   suppliedControls(feature_ids)           HeLa-background controls from a pre-RUV state (KIT-295 4.6)
#   rollupTmtPsms(psms, annotation, variant, per_injection)   the declared roll-up R1 to R11
#
# Choices the ticket leaves open are marked "OPEN CHOICE" and listed in PREP-NOTES.md and in the
# last section of frozen-rules.md. Not in this file (the ticket's own phases, not the stage's):
# the phase `pre` check functions F2, F2b, F5, F7 and MS, the check of a table against
# `rollup-hashes.tsv` in later jobs, `score-k162.R`, `published-k162.R`.

# ---------------------------------------------------------------------------------------------
# Constants (ticket 2.1, 4.1, 5.1, 5.2, 6.2, 6.3)
# ---------------------------------------------------------------------------------------------

# One data directory per dataset id of inputs.tsv (ticket 4.2: val-data/zenodo14767905/).
INPUT_DATASET <- "zenodo14767905"

INPUT_FILES <- c(
    psms = "spikein1_psms.txt",
    annotation = "spikein1_annotations.csv",
    fasta_human = "uniprot_HSapiens_80k_03_2024.fasta",
    fasta_ups = "Sigma_UPS.fasta",
    ups_unique = "UPS1_unique.fasta"
)
# Roles that may be unavailable (ticket 4.1: optional = TRUE in draft-inputs.tsv).
OPTIONAL_ROLES <- c("fasta_ups", "ups_unique")

# The ten reporter channels in the order of R11 and their PSM columns.
CHANNELS <- c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131")
REPORTER_COLUMNS <- paste0("Abundance: ", CHANNELS)

# The columns read from the PSM file (ticket 9: `data.table::fread(select = )`).
PSM_COLUMNS <- c(
    "Checked", "PSM Ambiguity", "Annotated Sequence", "Modifications", "Marked as", "# Proteins",
    "Master Protein Accessions", "Protein Accessions", "Charge", "Isolation Interference [%]",
    "Average Reporter S/N", "First Scan", "Spectrum File", "Ions Score", "Percolator q-Value",
    REPORTER_COLUMNS
)

ANNOTATION_COLUMNS <- c(
    "Run", "Fraction", "TechRepMixture", "Channel", "Condition", "Mixture", "BioReplicate"
)
N_MIXTURES <- 5L
N_RUNS <- 3L
Q_VALUE_LIMIT <- 0.01

# Levels (ticket 2.1, 6.3): condition label of the annotation, group label of the design (no
# leading digit, ticket 6.2) and the UPS1 amount in fmol.
LEVELS <- data.frame(
    group = c("L1", "L0667", "L05", "L0125"),
    condition = c(1, 0.667, 0.5, 0.125),
    fmol = c(500, 333, 250, 62.5),
    stringsAsFactors = FALSE
)
# Group order of the design (ticket 6.2).
GROUPS <- c("L0125", "L05", "L0667", "L1", "Norm")

# The six pairwise contrasts among the four levels (ticket 6.2, 6.3). OPEN CHOICE: the order is not
# stated; the primary `L1-L05` first, then the order of the table in 6.3.
PRIMARY_CONTRAST <- "L1-L05"
CONTRASTS <- c(
    "L1-L05", "L0667-L05", "L1-L0667", "L05-L0125", "L0667-L0125", "L1-L0125"
)

# Stop rule of 6.3 / F7: fewer than 15 scored positives for P1 in R0.
MIN_POSITIVES <- 15L

# Roll-up variants (ticket 5.1, 5.2). `interference_max` and `sn_min` NA = no cut; `reporters`: how
# many of the ten reporters must be positive ("all" = R8, "six" = R5-partial, "any" = R6-present);
# `summary`: "sum" (R9) or "medpolish" (R4-mp, R5-partial); `runs`: technical runs kept (NULL = all).
VARIANTS <- list(
    "R0" = list(interference_max = NA_real_, sn_min = NA_real_, reporters = "all",
                summary = "sum", runs = NULL),
    "R1-50" = list(interference_max = 50, sn_min = NA_real_, reporters = "all",
                   summary = "sum", runs = NULL),
    "R2-30" = list(interference_max = 30, sn_min = NA_real_, reporters = "all",
                   summary = "sum", runs = NULL),
    "R3-sn" = list(interference_max = NA_real_, sn_min = 10, reporters = "all",
                   summary = "sum", runs = NULL),
    "R4-mp" = list(interference_max = NA_real_, sn_min = NA_real_, reporters = "all",
                   summary = "medpolish", runs = NULL),
    "R5-partial" = list(interference_max = NA_real_, sn_min = NA_real_, reporters = "six",
                        summary = "medpolish", runs = NULL),
    "R6-present" = list(interference_max = NA_real_, sn_min = NA_real_, reporters = "any",
                        summary = "sum", runs = NULL),
    "T1" = list(interference_max = NA_real_, sn_min = NA_real_, reporters = "all",
                summary = "sum", runs = 1L)
)
REPORTERS_NEEDED <- c(all = 10L, six = 6L, any = 1L)

# Units of the leave-one-mixture-out generator (ticket 6.7 "Uncertainty") and the lifecycle units
# (8.1 F6): `l30` (mixtures 1 to 3) and `l30-m3` (mixtures 1 and 2). Numbered by mixture as the
# annotation numbers them (register A41).
UNIT_SPECS <- data.frame(
    unit = c("R0-full", paste0("R0-m", 1:5), "l30", "l30-m3"),
    unit_role = c("full", rep("deletion", 5), "full", "deletion"),
    group_of = c("", rep("R0-full", 5), "", "l30"),
    class = c(rep("counted", 6), "lifecycle", "lifecycle"),
    mixtures = c("1;2;3;4;5", "2;3;4;5", "1;3;4;5", "1;2;4;5", "1;2;3;5", "1;2;3;4", "1;2;3", "1;2"),
    stringsAsFactors = FALSE
)
TECH_UNIT <- "tmt_tech-full"

# Process state: the standardised PSM table and the roll-ups are built once per process and reused
# by buildTruth(), featureKey() and inTaxon(), which have no data directory argument.
.k162 <- new.env(parent = emptyenv())
.k162$state <- list()
.k162$data_dir <- NULL

# ---------------------------------------------------------------------------------------------
# Conditions and paths
# ---------------------------------------------------------------------------------------------

#' Abort with a classed condition (the harness's val_error family)
#' @noRd
abortPrep <- function(msg, class, .envir = parent.frame()) {
    cli::cli_abort(msg, class = c(class, "val_error"), .envir = .envir)
}

#' The path of a declared input: the harness registry when it holds the role, else the folder
#'
#' An optional role (`fasta_ups`, `ups_unique`) that is not available returns NULL.
#' @noRd
inputPath <- function(role, data_dir) {
    if (requireNamespace("msrval", quietly = TRUE)) {
        registered <- tryCatch(
            msrval::valInputPath(role),
            val_input_undeclared = \(e) NULL,
            error = \(e) NULL
        )
        if (!is.null(registered)) {
            return(registered)
        }
    }
    file <- INPUT_FILES[[role]]
    candidates <- c(file.path(data_dir, INPUT_DATASET, file), file.path(data_dir, file))
    hit <- candidates[file.exists(candidates)]
    if (length(hit) == 0L) {
        if (role %in% OPTIONAL_ROLES) {
            return(NULL)
        }
        abortPrep("the input {role} ({file}) is not under {data_dir}", "val_spec_invalid")
    }
    hit[[1L]]
}

#' Write a tab-separated table with a header, no quotes and no row names
#' @noRd
writeTsv <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# ---------------------------------------------------------------------------------------------
# Annotation and run identity (ticket 5.1 R1, 6.2)
# ---------------------------------------------------------------------------------------------

#' Parse the annotation table (the file's columns, as character) into the design facts
#'
#' Refuses unless the table is the complete 5 x 3 x 10 layout of ticket 2.1: every (mixture,
#' technical run, channel) once, the ten channels of R11, a known condition, the same condition for
#' a (mixture, channel) in the three technical runs, and `Norm` on channels 126 and 131.
#' @param ann data.frame with the columns of ANNOTATION_COLUMNS.
#' @return data.frame(mixture, run, channel, group), 150 rows.
#' @noRd
parseAnnotation <- function(ann) {
    checkmate::assert_data_frame(ann)
    checkmate::assert_names(names(ann), must.include = ANNOTATION_COLUMNS)
    mixture <- suppressWarnings(as.integer(sub("^Mixture", "", trimws(ann$Mixture))))
    run <- suppressWarnings(as.integer(trimws(ann$TechRepMixture)))
    channel <- trimws(ann$Channel)
    condition <- trimws(ann$Condition)
    cond_num <- suppressWarnings(as.numeric(condition))
    group <- ifelse(
        condition == "Norm", "Norm",
        LEVELS$group[match(cond_num, LEVELS$condition)]
    )
    out <- data.frame(
        mixture = mixture, run = run, channel = channel, group = group,
        stringsAsFactors = FALSE
    )
    expected <- N_MIXTURES * N_RUNS * length(CHANNELS)
    if (nrow(out) != expected || anyNA(out) ||
        !all(out$mixture %in% seq_len(N_MIXTURES)) || !all(out$run %in% seq_len(N_RUNS)) ||
        !all(out$channel %in% CHANNELS)) {
        n_rows <- nrow(out)
        abortPrep(
            "the annotation is not the 5 mixtures x 3 runs x 10 channels of section 2.1 ({n_rows} rows)",
            "val_spec_invalid"
        )
    }
    if (anyDuplicated(out[, c("mixture", "run", "channel")]) > 0L) {
        abortPrep("a (mixture, run, channel) of the annotation is repeated", "val_spec_invalid")
    }
    per_plex <- tapply(out$group, list(out$mixture, out$channel), \(g) length(unique(g)))
    if (any(per_plex != 1L)) {
        abortPrep(
            "a (mixture, channel) has different conditions in its technical runs",
            "val_spec_invalid"
        )
    }
    reference <- out$channel %in% c("126", "131")
    if (!all(out$group[reference] == "Norm") || any(out$group[!reference] == "Norm")) {
        abortPrep("the reference channels are not exactly 126 and 131", "val_spec_invalid")
    }
    out[order(out$mixture, out$run, match(out$channel, CHANNELS)), , drop = FALSE]
}

#' Read the deposited annotation file
#' @noRd
readAnnotation <- function(path) {
    ann <- utils::read.csv(
        path, colClasses = "character", check.names = FALSE, strip.white = TRUE,
        stringsAsFactors = FALSE
    )
    parseAnnotation(ann)
}

#' Mixture and technical run of `Spectrum File` values (ticket 5.1 R1: `Mixture{m}_{t}.raw`)
#'
#' OPEN CHOICE: the run suffix is `_01` to `_03` in the file name (ticket 2.1); a leading folder,
#' a leading label, no leading zero and the extension `.raw` are all tolerated, not required.
#' Any other name is refused.
#' @param files Character vector of distinct `Spectrum File` values.
#' @return data.frame(file, mixture, run).
#' @noRd
parseSpectrumFile <- function(files) {
    checkmate::assert_character(files, any.missing = FALSE, min.len = 1L)
    base <- basename(files)
    pattern <- "(?:^|[^A-Za-z0-9])Mixture([1-5])_0?([1-3])(?:\\.raw)?$"
    hits <- regmatches(base, regexec(pattern, base, perl = TRUE))
    bad <- lengths(hits) == 0L
    if (any(bad)) {
        n_bad <- sum(bad)
        first_bad <- base[bad][[1L]]
        abortPrep(
            "{n_bad} spectrum file name(s) are not Mixture<m>_<t>.raw; first: {first_bad}",
            "val_spec_invalid"
        )
    }
    parts <- do.call(rbind, hits)
    data.frame(
        file = files, mixture = as.integer(parts[, 2L]), run = as.integer(parts[, 3L]),
        stringsAsFactors = FALSE
    )
}

# ---------------------------------------------------------------------------------------------
# The PSM table, standardised (ticket 5.1 R1)
# ---------------------------------------------------------------------------------------------

#' TRUE for a Protein Accessions string with an accession that ends in `ups` (the PSM file's own
#' UPS naming, ticket 6.3)
#' @noRd
isUpsString <- function(x) {
    grepl("ups\\s*($|;)", as.character(x))
}

#' The PSM table with the columns the roll-up reads, in plain names
#'
#' Asserts that the runs of the file are the runs of the annotation (R1). `psms` carries the
#' column names of the deposited file (`Spectrum File`, `Protein Accessions`, ...).
#' @param psms data.frame with the columns of PSM_COLUMNS (at least those used below).
#' @param annotation data.frame(mixture, run, channel, group) from `parseAnnotation()`.
#' @return list(rows = data.frame, reporters = numeric matrix, one row per PSM, ten columns).
#' @noRd
standardisePsms <- function(psms, annotation) {
    used <- c(
        "PSM Ambiguity", "Marked as", "# Proteins", "Protein Accessions", "Isolation Interference [%]",
        "Average Reporter S/N", "First Scan", "Spectrum File", "Percolator q-Value", REPORTER_COLUMNS
    )
    gone <- setdiff(used, names(psms))
    if (length(gone) > 0L) {
        first_gone <- gone[[1L]]
        abortPrep("the PSM table lacks the column {first_gone}", "val_spec_invalid")
    }
    files <- unique(as.character(psms[["Spectrum File"]]))
    if (anyNA(files)) {
        abortPrep("a PSM has no Spectrum File", "val_spec_invalid")
    }
    parsed <- parseSpectrumFile(files)
    key_files <- paste(parsed$mixture, parsed$run)
    key_annotation <- unique(paste(annotation$mixture, annotation$run))
    if (anyDuplicated(key_files) > 0L || !setequal(key_files, key_annotation)) {
        abortPrep(
            "the runs of the PSM file are not the runs of the annotation (ticket 5.1 R1)",
            "val_spec_invalid"
        )
    }
    at <- match(as.character(psms[["Spectrum File"]]), files)
    scan <- suppressWarnings(as.numeric(psms[["First Scan"]]))
    if (anyNA(scan)) {
        abortPrep("a PSM has no First Scan", "val_spec_invalid")
    }
    accession <- trimws(as.character(psms[["Protein Accessions"]]))
    accession[is.na(accession)] <- ""
    rows <- data.frame(
        row = seq_len(nrow(psms)),
        mixture = parsed$mixture[at],
        run = parsed$run[at],
        spectrum_file = as.character(psms[["Spectrum File"]]),
        first_scan = scan,
        accession = accession,
        n_proteins = suppressWarnings(as.integer(psms[["# Proteins"]])),
        ambiguity = as.character(psms[["PSM Ambiguity"]]),
        marked_as = as.character(psms[["Marked as"]]),
        q = suppressWarnings(as.numeric(psms[["Percolator q-Value"]])),
        interference = suppressWarnings(as.numeric(psms[["Isolation Interference [%]"]])),
        sn = suppressWarnings(as.numeric(psms[["Average Reporter S/N"]])),
        class = ifelse(isUpsString(accession), "UPS", "HeLa"),
        stringsAsFactors = FALSE
    )
    reporters <- as.matrix(as.data.frame(lapply(
        psms[REPORTER_COLUMNS], \(v) suppressWarnings(as.numeric(v))
    )))
    dimnames(reporters) <- list(NULL, CHANNELS)
    list(rows = rows, reporters = reporters)
}

# ---------------------------------------------------------------------------------------------
# The roll-up R1 to R11 (ticket 5.1, 5.2)
# ---------------------------------------------------------------------------------------------

PLEXES <- c(paste0("mixture", seq_len(N_MIXTURES)), "all")

#' Counts of one roll-up step, by class (UPS, HeLa) and plex (ticket 5.1: "every count recorded by
#' class and by plex"; the columns of `steps.tsv`, ticket 4.2)
#' @noRd
stepRows <- function(step, reason, before, after) {
    pick <- \(rows, cl, px) {
        sel <- rows$class == cl
        if (px != "all") {
            sel <- sel & rows$mixture == as.integer(sub("^mixture", "", px))
        }
        sel
    }
    out <- list()
    for (cl in c("UPS", "HeLa")) {
        for (px in PLEXES) {
            kept <- pick(after, cl, px)
            out[[length(out) + 1L]] <- data.frame(
                step = step, reason = reason, class = cl, plex = px,
                psms_in = sum(pick(before, cl, px)), psms_out = sum(kept),
                proteins = length(unique(after$accession[kept])),
                stringsAsFactors = FALSE
            )
        }
    }
    do.call(rbind, out)
}

#' The protein abundances of one plex (R9, or the median polish of 5.2): one row per accession,
#' one column per channel
#'
#' "sum": the sum of the positive reporter values of the accession's PSMs; NA where no PSM has the
#' channel present. "medpolish": Tukey's median polish (`stats::medpolish`) of log2 over the PSM by
#' channel matrix, value = overall + channel effect, returned as 2^x; a missing cell stays missing.
#' @param accession Accession of each PSM.
#' @param reporters PSM by channel matrix.
#' @param method "sum" or "medpolish".
#' @return Numeric matrix, rows named by the accessions in radix order, columns CHANNELS.
#' @noRd
summarisePlex <- function(accession, reporters, method = c("sum", "medpolish")) {
    method <- match.arg(method)
    keys <- sort(unique(accession), method = "radix")
    out <- matrix(
        NA_real_, nrow = length(keys), ncol = length(CHANNELS),
        dimnames = list(keys, CHANNELS)
    )
    if (length(keys) == 0L) {
        return(out)
    }
    present <- !is.na(reporters) & reporters > 0
    if (method == "sum") {
        values <- reporters
        values[!present] <- 0
        sums <- rowsum(values, accession)
        counts <- rowsum(present * 1, accession)
        sums[counts == 0] <- NA_real_
        out[rownames(sums), ] <- sums
    } else {
        by_key <- split(seq_along(accession), accession)
        for (key in names(by_key)) {
            cells <- reporters[by_key[[key]], , drop = FALSE]
            cells[!present[by_key[[key]], , drop = FALSE]] <- NA_real_
            fit <- stats::medpolish(log2(cells), na.rm = TRUE, trace.iter = FALSE)
            out[key, ] <- 2^(fit$overall + fit$col)
        }
    }
    out
}

#' One plex's table in the layout of R11: `Accession` and the ten `Abundance: F1: <channel>, Sample`
#' columns
#' @noRd
plexTable <- function(mat) {
    accession <- if (is.null(rownames(mat))) character(0L) else rownames(mat)  # a zero-row matrix has no rownames
    out <- data.frame(Accession = accession, mat, check.names = FALSE, stringsAsFactors = FALSE)
    names(out) <- c("Accession", sprintf("Abundance: F1: %s, Sample", CHANNELS))
    rownames(out) <- NULL
    out
}

#' The roll-up of a standardised PSM table (R1 to R10; R11 is `writeRollup`)
#'
#' Applied in the order of ticket 5.1; the variant (5.2) changes R7, adds the S/N cut, replaces R8,
#' replaces the sum by the median polish, or keeps technical run 1 only. `per_injection = TRUE`
#' keeps the three technical runs of a mixture as separate tables (KIT-296 3.3, `tmt_tech`): R1 to R8
#' apply unchanged and R9 sums within a (mixture, run) instead of within a mixture.
#' @param p `standardisePsms()` result.
#' @param variant One of names(VARIANTS).
#' @param per_injection One table per (mixture, run) instead of per mixture.
#' @return list(tables = named list (`mixture<m>` or `mixture<m>_run<t>`) of data.frames,
#'   steps = data.frame(step, reason, class, plex, psms_in, psms_out, proteins)).
#' @noRd
rollupStandardised <- function(p, variant = "R0", per_injection = FALSE) {
    spec <- VARIANTS[[variant]]
    if (is.null(spec)) {
        abortPrep("unknown roll-up variant {variant}", "val_spec_invalid")
    }
    st <- new.env(parent = emptyenv())
    st$rows <- p$rows
    st$rep <- p$reporters
    st$steps <- list()
    apply_step <- function(step, reason, keep = NULL) {
        before <- st$rows
        if (!is.null(keep)) {
            keep <- keep & !is.na(keep)
            st$rows <- st$rows[keep, , drop = FALSE]
            st$rep <- st$rep[keep, , drop = FALSE]
        }
        st$steps[[length(st$steps) + 1L]] <- stepRows(step, reason, before, st$rows)
    }

    apply_step("R1", "all runs of the annotation")
    if (!is.null(spec$runs)) {
        apply_step("T1", "technical run 1 of each mixture only", st$rows$run %in% spec$runs)
    }
    # R2: the export is already filtered; a row above 0.01 is refused, not dropped.
    if (any(is.na(st$rows$q) | st$rows$q > Q_VALUE_LIMIT)) {
        abortPrep(
            "a PSM has a Percolator q-value above {Q_VALUE_LIMIT} or none (R2)",
            "val_spec_invalid"
        )
    }
    apply_step("R2", "Percolator q-value at most 0.01 (asserted)")
    apply_step("R3", "PSM Ambiguity is Rejected", !(st$rows$ambiguity %in% "Rejected"))
    apply_step(
        "R4", "more than one protein, or no single accession",
        st$rows$n_proteins %in% 1L & nzchar(st$rows$accession) &
            !grepl(";", st$rows$accession, fixed = TRUE)
    )

    # R5: one identification per spectrum (Spectrum File, First Scan).
    key <- match(
        paste(st$rows$spectrum_file, st$rows$first_scan, sep = "\r"),
        unique(paste(st$rows$spectrum_file, st$rows$first_scan, sep = "\r"))
    )
    n_psm <- tabulate(key, nbins = max(c(key, 0L)))
    pair <- !duplicated(paste(key, st$rows$accession, sep = "\r"))
    n_accession <- tabulate(key[pair], nbins = max(c(key, 0L)))
    conflict <- n_psm[key] > 1L & n_accession[key] > 1L
    apply_step("R5", "spectrum names different accessions: all dropped", !conflict)
    key <- match(
        paste(st$rows$spectrum_file, st$rows$first_scan, sep = "\r"),
        unique(paste(st$rows$spectrum_file, st$rows$first_scan, sep = "\r"))
    )
    apply_step("R5", "spectrum names one accession twice: first in file order kept", !duplicated(key))

    # R6: the accession's UPS status against `Marked as`.
    marked_ups <- grepl("UPS", st$rows$marked_as, fixed = TRUE)
    apply_step("R6", "UPS status disagrees with Marked as", isUpsString(st$rows$accession) == marked_ups)

    # R7 (and its variants): the interference cut; the S/N cut of R3-sn.
    if (is.na(spec$interference_max)) {
        apply_step("R7", "no interference cut")
    } else {
        apply_step(
            "R7", sprintf("interference above %g percent or missing", spec$interference_max),
            st$rows$interference <= spec$interference_max
        )
    }
    if (!is.na(spec$sn_min)) {
        apply_step(
            "R3-sn", sprintf("Average Reporter S/N below %g or missing", spec$sn_min),
            st$rows$sn >= spec$sn_min
        )
    }

    # R8 (and its variants): the reporters that must be present and positive.
    positive <- !is.na(st$rep) & st$rep > 0
    needed <- REPORTERS_NEEDED[[spec$reporters]]
    apply_step(
        "R8", sprintf("fewer than %d of the ten reporters present and positive", needed),
        rowSums(positive) >= needed
    )

    # R9: the protein abundance per (mixture [, run]), accession and channel.
    group_id <- if (per_injection) {
        sprintf("mixture%d_run%d", st$rows$mixture, st$rows$run)
    } else {
        sprintf("mixture%d", st$rows$mixture)
    }
    all_ids <- if (per_injection) {
        as.vector(t(outer(seq_len(N_MIXTURES), seq_len(N_RUNS), sprintf, fmt = "mixture%d_run%d")))
    } else {
        sprintf("mixture%d", seq_len(N_MIXTURES))
    }
    tables <- lapply(all_ids, \(id) {
        at <- which(group_id == id)
        plexTable(summarisePlex(st$rows$accession[at], st$rep[at, , drop = FALSE], spec$summary))
    })
    names(tables) <- all_ids
    # The kept PSMs and proteins of the final step, by plex.
    apply_step("R9", "summed per plex and channel (no normalisation, no imputation: R10)")
    list(tables = tables, steps = do.call(rbind, st$steps))
}

#' The declared roll-up from a PSM table to protein tables (ticket 5.1)
#'
#' @param psms data.frame with the columns of the deposited PSM file (original names).
#' @param annotation data.frame(mixture, run, channel, group) from `parseAnnotation()`.
#' @param variant One of names(VARIANTS); "R0" is the primary rule.
#' @param per_injection One table per (mixture, technical run) (KIT-296, `tmt_tech`).
#' @return list(tables, steps) as `rollupStandardised()`.
#' @noRd
rollupTmtPsms <- function(psms, annotation, variant = "R0", per_injection = FALSE) {
    rollupStandardised(standardisePsms(psms, annotation), variant, per_injection)
}

#' Write the tables of a roll-up (R11): one tab-separated file per table, `steps.tsv`, and the
#' SHA-256 of every table in `rollup-hashes.tsv`
#' @param roll `rollupStandardised()` result.
#' @param dir Output folder (created).
#' @param variant Variant id, recorded in the hash table.
#' @return data.frame(variant, table, sha256) as written.
#' @noRd
writeRollup <- function(roll, dir, variant) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    paths <- file.path(dir, paste0(names(roll$tables), ".tsv"))
    for (i in seq_along(paths)) {
        writeTsv(roll$tables[[i]], paths[[i]])
    }
    writeTsv(roll$steps, file.path(dir, "steps.tsv"))
    hashes <- data.frame(
        variant = variant, table = names(roll$tables),
        sha256 = vapply(paths, \(f) digest::digest(file = f, algo = "sha256"), character(1L)),
        stringsAsFactors = FALSE
    )
    rownames(hashes) <- NULL
    writeTsv(hashes, file.path(dir, "rollup-hashes.tsv"))
    hashes
}

# ---------------------------------------------------------------------------------------------
# Process state: PSMs, roll-ups, truth evidence
# ---------------------------------------------------------------------------------------------

#' Evidence for the unique-UPS subset (ticket 6.3), from the rows left after R2 and R3 only
#'
#' `marker`: some single-accession PSM of the accession carries "UPS Unique" in `Marked as`.
#' `rule`: the accession's base (without `ups`) is not seen for any PSM (any accession of any
#' `Protein Accessions` string). OPEN CHOICE: both are evaluated on the rows after R2 and R3; the
#' ticket names that row set for the rule only.
#' @param p `standardisePsms()` result.
#' @return data.frame(accession, base, marker, rule), UPS accessions of single-accession PSMs.
#' @noRd
upsEvidence <- function(p) {
    rows <- p$rows
    rows <- rows[!is.na(rows$q) & rows$q <= Q_VALUE_LIMIT & !(rows$ambiguity %in% "Rejected"), ,
                 drop = FALSE]
    single <- rows[rows$n_proteins %in% 1L & nzchar(rows$accession) &
                       !grepl(";", rows$accession, fixed = TRUE), , drop = FALSE]
    ups <- sort(unique(single$accession[grepl("ups$", single$accession)]), method = "radix")
    seen <- trimws(unlist(strsplit(rows$accession, ";", fixed = TRUE), use.names = FALSE))
    seen <- unique(seen[nzchar(seen) & !grepl("ups$", seen)])
    marker <- unique(single$accession[grepl("UPS Unique", single$marked_as, fixed = TRUE)])
    base <- sub("ups$", "", ups)
    data.frame(
        accession = ups, base = base, marker = ups %in% marker, rule = !(base %in% seen),
        stringsAsFactors = FALSE
    )
}

#' Accessions of a FASTA: the second `|` field of `>xx|ACC|NAME`, else the first word
#' @noRd
fastaAccessions <- function(path) {
    headers <- grep("^>", readLines(path, warn = FALSE), value = TRUE)
    piped <- grepl("^>[A-Za-z]+\\|[^|]+\\|", headers)
    acc <- ifelse(
        piped, sub("^>[A-Za-z]+\\|([^|]+)\\|.*$", "\\1", headers),
        sub("^>\\s*(\\S+).*$", "\\1", headers)
    )
    unique(sub("-[0-9]+$", "", acc))
}

#' Build the process state from a PSM table and an annotation
#'
#' @param psms PSM table (original column names).
#' @param annotation `parseAnnotation()` result.
#' @param unique_fasta_accessions Accessions of `UPS1_unique.fasta`, or NULL when it is unavailable.
#' @noRd
buildState <- function(psms, annotation, unique_fasta_accessions = NULL) {
    p <- standardisePsms(psms, annotation)
    evidence <- upsEvidence(p)
    evidence$fasta <- if (is.null(unique_fasta_accessions)) {
        rep(NA, nrow(evidence))
    } else {
        evidence$accession %in% unique_fasta_accessions
    }
    # The accessions of the annotation rule and of the UniProt cache (ticket 4.1): distinct single
    # accessions of the PSMs with `# Proteins == 1`.
    one <- p$rows$n_proteins %in% 1L & nzchar(p$rows$accession) &
        !grepl(";", p$rows$accession, fixed = TRUE)
    list(
        annotation = annotation, p = p, evidence = evidence,
        single_accessions = sort(unique(p$rows$accession[one]), method = "radix"),
        roll = new.env(parent = emptyenv())
    )
}

#' The state of a data directory, built once per process
#' @noRd
loadState <- function(data_dir) {
    id <- normalizePath(data_dir, mustWork = FALSE)
    if (is.null(.k162$state[[id]])) {
        annotation <- readAnnotation(inputPath("annotation", data_dir))
        psms <- readPsms(inputPath("psms", data_dir))
        unique_path <- inputPath("ups_unique", data_dir)
        unique_acc <- if (is.null(unique_path)) NULL else fastaAccessions(unique_path)
        .k162$state[[id]] <- buildState(psms, annotation, unique_acc)
    }
    .k162$data_dir <- data_dir
    .k162$state[[id]]
}

#' Read the PSM file once: the columns of PSM_COLUMNS only (ticket 9), as the file names them
#'
#' A column the file does not hold is refused (the ticket lists the 50 columns of the export).
#' @noRd
readPsms <- function(path) {
    header <- names(data.table::fread(path, sep = "\t", nrows = 0L, check.names = FALSE))
    gone <- setdiff(PSM_COLUMNS, header)
    if (length(gone) > 0L) {
        first_gone <- gone[[1L]]
        abortPrep("the PSM file lacks the column {first_gone}", "val_spec_invalid")
    }
    data.table::fread(
        path, sep = "\t", select = PSM_COLUMNS, data.table = FALSE, check.names = FALSE,
        na.strings = c("", "NA")
    )
}

#' The roll-up of a state for a variant, built once
#' @noRd
stateRollup <- function(state, variant = "R0", per_injection = FALSE) {
    id <- paste(variant, per_injection)
    if (is.null(state$roll[[id]])) {
        state$roll[[id]] <- rollupStandardised(state$p, variant, per_injection)
    }
    state$roll[[id]]
}

#' The state of the data directory the preparation ran on
#' @noRd
currentState <- function() {
    if (is.null(.k162$data_dir)) {
        abortPrep(
            "prepareInputs() or buildTruth() has not run in this process",
            "val_spec_invalid"
        )
    }
    loadState(.k162$data_dir)
}

#' The keys of R0: every accession of its protein tables (pool J6: the universe)
#' @noRd
universeKeys <- function(state) {
    roll <- stateRollup(state, "R0", FALSE)
    sort(unique(unlist(lapply(roll$tables, \(t) t$Accession), use.names = FALSE)), method = "radix")
}

# ---------------------------------------------------------------------------------------------
# Truth (ticket 6.3, 6.4)
# ---------------------------------------------------------------------------------------------

#' True log2 fold change of a contrast `<group 1>-<group 2>` from the UPS1 amounts (ticket 6.3)
#' @noRd
contrastTheta <- function(contrast) {
    ends <- strsplit(contrast, "-", fixed = TRUE)[[1L]]
    amount <- LEVELS$fmol[match(ends, LEVELS$group)]
    if (length(ends) != 2L || anyNA(amount)) {
        abortPrep("the contrast {contrast} is not between two UPS1 levels", "val_spec_invalid")
    }
    log2(amount[[1L]] / amount[[2L]])
}

#' The truth tables of a state: one per contrast, named by the contrast id
#'
#' Every key whose accession ends in `ups` is a positive for detection (`class` "changed", expected
#' the log2 amount ratio); every other key is HeLa (`null`, expected 0). The universe is every key of
#' R0's tables (pool J6). `accuracy_positive` marks the unique-UPS subset by the chosen source
#' (ticket 6.3: the source is selected in the counted declaration, after the blind lifecycle F6; the
#' three flags are all returned). Refuses fewer than MIN_POSITIVES positives (the stop rule of 6.3).
#' @param state `buildState()` result.
#' @param unique_source "marker", "rule" or "fasta".
#' @return Named list of data frames: key, class, expected, truth_status, reason, ups,
#'   unique_marker, unique_rule, unique_fasta, accuracy_positive.
#' @noRd
truthTables <- function(state, unique_source = c("marker", "rule", "fasta")) {
    unique_source <- match.arg(unique_source)
    keys <- universeKeys(state)
    is_ups <- grepl("ups$", keys)
    n_ups <- sum(is_ups)
    if (n_ups < MIN_POSITIVES) {
        abortPrep(
            "{n_ups} UPS keys in R0; the floor is {MIN_POSITIVES} scored positives (ticket 6.3)",
            "val_truth_invalid"
        )
    }
    ev <- state$evidence
    at <- match(keys, ev$accession)
    unique_marker <- is_ups & (ev$marker[at] %in% TRUE)
    unique_rule <- is_ups & (ev$rule[at] %in% TRUE)
    unique_fasta <- if (all(is.na(ev$fasta))) {
        rep(NA, length(keys))
    } else {
        is_ups & (ev$fasta[at] %in% TRUE)
    }
    if (unique_source == "fasta" && all(is.na(unique_fasta))) {
        abortPrep("UPS1_unique.fasta is not available for the unique subset", "val_truth_invalid")
    }
    accuracy <- switch(
        unique_source, marker = unique_marker, rule = unique_rule, fasta = unique_fasta
    )
    tables <- lapply(CONTRASTS, \(contrast) {
        data.frame(
            key = keys,
            class = ifelse(is_ups, "changed", "null"),
            expected = ifelse(is_ups, contrastTheta(contrast), 0),
            truth_status = "scored",
            reason = NA_character_,
            ups = is_ups,
            unique_marker = unique_marker,
            unique_rule = unique_rule,
            unique_fasta = unique_fasta,
            accuracy_positive = accuracy,
            stringsAsFactors = FALSE
        )
    })
    stats::setNames(tables, CONTRASTS)
}

#' The truth tables (the harness contract; ticket 6.3)
#'
#' Reads the PSM file, the annotation and, when it is available, `UPS1_unique.fasta` (a truth role:
#' read here only). No arm output. The harness's `expected` is one number per key, so there is one
#' table per contrast and the scoring call scores each on its own contrast.
#' @param data_dir The verified inputs.
#' @param unique_source Source of the accuracy subset (6.3).
#' @return Named list of data frames, see `truthTables()`.
#' @noRd
buildTruth <- function(data_dir, unique_source = c("marker", "rule", "fasta")) {
    truthTables(loadState(data_dir), match.arg(unique_source))
}

#' The scoring key of a feature of an arm (ticket 6.4)
#'
#' The key is the accession (one per protein table row) and the map is the identity. Baselines (and
#' the key universe, `arm = NA`) are the identity. A workflow arm's feature that is not an accession
#' of the roll-up's tables is `unmapped`.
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
    known <- ids %in% universeKeys(currentState())
    data.frame(
        key = ids,
        status = ifelse(known, "ok", "unmapped"),
        reason = ifelse(known, NA_character_, "the accession is not in the roll-up's protein tables"),
        stringsAsFactors = FALSE
    )
}

#' The declaration's `annotation.in_taxon` (ticket 4.1): TRUE when an accession does not end in `ups`
#'
#' The PSM file's own naming; no truth role and no arm output. Only the declared taxon 9606 (HeLa)
#' is accepted.
#' @param keys Accessions.
#' @param taxon_id NCBI taxon of the declared organism.
#' @return Logical vector, one per key.
#' @noRd
inTaxon <- function(keys, taxon_id) {
    if (!identical(as.character(taxon_id), "9606")) {
        abortPrep("the declared taxon is 9606, not {taxon_id}", "val_spec_invalid")
    }
    !grepl("ups$", trimws(as.character(keys)))
}

#' Supplied-control identifiers from a pre-RUV state (KIT-295 4.6)
#'
#' The constant component of this set is the SILAC HeLa background (KIT-295 3.3): a feature of the
#' pre-RUV state that is an accession of the roll-up and does not end in `ups` is a control.
#' Every other feature is listed with its reason, none is dropped silently. Near-oracle: the
#' controls are the truth's own null label.
#' @param feature_ids Feature identifiers of the pre-RUV matrix.
#' @return list(table = data.frame(feature_id, key, status, class, is_control, reason),
#'   controls = identifiers, n_matched, share_matched).
#' @noRd
suppliedControls <- function(feature_ids) {
    ids <- as.character(feature_ids)
    mapped <- featureKey(ids, "workflow")
    ok <- mapped$status == "ok"
    is_ups <- ok & grepl("ups$", mapped$key)
    is_control <- ok & !is_ups
    table <- data.frame(
        feature_id = ids,
        key = mapped$key,
        status = mapped$status,
        class = ifelse(!ok, NA_character_, ifelse(is_ups, "UPS", "HeLa")),
        is_control = is_control,
        reason = ifelse(
            is_control, NA_character_,
            ifelse(ok, "UPS key: not part of the constant background", mapped$reason)
        ),
        stringsAsFactors = FALSE
    )
    list(
        table = table,
        controls = ids[is_control],
        n_matched = sum(is_control),
        share_matched = if (length(ids) > 0L) mean(is_control) else NA_real_
    )
}

# ---------------------------------------------------------------------------------------------
# The workflow FASTA (ticket 4.1)
# ---------------------------------------------------------------------------------------------

#' The entries of a UniProt FASTA: a list of line vectors and their accessions
#' @noRd
readFastaEntries <- function(path) {
    lines <- readLines(path, warn = FALSE)
    starts <- grep("^>", lines)
    if (length(starts) == 0L || starts[[1L]] != 1L ||
        !all(grepl("^>[A-Za-z]+\\|[^|]+\\|", lines[starts]))) {
        abortPrep("a header of {basename(path)} is not of the form >sp|ACC|NAME", "val_spec_invalid")
    }
    ends <- c(starts[-1L] - 1L, length(lines))
    list(
        entries = Map(\(a, b) lines[a:b], starts, ends),
        accession = sub("^>[A-Za-z]+\\|([^|]+)\\|.*$", "\\1", lines[starts])
    )
}

#' A UPS entry built from the human entry of its base accession: `>sp|<base>ups|<entry name>_UPS ...`
#' @noRd
upsEntryFromHuman <- function(entry, base) {
    parts <- regmatches(entry[[1L]], regexec("^>[A-Za-z]+\\|[^|]+\\|(\\S+)(.*)$", entry[[1L]]))[[1L]]
    c(sprintf(">sp|%sups|%s_UPS%s", base, parts[[2L]], parts[[3L]]), entry[-1L])
}

#' The search FASTA given to the workflow: the 2024 human FASTA plus the UPS entries (ticket 4.1)
#'
#' `ups_fasta = "deposited"` uses `Sigma_UPS.fasta` when it is available and holds every UPS
#' accession of the PSM file; otherwise, and by default (the licence gate F1 has not recorded a
#' licence permitting redistribution, ticket 4.1), the UPS entries are built by copying the human
#' entry of each base accession. A UPS accession whose base is not in the human FASTA is listed in
#' `missing` and has no entry.
#' @param ups_accessions UPS accessions of the PSM file.
#' @return list(path, source, n_ups, n_missing, missing).
#' @noRd
writeSearchFasta <- function(data_dir, work_dir, ups_accessions, ups_fasta = c("fallback", "deposited")) {
    ups_fasta <- match.arg(ups_fasta)
    human <- readFastaEntries(inputPath("fasta_human", data_dir))
    source <- "fallback"
    deposited <- if (ups_fasta == "deposited") inputPath("fasta_ups", data_dir) else NULL
    if (ups_fasta == "deposited") {
        if (is.null(deposited)) {
            source <- "fallback: Sigma_UPS.fasta is unavailable"
        } else if (!all(ups_accessions %in% fastaAccessions(deposited))) {
            source <- "fallback: the deposited accessions do not match the PSM file's"
        } else {
            source <- "deposited"
        }
    }
    missing <- character()
    if (identical(source, "deposited")) {
        ups_lines <- readLines(deposited, warn = FALSE)
    } else {
        base <- sub("ups$", "", ups_accessions)
        at <- match(base, human$accession)
        missing <- ups_accessions[is.na(at)]
        have <- which(!is.na(at))
        ups_lines <- unlist(
            lapply(have, \(i) upsEntryFromHuman(human$entries[[at[[i]]]], base[[i]])),
            use.names = FALSE
        )
    }
    path <- file.path(work_dir, "search.fasta")
    writeLines(c(unlist(human$entries, use.names = FALSE), ups_lines), path)
    list(
        path = path, source = source, n_ups = length(ups_accessions), n_missing = length(missing),
        missing = missing
    )
}

# ---------------------------------------------------------------------------------------------
# Designs and units (ticket 6.2, 6.7 "Uncertainty"; KIT-296 3.3)
# ---------------------------------------------------------------------------------------------

#' The design of a unit: one row per sample, in the order of the importer's runs
#'
#' The importer names a run `b<k>_<channel>_<sample>` (k = the file's index in `list.files` order,
#' `R/func_prot_import_tmt.R`; the sample of R11's header is the literal "Sample") and the import
#' page sanitises names with `janitor::make_clean_names` (what `sanitizeProtImportTable` applies).
#' `per_injection = FALSE`: one file per mixture, so b<k> is the k-th mixture of the unit; the
#' design declares no technical replicate (ticket 5.1, 6.2). `per_injection = TRUE` (KIT-296 3.3,
#' `tmt_tech`): one file per (mixture, technical run), 15 batches, and the three injections of a
#' (mixture, channel) are declared technical replicates of one unit (`tech_rep_group`, `replicates`).
#' @param annotation `parseAnnotation()` result.
#' @param mixtures Mixtures of the unit, in file order.
#' @param per_injection See above.
#' @return data.frame(sample, group, replicate, run, mixture, channel, batch, injection[,
#'   tech_rep_group, replicates]).
#' @noRd
tmtDesign <- function(annotation, mixtures, per_injection = FALSE) {
    files <- if (per_injection) {
        expand.grid(run = seq_len(N_RUNS), mixture = mixtures)[, c("mixture", "run")]
    } else {
        data.frame(mixture = mixtures, run = NA_integer_)
    }
    parts <- lapply(seq_len(nrow(files)), \(k) {
        use_run <- if (per_injection) files$run[[k]] else 1L
        ann <- annotation[annotation$mixture == files$mixture[[k]] & annotation$run == use_run, ,
                          drop = FALSE]
        data.frame(
            batch = k, mixture = files$mixture[[k]], injection = files$run[[k]],
            channel = ann$channel, group = ann$group, stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, parts)
    out$run <- sprintf("b%d_%s_Sample", out$batch, out$channel)
    out$sample <- janitor::make_clean_names(out$run)
    if (anyDuplicated(out$sample)) {
        abortPrep("two runs give the same sample name after sanitisation", "val_spec_invalid")
    }
    out <- out[order(
        match(out$group, GROUPS), out$mixture, match(out$channel, CHANNELS), out$injection,
        method = "radix"
    ), , drop = FALSE]
    unit_id <- match(
        paste(out$mixture, out$channel), unique(paste(out$mixture, out$channel))
    )
    out$replicate <- as.integer(stats::ave(unit_id, out$group, FUN = \(i) match(i, unique(i))))
    cols <- c("sample", "group", "replicate", "run", "mixture", "channel", "batch", "injection")
    if (per_injection) {
        out$tech_rep_group <- paste0("m", out$mixture, "_", out$channel)
        out$replicates <- out$replicate
        cols <- c(cols, "tech_rep_group", "replicates")
    }
    rownames(out) <- NULL
    out[, cols]
}

#' The unit table (`units-R0.tsv`): the full unit, the five delete-one-mixture units and the two
#' lifecycle units (ticket 6.7, 8.1 F6; register A41)
#' @noRd
unitSpecs <- function(variants = "R0") {
    extra <- setdiff(variants, "R0")
    if (length(extra) == 0L) {
        return(UNIT_SPECS)
    }
    rbind(UNIT_SPECS, data.frame(
        unit = paste0(extra, "-full"), unit_role = "full", group_of = "", class = "counted",
        mixtures = "1;2;3;4;5", stringsAsFactors = FALSE
    ))
}

#' The variant a unit id is built from
#' @noRd
variantOfUnit <- function(unit) {
    stem <- sub("-full$", "", unit)
    if (grepl("-full$", unit) && stem %in% names(VARIANTS)) stem else "R0"
}

#' PG-level baseline input (ticket 6.5): the roll-up value of every accession and sample, no
#' normalisation (the baselines' own: zeros to NA, log2, median centring)
#' @param tables The roll-up's tables.
#' @param design `tmtDesign()` result.
#' @noRd
buildBaselineQuant <- function(tables, design) {
    name <- ifelse(
        is.na(design$injection), sprintf("mixture%d", design$mixture),
        sprintf("mixture%d_run%d", design$mixture, design$injection)
    )
    keys <- sort(
        unique(unlist(lapply(tables[unique(name)], \(t) t$Accession), use.names = FALSE)),
        method = "radix"
    )
    quant <- matrix(NA_real_, nrow = length(keys), ncol = nrow(design),
                    dimnames = list(keys, design$sample))
    for (i in seq_len(nrow(design))) {
        t <- tables[[name[[i]]]]
        quant[match(t$Accession, keys), i] <- t[[sprintf("Abundance: F1: %s, Sample", design$channel[[i]])]]
    }
    out <- data.frame(Accession = keys, quant, check.names = FALSE, stringsAsFactors = FALSE)
    rownames(out) <- NULL
    out
}

#' Write one unit's files and return its entry for the harness
#'
#' `rollup.zip` (the importer's zip: one file per mixture, or per (mixture, run) for `tmt_tech`),
#' `design.tsv`, `contrasts.tsv`, `baseline-quant.tsv`.
#' @noRd
writeTmtUnit <- function(unit_id, dataset_id, roll, annotation, mixtures, work_dir, fasta_path,
                         accessions, unit_role = "full", group_of = "", class = "counted",
                         per_injection = FALSE) {
    unit_dir <- file.path(work_dir, dataset_id, unit_id)
    table_dir <- file.path(unit_dir, "rollup")
    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    design <- tmtDesign(annotation, mixtures, per_injection)
    table_names <- if (per_injection) {
        sprintf("mixture%d_run%d", rep(mixtures, each = N_RUNS), rep(seq_len(N_RUNS), length(mixtures)))
    } else {
        sprintf("mixture%d", mixtures)
    }
    for (name in table_names) {
        writeTsv(roll$tables[[name]], file.path(table_dir, paste0(name, ".tsv")))
    }
    zip_path <- file.path(unit_dir, "rollup.zip")
    unlink(zip_path)
    zip::zipr(zip_path, files = paste0(table_names, ".tsv"), root = table_dir, mode = "cherry-pick")
    quant <- buildBaselineQuant(roll$tables[table_names], design)
    quant_path <- file.path(unit_dir, "baseline-quant.tsv")
    design_path <- file.path(unit_dir, "design.tsv")
    writeTsv(quant, quant_path)
    writeTsv(design, design_path)
    writeTsv(data.frame(contrast = CONTRASTS), file.path(unit_dir, "contrasts.tsv"))
    list(
        dataset = dataset_id,
        unit = unit_id,
        unit_role = unit_role,
        group_of = group_of,
        class = class,
        mixtures = mixtures,
        files = list(search_results = zip_path, fasta = fasta_path, baseline_quant = quant_path),
        design = design,
        design_path = design_path,
        contrasts = CONTRASTS,
        contrast_pairs = lapply(strsplit(CONTRASTS, "-", fixed = TRUE), \(p) c(p[[1L]], p[[2L]])),
        import_tool = "pd_tmt",
        import_values = list(),
        assays = NULL,
        accessions = accessions,
        technical_replicates = per_injection
    )
}

# ---------------------------------------------------------------------------------------------
# prepareInputs and the runner's helper
# ---------------------------------------------------------------------------------------------

#' Prepare the inputs (the harness contract; ticket 4, 5, 6.2)
#'
#' Reads the PSM table once, runs the declared roll-up for each requested variant (always R0, whose
#' keys are the key universe), writes each variant's tables, `steps.tsv` and `rollup-hashes.tsv`
#' under `<work_dir>/rollup/<variant>/`, the workflow FASTA, `units-R0.tsv`, `key-truth.tsv`,
#' `prepare-counts.tsv` and, for each requested unit, the zip, design, contrasts and baseline input.
#' Nothing is printed; the counts are in the file and in the returned `counts`.
#' @param data_dir The verified inputs.
#' @param work_dir The preparation's work folder.
#' @param datasets "tmt" (the 50-sample set, the three injections summed: R0 and the variants) and
#'   "tmt_tech" (the 150-sample variant of KIT-296 3.3: R0 applied per injection).
#' @param variants Roll-up variants to write for `tmt` (R0 always).
#' @param unit_ids Unit ids to build; NULL builds `<variant>-full` for each variant of `tmt` and
#'   `tmt_tech-full`. The delete-one-mixture units (`R0-m1` to `R0-m5`) and the lifecycle units
#'   (`l30`, `l30-m3`) are built when named.
#' @param ups_fasta "fallback" (default) or "deposited" (see `writeSearchFasta()`).
#' @return list(units, features, counts, fasta); `units` is a named list (unit id to the entry
#'   `writeTmtUnit()` documents), `features` is data.frame(assay, feature_id) over R0's keys,
#'   `counts` the table also written to `prepare-counts.tsv`.
#' @noRd
prepareInputs <- function(data_dir, work_dir, datasets = c("tmt", "tmt_tech"), variants = "R0",
                          unit_ids = NULL, ups_fasta = c("fallback", "deposited")) {
    checkmate::assert_subset(datasets, c("tmt", "tmt_tech"), empty.ok = FALSE)
    checkmate::assert_subset(variants, names(VARIANTS), empty.ok = FALSE)
    ups_fasta <- match.arg(ups_fasta)
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    state <- loadState(data_dir)
    keys <- universeKeys(state)
    truth <- truthTables(state)[[1L]]
    fasta <- writeSearchFasta(data_dir, work_dir, state$evidence$accession, ups_fasta)

    specs <- unitSpecs(variants)
    known <- c(specs$unit, TECH_UNIT)
    wanted <- unit_ids %||% c(
        if ("tmt" %in% datasets) paste0(variants, "-full"),
        if ("tmt_tech" %in% datasets) TECH_UNIT
    )
    if (!all(wanted %in% known)) {
        bad <- wanted[!wanted %in% known][[1L]]
        abortPrep("unknown unit id {bad}", "val_spec_invalid")
    }
    wanted <- wanted[wanted %in% c(
        if ("tmt" %in% datasets) specs$unit, if ("tmt_tech" %in% datasets) TECH_UNIT
    )]

    group_counts <- list()
    for (variant in union("R0", variants)) {
        roll <- stateRollup(state, variant, FALSE)
        writeRollup(roll, file.path(work_dir, "rollup", variant), variant)
        group_counts[[paste0("protein_groups_", gsub("-", "_", variant))]] <- length(unique(
            unlist(lapply(roll$tables, \(t) t$Accession), use.names = FALSE)
        ))
    }
    units <- list()
    for (id in setdiff(wanted, TECH_UNIT)) {
        row <- specs[specs$unit == id, , drop = FALSE]
        variant <- variantOfUnit(id)
        units[[id]] <- writeTmtUnit(
            id, "tmt", stateRollup(state, variant, FALSE), state$annotation,
            as.integer(strsplit(row$mixtures, ";", fixed = TRUE)[[1L]]), work_dir, fasta$path,
            state$single_accessions, unit_role = row$unit_role, group_of = row$group_of,
            class = row$class
        )
    }
    if (TECH_UNIT %in% wanted) {
        roll <- stateRollup(state, "R0", TRUE)
        writeRollup(roll, file.path(work_dir, "rollup", "tmt_tech"), "R0-per-injection")
        group_counts$protein_groups_tmt_tech <- length(unique(
            unlist(lapply(roll$tables, \(t) t$Accession), use.names = FALSE)
        ))
        units[[TECH_UNIT]] <- writeTmtUnit(
            TECH_UNIT, "tmt_tech", roll, state$annotation, seq_len(N_MIXTURES), work_dir,
            fasta$path, state$single_accessions, per_injection = TRUE
        )
    }

    writeTsv(UNIT_SPECS, file.path(work_dir, "units-R0.tsv"))
    writeTsv(
        truth[, c("key", "class", "unique_marker", "unique_rule", "unique_fasta")],
        file.path(work_dir, "key-truth.tsv")
    )
    counts <- c(
        psm_rows = nrow(state$p$rows),
        runs_parsed = nrow(unique(state$p$rows[, c("mixture", "run")])),
        protein_groups = length(keys),
        unlist(group_counts),
        keys_ups = sum(truth$ups),
        keys_hela = sum(!truth$ups),
        keys_ups_unique_marker = sum(truth$unique_marker),
        keys_ups_unique_rule = sum(truth$unique_rule),
        keys_ups_unique_fasta = if (all(is.na(truth$unique_fasta))) NA_integer_ else sum(truth$unique_fasta),
        ups_accessions = fasta$n_ups,
        ups_missing_from_fasta = fasta$n_missing,
        ups_fasta_deposited = as.integer(identical(fasta$source, "deposited")),
        units = length(units)
    )
    counts <- data.frame(item = names(counts), value = unname(counts), stringsAsFactors = FALSE)
    writeTsv(counts, file.path(work_dir, "prepare-counts.tsv"))
    list(
        units = units,
        features = data.frame(assay = "all", feature_id = keys, stringsAsFactors = FALSE),
        counts = counts,
        fasta = fasta
    )
}

#' What the KIT-295 ticket-side runner passes to `msrval::valRunWorkflow` for one unit
#'
#' `route` is `prot_tmt`. The forced setting of the ticket (2.2, `mixed_species_fasta = TRUE`, the
#' organism filter off) goes in `forced_inputs` with its reason. The arm, the seed, the UniProt
#' cache, the annotation rule (`accessions` from the unit, `in_taxon = env$inTaxon`) and `roles` for
#' supplied controls are the runner's. `technical_replicates` is TRUE for the `tmt_tech` unit only
#' (its design then carries `tech_rep_group` and `replicates`); the main set declares none (5.1).
#' @param unit A unit entry of `prepareInputs()$units`.
#' @param route "prot_tmt".
#' @return list(script_args, files, design, forced_inputs, technical_replicates).
#' @noRd
workflowCall <- function(unit, route = "prot_tmt") {
    checkmate::assert_string(route)
    forced_inputs <- structure(
        list(mixed_species_fasta = TRUE),
        reason = paste(
            "spike-in data: the app's help text asks for the mixed-species box; the organism",
            "filter stays off and the modal is confirmed at its rendered values (ticket 2.2)"
        )
    )
    tech <- isTRUE(unit$technical_replicates)
    cols <- c("sample", "group", if (tech) c("tech_rep_group", "replicates"))
    list(
        script_args = list(
            route = route,
            assays = unit$assays,
            import_tool = unit$import_tool,
            import_values = unit$import_values,
            contrasts = unit$contrast_pairs
        ),
        files = unit$files[c("search_results", "fasta")],
        design = unit$design[, cols],
        forced_inputs = forced_inputs,
        technical_replicates = tech
    )
}
