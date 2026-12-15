# KIT-166 preparation (ticket sections 4.1 to 4.6, 7.1; KIT-159 7.8 step 5; KIT-295 4.5, 4.6;
# KIT-298 3).
#
# Sourced by the harness in an isolated environment after the inputs are fetched and verified.
# Reads only the declared roles of `inputs.tsv`; writes only under `work_dir`. Every feature-level
# table written here derives from OMIX002260 (no licence stated, `not_permitted`): `work_dir` must be
# a private folder of the runner (`$RUNNER_TEMP/val-private/`).
#
# Entry points (the harness contract):
#   prepareInputs(data_dir, work_dir)  units, key universe, per-set tables, designs, unit table
#   buildTruth(data_dir)               one truth table per contrast (ticket 4.5)
#   featureKey(feature_id, arm)        scoring key of a feature (ticket 4.4)
# Ticket helpers (ticket 7.1): k166ReadMembers, k166Batches, k166MapNames, k166Splits,
# k166Confounded, k166LeaveOut. Helpers for the KIT-295 ticket-side runner:
#   workflowCall(unit, route, design)  what valRunWorkflow needs for one unit, design A or B
#   suppliedControls(feature_ids)      the eleven external controls from a pre-RUV state
#
# Choices the ticket leaves open are marked "OPEN CHOICE" and listed in PREP-NOTES.md and in the
# last section of frozen-rules.md.

# ---------------------------------------------------------------------------------------------
# Constants (ticket 1.1, 4.1 to 4.6)
# ---------------------------------------------------------------------------------------------

INPUT_DATASET <- "omix002260"

INPUT_FILES <- c(
    omix_zip = "OMIX002260-02.zip",
    zhang_af2 = "13059_2024_3168_MOESM2_ESM.xlsx",
    metqc_metreference = "MetReference.rda",
    metqc_metinfo = "MetInfo.rda"
)

MATERIALS <- c("D5", "D6", "F7", "M8")
REFERENCE_MATERIAL <- "D6"

# OPEN CHOICE: the ticket writes "contrasts X - D6"; a baseline contrast is read as
# <group>-<group>, with the groups the material codes.
CONTRAST_IDS <- c("D5-D6", "F7-D6", "M8-D6")
CONTRAST_PAIRS <- lapply(strsplit(CONTRAST_IDS, "-", fixed = TRUE), \(p) c(p[[1L]], p[[2L]]))

# Tables S3 to S5 of Additional file 2 (ticket F5) and their contrasts; Table S1 holds the controls.
REFERENCE_SHEETS <- c("D5-D6" = "Table S3", "F7-D6" = "Table S4", "M8-D6" = "Table S5")
REFERENCE_ENTRIES <- c("D5-D6" = 47L, "F7-D6" = 44L, "M8-D6" = 51L)
REFERENCE_METABOLITES <- 92L
CONTROLS_SHEET <- "Table S1"
N_CONTROLS <- 11L

# MetReference's `dataset` values against the contrasts (ticket F5b).
METREFERENCE_DATASETS <- c("D5-D6" = "D5toD6", "F7-D6" = "F7toD6", "M8-D6" = "M8toD6")

# The archive (ticket F2, F3).
MEMBER_PATTERN <- "^([TU]-L[0-9]+)-(D5|D6|F7|M8)-([0-9]+)\\.csv$"
EXPECTED_MEMBERS <- 264L
EXPECTED_LAB_RUNS <- c(tl1 = 12L, tl4 = 180L, tl5 = 12L, tl6 = 12L, ul1 = 12L, ul2 = 12L,
                       ul3 = 24L)
STUDY_LAB <- "tl4"
RUNS_PER_BATCH <- 3L
N_BATCHES_TL4 <- 15L

# Seeds (ticket 4.6, 6).
SEED_SPLIT <- 166100L
SEED_BATCH_DRAW <- 166200L
SEED_RUN_DRAW <- 166300L

# Sets of ticket 4.6 and the families `prepareInputs` builds.
FAMILIES <- c("A15", "L", "Z", "H", "B", "C")
Z_SETS <- c(Z168 = 13L, Z156 = 10L)

# Process state: the archive and the lookup of names are read once per data directory and reused by
# featureKey() and suppliedControls(), which have no data directory argument.
.k166 <- new.env(parent = emptyenv())
.k166$state <- list()
.k166$data_dir <- NULL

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

#' Name normalisation of ticket 4.4 rule 2: lower case, characters outside a to z and 0 to 9 removed
#' @noRd
normName <- function(x) {
    gsub("[^a-z0-9]", "", tolower(x))
}

#' Write a tab-separated table with a header, no quotes and no row names (empty for missing)
#' @noRd
writeTsv <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

#' SHA-256 of a character vector of lines joined by newlines
#' @noRd
textSha256 <- function(lines) {
    digest::digest(paste0(paste(lines, collapse = "\n"), "\n"), algo = "sha256", serialize = FALSE)
}

# ---------------------------------------------------------------------------------------------
# The archive: members, runs, batches (ticket 4.2 steps 1 and 2, 4.3, F2, F4, F9)
# ---------------------------------------------------------------------------------------------

#' The member names of the archive (a folder of CSV files is accepted, for tests)
#' @noRd
memberNames <- function(path) {
    if (dir.exists(path)) {
        return(sort(list.files(path, pattern = "\\.csv$"), method = "radix"))
    }
    sort(utils::unzip(path, list = TRUE)$Name, method = "radix")
}

#' Read one member as text columns, names exactly as deposited (no trimming, no NA recoding)
#' @noRd
readMemberTable <- function(path, member) {
    source <- if (dir.exists(path)) {
        file.path(path, member)
    } else {
        unz(path, member, encoding = "UTF-8")
    }
    utils::read.csv(
        source, colClasses = "character", na.strings = character(), check.names = FALSE,
        strip.white = FALSE, encoding = "UTF-8"
    )
}

#' One member as the ticket reads it (T166-1)
#'
#' The header must be `metabolites,<file stem>`; every value a finite positive number. A row with an
#' empty name or the name `NA` is dropped and counted. A name repeated in the member is kept; its
#' `occurrence` counts the repeats. Values stay the deposited text.
#' @param tab Data frame of two character columns as `readMemberTable()` gives.
#' @param stem The file stem (the run id).
#' @return list(table = data.frame(metabolite, occurrence, value), dropped = integer(1)).
#' @noRd
k166ParseMember <- function(tab, stem) {
    if (!identical(names(tab), c("metabolites", stem))) {
        abortPrep(
            "the header of member {stem} is not metabolites,{stem}", "k166_member_invalid"
        )
    }
    name <- tab[[1L]]
    value <- tab[[2L]]
    drop <- is.na(name) | !nzchar(trimws(name)) | name == "NA"
    name <- name[!drop]
    value <- value[!drop]
    number <- suppressWarnings(as.numeric(value))
    if (length(value) == 0L || any(!is.finite(number)) || any(number <= 0)) {
        abortPrep(
            "member {stem} holds no row or a value that is not a finite positive number",
            "k166_member_invalid"
        )
    }
    table <- data.frame(
        metabolite = name,
        occurrence = as.integer(stats::ave(seq_along(name), name, FUN = seq_along)),
        value = value,
        stringsAsFactors = FALSE
    )
    list(table = table, dropped = sum(drop))
}

#' Read the members of the archive (ticket 4.2 steps 1 and 2)
#'
#' @param path The archive (or a folder of its CSV files).
#' @param expected_members The number of members the archive holds (264).
#' @return list(runs = data.frame(run, lab, material, nn), values = data.frame(run, metabolite,
#'   occurrence, value), dropped = named integer, one per run).
#' @noRd
k166ReadMembers <- function(path, expected_members = EXPECTED_MEMBERS) {
    members <- memberNames(path)
    if (length(members) != expected_members) {
        n_found <- length(members)
        abortPrep(
            "{n_found} members found; the archive holds {expected_members}", "k166_member_invalid"
        )
    }
    hits <- regmatches(members, regexec(MEMBER_PATTERN, members))
    bad <- lengths(hits) == 0L
    if (any(bad)) {
        first_bad <- members[bad][[1L]]
        abortPrep(
            "{sum(bad)} member name(s) do not match <T|U>-L<n>-<material>-<NN>.csv; first: {first_bad}",
            "k166_member_invalid"
        )
    }
    parts <- do.call(rbind, hits)
    stems <- sub("\\.csv$", "", members)
    runs <- data.frame(
        run = stems,
        lab = tolower(gsub("-", "", parts[, 2L], fixed = TRUE)),
        material = parts[, 3L],
        nn = as.integer(parts[, 4L]),
        stringsAsFactors = FALSE
    )
    parsed <- lapply(seq_along(members), \(i) {
        k166ParseMember(readMemberTable(path, members[[i]]), stems[[i]])
    })
    values <- do.call(rbind, lapply(seq_along(parsed), \(i) {
        cbind(run = rep(stems[[i]], nrow(parsed[[i]]$table)), parsed[[i]]$table)
    }))
    rownames(values) <- NULL
    list(
        runs = runs,
        values = values,
        dropped = stats::setNames(vapply(parsed, \(p) as.integer(p$dropped), integer(1L)), stems)
    )
}

#' Batch and replicate of each run of one laboratory (T166-2)
#'
#' Batch b = ceiling(NN / 3), replicate NN - 3 (b - 1), NN counted per material (ticket F9, 4.6;
#' inferred, verified at G-M2a). A supplied table (nn, batch, replicate) overrides.
#' @param nn Run numbers (the NN of the file name) of one laboratory.
#' @param max_nn The largest NN the laboratory holds per material.
#' @param supplied Optional data.frame(nn, batch, replicate).
#' @return data.frame(batch, replicate), one row per `nn`.
#' @noRd
k166Batches <- function(nn, max_nn = 45L, supplied = NULL) {
    nn <- as.integer(nn)
    if (anyNA(nn) || any(nn < 1L) || any(nn > max_nn)) {
        abortPrep("a run number is outside 1 to {max_nn}", "k166_batch_unknown")
    }
    if (!is.null(supplied)) {
        checkmate::assert_data_frame(supplied)
        checkmate::assert_names(names(supplied), must.include = c("nn", "batch", "replicate"))
        at <- match(nn, supplied$nn)
        if (anyNA(at)) {
            abortPrep("the supplied batch table lacks a run number", "k166_batch_unknown")
        }
        return(data.frame(
            batch = as.integer(supplied$batch[at]), replicate = as.integer(supplied$replicate[at])
        ))
    }
    batch <- (nn - 1L) %/% RUNS_PER_BATCH + 1L
    data.frame(batch = batch, replicate = nn - RUNS_PER_BATCH * (batch - 1L))
}

#' The run table: batch, replicate, run position, group and the sample name of every run
#'
#' Sample names are `<lab>_b<bb>_<material>_<rep>` in lower case, in the sanitiser's form (ticket
#' 4.2 item 2); refused if `janitor::make_clean_names` would change them. Run position 1 to 12 is
#' F4's order inside a batch: D5-1, D6-1, F7-1, M8-1, D5-2, ... M8-3.
#' @param runs The `runs` table of `k166ReadMembers()`.
#' @noRd
k166RunTable <- function(runs) {
    out <- runs
    out$batch <- NA_integer_
    out$replicate <- NA_integer_
    for (lab in unique(out$lab)) {
        at <- out$lab == lab
        b <- k166Batches(out$nn[at], max_nn = max(out$nn[at]))
        out$batch[at] <- b$batch
        out$replicate[at] <- b$replicate
    }
    cell_n <- table(paste(out$lab, out$batch, out$material))
    n_cells <- nrow(unique(out[, c("lab", "batch")]))
    if (any(cell_n != RUNS_PER_BATCH) || length(cell_n) != n_cells * length(MATERIALS)) {
        abortPrep(
            "a laboratory batch does not hold three runs of every material", "k166_batch_unknown"
        )
    }
    out$run_position <- (out$replicate - 1L) * length(MATERIALS) + match(out$material, MATERIALS)
    out$group <- out$material
    out$sample <- sprintf("%s_b%02d_%s_%d", out$lab, out$batch, tolower(out$material), out$replicate)
    if (anyDuplicated(out$sample)) {
        abortPrep("two runs give the same sample name", "k166_batch_unknown")
    }
    if (!identical(janitor::make_clean_names(out$sample), out$sample)) {
        abortPrep("a sample name is not in the sanitiser's form", "val_spec_invalid")
    }
    out <- out[order(out$lab, out$batch, out$run_position, method = "radix"), , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' Refuse unless every laboratory holds the number of runs of ticket F3
#' @noRd
checkLabRuns <- function(rt) {
    got <- table(rt$lab)
    want <- EXPECTED_LAB_RUNS
    if (!setequal(names(got), names(want)) || any(as.integer(got[names(want)]) != want)) {
        abortPrep("the runs per laboratory differ from ticket F3", "k166_member_invalid")
    }
    invisible(rt)
}

# ---------------------------------------------------------------------------------------------
# Name matching (ticket 4.4)
# ---------------------------------------------------------------------------------------------

#' Match deposited names to identifiers under the rules of ticket 4.4 (T166-3)
#'
#' Rule 1: `MetInfo`'s identifier for the exact name; a name with more than one identifier, a
#' composite identifier (a `/`), an `Unknown` identifier or a six-digit identifier is `ambiguous`
#' (1a) and is not tried under rule 2 (1c). Rule 2: a name absent from `MetInfo` takes the
#' identifier of the reference entry whose normalised name equals it. Rule 3: else `unmapped`.
#' Rule 4: two elements of `deposited` with one key, among those `ok` or `unmapped`, are `duplicate`.
#' A name equal (normalised) to a control name that rules 1 to 3 leave `unmapped` is `ok` with the key
#' `name:<normalised name>` (OPEN CHOICE: the controls are scored by T-spike). No manual synonym.
#' @param deposited Deposited names, one element per feature row (repeats kept).
#' @param metinfo data.frame(name, id).
#' @param reference data.frame(name, hmdb): the reference entries.
#' @param controls Control names (Table S1).
#' @param flag_duplicates Mark rule 4; FALSE gives the key of each name alone.
#' @return data.frame(name, hmdb, key, status, reason), one row per element of `names`;
#'   `status` is ok, unmapped, ambiguous or duplicate.
#' @noRd
k166MapNames <- function(deposited, metinfo, reference, controls = character(),
                         flag_duplicates = TRUE) {
    checkmate::assert_character(deposited, any.missing = FALSE)
    checkmate::assert_names(names(metinfo), must.include = c("name", "id"))
    checkmate::assert_names(names(reference), must.include = c("name", "hmdb"))
    info <- metinfo[!is.na(metinfo$name), , drop = FALSE]
    ref_norm <- normName(reference$name)
    control_norm <- normName(controls)
    one <- \(n) {
        rows <- which(info$name == n)
        if (length(rows) > 0L) {
            ids <- unique(info$id[rows])
            ids <- ids[!is.na(ids) & nzchar(trimws(ids))]
            if (length(ids) == 0L) {
                return(c("", "ambiguous", "identifier_missing"))
            }
            if (length(ids) > 1L) {
                return(c("", "ambiguous", "more_than_one_identifier"))
            }
            kind <- if (grepl("/", ids, fixed = TRUE)) {
                "composite_identifier"
            } else if (grepl("^Unknown", ids)) {
                "unknown_identifier"
            } else if (grepl("^(HMDB)?[0-9]{6}$", ids)) {
                "six_digit_identifier"
            } else {
                NA_character_
            }
            if (!is.na(kind)) {
                return(c(ids, "ambiguous", kind))
            }
            return(c(ids, "ok", "metinfo"))
        }
        hit <- unique(reference$hmdb[ref_norm == normName(n)])
        if (length(hit) == 1L) {
            return(c(hit, "ok", "reference_name"))
        }
        if (length(hit) > 1L) {
            return(c("", "ambiguous", "more_than_one_reference_entry"))
        }
        if (normName(n) %in% control_norm) {
            return(c("", "ok", "control_name"))
        }
        c("", "unmapped", "absent_from_metinfo_and_reference")
    }
    distinct <- unique(deposited)
    got <- if (length(distinct) > 0L) {
        t(vapply(distinct, one, character(3L)))
    } else {
        matrix(character(), ncol = 3L)
    }
    at <- match(deposited, distinct)
    out <- data.frame(
        name = deposited,
        hmdb = got[at, 1L],
        status = got[at, 2L],
        reason = got[at, 3L],
        stringsAsFactors = FALSE
    )
    out$key <- paste0("name:", normName(out$name))
    mapped <- out$status == "ok" & nzchar(out$hmdb)
    out$key[mapped] <- out$hmdb[mapped]
    if (flag_duplicates) {
        eligible <- out$status %in% c("ok", "unmapped")
        shared <- eligible & (duplicated(out$key) | duplicated(out$key, fromLast = TRUE))
        out$status[shared] <- "duplicate"
        out$reason[shared] <- "same_key_as_another_feature"
    }
    rownames(out) <- NULL
    out[, c("name", "hmdb", "key", "status", "reason")]
}

# ---------------------------------------------------------------------------------------------
# The truth sources: Additional file 2, MetInfo, MetReference (ticket 4.5, F5, F5b, G-M1)
# ---------------------------------------------------------------------------------------------

#' theta = sign(v) log2 |v| from a signed linear fold change; refuses |v| < 1 (T166-5)
#' @noRd
k166Theta <- function(v) {
    if (anyNA(v) || any(!is.finite(v)) || any(abs(v) < 1)) {
        abortPrep(
            "a reference fold change is missing or has an absolute value below 1",
            "k166_truth_invalid"
        )
    }
    sign(v) * log2(abs(v))
}

#' Tables S3 to S5 of Additional file 2: one data frame per contrast
#'
#' The title is row 1 and the header row 2 of each sheet; columns `HMDB ID`, `Metabolite name`,
#' `Fold change` (OPEN CHOICE: the layout is read from the file's header cells, not stated by the
#' ticket). Refuses unless the entries are 47, 44, 51 and the metabolites 92 (142 entries).
#' @return Named list (contrast id) of data.frame(hmdb, name, v, theta).
#' @noRd
readReferenceTables <- function(path) {
    need <- c("HMDB ID", "Metabolite name", "Fold change")
    tables <- lapply(names(REFERENCE_SHEETS), \(contrast) {
        raw <- readxl::read_excel(
            path, sheet = REFERENCE_SHEETS[[contrast]], skip = 1L, .name_repair = "minimal"
        )
        if (!all(need %in% names(raw))) {
            abortPrep(
                "sheet {REFERENCE_SHEETS[[contrast]]} lacks a column of {toString(need)}",
                "k166_truth_invalid"
            )
        }
        raw <- raw[!is.na(raw[["HMDB ID"]]), , drop = FALSE]
        v <- suppressWarnings(as.numeric(raw[["Fold change"]]))
        data.frame(
            hmdb = trimws(as.character(raw[["HMDB ID"]])),
            name = as.character(raw[["Metabolite name"]]),
            v = v,
            theta = k166Theta(v),
            stringsAsFactors = FALSE
        )
    })
    stats::setNames(tables, names(REFERENCE_SHEETS))
}

#' Refuse unless the reference holds 47, 44 and 51 entries of 92 metabolites (ticket G-M1, T166-5)
#' @noRd
checkReferenceCounts <- function(tables) {
    entries <- vapply(tables[names(REFERENCE_ENTRIES)], nrow, integer(1L))
    metabolites <- length(unique(unlist(lapply(tables, \(t) t$hmdb), use.names = FALSE)))
    if (!identical(unname(entries), unname(REFERENCE_ENTRIES)) ||
            metabolites != REFERENCE_METABOLITES) {
        abortPrep(
            "the reference holds {toString(entries)} entries and {metabolites} metabolites",
            "k166_truth_invalid"
        )
    }
    invisible(tables)
}

#' The names of the eleven external controls (Table S1, column `External controls`)
#' @noRd
readControls <- function(path) {
    raw <- readxl::read_excel(path, sheet = CONTROLS_SHEET, skip = 1L, .name_repair = "minimal")
    if (!"External controls" %in% names(raw)) {
        abortPrep("sheet {CONTROLS_SHEET} lacks the column External controls", "k166_truth_invalid")
    }
    names_c <- trimws(as.character(raw[["External controls"]]))
    names_c <- names_c[!is.na(names_c) & nzchar(names_c)]
    if (length(names_c) != N_CONTROLS) {
        n_found <- length(names_c)
        abortPrep(
            "Table S1 lists {n_found} controls; the ticket names {N_CONTROLS}", "k166_truth_invalid"
        )
    }
    names_c
}

#' The single object of an `.rda` file
#' @noRd
loadRdaObject <- function(path) {
    env <- new.env(parent = emptyenv())
    loaded <- load(path, envir = env)
    if (length(loaded) != 1L) {
        n_obj <- length(loaded)
        abortPrep("{basename(path)} holds {n_obj} objects, one is expected", "val_spec_invalid")
    }
    get(loaded[[1L]], envir = env)
}

#' `MetInfo`: the deposited name to the identifier (columns `metabolites`, `HMDBID`)
#' @noRd
readMetInfo <- function(path) {
    obj <- loadRdaObject(path)
    if (!all(c("metabolites", "HMDBID") %in% names(obj))) {
        abortPrep("MetInfo lacks the column metabolites or HMDBID", "val_spec_invalid")
    }
    data.frame(
        name = as.character(obj[["metabolites"]]), id = as.character(obj[["HMDBID"]]),
        stringsAsFactors = FALSE
    )
}

#' `MetReference` (columns `HMDBID`, `dataset`, `Mean` in log2) as data.frame(hmdb, dataset, mean)
#' @noRd
readMetReference <- function(path) {
    obj <- loadRdaObject(path)
    if (!all(c("HMDBID", "dataset", "Mean") %in% names(obj))) {
        abortPrep("MetReference lacks the column HMDBID, dataset or Mean", "val_spec_invalid")
    }
    data.frame(
        hmdb = as.character(obj[["HMDBID"]]), dataset = as.character(obj[["dataset"]]),
        mean = as.numeric(obj[["Mean"]]), stringsAsFactors = FALSE
    )
}

#' The comparison of the tables with `MetReference` that G-M1 reads, as counts (no refusal)
#' @noRd
compareMetReference <- function(tables, met) {
    entries <- do.call(rbind, lapply(names(METREFERENCE_DATASETS), \(contrast) {
        data.frame(
            id = paste(METREFERENCE_DATASETS[[contrast]], tables[[contrast]]$hmdb),
            theta = tables[[contrast]]$theta, stringsAsFactors = FALSE
        )
    }))
    met_id <- paste(met$dataset, met$hmdb)
    shared <- intersect(entries$id, met_id)
    theta <- entries$theta[match(shared, entries$id)]
    mean_log2 <- met$mean[match(shared, met_id)]
    gap <- abs(theta - mean_log2)
    c(
        metreference_rows = nrow(met),
        metreference_shared = length(shared),
        metreference_only_tables = sum(!entries$id %in% met_id),
        metreference_only_metreference = sum(!met_id %in% entries$id),
        metreference_sign_disagreements = sum(sign(theta) != sign(mean_log2)),
        metreference_max_abs_difference = if (length(gap) > 0L) max(gap) else NA_real_
    )
}

# ---------------------------------------------------------------------------------------------
# State: the archive, the reference and the lookup of every deposited name
# ---------------------------------------------------------------------------------------------

#' Read the archive and the truth sources and build the lookup of names (once per data directory)
#' @noRd
buildState <- function(data_dir) {
    members <- k166ReadMembers(inputPath("omix_zip", data_dir))
    runs <- k166RunTable(members$runs)
    checkLabRuns(runs)
    reference <- checkReferenceCounts(readReferenceTables(inputPath("zhang_af2", data_dir)))
    controls <- readControls(inputPath("zhang_af2", data_dir))
    metinfo <- readMetInfo(inputPath("metqc_metinfo", data_dir))
    entries <- unique(do.call(rbind, lapply(reference, \(t) t[, c("hmdb", "name")])))
    lookup <- k166MapNames(
        sort(unique(members$values$metabolite), method = "radix"), metinfo, entries, controls,
        flag_duplicates = FALSE
    )
    list(
        runs = runs, values = members$values, dropped = members$dropped, reference = reference,
        controls = controls, metinfo = metinfo, entries = entries, lookup = lookup
    )
}

#' The state of a data directory, built on first use and kept for the process
#' @noRd
loadState <- function(data_dir) {
    cache_key <- normalizePath(data_dir, mustWork = FALSE)
    if (is.null(.k166$state[[cache_key]])) {
        .k166$state[[cache_key]] <- buildState(data_dir)
    }
    .k166$data_dir <- cache_key
    .k166$state[[cache_key]]
}

#' The state of the last prepared data directory (for featureKey and suppliedControls)
#' @noRd
currentState <- function() {
    if (is.null(.k166$data_dir) || is.null(.k166$state[[.k166$data_dir]])) {
        abortPrep(
            "no data directory has been prepared in this process: run prepareInputs() or buildTruth()",
            "val_spec_invalid"
        )
    }
    .k166$state[[.k166$data_dir]]
}

#' The scoring key of a feature of an arm (ticket 4.4; the harness contract)
#'
#' A deposited name maps by rules 1 to 3 whatever the set. Rule 4's `duplicate` is the harness's own
#' marking of a key reached by two features of one arm, so a name that shares its key is `ok` here
#' (OPEN CHOICE). A feature id that is not a deposited name is `unmapped`.
#' @param feature_id Feature identifiers.
#' @param arm Arm id (`NA` when the harness builds the universe); not used.
#' @return data.frame(key, status in ok/unmapped/ambiguous, reason).
#' @noRd
featureKey <- function(feature_id, arm) {
    lookup <- currentState()$lookup
    feature_id <- as.character(feature_id)
    at <- match(feature_id, lookup$name)
    out <- data.frame(
        key = lookup$key[at], status = lookup$status[at], reason = lookup$reason[at],
        stringsAsFactors = FALSE
    )
    absent <- is.na(at)
    out$key[absent] <- paste0("name:", normName(feature_id[absent]))
    out$status[absent] <- "unmapped"
    out$reason[absent] <- "not a deposited name"
    out
}

# ---------------------------------------------------------------------------------------------
# Truth (ticket 4.5)
# ---------------------------------------------------------------------------------------------

#' The truth table of one contrast over every key of the deposited names
#'
#' Class `reference` with expected theta for a key of the contrast's table; class `spike` with
#' expected 0 for a control by name that is not a reference entry (a reference entry that is also a
#' control keeps class `reference`, G-M4); every other key `other`. `scored` for reference and
#' spike keys; `ambiguous` for an ambiguous name; `not_scored` otherwise.
#' @param contrast Contrast id.
#' @param state The state of `loadState()`.
#' @return data.frame(key, class, expected, truth_status, reason).
#' @noRd
contrastTruthTable <- function(contrast, state) {
    lookup <- state$lookup
    lookup <- lookup[order(match(lookup$status, c("ambiguous", "unmapped", "ok")), method = "radix"), ]
    spike_keys <- lookup$key[lookup$status == "ok" &
        normName(lookup$name) %in% normName(state$controls)]
    lookup <- lookup[!duplicated(lookup$key), , drop = FALSE]
    ref <- state$reference[[contrast]]
    at <- match(lookup$key, ref$hmdb)
    is_ref <- lookup$status == "ok" & !is.na(at)
    is_spike <- !is_ref & lookup$status == "ok" & lookup$key %in% spike_keys
    out <- data.frame(
        key = lookup$key, class = "other", expected = NA_real_, truth_status = "not_scored",
        reason = "in neither the reference of this contrast nor the control set",
        stringsAsFactors = FALSE
    )
    out$class[is_ref] <- "reference"
    out$expected[is_ref] <- ref$theta[at[is_ref]]
    out$class[is_spike] <- "spike"
    out$expected[is_spike] <- 0
    out$truth_status[is_ref | is_spike] <- "scored"
    out$reason[is_ref | is_spike] <- NA_character_
    amb <- lookup$status == "ambiguous"
    out$truth_status[amb] <- "ambiguous"
    out$reason[amb] <- lookup$reason[amb]
    unm <- lookup$status == "unmapped"
    out$reason[unm] <- "unmapped: analysed, not scored against the reference"
    out[order(out$key, method = "radix"), , drop = FALSE]
}

#' The truth tables: one table per contrast, named by the contrast id (ticket 4.5)
#'
#' Reads Additional file 2 (counts 47, 44, 51, 92, 142 and no |v| < 1 are asserted), `MetInfo` and
#' the archive's names; no arm output. The harness's `expected` is one number per key, so there is
#' one table per contrast; the scoring call scores each table on its own contrast.
#' @param data_dir The verified inputs.
#' @return Named list of data frames, columns key, class, expected, truth_status, reason.
#' @noRd
buildTruth <- function(data_dir) {
    state <- loadState(data_dir)
    tables <- lapply(CONTRAST_IDS, contrastTruthTable, state = state)
    stats::setNames(tables, CONTRAST_IDS)
}

# ---------------------------------------------------------------------------------------------
# Sets (ticket 4.6)
# ---------------------------------------------------------------------------------------------

#' The runs of T-L4 outside the given batches (the L and K sets)
#' @param rt The run table.
#' @param drop Batch numbers left out.
#' @noRd
k166LeaveOut <- function(rt, drop) {
    rt$run[rt$lab == STUDY_LAB & !rt$batch %in% drop]
}

#' A seeded split of the pool of batches into halves of seven (T166-10)
#'
#' `a` is the sorted `sample(pool, 7)` under `seed` (OPEN CHOICE: the ticket fixes the seed, not the
#' call), `b` the other batches.
#' @param seed `166100 + i`.
#' @param pool The batches that may be drawn (2 to 15 under the assumed reference batch 1).
#' @param n_half Batches per half.
#' @return list(a, b), sorted batch numbers.
#' @noRd
k166Splits <- function(seed, pool = 2:15, n_half = 7L) {
    a <- sort(withr::with_seed(seed, sample(pool, n_half)))
    list(a = a, b = sort(setdiff(pool, a)))
}

#' The constructed batch-confounded design C(s, i) (T166-4)
#'
#' Eight batches drawn under `166200 + i` (the same for every s), the first four H and the last four
#' L (OPEN CHOICE). Per material 12 runs: D6 takes 6 + s from H and 6 - s from L, D5, F7 and M8 take 6 - s
#' from H and 6 + s from L, drawn at random under `166300 + 100 s + i` among that material's runs of
#' those batches. At s = 0 and 2 D6 first takes one run from each batch of the side, then the rest of
#' the side's share at random (so every batch holds a D6 run). OPEN CHOICE: materials are visited in
#' the order D6, D5, F7, M8 and sides H before L.
#' @param rt The run table.
#' @param s Association level, 0, 2 or 4.
#' @param i Design index.
#' @param pool Batches that may be drawn.
#' @return data.frame(run, material, batch, side), 48 rows.
#' @noRd
k166Confounded <- function(rt, s, i, pool = 2:15) {
    if (!s %in% c(0, 2, 4)) {
        abortPrep("s must be 0, 2 or 4", "val_spec_invalid")
    }
    t4 <- rt[rt$lab == STUDY_LAB, , drop = FALSE]
    drawn <- withr::with_seed(SEED_BATCH_DRAW + i, sample(pool, 8L))
    side_batches <- list(H = drawn[1:4], L = drawn[5:8])
    pick <- \(x, k) x[sample.int(length(x), k)]
    chosen <- withr::with_seed(SEED_RUN_DRAW + 100L * s + i, {
        parts <- list()
        for (material in c("D6", "D5", "F7", "M8")) {
            for (side in c("H", "L")) {
                n_h <- if (material == "D6") 6L + s else 6L - s
                n <- if (side == "H") n_h else 12L - n_h
                pr <- t4[t4$material == material & t4$batch %in% side_batches[[side]], , drop = FALSE]
                idx <- if (material == "D6" && s < 4) {
                    first <- vapply(
                        side_batches[[side]], \(b) pick(which(pr$batch == b), 1L), integer(1L)
                    )
                    c(first, pick(setdiff(seq_len(nrow(pr)), first), n - length(first)))
                } else {
                    pick(seq_len(nrow(pr)), n)
                }
                parts[[length(parts) + 1L]] <- data.frame(
                    run = pr$run[idx], material = material, batch = pr$batch[idx], side = side,
                    stringsAsFactors = FALSE
                )
            }
        }
        do.call(rbind, parts)
    })
    rownames(chosen) <- NULL
    chosen
}

#' The sets of the requested families and the rows of the unit table (ticket 4.6)
#'
#' OPEN CHOICE: the ids are `L<jj>`, `K<jj>_<kk>`, `L<jj>-del<kk>`, `A15`, `Z168`, `Z156`,
#' `H<ii>a`/`H<ii>b`, `B_<lab>_<bb>` and `C<s>_<ii>`.
#' @return list(sets = named list run id -> run ids, rows = data.frame(unit, run, unit_role,
#'   group_of, form, class), sides = named list run id -> named vector run -> side).
#' @noRd
buildSets <- function(rt, families, c_levels, c_n, reference_batch) {
    t4 <- rt[rt$lab == STUDY_LAB, , drop = FALSE]
    batches <- sort(unique(t4$batch))
    pool <- setdiff(batches, reference_batch)
    sets <- list()
    sides <- list()
    rows <- list()
    add <- \(unit, runs, role, form, class, run = unit, group_of = "") {
        if (is.null(sets[[run]])) {
            sets[[run]] <<- runs
        }
        rows[[length(rows) + 1L]] <<- data.frame(
            unit = unit, run = run, unit_role = role, group_of = group_of, form = form,
            class = class, stringsAsFactors = FALSE
        )
    }
    if ("A15" %in% families) {
        add("A15", t4$run, "independent", "unit", "context")
    }
    if ("L" %in% families) {
        for (j in batches) {
            l_id <- sprintf("L%02d", j)
            add(l_id, k166LeaveOut(rt, j), "full", "block", "primary")
            for (k in setdiff(batches, j)) {
                k_id <- sprintf("K%02d_%02d", min(j, k), max(j, k))
                add(
                    sprintf("L%02d-del%02d", j, k), k166LeaveOut(rt, c(j, k)), "deletion", "block",
                    "primary", run = k_id, group_of = l_id
                )
            }
        }
    }
    if ("Z" %in% families) {
        for (z in names(Z_SETS)) {
            keep <- !(t4$batch >= Z_SETS[[z]] & t4$replicate == RUNS_PER_BATCH)
            add(z, t4$run[keep], "independent", "unit", "lifecycle")
        }
    }
    if ("H" %in% families) {
        for (i in 1:10) {
            split <- k166Splits(SEED_SPLIT + i, pool)
            add(sprintf("H%02da", i), t4$run[t4$batch %in% split$a], "dependent", "unit", "secondary")
            add(sprintf("H%02db", i), t4$run[t4$batch %in% split$b], "dependent", "unit", "secondary")
        }
    }
    if ("B" %in% families) {
        cells <- unique(rt[, c("lab", "batch")])
        cells <- cells[order(cells$lab, cells$batch, method = "radix"), , drop = FALSE]
        for (r in seq_len(nrow(cells))) {
            in_cell <- rt$lab == cells$lab[[r]] & rt$batch == cells$batch[[r]]
            add(
                sprintf("B_%s_%02d", cells$lab[[r]], cells$batch[[r]]), rt$run[in_cell],
                "independent", "unit", "secondary"
            )
        }
    }
    if ("C" %in% families) {
        for (s in c_levels) {
            for (i in seq_len(c_n)) {
                design <- k166Confounded(rt, s, i, pool)
                c_id <- sprintf("C%d_%02d", s, i)
                add(c_id, design$run, "dependent", "unit", "secondary")
                sides[[c_id]] <- stats::setNames(design$side, design$run)
            }
        }
    }
    list(sets = sets, rows = do.call(rbind, rows), sides = sides)
}

# ---------------------------------------------------------------------------------------------
# Units: tables, designs, mapping (ticket 4.2, 4.3, 4.4)
# ---------------------------------------------------------------------------------------------

#' The wide table of a set: one row per (name, occurrence), one column per run in the given order
#'
#' Values are the deposited text; not reported is empty (ticket 4.2 step 3).
#' @param values The long values table of the archive.
#' @param run_ids Runs of the set, in column order.
#' @param sample_names Column names, aligned with `run_ids`.
#' @return data.frame(metabolite, occurrence, <one character column per sample>).
#' @noRd
wideTable <- function(values, run_ids, sample_names) {
    v <- values[values$run %in% run_ids, , drop = FALSE]
    ord <- order(v$metabolite, v$occurrence, method = "radix")
    row_key <- paste(v$metabolite, v$occurrence, sep = "\r")
    keys <- unique(row_key[ord])
    first <- match(keys, row_key)
    mat <- matrix(
        "", nrow = length(keys), ncol = length(run_ids), dimnames = list(NULL, sample_names)
    )
    mat[cbind(match(row_key, keys), match(v$run, run_ids))] <- v$value
    out <- data.frame(
        metabolite = v$metabolite[first], occurrence = v$occurrence[first], mat,
        check.names = FALSE, stringsAsFactors = FALSE
    )
    rownames(out) <- NULL
    out
}

#' The design of a set, design A (no technical replicates) and design B (ticket 4.3, KIT-298 3.1)
#'
#' Design A: `sample`, `group` (the material), `batch` (and `side` in a C set); no
#' `tech_rep_group`. Design B adds `tech_rep_group` = `b<bb>_<material>` and `replicates` = the rank
#' of the batch among the group's batches in the set (OPEN CHOICE).
#' @noRd
setDesigns <- function(sel, side = NULL) {
    design <- data.frame(
        sample = sel$sample, group = sel$group, batch = sel$batch, stringsAsFactors = FALSE
    )
    if (!is.null(side)) {
        design$side <- unname(side[sel$run])
    }
    design_b <- design
    design_b$tech_rep_group <- sprintf("b%02d_%s", sel$batch, tolower(sel$material))
    design_b$replicates <- as.integer(stats::ave(
        sel$batch, sel$group, FUN = \(b) match(b, sort(unique(b)))
    ))
    list(a = design, b = design_b)
}

#' Write one set's files and return its entry for the harness
#'
#' `table.tsv` (metabolite, hmdb, one column per sample: the custom import, ticket 4.2), `baseline-quant.tsv`
#' (metabolite and the samples: the baselines' input), `design.tsv` (the sample sheet of 4.3 and the
#' run), `mapping.tsv` (4.4, one row per table row) and the entry's `mapping_sha256`.
#' @noRd
writeSet <- function(set_id, runs, rt, state, work_dir, side = NULL) {
    sel <- rt[match(runs, rt$run), , drop = FALSE]
    sel <- sel[order(sel$lab, sel$batch, sel$run_position, method = "radix"), , drop = FALSE]
    lab <- unique(sel$lab)
    if (length(lab) != 1L) {
        abortPrep("set {set_id} holds runs of more than one laboratory", "val_spec_invalid")
    }
    wide <- wideTable(state$values, sel$run, sel$sample)
    map <- k166MapNames(wide$metabolite, state$metinfo, state$entries, state$controls)
    set_dir <- file.path(work_dir, set_id)
    dir.create(set_dir, recursive = TRUE, showWarnings = FALSE)
    samples <- wide[, sel$sample, drop = FALSE]
    table_path <- file.path(set_dir, "table.tsv")
    quant_path <- file.path(set_dir, "baseline-quant.tsv")
    sheet_path <- file.path(set_dir, "design.tsv")
    writeTsv(cbind(metabolite = wide$metabolite, hmdb = map$hmdb, samples), table_path)
    writeTsv(cbind(metabolite = wide$metabolite, samples), quant_path)
    sheet <- data.frame(
        sample = sel$sample, lab = sel$lab, batch = sel$batch, material = sel$material,
        replicate = sel$replicate, run_position = sel$run_position, group = sel$group,
        run = sel$run, stringsAsFactors = FALSE
    )
    writeTsv(sheet, sheet_path)
    mapping_path <- file.path(set_dir, "mapping.tsv")
    writeTsv(map, mapping_path)
    designs <- setDesigns(sel, side)
    list(
        unit = set_id,
        files = list(assay1 = table_path, baseline_quant = quant_path),
        design = designs$a,
        design_b = designs$b,
        design_path = sheet_path,
        mapping_path = mapping_path,
        mapping_sha256 = textSha256(readLines(mapping_path)),
        mapping_status = table(factor(map$status, c("ok", "unmapped", "ambiguous", "duplicate"))),
        contrasts = CONTRAST_IDS,
        contrast_pairs = CONTRAST_PAIRS,
        import_tool = "custom",
        # OPEN CHOICE: the standard pattern is entered as an empty box (ticket addendum); the other
        # input ids are those of the harness's fixture cell.
        import_values = list(
            `import-metabolite_id_col_custom` = "metabolite",
            `import-annotation_col_custom` = "hmdb",
            `import-sample_cols_pattern` = sprintf("^%s_b[0-9]{2}_", lab),
            `import-is_pattern` = ""
        ),
        assays = lab,
        n_runs = nrow(sel)
    )
}

#' Counts of the preparation, written to `prepare-counts.tsv` (no value, no name is printed)
#' @noRd
prepareCounts <- function(state, unit_table, entries_by_unit) {
    rt <- state$runs
    values <- state$values
    counts <- c(members = nrow(rt), units = nrow(unit_table), sets = length(entries_by_unit))
    for (lab in sort(unique(rt$lab))) {
        runs <- rt$run[rt$lab == lab]
        v <- values[values$run %in% runs, , drop = FALSE]
        distinct <- unique(v[, c("run", "metabolite")])
        per_name <- table(distinct$metabolite)
        counts[paste0("runs_", lab)] <- length(runs)
        counts[paste0("metabolites_", lab)] <- length(per_name)
        counts[paste0("metabolites_complete_", lab)] <- sum(per_name == length(runs))
        counts[paste0("rows_dropped_", lab)] <- sum(state$dropped[runs])
    }
    for (contrast in CONTRAST_IDS) {
        counts[paste0("truth_entries_", contrast)] <- nrow(state$reference[[contrast]])
    }
    counts["truth_entries"] <- sum(vapply(state$reference, nrow, integer(1L)))
    counts["truth_metabolites"] <- length(unique(state$entries$hmdb))
    t4_names <- unique(values$metabolite[values$run %in% rt$run[rt$lab == STUDY_LAB]])
    t4 <- state$lookup[match(t4_names, state$lookup$name), , drop = FALSE]
    ok_keys <- t4$key[t4$status == "ok"]
    matched <- vapply(
        state$reference, \(t) sum(t$hmdb %in% ok_keys), integer(1L)
    )
    for (contrast in CONTRAST_IDS) {
        counts[paste0("tl4_entries_matched_", contrast)] <- matched[[contrast]]
    }
    counts["tl4_entries_matched"] <- sum(matched)
    counts["tl4_metabolites_matched"] <- length(intersect(unique(state$entries$hmdb), ok_keys))
    for (status in c("ok", "unmapped", "ambiguous")) {
        counts[paste0("tl4_names_", status)] <- sum(t4$status == status)
    }
    for (reason in sort(unique(t4$reason[t4$status == "ambiguous"]))) {
        counts[paste0("tl4_names_ambiguous_", reason)] <- sum(t4$status == "ambiguous" &
            t4$reason == reason)
    }
    counts["tl4_names_sharing_a_key"] <- sum(
        t4$status %in% c("ok", "unmapped") & (duplicated(t4$key) | duplicated(t4$key, fromLast = TRUE))
    )
    control_norm <- normName(state$controls)
    present <- vapply(control_norm, \(n) any(normName(t4_names) == n), logical(1L))
    complete <- vapply(control_norm, \(n) {
        names_n <- t4_names[normName(t4_names) == n]
        length(names_n) > 0L && any(vapply(names_n, \(nm) {
            length(unique(values$run[values$metabolite == nm &
                values$run %in% rt$run[rt$lab == STUDY_LAB]])) == sum(rt$lab == STUDY_LAB)
        }, logical(1L)))
    }, logical(1L))
    in_reference <- vapply(control_norm, \(n) {
        keys <- t4$key[t4$status == "ok" & normName(t4$name) == n]
        any(keys %in% state$entries$hmdb)
    }, logical(1L))
    counts["controls"] <- length(control_norm)
    counts["controls_present"] <- sum(present)
    counts["controls_complete"] <- sum(complete)
    counts["controls_in_reference"] <- sum(in_reference)
    data.frame(item = names(counts), value = unname(counts), stringsAsFactors = FALSE)
}

#' Prepare the inputs (the harness contract; ticket 4.2 to 4.6)
#'
#' Reads the archive once, builds the sets of the requested families and writes each set once. The
#' key universe is every (laboratory, deposited name) pair, the laboratory being the assay.
#' @param data_dir The verified inputs.
#' @param work_dir The preparation's work folder (a private folder of the runner).
#' @param sets Families of ticket 4.6: `A15`, `L` (the 15 leave-one-batch-out sets and their 105
#'   K sets), `Z` (Z168, Z156), `H` (ten splits), `B` (22 batches), `C`.
#' @param c_levels The levels s of C(s, i); the ticket's 0, 2, 4. KIT-298 asks for 0 and 2.
#' @param c_n The designs i = 1 to `c_n` per level; the ticket's 15. KIT-298 asks for 10.
#' @param reference_batch The batch assumed to have built the reference (4.6); 1 unless G-M2b names
#'   another.
#' @param expected_mapping_hashes Optional named character vector (set id to SHA-256 of its
#'   `mapping.tsv`); a set whose hash differs is refused (`k166_mapping_changed`).
#' @return list(units, features, unit_table, counts, mapping_hashes); `units` is keyed by the set id
#'   (the unit table's `run`; deletion rows share their K set), `features` is data.frame(assay,
#'   feature_id), `unit_table` the table also written to `units-tl4.tsv`.
#' @noRd
prepareInputs <- function(data_dir, work_dir, sets = FAMILIES, c_levels = c(0L, 2L, 4L),
                          c_n = 15L, reference_batch = 1L, expected_mapping_hashes = NULL) {
    checkmate::assert_subset(sets, FAMILIES, empty.ok = FALSE)
    checkmate::assert_subset(c_levels, c(0, 2, 4))
    checkmate::assert_int(reference_batch, lower = 1L, upper = N_BATCHES_TL4)
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    state <- loadState(data_dir)
    built <- buildSets(state$runs, sets, c_levels, c_n, reference_batch)
    entries <- lapply(names(built$sets), \(run_id) {
        writeSet(run_id, built$sets[[run_id]], state$runs, state, work_dir, built$sides[[run_id]])
    })
    names(entries) <- names(built$sets)
    hashes <- vapply(entries, \(e) e$mapping_sha256, character(1L))
    if (!is.null(expected_mapping_hashes)) {
        want <- expected_mapping_hashes[intersect(names(hashes), names(expected_mapping_hashes))]
        if (any(hashes[names(want)] != want)) {
            abortPrep("a set's mapping differs from the declared hash", "k166_mapping_changed")
        }
    }
    unit_table <- built$rows
    unit_table$design <- file.path(unit_table$run, "design.tsv")
    unit_table$contrasts <- paste(CONTRAST_IDS, collapse = ";")
    unit_table$unequal_deletion <- FALSE
    unit_table <- unit_table[, c(
        "unit", "run", "unit_role", "group_of", "form", "design", "contrasts", "class",
        "unequal_deletion"
    )]
    comparison <- compareMetReference(
        state$reference, readMetReference(inputPath("metqc_metreference", data_dir))
    )
    counts <- rbind(
        prepareCounts(state, unit_table, entries),
        data.frame(item = names(comparison), value = unname(comparison), stringsAsFactors = FALSE)
    )
    writeTsv(unit_table, file.path(work_dir, "units-tl4.tsv"))
    writeTsv(counts, file.path(work_dir, "prepare-counts.tsv"))
    writeTsv(
        data.frame(run = names(hashes), mapping_sha256 = unname(hashes), stringsAsFactors = FALSE),
        file.path(work_dir, "mapping-hashes.tsv")
    )
    labs_of <- unique(data.frame(
        assay = state$runs$lab[match(state$values$run, state$runs$run)],
        feature_id = state$values$metabolite, stringsAsFactors = FALSE
    ))
    labs_of <- labs_of[order(labs_of$assay, labs_of$feature_id, method = "radix"), , drop = FALSE]
    rownames(labs_of) <- NULL
    list(
        units = entries,
        features = labs_of,
        unit_table = unit_table,
        counts = counts,
        mapping_hashes = hashes
    )
}

# ---------------------------------------------------------------------------------------------
# Helpers for the KIT-295 ticket-side runner
# ---------------------------------------------------------------------------------------------

#' What the KIT-295 ticket-side runner passes to `msrval::valRunWorkflow` for one unit
#'
#' The route is the custom metabolomics import of one assay (OPEN CHOICE: `metab_lc`; the three
#' metabolomics route ids run one script). The arm, the seed, the design gate and `roles` for
#' supplied controls are the runner's. Design B declares the technical replicates.
#' @param unit A unit entry of `prepareInputs()$units`.
#' @param route The route id.
#' @param design `"A"` (no technical replicates) or `"B"` (`<batch>_<material>` declared).
#' @return list(script_args, files, design, technical_replicates) for `valActionScript()` and
#'   `valRunWorkflow()`.
#' @noRd
workflowCall <- function(unit, route = "metab_lc", design = c("A", "B")) {
    design <- match.arg(design)
    list(
        script_args = list(
            route = route,
            assays = unit$assays,
            import_tool = unit$import_tool,
            import_values = unit$import_values,
            contrasts = unit$contrast_pairs
        ),
        files = unit$files["assay1"],
        design = if (design == "A") unit$design else unit$design_b,
        technical_replicates = design == "B"
    )
}

#' The eleven external controls among the features of a pre-RUV state (KIT-295 4.6, ticket 4.7)
#'
#' A control is a feature whose normalised name equals a control name of Table S1 (4.4 rule 2's
#' normalisation); a control that is also a reference entry is left out (G-M4). The runner records
#' the count, the share and the list's hash. Needs `prepareInputs` or `buildTruth` to have run in
#' this process.
#' @param feature_ids Feature identifiers of the pre-RUV matrix (wave 1 `matrix_pre_ruv.tsv`).
#' @return list(table, controls, n_matched, share_matched, unmatched).
#' @noRd
suppliedControls <- function(feature_ids) {
    state <- currentState()
    ids <- as.character(feature_ids)
    key <- featureKey(ids, NA_character_)
    control_norm <- normName(state$controls)
    which_control <- match(normName(ids), control_norm)
    is_name <- !is.na(which_control)
    in_reference <- is_name & key$key %in% state$entries$hmdb
    is_control <- is_name & !in_reference & key$status == "ok"
    reason <- ifelse(
        is_control, "control by name",
        ifelse(in_reference, "also a reference entry (dropped from the control set)",
            ifelse(is_name, paste("control by name but", key$status), "not a control"))
    )
    table <- data.frame(
        feature_id = ids, key = key$key, status = key$status, is_control = is_control,
        reason = reason, stringsAsFactors = FALSE
    )
    matched <- sort(unique(which_control[is_control]))
    list(
        table = table,
        controls = ids[is_control],
        n_matched = length(matched),
        share_matched = length(matched) / length(control_norm),
        unmatched = state$controls[setdiff(seq_along(control_norm), matched)]
    )
}
