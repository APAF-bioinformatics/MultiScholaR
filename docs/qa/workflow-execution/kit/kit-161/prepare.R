# KIT-161 preparation (ticket sections 4.1, 4.3, 5.2 to 5.5; KIT-159 7.8 step 5; KIT-295 4.5, 4.6).
#
# Sourced by the harness in an isolated environment after the inputs are fetched and verified.
# Reads only the declared roles of `inputs.tsv`; writes only under `work_dir`.
#
# Entry points (the harness contract):
#   prepareInputs(data_dir, work_dir, datasets)  units, key universe, per-unit import files
#   buildTruth(data_dir, datasets)               truth tables (ticket 5.3), per contrast and reading
#   featureKey(feature_id, arm, dataset)         scoring key of a feature (ticket 5.3.5)
#   inTaxon(feature_ids, dataset, taxon_id)      the declaration's annotation.in_taxon (ticket 4.1)
# Helpers for the KIT-295 ticket-side runner:
#   workflowCall(unit, route)                    what valRunWorkflow needs for one unit
#   suppliedControls(feature_ids, dataset)       human controls from a pre-RUV state (KIT-295 4.6)
#   useDataset(dataset)                          which data set featureKey() reads (see below)
#
# Data sets: `cox` (PXD000279 proteinGroups.txt), `ion1` (IonStar Pip1, MBR on), `ion0` (IonStar
# NoPip, MBR off). The KIT-295 stage asks for `cox` and `ion1` only.
#
# Choices the ticket leaves open are marked "OPEN CHOICE" and listed in PREP-NOTES.md and in the
# last section of frozen-rules.md.

# ---------------------------------------------------------------------------------------------
# Constants (ticket 2.1, 2.2, 4.1, 5.2, 5.3)
# ---------------------------------------------------------------------------------------------

# The two FASTAs the workflow gets, human first (ticket 4.1). Both data sets use them.
FASTA_DATASET <- "pxd057758"
INPUT_FILES <- c(
    fasta_human = "uniprot_HSapiens_80k_03_2024.fasta",
    fasta_ecoli = "uniprot_Ecoli_4k_03_2024.fasta"
)
FASTA_ROLES <- c("fasta_human", "fasta_ecoli")

# IonStar groups, levels and contrasts (ticket 5.2, 5.3.1). Share truth: published percentages of
# E. coli in total protein. Fold truth: E. coli at 1 to 3 fold in a constant human amount.
ION_SHARE <- c(A = 0.03, B = 0.045, C = 0.06, D = 0.075, E = 0.09)
ION_FOLD <- c(A = 1, B = 1.5, C = 2, D = 2.5, E = 3)
# OPEN CHOICE: the order of the ten contrasts is not stated; the primary E-A first, then those of
# the table in 5.3.1. A contrast `<g1>-<g2>` is group g1 against group g2 (later minus earlier).
ION_CONTRASTS <- c(
    "E-A", "B-A", "C-A", "D-A", "C-B", "D-B", "E-B", "D-C", "E-C", "E-D"
)
ION_READINGS <- c("share", "fold", "total")
ION_ORGANISMS <- c("Homo sapiens" = "human", "Escherichia coli (strain K12)" = "ecoli")
ION_SUFFIX <- c(human = "HUMAN", ecoli = "ECOLI")
ION_EXPECTED_SAMPLES <- paste0(rep(LETTERS[1:5], each = 4L), "_", rep(1:4, times = 5L))

# Cox: E. coli at 30 against 10 microgram per unit of constant human (ticket 5.3.2). Whether H is
# the 30 microgram mix is settled by the ticket's gate F6 on the data, before any arm.
COX_SAMPLES <- c("H1", "H2", "H3", "L1", "L2", "L3")
COX_ECOLI_THETA <- log2(30 / 10)
HUMAN_PATTERN <- "_HUMAN|OS=Homo sapiens"
ECOLI_PATTERN <- "_ECOLI|OS=Escherichia coli"

# Exclusion reasons of a decoy or contaminant entry: `inTaxon` is FALSE for them (ticket 4.1).
DECOY_REASONS <- c("decoy", "contaminant", "decoy or contaminant member")

ION_DIR <- "IonStar_Results-FragPipe"

# Data sets. `member` is the file inside the archive of `role`; `deletion_slots` are the
# leave-one-slot-out sets (5.8), `halves` the IonStar split halves (S13) by replicate index.
DATASETS <- list(
    cox = list(
        input_dataset = "pxd000279", role = "cox_zip", member = "proteinGroups.txt",
        annotation_member = NA_character_, kind = "cox", route = "prot_lfq",
        import_tool = "maxquant", groups = c("H", "L"), contrasts = "H-L",
        readings = "human_constant", deletion_slots = 1:3, halves = list()
    ),
    ion1 = list(
        input_dataset = "pxd057758", role = "ionstar_zip",
        member = paste(ION_DIR, "IonQuant_Normed_Pip1", "combined_protein.tsv", sep = "/"),
        annotation_member = paste(
            ION_DIR, "IonQuant_Normed_Pip1", "experiment_annotation.tsv", sep = "/"
        ),
        kind = "ionstar", route = "prot_lfq_fragpipe", import_tool = "fragpipe",
        groups = LETTERS[1:5], contrasts = ION_CONTRASTS, readings = ION_READINGS,
        deletion_slots = 1:4, halves = list(h12 = 1:2, h34 = 3:4)
    ),
    ion0 = list(
        input_dataset = "pxd057758", role = "ionstar_zip",
        member = paste(ION_DIR, "IonQuant_Normed_NoPip", "combined_protein.tsv", sep = "/"),
        annotation_member = paste(
            ION_DIR, "IonQuant_Normed_NoPip", "experiment_annotation.tsv", sep = "/"
        ),
        kind = "ionstar", route = "prot_lfq_fragpipe", import_tool = "fragpipe",
        groups = LETTERS[1:5], contrasts = ION_CONTRASTS, readings = ION_READINGS,
        deletion_slots = integer(), halves = list()
    )
)

# Process state: the key tables are built once per process and reused by featureKey(), inTaxon()
# and suppliedControls(), which have no data directory argument.
.k161 <- new.env(parent = emptyenv())
.k161$state <- list()
.k161$data_dir <- NULL
.k161$current <- NULL

# ---------------------------------------------------------------------------------------------
# Conditions, paths and tables
# ---------------------------------------------------------------------------------------------

#' Abort with a classed condition (the harness's val_error family)
#' @noRd
abortPrep <- function(msg, class, .envir = parent.frame()) {
    cli::cli_abort(msg, class = c(class, "val_error"), .envir = .envir)
}

#' The path of a declared input: the harness registry when it holds the role (and member), else
#' the folder layout of the harness (`<data_dir>/<dataset>/<role>-members/<member>`)
#' @noRd
inputPath <- function(role, data_dir, member = NULL, dataset = NULL) {
    if (requireNamespace("msrval", quietly = TRUE)) {
        registered <- tryCatch(
            msrval::valInputPath(role, member),
            val_input_undeclared = \(e) NULL
        )
        if (!is.null(registered)) {
            return(registered)
        }
    }
    candidates <- if (is.null(member)) {
        file <- INPUT_FILES[[role]]
        c(file.path(data_dir, dataset, file), file.path(data_dir, file))
    } else {
        c(
            file.path(data_dir, dataset, paste0(role, "-members"), member),
            file.path(data_dir, dataset, member),
            file.path(data_dir, member)
        )
    }
    hit <- candidates[file.exists(candidates)]
    if (length(hit) == 0L) {
        what <- if (is.null(member)) role else paste(role, member)
        abortPrep("the input {what} is not under {data_dir}", "val_spec_invalid")
    }
    hit[[1L]]
}

#' Read a tab-separated input as text: no type guessing, no quoting, no name repair
#' @noRd
readInputTable <- function(path) {
    utils::read.delim(
        path, colClasses = "character", na.strings = character(), quote = "",
        comment.char = "", check.names = FALSE, stringsAsFactors = FALSE, fill = FALSE,
        strip.white = FALSE
    )
}

#' Write a tab-separated table with a header, no quotes and no row names
#' @noRd
writeTsv <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

#' Require columns, with the data set named in the refusal
#' @noRd
requireColumns <- function(tbl, columns, dataset_id) {
    missing <- setdiff(columns, names(tbl))
    if (length(missing) > 0L) {
        first <- missing[[1L]]
        abortPrep(
            "the table of {dataset_id} lacks the column {first}",
            "val_spec_invalid"
        )
    }
    invisible(tbl)
}

#' Split text cells into trimmed, non-empty tokens
#' @noRd
splitTokens <- function(x, pattern = ";", fixed = TRUE) {
    lapply(strsplit(as.character(x), pattern, fixed = fixed), \(tokens) {
        tokens <- trimws(tokens)
        tokens[nzchar(tokens)]
    })
}

#' Remove an isoform suffix (-2, -10) from accessions
#' @noRd
stripIsoform <- function(x) {
    sub("-[0-9]+$", "", x)
}

#' TRUE for an entry marked as a decoy or a MaxQuant contaminant
#' @noRd
isDecoyOrContaminantEntry <- function(x) {
    startsWith(x, "REV__") | startsWith(x, "CON__")
}

#' The column holding the deposited quantity of a sample (ticket 4.1, 5.5.4)
#' @noRd
quantityColumn <- function(kind, sample) {
    if (identical(kind, "cox")) {
        paste("LFQ intensity", sample)
    } else {
        paste(sample, "MaxLFQ Intensity")
    }
}

# ---------------------------------------------------------------------------------------------
# Designs and run sets (ticket 4.3, 5.2, 5.8)
# ---------------------------------------------------------------------------------------------

#' The design of Cox: H1 to H3 group H, L1 to L3 group L; replicate 1 to 3 (ticket 4.3)
#'
#' OPEN CHOICE: the sample is the experiment label of the column header, not a sanitised name; the
#' label-free readers take the sample name from `LFQ intensity <experiment>`.
#' @noRd
coxDesign <- function(tbl) {
    columns <- quantityColumn("cox", COX_SAMPLES)
    absent <- setdiff(columns, names(tbl))
    if (length(absent) > 0L) {
        first <- absent[[1L]]
        abortPrep("the Cox table lacks the column {first}", "val_spec_invalid")
    }
    data.frame(
        sample = COX_SAMPLES,
        group = substr(COX_SAMPLES, 1L, 1L),
        replicate = as.integer(substr(COX_SAMPLES, 2L, 2L)),
        run = COX_SAMPLES,
        raw_file = NA_character_,
        stringsAsFactors = FALSE
    )
}

#' The design of IonStar from `experiment_annotation.tsv` and the table's column names
#'
#' The 20 columns `<sample> MaxLFQ Intensity` must be A_1 to E_4 and must be exactly the sample
#' names held by one column of the annotation, else the design is refused (ticket 4.3). The group
#' is the letter, the replicate index the number (a rule of the committed design). The annotation's
#' `file` column, when present, is carried as `raw_file` (acquisition order is F1's, not decided
#' here).
#' @noRd
ionDesign <- function(tbl, annotation) {
    quant <- grep("^[A-Za-z0-9]+_[0-9]+ MaxLFQ Intensity$", names(tbl), value = TRUE)
    samples <- sub(" MaxLFQ Intensity$", "", quant)
    n_expected <- length(ION_EXPECTED_SAMPLES)
    if (!setequal(samples, ION_EXPECTED_SAMPLES) || length(samples) != n_expected) {
        abortPrep(
            "the MaxLFQ Intensity columns are not the 20 samples A_1 to E_4",
            "val_spec_invalid"
        )
    }
    holder <- Filter(\(col) setequal(annotation[[col]], samples), names(annotation))
    if (length(holder) == 0L) {
        abortPrep(
            "experiment_annotation.tsv disagrees with the column names of the table",
            "val_spec_invalid"
        )
    }
    names_in_annotation <- annotation[[holder[[1L]]]]
    raw_file <- if ("file" %in% names(annotation)) {
        annotation[["file"]][match(ION_EXPECTED_SAMPLES, names_in_annotation)]
    } else {
        rep(NA_character_, length(ION_EXPECTED_SAMPLES))
    }
    data.frame(
        sample = ION_EXPECTED_SAMPLES,
        group = substr(ION_EXPECTED_SAMPLES, 1L, 1L),
        replicate = as.integer(sub("^.*_", "", ION_EXPECTED_SAMPLES)),
        run = ION_EXPECTED_SAMPLES,
        raw_file = raw_file,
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

#' The run sets of a data set: full, leave-one-slot-out (`d<r>`) and halves
#'
#' OPEN CHOICE: the ids. `<dataset>-full` and `<dataset>-d<r>` are the ticket's (S15); the halves
#' are `ion1-h12` (replicates 1 and 2) and `ion1-h34`, which are also the lifecycle's two units of
#' F7; the lifecycle's reduced Cox (H1, H2 against L1, L2) is `cox-d3`.
#' @return Named list of designs.
#' @noRd
unitDesigns <- function(dataset_id, full) {
    spec <- DATASETS[[dataset_id]]
    designs <- list(full)
    names(designs) <- paste0(dataset_id, "-full")
    for (slot in spec$deletion_slots) {
        designs[[sprintf("%s-d%d", dataset_id, slot)]] <- dropSlot(full, slot)
    }
    for (half in names(spec$halves)) {
        rows <- full$replicate %in% spec$halves[[half]]
        designs[[paste0(dataset_id, "-", half)]] <- full[rows, , drop = FALSE]
    }
    designs
}

#' Role of a unit id: full, deletion or half
#' @noRd
unitRole <- function(dataset_id, unit_id) {
    suffix <- sub(paste0("^", dataset_id, "-"), "", unit_id)
    if (identical(suffix, "full")) {
        "full"
    } else if (grepl("^d[0-9]+$", suffix)) {
        "deletion"
    } else {
        "half"
    }
}

#' The contrasts of a unit as workflow pairs (group 1, group 2)
#' @noRd
contrastPairs <- function(contrasts) {
    lapply(strsplit(contrasts, "-", fixed = TRUE), \(p) c(p[[1L]], p[[2L]]))
}

# ---------------------------------------------------------------------------------------------
# Species and keys (ticket 5.3.3, 5.3.5)
# ---------------------------------------------------------------------------------------------

#' The species of a Cox row from the headers of its majority members (ticket 5.3.3)
#'
#' A header token is human when it holds `_HUMAN` or `OS=Homo sapiens`, E. coli when it holds
#' `_ECOLI` or `OS=Escherichia coli`. OPEN CHOICE: the headers of the majority members are the
#' header at their position among `Protein IDs` when the header count equals the `Protein IDs`
#' count, all headers when it equals the majority count, otherwise "header missing" (a truncated
#' list). OPEN CHOICE: human together with a token of neither species is "member of neither
#' species" (ticket 5.3.3 reads "every header token").
#' @param majority,ids,headers Token vectors of one row.
#' @return c(species, problem): species is NA when a problem is named.
#' @noRd
coxHeaderSpecies <- function(majority, ids, headers) {
    if (length(majority) == 0L) {
        return(c(NA_character_, "header missing"))
    }
    tokens <- if (length(headers) == length(ids)) {
        headers[match(majority, ids)]
    } else if (length(headers) == length(majority)) {
        headers
    } else {
        NULL
    }
    if (is.null(tokens) || anyNA(tokens)) {
        return(c(NA_character_, "header missing"))
    }
    human <- grepl(HUMAN_PATTERN, tokens)
    ecoli <- grepl(ECOLI_PATTERN, tokens)
    if (any(human) && any(ecoli)) {
        return(c(NA_character_, "human and E. coli members"))
    }
    if (!any(human) && !any(ecoli)) {
        return(c(NA_character_, "no species in headers"))
    }
    if (!all(human | ecoli)) {
        return(c(NA_character_, "member of neither species"))
    }
    c(if (any(human)) "human" else "ecoli", NA_character_)
}

#' MaxQuant flags of a Cox table: `+` marks (`Contaminant`, or `Potential contaminant` in a newer
#' file)
#' @noRd
coxFlags <- function(tbl) {
    flag <- \(col) if (col %in% names(tbl)) tbl[[col]] %in% "+" else rep(FALSE, nrow(tbl))
    list(
        reverse = flag("Reverse"),
        contaminant = flag("Contaminant") | flag("Potential contaminant"),
        site = flag("Only identified by site")
    )
}

#' Classify the rows of the Cox table (ticket 5.3.3)
#'
#' OPEN CHOICE: when a row has several defects the first of this order names the reason (decoy
#' flag, contaminant flag, `REV__` or `CON__` member of `Protein IDs`, site-only flag, then the
#' species); the flags are also returned as columns so counts per reason that do not depend on the
#' order can be made.
#' @param tbl The table of `proteinGroups.txt`.
#' @return data.frame(key, species, truth_status, reason, annotation_species, reverse,
#'   contaminant, site, decoy_member); key is the row's `id`.
#' @noRd
classifyCox <- function(tbl) {
    requireColumns(
        tbl, c("id", "Protein IDs", "Majority protein IDs", "Fasta headers"), "cox"
    )
    n <- nrow(tbl)
    flags <- coxFlags(tbl)
    majority <- splitTokens(tbl[["Majority protein IDs"]])
    ids <- splitTokens(tbl[["Protein IDs"]])
    headers <- splitTokens(tbl[["Fasta headers"]])
    decoy_member <- vapply(ids, \(p) any(isDecoyOrContaminantEntry(p)), logical(1L))
    found <- Map(coxHeaderSpecies, majority, ids, headers)
    annotation <- vapply(found, \(r) r[[1L]], character(1L))
    problem <- vapply(found, \(r) r[[2L]], character(1L))
    status <- rep("scored", n)
    reason <- rep(NA_character_, n)
    rules <- list(
        list(rows = flags$reverse, status = "excluded", reason = "decoy"),
        list(rows = flags$contaminant, status = "excluded", reason = "contaminant"),
        list(rows = decoy_member, status = "excluded", reason = "decoy or contaminant member"),
        list(rows = flags$site, status = "excluded", reason = "only identified by site"),
        list(
            rows = problem %in% "human and E. coli members", status = "ambiguous",
            reason = "human and E. coli members"
        ),
        list(rows = !is.na(problem), status = "excluded", reason = problem)
    )
    for (rule in rules) {
        todo <- rule$rows & status == "scored"
        status[todo] <- rule$status
        reason[todo] <- rep_len(rule$reason, n)[todo]
    }
    data.frame(
        key = as.character(tbl[["id"]]),
        species = ifelse(status == "scored", annotation, NA_character_),
        truth_status = status,
        reason = reason,
        annotation_species = ifelse(is.na(problem), annotation, NA_character_),
        reverse = flags$reverse,
        contaminant = flags$contaminant,
        site = flags$site,
        decoy_member = decoy_member,
        stringsAsFactors = FALSE
    )
}

#' Entry-name species suffixes (`HUMAN`, `ECOLI`, `BOVIN`, ...) of the members of a row
#'
#' Only tokens of the form of an entry name (`ALBU_HUMAN`, after an optional `sp|ACC|`) count, so a
#' delimiter other than the one assumed cannot invent a species.
#' @noRd
memberSuffixes <- function(tokens) {
    entry <- sub("^.*\\|", "", tokens)
    entry <- entry[grepl("^[A-Z0-9]+_[A-Z0-9]{1,5}$", entry)]
    unique(sub("^.*_", "", entry))
}

#' Classify the rows of an IonStar table (ticket 5.3.3)
#'
#' Species from `Organism`; another organism: excluded, "contaminant species"; a `Protein` or
#' `Indistinguishable Proteins` member starting `contam_`: excluded, "contaminant" (the order of
#' the ticket's sentences); a member whose entry-name suffix is another species': ambiguous.
#' OPEN CHOICE: `Indistinguishable Proteins` is split on commas, semicolons and blanks. `Cont_`
#' rows are counted, not applied (ticket decision 7).
#' @param tbl The table of `combined_protein.tsv`.
#' @return data.frame(key, species, truth_status, reason, annotation_species, contam_prefix,
#'   cont_prefix); key is `Protein ID`.
#' @noRd
classifyIon <- function(tbl) {
    requireColumns(
        tbl, c("Protein", "Protein ID", "Organism", "Indistinguishable Proteins"), "ionstar"
    )
    n <- nrow(tbl)
    annotation <- unname(ION_ORGANISMS[as.character(tbl[["Organism"]])])
    members <- splitTokens(tbl[["Indistinguishable Proteins"]], "[,;[:space:]]+", fixed = FALSE)
    anyMember <- \(prefix) vapply(members, \(m) any(startsWith(m, prefix)), logical(1L))
    contam <- startsWith(tbl[["Protein"]], "contam_") | anyMember("contam_")
    cont <- startsWith(tbl[["Protein"]], "Cont_") | anyMember("Cont_")
    conflict <- vapply(seq_len(n), \(i) {
        own <- annotation[[i]]
        !is.na(own) && any(memberSuffixes(members[[i]]) != ION_SUFFIX[[own]])
    }, logical(1L))
    status <- rep("scored", n)
    reason <- rep(NA_character_, n)
    rules <- list(
        list(rows = is.na(annotation), status = "excluded", reason = "contaminant species"),
        list(rows = contam, status = "excluded", reason = "contaminant"),
        list(rows = conflict, status = "ambiguous", reason = "member of another species")
    )
    for (rule in rules) {
        todo <- rule$rows & status == "scored"
        status[todo] <- rule$status
        reason[todo] <- rule$reason
    }
    data.frame(
        key = as.character(tbl[["Protein ID"]]),
        species = ifelse(status == "scored", annotation, NA_character_),
        truth_status = status,
        reason = reason,
        annotation_species = ifelse(conflict, NA_character_, annotation),
        contam_prefix = contam,
        cont_prefix = cont,
        stringsAsFactors = FALSE
    )
}

#' The accessions of a Cox row's majority members as the arm writes them: isoform removed,
#' `REV__` and `CON__` entries dropped (ticket 5.3.5)
#' @noRd
coxAccessions <- function(majority) {
    lapply(majority, \(m) unique(stripIsoform(m[!isDecoyOrContaminantEntry(m)])))
}

#' The key state of one data set: classes, the accession index of featureKey and the accessions
#' of the whole table
#' @param dataset_id Data set id.
#' @param tbl The imported table.
#' @noRd
buildKeyState <- function(dataset_id, tbl) {
    spec <- DATASETS[[dataset_id]]
    cox <- identical(spec$kind, "cox")
    classes <- if (cox) classifyCox(tbl) else classifyIon(tbl)
    if (anyDuplicated(classes$key) > 0L || any(!nzchar(classes$key))) {
        abortPrep("the keys of {dataset_id} are not unique and non-empty", "val_spec_invalid")
    }
    if (cox) {
        per_row <- coxAccessions(splitTokens(tbl[["Majority protein IDs"]]))
        flat <- unlist(per_row, use.names = FALSE)
        if (length(flat) == 0L) {
            abortPrep(
                "no accession in the Majority protein IDs of {dataset_id}", "val_spec_invalid"
            )
        }
        index <- lapply(
            split(rep(classes$key, lengths(per_row)), flat), unique
        )
        kept <- !(classes$reverse | classes$contaminant)
        accessions <- unlist(per_row[kept], use.names = FALSE)
    } else {
        index <- split(classes$key, stripIsoform(classes$key))
        accessions <- stripIsoform(classes$key)
    }
    list(
        dataset = dataset_id,
        classes = classes,
        index = index,
        accessions = sort(unique(accessions), method = "radix")
    )
}

#' Build the key state of a data set from its table and keep it for the process
#' @noRd
installKeyState <- function(data_dir, dataset_id, tbl) {
    state <- buildKeyState(dataset_id, tbl)
    id <- paste(normalizePath(data_dir, mustWork = FALSE), dataset_id, sep = "|")
    .k161$state[[id]] <- state
    .k161$data_dir <- data_dir
    state
}

#' Read the imported table of a data set
#' @noRd
readDatasetTable <- function(data_dir, dataset_id) {
    spec <- DATASETS[[dataset_id]]
    path <- inputPath(spec$role, data_dir, spec$member, spec$input_dataset)
    readInputTable(path)
}

#' The key state of a data set in a data directory, built once per process
#' @noRd
loadKeyState <- function(data_dir, dataset_id) {
    checkmate::assert_choice(dataset_id, names(DATASETS))
    id <- paste(normalizePath(data_dir, mustWork = FALSE), dataset_id, sep = "|")
    if (is.null(.k161$state[[id]])) {
        installKeyState(data_dir, dataset_id, readDatasetTable(data_dir, dataset_id))
    }
    .k161$data_dir <- data_dir
    .k161$state[[id]]
}

#' Tell featureKey() which data set the arm tables being scored belong to
#'
#' The harness calls `featureKey(feature_id, arm)` and gives no data set; when the process holds
#' more than one data set the runner calls this first (or passes `dataset` to featureKey()).
#' @noRd
useDataset <- function(dataset) {
    checkmate::assert_choice(dataset, names(DATASETS))
    .k161$current <- dataset
    invisible(dataset)
}

#' The key state of `dataset`, the declared current data set, or the only one built
#' @noRd
datasetState <- function(dataset = NULL) {
    if (is.null(.k161$data_dir)) {
        abortPrep(
            "prepareInputs() or buildTruth() has not run in this process",
            "val_spec_invalid"
        )
    }
    if (is.null(dataset)) {
        dataset <- .k161$current
    }
    if (is.null(dataset)) {
        prefix <- paste0(normalizePath(.k161$data_dir, mustWork = FALSE), "|")
        built <- sub("^.*\\|", "", names(.k161$state)[startsWith(names(.k161$state), prefix)])
        if (length(built) != 1L) {
            abortPrep(
                "several data sets are built; call useDataset() or pass dataset",
                "val_spec_invalid"
            )
        }
        dataset <- built
    }
    loadKeyState(.k161$data_dir, dataset)
}

#' The scoring key of a feature of an arm (ticket 5.3.5)
#'
#' Baselines (and the key universe, `arm = NA`) carry the key as written: identity. A workflow
#' arm's feature is mapped to its row. Cox: the identifier is split on `;`, isoform suffixes are
#' removed and `REV__` and `CON__` entries dropped; the rows whose `Majority protein IDs` share an
#' accession with it: one row gives its `id`, none `unmapped`, more `ambiguous`. IonStar: the
#' feature is the row's `Protein ID` (isoform suffix tolerated); a feature that equals a member of
#' another row's `Indistinguishable Proteins` is still keyed to its own row. A feature that does
#' not map keeps its own identifier as key so that the table stays one row per feature.
#' @param feature_id Feature identifiers.
#' @param arm Arm id, or NA.
#' @param dataset Data set id; default the declared current data set (see useDataset()).
#' @return data.frame(key, status, reason).
#' @noRd
featureKey <- function(feature_id, arm, dataset = NULL) {
    ids <- as.character(feature_id)
    if (is.na(arm) || startsWith(arm, "baseline") || length(ids) == 0L) {
        return(data.frame(
            key = ids,
            status = rep("ok", length(ids)),
            reason = rep(NA_character_, length(ids)),
            stringsAsFactors = FALSE
        ))
    }
    state <- datasetState(dataset)
    cox <- identical(DATASETS[[state$dataset]]$kind, "cox")
    keys <- state$classes$key
    one <- \(id) {
        hits <- if (cox) {
            acc <- unique(stripIsoform(trimws(strsplit(id, ";", fixed = TRUE)[[1L]])))
            acc <- acc[nzchar(acc) & !isDecoyOrContaminantEntry(acc)]
            unique(unlist(state$index[acc[acc %in% names(state$index)]], use.names = FALSE))
        } else if (id %in% keys) {
            id
        } else {
            bare <- stripIsoform(id)
            if (bare %in% names(state$index)) state$index[[bare]] else character()
        }
        if (length(hits) == 1L) {
            return(c(hits, "ok", NA_character_))
        }
        if (length(hits) == 0L) {
            return(c(id, "unmapped", "no row holds the accession"))
        }
        c(id, "ambiguous", sprintf("the accession is in %d rows", length(hits)))
    }
    res <- do.call(rbind, lapply(ids, one))
    data.frame(
        key = unname(res[, 1L]),
        status = unname(res[, 2L]),
        reason = unname(res[, 3L]),
        stringsAsFactors = FALSE
    )
}

#' The declaration's `annotation.in_taxon` (ticket 4.1): TRUE when the row a feature maps to is
#' human by the input's own organism annotation
#'
#' Cox: every header token of the row's majority members is human (`_HUMAN` or `OS=Homo sapiens`).
#' IonStar: `Organism` is `Homo sapiens`. `unmapped` and `ambiguous` features are FALSE, and so are
#' rows excluded as a decoy or contaminant entry (a site-only row stays TRUE). It reads
#' the imported table only (no truth role, no arm output). Only taxon 9606 is declared.
#' @param feature_ids Feature identifiers (accessions of the design step).
#' @param dataset Data set id.
#' @param taxon_id NCBI taxon of the declared organism (9606).
#' @return Logical vector, one per feature.
#' @noRd
inTaxon <- function(feature_ids, dataset, taxon_id) {
    if (!identical(as.character(taxon_id), "9606")) {
        abortPrep("no organism annotation is declared for taxon {taxon_id}", "val_spec_invalid")
    }
    state <- datasetState(dataset)
    mapped <- featureKey(as.character(feature_ids), "workflow", dataset)
    at <- match(mapped$key, state$classes$key)
    classes <- state$classes
    human <- classes$annotation_species %in% "human" & !(classes$reason %in% DECOY_REASONS)
    mapped$status == "ok" & !is.na(at) & human[at]
}

#' Supplied-control identifiers from a pre-RUV state (KIT-295 4.6)
#'
#' The constant component of Cox and IonStar is the human background. A feature identifier of the
#' pre-RUV state is a control when it maps to exactly one row whose species is human and whose
#' truth status is scored; groups of more than one species are excluded; every other feature is
#' listed with its reason, none is dropped silently. The share is large on Cox (about 70 percent
#' of the table): the runner labels the list near-oracle (KIT-295 3.3 item 2).
#' @param feature_ids Feature identifiers of the pre-RUV matrix.
#' @param dataset Data set id.
#' @return list(table = data.frame(feature_id, key, status, species, is_control, reason),
#'   controls = identifiers, n_matched, share_matched).
#' @noRd
suppliedControls <- function(feature_ids, dataset) {
    ids <- as.character(feature_ids)
    state <- datasetState(dataset)
    mapped <- featureKey(ids, "workflow", dataset)
    at <- match(mapped$key, state$classes$key)
    known <- mapped$status == "ok" & !is.na(at)
    species <- ifelse(known, state$classes$species[at], NA_character_)
    status <- ifelse(known, state$classes$truth_status[at], mapped$status)
    is_control <- known & status == "scored" & species %in% "human"
    reason <- ifelse(
        is_control, NA_character_,
        ifelse(
            !known, mapped$reason,
            ifelse(status != "scored", state$classes$reason[at], paste("species", species))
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
# Truth (ticket 5.3)
# ---------------------------------------------------------------------------------------------

#' Expected log2 fold change of E. coli and of human keys in a contrast, for one reading
#'
#' IonStar (5.3.1): `share` log2 of the odds ratio of the published percentages, human 0; `fold`
#' log2 of the fold ratio, human 0; `total` (secondary) the fold values for E. coli and
#' log2((1 - p_j) / (1 - p_i)) for human. Cox (5.3.2): E. coli log2(30 / 10), human 0.
#' @param kind "cox" or "ionstar".
#' @param reading Reading id.
#' @param contrast `<g1>-<g2>`.
#' @return list(ecoli, human).
#' @noRd
contrastTheta <- function(kind, reading, contrast) {
    if (identical(kind, "cox")) {
        return(list(ecoli = COX_ECOLI_THETA, human = 0))
    }
    ends <- strsplit(contrast, "-", fixed = TRUE)[[1L]]
    p <- ION_SHARE[ends]
    f <- ION_FOLD[ends]
    odds <- p / (1 - p)
    switch(
        reading,
        share = list(ecoli = log2(odds[[1L]] / odds[[2L]]), human = 0),
        fold = list(ecoli = log2(f[[1L]] / f[[2L]]), human = 0),
        total = list(
            ecoli = log2(f[[1L]] / f[[2L]]),
            human = log2((1 - p[[1L]]) / (1 - p[[2L]]))
        ),
        abortPrep("unknown reading {reading}", "val_spec_invalid")
    )
}

#' The truth table of one contrast and reading over every key of the table
#'
#' E. coli keys are `changed`; human keys are `null` when their expected value is 0 and `changed`
#' otherwise (OPEN CHOICE: the total-protein frame of IonStar gives human a non-zero value);
#' ambiguous and excluded keys keep their status and reason with no class.
#' @param classes The key state's `classes`.
#' @param theta list(ecoli, human).
#' @return data.frame(key, class, expected, truth_status, reason).
#' @noRd
truthTable <- function(classes, theta) {
    out <- data.frame(
        key = classes$key,
        class = NA_character_,
        expected = NA_real_,
        truth_status = classes$truth_status,
        reason = classes$reason,
        stringsAsFactors = FALSE
    )
    scored <- classes$truth_status == "scored"
    ecoli <- scored & classes$species %in% "ecoli"
    human <- scored & classes$species %in% "human"
    out$class[ecoli] <- "changed"
    out$expected[ecoli] <- theta$ecoli
    out$class[human] <- if (theta$human == 0) "null" else "changed"
    out$expected[human] <- theta$human
    out
}

#' The id of a truth table: `<dataset>:<contrast>:<reading>` (OPEN CHOICE: the ticket names none)
#' @noRd
truthId <- function(dataset_id, contrast, reading) {
    paste(dataset_id, contrast, reading, sep = ":")
}

#' The truth tables, one per data set, contrast and reading (ticket 4.3, 5.3)
#'
#' Reads the imported tables of the requested data sets (their own organism annotations); no arm
#' output. The harness's `expected` is one number per key, so there is one table per contrast and
#' reading; the scoring call must score each table on its own contrast.
#' @param data_dir The verified inputs.
#' @param datasets Data set ids.
#' @return Named list of data frames, columns key, class, expected, truth_status, reason.
#' @noRd
buildTruth <- function(data_dir, datasets = names(DATASETS)) {
    checkmate::assert_subset(datasets, names(DATASETS), empty.ok = FALSE)
    tables <- list()
    for (dataset_id in datasets) {
        spec <- DATASETS[[dataset_id]]
        classes <- loadKeyState(data_dir, dataset_id)$classes
        for (reading in spec$readings) {
            for (contrast in spec$contrasts) {
                theta <- contrastTheta(spec$kind, reading, contrast)
                tables[[truthId(dataset_id, contrast, reading)]] <- truthTable(classes, theta)
            }
        }
    }
    tables
}

# ---------------------------------------------------------------------------------------------
# Units (ticket 4.3, 5.2, 5.5.4, 5.8)
# ---------------------------------------------------------------------------------------------

#' Which columns of the table belong to omitted samples
#'
#' Cox: names ending in a blank and the sample label (`LFQ intensity H1`, `Experiment H1`).
#' IonStar: names starting with the sample label and a blank (`A_1 MaxLFQ Intensity`).
#' @noRd
omittedColumns <- function(columns, kind, omitted) {
    hit <- rep(FALSE, length(columns))
    for (sample in omitted) {
        this <- if (identical(kind, "cox")) {
            endsWith(columns, paste0(" ", sample))
        } else {
            startsWith(columns, paste0(sample, " "))
        }
        hit <- hit | this
    }
    hit
}

#' The baseline input of a unit: the deposited quantities of its samples, unchanged, by key
#' (ticket 5.5.4)
#'
#' Cox: rows with none of `Reverse`, `Contaminant`, `Only identified by site` marked. IonStar: every
#' row. Zeros and the log are `valBaselineArm`'s, not changed here.
#' @noRd
buildBaselineQuant <- function(tbl, classes, kind, design) {
    rows <- if (identical(kind, "cox")) {
        !(classes$reverse | classes$contaminant | classes$site)
    } else {
        rep(TRUE, nrow(tbl))
    }
    quant <- lapply(design$sample, \(s) tbl[[quantityColumn(kind, s)]][rows])
    names(quant) <- design$sample
    out <- data.frame(key = classes$key[rows], quant, check.names = FALSE, stringsAsFactors = FALSE)
    rownames(out) <- NULL
    out
}

#' Write one unit's files and return its entry for the harness
#'
#' The import file is the member copied unchanged for a full unit, and for any other unit the
#' table without the per-sample columns of the omitted samples, all rows kept (OPEN CHOICE).
#' @param unit_id,dataset_id Ids.
#' @param design The unit's design (sample, group, replicate, run, raw_file).
#' @param all_samples Every sample of the data set.
#' @param tbl,classes The imported table and its key classes.
#' @param full_path Path of the member.
#' @param work_dir,fasta_path,accessions Preparation folder, concatenated FASTA, accessions.
#' @noRd
writeUnit <- function(unit_id, dataset_id, design, all_samples, tbl, classes, full_path,
                      work_dir, fasta_path, accessions) {
    spec <- DATASETS[[dataset_id]]
    unit_dir <- file.path(work_dir, dataset_id, unit_id)
    dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)
    import_path <- file.path(unit_dir, basename(spec$member))
    omitted <- setdiff(all_samples, design$sample)
    if (length(omitted) == 0L) {
        file.copy(full_path, import_path, overwrite = TRUE)
    } else {
        keep <- !omittedColumns(names(tbl), spec$kind, omitted)
        writeTsv(tbl[, keep, drop = FALSE], import_path)
    }
    quant_path <- file.path(unit_dir, "baseline-quant.tsv")
    design_path <- file.path(unit_dir, "design.tsv")
    contrasts_path <- file.path(unit_dir, "contrasts.tsv")
    writeTsv(buildBaselineQuant(tbl, classes, spec$kind, design), quant_path)
    writeTsv(design[, c("run", "sample", "group", "replicate", "raw_file")], design_path)
    writeTsv(data.frame(contrast = spec$contrasts), contrasts_path)
    role <- unitRole(dataset_id, unit_id)
    list(
        dataset = dataset_id,
        unit = unit_id,
        unit_role = role,
        slot = if (identical(role, "deletion")) {
            as.integer(sub("^.*-d", "", unit_id))
        } else {
            NA_integer_
        },
        route = spec$route,
        files = list(
            search_results = import_path, fasta = fasta_path, baseline_quant = quant_path
        ),
        design = design[, c("sample", "group", "replicate", "run")],
        design_path = design_path,
        contrasts = spec$contrasts,
        contrast_pairs = contrastPairs(spec$contrasts),
        import_tool = spec$import_tool,
        import_values = list(),
        assays = NULL,
        accessions = accessions
    )
}

#' The search FASTA given to the workflow: human then E. coli, for both data sets (ticket 4.1)
#' @noRd
writeSearchFasta <- function(data_dir, work_dir) {
    path <- file.path(work_dir, "search.fasta")
    lines <- unlist(
        lapply(FASTA_ROLES, \(role) {
            readLines(inputPath(role, data_dir, dataset = FASTA_DATASET), warn = FALSE)
        }),
        use.names = FALSE
    )
    writeLines(lines, path)
    path
}

#' Counts of the preparation, written to `prepare-counts.tsv` (no value is printed)
#'
#' Per data set: `protein_groups` (the number of keys of the table: the runner checks IonStar's
#' against the 10,000 of KIT-295 9.5 item 21), keys by species and truth status, the exclusion
#' reasons, flag and prefix counts, and the units built.
#' @noRd
prepareCounts <- function(states, units) {
    rows <- lapply(names(states), \(dataset_id) {
        classes <- states[[dataset_id]]$classes
        counts <- c(
            protein_groups = nrow(classes),
            keys_human = sum(classes$species %in% "human"),
            keys_ecoli = sum(classes$species %in% "ecoli"),
            keys_ambiguous = sum(classes$truth_status == "ambiguous"),
            keys_excluded = sum(classes$truth_status == "excluded"),
            accessions = length(states[[dataset_id]]$accessions)
        )
        reasons <- table(classes$reason[classes$truth_status != "scored"])
        reason_counts <- stats::setNames(
            as.integer(reasons),
            if (length(reasons) > 0L) paste0("reason: ", names(reasons)) else character()
        )
        extra <- if (identical(DATASETS[[dataset_id]]$kind, "cox")) {
            c(
                rows_reverse = sum(classes$reverse), rows_contaminant = sum(classes$contaminant),
                rows_site = sum(classes$site), rows_decoy_member = sum(classes$decoy_member)
            )
        } else {
            c(
                rows_contam_prefix = sum(classes$contam_prefix),
                rows_cont_prefix = sum(classes$cont_prefix)
            )
        }
        values <- c(
            counts, reason_counts, extra,
            units = sum(vapply(units, \(u) identical(u$dataset, dataset_id), logical(1L)))
        )
        data.frame(
            dataset = dataset_id, item = names(values), value = unname(values),
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

#' Prepare the inputs (the harness contract; ticket 4.3)
#'
#' Reads each requested data set's table, builds its design, key classes and units (the full set,
#' the leave-one-slot-out sets and, for IonStar, the halves) and the concatenated search FASTA;
#' writes `key-species.tsv` and `prepare-counts.tsv`. `datasets` defaults to every data set; the
#' KIT-295 runner asks for `c("cox", "ion1")`.
#' @param data_dir The verified inputs.
#' @param work_dir The preparation's work folder.
#' @param datasets Data set ids to build.
#' @return list(units, features, counts); `units` is a named list (unit id to the entry
#'   `writeUnit()` documents), `features` is data.frame(assay, feature_id) over every key of the
#'   requested tables (assay = data set id), `counts` the table also written to
#'   `prepare-counts.tsv`.
#' @noRd
prepareInputs <- function(data_dir, work_dir, datasets = names(DATASETS)) {
    checkmate::assert_subset(datasets, names(DATASETS), empty.ok = FALSE)
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    fasta_path <- writeSearchFasta(data_dir, work_dir)
    units <- list()
    states <- list()
    features <- list()
    for (dataset_id in datasets) {
        spec <- DATASETS[[dataset_id]]
        full_path <- inputPath(spec$role, data_dir, spec$member, spec$input_dataset)
        tbl <- readInputTable(full_path)
        design <- if (identical(spec$kind, "cox")) {
            coxDesign(tbl)
        } else {
            annotation_path <- inputPath(
                spec$role, data_dir, spec$annotation_member, spec$input_dataset
            )
            ionDesign(tbl, readInputTable(annotation_path))
        }
        state <- installKeyState(data_dir, dataset_id, tbl)
        states[[dataset_id]] <- state
        features[[dataset_id]] <- data.frame(
            assay = dataset_id, feature_id = state$classes$key, stringsAsFactors = FALSE
        )
        key_cols <- c("key", "species", "truth_status", "reason", "annotation_species")
        flag_cols <- setdiff(names(state$classes), key_cols)
        dir.create(file.path(work_dir, dataset_id), recursive = TRUE, showWarnings = FALSE)
        writeTsv(
            state$classes[, c(key_cols, flag_cols)],
            file.path(work_dir, dataset_id, "key-species.tsv")
        )
        designs <- unitDesigns(dataset_id, design)
        for (unit_id in names(designs)) {
            units[[unit_id]] <- writeUnit(
                unit_id, dataset_id, designs[[unit_id]], design$sample, tbl, state$classes,
                full_path, work_dir, fasta_path, state$accessions
            )
        }
        rm(tbl)
    }
    counts <- prepareCounts(states, units)
    writeTsv(counts, file.path(work_dir, "prepare-counts.tsv"))
    list(units = units, features = do.call(rbind, features), counts = counts)
}

#' What the KIT-295 ticket-side runner passes to `msrval::valRunWorkflow` for one unit and route
#'
#' `route` is `prot_lfq` (MaxQuant input, Cox) or `prot_lfq_fragpipe` (FragPipe input, IonStar);
#' the default is the unit's own. The forced setting of the ticket (2.4, 5.4,
#' `mixed_species_fasta = TRUE`, the organism filter off) goes in `forced_inputs` with its reason.
#' The arm, the seed, the UniProt cache, the annotation rule, `roles` for supplied controls and
#' `technical_replicates = FALSE` are the runner's. No technical-replicate structure is declared
#' (5.4).
#' @param unit A unit entry of `prepareInputs()$units`.
#' @param route "prot_lfq" or "prot_lfq_fragpipe".
#' @return list(script_args, files, design, forced_inputs) for `valActionScript()` and
#'   `valRunWorkflow()`.
#' @noRd
workflowCall <- function(unit, route = NULL) {
    if (is.null(route)) {
        route <- unit$route
    }
    checkmate::assert_choice(route, c("prot_lfq", "prot_lfq_fragpipe"))
    if (!identical(route, unit$route)) {
        unit_id <- unit$unit
        abortPrep("unit {unit_id} belongs to route {unit$route}, not {route}", "val_spec_invalid")
    }
    forced_inputs <- structure(
        list(mixed_species_fasta = TRUE),
        reason = paste(
            "mixed-species FASTA: the app's help text asks for the box when the FASTA holds",
            "proteins of several species; the organism filter stays off (ticket 2.4, 5.4)"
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
