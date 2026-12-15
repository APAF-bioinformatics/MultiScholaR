# KIT-165 preparation (ticket sections 4.1 to 4.7; KIT-159 7.8 step 5; KIT-295 4.5, 4.6, 9.2;
# KIT-299 3.1).
#
# Sourced by the harness in an isolated environment after the inputs are fetched and verified.
# Reads only the declared roles of `inputs.tsv`; writes only under `work_dir`. Nothing written here
# is a feature-level table that may be committed: the deposit is CC BY-NC-ND (not redistributable),
# so every table below stays in the job (`work_dir`), as the ticket's standing rules require.
#
# Entry points (the harness contract):
#   prepareInputs(data_dir, work_dir)  units, key universe, per-unit assay tables, designs
#   buildTruth(data_dir)               the all-null truth table (ticket 4.5, T-null)
#   featureKey(feature_id, arm)        scoring key of a feature (ticket 4.5)
# Ticket helpers (ticket 7.1; pinned by the ticket's own declarations):
#   k165ReadBlock, k165MatchNames, k165Standards, k165Allocate, k165PlantScale, k165Plant
# Helpers for the KIT-295 ticket-side runner:
#   workflowCall(unit, route)          what valRunWorkflow needs for one unit
#   suppliedControls(feature_ids)      the LBL_ controls found in a pre-RUV state (KIT-295 4.6)
#   compareCounts(counts)              the counts of prepare-counts.tsv against the ticket's (G-L2)
#
# Choices the ticket leaves open are marked "OPEN CHOICE" and listed in PREP-NOTES.md and in the
# last section of frozen-rules.md.

# ---------------------------------------------------------------------------------------------
# Constants (ticket 4.1 to 4.7)
# ---------------------------------------------------------------------------------------------

INPUT_DATASET <- "st002402"

INPUT_FILES <- c(
    st2402_neg = "ST002402_AN003914_Results.txt",
    st2402_pos = "ST002402_AN003915_Results.txt",
    lerner_sd6 = "41467_2023_36520_MOESM9_ESM.xlsx",
    lerner_sd7 = "41467_2023_36520_MOESM10_ESM.xlsx",
    lerner_si = "41467_2023_36520_MOESM1_ESM.pdf"
)

POL <- c("neg", "pos")
DEPOSIT_ROLES <- c(neg = "st2402_neg", pos = "st2402_pos")
ASSAYS <- c(neg = "LCMS_Neg", pos = "LCMS_Pos")
SD7_SHEETS <- c(neg = "neg - analyte peak area", pos = "pos - analyte peak area")

# Extracts R1 to R64: R1 to R32 are plate 2, R33 to R64 plate 3, injection order rises with R inside
# each plate (ticket F4, 4.3).
EXTRACTS <- 1:64
EXTRACT_PLATE <- ifelse(EXTRACTS <= 32L, 2L, 3L)
EXTRACT_ORDER <- ((EXTRACTS - 1L) %% 32L) + 1L
SAMPLES <- sprintf("S_R%02d", EXTRACTS)

# Standards by name, as in Supplementary Data 7 (ticket 4.4). The two negative FAHFA rows and the
# LPC and LPE sn-1 and sn-2 rows are listed one by one, as the ticket lists them.
ITSD_NAMES <- list(
    neg = c(
        "Cer d18:1_16:0 d7", "FAHFA 16:0/18:0 (5-PAHSA d9)", "FAHFA 16:0/18:0 (9-PAHSA d9)",
        "SM 18:1/18:1 d9", "LPC 17:0 SN1 d5", "LPC 17:0 SN2 d5", "LPE 17:0 SN1 d5",
        "LPE 17:0 SN2 d5", "PC 17:0_18:1 d5", "PE 17:0_14:1 d5", "PI 17:0_14:1 d5",
        "PS 17:0_14:1 d5"
    ),
    pos = c(
        "Cer d18:1_16:0 d7", "SM d18:1_18:1 d9", "LPC 17:0 SN1 d5", "LPC 17:0 SN2 d5",
        "LPE 17:0 SN1 d5", "LPE 17:0 SN2 d5", "PC 17:0_18:1 d5", "PE 17:0_14:1 d5",
        "PI 17:0_14:1 d5", "PS 17:0_14:1 d5", "Cholesterol d7", "TG 14:0_16:1_14:0 d5"
    )
)
LBL_NAMES <- list(
    neg = c(
        "Cer d18:1_18:0 d7", "Cer d18:1_24:0 d7", "PC 17:0_14:1 d5", "PC 17:0_20:3 d5",
        "PE 17:0_18:1 d5", "PI 17:0_18:1 d5", "PI 17:0_22:4 d5", "PS 17:0_18:1 d5",
        "SM 18:1_16:1 d9", "SM 18:1_24:1 d9"
    ),
    pos = c(
        "Cer d18:1_18:0 d7", "Cer d18:1_24:0 d7", "PC 17:0_14:1 d5", "PC 17:0_20:3 d5",
        "PC-O-18:1_18:1 d9", "PE 17:0_18:1 d5", "PI 17:0_18:1 d5", "PI 17:0_22:4 d5",
        "SM d18:1_16:1 d9", "TG 17:0_17:1_17:0 d5", "TG 19:0_12:0_19:0 d5"
    )
)

# Import settings forced for every arm (ticket 4.2, last paragraph). The input ids are those of the
# harness fixture (`valFixtureCell`, driver.R:502-505) and the structural pattern of
# `valOmicsScript` (scripts.R). OPEN CHOICE: the ticket lists the settings, not the ids.
IMPORT_VALUES <- list(
    `import-annotation_col_custom` = "annotation",
    `import-sample_cols_pattern` = "^S_R[0-9]{2}$",
    `import-is_pattern` = "^ITSD_"
)

# Allocation sets (ticket 4.6; set ids as KIT-295 and KIT-299 name them). OPEN CHOICE: the stage
# runs ten units per level (KIT-299 3.1); the ticket's own counted run has 250, 60, 60 and 30.
# `lipid_full` is the full set: five splits.
DATASET_IDS <- c("lipid_s0", "lipid_s1", "lipid_s2", "lipid_s3", "lipid_full")
DEFAULT_UNIT_INDICES <- list(
    lipid_s0 = 1:10, lipid_s1 = 1:10, lipid_s2 = 1:10, lipid_s3 = 1:10, lipid_full = 1:5
)
RNG_KIND <- c("Mersenne-Twister", "Inversion", "Rejection")

CONTRAST <- "B-A"

# The ticket's expected counts (G-L2, F5 to F9; 4.7 for the scored features).
EXPECTED_COUNTS <- data.frame(
    item = rep(c("block_rows", "named", "unmatched", "ambiguous", "labelled", "normalisers"),
               each = 2L),
    assay = rep(c("LCMS_Neg", "LCMS_Pos"), 6L),
    value = c(212, 342, 209, 342, 3, 0, 0, 0, 22, 23, 12, 12),
    stringsAsFactors = FALSE
)

# Process state: the prepared tables are built once per data directory and areas source and reused
# by featureKey() and suppliedControls(), which have no data directory argument.
.k165 <- new.env(parent = emptyenv())
.k165$inputs <- list()
.k165$current <- NULL
.k165$areas_source <- NULL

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

#' Write a tab-separated table with a header, no quotes, no row names and missing as empty
#' @noRd
writeTsv <- function(x, path) {
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

#' Text to numbers; empty and non-numeric cells become NA
#' @noRd
numMatrix <- function(chr) {
    matrix(suppressWarnings(as.numeric(chr)), nrow = nrow(chr), ncol = ncol(chr),
           dimnames = dimnames(chr))
}

#' Rows with at least one non-empty, non-zero value
#' @noRd
hasValue <- function(m) {
    rowSums(!is.na(m) & m != 0) > 0
}

# ---------------------------------------------------------------------------------------------
# The deposit's block (ticket 4.2 step 1)
# ---------------------------------------------------------------------------------------------

#' Read a deposit table as text (tab separated, header on line 1, key column `m/z_RT`)
#' @noRd
readDepositTable <- function(path) {
    utils::read.delim(
        path, header = TRUE, sep = "\t", quote = "", comment.char = "", colClasses = "character",
        check.names = FALSE, na.strings = character(), stringsAsFactors = FALSE
    )
}

#' The plates 2 and 3 block of one polarity: rows with at least one non-empty, non-zero value among
#' the 64 columns `^220826_<pol> repetiton3_R<n>$`
#'
#' A row with a non-empty, non-zero value in any other column (another block) is refused
#' (`k165_block_overlap`; OPEN CHOICE: "a value outside" read as non-empty and non-zero). Rows with
#' only zeros or empty cells in the 64 columns are dropped.
#' @param tab The deposit table as text.
#' @param pol "neg" or "pos".
#' @return list(key, chr, num, columns): the key (`m/z_RT`), the areas as read (text) and as numbers,
#'   both with the columns in R order and named `S_R01` to `S_R64`, and the source column names.
#' @noRd
k165ReadBlock <- function(tab, pol) {
    key_col <- "m/z_RT"
    if (!key_col %in% names(tab)) {
        abortPrep("the deposit table has no {key_col} column", "val_spec_invalid")
    }
    pattern <- sprintf("^220826_%s repetiton3_R([0-9]+)$", pol)
    cols <- grep(pattern, names(tab), value = TRUE)
    runs <- as.integer(sub(pattern, "\\1", cols))
    if (!identical(sort(runs), EXTRACTS)) {
        n_found <- length(cols)
        abortPrep("the deposit table holds {n_found} block columns for {pol}, not R1 to R64",
                  "k165_mapping_changed")
    }
    cols <- cols[order(runs)]
    chr <- as.matrix(tab[, cols, drop = FALSE])
    dimnames(chr) <- list(NULL, SAMPLES)
    num <- numMatrix(chr)
    in_block <- hasValue(num)
    other <- setdiff(names(tab), c(key_col, cols))
    if (length(other) > 0L && any(in_block)) {
        outside <- numMatrix(as.matrix(tab[in_block, other, drop = FALSE]))
        if (any(hasValue(outside))) {
            abortPrep("a block row of {pol} holds values in another block", "k165_block_overlap")
        }
    }
    list(
        key = as.character(tab[[key_col]][in_block]),
        chr = chr[in_block, , drop = FALSE],
        num = num[in_block, , drop = FALSE],
        columns = cols
    )
}

# ---------------------------------------------------------------------------------------------
# Supplementary Data 7 (ticket 4.2 step 1, 2; G-L8)
# ---------------------------------------------------------------------------------------------

#' Read one area sheet of Supplementary Data 7 as text, anchored at cell A1
#' @noRd
readSd7Frame <- function(path, pol) {
    readxl::read_excel(
        path, sheet = SD7_SHEETS[[pol]],
        range = readxl::cell_limits(c(1L, 1L), c(NA_integer_, NA_integer_)),
        col_names = FALSE, col_types = "text", .name_repair = "minimal"
    )
}

#' The repetition table of one area sheet of Supplementary Data 7
#'
#' The sheet holds the repetition table (header row beginning `Name`, then the columns
#' `220826.<plate token>_<pol> repetiton_R<n>`) and below it calibration tables with their own
#' `Name` header rows. OPEN CHOICE: the rows read are those from the first `Name` header to the row
#' before the next one. The column map is by R number; the plate token must agree with the R range
#' (1 for R1 to R32, 2 for R33 to R64), else `k165_mapping_changed`.
#' @param frame The sheet as text, row index = sheet row (read from A1).
#' @param pol "neg" or "pos".
#' @return list(name, row, chr, num, columns); `row` is the sheet row of each kept row (OPEN CHOICE:
#'   the "SD7 row number" of ticket 4.2 step 4).
#' @noRd
k165ReadSd7 <- function(frame, pol) {
    frame <- as.data.frame(frame, stringsAsFactors = FALSE)
    first <- as.character(frame[[1L]])
    heads <- which(first %in% "Name")
    if (length(heads) == 0L) {
        abortPrep("the {pol} area sheet has no header row beginning Name", "k165_mapping_changed")
    }
    header <- heads[[1L]]
    last <- if (length(heads) > 1L) heads[[2L]] - 1L else nrow(frame)
    labels <- as.character(unlist(frame[header, ], use.names = FALSE))
    pattern <- sprintf("^220826\\.([12])_%s repetiton_R([0-9]+)$", pol)
    at <- grep(pattern, labels)
    runs <- as.integer(sub(pattern, "\\2", labels[at]))
    token <- as.integer(sub(pattern, "\\1", labels[at]))
    if (!identical(sort(runs), EXTRACTS) || any(token != ifelse(runs <= 32L, 1L, 2L))) {
        abortPrep("the {pol} area sheet columns do not map R1 to R64 to the plates",
                  "k165_mapping_changed")
    }
    at <- at[order(runs)]
    rows <- if (last > header) seq.int(header + 1L, last) else integer()
    chr <- matrix(as.character(unlist(frame[rows, at, drop = FALSE], use.names = FALSE)),
                  nrow = length(rows), ncol = length(at))
    chr[is.na(chr)] <- ""
    dimnames(chr) <- list(NULL, SAMPLES)
    name <- first[rows]
    keep <- !is.na(name) & nzchar(name)
    list(
        name = name[keep], row = rows[keep], chr = chr[keep, , drop = FALSE],
        num = numMatrix(chr[keep, , drop = FALSE]), columns = labels[at]
    )
}

#' Integer-truncated area keys, one per row (G-L8, ticket 4.2): empty and zero cells are one value
#' @noRd
areaKeys <- function(num) {
    if (nrow(num) == 0L) {
        return(character())
    }
    zero <- is.na(num) | num == 0
    txt <- ifelse(zero, "e", sprintf("%.0f", trunc(num)))
    txt[txt == "-0"] <- "0"
    apply(txt, 1L, paste, collapse = "|")
}

#' Match deposit rows to supplement rows by equality of all 64 integer-truncated areas (F7)
#'
#' Empty and zero cells equal only to empty or zero; one value off by 1 is unmatched; two supplement
#' rows with identical values make the deposit row ambiguous.
#' @param dep_num,sd7_num Area matrices (rows by 64) of the deposit block and the supplement table.
#' @param sd7_name Names of the supplement rows.
#' @return data.frame(status in matched/unmatched/ambiguous, sd7_index, name), one row per deposit row.
#' @noRd
k165MatchNames <- function(dep_num, sd7_num, sd7_name) {
    kd <- areaKeys(dep_num)
    ks <- areaKeys(sd7_num)
    hits <- lapply(kd, \(k) which(ks == k))
    n <- lengths(hits)
    status <- ifelse(n == 1L, "matched", ifelse(n == 0L, "unmatched", "ambiguous"))
    at <- vapply(hits, \(h) if (length(h) == 1L) h else NA_integer_, integer(1))
    data.frame(
        status = status, sd7_index = at,
        name = ifelse(status == "matched", sd7_name[at], NA_character_),
        stringsAsFactors = FALSE
    )
}

#' G-L8: the matched rows' cells against the deposit's (counts and the largest absolute difference)
#'
#' A cell pair is equal when both are empty or zero, or both are non-zero and equal after
#' truncation toward zero. The input is the supplement only if every matched cell is equal and the
#' largest absolute difference before truncation is below 1 (ticket G-L8).
#' @noRd
k165CompareAreas <- function(dep_num, sd7_num, match) {
    ok <- match$status == "matched"
    d <- dep_num[ok, , drop = FALSE]
    s <- sd7_num[match$sd7_index[ok], , drop = FALSE]
    zd <- is.na(d) | d == 0
    zs <- is.na(s) | s == 0
    equal <- (zd & zs) | (!zd & !zs & trunc(d) == trunc(s))
    diff <- abs(ifelse(zd, 0, d) - ifelse(zs, 0, s))
    list(
        equal = sum(equal), unequal = sum(!equal),
        max_abs_diff = if (length(diff) > 0L) max(diff) else 0
    )
}

# ---------------------------------------------------------------------------------------------
# Standards and the assay tables (ticket 4.2 steps 3 to 5, 4.4)
# ---------------------------------------------------------------------------------------------

#' The role of each row from its name: `itsd`, `lbl` or `other`
#'
#' Every declared standard must resolve to exactly one row, else `k165_standards_unresolved`
#' (G-L5's stop; OPEN CHOICE: the refusal is the preparation's).
#' @param name Names of the rows (NA for an unnamed row).
#' @param pol "neg" or "pos".
#' @noRd
k165Standards <- function(name, pol) {
    itsd <- ITSD_NAMES[[pol]]
    lbl <- LBL_NAMES[[pol]]
    count <- \(declared) vapply(declared, \(n) sum(name == n, na.rm = TRUE), integer(1))
    bad <- c(itsd[count(itsd) != 1L], lbl[count(lbl) != 1L])
    if (length(bad) > 0L) {
        listed <- paste(bad, collapse = "; ")
        abortPrep("declared standards of {pol} not resolved to exactly one row: {listed}",
                  "k165_standards_unresolved")
    }
    ifelse(name %in% itsd, "itsd", ifelse(name %in% lbl, "lbl", "other"))
}

#' One assay's prepared table from the deposit block and the supplement
#'
#' With `source = "sd7"`: the supplement rows matched to a deposit block row, `feature_id` =
#' `<pol>_<supplement row>`, the supplement's areas and names. With `source = "deposit"`: every
#' block row, `feature_id` = the `m/z_RT` key, the deposit's areas, the matched name (a row without
#' one is `UNANNOTATED_<feature_id>`). Standards get the prefixes `ITSD_` and `LBL_` in the
#' annotation (ticket 4.2 step 5).
#' @noRd
k165BuildAssay <- function(pol, dep, sd7, match, source) {
    if (identical(source, "sd7")) {
        keep <- which(match$status == "matched")
        at <- match$sd7_index[keep]
        id <- sprintf("%s_%d", pol, sd7$row[at])
        chr <- sd7$chr[at, , drop = FALSE]
        num <- sd7$num[at, , drop = FALSE]
        name <- sd7$name[at]
    } else {
        keep <- seq_along(dep$key)
        id <- dep$key
        chr <- dep$chr
        num <- dep$num
        name <- match$name
    }
    if (anyDuplicated(id) > 0L) {
        abortPrep("the {pol} feature identifiers are not unique", "k165_key_duplicate")
    }
    role <- k165Standards(name, pol)
    class <- ifelse(role != "other", "standard", ifelse(is.na(name), "unannotated", "endogenous"))
    annotation <- ifelse(
        role == "itsd", paste0("ITSD_", name),
        ifelse(role == "lbl", paste0("LBL_", name),
               ifelse(is.na(name), paste0("UNANNOTATED_", id), name))
    )
    info <- data.frame(
        assay = ASSAYS[[pol]], polarity = pol, feature_id = id, name = name, role = role,
        class = class, annotation = annotation, match_status = match$status[keep],
        stringsAsFactors = FALSE
    )
    list(info = info, chr = chr, num = num)
}

# ---------------------------------------------------------------------------------------------
# Units: allocations (ticket 4.6) and the planted-level helpers (ticket 4.7)
# ---------------------------------------------------------------------------------------------

#' The seed of allocation unit i at level s (ticket 4.6)
#' @noRd
unitSeed <- function(s, i) {
    165000L + 1000L * as.integer(s) + as.integer(i)
}

#' A mock-null allocation of 12 extracts: group A takes `3 + s` extracts of plate 2 and `3 - s` of
#' plate 3, group B the reverse from the remaining extracts (ticket 4.6)
#'
#' OPEN CHOICE: the order of the draws (plate 2 for A, plate 3 for A, then plate 2 for B, plate 3 for
#' B), each one `sample.int` on the plate's (remaining) extracts, after
#' `RNGkind("Mersenne-Twister", "Inversion", "Rejection")` and the unit's seed.
#' @param s Plate association level 0 to 3 (phi = s / 3).
#' @param seed The unit's seed.
#' @return data.frame(extract, group), sorted by extract.
#' @noRd
k165Allocate <- function(s, seed) {
    checkmate::assert_int(s, lower = 0L, upper = 3L)
    withr::with_seed(
        seed,
        {
            p2 <- EXTRACTS[EXTRACT_PLATE == 2L]
            p3 <- EXTRACTS[EXTRACT_PLATE == 3L]
            a2 <- p2[sample.int(length(p2), 3L + s)]
            a3 <- p3[sample.int(length(p3), 3L - s)]
            r2 <- setdiff(p2, a2)
            r3 <- setdiff(p3, a3)
            b2 <- r2[sample.int(length(r2), 3L - s)]
            b3 <- r3[sample.int(length(r3), 3L + s)]
            out <- data.frame(
                extract = c(a2, a3, b2, b3),
                group = rep(c("A", "B"), each = 6L),
                stringsAsFactors = FALSE
            )
            out[order(out$extract), , drop = FALSE]
        },
        .rng_kind = RNG_KIND[[1L]], .rng_normal_kind = RNG_KIND[[2L]],
        .rng_sample_kind = RNG_KIND[[3L]]
    )
}

#' A full-set split: two groups of 32 balanced within plate (16 per plate and group; phi = 0)
#'
#' OPEN CHOICE: group A takes 16 of plate 2, then 16 of plate 3 (two `sample.int` calls); B is the
#' rest.
#' @noRd
k165AllocateFull <- function(seed) {
    withr::with_seed(
        seed,
        {
            p2 <- EXTRACTS[EXTRACT_PLATE == 2L]
            p3 <- EXTRACTS[EXTRACT_PLATE == 3L]
            a <- c(p2[sample.int(length(p2), 16L)], p3[sample.int(length(p3), 16L)])
            data.frame(
                extract = EXTRACTS,
                group = ifelse(EXTRACTS %in% a, "A", "B"),
                stringsAsFactors = FALSE
            )
        },
        .rng_kind = RNG_KIND[[1L]], .rng_normal_kind = RNG_KIND[[2L]],
        .rng_sample_kind = RNG_KIND[[3L]]
    )
}

#' The phi coefficient of group with plate over an allocation
#' @noRd
k165Phi <- function(alloc) {
    plate <- EXTRACT_PLATE[alloc$extract]
    n_a2 <- sum(alloc$group == "A" & plate == 2L)
    n_a3 <- sum(alloc$group == "A" & plate == 3L)
    n_b2 <- sum(alloc$group == "B" & plate == 2L)
    n_b3 <- sum(alloc$group == "B" & plate == 3L)
    (n_a2 * n_b3 - n_a3 * n_b2) /
        sqrt((n_a2 + n_a3) * (n_b2 + n_b3) * (n_a2 + n_b2) * (n_a3 + n_b3))
}

#' The planted effect size per assay (ticket 4.7): 2 x the median over scored features of the
#' pooled within-plate SD of log2 area after per-extract median centring
#'
#' Per extract the median log2 area is taken over the assay's scored features (standards excluded)
#' and subtracted; a feature is used only with at least 16 finite values on each plate; its SD is
#' the root of the pooled within-plate variance. Zero and missing areas are not finite log2 values.
#' @param areas Features by 64 extracts, the columns in R order.
#' @param plate Plate (2 or 3) of each column.
#' @param scored Logical, one per feature: endogenous or unannotated.
#' @return list(delta, n_features).
#' @noRd
k165PlantScale <- function(areas, plate, scored, min_per_plate = 16L) {
    x <- areas
    x[!(is.finite(x) & x > 0)] <- NA
    x <- log2(x)
    centre <- apply(x[scored, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
    x <- sweep(x, 2L, centre)
    rowVar <- \(m) {
        n <- rowSums(!is.na(m))
        mu <- rowSums(m, na.rm = TRUE) / n
        ss <- rowSums((m - mu)^2, na.rm = TRUE)
        list(n = n, var = ifelse(n > 1L, ss / (n - 1L), NA_real_))
    }
    p2 <- rowVar(x[, plate == 2L, drop = FALSE])
    p3 <- rowVar(x[, plate == 3L, drop = FALSE])
    use <- scored & p2$n >= min_per_plate & p3$n >= min_per_plate
    pooled <- ((p2$n - 1L) * p2$var + (p3$n - 1L) * p3$var) / (p2$n + p3$n - 2L)
    list(delta = 2 * stats::median(sqrt(pooled[use])), n_features = sum(use))
}

#' The planted feature set and signs per assay (ticket 4.7 steps 2): m = round(0.2 n) scored
#' features drawn without replacement, the first ceiling(m / 2) of the draw positive
#'
#' OPEN CHOICE: one `sample.int` per assay in the order given (negative, then positive), under the
#' unit's seed (`165500 + i`) and the RNG kinds of 4.6.
#' @param n_scored Named integer vector: scored features per assay.
#' @param seed Seed of the planted unit.
#' @return list per assay of list(index, sign); `index` is a position among the scored features.
#' @noRd
k165PlantDraw <- function(n_scored, seed, share = 0.2) {
    withr::with_seed(
        seed,
        lapply(n_scored, \(n) {
            m <- as.integer(round(share * n))
            idx <- sample.int(n, m)
            m_up <- as.integer(ceiling(m / 2))
            list(index = idx, sign = c(rep(1, m_up), rep(-1, m - m_up)))
        }),
        .rng_kind = RNG_KIND[[1L]], .rng_normal_kind = RNG_KIND[[2L]],
        .rng_sample_kind = RNG_KIND[[3L]]
    )
}

#' Plant: multiply every non-missing area of a planted feature in a group-B extract by
#' 2^(sign x effect) (ticket 4.7 step 3); missing stays missing
#' @param num Features by extracts of the unit.
#' @param scored Logical, one per feature.
#' @param draw One assay's element of `k165PlantDraw()`.
#' @param group Group of each column.
#' @param effect log2 effect: delta (level `matched`) or 1 (level `nominal`).
#' @noRd
k165Plant <- function(num, scored, draw, group, effect) {
    rows <- which(scored)[draw$index]
    cols <- which(group == "B")
    num[rows, cols] <- num[rows, cols, drop = FALSE] * 2^(draw$sign * effect)
    num
}

# ---------------------------------------------------------------------------------------------
# The prepared tables of the whole input (built once per data directory and areas source)
# ---------------------------------------------------------------------------------------------

#' Apply a function to each polarity and name the result
#' @noRd
perPol <- function(f) {
    stats::setNames(lapply(POL, f), POL)
}

#' The counts of the preparation (G-L2, A3, KIT-295 9.2 item 5)
#' @noRd
buildCounts <- function(assays, dep, sd7, matches, gl8, delta, source) {
    per <- \(item, f) {
        data.frame(
            item = item, assay = unname(ASSAYS[POL]),
            value = unname(vapply(POL, f, numeric(1))), stringsAsFactors = FALSE
        )
    }
    rows <- list(
        per("block_rows", \(p) length(dep[[p]]$key)),
        per("sd7_table_rows", \(p) length(sd7[[p]]$name)),
        per("named", \(p) sum(matches[[p]]$status == "matched")),
        per("unmatched", \(p) sum(matches[[p]]$status == "unmatched")),
        per("ambiguous", \(p) sum(matches[[p]]$status == "ambiguous")),
        per("labelled", \(p) sum(assays[[p]]$info$role %in% c("itsd", "lbl"))),
        per("normalisers", \(p) sum(assays[[p]]$info$role == "itsd")),
        per("controls", \(p) sum(assays[[p]]$info$role == "lbl")),
        per("scored_features", \(p) sum(assays[[p]]$info$class != "standard")),
        per("delta", \(p) delta[[p]]$delta),
        per("delta_features", \(p) delta[[p]]$n_features),
        per("gl8_cells_equal", \(p) gl8[[p]]$equal),
        per("gl8_cells_unequal", \(p) gl8[[p]]$unequal),
        per("gl8_max_abs_diff", \(p) gl8[[p]]$max_abs_diff),
        data.frame(
            item = c("areas_input_sd7", "extracts"), assay = "none",
            value = c(as.numeric(identical(source, "sd7")), length(EXTRACTS)),
            stringsAsFactors = FALSE
        )
    )
    do.call(rbind, rows)
}

#' Read the inputs and build every table once (ticket 4.2, G-L8)
#' @noRd
buildInputs <- function(data_dir, areas_source) {
    dep <- perPol(\(p) k165ReadBlock(readDepositTable(inputPath(DEPOSIT_ROLES[[p]], data_dir)), p))
    sd7_path <- inputPath("lerner_sd7", data_dir)
    sd7 <- perPol(\(p) k165ReadSd7(readSd7Frame(sd7_path, p), p))
    matches <- perPol(\(p) k165MatchNames(dep[[p]]$num, sd7[[p]]$num, sd7[[p]]$name))
    gl8 <- perPol(\(p) k165CompareAreas(dep[[p]]$num, sd7[[p]]$num, matches[[p]]))
    pass <- all(vapply(gl8, \(g) g$unequal == 0L && g$max_abs_diff < 1, logical(1)))
    source <- if (identical(areas_source, "auto")) {
        if (pass) "sd7" else "deposit"
    } else {
        areas_source
    }
    assays <- perPol(\(p) k165BuildAssay(p, dep[[p]], sd7[[p]], matches[[p]], source))
    ids <- unlist(lapply(assays, \(a) a$info$feature_id), use.names = FALSE)
    if (anyDuplicated(ids) > 0L) {
        abortPrep("a feature identifier occurs in both assays", "k165_key_duplicate")
    }
    delta <- perPol(\(p) k165PlantScale(assays[[p]]$num, EXTRACT_PLATE,
                                        assays[[p]]$info$class != "standard"))
    features <- do.call(rbind, lapply(assays, \(a) a$info))
    rownames(features) <- NULL
    colmap <- data.frame(
        extract = EXTRACTS, sample = SAMPLES, plate = EXTRACT_PLATE,
        sd7_column_neg = sd7$neg$columns, sd7_column_pos = sd7$pos$columns,
        deposit_column_neg = dep$neg$columns, deposit_column_pos = dep$pos$columns,
        stringsAsFactors = FALSE
    )
    list(
        source = source, g_l8_pass = pass, assays = assays, features = features, colmap = colmap,
        counts = buildCounts(assays, dep, sd7, matches, gl8, delta, source)
    )
}

#' The prepared inputs of a data directory and areas source, built once per process
#' @noRd
loadInputs <- function(data_dir, areas_source = "auto") {
    checkmate::assert_choice(areas_source, c("auto", "sd7", "deposit"))
    id <- paste(normalizePath(data_dir, mustWork = FALSE), areas_source, sep = "|")
    if (is.null(.k165$inputs[[id]])) {
        .k165$inputs[[id]] <- buildInputs(data_dir, areas_source)
    }
    .k165$current <- id
    .k165$areas_source <- areas_source
    .k165$inputs[[id]]
}

#' The prepared inputs of the data directory the preparation ran on
#' @noRd
currentInputs <- function() {
    if (is.null(.k165$current)) {
        abortPrep("prepareInputs() or buildTruth() has not run in this process", "val_spec_invalid")
    }
    .k165$inputs[[.k165$current]]
}

# ---------------------------------------------------------------------------------------------
# Truth and keys (ticket 4.5)
# ---------------------------------------------------------------------------------------------

#' The truth table: every feature's true log2 fold change is 0 (T-null; ticket 4.5)
#'
#' Key `<assay>:<feature_id>`; class `endogenous`, `unannotated` (scored) or `standard` (excluded,
#' reason `standard`). One table, id `null` (OPEN CHOICE: the id). The planted truth is per unit and
#' is not built here. Reads no consensus table and no arm output.
#' @param data_dir The verified inputs.
#' @param areas_source "auto", "sd7" or "deposit"; by default the one `prepareInputs()` used.
#' @return list(null = data.frame(key, class, expected, truth_status, reason)).
#' @noRd
buildTruth <- function(data_dir, areas_source = NULL) {
    inp <- loadInputs(data_dir, areas_source %||% .k165$areas_source %||% "auto")
    f <- inp$features
    standard <- f$class == "standard"
    list(null = data.frame(
        key = paste0(f$assay, ":", f$feature_id),
        class = f$class,
        expected = ifelse(standard, NA_real_, 0),
        truth_status = ifelse(standard, "excluded", "scored"),
        reason = ifelse(standard, "standard", NA_character_),
        stringsAsFactors = FALSE
    ))
}

#' The scoring key of a feature (ticket 4.5): `<assay>:<feature_id>`
#'
#' `featureKey` has no assay argument, so the assay is found from the feature id in the
#' preparation's table (ids are unique across assays). An id not found exactly is looked up after
#' `janitor::make_clean_names` (the importer may sanitise names; OPEN CHOICE); none: `unmapped`;
#' several: `ambiguous`. An unmapped feature keeps its own identifier as key.
#' @param feature_id Feature identifiers.
#' @param arm Arm id, or NA.
#' @return data.frame(key, status, reason).
#' @noRd
featureKey <- function(feature_id, arm) {
    ids <- as.character(feature_id)
    if (length(ids) == 0L) {
        return(data.frame(key = character(), status = character(), reason = character(),
                          stringsAsFactors = FALSE))
    }
    f <- currentInputs()$features
    clean <- janitor::make_clean_names(f$feature_id, allow_dupes = TRUE)
    one <- \(id) {
        hit <- which(f$feature_id == id)
        if (length(hit) == 0L) {
            hit <- which(clean == janitor::make_clean_names(id, allow_dupes = TRUE))
        }
        if (length(hit) == 1L) {
            return(c(paste0(f$assay[[hit]], ":", f$feature_id[[hit]]), "ok", NA_character_))
        }
        if (length(hit) == 0L) {
            return(c(id, "unmapped", "no feature of the preparation has this identifier"))
        }
        c(id, "ambiguous", sprintf("%d features share this identifier", length(hit)))
    }
    res <- do.call(rbind, lapply(ids, one))
    data.frame(
        key = unname(res[, 1L]), status = unname(res[, 2L]), reason = unname(res[, 3L]),
        stringsAsFactors = FALSE
    )
}

#' Supplied-control identifiers from a pre-RUV state (KIT-295 4.6, KIT-299 3.1)
#'
#' The controls are the `LBL_` features of the preparation (10 negative, 11 positive; ticket 4.4).
#' Each is looked for in the identifiers of the pre-RUV state by feature id, then by annotation
#' (OPEN CHOICE: which of the two the state's row names carry is not known without a run), then after
#' name cleaning. A control not found is listed with its reason, none is dropped silently.
#' @param feature_ids Identifiers (row names) of the pre-RUV matrices, both assays.
#' @return list(table, controls, n_expected, n_matched, share_matched).
#' @noRd
suppliedControls <- function(feature_ids) {
    ids <- unique(as.character(feature_ids))
    f <- currentInputs()$features
    lbl <- f[f$role == "lbl", , drop = FALSE]
    clean_ids <- janitor::make_clean_names(ids, allow_dupes = TRUE)
    clean <- \(x) janitor::make_clean_names(x, allow_dupes = TRUE)
    find <- \(i) {
        hit <- which(ids == lbl$feature_id[[i]])
        if (length(hit) == 0L) hit <- which(ids == lbl$annotation[[i]])
        if (length(hit) == 0L) hit <- which(clean_ids == clean(lbl$feature_id[[i]]))
        if (length(hit) == 0L) hit <- which(clean_ids == clean(lbl$annotation[[i]]))
        hit
    }
    hits <- lapply(seq_len(nrow(lbl)), find)
    found <- lengths(hits) == 1L
    table <- data.frame(
        assay = lbl$assay, feature_id = lbl$feature_id, annotation = lbl$annotation,
        state_id = vapply(hits, \(h) if (length(h) == 1L) ids[[h]] else NA_character_, character(1)),
        found = found,
        reason = ifelse(found, NA_character_,
                        ifelse(lengths(hits) == 0L, "not in the pre-RUV state",
                               "several identifiers of the state match")),
        stringsAsFactors = FALSE
    )
    list(
        table = table, controls = table$state_id[found], n_expected = nrow(lbl),
        n_matched = sum(found), share_matched = if (nrow(lbl) > 0L) mean(found) else NA_real_
    )
}

#' The counts of `prepare-counts.tsv` against the ticket's (G-L2, F5 to F9, 4.7)
#' @param counts The table `prepareInputs()` returns and writes.
#' @return data.frame(item, assay, value_expected, value_observed, equal).
#' @noRd
compareCounts <- function(counts) {
    expected <- EXPECTED_COUNTS
    sd7 <- any(counts$value[counts$item == "areas_input_sd7"] == 1)
    expected <- rbind(expected, data.frame(
        item = "scored_features", assay = c("LCMS_Neg", "LCMS_Pos"),
        value = if (sd7) c(187, 319) else c(190, 319), stringsAsFactors = FALSE
    ))
    out <- merge(expected, counts, by = c("item", "assay"), suffixes = c("_expected", "_observed"),
                 all.x = TRUE)
    out$equal <- out$value_observed == out$value_expected
    out
}

# ---------------------------------------------------------------------------------------------
# Units
# ---------------------------------------------------------------------------------------------

#' Unit id, seed, level, phi and role of unit `i` of a set (ticket 4.6)
#' @noRd
unitSpec <- function(dataset_id, i) {
    i <- as.integer(i)
    if (identical(dataset_id, "lipid_full")) {
        return(list(unit = sprintf("lipid_full-sp%d", i), seed = 165899L + i, s = NA_integer_,
                    phi = 0, role = "dependent"))
    }
    s <- as.integer(sub("^lipid_s", "", dataset_id))
    list(unit = sprintf("lipid_s%d-u%03d", s, i), seed = unitSeed(s, i), s = s, phi = s / 3,
         role = "draw")
}

#' The unit's sample sheet (ticket 4.3). OPEN CHOICE: `well` is missing, no declared input holds it.
#' @noRd
unitDesign <- function(alloc) {
    alloc <- alloc[order(alloc$extract), , drop = FALSE]
    data.frame(
        sample = SAMPLES[alloc$extract], extract = alloc$extract,
        plate = EXTRACT_PLATE[alloc$extract], well = NA_character_,
        order_within_plate = EXTRACT_ORDER[alloc$extract], group = alloc$group,
        material = "SRM1950", stringsAsFactors = FALSE
    )
}

#' Write one unit's files and return its entry for the harness
#'
#' `lipid_neg.tsv` and `lipid_pos.tsv` (ticket 4.2 step 7): `feature_id`, `annotation` and the unit's
#' `S_R<nn>` columns, the values as read; `design.tsv`; `contrasts.tsv`. They hold feature-level
#' data of a not-redistributable deposit and stay under `work_dir`.
#' @noRd
writeUnit <- function(dataset_id, i, inp, work_dir) {
    spec <- unitSpec(dataset_id, i)
    alloc <- if (identical(dataset_id, "lipid_full")) {
        k165AllocateFull(spec$seed)
    } else {
        k165Allocate(spec$s, spec$seed)
    }
    design <- unitDesign(alloc)
    unit_dir <- file.path(work_dir, "units", spec$unit)
    dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)
    files <- vapply(POL, \(p) {
        a <- inp$assays[[p]]
        tab <- data.frame(
            feature_id = a$info$feature_id, annotation = a$info$annotation,
            a$chr[, design$sample, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE
        )
        path <- file.path(unit_dir, sprintf("lipid_%s.tsv", p))
        writeTsv(tab, path)
        path
    }, character(1))
    design_path <- file.path(unit_dir, "design.tsv")
    writeTsv(design, design_path)
    writeTsv(data.frame(contrast = CONTRAST), file.path(unit_dir, "contrasts.tsv"))
    list(
        dataset = dataset_id, unit = spec$unit, unit_role = spec$role, seed = spec$seed,
        level = spec$s, phi = spec$phi, index = as.integer(i),
        files = list(assay1 = unname(files[["neg"]]), assay2 = unname(files[["pos"]])),
        design = design[, c("sample", "group")],
        design_full = design,
        design_path = design_path,
        contrasts = CONTRAST,
        contrast_pairs = list(c("B", "A")),
        import_tool = "custom",
        import_values = IMPORT_VALUES,
        assays = unname(ASSAYS[POL])
    )
}

#' Prepare the inputs (the harness contract; ticket 4.2 to 4.6)
#'
#' Reads the deposit's plates-2-and-3 blocks and Supplementary Data 7, matches rows by area, picks
#' the areas input (G-L8: `areas_source = "auto"` takes the supplement when every matched cell is
#' equal after truncation and the largest difference is below 1), resolves the standards, writes the
#' counts file and, for each requested set, its units. The default sets and unit counts are those
#' of KIT-299 3.1 (ten units per level, five full splits); the KIT-295 runner may restrict `datasets`
#' or give other `unit_indices` (for example the lifecycle's 921 and 922).
#' @param data_dir The verified inputs.
#' @param work_dir The preparation's work folder.
#' @param datasets Set ids to build.
#' @param areas_source "auto", "sd7" or "deposit".
#' @param unit_indices Named list: the unit indices of each set.
#' @return list(units, features, counts, source); `units` is a named list (unit id to the entry
#'   `writeUnit()` documents), `features` is data.frame(assay, feature_id) over every prepared
#'   feature, `counts` the table also written to `prepare-counts.tsv`.
#' @noRd
prepareInputs <- function(data_dir, work_dir, datasets = DATASET_IDS, areas_source = "auto",
                          unit_indices = DEFAULT_UNIT_INDICES) {
    checkmate::assert_subset(datasets, DATASET_IDS, empty.ok = FALSE)
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    inp <- loadInputs(data_dir, areas_source)
    units <- list()
    for (dataset_id in datasets) {
        indices <- unit_indices[[dataset_id]]
        if (is.null(indices)) {
            abortPrep("no unit indices for the set {dataset_id}", "val_spec_invalid")
        }
        for (i in indices) {
            entry <- writeUnit(dataset_id, i, inp, work_dir)
            units[[entry$unit]] <- entry
        }
    }
    counts <- rbind(inp$counts, data.frame(item = "units", assay = "none", value = length(units),
                                           stringsAsFactors = FALSE))
    writeTsv(counts, file.path(work_dir, "prepare-counts.tsv"))
    writeTsv(inp$colmap, file.path(work_dir, "colmap.tsv"))
    writeLines(inp$features$feature_id[inp$features$role == "lbl"],
               file.path(work_dir, "ruv-controls.txt"))
    writeTsv(
        data.frame(
            unit = names(units), set = vapply(units, \(u) u$dataset, character(1)),
            level = vapply(units, \(u) u$level, integer(1)),
            phi = vapply(units, \(u) u$phi, numeric(1)),
            index = vapply(units, \(u) u$index, integer(1)),
            seed = vapply(units, \(u) u$seed, integer(1)),
            role = vapply(units, \(u) u$unit_role, character(1)), stringsAsFactors = FALSE
        ),
        file.path(work_dir, "unit-table.tsv")
    )
    list(
        units = units,
        features = data.frame(assay = inp$features$assay, feature_id = inp$features$feature_id,
                              stringsAsFactors = FALSE),
        counts = counts,
        source = inp$source
    )
}

#' What the KIT-295 ticket-side runner passes to `msrval::valRunWorkflow` for one unit
#'
#' `route` is `lipid_canonical`. The workflow receives `sample` and `group` only (ticket 4.3). The
#' arm, the seed and the control list (`suppliedControls()`) are the runner's; no technical-replicate
#' structure is declared (KIT-299 3.1: aliquots of one material, one injection each).
#' @param unit A unit entry of `prepareInputs()$units`.
#' @param route The route id.
#' @return list(script_args, files, design, forced_inputs).
#' @noRd
workflowCall <- function(unit, route = "lipid_canonical") {
    list(
        script_args = list(
            route = route,
            assays = unit$assays,
            import_tool = unit$import_tool,
            import_values = unit$import_values,
            contrasts = unit$contrast_pairs
        ),
        files = unit$files[c("assay1", "assay2")],
        design = unit$design[, c("sample", "group")],
        # LC-01 (lifecycle read 1): the lipidomics custom import names its identifier column by
        # `lipid_id_col_custom`; the harness's import step admits only the metabolomics id among the
        # structural inputs, so the lipid one is forced (applyForced matches the id's suffix)
        forced_inputs = structure(
            list(lipid_id_col_custom = "feature_id"),
            reason = "the harness's import step admits no lipid custom identifier column"
        )
    )
}
