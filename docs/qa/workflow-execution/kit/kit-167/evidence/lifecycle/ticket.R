# KIT-167 ticket code for the V8 data sets (lifecycle and counted; section 6.5, KIT-159 5.3 `route: "none"`).
# Sourced beside construct-v8.R, score-k167.R, checks.R, arms-k167.R and the stage's constructions-<set>.R
# (`K167_CONSTRUCTIONS`: per unit and file, the pinned SHA-256 and the key count; K167M-10).
#
# A unit is `<UPID>_s<j>_<kind>`. The arm regenerates the unit's construction in memory from the reference FASTA
# the manifest verified, compares the LF-byte SHA-256 of its four files with the pinned table and stops before any
# mapping on a mismatch. Keys are `<unit>|<raw key>`, so the global key universe is the union of the units' keys.

K167_ARM_THREADS <- 4L
K167_CHECK_SET <- "lifecycle"

k167PinnedUnit <- function(unit) {
    row <- K167_CONSTRUCTIONS[K167_CONSTRUCTIONS$unit == unit, , drop = FALSE]
    if (!nrow(row)) stop("no pinned construction for unit ", unit)
    row
}

#' The unit's construction from its reference FASTA, verified against the pinned hashes
k167VerifiedUnit <- function(unit, fasta) {
    row <- k167PinnedUnit(unit)
    con <- k167UnitConstruction(fasta, row$reference[[1L]], row$seed_index[[1L]], row$kind[[1L]])
    k167VerifyConstruction(con, row, row$reference[[1L]], row$seed_index[[1L]], row$kind[[1L]])
    con
}

prepareInputs <- function(data_dir, work_dir) {
    # the engine path is resolved here, in the parent: valInputPath reads a registry that the chunk processes do not have
    diamond <- msrval::valInputPath("engine_linux", "diamond")
    cons <- unique(K167_CONSTRUCTIONS[, c("unit", "reference", "kind", "n_keys")])
    units <- lapply(stats::setNames(cons$unit, cons$unit), function(u) {
        upid <- cons$reference[match(u, cons$unit)]
        list(files = list(fasta = msrval::valInputPath(sprintf("ref_%s_fasta", upid)),
                          xref = msrval::valInputPath(sprintf("ref_%s_xref", upid)),
                          diamond = diamond),
             contrasts = c(map = "map"))
    })
    feats <- do.call(rbind, lapply(seq_len(nrow(cons)), function(i) {
        prefix <- if (cons$kind[[i]] == "main") "M" else "D"
        data.frame(assay = "all",
                   feature_id = k167UnitKey(cons$unit[[i]], sprintf("%s%06d", prefix, seq_len(cons$n_keys[[i]]))),
                   stringsAsFactors = FALSE)
    }))
    ck <- k167CheckUnits(K167_CHECK_SET)
    for (u in ck$unit) {
        roles <- k167CheckRoles(u)
        units[[u]] <- list(files = c(lapply(roles, function(r) msrval::valInputPath(r)), list(diamond = diamond)),
                           contrasts = c(map = "map"))
    }
    feats <- rbind(feats, data.frame(assay = "all", feature_id = paste0(ck$unit, "|result"), stringsAsFactors = FALSE))
    list(units = units, features = feats)
}

# The truth is per unit (`unitTruth`); this empty table only satisfies the harness's data-set truth interface.
buildTruth <- function(data_dir) {
    list(primary = data.frame(key = character(), class = character(), expected = numeric(),
                              truth_status = character(), stringsAsFactors = FALSE))
}

featureKey <- function(feature_id, arm) {
    data.frame(key = feature_id, status = "ok", reason = NA_character_, stringsAsFactors = FALSE)
}

unitTruth <- function(unit, prep_unit) {
    if (unit %in% k167CheckUnits(K167_CHECK_SET)$unit) return(k167CheckTruth(unit))
    con <- k167VerifiedUnit(unit, prep_unit$files$fasta)
    tr <- k167UnitTruth(con, unit)[, c("key", "class", "expected", "truth_status")]
    # every V8 class carries the key's accession, and the harness refuses a coverage.tsv class that buildTruth does not
    # declare (K167S-10); only the harness's coverage table reads this status, so "scored" is relabelled "ok" (the check
    # units' convention). The construction and the scoring are unchanged; "excluded" stays.
    tr$truth_status[tr$truth_status == "scored"] <- "ok"
    tr
}

#' The shipped mapping of the unit's strain proteins against its R' (the package's `mapStrainToReference`, plain
#' headers, threads 4); the DA table of `k167KernelV8()` with unit-prefixed keys
mapArm <- function(unit, inputs) {
    k167EnsureEngine(inputs$files$diamond)
    con <- k167VerifiedUnit(unit, inputs$files$fasta)
    text <- k167ConstructionText(con)
    dir <- tempfile("k167-unit-")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    strain <- file.path(dir, "strain.faa")
    ref <- file.path(dir, "reference.faa")
    writeBin(charToRaw(text$strain), strain)
    writeBin(charToRaw(text$reference), ref)
    row <- k167PinnedUnit(unit)
    k167EncodeDa(k167KernelV8(strain, ref, row$reference[[1L]], threads = K167_ARM_THREADS, unit = unit))
}

#' The check arm (arms-k167.R): one result row per check unit
chkArm <- function(unit, inputs) {
    k167EnsureEngine(inputs$files$diamond)
    k167CheckArm(unit, inputs)
}
