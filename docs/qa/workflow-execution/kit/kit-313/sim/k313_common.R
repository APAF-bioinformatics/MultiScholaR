# KIT-313 section 5.1 validation harness: the parts the four simulator run copies share. Evidence tooling only; it calls
# the package's own functions (head A: ruvFirstPassRankControls, ruvFirstPassKeepCount, ruvDesignCorrelationCheck,
# ruvFactorGroupAssociations). Sourced by s1_classic.R, s2_limpa.R, s3_trx.R and s4_lipid_metab.R after pkgload::load_all(".").
#
# New arms (numbers below 100, outside every stream list of the four base scripts; run on request through K124_ARMS):
#   31 32 33 34  the new first-pass arm at the shares 0.75, 0.50, 0.25, 0.10, k = E (estimator: RUVs with the groups as
#                replicate sets in S3, RUV-III elsewhere), floor 0
#   41 42 43     the floor mini-grid: share 0.10 with the floors 20, 50, 100 (5.5 item 6)
#   23           the earlier first-pass arm (base script; the comparator in every simulator)
# Stream of an arm = seed * 100 + arm number, as in the base scripts.
K313_SHARE_ARMS <- c("31" = 0.75, "32" = 0.50, "33" = 0.25, "34" = 0.10)
K313_FLOOR_ARMS <- c("41" = 20L, "42" = 50L, "43" = 100L)
K313_ARMS <- c(names(K313_SHARE_ARMS), names(K313_FLOOR_ARMS))
K313_NEW_CELL_INDEX <- c(H65 = 22L, G4 = 23L, G6 = 24L, `G4-H65` = 25L, `G6-H65` = 26L)
K313_COLUMNS <- c("share", "floor", "n_controls", "joint_corr", "factor_corr_max", "check_bound", "check_outcome",
    "se_inflation", "generated_share", "tested_share", "generated_true_ba", "fingerprint")

k313Share <- function(arm) {
    arm <- as.character(arm)
    if (arm %in% names(K313_SHARE_ARMS)) K313_SHARE_ARMS[[arm]] else 0.10
}
k313Floor <- function(arm) {
    arm <- as.character(arm)
    if (arm %in% names(K313_FLOOR_ARMS)) K313_FLOOR_ARMS[[arm]] else 0L
}

# A fingerprint of a generated data object (the byte-identity check of C0, C7 and S1 against the base script).
k313Fingerprint <- function(x) substr(digest::digest(x, algo = "sha256"), 1L, 16L)

# The joint check of one arm's factors through the package's own function (empty limits table: value, reference bound and
# outcome are recorded, nothing refuses) and the per-factor maximum, for comparison.
k313Stats <- function(W, group, omic, estimator) {
    check <- ruvDesignCorrelationCheck(W, as.character(group), omic, estimator)
    list(joint_corr = check$ruv_design_correlation,
        factor_corr_max = if (NCOL(W)) suppressWarnings(max(ruvFactorGroupAssociations(W, as.character(group)), na.rm = TRUE)) else NA_real_,
        check_bound = check$ruv_design_correlation_bound, check_outcome = check$ruv_design_correlation_outcome,
        se_inflation = check$ruv_design_se_inflation)
}

# Several assays (S4): the largest value (one assay over the bound stops the step), the fewest controls.
k313CombineStats <- function(stats) {
    stats <- Filter(Negate(is.null), stats)
    if (!length(stats)) return(NULL)
    pick <- function(field, f) {
        v <- vapply(stats, function(s) as.numeric(s[[field]] %||% NA_real_), numeric(1L))
        if (all(is.na(v))) NA_real_ else f(v, na.rm = TRUE)
    }
    outcomes <- vapply(stats, function(s) as.character(s$check_outcome %||% NA_character_), "")
    list(share = stats[[1L]]$share, floor = stats[[1L]]$floor, n_controls = pick("n_controls", min), joint_corr = pick("joint_corr", max),
        factor_corr_max = pick("factor_corr_max", max), check_bound = pick("check_bound", max),
        check_outcome = if (any(outcomes %in% "warning")) "warning" else if (all(is.na(outcomes))) NA_character_ else outcomes[!is.na(outcomes)][[1L]],
        se_inflation = pick("se_inflation", max))
}

# Add the KIT-313 columns to a run's rows: NA by default, the arm's statistics on its rows, the run's cell information
# (`info`: generated_share, tested_share, generated_true_ba, fingerprint) on every row.
k313Complete <- function(rows, stats = list(), info = list()) {
    if (is.null(rows)) return(rows)
    rows$share <- NA_real_; rows$floor <- NA_real_; rows$n_controls <- NA_real_; rows$joint_corr <- NA_real_
    rows$factor_corr_max <- NA_real_; rows$check_bound <- NA_real_; rows$check_outcome <- NA_character_
    rows$se_inflation <- NA_real_; rows$generated_share <- NA_real_; rows$tested_share <- NA_real_
    rows$generated_true_ba <- NA_real_; rows$fingerprint <- NA_character_
    for (arm in names(stats)) {
        at <- as.character(rows$arm) == arm
        if (!any(at) || is.null(stats[[arm]])) next
        for (field in setdiff(names(stats[[arm]]), "check_outcome")) rows[[field]][at] <- as.numeric(stats[[arm]][[field]] %||% NA_real_)
        rows$check_outcome[at] <- as.character(stats[[arm]]$check_outcome %||% NA_character_)
    }
    for (field in names(info)) rows[[field]] <- info[[field]]
    rows
}
